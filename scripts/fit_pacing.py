"""Fit and check the "recommended number of questions" on benchmark runs (dev split only).

  py scripts/fit_pacing.py results/multi_240.csv [more.csv ...]      -> writes data/pacing.json

What predicts how many more questions are needed? Mostly how far the top explanation is from
90%: gap = logit(0.9) - logit(top probability). For each gap band this builds a Kaplan-Meier
curve: the chance of having reached 90% within k more questions. Kaplan-Meier handles
sessions that never got there within the run (they count as "at least this many").

Patient types are re-weighted to a realistic clinic mix (mostly one cause) instead of the
benchmark's mix, which over-represents hard multi-cause patients. A quarter of the patients
(chosen by patient id) are held out to check the estimate.
"""
import argparse
import csv
import json
import os
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from twentygenes.config import Config  # noqa: E402
from twentygenes.pacing import GAP_EDGES, gap_of, quantile_times  # noqa: E402

# share of real diagnostic patients of each benchmark kind (roughly: most have one cause;
# about 5% of solved cases have two; three is rare; some have an undescribed disease)
MIX = {"single": 0.85, "dual": 0.06, "triple": 0.005, "new": 0.085}


def steps(paths, conf):
    """(file, patient, kind, gap, time to 90% or None, questions left in the run)."""
    out = []
    for path in paths:
        by_patient = defaultdict(list)
        with open(path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["strategy"] in ("twentygenes", "nextclue"):
                    by_patient[r["patient"]].append(r)
        for pid, rows in by_patient.items():
            rows.sort(key=lambda r: int(r["step"]))
            probs = [float(r.get("set_prob") or r["map_prob"]) for r in rows]   # gene-set confidence
            for k, r in enumerate(rows):
                if probs[k] >= conf:
                    continue
                hit = next((j for j in range(k + 1, len(rows)) if probs[j] >= conf), None)
                out.append((path, pid, r["kind"], gap_of(probs[k], conf),
                            None if hit is None else hit - k, len(rows) - 1 - k))
    return out


def km(samples, horizon, weights):
    """Weighted Kaplan-Meier: S[k-1] = P(not yet confident after k more questions)."""
    surv, s = [], 1.0
    for k in range(1, horizon + 1):
        at_risk = sum(w for (t, left), w in zip(samples, weights) if (t is None and left >= k) or (t is not None and t >= k))
        events = sum(w for (t, _), w in zip(samples, weights) if t == k)
        if at_risk > 0:
            s *= 1 - events / at_risk
        surv.append(round(s, 4))
    return surv


def fit(data, horizon):
    kinds = {d[2] for d in data}
    count = {k: sum(1 for d in data if d[2] == k) for k in kinds}
    w_of = {k: MIX.get(k, 0.05) / count[k] for k in kinds}
    curves, n = [], []
    bands = list(zip(GAP_EDGES[:-1], GAP_EDGES[1:]))
    for b, (lo, hi) in enumerate(bands):
        sub = [d for d in data if lo <= d[3] < hi]
        n.append(len(sub))
        # too few steps in this band: widen it to the neighbouring bands until there are enough
        lo_b, hi_b = b, b
        while len(sub) < 40 and (lo_b > 0 or hi_b < len(bands) - 1):
            lo_b, hi_b = max(0, lo_b - 1), min(len(bands) - 1, hi_b + 1)
            sub = [d for d in data if bands[lo_b][0] <= d[3] < bands[hi_b][1]]
        curves.append(km([(d[4], d[5]) for d in sub], horizon, [w_of[d[2]] for d in sub]) if sub else [1.0] * horizon)
    return curves, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--out", default=os.path.join(ROOT, "data", "pacing.json"))
    args = ap.parse_args()
    cfg = Config()
    data = steps(args.csv, cfg.stop_confidence)
    horizon = max(d[5] for d in data)
    hold = {(p, q) for p, q in {(d[0], d[1]) for d in data} if int(q) % 4 == 0}
    train = [d for d in data if (d[0], d[1]) not in hold]
    test = [d for d in data if (d[0], d[1]) in hold]
    curves, n = fit(train, horizon)

    # check on held-out patients that reached 90% (in the realistic mix)
    tab = {"edges": GAP_EDGES, "curves": curves}
    within1 = inside = tot = 0.0
    kinds = {d[2] for d in test}
    count = {k: sum(1 for d in test if d[2] == k) for k in kinds}
    for d in test:
        w = MIX.get(d[2], 0.05) / count[d[2]]
        est, low, high = quantile_times(tab, d[3])
        if d[4] is None:
            continue
        tot += w
        if est is not None:
            within1 += w * (abs(est - d[4]) <= 1)
            inside += w * (low <= d[4] <= (high if high is not None else 10 ** 6))
    print(f"{len(data)} unconfident steps from {len({(d[0], d[1]) for d in data})} patients; horizon {horizon}")
    for (lo, hi), c, k in zip(zip(GAP_EDGES[:-1], GAP_EDGES[1:]), curves, n):
        est = quantile_times(tab, (lo + min(hi, lo + 2)) / 2)
        print(f"  gap {lo:>4}-{hi:<4} n={k:<5} P(confident within 5 / 10 / {horizon}) = "
              f"{1 - c[min(4, horizon - 1)]:.0%} / {1 - c[min(9, horizon - 1)]:.0%} / {1 - c[-1]:.0%}  -> {est}")
    if tot:
        print(f"held-out patients (realistic mix) that reached 90%: estimate within +/-1 question {within1 / tot:.0%}, "
              f"inside the likely range {inside / tot:.0%}")
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump({"edges": GAP_EDGES, "curves": curves, "n": n, "horizon": horizon, "mix": MIX,
                   "fitted_on": [os.path.basename(p) for p in args.csv]}, fh, indent=1)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
