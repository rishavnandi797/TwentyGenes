"""Paired comparison of two multi-cause benchmark runs (scripts/run_benchmark.py output).

  py scripts/multi_score.py results/final/x9_multi_old.csv results/final/x9_multi_new.csv
  py scripts/multi_score.py a.csv a.csv --line 30    # same run, named set at naming line 0.30 (set_*_l30)

Per patient, the last step: exact gene set named (set_correct), all true genes in the top 5
(worst_true_rank <= 5), and for single-cause patients a false second cause (more than one gene
named). Δ = second file minus first, paired 95% bootstrap.
"""
import csv
import sys

import numpy as np


def last_steps(path, strategy="twentygenes"):
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["strategy"].replace("nextclue", "twentygenes") == strategy:
                out[r["patient"]] = r          # rows come in step order: keep the last
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    line = sys.argv[sys.argv.index("--line") + 1] if "--line" in sys.argv else ""
    args = [x for x in args if x != line]
    a, b = last_steps(args[0]), last_steps(args[1])
    if line:   # the second file's named set under another naming line (logged columns set_*_lNN)
        b = {k: dict(r, set_genes=r[f"set_genes_l{line}"], set_correct=r[f"set_correct_l{line}"]) for k, r in b.items()}
    ids = sorted(set(a) & set(b))
    rng = np.random.default_rng(0)

    def ci(x):
        idx = rng.integers(len(x), size=(4000, len(x)))
        return np.percentile(x[idx].mean(1), [2.5, 97.5])
    measures = {
        "exact set": lambda r: float(r["set_correct"] == "1"),
        "all true in top 5": lambda r: float(r["worst_true_rank"] not in ("", None) and int(float(r["worst_true_rank"])) <= 5),
        "false second cause": lambda r: float(len([g for g in r["set_genes"].split("|") if g]) > 1),
        "nothing named": lambda r: float(not r["set_genes"]),
        "wrong gene named": lambda r: float(bool(set(g for g in r["set_genes"].split("|") if g) - set(r["true_genes"].split("|")))),
        "named, flagged new": lambda r: float(r["set_correct"] == "1" and r.get("top_is_new") == "1"),
        "flagged new": lambda r: float(r.get("top_is_new") == "1"),
    }
    only = {"false second cause": ("1 cause",), "named, flagged new": ("hidden gene", "expansion"),
            "flagged new": ("1 cause", "2+3 causes", "listed disease")}   # flagged new, disease listed = a false flag
    groups = {"1 cause": ["single"], "2 causes": ["dual"], "3 causes": ["triple"], "2+3 causes": ["dual", "triple"],
              "hidden gene": ["new"], "1 + hidden": ["single", "new"],
              "listed disease": ["single", "dual", "triple"],
              "expansion": ["expansion"]}   # known gene, own disease entry hidden (run_benchmark.py --expansion)
    print(f"{len(ids)} patients matched; {args[0]} -> {args[1]}" + (f" (naming line 0.{line})" if line else ""))
    eff = lambda d: np.mean([float(d[i]["total_cost"] or 0) for i in ids]) if "total_cost" in d[ids[0]] else float("nan")  # noqa: E731
    print(f"mean question effort (all patients): {eff(a):.1f} -> {eff(b):.1f}")
    for g, kinds in groups.items():
        sel = [i for i in ids if a[i]["kind"] in kinds]
        if not sel:
            continue
        for m, f in measures.items():
            if g not in only.get(m, (g,)):
                continue
            x = np.array([f(a[i]) for i in sel]); y = np.array([f(b[i]) for i in sel])
            lo, hi = ci(y - x)
            print(f"{g:12s} n={len(sel):3d}  {m:18s} {100 * x.mean():5.1f} -> {100 * y.mean():5.1f}  "
                  f"Δ {100 * (y - x).mean():+5.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]")


if __name__ == "__main__":
    main()
