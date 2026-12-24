"""Head-to-head comparison, part 3: score every tool on the same patients.

Reads <run>/manifest.csv (truth + Twenty Genes' ranks) and, for each other tool,
<run>/<tool>/<arm>.tsv with columns: patient, rank, gene (best first; written by compare_run.py).

  py scripts/compare_score.py compare/dev_exam

Gene rank = position among DISTINCT genes (a gene with three diseases counts once), with ties
counted at their expected position. A gene the tool never lists gets rank "not found". Confidence intervals: 2000 bootstrap
resamples of patients. "vs Twenty Genes" is a paired bootstrap of the difference in top-1, on the
same patients.
"""
import csv
import os
import sys

import numpy as np

ARMS = ("first_visit", "after_questions", "all_recorded")
ARM_TITLE = {"first_visit": "First visit: 3 symptoms",
             "after_questions": "After Twenty Genes' 15 questions (same answers given to every tool)",
             "all_recorded": "Every symptom in the publication"}


def read_ranks(path):
    """{patient: {gene: score}} (first = best score per gene)."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = out.setdefault(r["patient"], {})
            g = r["gene"].strip().upper()
            if g and g not in d:
                d[g] = float(r["score"]) if r.get("score") not in (None, "") else -float(r["rank"])
    return out


def tie_pos(scores, gene):
    """(genes scored higher, other genes with the SAME score), or None if not listed.
    Tools often give many genes the same score; ties are scored as if broken at random,
    since putting the true gene first among them would flatter the tool and last would be unfair."""
    if gene not in scores:
        return None
    s = scores[gene]
    return sum(v > s for v in scores.values()), sum(v == s for v in scores.values()) - 1


def hit_k(pos, k):
    """Chance the true gene is within the top k when ties are broken at random."""
    if pos is None:
        return 0.0
    better, tied = pos
    return float(min(1.0, max(0.0, (k - better) / (tied + 1))))


def recip(pos):
    if pos is None:
        return 0.0
    better, tied = pos
    return float(np.mean([1.0 / (better + j) for j in range(1, tied + 2)]))


def boot(x, rng, f=np.mean, b=2000):
    x = np.asarray(x, float)
    idx = rng.integers(len(x), size=(b, len(x)))
    v = np.array([f(x[i]) for i in idx])
    return np.percentile(v, [2.5, 97.5])


def summarize(poss, rng):
    res = {}
    for k in (1, 3, 10):
        hit = [hit_k(p, k) for p in poss]
        res[f"top{k}"] = (np.mean(hit), *boot(hit, rng))
    rr = [recip(p) for p in poss]
    res["mrr"] = (np.mean(rr), *boot(rr, rng))
    res["missing"] = float(np.mean([p is None for p in poss]))
    return res


def main():
    run = sys.argv[1]
    rng = np.random.default_rng(0)
    with open(os.path.join(run, "manifest.csv"), encoding="utf-8") as fh:
        man = list(csv.DictReader(fh))
    truth = {m["patient"]: m["gene"].upper() for m in man}
    pats = [m["patient"] for m in man]
    man_by = {m["patient"]: m for m in man}
    tools = sorted(d for d in os.listdir(run) if os.path.isdir(os.path.join(run, d)) and d not in ARMS)
    lists = {}   # (tool, arm) -> {patient: {gene: score}}
    for t in tools:
        for arm in ARMS:
            p = os.path.join(run, t, arm + ".tsv")
            if os.path.exists(p):
                lists[t, arm] = read_ranks(p)

    # diseases every tool has a symptom profile for (Exomiser's data is older than Twenty Genes')
    known_file = os.path.join(os.path.dirname(os.path.abspath(run)), "exomiser_diseases.csv")
    known = None
    if os.path.exists(known_file):
        with open(known_file, encoding="utf-8") as fh:
            known = {r["DISEASE_ID"] for r in csv.DictReader(fh)}
    subsets = [("All patients", set(pats))]
    if known is not None:
        subsets.append(("Only patients whose disease is in every tool's data",
                        {m["patient"] for m in man if any(d in known for d in m["disease"].split("|"))}))

    lines = [f"# Head-to-head: {run}", "",
             "Single-cause patients, one per gene. Each table uses only the patients every listed tool has output for.", ""]
    for title, keep in subsets:
        lines += [f"# {title}", ""]
        for arm in ARMS:
            have = [t for t in tools if (t, arm) in lists]
            sub = [p for p in pats if p in keep and all(p in lists[t, arm] for t in have)]
            if not sub:
                continue
            table = {"Twenty Genes": [tuple(int(x) for x in man_by[p].get(f"twentygenes_{arm}", man_by[p].get(f"nextclue_{arm}")).split(":"))
                                  if man_by[p].get(f"twentygenes_{arm}", man_by[p].get(f"nextclue_{arm}")) else None for p in sub]}
            for t in have:
                table[t] = [tie_pos(lists[t, arm][p], truth[p]) for p in sub]
            render(lines, f"{ARM_TITLE[arm]}  (n = {len(sub)})", table, rng)
    lines.append("Top-1 vs Twenty Genes: Twenty Genes' top-1 minus the tool's, on the same patients; + means Twenty Genes is ahead. "
                 "\\* the 95% interval excludes zero. Ties count as broken at random.")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(run, "results.md"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")


def render(lines, title, table, rng):
    lines += [f"## {title}", "",
              "| Tool | Top-1 | Top-3 | Top-10 | Mean reciprocal rank | Not listed | Top-1 vs Twenty Genes |",
              "|---|---|---|---|---|---|---|"]
    base = np.array([hit_k(p, 1) for p in table["Twenty Genes"]])
    for name, poss in table.items():
        s = summarize(poss, rng)
        cell = lambda k: f"{s[k][0]:.1%} [{s[k][1]:.0%}–{s[k][2]:.0%}]"
        if name == "Twenty Genes":
            diff = "–"
        else:
            d = base - np.array([hit_k(p, 1) for p in poss])
            lo, hi = boot(d, rng)
            diff = f"{d.mean():+.1%} [{lo:+.0%}, {hi:+.0%}]" + (" *" if lo > 0 or hi < 0 else "")
        lines.append(f"| {name} | {cell('top1')} | {cell('top3')} | {cell('top10')} | "
                     f"{s['mrr'][0]:.3f} | {s['missing']:.1%} | {diff} |")
    lines.append("")


if __name__ == "__main__":
    main()
