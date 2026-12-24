"""Step 3: benchmark strategies on simulated single-cause, two-cause and new-disease patients.

Runs patients in parallel on all CPU cores (--workers). Results are identical whatever the
number of workers: every patient has its own fixed random seed.

Example:
  py scripts/run_benchmark.py --n 200 --dual 0.25 --holdout 0.2 --split dev --sim exam --out results/dev.csv
"""
import argparse
import csv
import os
import pickle
import sys
import time
import zlib
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.config import Config  # noqa: E402
from twentygenes.evidence import GeneEvidence  # noqa: E402
from twentygenes.genotype import synth_candidates  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.phenopackets_io import load_cases, usable_cases  # noqa: E402
from twentygenes.runner import STRATEGIES, run_case  # noqa: E402
from twentygenes.simulate import from_case, merge_cases  # noqa: E402


def split_of(case):
    """Split by GENE so tuning never sees the test genes. 0 = dev, 1 = test."""
    return "dev" if zlib.crc32(case.genes[0][0].encode()) % 2 == 0 else "test"


def load_all_cases(kb, kb_path, phenopackets):
    cache = os.path.join(os.path.dirname(os.path.abspath(kb_path)), "cases_cache.pkl")
    reader = os.path.join(ROOT, "twentygenes", "phenopackets_io.py")   # rebuild when the Case fields change
    if os.path.exists(cache) and os.path.getmtime(cache) > max(os.path.getmtime(kb_path), os.path.getmtime(reader)):
        with open(cache, "rb") as fh:
            return pickle.load(fh)
    cases = usable_cases(load_cases(phenopackets), kb)  # reading ~10k JSON files is slow, so do it once
    with open(cache, "wb") as fh:
        pickle.dump(cases, fh)
    return cases


# ---------------------------------------------------------------- worker process state
_W = {}


def _init_worker(kb_path, phenopackets, args):
    kb = Knowledge.load(kb_path)
    cases = load_all_cases(kb, kb_path, phenopackets)
    evidence = GeneEvidence.load(os.path.join(os.path.dirname(os.path.abspath(kb_path)), "evidence.pkl"))
    mm_db = {}  # matchmaker database: every published patient, by gene (like GeneMatcher)
    for c in cases:
        mm_db.setdefault(c.genes[0][0], []).append((c.case_id, kb.onto.implied(c.present)))
    sim_kb = Knowledge.load(args.sim_kb) if getattr(args, "sim_kb", "") else kb
    if args.exome != "none":
        from real_exomes import load_people
        from twentygenes.indicators import VariantTypes, load_variant_types
        from twentygenes.leakfree import paper_of
        _W["people"], _W["scores"], _W["rates"] = load_people(args.exome, args.split_people)
        if args.parents != "none":
            _W["trios"] = load_trios(args, make_config(args.set))
        types = load_variant_types(args.phenopackets, cache=os.path.join(ROOT, "data", "variant_types.pkl"))
        _W.update(types=types, vt=VariantTypes(cases, types, paper_of), paper_of=paper_of)
    _W.update(kb=kb, sim_kb=sim_kb, evidence=evidence, mm_db=mm_db, unknown_pool=sorted(evidence.all_genes()),
              cfg=make_config(args.set), args=args)


def make_config(overrides):
    """Config with --set name=value overrides, e.g. --set p_new_disease=0.25 organ_boost=4"""
    cfg = Config()
    for item in overrides or []:
        name, _, value = item.partition("=")
        if not hasattr(cfg, name):
            sys.exit(f"unknown setting {name}")
        cur = getattr(cfg, name)
        setattr(cfg, name, (value.lower() in ("1", "true", "yes")) if isinstance(cur, bool) else type(cur)(value))
    return cfg


def split_ranking(rated, cfg):
    """gene_rate_rank_only: extra run_case arguments. With rank_false_negative the ranking without it is logged too."""
    rankers = [(rated, cfg)]
    if cfg.rank_false_negative >= 0:
        rankers.append((rated, replace(cfg, asked_false_negative=cfg.rank_false_negative)))
    return dict(rankers=rankers, all_steps=[])


def add_parents_option(ap):
    ap.add_argument("--parents", choices=["none", "rank", "all"], default="none",
                    help="the patient's exome is a child of two real people (scripts/real_exomes.py trios) and the parents' "
                         "DNA is used to rank the genes (rank) or also to choose the questions (all). <out>_background.csv "
                         "is the ranking without the parents. Needs --exome real_am and the website's ranking settings")
    ap.add_argument("--origins", default="0.75,0.15,0.10", help="with --parents: share of true single-copy variants that "
                    "are new, from a healthy parent, or from a parent with the same illness")


def family_run(true_genes, types, sex, seed, scores, W, args, cfg):
    """--parents: (candidates that choose the questions, every candidate's symbol, extra run_case arguments)."""
    from real_exomes import family_candidates
    kb = W["kb"]
    recessive = {g for g, _ in true_genes if {m for d in kb.gene_diseases.get(g, []) for m in kb.inheritance[d]} == {"AR"}}
    alone, family = family_candidates(true_genes, types, sex, seed, W["trios"], scores, recessive,
                                      [float(x) for x in args.origins.split(",")])
    rank_cfg = replace(cfg, asked_false_negative=cfg.rank_false_negative)
    seen = {c.symbol: c for c in alone + family}
    return (family if args.parents == "all" else alone), list(seen.values()), dict(
        rankers=[(W["rates"].apply(c, cfg), rank_cfg) for c in (alone, family)], all_steps=[])


def load_trios(args, cfg):
    from real_exomes import TRIOS
    if args.exome != "real_am" or not args.split_people or not cfg.gene_rate_rank_only or cfg.rank_false_negative < 0:
        sys.exit("--parents needs --exome real_am --split-people and gene_rate_weight, gene_rate_rank_only, rank_false_negative")
    with open(TRIOS, "rb") as fh:
        return pickle.load(fh)


def with_asker(steps, split_runs):
    """(extra columns, steps) per scoring: a gene_rate_rank_only run also logs the scorings it is compared with."""
    if not split_runs:
        return [({}, steps)]
    names = ["default", "background"][:len(split_runs["all_steps"]) - 1] + ["ranking"]
    return [(dict(scores=n), s) for n, s in zip(names, split_runs["all_steps"])]


def write_rows(path, rows):
    """The CSV; the other scorings of a gene_rate_rank_only run go to <path>_default.csv and <path>_background.csv."""
    parts = {path: [r for r in rows if r.get("scores", "ranking") == "ranking"]}
    for name in ("default", "background"):
        parts[f"{os.path.splitext(path)[0]}_{name}.csv"] = [r for r in rows if r.get("scores") == name]
    for name, part in parts.items():
        if part or name == path:
            with open(name, "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in part for k in r)))  # strategies log different columns
                w.writeheader()
                w.writerows(part)


def run_patient(task):
    n, kind, group = task
    kb, evidence, mm_db, cfg, args = _W["kb"], _W["evidence"], _W["mm_db"], _W["cfg"], _W["args"]
    rows = []
    case_seed = args.seed * 100003 + n
    for strat in args.strategy_list:
        r = np.random.default_rng(case_seed)  # same patient, decoys and answers for every strategy
        skb = _W["sim_kb"]   # simulated answers may come from a different knowledge file (--sim-kb)
        sim = merge_cases(*group, skb, r, args.sim) if len(group) > 1 else from_case(group[0], skb, r, args.sim)
        cands = synth_candidates(sim.true_genes, kb, r, args.n_decoys, args.n_unknown, _W["unknown_pool"])
        vfit, split_runs, everyone = None, {}, None
        if args.exome != "none":
            from real_exomes import real_candidates
            types = {g: t for c in group for g, t in _W["types"].get(c.case_id, {}).items()}
            scores = {g: s for c in group for g, s in _W["scores"].get(c.case_id, {}).items()}
            if args.parents != "none":
                cands, everyone, split_runs = family_run(sim.true_genes, types, sim.sex, case_seed + 17, scores, _W, args, cfg)
            else:
                cands = real_candidates(sim.true_genes, types, sim.sex, case_seed + 17, _W["people"], scores)
            if cfg.gene_rate_weight > 0 and not split_runs:
                rated = _W["rates"].apply(cands, cfg)
                if cfg.gene_rate_rank_only:
                    split_runs = split_ranking(rated, cfg)
                else:
                    cands = rated
            papers = {_W["paper_of"](c) for c in group}
            vfit = _W["vt"].weigher(lambda p: p not in papers, cfg)
        own = set(sim.case_id.split("+"))
        mm_rng = np.random.default_rng(case_seed + 7)
        matchmaker = {}
        if args.mm_max > 0:
            for call in everyone or cands:
                others = [prof for cid, prof in mm_db.get(call.symbol, []) if cid not in own]
                if others:
                    pick = mm_rng.choice(len(others), size=min(args.mm_max, len(others)), replace=False)
                    matchmaker[call.symbol] = [others[k] for k in pick]
        hide = [g for g, _ in sim.true_genes] if kind == "new" else []
        hide_rows = sim.true_rows if kind == "expansion" else []   # only this disease entry: the gene stays known
        steps = run_case(sim, kb, cfg, strat, cands, r, args.n_initial, args.max_q, evidence=evidence,
                         matchmaker=matchmaker, hide_genes=hide, hide_rows=hide_rows, vclass_fit=vfit, **split_runs)
        for name, part in with_asker(steps, split_runs):
            rows += [dict(patient=n, case_id=sim.case_id, kind=kind, strategy=strat, age=sim.age_years, **name, **s) for s in part]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kb", default=os.path.join(ROOT, "data", "knowledge.pkl"))
    ap.add_argument("--phenopackets", default=os.path.join(ROOT, "data", "phenopackets"))
    ap.add_argument("--n", type=int, default=200, help="number of simulated patients")
    ap.add_argument("--sim-kb", default="", help="knowledge file the SIMULATED answers come from (default: --kb), "
                                                 "to change the model's knowledge without changing the patients")
    ap.add_argument("--dual", type=float, default=0.25, help="fraction that are two-cause patients")
    ap.add_argument("--triple", type=float, default=0.0, help="fraction that are three-cause patients")
    ap.add_argument("--holdout", type=float, default=0.0,
                    help="fraction of patients whose gene's disease is HIDDEN (leave-one-gene-out new-disease test)")
    ap.add_argument("--expansion", type=float, default=0.0,
                    help="extra patients (fraction of --n, added after the others) whose OWN disease entry is hidden "
                         "while their gene keeps its other known diseases (phenotypic-expansion test)")
    ap.add_argument("--split", choices=["dev", "test", "all"], default="dev")
    ap.add_argument("--sim", choices=["exam", "sparse", "closed"], default="exam",
                    help="how unrecorded features are answered (see twentygenes/simulate.py)")
    ap.add_argument("--strategies", default="twentygenes,random,pheno_only,static,no_age,no_pairs,no_new")
    ap.add_argument("--n-decoys", type=int, default=150,
                    help="decoy candidate genes per patient; raise it if top-1 is already high before any question")
    ap.add_argument("--n-unknown", type=int, default=100, help="extra decoys in genes with no known disease")
    ap.add_argument("--exome", choices=["none", "real", "real_am"], default="none",
                    help="real = a real person's candidate genes instead of simulated decoys (scripts/real_exomes.py "
                         "people); also needed for variant_class_weight; real_am = the same with missense variants scored by "
                         "AlphaMissense")
    ap.add_argument("--split-people", action="store_true",
                    help="half of the real people supply only gene background rates (gene_rate_weight), the other half "
                         "only candidate genes")
    add_parents_option(ap)
    ap.add_argument("--mm-max", type=int, default=2,
                    help="max other patients per gene in the matchmaker database (0 = no matchmaking)")
    ap.add_argument("--n-initial", type=int, default=3)
    ap.add_argument("--max-q", type=int, default=10)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1),
                    help="parallel processes (default: all cores but one)")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "run.csv"))
    ap.add_argument("--set", nargs="*", default=[], metavar="NAME=VALUE",
                    help="override settings from twentygenes/config.py for this run")
    args = ap.parse_args()
    if make_config(args.set).gene_rate_weight > 0 and not args.split_people:  # also fails early on a typo
        sys.exit("gene_rate_weight needs --exome real or real_am with --split-people")
    args.strategy_list = [s.strip() for s in args.strategies.split(",") if s.strip()]
    for s in args.strategy_list:
        if s not in STRATEGIES:
            sys.exit(f"unknown strategy {s}; choose from {list(STRATEGIES)}")

    t0 = time.time()
    kb = Knowledge.load(args.kb)
    cases = load_all_cases(kb, args.kb, args.phenopackets)
    if args.split != "all":
        cases = [c for c in cases if split_of(c) == args.split]
    print(f"usable cases in split '{args.split}': {len(cases)}")
    if len(cases) < 2:
        sys.exit("not enough cases")

    rng = np.random.default_rng(args.seed)
    n_dual = int(round(args.n * args.dual))
    n_hold = int(round(args.n * args.holdout))
    n_tri = int(round(args.n * args.triple))

    def distinct(k):   # k cases with k different causal genes
        while True:
            idx = rng.choice(len(cases), k, replace=False)
            if len({cases[i].genes[0][0] for i in idx}) == k:
                return [cases[i] for i in idx]

    plan = []
    for i in range(args.n):   # same order as before, so older seeds give the same patients
        if i < n_dual:
            plan.append((i, "dual", distinct(2)))
        elif i < n_dual + n_hold:
            plan.append((i, "new", [cases[int(rng.integers(len(cases)))]]))
        elif i < n_dual + n_hold + n_tri:
            plan.append((i, "triple", distinct(3)))
        else:
            plan.append((i, "single", [cases[int(rng.integers(len(cases)))]]))

    # phenotypic expansion: drawn after the others, so the first --n patients stay the same for a seed
    expandable = [c for c in cases
                  if len(kb.gene_diseases.get(c.genes[0][0], [])) >= 2
                  and 0 < len({kb.disease_index[d] for d in c.diseases if d in kb.disease_index}
                              & set(kb.gene_diseases[c.genes[0][0]])) < len(kb.gene_diseases[c.genes[0][0]])]
    for i in range(int(round(args.n * args.expansion))):
        plan.append((args.n + i, "expansion", [expandable[int(rng.integers(len(expandable)))]]))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    workers = max(1, min(args.workers, len(plan)))
    print(f"running {len(plan)} patients x {len(args.strategy_list)} strategies on {workers} process(es)")
    results = []
    if workers == 1:
        _init_worker(args.kb, args.phenopackets, args)
        for k, task in enumerate(plan):
            results.append(run_patient(task))
            if (k + 1) % 10 == 0:
                print(f"  {k + 1}/{len(plan)} patients  ({time.time() - t0:.0f}s)")
    else:
        with ProcessPoolExecutor(workers, initializer=_init_worker,
                                 initargs=(args.kb, args.phenopackets, args)) as pool:
            for k, rows in enumerate(pool.map(run_patient, plan, chunksize=1)):
                results.append(rows)
                if (k + 1) % 10 == 0:
                    print(f"  {k + 1}/{len(plan)} patients  ({time.time() - t0:.0f}s)")
    rows = [r for chunk in results for r in chunk]

    write_rows(args.out, rows)
    print(f"wrote {len(rows)} rows to {args.out} in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
