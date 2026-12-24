"""Leak-free experiments (see PREREGISTRATION.md).

  questions  Experiment 1: do Twenty Genes' questions help when the patient's own paper is removed
             from the knowledge and unrecorded symptoms are answered from OTHER patients?
  data       Experiment 2: does accuracy grow with the amount of patient data disease profiles
             are learned from (0 / 25 / 50 / 100% of a learning pool of papers)?

  py scripts/leakfree_benchmark.py questions --out results/leakfree_questions.csv
  py scripts/leakfree_benchmark.py data      --out results/data_amount.csv
  py scripts/leakfree_score.py results/leakfree_questions.csv results/data_amount.csv
"""
import argparse
import csv
import json
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from twentygenes.config import Config  # noqa: E402
from twentygenes.evidence import GeneEvidence  # noqa: E402
from twentygenes.genotype import synth_candidates  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.leakfree import Cohort, Demographics, RawAnnotations, learned_annotations, paper_of  # noqa: E402
from twentygenes.rarity import apply_disease_options  # noqa: E402
from twentygenes.pooling import Pooler  # noqa: E402
from twentygenes.indicators import (VariantTypes, background as vclass_background, gene_background,  # noqa: E402
                                 gnomad_counts, load_variant_types)
from twentygenes.runner import run_case  # noqa: E402
from twentygenes.simulate import from_case  # noqa: E402
from run_benchmark import (add_parents_option, family_run, load_all_cases, load_trios, split_of,  # noqa: E402
                           split_ranking, with_asker, write_rows)

FRACTIONS = (0.0, 0.25, 0.5, 1.0)


def pool_of(paper):
    """Experiment 2: 'A' (answers + test patients) or 'L' (learning), by a hash of the paper id."""
    return "A" if zlib.crc32((paper or "").encode()) % 2 == 0 else "L"


def learn_rank(paper):
    """Nested learning fractions: a paper is in fraction f if its rank < f."""
    return (zlib.crc32(("learn:" + (paper or "")).encode()) % 10000) / 10000.0


# ------------------------------------------------------------------ worker state
_W = {}


def _init(args):
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    cases = load_all_cases(kb, os.path.join(ROOT, "data", "knowledge.pkl"), os.path.join(ROOT, "data", "phenopackets"))
    cfg = replace(Config(), **args.overrides)
    raw = RawAnnotations(kb, os.path.join(ROOT, "data", "phenotype.hpoa"), cfg)
    if "default_freq" in args.overrides or "freq_shrink" in args.overrides:   # build-time: rebuild all
        kb = kb.with_annotations(*raw.without_papers([], diseases=list(kb.disease_index)))
    if cfg.text_annotations:   # symptoms named in Mondo definitions; kept by leave-one-paper-out
        from twentygenes.textmine import hpo_phrases, mine_definitions
        mined = mine_definitions(os.path.join(ROOT, "data", "disease_info.pkl"),
                                 hpo_phrases(os.path.join(ROOT, "data", "hp.obo"), kb.onto), set(kb.disease_index))
        changed = raw.add_text(mined, cfg.text_freq)
        kb = kb.with_annotations(*raw.without_papers([], diseases=changed))
    if cfg.orphanet_signs:     # Orphanet clinical signs onto OMIM entries; can't be removed by paper
        from twentygenes.orphanet import signs_for
        sg = signs_for(set(kb.disease_index), os.path.join(ROOT, "data", "orphanet", "en_product4.xml"),
                       os.path.join(ROOT, "data", "mondo.obo"))
        changed = raw.add_terms(sg, "ORPHA_SIGNS")
        print(f"Orphanet signs: {sum(len(v) for v in sg.values())} terms for {len(sg)} diseases, "
              f"{len(changed)} diseases gained new terms")
        kb = kb.with_annotations(*raw.without_papers([], diseases=changed))
    kb = apply_disease_options(kb, cfg, os.path.join(ROOT, "data"))   # extra diseases / rarity prior
    cohort = Cohort(cases, kb)
    evidence = GeneEvidence.load(os.path.join(ROOT, "data", "evidence.pkl"))
    mm = {}
    for c in cases:
        mm.setdefault(c.genes[0][0], []).append((paper_of(c), kb.onto.implied(c.present)))
    pooler = Pooler(kb, cfg, os.path.join(ROOT, "data", "mondo.obo"))
    if pooler.active:   # subtype pooling (twentygenes/pooling.py); redone per patient after paper removal
        _W.update(pooler=pooler, kb_pooled=pooler.apply(kb))
    if cfg.variant_class_weight > 0 or args.exome != "none":   # variant types (twentygenes/indicators.py)
        vtypes = load_variant_types(os.path.join(ROOT, "data", "phenopackets"),
                                    cache=os.path.join(ROOT, "data", "variant_types.pkl"))
        _W.update(vtypes=vtypes)
        if cfg.variant_class_weight > 0:
            _W.update(vt=VariantTypes(cases, vtypes, paper_of))
    if args.exome.startswith("real"):
        from real_exomes import load_people
        _W["people"], _W["scores"], _W["rates"] = load_people(args.exome, args.split_people)
    if args.parents != "none":
        _W["trios"] = load_trios(args, cfg)
    if args.exome == "gnomad" or cfg.variant_class_bg == "gene":
        counts = gnomad_counts(os.path.join(ROOT, "data", "gnomad.v4.1.constraint_metrics.tsv"))
        _W.update(gene_bg=gene_background(counts),
                  exome_weight={g: lof + mis for g, (lof, mis) in counts.items()})
    _W.update(kb=kb, raw=raw, cohort=cohort, evidence=evidence, mm=mm, args=args, cfg=cfg,
              demo=Demographics(cases),
              unknown_pool=sorted(evidence.all_genes()))
    if args.experiment == "data":
        papers = {paper_of(c) for c in cases}
        L = {p for p in papers if pool_of(p) == "L"}
        _W["L"] = L
        _W["kb_f"] = {}
        for f in FRACTIONS:
            Lf = {p for p in L if learn_rank(p) < f}
            _W["kb_f"][f] = kb.with_annotations(*learned_annotations(kb, raw, cohort, set(), L, Lf))
            _W[f"Lf{f}"] = Lf


def run_patient(task):
    n, case = task
    W, args = _W, _W["args"]
    kb, raw, cohort, cfg = W["kb"], W["raw"], W["cohort"], W["cfg"]
    paper = paper_of(case)
    if args.experiment == "questions":
        # the patient's paper is removed from symptom AND onset annotations (onset matters once
        # medical history is used; it also shapes the age-aware symptom probabilities)
        kbp = kb.with_annotations(*raw.without_papers([paper]))
        arms = {"hpo": kbp.with_onsets(raw.onsets_without([paper])) if args.onset_leakfree else kbp}
        keep = lambda p: p != paper  # noqa: E731
        if args.matchmaker.startswith("split"):   # answers only from half A of the other papers
            keep = lambda p: p != paper and pool_of(p) == "A"  # noqa: E731
        strategies = args.strategy_list
    else:
        arms = {}
        touched = raw.by_ref.get(paper, set())
        for f in FRACTIONS:
            ann, nots = learned_annotations(kb, raw, cohort, {paper}, W["L"], W[f"Lf{f}"], only=touched)
            arms[f"learn{int(f * 100)}"] = W["kb_f"][f].with_annotations(ann, nots)
        arms["hpo"] = kb.with_annotations(*raw.without_papers([paper]))
        keep = lambda p: p != paper and pool_of(p) == "A"  # noqa: E731
        strategies = ["pheno_only", "pheno_static"]
    answer_p = cohort.answerer(case.diseases, keep, unmentioned_weight=args.unmentioned_weight, prior=args.answer_prior)
    demo = W["demo"].weigher(case.sex, case.age_years, getattr(case, "deceased", None), keep, cfg)
    n_cohort = len(cohort.patients(case.diseases, keep))
    rows = []
    seed = args.seed * 100003 + n
    vfit = None
    if "vt" in W:   # learned from every OTHER paper (variant types aren't simulated answers)
        vfit = W["vt"].weigher(lambda p: p != paper, cfg, W.get("gene_bg"))
    for arm, kbp in arms.items():
        true_rows = [kbp.disease_index[d] for d in case.diseases if d in kbp.disease_index]
        left = int(kbp.F[true_rows].nnz) if true_rows else 0
        kb_model = kbp
        if "pooler" in W and arm == "hpo":   # borrow only after the patient's paper is gone
            touched = [kbp.disease_index[d] for d in raw.by_ref.get(paper, ()) if d in kbp.disease_index]
            kb_model = W["pooler"].apply(kbp, W["kb_pooled"], touched)
        for strat in strategies:
            r = np.random.default_rng(seed)
            sim = from_case(case, kbp, r, "cohort")
            sim.cohort = answer_p
            vkw = {}
            if vfit is not None or args.exome != "none":
                # decoy variant types: the model's fixed mix (as in Experiment 3), --decoy-types,
                # or each gene's gnomAD mix (--exome gnomad)
                mix = (dict(zip(("lof", "missense", "other"), [float(x) for x in args.decoy_types.split(",")]))
                       if args.decoy_types else vclass_background(cfg))
                vkw = dict(true_vclass=W["vtypes"].get(case.case_id, {}), vclass_bg=mix,
                           vclass_rng=np.random.default_rng(seed + 13))
                if args.exome == "gnomad":
                    vkw["exome"] = dict(weight=W["exome_weight"], types=W["gene_bg"], type_scores=args.type_scores)
                elif args.type_scores:
                    vkw["exome"] = dict(weight={}, types={}, type_scores=True)
            cands = synth_candidates(sim.true_genes, kbp, r, args.n_decoys, args.n_unknown, W["unknown_pool"], **vkw)
            split_runs, everyone = {}, None
            if args.exome.startswith("real"):
                from real_exomes import real_candidates
                own = W["vtypes"].get(case.case_id, {}), sim.sex, seed + 17
                scores = W["scores"].get(case.case_id, {})
                if args.parents != "none":
                    cands, everyone, split_runs = family_run(sim.true_genes, *own, scores, W, args, cfg)
                else:
                    cands = real_candidates(sim.true_genes, *own, W["people"], scores)
                if cfg.gene_rate_weight > 0 and not split_runs:
                    rated = W["rates"].apply(cands, cfg)
                    if cfg.gene_rate_rank_only:
                        split_runs = split_ranking(rated, cfg)
                    else:
                        cands = rated
            mm_rng = np.random.default_rng(seed + 7)
            matchmaker = {}
            # --matchmaker disjoint: never match to a patient whose record also simulates this
            # patient's answers (otherwise a question taken from a matched profile is answered by
            # that same profile); off: no matched patients at all
            # split: answers from half A of the papers, matched patients only from half B (every gene);
            # split_any: matched patients from any other paper; split_off: none
            banned = {paper} | ({p for p, _, _ in cohort.patients(case.diseases, keep)}
                                if args.matchmaker == "disjoint" else set())
            only_b = args.matchmaker == "split"
            for call in ((everyone or cands) if args.matchmaker not in ("off", "split_off") else []):
                others = [prof for p, prof in W["mm"].get(call.symbol, [])
                          if p not in banned and (not only_b or pool_of(p) == "L")]
                if others:
                    pick = mm_rng.choice(len(others), size=min(2, len(others)), replace=False)
                    matchmaker[call.symbol] = [others[k] for k in pick]
            steps = run_case(sim, kb_model, cfg, strat, cands, r, args.n_initial, args.max_q, evidence=W["evidence"],
                             matchmaker=matchmaker, demo=demo, vclass_fit=vfit, **split_runs)
            for name, part in with_asker(steps, split_runs):
                rows += [dict(patient=n, case_id=case.case_id, paper=paper, arm=arm, strategy=strat, n_cohort=n_cohort,
                              true_annotations_left=left, true_disease="|".join(case.diseases), **name, **s) for s in part]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment", choices=["questions", "data"])
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--seed", type=int, default=None, help="default 21 (questions) / 22 (data), as pre-registered")
    ap.add_argument("--strategies", default="pheno_only,pheno_random,pheno_static,twentygenes,random,static")
    ap.add_argument("--n-decoys", type=int, default=150)
    ap.add_argument("--n-unknown", type=int, default=100)
    ap.add_argument("--n-initial", type=int, default=3)
    ap.add_argument("--max-q", type=int, default=15)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--out", required=True)
    ap.add_argument("--set", nargs="*", default=[], help="Config overrides key=value (exploratory runs only)")
    ap.add_argument("--onset-leakfree", action="store_true",
                    help="also remove the patient's paper from disease ONSET annotations (needed with use_history)")
    ap.add_argument("--max-patients", type=int, default=None, help="only the first N patients of the plan")
    ap.add_argument("--exclude", nargs="*", default=[],
                    help="earlier result files whose patients must not be drawn again")
    ap.add_argument("--unmentioned-weight", type=float, default=0.5,
                    help="simulated answers: a symptom another patient's paper didn't mention counts as this "
                         "much of an absence (0.5 pre-registered; 0 = only recorded present/excluded count, "
                         "and a symptom nobody recorded either way is answered 'unknown')")
    ap.add_argument("--answer-prior", choices=["half", "general"], default="general",
                    help="simulated answers when few other patients inform them: one patient with the symptom's rate "
                         "among all published patients (general), or half a patient with chance 50%% (half: every "
                         "result logged before 2026-12-24, says yes too often)")
    ap.add_argument("--exome", choices=["none", "uniform", "gnomad", "real", "real_am"], default="none",
                    help="decoy simulation (Experiment 4): none = as before; uniform = every decoy gets a "
                         "variant type from --decoy-types; gnomad = decoy genes drawn by how many rare variants "
                         "gnomAD sees in them, with each gene's own variant-type mix; real = a real "
                         "person's candidate genes (scripts/real_exomes.py people); real_am = the same with "
                         "missense variants scored by AlphaMissense")
    ap.add_argument("--split-people", action="store_true",
                    help="half of the real people supply only gene background rates (gene_rate_weight), the other half "
                         "only candidate genes")
    add_parents_option(ap)
    ap.add_argument("--decoy-types", default="", help="lof,missense,other shares for decoys (default: the "
                    "model's variant_class_bg)")
    ap.add_argument("--type-scores", action="store_true",
                    help="variant scores depend on the variant type, as in a real pipeline")
    ap.add_argument("--matchmaker", choices=["any", "disjoint", "off", "split", "split_any", "split_off"],
                    default="any",
                    help="matched patients: any other paper (default, as before), none of the papers that "
                         "simulate the answers (disjoint), or none (off). split*: answers come only from "
                         "half A of the papers; matched patients from half B (split), any paper (split_any) "
                         "or none (split_off)")
    args = ap.parse_args()
    args.overrides = {}
    for kv in args.set:
        k, v = kv.split("=")
        cur = getattr(Config(), k)
        args.overrides[k] = (v.lower() in ("1", "true", "yes")) if isinstance(cur, bool) else type(cur)(v)
    if args.overrides.get("gene_rate_weight") and not args.split_people:
        sys.exit("gene_rate_weight needs --exome real or real_am with --split-people")
    if args.seed is None:
        args.seed = 21 if args.experiment == "questions" else 22
    args.strategy_list = [s.strip() for s in args.strategies.split(",") if s.strip()]

    t0 = time.time()
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    cases = load_all_cases(kb, os.path.join(ROOT, "data", "knowledge.pkl"), os.path.join(ROOT, "data", "phenopackets"))
    cohort = Cohort(cases, kb)
    elig, used = [], set()
    for path in args.exclude:
        with open(path, encoding="utf-8") as fh:
            used |= {r["case_id"] for r in csv.DictReader(fh)}
    for c in cases:
        if len(c.genes) != 1 or split_of(c) != "dev" or c.case_id in used:
            continue
        p = paper_of(c)
        if args.experiment == "data" and pool_of(p) != "A":
            continue
        split = args.experiment == "data" or args.matchmaker.startswith("split")
        keep = (lambda q, p=p: q != p and pool_of(q) == "A") if split else (lambda q, p=p: q != p)
        if cohort.patients(c.diseases, keep):
            elig.append(c)
    by_gene = {}
    for c in elig:
        by_gene.setdefault(c.genes[0][0], []).append(c)
    rng = np.random.default_rng(args.seed)
    genes = sorted(by_gene)
    pick = rng.choice(len(genes), size=min(args.n, len(genes)), replace=False)
    plan = [(i, by_gene[genes[g]][int(rng.integers(len(by_gene[genes[g]])))]) for i, g in enumerate(pick)]
    if args.max_patients:
        plan = plan[:args.max_patients]
    print(f"{len(elig)} eligible cases over {len(genes)} genes; running {len(plan)} patients "
          f"on {args.workers} process(es)", flush=True)

    # resumable: each finished patient is appended to <out>.partial.jsonl; a rerun with the same
    # arguments skips them (a worker can die when memory runs low)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    partial = args.out + ".partial.jsonl"
    results, done = [], set()
    if os.path.exists(partial):
        with open(partial, encoding="utf-8") as fh:
            for line in fh:
                rows = json.loads(line)
                results.extend(rows)
                done.add(rows[0]["patient"] if rows else None)
        print(f"resuming: {len(done)} patients already done", flush=True)
    todo = [t for t in plan if t[0] not in done]
    if todo:
        with ProcessPoolExecutor(min(args.workers, len(todo)), initializer=_init, initargs=(args,)) as pool, \
                open(partial, "a", encoding="utf-8") as log:
            for k, rows in enumerate(pool.map(run_patient, todo, chunksize=1)):
                results.extend(rows)
                log.write(json.dumps(rows) + "\n")
                log.flush()
                if (k + 1) % 10 == 0:
                    print(f"  {k + 1}/{len(todo)} patients ({time.time() - t0:.0f}s)", flush=True)
    write_rows(args.out, results)
    os.remove(partial) if os.path.exists(partial) else None
    print(f"wrote {len(results)} rows to {args.out} in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
