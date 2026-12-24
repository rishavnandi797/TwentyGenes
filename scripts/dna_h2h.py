"""Experiment 5 (pre-registered): leak-free head-to-head WITH DNA, Twenty Genes vs LIRICAL.

Same 200 dev patients as compare/dev_leakfree (all 200 papers removed from both tools' annotations).
Every patient gets one synthetic rare-variant VCF: their real variant(s) from the phenopacket plus
decoys drawn like a real exome (genes weighted by gnomAD v4.1 rare-variant counts). Both tools see
the same symptoms and the same variants; ClinVar is off for both. See PREREGISTRATION.md.

  py scripts/dna_h2h.py build       --run compare/dna_leakfree [--revel flat]
  py scripts/dna_h2h.py twentygenes --run compare/dna_leakfree
  py scripts/dna_h2h.py lirical     --run compare/dna_leakfree [--threads 2]
  py scripts/dna_h2h.py report      --run compare/dna_leakfree

Experiment 6 adds: --source (another leak-free patient set), --matched (Twenty Genes with matched
published patients and gene evidence, answers from half A of the other papers and matched patients
from half B), and report --run a,b (pooled sets) / --vs <name> (Twenty Genes variant vs another).

build        <run>/vcf/<patient>.vcf, <run>/variants.tsv (the same variants, for LIRICAL),
             <run>/manifest.csv, and copies of the first-visit / all-recorded symptom files
twentygenes  <run>/twentygenes/<arm>.tsv; also writes <run>/after_questions/<patient>.json (the
             15 answers Twenty Genes got) so LIRICAL can be given the same information
lirical      <run>/lirical/<arm>.tsv (genes ranked by their best disease)
report       <run>/results.md: top-1/3/10 per tool and arm, paired top-1 differences
"""
import argparse
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import replace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

ARMS = ("first_visit", "all_recorded", "after_questions")
SOURCE = os.path.join(ROOT, "compare", "dev_leakfree")
N_CODING, N_SYNONYMOUS = 350, 150
PAR_X = [(10001, 2781479), (155701383, 156030895)]
LOF_TERMS = ("frameshift_variant", "stop_gained", "splice_donor_variant", "start_lost")
# LIRICAL's Exomiser adapter (VariantEffectPathogenicityScore): pathogenicity per consequence;
# missense uses the predicted score (REVEL) when there is one
LIRICAL_PATH = {"frameshift_variant": 1.0, "stop_gained": 1.0, "splice_donor_variant": 1.0, "start_lost": 1.0,
                "inframe_deletion": 0.85, "splice_region_variant": 0.8, "synonymous_variant": 0.1}


# ----------------------------------------------------------------------------- build
def consequence_of(vd):
    """Sequence Ontology term for a phenopacket variationDescriptor (coarse, from its HGVS)."""
    from twentygenes.indicators import classify
    t = classify(vd)
    ex = {e.get("syntax"): e.get("value", "") for e in vd.get("expressions", [])}
    p, c = ex.get("hgvs.p", ""), ex.get("hgvs.c", "").split(":")[-1]
    if t == "missense":
        return "missense_variant"
    if t == "lof":
        if "fs" in p:
            return "frameshift_variant"
        if "Met1?" in p:
            return "start_lost"
        if "Ter" in p or "*" in p.split(":")[-1]:
            return "stop_gained"
        if re.search(r"[+-][12](\D|$)", c):
            return "splice_donor_variant"
        return "frameshift_variant"          # whole-gene / exon deletions: loss of function
    if re.search(r"p\.\(?[A-Z][a-z]{2}\d+=", p) or p.endswith("=)") or p.endswith("="):
        return "synonymous_variant"
    if re.search(r"del|ins|dup", p) or re.search(r"del|ins|dup", c):
        return "inframe_deletion"
    return "splice_region_variant"


def zygosity_of(vd):
    lab = ((vd.get("allelicState") or {}).get("label") or "").lower()
    if "homo" in lab:
        return "hom"
    if "hemi" in lab:
        return "hemi"
    return "het"


def phenopacket_index(ids):
    want, out = set(ids), {}
    for path in glob.glob(os.path.join(ROOT, "data", "phenopackets", "**", "*.json"), recursive=True):
        base = os.path.splitext(os.path.basename(path))[0]
        if base in want:
            out[base] = path
    if len(out) < len(want):   # file name differs from the id: read the ids
        for path in glob.glob(os.path.join(ROOT, "data", "phenopackets", "**", "*.json"), recursive=True):
            try:
                pid = json.load(open(path, encoding="utf-8")).get("id")
            except (OSError, ValueError):
                continue
            if pid in want and pid not in out:
                out[pid] = path
    return out


def true_variants(path, gene):
    pp = json.load(open(path, encoding="utf-8"))
    out = []
    for interp in pp.get("interpretations", []):
        for gi in interp.get("diagnosis", {}).get("genomicInterpretations", []):
            vd = gi.get("variantInterpretation", {}).get("variationDescriptor", {})
            sym = vd.get("geneContext", {}).get("symbol") or gi.get("gene", {}).get("symbol")
            if vd and sym and sym.upper() == gene.upper():
                out.append((consequence_of(vd), zygosity_of(vd)))
    return out


def gene_table():
    out = {}
    with open(os.path.join(ROOT, "data", "genes_hg38.tsv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s, e = int(r["cds_start"]), int(r["cds_end"])
            if e <= s:
                s, e = int(r["tx_start"]), int(r["tx_end"])
            out.setdefault(r["gene"].upper(), (r["chrom"], s, e))
    return out


def build(args):
    from twentygenes.indicators import gene_background, gnomad_counts
    SOURCE = args.source
    os.makedirs(args.run, exist_ok=True)
    for arm in ("first_visit", "all_recorded"):
        dst = os.path.join(args.run, arm)
        if not os.path.exists(dst):
            shutil.copytree(os.path.join(SOURCE, arm), dst)
    shutil.copy(os.path.join(SOURCE, "papers_removed.txt"), os.path.join(args.run, "papers_removed.txt"))
    with open(os.path.join(SOURCE, "manifest.csv"), encoding="utf-8") as fh:
        man = list(csv.DictReader(fh))
    genes = gene_table()
    counts = gnomad_counts(os.path.join(ROOT, "data", "gnomad.v4.1.constraint_metrics.tsv"))
    gbg = gene_background(counts)
    pool = sorted(g for g in counts if g.upper() in genes)
    w = np.array([counts[g][0] + counts[g][1] for g in pool], float)
    w = w / w.sum()
    paths = phenopacket_index([m["case_id"] for m in man])
    vdir = os.path.join(args.run, "vcf")
    os.makedirs(vdir, exist_ok=True)
    rows, lir = [], []
    skipped = 0
    for n, m in enumerate(man):
        pid, gene, male = m["patient"], m["gene"].upper(), m["sex"] == "MALE"
        rng = np.random.default_rng(args.seed * 1009 + n)
        tv = true_variants(paths[m["case_id"]], gene) if m["case_id"] in paths else []
        if not tv:
            skipped += 1
            continue
        chrom, s, e = genes.get(gene, ("1", 1_000_000 + n * 10_000, 1_000_000 + n * 10_000 + 3000))
        recs = []   # (chrom, pos, gene, consequence, zygosity, af or None, revel or None, is_true)
        used = set()

        def place(ch, a, b):
            for _ in range(50):
                pos = int(rng.integers(a, max(b, a + 1) + 1))
                if (ch, pos) not in used:
                    used.add((ch, pos))
                    return pos
            pos = max(p for c, p in used if c == ch) + 1 if any(c == ch for c, _ in used) else a
            used.add((ch, pos))
            return pos

        if len(tv) > 2:   # several alleles listed: keep the two most severe
            tv = sorted(tv, key=lambda t: (t[0] not in LOF_TERMS, t[0] != "missense_variant"))[:2]
        for cons, zyg in tv:
            af = None if rng.random() < 0.60 else float(10 ** rng.uniform(-6, -4))
            rv = None
            if cons == "missense_variant":
                rv = float(rng.beta(1.5, 4) if args.revel == "flat" else rng.beta(4, 1.8))
            recs.append((chrom, place(chrom, s, e), gene, cons, zyg, af, rv, 1))
        for k, kind in [(N_CODING, "coding"), (N_SYNONYMOUS, "syn")]:
            picks = rng.choice(len(pool), size=k, p=w)
            for i in picks:
                g = pool[i]
                if g.upper() == gene:
                    continue
                ch, a, b = genes[g.upper()]
                if kind == "syn":
                    cons = "synonymous_variant"
                else:
                    mix = gbg[g]
                    r = rng.random()
                    if r < mix["lof"]:
                        cons = LOF_TERMS[int(rng.integers(len(LOF_TERMS)))]
                    elif r < mix["lof"] + mix["missense"]:
                        cons = "missense_variant"
                    else:
                        cons = "inframe_deletion" if rng.random() < 0.5 else "splice_region_variant"
                zyg = "hom" if rng.random() < 0.05 else "het"
                af = None if rng.random() < 0.25 else float(10 ** rng.uniform(-5, -2))
                rv = float(rng.beta(1.5, 4)) if cons == "missense_variant" else None
                recs.append((ch, place(ch, a, b), g, cons, zyg, af, rv, 0))
        write_vcf(os.path.join(vdir, pid + ".vcf"), pid, recs, male)
        for ch, pos, g, cons, zyg, af, rv, is_true in recs:
            two = zyg in ("hom", "hemi") or (male and ch == "X" and not any(a <= pos <= b for a, b in PAR_X))
            path = rv if (cons == "missense_variant" and rv is not None) else LIRICAL_PATH.get(cons, 0.6)
            lir.append([pid, g, ch, pos, "A", "G", 2 if two else 1, 0.0 if af is None else 100 * af, f"{path:.4f}"])
        rows.append(dict(m, n_true_variants=len(tv), true_consequences="|".join(c for c, _ in tv),
                         true_zygosity="|".join(z for _, z in tv), n_variants=len(recs)))
        if (n + 1) % 50 == 0:
            print(f"  {n + 1}/{len(man)}", flush=True)
    with open(os.path.join(args.run, "variants.tsv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh, delimiter="\t")
        wr.writerow(["patient", "gene", "chrom", "pos", "ref", "alt", "alt_count", "freq_percent", "pathogenicity"])
        wr.writerows(lir)
    keep = list(rows[0])
    with open(os.path.join(args.run, "manifest.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=keep)
        wr.writeheader()
        wr.writerows(rows)
    with open(os.path.join(args.run, "settings.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(vars(args), n_coding=N_CODING, n_synonymous=N_SYNONYMOUS, skipped_no_variant=skipped), fh, indent=1)
    print(f"{len(rows)} patients written, {skipped} without a variant in the causal gene left out ({time.time() - T0:.0f}s)")


def write_vcf(path, sample, recs, male):
    order = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=TwentyGenes synthetic exome (scripts/dna_h2h.py)\n")
        fh.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
                 'Format: Allele|Consequence|SYMBOL|gnomADe_AF|REVEL">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n")
        for ch, pos, g, cons, zyg, af, rv, _ in sorted(recs, key=lambda r: (order.get(r[0], 99), r[1])):
            hemi_x = male and ch == "X" and not any(a <= pos <= b for a, b in PAR_X)
            gt = "1/1" if zyg in ("hom", "hemi") or hemi_x else "0/1"
            csq = "|".join(["G", cons, g, "" if af is None else f"{af:.3g}", "" if rv is None else f"{rv:.3f}"])
            fh.write(f"chr{ch}\t{pos}\t.\tA\tG\t50\tPASS\tCSQ={csq}\tGT\t{gt}\n")


# ----------------------------------------------------------------------------- Twenty Genes
def read_packet(path):
    p = json.load(open(path, encoding="utf-8"))
    s = p["subject"]
    iso = s.get("timeAtLastEncounter", {}).get("age", {}).get("iso8601duration", "")
    mm = re.match(r"P(\d+)Y(\d+)M", iso)
    age = None if not mm else int(mm[1]) + int(mm[2]) / 12
    pres = [f["type"]["id"] for f in p["phenotypicFeatures"] if not f.get("excluded")]
    exc = [f["type"]["id"] for f in p["phenotypicFeatures"] if f.get("excluded")]
    sex = s.get("sex") if s.get("sex") in ("MALE", "FEMALE") else None
    return p, age, sex, pres, exc


def write_ranks(fh_writer, pid, ranked):
    for k, (g, p) in enumerate(ranked, 1):
        fh_writer.writerow([pid, k, g, f"{p:.9g}"])


def run_twentygenes(args):
    from twentygenes.config import Config
    from twentygenes.knowledge import Knowledge
    from twentygenes.leakfree import Cohort, RawAnnotations
    from twentygenes.model import Belief
    from twentygenes.questions import choose_question
    from twentygenes.simulate import from_case
    from twentygenes.variants import annotate, gene_calls, read_vcf
    from run_benchmark import load_all_cases
    from compare_export import phenopacket
    kb_path = os.path.join(ROOT, "data", "knowledge.pkl")
    kb = Knowledge.load(kb_path)
    papers = set(open(os.path.join(args.run, "papers_removed.txt"), encoding="utf-8").read().split())
    raw = RawAnnotations(kb, os.path.join(ROOT, "data", "phenotype.hpoa"))
    kb_lf = kb.with_annotations(*raw.without_papers(papers))
    cases = load_all_cases(kb, kb_path, os.path.join(ROOT, "data", "phenopackets"))
    by_id = {c.case_id: c for c in cases}
    cohort = Cohort(cases, kb_lf)
    keep = lambda p: p not in papers  # noqa: E731   answers only from papers outside the removed set
    cfg = replace(Config(), use_age=True)
    evidence, mm = None, {}
    if args.matched:   # the model's full mechanics, split as in the published-patient benchmark
        from twentygenes.evidence import GeneEvidence
        from twentygenes.leakfree import paper_of
        evidence = GeneEvidence.load(os.path.join(ROOT, "data", "evidence.pkl"))
        for c in cases:
            mm.setdefault(c.genes[0][0], []).append((paper_of(c), kb.onto.implied(c.present)))
        keep = lambda p: p not in papers and pool_of(p) == "A"  # noqa: E731
    for k, v in (kv.split("=") for kv in args.set):
        cur = getattr(cfg, k)
        cfg = replace(cfg, **{k: (v.lower() in ("1", "true", "yes")) if isinstance(cur, bool) else type(cur)(v)})
    with open(os.path.join(args.run, "manifest.csv"), encoding="utf-8") as fh:
        man = list(csv.DictReader(fh))[:args.limit or None]
    out = os.path.join(args.run, args.name)
    aq = os.path.join(args.run, "after_questions" + ("" if args.name == "twentygenes" else "_" + args.name))
    os.makedirs(out, exist_ok=True)
    os.makedirs(aq, exist_ok=True)
    files = {arm: open(os.path.join(out, arm + ".tsv"), "w", newline="", encoding="utf-8") for arm in ARMS}
    writers = {arm: csv.writer(fh, delimiter="\t") for arm, fh in files.items()}
    for wr in writers.values():
        wr.writerow(["patient", "rank", "gene", "score"])
    t0 = time.time()
    for n, m in enumerate(man):
        pid = m["patient"]
        _, age, sex, first, _ = read_packet(os.path.join(args.run, "first_visit", pid + ".json"))
        _, _, _, pres, exc = read_packet(os.path.join(args.run, "all_recorded", pid + ".json"))
        variants = read_vcf(os.path.join(args.run, "vcf", pid + ".vcf"))
        annotate(variants, None, sex=sex)          # ClinVar off: no database
        calls, _ = gene_calls(variants, sex=sex)

        matchmaker = {}
        if args.matched:
            mm_rng = np.random.default_rng(args.seed * 100003 + n + 7)
            for call in calls:
                others = [prof for p, prof in mm.get(call.symbol, []) if p not in papers and pool_of(p) == "L"]
                if others:
                    pick = mm_rng.choice(len(others), size=min(2, len(others)), replace=False)
                    matchmaker[call.symbol] = [others[k] for k in pick]

        def belief():
            return Belief(kb_lf, cfg, calls, age, sex, allow_pairs=True, allow_new=True,
                          evidence=evidence, matchmaker=matchmaker)
        b = belief()
        for t in pres:
            b.set_answer(t, "yes")
        for t in exc:
            if t not in pres:
                b.set_answer(t, "no")
        b.update()
        write_ranks(writers["all_recorded"], pid, b.ranked_genes())
        b = belief()
        for t in first:
            b.set_answer(t, "yes")
        b.update()
        write_ranks(writers["first_visit"], pid, b.ranked_genes())
        case = by_id[m["case_id"]]
        sim = from_case(case, kb_lf, np.random.default_rng(args.seed * 100003 + n), args.answers)
        if args.answers == "cohort":
            sim.cohort = cohort.answerer(case.diseases, keep, prior=args.answer_prior)
        yes, no = set(), set()
        for k in range(1, args.max_q + 1):
            q, _ = choose_question(b, n_asked=k - 1)
            if q is None:
                break
            a = sim.answer(q)
            b.set_answer(q, a, asked=True)
            b.update()
            (yes if a == "yes" else no if a == "no" else set()).add(q)
        write_ranks(writers["after_questions"], pid, b.ranked_genes())
        with open(os.path.join(aq, pid + ".json"), "w", encoding="utf-8") as fh:
            json.dump(phenopacket(pid, sim, set(first) | yes, no, kb.onto), fh, indent=1)
        if (n + 1) % 20 == 0:
            print(f"  {n + 1}/{len(man)} ({time.time() - t0:.0f}s)", flush=True)
    for fh in files.values():
        fh.close()
    print(f"Twenty Genes done: {len(man)} patients in {time.time() - t0:.0f}s")


# ----------------------------------------------------------------------------- LIRICAL
def run_lirical(args):
    from compare_run import TOOLS, disease_genes, java
    from compare_run import read_packet as lir_packet
    home = os.path.join(TOOLS, "lirical", "lirical-cli-2.4.2")
    cp = os.pathsep.join([os.path.join(home, "lirical-cli-2.4.2.jar")] + sorted(glob.glob(os.path.join(home, "lib", "*.jar"))))
    out_dir = os.path.join(args.run, "lirical")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(args.run, "manifest.csv"), encoding="utf-8") as fh:
        pats = [r["patient"] for r in csv.DictReader(fh)]
    d2g = disease_genes()
    for arm in args.arms.split(","):
        t0 = time.time()
        jobs = os.path.join(out_dir, f"{arm}.jobs.tsv")
        with open(jobs, "w", encoding="utf-8") as fh:
            for pid in pats:
                f = os.path.join(args.run, arm, pid + ".json")
                if os.path.exists(f):
                    _, age, sex, pres, exc = lir_packet(f)
                    fh.write("\t".join([pid, age, sex, ",".join(pres), ",".join(exc)]) + "\n")
        raw = os.path.join(out_dir, f"{arm}.diseases.tsv")
        subprocess.run([java(), f"-Xmx{args.heap}", "-cp", cp, os.path.join(ROOT, "scripts", "lirical", "BatchGenotype.java"),
                        os.path.join(home, args.lirical_data), jobs, os.path.join(args.run, "variants.tsv"), raw,
                        str(args.threads)], check=True, stdout=subprocess.DEVNULL)
        ranked = {}
        with open(raw, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                lst = ranked.setdefault(r["patient"], {})
                for g in d2g.get(r["disease"], ()):
                    if g not in lst:      # rows come best first: the first score is the gene's best
                        lst[g] = float(r["posttest"])
        with open(os.path.join(out_dir, f"{arm}.tsv"), "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh, delimiter="\t")
            wr.writerow(["patient", "rank", "gene", "score"])
            for pid, genes in ranked.items():
                write_ranks(wr, pid, list(genes.items()))
        print(f"LIRICAL {arm}: {time.time() - t0:.0f}s", flush=True)


# ----------------------------------------------------------------------------- report
def pool_of(paper):
    """Half 'A' (answers) or 'L' (matched patients) of the papers, as in scripts/leakfree_benchmark.py."""
    import zlib
    return "A" if zlib.crc32((paper or "").encode()) % 2 == 0 else "L"


def read_ranks(path):
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = out.setdefault(r["patient"], {})
            g = r["gene"].upper()
            if g not in d:
                d[g] = float(r["score"])
    return out


def rank_of(scores, gene):
    """Rank of the true gene with ties counted AGAINST it (pre-registered); None = not listed."""
    if gene not in scores:
        return None
    s = scores[gene]
    return sum(v >= s for v in scores.values())   # includes the gene itself


def hits(lists, truth, pats, k):
    return np.array([1.0 if (r := rank_of(lists.get(p, {}), truth[p])) is not None and r <= k else 0.0 for p in pats])


def boot_ci(x, rng, b=4000):
    x = np.asarray(x, float)
    idx = rng.integers(len(x), size=(b, len(x)))
    return np.percentile(x[idx].mean(axis=1), [2.5, 97.5])


def report(args):
    rng = np.random.default_rng(0)
    runs = args.run.split(",")
    tg, other = args.name, args.vs
    truth, pats, L = {}, [], {}
    both = []
    for i, run in enumerate(runs):
        lir_genes = set()   # per run, so pooling doesn't widen the subset
        tag = f"{i}:" if len(runs) > 1 else ""   # patient ids repeat across sets
        with open(os.path.join(run, "manifest.csv"), encoding="utf-8") as fh:
            for m in csv.DictReader(fh):
                truth[tag + m["patient"]] = m["gene"].upper()
                pats.append(tag + m["patient"])
        for tool in (tg, other, "lirical"):
            for arm in ARMS:
                p = os.path.join(run, tool, arm + ".tsv")
                if os.path.exists(p):
                    r = read_ranks(p)
                    L.setdefault((tool, arm), {}).update({tag + k: v for k, v in r.items()})
                    if tool == "lirical":   # every gene LIRICAL can rank at all appears in its output
                        lir_genes |= set().union(*(set(d) for d in r.values()))
        both += [p for p in pats if p.startswith(tag) and truth[p] in lir_genes and p not in both]
    label = "LIRICAL" if other == "lirical" else other
    lines = [f"# DNA head-to-head, leak-free: {tg} vs {label} ({', '.join(runs)})", "",
             f"{len(pats)} patients ({len(both)} whose gene LIRICAL can link to a disease). "
             f"Top-k by gene; ties count against the true gene. Δ = {tg} minus {label}, paired, 95% bootstrap interval.", ""]
    comps = [("A1 first visit", ("first_visit", "first_visit")),
             ("A2 all recorded", ("all_recorded", "all_recorded")),
             ("A3 after questions (LIRICAL gets the same answers)", ("after_questions", "after_questions")),
             ("A4 Twenty Genes after questions vs LIRICAL all recorded", ("after_questions", "all_recorded"))]
    for title, subset in (("All patients", pats), ("Genes both tools can rank", both)):
        lines += [f"## {title} (n = {len(subset)})", "",
                  f"| Arm | {tg} top-1 | {label} top-1 | Δ top-1 [95% CI] | {tg} top-3 | {label} top-3 | {tg} top-10 | {label} top-10 |",
                  "|---|---|---|---|---|---|---|---|"]
        for name, (a_tg, a_li) in comps:
            if other != "lirical":
                a_li = a_tg
                if name.startswith("A4"):
                    continue
            if (tg, a_tg) not in L or (other, a_li) not in L:
                continue
            h = {k: (hits(L[tg, a_tg], truth, subset, k), hits(L[other, a_li], truth, subset, k)) for k in (1, 3, 10)}
            d = h[1][0] - h[1][1]
            lo, hi = boot_ci(d, rng)
            star = " *" if lo > 0 or hi < 0 else ""
            lines.append(f"| {name} | {100 * h[1][0].mean():.1f} | {100 * h[1][1].mean():.1f} | "
                         f"{100 * d.mean():+.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]{star} | "
                         f"{100 * h[3][0].mean():.1f} | {100 * h[3][1].mean():.1f} | "
                         f"{100 * h[10][0].mean():.1f} | {100 * h[10][1].mean():.1f} |")
        lines.append("")
    text = "\n".join(lines)
    print(text)
    out = args.out or os.path.join(runs[0], f"results_{tg}" + ("" if other == "lirical" else f"_vs_{other}") + ".md")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(text + "\n")


T0 = time.time()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["build", "twentygenes", "lirical", "report"])
    ap.add_argument("--run", default=os.path.join(ROOT, "compare", "dna_leakfree"))
    ap.add_argument("--seed", type=int, default=5)
    ap.add_argument("--revel", choices=["informative", "flat"], default="informative")
    ap.add_argument("--max-q", type=int, default=15)
    ap.add_argument("--name", default="twentygenes", help="output folder for Twenty Genes' ranks")
    ap.add_argument("--set", nargs="*", default=[], help="Twenty Genes config overrides, key=value")
    ap.add_argument("--arms", default=",".join(ARMS))
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--heap", default="4g")
    ap.add_argument("--lirical-data", default="data_leakfree")
    ap.add_argument("--limit", type=int, default=0, help="twentygenes: first N patients only (smoke test)")
    ap.add_argument("--source", default=SOURCE, help="build: the leak-free patient set to copy")
    ap.add_argument("--matched", action="store_true", help="twentygenes: matched published patients + gene evidence")
    ap.add_argument("--answers", choices=["cohort", "record"], default="cohort",
                    help="twentygenes: questions answered from other patients (cohort) or the own record only")
    ap.add_argument("--answer-prior", choices=["half", "general"], default="general",
                    help="as in leakfree_benchmark.py; half reproduces the results logged before 2026-12-24")
    ap.add_argument("--vs", default="lirical", help="report: compare --name with this tool or Twenty Genes variant")
    ap.add_argument("--out", default="", help="report: output file")
    args = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    {"build": build, "twentygenes": run_twentygenes, "lirical": run_lirical, "report": report}[args.cmd](args)


if __name__ == "__main__":
    main()
