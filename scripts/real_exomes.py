"""Experiment 20: Twenty Genes on real people's exomes instead of simulated decoys. Everything runs locally.

  py scripts/real_exomes.py prep       one table of the background exomes' variants with 1000 Genomes allele
                                       counts, gene and consequence (data/real_exomes/table.pkl)
  py scripts/real_exomes.py build      the 355 dev head-to-head patients (compare/dna_leakfree*): same symptoms
                                       and true variants, decoys replaced by a real exome -> compare/dna_real*
  py scripts/real_exomes.py score --set main|recent --shard k/n --out F
  py scripts/real_exomes.py single     the two real patients (RLIM, SEPSECS)
  py scripts/real_exomes.py people     candidate genes of every background person, for the --exome real option of
                                       run_benchmark.py and leakfree_benchmark.py (Experiment 21)
  py scripts/real_exomes.py alphamissense   AlphaMissense scores for the background exomes' and the published patients'
                                       own missense variants, for --exome real_am (Experiment 23). Needs
                                       data/alphamissense/AlphaMissense_hg38.tsv.gz (Zenodo 10813168); then people --am
  py scripts/real_exomes.py trios      children made from pairs of those people, for --parents (Experiment 27)
  py scripts/real_exomes.py bench A B [C D ...]  compare pairs of leakfree_benchmark.py runs, by variant type
                                       (Experiments 21 and 22)
  py scripts/real_exomes.py report F [F ...]

Input (data/real_exomes/): postcutoff/x = Zenodo 22967674 (vcfs.tar + repository_snapshot, unpacked),
kg = the 1000 Genomes GRCh38 sites file. See PREREGISTRATION.md, Experiment 20.
"""
import argparse
import csv
import glob
import gzip
import json
import os
import pickle
import shutil
import subprocess
import sys
import time
from dataclasses import replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
DATA = os.path.join(ROOT, "data", "real_exomes")
CASES = os.path.join(DATA, "postcutoff", "x", "vcf")
COHORT = os.path.join(DATA, "postcutoff", "x", "openscientist-rare-disease-benchmark", "cohort")
TABLE = os.path.join(DATA, "table.pkl")
MAX_AF = 0.05            # more common variants can't reach the score threshold
SETS = (("dna_leakfree", "dna_real"), ("dna_leakfree2", "dna_real2"))
ARMS = ("first_visit", "all_recorded")
VARIANTS = {"default": {}, "vclass": dict(variant_class_weight=1.0, variant_class_bg="auto"),
            "tau05": dict(pheno_temperature=0.5), "nocap": {},     # nocap: every candidate gene, not the best 500
            "boost": dict(variant_class_weight=1.0, variant_class_bg="auto", variant_class_boost_only=True),
            "boost05": dict(variant_class_weight=0.5, variant_class_bg="auto", variant_class_boost_only=True)}


def answers():
    with open(os.path.join(COHORT, "answers.csv"), encoding="utf-8") as fh:
        return {r["case_id"]: r for r in csv.DictReader(fh)}


def inserted(row):
    """Keys of the case's own disease variants, e.g. '19-797498-A-C:heterozygous;...'."""
    return {tuple(v.split(":")[0].split("-", 3)) for v in row["variants"].split(";") if v}


def genotypes(path):
    """[(key, number of alt alleles)] of one single-sample VCF; key = (chrom, pos, ref, alt) as text."""
    out = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c, p, _, r, a, _, _, _, _, gt = line.rstrip("\n").split("\t")
            out.append(((c[3:], p, r, a), gt.count("1")))
    return out


def annotate_file(keys, mode_args, tmp):
    """Run scripts/lirical/AnnotateVariants.java on keys; returns its output rows."""
    from compare_run import TOOLS, java
    home = os.path.join(TOOLS, "lirical", "lirical-cli-2.4.2")
    src, dst = tmp + ".in.tsv", tmp + ".out.tsv"
    with open(src, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines("\t".join(k) + "\n" for k in keys)
    subprocess.run([java(), "-Xmx1500m", "-cp", os.path.join(home, "lib", "*"),
                    os.path.join(ROOT, "scripts", "lirical", "AnnotateVariants.java"), mode_args[0],
                    *[os.path.join(home, "data", f) for f in mode_args[1:]], src, dst], check=True)
    with open(dst, encoding="utf-8") as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def gene_effects(keys):
    """{variant: (gene, consequence)}: RefSeq, or Ensembl where RefSeq finds no protein-coding gene (its file
    lacks some, e.g. PTCH1). Old gene symbols (GBA) become the current ones (GBA1) by position."""
    from twentygenes.variants import SEVERITY
    tmp = os.path.join(DATA, "table")
    run = lambda ks, f: {tuple(r[:4]): (r[4], vep_term(r[5])) for r in annotate_file(ks, ("annotate", f), tmp)}  # noqa: E731
    out = run(keys, "hg38_refseq_curated.ser")
    outside = ("intergenic", "upstream", "downstream", "non_coding")
    again = [k for k in keys if k not in out or out[k][1].startswith(outside)]
    for k, v in run(again, "hg38_ensembl.ser").items():
        if k not in out or SEVERITY.get(v[1], 999) < SEVERITY.get(out[k][1], 999):
            out[k] = v
    with open(os.path.join(ROOT, "data", "genes_hg38.tsv"), encoding="utf-8") as fh:
        genes = list(csv.DictReader(fh, delimiter="\t"))
    current, seen, spans = {g["gene"] for g in genes}, {v[0] for v in out.values()}, {}
    for g in genes:
        if g["gene"] not in seen:        # never named by the transcript files: maybe under an older symbol
            spans.setdefault(g["chrom"], []).append((int(g["tx_start"]), int(g["tx_end"]), g["gene"]))
    renamed = {}
    for k, (g, cons) in out.items():
        if g not in current and not cons.startswith(outside):
            hit = [n for a, b, n in spans.get(k[0], ()) if a < int(k[1]) <= b]
            if len(hit) == 1:
                renamed.setdefault(g, {}).setdefault(hit[0], []).append(k)
    names = {g: max(h, key=lambda n: len(h[n])) for g, h in renamed.items()}
    print(f"{len(again)} variants also looked up in Ensembl, {len(names)} gene symbols updated", flush=True)
    return {k: (names.get(g, g), cons) for k, (g, cons) in out.items()}


def in_house_counts(ans):
    """(all variants, {variant: alt alleles over all exomes}, number of exomes), without the inserted variants."""
    want, copies, paths = set(), {}, sorted(glob.glob(os.path.join(CASES, "*.vcf.gz")))
    for path in paths:
        own = inserted(ans[os.path.basename(path)[:-len(".vcf.gz")]])
        for k, n in genotypes(path):
            want.add(k)
            if k not in own:
                copies[k] = copies.get(k, 0) + n
    return want, copies, len(paths)


def vep_term(term):
    """Jannovar's consequence term in VEP's vocabulary."""
    if term.startswith("frameshift"):
        return "frameshift_variant"
    if term.startswith("non_coding_transcript_intron"):
        return "non_coding_transcript_variant"
    return "intron_variant" if "intron" in term else term.replace("UTR_exon", "UTR")


def allele_counts(want):
    """{key: (AC, AN)} from the 1000 Genomes sites file for the wanted keys."""
    out = {}
    pos = {k[0] + "\t" + k[1] for k in want}
    with gzip.open(glob.glob(os.path.join(DATA, "kg", "*.sites.vcf.gz"))[0], "rt") as fh:
        for line in fh:
            i = line.find("\t", line.find("\t") + 1)
            if line[:i] not in pos:
                continue
            f = line.split("\t", 8)
            k = (f[0], f[1], f[3], f[4])
            if k in want:
                info = dict(x.split("=") for x in f[7].split(";") if "=" in x)
                out[k] = (int(info["AC"]), int(info["AN"]))
    return out


def prep(_):
    t0 = time.time()
    ans = answers()
    want, copies, people = in_house_counts(ans)
    for r in ans.values():
        want |= {k for k in inserted(r) if len(k) == 4}
    print(f"{len(want)} different variants ({time.time() - t0:.0f}s)", flush=True)
    ac = allele_counts(want)
    print(f"{len(ac)} have a 1000 Genomes count ({time.time() - t0:.0f}s)", flush=True)
    # the sites file leaves some common variants out: count those in these exomes instead
    ac.update({k: (n, 2 * people) for k, n in copies.items() if k not in ac})
    rare = sorted(k for k in want if k not in ac or ac[k][0] / ac[k][1] <= MAX_AF + 0.001)
    table = {k: (*v, *ac.get(k, (0, 0))) for k, v in gene_effects(rare).items()}
    with open(TABLE, "wb") as fh:
        pickle.dump(table, fh)
    print(f"{len(rare)} rare, {len(table)} annotated ({time.time() - t0:.0f}s)")


def background(path, table, drop):
    """A real person's rare variants: [(chrom, pos, ref, alt, gene, consequence, copies, AF or None)]. The
    person is in 1000 Genomes, so their own alleles are taken out of the frequency."""
    out = []
    for k, n in genotypes(path):
        if k in drop or k not in table or n == 0:
            continue
        gene, cons, ac, an = table[k]
        rest = ac - n
        af = rest / (an - 2) if an and rest > 0 else None
        if af is None or af <= MAX_AF:
            out.append((*k, gene, cons, n, af))
    return out


def write_vcf(path, sample, recs, parents=None):
    """recs as background(); same layout as scripts/dna_h2h.py. parents {variant: (mother's, father's copies)}: a
    family VCF with two more samples."""
    order = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write('##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from '
                 'Ensembl VEP. Format: Allele|Consequence|SYMBOL|gnomADe_AF|REVEL">\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
                 + ("\tmother\tfather\n" if parents is not None else "\n"))
        for c, p, r, a, g, cons, n, af in sorted(recs, key=lambda x: (order.get(x[0], 99), int(x[1]))):
            allele = a if len(r) == len(a) else (a[1:] or "-")
            fh.write(f"chr{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\tCSQ={allele}|{cons}|{g}|{'' if af is None else f'{af:.3g}'}|"
                     + (f"\tGT\t{GT[min(n, 2)]}\n" if parents is None else
                        "\tGT:DP\t" + "\t".join(GT[x] + ":30" for x in (min(n, 2), *parents[c, p, r, a])) + "\n"))


def load_calls(path, sex, max_genes=500, am=None, parents=None):
    """Gene calls without REVEL or ClinVar; each call also gets its best variant's type. am {variant: AlphaMissense
    score} stands in for REVEL (same 0-1 scale and conversion). parents: the parents' health, for a family VCF."""
    from twentygenes.variants import LOF, MISSENSE, annotate, gene_calls, read_vcf
    vs = read_vcf(path, **(dict(mother="mother", father="father") if parents else {}))
    annotate(vs, None, sex=sex)
    for v in vs:
        v.revel = am.get((v.chrom.removeprefix("chr"), str(v.pos), v.ref, v.alt)) if am else None
    calls, details = gene_calls(vs, sex=sex, max_genes=max_genes, parents=parents)
    for c in calls:
        cons = details[c.symbol][0]["consequence"]
        c.vclass = "lof" if cons in LOF else "missense" if cons in MISSENSE else "other"
    return calls


def build(_):
    from dna_h2h import LIRICAL_PATH
    with open(TABLE, "rb") as fh:
        table = pickle.load(fh)
    ans = answers()
    with open(os.path.join(COHORT, "background_assignment.csv"), encoding="utf-8") as fh:
        people = {}
        for r in csv.DictReader(fh):
            if os.path.exists(os.path.join(CASES, r["case_id"] + ".vcf.gz")):
                people.setdefault(r["sample_sex"].upper(), []).append(r["case_id"])
    rng = np.random.default_rng(20)
    turn = {s: list(rng.permutation(ids)) for s, ids in people.items()}
    used = {s: 0 for s in turn}
    for src, dst in SETS:
        src, dst = os.path.join(ROOT, "compare", src), os.path.join(ROOT, "compare", dst)
        os.makedirs(os.path.join(dst, "vcf"), exist_ok=True)
        for arm in ARMS:
            shutil.copytree(os.path.join(src, arm), os.path.join(dst, arm), dirs_exist_ok=True)
        shutil.copy(os.path.join(src, "papers_removed.txt"), dst)
        with open(os.path.join(src, "manifest.csv"), encoding="utf-8") as fh:
            man = list(csv.DictReader(fh))
        lir, sizes = [], []
        for m in man:
            pid, gene = m["patient"], m["gene"].upper()
            sex = "MALE" if m["sex"] == "MALE" else "FEMALE"
            person = turn[sex][used[sex] % len(turn[sex])]
            used[sex] += 1
            recs = background(os.path.join(CASES, person + ".vcf.gz"), table, inserted(ans[person]))
            sizes.append(len(recs))
            with open(os.path.join(src, "vcf", pid + ".vcf"), encoding="utf-8") as fh:
                for line in fh:   # the simulated decoys never use the true gene, so its records are the true ones
                    f = line.rstrip("\n").split("\t")
                    if line[0] == "#":
                        continue
                    _, cons, g, af, _ = f[7][4:].split("|")
                    if g.upper() == gene:
                        recs.append((f[0][3:], f[1], f[3], f[4], g, cons, 2 if f[9] == "1/1" else 1, float(af) if af else None))
            write_vcf(os.path.join(dst, "vcf", pid + ".vcf"), pid, recs)
            for c, p, r, a, g, cons, n, af in recs:
                path = 0.6 if cons == "missense_variant" else LIRICAL_PATH.get(cons)
                if path is None:   # terms the simulation doesn't use
                    path = (1.0 if cons in ("splice_acceptor_variant", "stop_lost") else 0.85 if "inframe" in cons else 0.0)
                copies = 2 if sex == "MALE" and c == "X" else n
                lir.append([pid, g, c, p, r, a, copies, 0.0 if af is None else 100 * af, path])
            m["background"] = person
        with open(os.path.join(dst, "variants.tsv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["patient", "gene", "chrom", "pos", "ref", "alt", "alt_count", "freq_percent", "pathogenicity"])
            w.writerows(lir)
        with open(os.path.join(dst, "manifest.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(man[0]))
            w.writeheader()
            w.writerows(man)
        print(f"{dst}: {len(man)} patients, median {np.median(sizes):.0f} real background variants")


def score(args):
    from dna_h2h import read_packet
    from twentygenes.config import Config
    from twentygenes.indicators import VariantTypes, load_variant_types
    from twentygenes.knowledge import Knowledge
    from twentygenes.leakfree import RawAnnotations, paper_of
    from twentygenes.model import Belief
    from run_benchmark import load_all_cases
    kb_path = os.path.join(ROOT, "data", "knowledge.pkl")
    kb0 = Knowledge.load(kb_path)
    raw = RawAnnotations(kb0, os.path.join(ROOT, "data", "phenotype.hpoa"))
    cases = load_all_cases(kb0, kb_path, os.path.join(ROOT, "data", "phenopackets"))
    types = VariantTypes(cases, load_variant_types(os.path.join(ROOT, "data", "phenopackets"),
                                                   cache=os.path.join(ROOT, "data", "variant_types.pkl")), paper_of)
    cfgs = {n: replace(Config(), **VARIANTS[n]) for n in args.variants.split(",")}
    k, n = (int(x) for x in args.shard.split("/"))
    jobs = []            # (knowledge group, patient, gene, sex, age, {arm: (yes, no)}, {dna: gene calls loader})
    if args.set == "main":
        for src, dst in SETS:
            folder = os.path.join(ROOT, "compare", src)
            with open(os.path.join(folder, "papers_removed.txt"), encoding="utf-8") as fh:
                papers = frozenset(fh.read().split())
            with open(os.path.join(folder, "manifest.csv"), encoding="utf-8") as fh:
                for m in csv.DictReader(fh):
                    pid = m["patient"]
                    _, age, sex, first, _ = read_packet(os.path.join(folder, "first_visit", pid + ".json"))
                    _, _, _, pres, exc = read_packet(os.path.join(folder, "all_recorded", pid + ".json"))
                    vcf = {d: os.path.join(ROOT, "compare", f, "vcf", pid + ".vcf") for d, f in (("sim", src), ("real", dst))}
                    jobs.append((papers, f"{src}/{pid}", m["gene"], sex, age,
                                 {"first_visit": (first, []), "all_recorded": (pres, [t for t in exc if t not in pres])}, vcf))
    else:
        import zlib
        with open(TABLE, "rb") as fh:
            table = pickle.load(fh)
        ans = answers()
        papers = frozenset("PMID:" + r["source_pmid"] for r in ans.values())
        for cid, r in ans.items():
            gene = r["gene_symbols"]
            if zlib.crc32(gene.encode()) % 2 or r["non_coding_gene"] == "true":   # the split of run_benchmark.split_of
                continue
            _, age, sex, pres, exc = read_packet(os.path.join(COHORT, "sanitized", cid + ".json"))
            path = os.path.join(DATA, "recent_vcf", cid + ".vcf")
            os.makedirs(os.path.dirname(path), exist_ok=True)
            recs = background(os.path.join(CASES, cid + ".vcf.gz"), table, ())
            write_vcf(path, cid, recs)
            jobs.append((papers, cid, gene, sex, age,
                         {"first_visit": (pres[:3], []), "all_recorded": (pres, [t for t in exc if t not in pres])}, {"real": path}))
    rows, t0, kbs = [], time.time(), {}
    for papers, pid, gene, sex, age, arms, vcf in jobs[k::n][:args.limit or None]:
        if papers not in kbs:
            kb = kb0.with_annotations(*raw.without_papers(papers))
            empty = set()
            if args.set == "recent":   # a disease known only from the removed papers isn't known at all
                empty = {d for d in range(len(kb.diseases)) if kb.F[d].nnz == 0 and kb0.F[d].nnz > 0}
            kbs[papers] = (kb, empty, {n: types.weigher(lambda p, papers=papers: p not in papers, c)
                                       for n, c in cfgs.items() if c.variant_class_weight > 0})
        kb, empty, fits = kbs[papers]
        for dna, path in vcf.items():
            if dna not in args.dna.split(","):
                continue
            capped, everything = load_calls(path, sex), load_calls(path, sex, 10 ** 6)
            for arm, (yes, no) in arms.items():
                for name, cfg in cfgs.items():
                    calls = everything if name == "nocap" else capped
                    call = next((c for c in calls if c.symbol.upper() == gene.upper()), None)
                    if name == "nocap" and len(everything) == len(capped):     # nothing was cut: same as default
                        rows.append(dict(next(r for r in rows[::-1] if r["variant"] == "default"), variant=name))
                        continue
                    b = Belief(kb, cfg, calls, age, sex, hide_rows=empty,
                               vclass_fit=fits.get(name))
                    for t in yes:
                        b.set_answer(t, "yes")
                    for t in no:
                        b.set_answer(t, "no")
                    b.update()
                    sc = {g.upper(): p for g, p in b.gene_marginals().items()}
                    p = sc.get(gene.upper())
                    rows.append(dict(patient=pid, gene=gene, dna=dna, arm=arm, variant=name, n_calls=len(calls),
                                     lof=sum(c.vclass == "lof" for c in calls), missense=sum(c.vclass == "missense" for c in calls),
                                     listed=bool(call), true_score=call.score if call else None,
                                     true_class=call.vclass if call else "", known=bool(b.known_rows(gene)), prob=p,
                                     rank=10 ** 6 if p is None else sum(v >= p for v in sc.values())))
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(rows, fh)
    print(f"{args.out}: {len(rows)} rows in {time.time() - t0:.0f}s")


# Two real patients whose own exomes are public (GRCh37). Findings from the RLIM boy's paper (PMC12512490), in the
# order they appeared; for the other one the deposit only says "pontocerebellar hypoplasia".
PATIENTS = {
    "rlim": ("RLIM", "MALE", 7.0, "HP:0000486 HP:0012741 HP:0011968 HP:0000964 HP:0000539 HP:0001263 HP:0001270 HP:0000750 "
             "HP:0001260 HP:0007010 HP:0001252 HP:0000821 HP:0002019 HP:0009890 HP:0000219 HP:0001747 HP:0002360",
             "HP:0000776 HP:0000252"),
    "sepsecs": ("SEPSECS", None, None, "HP:0001321 HP:0012110", "")}


PEOPLE = os.path.join(DATA, "people.pkl")
PEOPLE_AM = os.path.join(DATA, "people_am.pkl")
AM_SCORES = os.path.join(DATA, "am_scores.pkl")      # {variant: AlphaMissense score}
TRUE_ALLELES = os.path.join(DATA, "true_alleles.pkl")   # {case id: {gene: [(variant or None, type), ...]}}
GT = ("0/0", "0/1", "1/1")
TRIOS = os.path.join(DATA, "trios_am.pkl")
HEALTH = (("healthy", "healthy"), ("affected", "healthy"), ("healthy", "affected"))     # mother, father
TRUE_SCORE = {"lof": 0.9, "missense": 0.45, "other": 0.4}   # what a true variant scores without REVEL or ClinVar


def true_alleles():
    """Every published patient's own variants (cached: reading the phenopackets is slow)."""
    from twentygenes.indicators import classify
    if os.path.exists(TRUE_ALLELES):
        with open(TRUE_ALLELES, "rb") as fh:
            return pickle.load(fh)
    out = {}
    for path in glob.glob(os.path.join(ROOT, "data", "phenopackets", "**", "*.json"), recursive=True):
        with open(path, encoding="utf-8") as fh:
            pp = json.load(fh)
        genes = {}
        for interp in pp.get("interpretations", []):
            for gi in interp.get("diagnosis", {}).get("genomicInterpretations", []):
                vd = gi.get("variantInterpretation", {}).get("variationDescriptor", {})
                sym = vd.get("geneContext", {}).get("symbol") or gi.get("gene", {}).get("symbol")
                if sym and vd:
                    r = vd.get("vcfRecord") or {}
                    key = (r["chrom"].removeprefix("chr"), str(r["pos"]), r["ref"], r["alt"]) if r.get("alt") else None
                    genes.setdefault(sym, []).append((key, classify(vd)))
        out[pp.get("id", os.path.basename(path))] = genes
    with open(TRUE_ALLELES, "wb") as fh:
        pickle.dump(out, fh)
    return out


def alphamissense(_):
    want = {k for g in true_alleles().values() for v in g.values() for k, t in v if k and t == "missense"}
    own = len(want)
    with open(TABLE, "rb") as fh:
        want |= {k for k, v in pickle.load(fh).items() if v[1] == "missense_variant"}
    lines, out = {"chr" + "\t".join(k): k for k in want}, {}
    with gzip.open(os.path.join(ROOT, "data", "alphamissense", "AlphaMissense_hg38.tsv.gz"), "rt") as fh:
        for line in fh:          # chrom, pos, ref, alt, genome, protein, transcript, change, score, class
            i = line.find("\thg38")
            if i > 0 and line[:i] in lines:
                k = lines[line[:i]]
                out[k] = max(out.get(k, 0.0), float(line.split("\t")[8]))    # overlapping transcripts: the highest
    with open(AM_SCORES, "wb") as fh:
        pickle.dump(out, fh)
    print(f"{len(out)} of {len(want)} missense variants scored ({own} are patients' own)")


def true_scores():
    """{case id: {gene: score}} by the VCF reader's rules: loss-of-function and other variants score as in
    TRUE_SCORE, missense by AlphaMissense (0.45 where it has none); two different variants count as compound
    heterozygous, scored by the second best if that one is plausible."""
    with open(AM_SCORES, "rb") as fh:
        am = pickle.load(fh)
    out = {}
    for cid, genes in true_alleles().items():
        for g, alleles in genes.items():
            s = sorted((0.1 + 0.8 * am[k] if t == "missense" and k in am else TRUE_SCORE[t] for k, t in set(alleles)), reverse=True)
            out.setdefault(cid, {})[g] = s[1] if len(s) > 1 and s[1] >= min(0.3, 0.5 * s[0]) else s[0]
    return out


def people(args):
    """Every background person's candidate genes, once: {sex: [[(gene, score, zygosity, type), ...], ...]}."""
    with open(TABLE, "rb") as fh:
        table = pickle.load(fh)
    am = None
    if args.am:
        with open(AM_SCORES, "rb") as fh:
            am = pickle.load(fh)
    ans, out, path = answers(), {"MALE": [], "FEMALE": []}, os.path.join(DATA, "person.vcf")
    with open(os.path.join(COHORT, "background_assignment.csv"), encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if os.path.exists(os.path.join(CASES, r["case_id"] + ".vcf.gz"))]
    for r in rows:
        sex, cid = r["sample_sex"].upper(), r["case_id"]
        write_vcf(path, cid, background(os.path.join(CASES, cid + ".vcf.gz"), table, inserted(ans[cid])))
        out[sex].append([(c.symbol, c.score, c.zygosity, c.vclass) for c in load_calls(path, sex, 10 ** 6, am)])
    os.remove(path)
    with open(PEOPLE_AM if am else PEOPLE, "wb") as fh:
        pickle.dump(out, fh)
    print({s: len(v) for s, v in out.items()}, "people; candidate genes:", np.mean([len(p) for v in out.values() for p in v]))


def trios(_):
    """Children made from pairs of the real people kept for candidate genes (--split-people), a boy and a girl per
    couple: {health of the parents: {sex: [[(gene, score, zygosity, type, family), ...], ...]}}. Each child gets one
    random copy of every gene from each parent, about one new coding mutation, and 1% of the parents' variants are
    missed. The genotypes aren't phased, so which variants of a gene share a copy is drawn at random."""
    with open(TABLE, "rb") as fh:
        table = pickle.load(fh)
    with open(AM_SCORES, "rb") as fh:
        am = pickle.load(fh)
    ans, rng, group = answers(), np.random.default_rng(27), {}
    with open(os.path.join(COHORT, "background_assignment.csv"), encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if os.path.exists(os.path.join(CASES, r["case_id"] + ".vcf.gz"))]
    for sex in ("FEMALE", "MALE"):
        for r in [r for r in rows if r["sample_sex"].upper() == sex][1::2]:     # the same half as load_people
            group.setdefault(r["superpopulation"], ([], []))[sex == "MALE"].append(r["case_id"])
    new = sorted(k for k, v in table.items() if v[2] <= 1 and v[1] in ("missense_variant", "stop_gained", "frameshift_variant"))
    genotype = lambda cid: {k: n for k, n in genotypes(os.path.join(CASES, cid + ".vcf.gz")) if k in table and k not in inserted(ans[cid])}  # noqa: E731
    out, path = {h: {"MALE": [], "FEMALE": []} for h in HEALTH}, os.path.join(DATA, "trio.vcf")
    par = lambda k: k[0] != "X" or int(k[1]) <= 2781479 or int(k[1]) >= 155701383  # noqa: E731
    for pop, (women, men) in sorted(group.items()):
        for mother, father in zip(women, men):
            gm, gf = genotype(mother), genotype(father)
            side = [{k: rng.integers(2) for k in sorted(g)} for g in (gm, gf)]        # the copy each variant sits on
            for sex in ("MALE", "FEMALE"):
                child = {}
                for who, g in enumerate((gm, gf)):
                    copy = {}
                    for k in sorted(g):
                        if who == 1 and k[0] == "X" and not par(k):
                            passed = sex == "FEMALE"
                        elif k[0] == "Y":
                            passed = who == 1 and sex == "MALE"
                        else:
                            passed = g[k] > 1 or side[who][k] == copy.setdefault(table[k][0], rng.integers(2))
                        if passed:
                            child[k] = child.get(k, 0) + 1
                for i in rng.integers(len(new), size=rng.poisson(0.9)):
                    child.setdefault(new[i], 1)
                recs, origin = [], {}
                for k, n in child.items():
                    gene, cons, ac, an = table[k]
                    seen = [g.get(k, 0) for g in (gm, gf)]
                    rest = ac - sum(seen)               # the parents are in 1000 Genomes: leave them out
                    af = rest / (an - 4) if an > 4 and rest > 0 else None
                    if af is None or af <= MAX_AF:
                        recs.append((*k, gene, cons, n, af))
                        origin[k] = tuple(0 if s and rng.random() < 0.01 else min(s, 2) for s in seen)
                write_vcf(path, "child", recs, origin)
                for h in HEALTH:
                    out[h][sex].append([(c.symbol, c.score, c.zygosity, c.vclass, c.family)
                                        for c in load_calls(path, sex, 10 ** 6, am, h)])
    os.remove(path)
    with open(TRIOS, "wb") as fh:
        pickle.dump(out, fh)
    kids = [p for v in out[HEALTH[0]].values() for p in v]
    print(f"{len(kids)} children; per child: {np.mean([len(p) for p in kids]):.0f} candidate genes")
    for label, f in (("alone", lambda c: c[2]), ("with parents", lambda c: c[4][1])):
        print(label, {z: round(float(np.mean([sum(f(c) == z for c in p) for p in kids])), 1) for z in ("het", "comphet", "hom", "hemi")})
    print("new in the child:", np.mean([sum(c[4][2] > 5 for c in p) for p in kids]))


def true_family(call, recessive, health, rng):
    """GeneCall.family of a true gene, given where its variant came from (health[1] / [2]: the affected parent)."""
    from twentygenes.config import Config
    from twentygenes.variants import _with_parents
    from twentygenes.variants import Variant
    make = lambda states, z, chrom="1": Variant(chrom, 1, "A", "C", "", z, {}, parents=tuple(  # noqa: E731
        0 if s and rng.random() < 0.01 else s for s in states))
    side = int(rng.integers(2))
    one = lambda i: (1, 0) if i == 0 else (0, 1)  # noqa: E731
    if call.zygosity == "comphet":
        vs = [make(one(side), "het"), make(one(1 - side), "het")]
    elif call.zygosity == "hom":
        vs = [make((1, 1), "hom")]
    elif call.zygosity == "hemi":
        vs = [make((1, 0) if rng.random() < 0.7 else (0, 0), "hemi", "X")]
    else:
        vs = [make((0, 0) if call.origin == "new" and not recessive else
                   one(health.index("affected")) if call.origin == "affected" and not recessive else
                   one(side if "affected" not in health else 1 - health.index("affected")), "het")]
    return _with_parents([(call.score, [], v) for v in vs], health, Config(), lambda z, s: s)


def family_candidates(true_genes, true_types, sex, seed, everyone, scores, recessive, shares, max_genes=500):
    """(the child's candidate genes read alone, the same with the parents' DNA). shares: chance that a true
    single-copy variant is new, from a healthy parent, or from a parent with the same illness."""
    from twentygenes.family import apply_family
    from twentygenes.genotype import GeneCall
    from twentygenes.variants import kept_by
    rng = np.random.default_rng(seed)
    origin = {g: ("new", "healthy", "affected")[rng.choice(3, p=shares)] for g, _ in true_genes}
    ill = any(z == "het" and origin[g] == "affected" and g not in recessive for g, z in true_genes)
    health = HEALTH[1 + int(rng.integers(2))] if ill else HEALTH[0]
    pool = everyone[health]["MALE" if str(sex).upper() == "MALE" else "FEMALE"]
    calls = [GeneCall(*c[:4], family=c[4]) for c in pool[rng.integers(len(pool))] if c[0] not in origin]
    for g, z in true_genes:
        t = true_types.get(g) or "missense"
        c = GeneCall(g, (scores or {}).get(g, TRUE_SCORE[t]), z, t)
        c.origin = origin[g]
        c.family = true_family(c, g in recessive, health, rng)
        calls.append(c)
    rng.shuffle(calls)          # ties at the cut-off fall at random
    alone = sorted(calls, key=lambda c: -c.score)[:max_genes]
    family = apply_family(sorted(calls, key=lambda c: -kept_by(c))[:max_genes])
    rng.shuffle(alone)
    rng.shuffle(family)
    return [replace(c, family=None) for c in alone], family


def rates(_):
    """twentygenes/gene_rates.json for the website: all the background people, without AlphaMissense scores."""
    from twentygenes.indicators import GeneRates
    with open(PEOPLE, "rb") as fh:
        everyone = pickle.load(fh)
    path = os.path.join(ROOT, "twentygenes", "gene_rates.json")
    gr = GeneRates([p for v in everyone.values() for p in v])
    gr.save(path)
    print(f"{gr.n} people, {len(gr.scores)} genes, {os.path.getsize(path) / 1e6:.2f} MB")


def load_people(exome, split=False):
    """For --exome real / real_am: (background people, {case id: {gene: score}} of the patients' own variants,
    GeneRates or None). split: every other person only supplies the gene rates, the rest only the backgrounds."""
    from twentygenes.indicators import GeneRates
    with open(PEOPLE_AM if exome == "real_am" else PEOPLE, "rb") as fh:
        everyone = pickle.load(fh)
    rates = None
    if split:
        rates = GeneRates([p for v in everyone.values() for p in v[::2]])
        everyone = {sex: v[1::2] for sex, v in everyone.items()}
    return everyone, true_scores() if exome == "real_am" else {}, rates


def real_candidates(true_genes, true_types, sex, seed, everyone, scores=None, max_genes=500):
    """Candidate genes for a benchmark patient: a real person's, plus the true ones, best 500 kept as the VCF
    reader does. The random stream is its own, so paired runs see the same candidates."""
    from twentygenes.genotype import GeneCall
    rng = np.random.default_rng(seed)
    pool = everyone["MALE" if str(sex).upper() == "MALE" else "FEMALE"]
    truth = {g for g, _ in true_genes}
    calls = [GeneCall(*c) for c in pool[rng.integers(len(pool))] if c[0] not in truth]
    for g, z in true_genes:
        t = true_types.get(g) or "missense"
        calls.append(GeneCall(g, (scores or {}).get(g, TRUE_SCORE[t]), z, t))
    rng.shuffle(calls)          # ties at the cut-off fall at random
    calls = sorted(calls, key=lambda c: -c.score)[:max_genes]
    rng.shuffle(calls)
    return calls


def single(_):
    """The two real patients, start to finish. Needs <patient>/lift.tsv (AnnotateVariants.java lift) and
    single_counts.tsv (the 1000 Genomes lines at those positions)."""
    from twentygenes.config import Config
    from twentygenes.knowledge import Knowledge
    from twentygenes.model import Belief
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    ac = {}
    with open(os.path.join(DATA, "single_counts.tsv"), encoding="utf-8") as fh:
        for line in fh:
            c, p, ref, alt, info = line.rstrip("\n").split("\t")
            info = dict(x.split("=") for x in info.split(";") if "=" in x)
            ac[c, p, ref, alt] = (int(info["AC"]), int(info["AN"]))
    _, copies, people = in_house_counts(answers())
    for name, (gene, sex, age, yes, no) in PATIENTS.items():
        gt = {}
        with open(os.path.join(DATA, name, "lift.tsv"), encoding="utf-8") as fh:
            for line in fh:
                c, _, ref, alt, g, pos = line.rstrip("\n").split("\t")
                if g != "0/0":
                    gt[c, pos, ref, alt] = g.count("1")
        af = {}
        for k in gt:
            n, an = ac.get(k) or (copies.get(k, 0), 2 * people)
            af[k] = n / an if n else None
        rare = sorted(k for k in gt if af[k] is None or af[k] <= MAX_AF)
        recs = [(*k, *v, gt[k], af[k]) for k, v in gene_effects(rare).items()]
        path = os.path.join(DATA, name, "hg38.vcf")
        write_vcf(path, name, recs)
        for cap in (500, 10 ** 6):
            calls = load_calls(path, sex, cap)
            place = next((i for i, c in enumerate(calls, 1) if c.symbol == gene), None)
            print(f"{name}: {len(rare)} rare variants, {len(calls)} candidate genes, {gene} listed at {place}: "
                  f"{calls[place - 1] if place else 'cut'}")
            for label, ys, ns in (("first 3 findings", yes.split()[:3], []), ("all findings", yes.split(), no.split())):
                b = Belief(kb, Config(), calls, age, sex)
                for t in ys:
                    b.set_answer(t, "yes")
                for t in ns:
                    b.set_answer(t, "no")
                b.update()
                sc = sorted(b.gene_marginals().items(), key=lambda x: -x[1])
                rank = next((i for i, (g, _) in enumerate(sc, 1) if g == gene), None)
                print(f"  {label}: {gene} rank {rank}; top: " + ", ".join(f"{g} {100 * p:.0f}%" for g, p in sc[:5]))


def bench(args):
    """Published-patient benchmark, second run minus first (leakfree_benchmark.py questions): top-1 with ties
    against the true gene, at the start and after the last question, by the patient's own variant type."""
    from twentygenes.indicators import load_variant_types
    types = load_variant_types(os.path.join(ROOT, "data", "phenopackets"), cache=os.path.join(ROOT, "data", "variant_types.pkl"))
    if len(args.files) % 2:
        sys.exit("give the files in pairs: first run, second run")
    a, b = {}, {}
    for i, path in enumerate(args.files):
        with open(path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                (b if i % 2 else a).setdefault(f"{i // 2}/{r['patient']}", []).append(r)
    if set(a) != set(b):
        sys.exit("the two runs have different patients")
    ids = sorted(a)
    kind = {p: types.get(a[p][0]["case_id"], {}).get(a[p][0]["true_genes"]) or "unknown" for p in ids}
    hit = lambda r: float((r["true_better"], r["true_tied"]) == ("0", "0"))  # noqa: E731
    exact = lambda r: float(r["set_correct"] == "1")  # noqa: E731
    wrong = lambda r: float(bool(set(filter(None, r["set_genes"].split("|"))) - {r["true_genes"]}))  # noqa: E731
    rng = np.random.default_rng(0)
    for group in ("all", "lof", "missense", "other", "unknown"):
        sel = [p for p in ids if group in ("all", kind[p])]
        if not sel:
            continue
        for label, f, steps in (("top-1, start", hit, (0,)), ("top-1, end", hit, (-1,)), ("top-1, start+end mean", hit, (0, -1)),
                                ("exact set, end", exact, (-1,)), ("wrong gene named, end", wrong, (-1,))):
            x, y = (np.array([np.mean([f(d[p][k]) for k in steps]) for p in sel]) for d in (a, b))
            _, gene = np.unique([a[p][0]["true_genes"] for p in sel], return_inverse=True)    # resample whole genes
            tot, cnt = np.bincount(gene, y - x), np.bincount(gene)
            idx = rng.integers(len(cnt), size=(4000, len(cnt)))
            lo, hi = np.percentile(tot[idx].sum(1) / cnt[idx].sum(1), [2.5, 97.5])
            print(f"{group:9s} n={len(sel):3d}  {label:22s} {100 * x.mean():5.1f} -> {100 * y.mean():5.1f}  "
                  f"{100 * (y - x).mean():+5.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]")


def report(args):
    rows = [r for f in args.files for r in json.load(open(f, encoding="utf-8"))]
    at = {(r["patient"], r["dna"], r["arm"], r["variant"]): r for r in rows}
    ids = sorted({r["patient"] for r in rows})
    genes = {r["patient"]: r["gene"] for r in rows}
    if args.by_gene:       # every gene counts once, whatever its number of patients
        names = sorted(set(genes.values()))
        groups = [[p for p in ids if genes[p] == g] for g in names]
    else:
        groups = [[p] for p in ids]
    rng = np.random.default_rng(0)
    idx = rng.integers(len(groups), size=(4000, len(groups)))

    def hit(dna, arm, var, top):
        return np.array([np.mean([at[p, dna, arm, var]["rank"] <= top for p in g]) for g in groups])

    def show(label, d):
        lo, hi = np.percentile(d[idx].mean(1), [2.5, 97.5])
        print(f"  {label:44s} {100 * d.mean():+5.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]")
    dnas = [d for d in ("sim", "real") if any(r["dna"] == d for r in rows)]
    names = [v for v in VARIANTS if any(r["variant"] == v for r in rows)]
    print(f"{len(ids)} patients, {len(set(genes.values()))} genes{' (averaged per gene)' if args.by_gene else ''}")
    for d in dnas:
        R = [r for r in rows if r["dna"] == d and r["arm"] == "first_visit" and r["variant"] == "default"]
        tot = np.mean([r["n_calls"] for r in R])
        print(f"{d}: {tot:.0f} candidate genes ({100 * np.mean([r['lof'] / r['n_calls'] for r in R]):.0f}% loss-of-function, "
              f"{100 * np.mean([r['missense'] / r['n_calls'] for r in R]):.0f}% missense); true gene listed in "
              f"{100 * np.mean([r['listed'] for r in R]):.0f}%")
        for v in names:
            print(f"  {v:8s} " + " | ".join(f"{a}: top-1 {100 * hit(d, a, v, 1).mean():.1f}, top-10 {100 * hit(d, a, v, 10).mean():.1f}" for a in ARMS))
    mean = lambda d, v: np.mean([hit(d, a, v, 1) for a in ARMS], 0)  # noqa: E731
    print("paired top-1 differences [95% bootstrap]")
    if len(dnas) == 2:
        for v in names:
            show(f"real - simulated, {v}, both arms", mean("real", v) - mean("sim", v))
    for d in dnas:
        for v in names[1:]:
            for a in ARMS:
                show(f"{d}: {v} - default, {a}", hit(d, a, v, 1) - hit(d, a, "default", 1))
            show(f"{d}: {v} - default, both arms", mean(d, v) - mean(d, "default"))
            for kind in args.by_type * ("lof", "missense", "other"):
                diff = mean(d, v) - mean(d, "default")
                x = np.array([diff[i] for i, g in enumerate(groups) if at[g[0], d, ARMS[0], "default"]["true_class"] == kind])
                lo, hi = np.percentile(x[rng.integers(len(x), size=(4000, len(x)))].mean(1), [2.5, 97.5])
                print(f"    {kind} variant, n={len(x)}: {100 * x.mean():+.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]")
    for folder in args.lirical:        # LIRICAL's ranks on the same real exomes (scripts/dna_h2h.py lirical)
        from dna_h2h import rank_of, read_ranks
        ranks = {(src, a): read_ranks(os.path.join(ROOT, "compare", dst, folder, a + ".tsv")) for src, dst in SETS for a in ARMS}
        print(f"LIRICAL ({folder}) on the same real exomes")
        for a in ARMS:
            place = [rank_of(ranks[p.split("/")[0], a].get(p.split("/")[1], {}), genes[p].upper()) or 10 ** 6 for p in ids]
            top1, top10 = (np.array([x <= n for x in place], float) for n in (1, 10))
            print(f"  {a}: top-1 {100 * top1.mean():.1f}, top-10 {100 * top10.mean():.1f}")
            for v in [n for n in ("default", "nocap") if n in names]:
                show(f"Twenty Genes {v} - LIRICAL, {a}", hit("real", a, v, 1) - top1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("prep").set_defaults(fn=prep)
    sub.add_parser("build").set_defaults(fn=build)
    s = sub.add_parser("score")
    s.add_argument("--set", choices=["main", "recent"], default="main")
    s.add_argument("--shard", default="0/1")
    s.add_argument("--variants", default=",".join(VARIANTS), help="which settings to score; default must come first")
    s.add_argument("--dna", default="sim,real")
    s.add_argument("--limit", type=int, default=0)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=score)
    sub.add_parser("single").set_defaults(fn=single)
    sub.add_parser("alphamissense").set_defaults(fn=alphamissense)
    q = sub.add_parser("people")
    q.add_argument("--am", action="store_true", help="missense variants scored by AlphaMissense")
    q.set_defaults(fn=people)
    sub.add_parser("trios").set_defaults(fn=trios)
    sub.add_parser("rates").set_defaults(fn=rates)
    e = sub.add_parser("bench")
    e.add_argument("files", nargs="+")
    e.set_defaults(fn=bench)
    r = sub.add_parser("report")
    r.add_argument("files", nargs="+")
    r.add_argument("--by-gene", action="store_true")
    r.add_argument("--by-type", action="store_true", help="also split by the true variant's type")
    r.add_argument("--lirical", nargs="*", default=[], help="LIRICAL result folders inside compare/dna_real*")
    r.set_defaults(fn=report)
    a = ap.parse_args()
    a.fn(a)
