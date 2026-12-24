"""Offline tests for the VCF pipeline on a tiny made-up genome. Run:  py tests/test_variants.py

Builds a temporary ClinVar sqlite + gene table + VCF text; no downloads, no network.
"""
import gzip
import os
import shutil
import sqlite3
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.genotype import GeneCall  # noqa: E402
from twentygenes.variants import (VariantDB, _region_consequence, analyze_vcf, annotate,  # noqa: E402
                               gene_calls, read_vcf, score_variant)

# gene, chrom, strand, tx_start, tx_end, cds_start, cds_end, exon_starts, exon_ends (1-based, inclusive)
STD = ("1000", "5000", "1100", "4900", "1000,2000,4800", "1200,2100,5000")
GENES = [("GENEA", "1", "+") + STD, ("GENEB", "2", "+") + STD, ("GENEC", "3", "+") + STD,
         ("GENED", "4", "+") + STD, ("GENEE", "5", "+") + STD, ("GENEG", "7", "+") + STD,
         ("GENEN", "8", "-") + STD,
         ("GENEX", "X", "+", "3000000", "3010000", "3000100", "3009900", "3000000,3009800", "3000200,3010000"),
         ("GENEP", "X", "+", "100000", "110000", "100100", "109900", "100000,109800", "100200,110000")]

CLINVAR = [  # chrom, pos, ref, alt, gene, sig, stars, af, id, hgvs, mc
    ("1", 1150, "G", "A", "GENEA", "pathogenic", 2, None, 12345, "NC_000001.11:g.1150G>A", "stop_gained"),
    ("2", 2060, "T", "C", "GENEB", "benign", 2, 0.2, 222, "NC_000002.12:g.2060T>C", "synonymous_variant"),
]

CSQ_FMT = ("Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|CANONICAL|HGVSc|HGVSp|REVEL|CADD_PHRED|"
           "gnomADe_AF|gnomADe_AFR_AF|gnomADe_NFE_AF|MAX_AF")
CSQ1 = ("A|missense_variant|MODERATE|GENEF|ENSG1|ENST1|YES|ENST1:c.100G>A|ENSP1:p.Gly34Ser|0.9|28|"
        "0.00001|0.00002|0.00001|0.00002,"
        "A|intron_variant|MODIFIER|GENEF|ENSG1|ENST2||||||0.00001|0.00002|0.00001|0.00002")
CSQ2 = ("-|frameshift_variant|HIGH|GENEH|ENSG2|ENST3|YES|ENST3:c.5del|ENSP3:p.Lys2fs||||||,"
        "AA|intron_variant|MODIFIER|GENEH|ENSG2|ENST3|YES|||||||||")

HEADER = f"""##fileformat=VCFv4.2
##INFO=<ID=AF_grpmax,Number=A,Type=Float,Description="gnomAD grpmax AF">
##INFO=<ID=AF_afr,Number=A,Type=Float,Description="gnomAD African AF">
##INFO=<ID=AF_nfe,Number=A,Type=Float,Description="gnomAD non-Finnish European AF">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: {CSQ_FMT}">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1
"""

ROWS = [
    # ClinVar-pathogenic het (chr prefix on purpose)
    "chr1\t1150\t.\tG\tA\t50\tPASS\tDP=30\tGT\t0/1",
    # filtered out, symbolic ALT skipped
    "chr1\t1160\t.\tG\tA\t5\tLowQual\tDP=3\tGT\t0/1",
    "chr1\t1170\t.\tG\t<DEL>\t50\tPASS\tDP=30\tGT\t0/1",
    # homozygous rare coding change
    "2\t2050\t.\tC\tT\t50\tPASS\tAF_grpmax=0.00001\tGT\t1/1",
    # ClinVar-benign het (should not qualify)
    "2\t2060\t.\tT\tC\t50\tPASS\tDP=30\tGT\t0/1",
    # two hets in GENEC: frameshift + splice region -> comphet (score = the weaker one)
    "3\t1150\t.\tA\tAT\t50\t.\tDP=30\tGT\t0/1",
    "3\t1205\t.\tG\tA\t50\tPASS\tDP=30\tGT\t0/1",
    # common in African ancestry, very rare in non-Finnish Europeans
    "4\t1150\t.\tA\tAT\t50\tPASS\tAF_grpmax=0.04;AF_afr=0.04;AF_nfe=0.00002\tGT\t0/1",
    # multi-allelic: 1/2 carries both ALTs (second one needs trimming CT>CTT -> C>CT)
    "5\t1150\t.\tCT\tC,CTT\t50\tPASS\tAF_grpmax=0.00001,0.00002\tGT\t1/2",
    # multi-allelic: sample carries only ALT 2
    "5\t2500\t.\tA\tG,T\t50\tPASS\tDP=20\tGT\t0/2",
    # VEP-annotated missense and a multi-allelic VEP indel site
    f"chr6\t1000000\t.\tG\tA\t50\tPASS\tCSQ={CSQ1}\tGT\t0/1",
    f"6\t2000000\t.\tGA\tG,GAA\t50\tPASS\tCSQ={CSQ2}\tGT\t1/2",
    # two hets phased on the same haplotype (cis) -> NOT comphet
    "7\t1150\t.\tA\tAT\t50\tPASS\tDP=30\tGT\t0|1",
    "7\t1160\t.\tA\tAT\t50\tPASS\tDP=30\tGT\t0|1",
    # chrX: non-PAR het in a male -> hemi; PAR het stays het
    "chrX\t3000150\t.\tC\tT\t50\tPASS\tDP=30\tGT\t0/1",
    "chrX\t100150\t.\tC\tT\t50\tPASS\tDP=30\tGT\t0/1",
]
VCF = HEADER + "\n".join(ROWS) + "\n"


def make_db(tmp):
    con = sqlite3.connect(os.path.join(tmp, "clinvar.sqlite"))
    con.execute("CREATE TABLE clinvar (chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, gene TEXT, sig TEXT,"
                " stars INTEGER, af REAL, clinvar_id INTEGER, hgvs TEXT, mc TEXT)")
    con.executemany("INSERT INTO clinvar VALUES (?,?,?,?,?,?,?,?,?,?,?)", CLINVAR)
    con.execute("CREATE INDEX idx ON clinvar (chrom, pos)")
    con.commit()
    con.close()
    with open(os.path.join(tmp, "genes_hg38.tsv"), "w", encoding="utf-8") as fh:
        fh.write("gene\tchrom\tstrand\ttx_start\ttx_end\tcds_start\tcds_end\texon_starts\texon_ends\n")
        for g in GENES:
            fh.write("\t".join(g) + "\n")
    return VariantDB(tmp)


def by_key(variants):
    return {(v.chrom, v.pos, v.ref, v.alt): v for v in variants}


def test_read(tmp):
    vs = read_vcf(VCF)
    k = by_key(vs)
    assert ("1", 1160, "G", "A") not in k                 # LowQual filtered
    assert not any(v.alt.startswith("<") for v in vs)     # symbolic skipped
    assert k[("1", 1150, "G", "A")].zygosity == "het"
    assert k[("2", 2050, "C", "T")].zygosity == "hom"
    a1, a2 = k[("5", 1150, "CT", "C")], k[("5", 1150, "C", "CT")]   # second ALT trimmed
    assert a1.zygosity == a2.zygosity == "het"
    assert a1.info["AF_grpmax"] == "0.00001" and a2.info["AF_grpmax"] == "0.00002"
    assert ("5", 2500, "A", "G") not in k and k[("5", 2500, "A", "T")].zygosity == "het"
    assert k[("6", 1000000, "G", "A")].csq and len(k[("6", 1000000, "G", "A")].csq) == 2
    d1, d2 = k[("6", 2000000, "GA", "G")], k[("6", 2000000, "G", "GA")]
    assert d1.csq[0]["Consequence"] == "frameshift_variant" and d2.csq[0]["Consequence"] == "intron_variant"
    # .vcf.gz path and gz bytes give the same records
    gz = os.path.join(tmp, "p.vcf.gz")
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write(VCF)
    assert len(read_vcf(gz)) == len(vs)
    assert len(read_vcf(gzip.compress(VCF.encode()))) == len(vs)
    # sites-only VCF (no FORMAT/GT) -> het; GATK-style INFO AF=0.5 is NOT a population frequency
    sites = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1150\t.\tG\tA\t.\t.\tAF=0.5\n"
    s = read_vcf(sites)
    assert len(s) == 1 and s[0].zygosity == "het"
    annotate(s, None)
    assert s[0].pop_af == {}
    # haploid GT -> hemi
    hap = HEADER + "X\t3000150\t.\tC\tT\t50\tPASS\t.\tGT\t1\n"
    assert read_vcf(hap)[0].zygosity == "hemi"


def test_region_rules():
    g = {"gene": "GENEN", "strand": "-", "tx_start": 1000, "tx_end": 5000, "cds_start": 1100, "cds_end": 4900,
         "exons": [(1000, 1200), (2000, 2100), (4800, 5000)]}
    assert _region_consequence(g, 4799, 4799, "G", "A")[0] == "splice_donor_variant"     # minus strand
    assert _region_consequence(g, 2101, 2101, "G", "A")[0] == "splice_acceptor_variant"
    assert _region_consequence(g, 4899, 4899, "G", "A")[0] == "start_lost"
    assert _region_consequence(g, 4950, 4950, "G", "A") == ("5_prime_UTR_variant", "utr")
    assert _region_consequence(g, 1050, 1050, "G", "A") == ("3_prime_UTR_variant", "utr")
    assert _region_consequence(g, 2050, 2050, "G", "GAAA")[0] == "inframe_insertion"
    assert _region_consequence(g, 2105, 2105, "G", "A") == ("splice_region_variant", "splice_region")
    assert _region_consequence(g, 3000, 3000, "G", "A") == ("intron_variant", "intron")
    assert _region_consequence(g, 5500, 5500, "G", "A")[1] == "upstream"
    assert _region_consequence(g, 500, 500, "G", "A")[1] == "downstream"


def test_pipeline(db):
    vs = annotate(read_vcf(VCF), db, sex="MALE")
    k = by_key(vs)
    path = k[("1", 1150, "G", "A")]
    assert path.gene == "GENEA" and path.clinvar_sig == "pathogenic" and path.clinvar_stars == 2
    assert path.consequence == "stop_gained" and path.annotation_source == "clinvar"
    s, ev = score_variant(path)
    assert s >= 0.85 and ev[0]["kind"] == "clinvar" and ev[0]["strength"] == "strong"
    assert all(set(e) == {"kind", "text", "strength"} for e in ev)
    assert k[("3", 1150, "A", "AT")].consequence == "frameshift_variant"
    assert k[("3", 1205, "G", "A")].location == "splice_region"
    vep = k[("6", 1000000, "G", "A")]
    assert vep.gene == "GENEF" and vep.consequence == "missense_variant" and vep.annotation_source == "vep"
    assert vep.revel == 0.9 and vep.cadd == 28 and vep.hgvsp == "ENSP1:p.Gly34Ser"
    assert vep.pop_af["afr"] == 0.00002 and vep.pop_af["max"] == 0.00002
    assert k[("X", 3000150, "C", "T")].zygosity == "hemi"
    assert k[("X", 100150, "C", "T")].zygosity == "het"      # pseudoautosomal

    calls, details = gene_calls(vs, ancestry="nfe", sex="MALE")
    assert all(isinstance(c, GeneCall) for c in calls)
    c = {x.symbol: x for x in calls}
    assert c["GENEA"].zygosity == "het" and c["GENEA"].score >= 0.85
    assert details["GENEA"][0]["clinvar_url"] == "https://www.ncbi.nlm.nih.gov/clinvar/variation/12345/"
    assert c["GENEB"].zygosity == "hom" and "GENEB" in details and len(details["GENEB"]) == 1  # benign dropped
    s_fs, s_sr = (score_variant(k[("3", 1150, "A", "AT")])[0], score_variant(k[("3", 1205, "G", "A")])[0])
    assert c["GENEC"].zygosity == "comphet" and abs(c["GENEC"].score - min(s_fs, s_sr)) < 1e-6
    assert [d["pos"] for d in details["GENEC"]] == [1150, 1205]           # best first
    assert c["GENEE"].zygosity == "comphet"                              # 1/2 multi-allelic
    assert c["GENEG"].zygosity == "het"                                  # phased in cis
    assert c["GENEX"].zygosity == "hemi" and c["GENEP"].zygosity == "het"
    assert c["GENEF"].score > 0.6 and c["GENEH"].score > 0.8
    assert "GENEE" in c and ("5", 2500) not in {(d["chrom"], d["pos"]) for d in details["GENEE"]}  # intronic < min
    assert c["GENED"].score > 0.8 and details["GENED"][0]["af_population"] == "nfe"
    assert calls == sorted(calls, key=lambda x: -x.score)

    # ancestry changes the score of the variant common in Africans
    calls_afr, det_afr = gene_calls(vs, ancestry="afr", sex="MALE")
    assert "GENED" not in {x.symbol for x in calls_afr}
    d = score_variant(k[("4", 1150, "A", "AT")], "afr")
    assert d[0] < 0.05 and any(e["kind"] == "frequency" and e["strength"] == "against" for e in d[1])
    calls_unk, _ = gene_calls(vs, ancestry="unknown", sex="MALE")       # unknown -> grpmax (4%) -> low
    assert "GENED" not in {x.symbol for x in calls_unk}

    # consanguinity boosts homozygous calls only
    cc = {x.symbol: x for x in gene_calls(vs, ancestry="nfe", sex="MALE", consanguineous=True)[0]}
    assert abs(cc["GENEB"].score - (1 - (1 - c["GENEB"].score) * 0.7)) < 1e-3
    assert cc["GENEA"].score == c["GENEA"].score

    # female: chrX non-PAR het stays het
    fem = {x.symbol: x for x in gene_calls(annotate(read_vcf(VCF), db, sex="FEMALE"), sex="FEMALE")[0]}
    assert fem["GENEX"].zygosity == "het"


FAMILY = HEADER.replace("\tP1\n", "\tmum\tkid\tdad\n") + "\n".join(
    f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:DP:AD\t{m}\t{k}\t{d}" for c, p, r, a, k, m, d in [
        ("1", 1150, "A", "AT", "0/1:30:15,15", "0/0:30:30,0", "0/0:30:30,0"),       # new
        ("2", 1150, "A", "AT", "0/1:30:15,15", "0/1:30:15,15", "0/0:30:30,0"),      # from the mother
        ("3", 1150, "A", "AT", "0/1:30:15,15", "0/1:30:15,15", "0/0:30:30,0"),      # one from each parent
        ("3", 1160, "A", "AT", "0/1:30:15,15", "0/0:30:30,0", "0/1:30:15,15"),
        ("4", 1150, "A", "AT", "0/1:30:15,15", "0/1:30:15,15", "0/0:30:30,0"),      # both from the mother
        ("4", 1160, "A", "AT", "0/1:30:15,15", "0/1:30:15,15", "0/0:30:30,0"),
        ("5", 1150, "A", "AT", "1/1:30:0,30", "0/1:30:15,15", "1/1:30:0,30"),       # the father has both copies too
        ("7", 1150, "A", "AT", "0/1:30:15,15", "0/0:3:3,0", "0/0:30:30,0"),         # too few reads in the mother
        ("8", 1150, "A", "AT", "0/1:30:15,15", "./.:0:0,0", "0/0:30:27,3"),         # no call; a few reads in the father
        ("X", 3000150, "C", "T", "1:30:0,30", "0/1:30:15,15", "0:30:30,0")]) + "\n"     # a boy's X


def test_family(db, tmp):
    from twentygenes.config import Config
    from twentygenes.family import ABSENT, UNLISTED, apply_family, family_check
    cfg = Config()

    def run(status=("healthy", "healthy"), **kw):
        kw = kw or dict(sample="kid", mother="mum", father="dad", family_file=True)
        calls, details, warn = analyze_vcf(kw.pop("text", FAMILY), db, sex="MALE", parents=status, **kw)
        return {c.symbol: c for c in calls}, {c.symbol: c for c in apply_family(calls)}, details, warn
    alone, fam, details, _ = run()
    states = {(v.chrom, v.pos): v.parents for v in read_vcf(FAMILY, sample="kid", mother="mum", father="dad")}
    assert states["1", 1150] == (ABSENT, ABSENT) and states["2", 1150] == (1, ABSENT) and states["5", 1150] == (1, 2)
    assert states["7", 1150] == (UNLISTED, ABSENT) and states["8", 1150] == (None, UNLISTED)
    near = lambda x, y: abs(x - y) < 1e-3  # noqa: E731
    assert near(fam["GENEA"].dom, cfg.parent_new) and near(fam["GENEB"].dom, cfg.parent_inherited)
    assert fam["GENEB"].rec == 1 and fam["GENEB"].score == alone["GENEB"].score       # a carrier parent fits recessive
    assert alone["GENEC"].zygosity == alone["GENED"].zygosity == "comphet"
    assert fam["GENEC"].zygosity == "comphet" and fam["GENEC"].rec == 1
    assert fam["GENED"].zygosity == "het" and near(fam["GENED"].dom, cfg.parent_inherited)
    assert fam["GENEE"].zygosity == "hom" and near(fam["GENEE"].rec, cfg.parent_same_genotype)
    assert near(fam["GENEG"].dom, cfg.parent_new_unsure) and near(fam["GENEN"].dom, cfg.parent_one_lacks)
    assert fam["GENEX"].zygosity == "hemi" and fam["GENEX"].rec == 1 and near(fam["GENEX"].dom, cfg.parent_inherited)
    assert any(e["kind"] == "family" and "new in the child" in e["text"] for e in details["GENEA"][0]["evidence"])
    assert any("healthy mother" in e["text"] for e in details["GENEB"][0]["evidence"])
    # an affected mother: what she passed on is suspicious, what she lacks is not
    ill = run(("affected", "healthy"))[1]
    assert near(ill["GENEB"].dom, cfg.parent_affected) and near(ill["GENEA"].dom, cfg.parent_affected_lacks)
    assert near(run(("unknown", "unknown"))[1]["GENEB"].dom, 1.0)
    # without parents nothing changes, and the child is read the same
    single, same, details, _ = run(text=FAMILY, sample="kid")
    assert all(c.family is None for c in single.values()) and single == same
    assert {g: (c.score, c.zygosity) for g, c in single.items()} == {g: (c.score, c.zygosity) for g, c in alone.items()}
    assert not any(e["kind"] == "family" for rows in details.values() for r in rows for e in r["evidence"])
    # separate files: "not listed" is weaker than "shown to be absent"
    rows = [x.split("\t") for x in FAMILY.splitlines() if not x.startswith("#")]
    own = lambda col: HEADER + "\n".join("\t".join(r[:9] + [r[col]]) for r in rows if "1" in r[col].split(":")[0]) + "\n"  # noqa: E731
    sep = run(text=own(10), mother=own(9), father=own(11).encode())[1]
    assert near(sep["GENEA"].dom, cfg.parent_new_unsure) and near(sep["GENEB"].dom, cfg.parent_inherited)
    assert sep["GENED"].zygosity == "het" and near(run(text=own(10), mother=own(9))[1]["GENEA"].dom, cfg.parent_one_lacks)
    # files that don't belong together are not used
    line = lambda i, gt: f"9\t{100 + i}\t.\tA\tC\t50\tPASS\t.\tGT\t{gt}"  # noqa: E731
    many = lambda n, gt="0/1": HEADER + "\n".join(line(i, gt) for i in range(n)) + "\n"  # noqa: E731
    from twentygenes.variants import attach_parents
    kid = read_vcf(many(100))
    assert family_check(attach_parents(kid, many(95), many(0))) is None
    assert "don't fit together" in family_check(attach_parents(kid, many(80), many(0)))
    assert family_check(attach_parents(kid, many(50))) is None                    # one parent: half is normal
    assert family_check(attach_parents(read_vcf(many(100, "1/1")), many(50)))     # ...but not for two-copy variants
    warn = run(text=many(100) + "1\t1150\t.\tA\tAT\t50\tPASS\t.\tGT\t0/1\n", mother=many(0), father=many(0))
    assert "not used" in warn[3][0] and warn[0]["GENEA"].family is None
    for bad in (dict(mother="kid"), dict(mother="mum", father="mum"), dict(mother="nobody")):
        try:
            read_vcf(FAMILY, sample="kid", **bad)
        except ValueError:
            continue
        raise AssertionError(bad)


def test_missing_data(tmp):
    db = VariantDB(os.path.join(tmp, "nothing_here"))
    calls, details, warnings = analyze_vcf(VCF, db=db, ancestry="nfe")
    assert len(warnings) >= 2 and any("ClinVar" in w for w in warnings)
    names = {c.symbol for c in calls}
    assert "GENEF" in names and "GENEH" in names and "GENEA" not in names   # only VEP genes without data


if __name__ == "__main__":
    tmp = tempfile.mkdtemp(prefix="twentygenes_variants_")
    try:
        db = make_db(tmp)
        test_read(tmp)
        print("ok  test_read")
        test_region_rules()
        print("ok  test_region_rules")
        test_pipeline(db)
        print("ok  test_pipeline")
        test_family(db, tmp)
        print("ok  test_family")
        test_missing_data(tmp)
        print("ok  test_missing_data")
        if db._con is not None:
            db._con.close()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("\nALL TESTS PASSED")
