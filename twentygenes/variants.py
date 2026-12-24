"""Patient sequencing (VCF) -> candidate genes, with the exact variant behind each gene.

    variants = read_vcf(path_or_text)                 # .vcf / .vcf.gz path, or the file's text
    annotate(variants, VariantDB(), sex="MALE")       # gene, consequence, ClinVar, frequencies
    calls, details = gene_calls(variants, ancestry="nfe", sex="MALE")

The score is a PRIORITIZATION score (0-1: how likely this variant is to matter for a rare disease),
not a clinical classification. Every number comes with plain-English evidence so a person can check it.

Data (built by scripts/download_variant_data.py + scripts/build_variant_db.py; optional):
  data/clinvar.sqlite   ClinVar GRCh38 (significance, review stars, old population AFs)
  data/genes_hg38.tsv   RefSeq Select / MANE gene regions (1-based, inclusive)

Everything runs locally: no variant ever leaves the computer.
"""
from __future__ import annotations

import gzip
import io
import math
import os
import re
import sqlite3
import threading
from bisect import bisect_right
from dataclasses import dataclass, field

from .config import Config
from .family import (UNLISTED, cis_by_parents, dominant_factor, family_check, origin_text, parent_state,
                     recessive_factor)
from .genotype import GeneCall

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

POPULATIONS = {
    "afr": "African/African American",
    "amr": "Latino/Admixed American",
    "asj": "Ashkenazi Jewish",
    "eas": "East Asian",
    "fin": "Finnish",
    "mid": "Middle Eastern",
    "nfe": "non-Finnish European",
    "sas": "South Asian",
    "unknown": "unknown",
}
POP_LABEL = dict(POPULATIONS, all="all populations", max="highest population (grpmax)",
                 clinvar="ESP/ExAC/1000 Genomes (via ClinVar)")

# GRCh38 pseudoautosomal regions: X/Y act like autosomes here, so males are diploid.
PAR = {"X": [(10001, 2781479), (155701383, 156030895)], "Y": [(10001, 2781479), (56887903, 57217415)]}

# Sequence Ontology consequences, most severe first (VEP order, plus SnpEff and our coarse terms).
# value: (prior score, strength word, plain-English description)
CONSEQUENCES = {
    "transcript_ablation": (0.95, "strong", "deletes the whole gene"),
    "exon_loss_variant": (0.9, "strong", "deletes an exon"),
    "splice_acceptor_variant": (0.9, "strong", "hits an essential splice site (acceptor)"),
    "splice_donor_variant": (0.9, "strong", "hits an essential splice site (donor)"),
    "stop_gained": (0.9, "strong", "creates a premature stop codon"),
    "frameshift_variant": (0.9, "strong", "shifts the reading frame"),
    "start_lost": (0.85, "strong", "removes the start codon"),
    "stop_lost": (0.7, "moderate", "removes the stop codon"),
    "transcript_amplification": (0.5, "moderate", "duplicates the whole gene"),
    "feature_elongation": (0.4, "supporting", "lengthens the transcript"),
    "feature_truncation": (0.4, "supporting", "shortens the transcript"),
    "disruptive_inframe_insertion": (0.55, "moderate", "inserts amino acids without shifting the frame"),
    "disruptive_inframe_deletion": (0.55, "moderate", "removes amino acids without shifting the frame"),
    "conservative_inframe_insertion": (0.5, "moderate", "inserts amino acids without shifting the frame"),
    "conservative_inframe_deletion": (0.5, "moderate", "removes amino acids without shifting the frame"),
    "inframe_insertion": (0.55, "moderate", "inserts amino acids without shifting the frame"),
    "inframe_deletion": (0.55, "moderate", "removes amino acids without shifting the frame"),
    "missense_variant": (0.45, "moderate", "changes one amino acid (missense)"),
    "protein_altering_variant": (0.45, "moderate", "changes the protein"),
    "coding_sequence_variant": (0.3, "supporting",
                                "changes a protein-coding base (missense or silent: unknown without annotation)"),
    "splice_donor_5th_base_variant": (0.35, "supporting", "is near a splice site (donor +5)"),
    "splice_region_variant": (0.3, "supporting", "is near a splice site"),
    "splice_donor_region_variant": (0.3, "supporting", "is near a splice site (donor region)"),
    "splice_polypyrimidine_tract_variant": (0.15, "supporting", "is in the splice polypyrimidine tract"),
    "incomplete_terminal_codon_variant": (0.2, "supporting", "changes an incomplete final codon"),
    "start_retained_variant": (0.05, "against", "keeps the start codon"),
    "stop_retained_variant": (0.05, "against", "keeps the stop codon"),
    "synonymous_variant": (0.04, "against", "does not change the protein (synonymous)"),
    "mature_miRNA_variant": (0.15, "supporting", "is in a microRNA"),
    "5_prime_UTR_premature_start_codon_gain_variant": (0.2, "supporting", "may add an upstream start codon"),
    "5_prime_UTR_variant": (0.1, "against", "is in the 5' untranslated region"),
    "3_prime_UTR_variant": (0.07, "against", "is in the 3' untranslated region"),
    "non_coding_transcript_exon_variant": (0.1, "against", "is in a non-coding RNA exon"),
    "intron_variant": (0.04, "against", "is in an intron"),
    "NMD_transcript_variant": (0.05, "against", "is in a transcript destined for decay"),
    "non_coding_transcript_variant": (0.05, "against", "is in a non-coding RNA"),
    "intragenic_variant": (0.04, "against", "is inside a gene, outside known transcripts"),
    "coding_transcript_variant": (0.05, "against", "is in a coding transcript"),
    "upstream_gene_variant": (0.03, "against", "is upstream of the gene"),
    "downstream_gene_variant": (0.02, "against", "is downstream of the gene"),
    "TFBS_ablation": (0.05, "against", "removes a regulatory site"),
    "regulatory_region_variant": (0.03, "against", "is in a regulatory region"),
    "intergenic_variant": (0.01, "against", "is between genes"),
    "intergenic_region": (0.01, "against", "is between genes"),
}
SEVERITY = {c: i for i, c in enumerate(CONSEQUENCES)}
# ClinVar MC / older SO names -> the terms above ('' = ignore)
TERM_ALIASES = {"nonsense": "stop_gained", "initiator_codon_variant": "start_lost",
                "inframe_indel": "inframe_deletion", "non-coding_transcript_variant": "non_coding_transcript_variant",
                "genic_upstream_transcript_variant": "intron_variant",
                "genic_downstream_transcript_variant": "intron_variant", "no_sequence_alteration": "",
                "5_prime_UTR_premature_start_codon_gain_variant": "5_prime_UTR_premature_start_codon_gain_variant",
                "non_coding_exon_variant": "non_coding_transcript_exon_variant"}
# GRCh38 RefSeq accessions, to rebuild ClinVar's genomic HGVS (stored without them to save space)
GRCH38_ACC = {"1": "NC_000001.11", "2": "NC_000002.12", "3": "NC_000003.12", "4": "NC_000004.12",
              "5": "NC_000005.10", "6": "NC_000006.12", "7": "NC_000007.14", "8": "NC_000008.11",
              "9": "NC_000009.12", "10": "NC_000010.11", "11": "NC_000011.10", "12": "NC_000012.12",
              "13": "NC_000013.11", "14": "NC_000014.9", "15": "NC_000015.10", "16": "NC_000016.10",
              "17": "NC_000017.11", "18": "NC_000018.10", "19": "NC_000019.10", "20": "NC_000020.11",
              "21": "NC_000021.9", "22": "NC_000022.11", "X": "NC_000023.11", "Y": "NC_000024.10",
              "MT": "NC_012920.1"}
LOF = {"transcript_ablation", "exon_loss_variant", "splice_acceptor_variant", "splice_donor_variant",
       "stop_gained", "frameshift_variant", "start_lost"}
MISSENSE = {"missense_variant", "protein_altering_variant", "coding_sequence_variant"}
UNKNOWN_CONSEQUENCE = (0.2, "supporting", "has an unknown effect (no annotation or gene table)")

SIG_TEXT = {"pathogenic": "pathogenic", "likely_pathogenic": "likely pathogenic", "uncertain": "uncertain",
            "likely_benign": "likely benign", "benign": "benign", "conflicting": "conflicting",
            "other": "other (e.g. risk factor / drug response)"}
STAR_TEXT = {0: "no review criteria", 1: "1 star", 2: "2 stars, several labs agree",
             3: "3 stars, expert panel", 4: "4 stars, practice guideline"}


@dataclass
class Variant:
    chrom: str          # no 'chr'; 'MT' for mitochondria
    pos: int            # 1-based, after trimming bases shared by REF and ALT
    ref: str
    alt: str
    gt: str             # the sample's GT as written in the VCF (allele numbers are the original ones)
    zygosity: str       # het | hom | hemi
    info: dict          # INFO for this ALT (Number=A/R lists already reduced to this allele)
    id: str = "."
    phase: int | None = None     # 0/1 = which phased haplotype carries ALT; None if unphased
    phase_set: str = ""
    csq: list = field(default_factory=list, repr=False)   # VEP CSQ entries (dicts) for this ALT
    ann: list = field(default_factory=list, repr=False)   # SnpEff ANN entries (dicts) for this ALT
    meta: dict = field(default_factory=dict, repr=False)  # shared header facts for the whole file
    # filled by annotate()
    gene: str = ""
    consequence: str = ""        # SO term, most severe
    location: str = ""           # coarse class (region annotation only): coding_exon, splice_region, ...
    annotation_source: str = ""  # vep | snpeff | clinvar | gene_table | ""
    hgvsc: str = ""
    hgvsp: str = ""
    hgvs: str = ""               # ClinVar genomic HGVS
    clinvar_sig: str = ""
    clinvar_stars: int = 0
    clinvar_id: str = ""
    pop_af: dict = field(default_factory=dict)   # population code ('all', 'max', 'afr', ...) -> AF
    cadd: float | None = None
    revel: float | None = None
    parents: tuple | None = None  # (mother's, father's) state for this variant; see twentygenes/family.py


# ----------------------------------------------------------------------------- VCF reading
def norm_chrom(c: str) -> str:
    """'chr1' -> '1', 'chrM'/'M' -> 'MT'."""
    if c[:3].lower() == "chr":
        c = c[3:]
    return "MT" if c in ("M", "m", "MT", "mt") else c.upper() if c in ("x", "y") else c


def _trim(pos, ref, alt):
    """Drop bases shared by REF and ALT (suffix, then prefix), keeping at least one base each,
    so a split multi-allelic record matches ClinVar's minimal representation."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def _open_lines(path_or_text):
    if isinstance(path_or_text, bytes):
        if path_or_text[:2] == b"\x1f\x8b":
            path_or_text = gzip.decompress(path_or_text)
        return io.StringIO(path_or_text.decode("utf-8", errors="replace"))
    if "\n" in path_or_text or path_or_text.startswith("##"):
        return io.StringIO(path_or_text)
    with open(path_or_text, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path_or_text, "rt", encoding="utf-8", errors="replace")
    return open(path_or_text, encoding="utf-8", errors="replace")


_HDR_FIELD = re.compile(r'(\w+)=("(?:[^"\\]|\\.)*"|[^,>]*)')


def _parse_header_line(line):
    """'##INFO=<ID=X,Number=A,...>' -> dict."""
    body = line.split("=<", 1)[1].rstrip().rstrip(">")
    return {k: v.strip('"') for k, v in _HDR_FIELD.findall(body)}


def _vep_alleles(ref, alts):
    """VEP's CSQ 'Allele' strings: if every allele shares its first base, VEP drops it ('' -> '-')."""
    alleles = [ref] + alts
    if all(len(a) > 0 for a in alleles) and len({a[0] for a in alleles}) == 1 and any(len(a) != 1 for a in alleles):
        return [a[1:] or "-" for a in alts]
    return list(alts)


def _sample_index(samples, sample):
    if isinstance(sample, int):
        return sample
    if sample not in samples:
        raise ValueError(f"sample {sample!r} not in VCF (samples: {', '.join(samples[:10])})")
    return samples.index(sample)


def read_vcf(path_or_text, sample=None, mother=None, father=None, any_filter=False) -> list:
    """Read a VCF (path to .vcf/.vcf.gz, or the file's text/bytes) into Variant records, one per
    ALT allele the sample carries. sample: name or 0-based index (default: first sample). mother / father:
    the parents' samples in the same file (fills Variant.parents). any_filter: keep filtered records too.

    Skipped: FILTER other than PASS/'.', symbolic ALTs (<DEL>, breakends, '*'), no-calls and alleles
    the sample does not carry. No FORMAT/GT (e.g. an annotated sites-only file) -> treated as het."""
    info_defs, csq_fields, ann_fields = {}, [], []
    samples, s_idx = [], None
    out = []
    meta = {"any_filter": any_filter, "info": info_defs, "csq_fields": csq_fields, "ann_fields": ann_fields}
    fh = _open_lines(path_or_text)
    try:
        for line in fh:
            if line.startswith("##"):
                if line.startswith("##INFO=<"):
                    d = _parse_header_line(line)
                    info_defs[d.get("ID", "")] = d
                    desc = d.get("Description", "")
                    if d.get("ID") == "CSQ" and "Format:" in desc:
                        csq_fields[:] = [x.strip() for x in desc.split("Format:", 1)[1].split("|")]
                    elif d.get("ID") == "ANN":
                        m = re.search(r"'([^']+)'", desc)
                        if m:
                            ann_fields[:] = [x.strip() for x in m.group(1).split("|")]
                continue
            if line.startswith("#"):
                cols = line.lstrip("#").rstrip("\n\r").split("\t")
                samples = cols[9:]
                if samples:
                    s_idx = 0 if sample is None else _sample_index(samples, sample)
                    if mother is not None or father is not None:
                        meta["parents"] = tuple(None if p is None else _sample_index(samples, p) for p in (mother, father))
                        if s_idx in meta["parents"] or meta["parents"][0] == meta["parents"][1]:
                            raise ValueError("the child, mother and father must be different samples")
                meta["samples"] = samples
                meta["sample"] = samples[s_idx] if samples else None
                meta["af_is_population"] = _af_is_population(info_defs)
                meta["has_freq"] = meta["af_is_population"] or any(
                    _freq_key(k) for k in list(info_defs) + csq_fields)
                continue
            if not line.strip():
                continue
            out.extend(_parse_record(line.rstrip("\n\r").split("\t"), s_idx, meta))
    finally:
        fh.close()
    return out


def attach_parents(variants, mother=None, father=None):
    """Fill Variant.parents from the parents' own VCFs (path, text or bytes; None = not available). A variant that
    isn't in a parent's file counts as "not listed", never as shown to be absent."""
    seen = []
    for source in (mother, father):
        seen.append(None if source is None else {(v.chrom, v.pos, v.ref, v.alt): 1 if v.zygosity == "het" else 2
                                                 for v in read_vcf(source, any_filter=True)})
    for v in variants:
        key = (v.chrom, v.pos, v.ref, v.alt)
        v.parents = tuple(None if s is None else s.get(key, UNLISTED) for s in seen)
    return variants


def _af_is_population(info_defs):
    """Plain INFO/AF is usually the allele frequency in THIS file (0.5 for a het call), not gnomAD.
    Trust it as a population frequency only if the header says so or gnomAD per-population fields exist."""
    d = info_defs.get("AF")
    if d and re.search(r"gnomad|population|exac|1000 ?genomes", d.get("Description", ""), re.I):
        return True
    return any(re.fullmatch(r"AF_(afr|nfe|eas|sas|amr|grpmax|popmax)", k) for k in info_defs)


def _parse_record(f, s_idx, meta):
    if len(f) < 8:
        return []
    filt = f[6]
    if filt not in ("PASS", ".", "") and not meta["any_filter"]:
        return []
    chrom, pos, ref = norm_chrom(f[0]), int(f[1]), f[3].upper()
    alts = f[4].split(",")
    n_alt = len(alts)
    raw_info = {}
    for kv in f[7].split(";"):
        if kv and kv != ".":
            k, eq, v = kv.partition("=")
            raw_info[k] = v if eq else True

    # genotype
    gt, alleles, phased, ps = "", None, False, ""
    if s_idx is not None and len(f) > 9 + s_idx:
        keys = f[8].split(":")
        vals = f[9 + s_idx].split(":")
        fmt = dict(zip(keys, vals))
        gt = fmt.get("GT", "")
        ps = fmt.get("PS", "") if fmt.get("PS", ".") != "." else ""
        if gt:
            phased = "|" in gt
            alleles = re.split(r"[/|]", gt)
            if all(a == "." for a in alleles):
                return []                                   # no-call

    info_defs = meta["info"]
    vep_alleles = _vep_alleles(ref, alts)
    out = []
    for k, alt in enumerate(alts, start=1):
        alt = alt.upper()
        if alt in ("*", ".", "") or alt.startswith("<") or "[" in alt or "]" in alt:
            continue
        if alleles is None:
            zyg, phase = "het", None
        else:
            n = sum(1 for a in alleles if a == str(k))
            if n == 0:
                continue                                    # sample does not carry this ALT
            called = [a for a in alleles if a != "."]
            if len(alleles) == 1:
                zyg = "hemi"
            elif n == len(called) and len(called) >= 2:
                zyg = "hom"
            else:
                zyg = "het"
            phase = alleles.index(str(k)) if (phased and zyg == "het" and len(alleles) == 2) else None
        info = {}
        for key, val in raw_info.items():
            if val is True or key in ("CSQ", "ANN"):
                info[key] = val
                continue
            num = info_defs.get(key, {}).get("Number")
            parts = val.split(",")
            if num == "A" and len(parts) == n_alt:
                info[key] = parts[k - 1]
            elif num == "R" and len(parts) == n_alt + 1:
                info[key] = ",".join((parts[0], parts[k]))
            elif num is None and n_alt > 1 and len(parts) == n_alt:
                info[key] = parts[k - 1]                    # undeclared but clearly per-ALT
            else:
                info[key] = val
        p, r, a = _trim(pos, ref, alt)
        v = Variant(chrom, p, r, a, gt or "", zyg, info, id=f[2], phase=phase, phase_set=ps, meta=meta)
        if meta.get("parents"):
            v.parents = tuple(None if i is None or len(f) <= 9 + i else
                              parent_state(dict(zip(f[8].split(":"), f[9 + i].split(":"))), k) for i in meta["parents"])
        if meta["csq_fields"] and isinstance(raw_info.get("CSQ"), str):
            v.csq = _entries(raw_info["CSQ"], meta["csq_fields"], "Allele", vep_alleles[k - 1], k, n_alt, alt)
        if meta["ann_fields"] and isinstance(raw_info.get("ANN"), str):
            v.ann = _entries(raw_info["ANN"], meta["ann_fields"], "Allele", alt, k, n_alt, alt)
        out.append(v)
    return out


def _entries(raw, fields, allele_key, allele, k, n_alt, alt):
    """Split a CSQ/ANN value into dicts and keep those for this ALT allele."""
    rows = [dict(zip(fields, e.split("|"))) for e in raw.split(",")]
    if rows and "ALLELE_NUM" in rows[0]:
        return [r for r in rows if r.get("ALLELE_NUM") == str(k)]
    keep = [r for r in rows if r.get(allele_key, r.get("Allele", "")) in (allele, alt)]
    if not keep and n_alt == 1:
        keep = rows
    return keep


# ----------------------------------------------------------------------------- data files
class VariantDB:
    """Lazy access to data/clinvar.sqlite and data/genes_hg38.tsv. Either may be missing:
    then that annotation is skipped and self.warnings says so."""

    def __init__(self, data_dir: str | None = None, clinvar_path=None, genes_path=None):
        data_dir = data_dir or DATA
        self.clinvar_path = clinvar_path or os.path.join(data_dir, "clinvar.sqlite")
        self.genes_path = genes_path or os.path.join(data_dir, "genes_hg38.tsv")
        self.warnings: list = []
        self._con = None
        self._con_tried = False
        self._genes = None
        self._lock = threading.Lock()

    # ClinVar
    def _connect(self):
        if not self._con_tried:
            self._con_tried = True
            if os.path.exists(self.clinvar_path):
                uri = "file:" + self.clinvar_path.replace("\\", "/") + "?mode=ro"
                self._con = sqlite3.connect(uri, uri=True, check_same_thread=False)
            else:
                self.warnings.append("ClinVar database not found (run scripts/download_variant_data.py and "
                                     "scripts/build_variant_db.py): ClinVar evidence skipped")
        return self._con

    def clinvar(self, chrom, pos, ref, alt):
        """-> dict(sig, stars, af, clinvar_id, hgvs, gene, mc) or None."""
        con = self._connect()
        if con is None:
            return None
        with self._lock:
            rows = con.execute("SELECT sig, stars, af, clinvar_id, hgvs, gene, mc FROM clinvar "
                               "WHERE chrom=? AND pos=? AND ref=? AND alt=?", (chrom, pos, ref, alt)).fetchall()
        if not rows:
            return None
        r = max(rows, key=lambda x: x[1] or 0)
        return dict(zip(("sig", "stars", "af", "clinvar_id", "hgvs", "gene", "mc"), r))

    def clinvar_many(self, keys, chunk=500):
        """keys: iterable of (chrom, pos, ref, alt) -> {key: dict} for those found (batched queries)."""
        con = self._connect()
        if con is None:
            return {}
        wanted = set(keys)
        by_chrom = {}
        for c, p, _, _ in wanted:
            by_chrom.setdefault(c, set()).add(p)
        out = {}
        cols = ("sig", "stars", "af", "clinvar_id", "hgvs", "gene", "mc")
        with self._lock:
            for c, ps in by_chrom.items():
                ps = sorted(ps)
                for i in range(0, len(ps), chunk):
                    part = ps[i:i + chunk]
                    q = (f"SELECT pos, ref, alt, {', '.join(cols)} FROM clinvar WHERE chrom=? AND pos IN "
                         f"({','.join('?' * len(part))})")
                    for row in con.execute(q, [c] + part):
                        key = (c, row[0], row[1], row[2])
                        if key in wanted and (key not in out or (row[4] or 0) > (out[key]["stars"] or 0)):
                            out[key] = dict(zip(cols, row[3:]))
        return out

    # genes
    def _load_genes(self):
        if self._genes is not None:
            return self._genes
        self._genes = {}
        if not os.path.exists(self.genes_path):
            self.warnings.append("gene table data/genes_hg38.tsv not found: variants without VEP/SnpEff "
                                 "annotation get no gene")
            return self._genes
        by_chrom = {}
        with open(self.genes_path, encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(header, line.rstrip("\n").split("\t")))
                g = {"gene": r["gene"], "chrom": r["chrom"], "strand": r["strand"],
                     "tx_start": int(r["tx_start"]), "tx_end": int(r["tx_end"]),
                     "cds_start": int(r["cds_start"]), "cds_end": int(r["cds_end"]),
                     "exons": list(zip(map(int, r["exon_starts"].split(",")), map(int, r["exon_ends"].split(","))))}
                by_chrom.setdefault(g["chrom"], []).append(g)
        for c, gs in by_chrom.items():
            gs.sort(key=lambda g: g["tx_start"])
            self._genes[c] = (gs, [g["tx_start"] for g in gs], max(g["tx_end"] - g["tx_start"] for g in gs))
        return self._genes

    @property
    def has_genes(self) -> bool:
        return bool(self._load_genes())

    def genes_near(self, chrom, start, end, flank=1000):
        """Genes whose transcript lies within `flank` bp of [start, end]."""
        hit = self._load_genes().get(chrom)
        if not hit:
            return []
        gs, starts, maxlen = hit
        i = bisect_right(starts, end + flank)
        out = []
        while i > 0:
            i -= 1
            g = gs[i]
            if g["tx_start"] < start - flank - maxlen:
                break
            if g["tx_end"] >= start - flank:
                out.append(g)
        return out


# ----------------------------------------------------------------------------- annotation
def _region_consequence(g, s, e, ref, alt):
    """(SO term, coarse class) of the span [s, e] relative to gene g, from coordinates alone.

    NOTE: there is no reference genome here, so a single-base change inside a coding exon CANNOT be
    told apart as missense, synonymous or stop-gained: it is reported as coding_sequence_variant.
    What position + allele lengths DO tell us: frameshift vs in-frame indels, the start codon,
    essential splice sites (intronic +/-1-2) and the splice region (within 8 bp of an exon edge)."""
    plus = g["strand"] == "+"
    if e < g["tx_start"]:
        return ("upstream_gene_variant" if plus else "downstream_gene_variant",
                "upstream" if plus else "downstream")
    if s > g["tx_end"]:
        return ("downstream_gene_variant" if plus else "upstream_gene_variant",
                "downstream" if plus else "upstream")
    exons = g["exons"]
    last = len(exons) - 1

    def hits(a, b):
        return s <= b and e >= a

    near = False
    for i, (xs, xe) in enumerate(exons):
        if i > 0:       # left edge borders an intron: + strand acceptor, - strand donor
            if hits(xs - 2, xs - 1):
                return ("splice_acceptor_variant" if plus else "splice_donor_variant", "splice_region")
            near = near or hits(xs - 8, xs + 2)
        if i < last:    # right edge borders an intron: + strand donor, - strand acceptor
            if hits(xe + 1, xe + 2):
                return ("splice_donor_variant" if plus else "splice_acceptor_variant", "splice_region")
            near = near or hits(xe - 2, xe + 8)
    coding = g["cds_end"] > 0
    for xs, xe in exons:
        if not hits(xs, xe):
            continue
        if not coding:
            return "non_coding_transcript_exon_variant", "non_coding_exon"
        if hits(g["cds_start"], g["cds_end"]):
            if len(ref) != len(alt):
                d = abs(len(ref) - len(alt))
                if d % 3:
                    return "frameshift_variant", "coding_exon"
                return ("inframe_insertion" if len(alt) > len(ref) else "inframe_deletion"), "coding_exon"
            start_codon = (g["cds_start"], g["cds_start"] + 2) if plus else (g["cds_end"] - 2, g["cds_end"])
            if hits(*start_codon):
                return "start_lost", "coding_exon"     # any change to ATG loses the start codon
            if near:
                return "splice_region_variant", "splice_region"
            return "coding_sequence_variant", "coding_exon"
        five = (s < g["cds_start"]) if plus else (e > g["cds_end"])
        return ("5_prime_UTR_variant" if five else "3_prime_UTR_variant"), "utr"
    if near:
        return "splice_region_variant", "splice_region"
    return "intron_variant", "intron"


def most_severe(terms):
    """Most severe SO term of a list (ClinVar / older names mapped first; unknown terms rank last)."""
    terms = [TERM_ALIASES.get(t, t) for t in terms]
    terms = [t for t in terms if t]
    return min(terms, key=lambda t: SEVERITY.get(t, len(SEVERITY))) if terms else ""


_most_severe = most_severe


def expand_hgvs(chrom, pos, ref, alt, stored):
    """ClinVar genomic HGVS from the compact form in clinvar.sqlite: NULL = the plain SNV form,
    'g....' = add the chromosome accession, anything with ':' is already complete."""
    if stored and ":" in stored:
        return stored
    acc = GRCH38_ACC.get(chrom)
    if not acc:
        return stored or ""
    return f"{acc}:{stored or f'g.{pos}{ref}>{alt}'}"


def _num(x):
    """'0.3&0.5' / '0.3,0.5' / '.' -> max float or None."""
    if x is None or x is True:
        return None
    best = None
    for p in re.split(r"[&,|]", str(x)):
        try:
            f = float(p)
        except ValueError:
            continue
        if not math.isnan(f):
            best = f if best is None else max(best, f)
    return best


_POPS = "afr|amr|asj|eas|fin|mid|nfe|sas"
_FREQ_KEYS = [
    (re.compile(rf"^af_(?:joint_)?({_POPS})$", re.I), None),             # raw gnomAD: AF_afr, AF_joint_afr
    (re.compile(r"^af_(?:joint_)?(grpmax|popmax)$", re.I), "max"),       # raw gnomAD: AF_grpmax / AF_popmax
    (re.compile(rf"^gnomad[eg]?_({_POPS})_af$", re.I), None),             # VEP: gnomADe_AFR_AF
    (re.compile(r"^gnomad[eg]?_af$", re.I), "all"),                      # VEP: gnomADe_AF
    (re.compile(r"^max_af$", re.I), "max"),                              # VEP: MAX_AF
    (re.compile(rf"^gnomad\d*_(?:exome|genome)_({_POPS})$", re.I), None),  # ANNOVAR
    (re.compile(r"^gnomad\d*_(?:exome|genome)_(?:all|af)$", re.I), "all"),
    (re.compile(r"^gnomad\d*_(?:exome|genome)_af_(?:popmax|grpmax)$", re.I), "max"),
]


def _freq_key(key):
    for rx, pop in _FREQ_KEYS:
        m = rx.match(key)
        if m:
            return pop or m.group(1).lower()
    return None


def _collect_freqs(v):
    """Population AFs from INFO and the chosen CSQ entry (max over exome/genome sources)."""
    pops = {}

    def put(pop, val):
        f = _num(val)
        if f is not None:
            pops[pop] = max(f, pops.get(pop, 0.0))

    for k, val in v.info.items():
        if k == "AF":
            if v.meta.get("af_is_population"):
                put("all", val)
            continue
        pop = _freq_key(k)
        if pop:
            put(pop, val)
    for e in v.csq:
        for k, val in e.items():
            pop = _freq_key(k)
            if pop:
                put(pop, val)
    return pops


def _in_silico(v, entries):
    cadd = revel = None
    sources = [v.info] + entries
    for src in sources:
        for k in ("CADD_PHRED", "CADD_phred", "CADD"):
            if k in src:
                c = _num(src[k])
                if c is not None:
                    cadd = c if cadd is None else max(cadd, c)
        for k in ("REVEL", "REVEL_score", "REVEL_rankscore_raw"):
            if k in src:
                r = _num(src[k])
                if r is not None:
                    revel = r if revel is None else max(revel, r)
    return cadd, revel


def _pick_entry(entries, term_key, gene_key):
    """Most severe annotation entry that names a gene; ties go to MANE / canonical / PICK."""
    best, best_key = None, None
    for e in entries:
        term = _most_severe(re.split(r"[&,]", e.get(term_key, "")))
        if not term:
            continue
        flag = 0 if (e.get("PICK") == "1" or e.get("MANE_SELECT") or e.get("CANONICAL") == "YES") else 1
        key = (0 if e.get(gene_key) else 1, SEVERITY.get(term, len(SEVERITY)), flag)
        if best_key is None or key < best_key:
            best, best_key = (e, term), key
    return best


def _is_male(sex):
    return (sex or "").strip().upper() in ("MALE", "M", "XY")


def _in_par(chrom, pos):
    return any(a <= pos <= b for a, b in PAR.get(chrom, []))


def apply_sex(variants, sex):
    """Male chrX outside the PARs, and chrY: one copy only, so any call is hemizygous."""
    if _is_male(sex):
        for v in variants:
            if v.chrom in ("X", "Y") and not _in_par(v.chrom, v.pos) and v.zygosity in ("het", "hom"):
                v.zygosity = "hemi"
    return variants


def annotate(variants, db: VariantDB | None = None, sex=None):
    """Fill gene, consequence, ClinVar, population AF and CADD/REVEL on each Variant (in place).
    Order of trust for gene/consequence: VEP CSQ > SnpEff ANN > coordinates in genes_hg38.tsv.
    Returns the same list."""
    found = db.clinvar_many((v.chrom, v.pos, v.ref, v.alt) for v in variants) if db is not None else {}
    for v in variants:
        picked = _pick_entry(v.csq, "Consequence", "SYMBOL")
        if picked:
            e, term = picked
            v.gene, v.consequence, v.annotation_source = e.get("SYMBOL", ""), term, "vep"
            v.hgvsc, v.hgvsp = e.get("HGVSc", ""), e.get("HGVSp", "")
        else:
            picked = _pick_entry(v.ann, "Annotation", "Gene_Name")
            if picked:
                e, term = picked
                v.gene, v.consequence, v.annotation_source = e.get("Gene_Name", ""), term, "snpeff"
                v.hgvsc, v.hgvsp = e.get("HGVS.c", ""), e.get("HGVS.p", "")
        if not v.consequence and db is not None:
            s, e_ = v.pos, v.pos + max(len(v.ref), 1) - 1
            best = None
            for g in db.genes_near(v.chrom, s, e_):
                term, loc = _region_consequence(g, s, e_, v.ref, v.alt)
                if best is None or SEVERITY[term] < SEVERITY[best[1]]:
                    best = (g["gene"], term, loc)
            if best:
                v.gene, v.consequence, v.location = best
                v.annotation_source = "gene_table"
            elif db.has_genes:
                v.consequence, v.location, v.annotation_source = "intergenic_variant", "intergenic", "gene_table"
        cv = found.get((v.chrom, v.pos, v.ref, v.alt))
        if cv:
            v.clinvar_sig, v.clinvar_stars = cv["sig"], cv["stars"] or 0
            v.clinvar_id = str(cv["clinvar_id"] or "")
            v.hgvs = expand_hgvs(v.chrom, v.pos, v.ref, v.alt, cv["hgvs"])
            if not v.gene and cv["gene"]:
                v.gene = cv["gene"]
            # ClinVar's own consequence is exact (it knows the reference); prefer it over our coarse guess
            if cv.get("mc") and v.annotation_source in ("gene_table", ""):
                v.consequence = _most_severe(cv["mc"].split("&")) or v.consequence
                v.annotation_source = "clinvar"
        v.pop_af = _collect_freqs(v)
        if cv and cv["af"] is not None and not v.pop_af:
            v.pop_af["clinvar"] = cv["af"]
        v.cadd, v.revel = _in_silico(v, [picked[0]] if picked and v.annotation_source == "vep" else [])
    apply_sex(variants, sex)
    return variants


# ----------------------------------------------------------------------------- scoring
def pick_af(v: Variant, ancestry="unknown"):
    """(AF, population code) used for rarity, or (None, '') if the VCF carries no frequency.
    Known ancestry: that population's AF. Otherwise the highest population AF (gnomAD grpmax,
    which leaves out founder populations asj/fin/mid), else the max over listed populations."""
    p = v.pop_af
    if not p:
        return None, ""
    anc = (ancestry or "unknown").lower()
    if anc in p and anc != "unknown":
        return p[anc], anc
    if "max" in p:
        return p["max"], "max"
    per = {k: x for k, x in p.items() if k in POPULATIONS}
    if per:
        k = max(per, key=per.get)
        return per[k], k
    if "all" in p:
        return p["all"], "all"
    return p.get("clinvar"), "clinvar"


def _rarity(af):
    """1 = absent/ultra-rare ... ~0 = common. Log-linear between 1e-4 (1.0), 1e-3 (0.8), 1e-2 (0.4)."""
    if af is None or af <= 1e-4:
        return 1.0
    if af <= 1e-3:
        return 1.0 - 0.2 * (math.log10(af) + 4)
    if af <= 1e-2:
        return 0.8 - 0.4 * (math.log10(af) + 3)
    return 0.05 * math.sqrt(0.01 / af)       # 1% -> 0.05, 5% -> 0.022


def _fmt_af(af):
    if af == 0:
        return "0"
    return f"{100 * af:.2g}%" if af >= 0.001 else f"1 in {round(1 / af):,}"


def score_variant(v: Variant, ancestry="unknown"):
    """-> (score 0-1, evidence list). A prioritization score for rare disease, NOT a clinical
    classification. Combines: consequence (adjusted by REVEL/CADD), rarity, then ClinVar on top."""
    ev = []
    # consequence
    prior, strength, desc = CONSEQUENCES.get(v.consequence, UNKNOWN_CONSEQUENCE)
    where = f" in {v.gene}" if v.gene else ""
    if v.consequence:
        how = {"gene_table": " (from position only)", "clinvar": " (ClinVar)"}.get(v.annotation_source, "")
        ev.append({"kind": "consequence", "text": f"The variant {desc}{where}{how}.", "strength": strength})
    else:
        ev.append({"kind": "consequence", "text": f"Effect unknown: no annotation{where}.", "strength": "supporting"})
    c = prior
    # in silico predictors (missense / unknown coding change mostly)
    if v.revel is not None and v.consequence in MISSENSE:
        c = 0.1 + 0.8 * v.revel                   # REVEL 0.75 -> 0.7, 0.25 -> 0.3
        s = "moderate" if v.revel >= 0.75 else "supporting" if v.revel >= 0.5 else \
            "against" if v.revel < 0.25 else "supporting"
        ev.append({"kind": "in_silico", "strength": s,
                   "text": f"REVEL {v.revel:.2f}: " + ("predicted damaging." if v.revel >= 0.5 else
                                                      "predicted tolerated." if v.revel < 0.25 else "borderline.")})
    if v.cadd is not None:
        cs = 0.2 + 0.55 * min(max((v.cadd - 10) / 25, 0.0), 1.0)    # CADD 10 -> 0.2, 25 -> 0.53, 35 -> 0.75
        if v.revel is None and (v.consequence in MISSENSE or not v.consequence):
            c = cs
        elif v.consequence not in LOF:
            c = max(c, min(cs, 0.4))              # CADD can lift a non-coding variant, but only a little
        s = "supporting" if v.cadd >= 20 else "against" if v.cadd < 10 else "supporting"
        if v.cadd >= 20 or v.cadd < 10:
            ev.append({"kind": "in_silico", "strength": s,
                       "text": f"CADD {v.cadd:.1f}: " + ("among the most damaging 1% of possible changes."
                                                        if v.cadd >= 20 else "predicted harmless.")})
    # rarity
    af, pop = pick_af(v, ancestry)
    r = _rarity(af)
    if af is None:
        if v.meta.get("has_freq"):
            ev.append({"kind": "frequency", "strength": "moderate",
                       "text": "Not found in the population databases this VCF was annotated with."})
    else:
        who = POP_LABEL.get(pop, pop)
        if af > 0.01:
            ev.append({"kind": "frequency", "strength": "against",
                       "text": f"Common in {who} ({_fmt_af(af)}): unlikely to cause a rare disease."})
        elif af > 1e-3:
            ev.append({"kind": "frequency", "strength": "supporting",
                       "text": f"Uncommon in {who} ({_fmt_af(af)}): rare enough for a recessive disease."})
        else:
            ev.append({"kind": "frequency", "strength": "moderate",
                       "text": f"Very rare in {who} ({_fmt_af(af)})."})
    score = c * r
    # ClinVar
    sig, stars = v.clinvar_sig, v.clinvar_stars
    if sig:
        label = f"ClinVar: {SIG_TEXT.get(sig, sig)} ({STAR_TEXT.get(stars, f'{stars} stars')})"
        if sig in ("pathogenic", "likely_pathogenic"):
            cv = (0.82 if sig == "pathogenic" else 0.68) + 0.04 * min(stars, 4)
            if stars == 0:
                cv -= 0.07
            score = max(score, cv)               # a known disease variant stays high even if common
            strong = sig == "pathogenic" and stars >= 1
            ev.insert(0, {"kind": "clinvar", "strength": "strong" if strong else "moderate", "text": label + "."})
        elif sig in ("benign", "likely_benign"):
            if stars >= 1:
                score = min(score, 0.03 if sig == "benign" else 0.08)
            else:
                score *= 0.5
            ev.insert(0, {"kind": "clinvar", "strength": "against", "text": label + "."})
        elif sig == "conflicting":
            ev.insert(0, {"kind": "clinvar", "strength": "supporting",
                          "text": label + ": labs disagree, some call it harmful."})
        elif sig == "uncertain":
            ev.insert(0, {"kind": "clinvar", "strength": "supporting",
                          "text": label + ": seen before, effect not settled."})
    return round(min(max(score, 0.0), 1.0), 4), ev


# ----------------------------------------------------------------------------- per-gene calls
def clinvar_url(cid):
    return f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{cid}/" if cid else ""


def _cis(a: Variant, b: Variant):
    """True if two het variants are phased onto the same haplotype (so not compound het)."""
    return (a.phase is not None and b.phase is not None and a.phase == b.phase
            and a.phase_set == b.phase_set)


def _hits(items, cis):
    """(zygosity, score, the variants that count) of one gene. items: [(score, evidence, Variant)], best first."""
    best_s, _, best = items[0]
    if best.zygosity in ("hemi", "hom"):
        return best.zygosity, best_s, [best]
    hets = [t for t in items if t[2].zygosity == "het"]
    second = next((t for t in hets[1:] if not cis(hets[0][2], t[2])), None)
    # A weak second hit shouldn't hide a strong single (dominant) hit: call it comphet
    # only when the second variant is itself plausible (>= 0.3, or >= half the best).
    if second and second[0] >= min(0.3, 0.5 * best_s):
        return "comphet", second[0], [hets[0][2], second[2]]
    return "het", best_s, [best]


def _with_parents(items, status, cfg, boost):
    """GeneCall.family: the gene's call once the parents' DNA is known, or None if it says nothing."""
    if not any(v.parents and v.parents != (None, None) for _, _, v in items):
        return None
    zyg, score, used = _hits(items, lambda a, b: _cis(a, b) or cis_by_parents(a, b))
    score = boost(zyg, score)
    # as a dominant cause any one variant is enough: the best after its origin counts
    dom = max(s * dominant_factor(v, status, cfg) for s, _, v in items) / score
    return round(score, 4), zyg, dom, recessive_factor(zyg, used, status, cfg)


def gene_calls(variants, ancestry="unknown", sex=None, consanguineous=False, min_score=0.05, max_genes=500,
               parents=None, cfg=None):
    """Annotated variants -> (list[GeneCall] best first, details).

    One GeneCall per gene, from its qualifying variants (score >= min_score):
      hemi    best variant is hemizygous (male X/Y)
      hom     best variant is homozygous
      comphet >= 2 qualifying het variants not phased in cis, the second one plausible
              (score >= min(0.3, half the best)); score = the SECOND-best one, because a
              recessive disease needs both hits
      het     otherwise (best variant's score)
    consanguineous=True: parents share ancestry, so a homozygous recessive cause is more likely;
    hom calls get score = 1 - (1 - score) * 0.7 (e.g. 0.5 -> 0.65).

    parents: (mother's, father's) health, each healthy | affected | unknown. With Variant.parents filled, every
    call also gets .family (what the parents' DNA makes of it), and genes are kept by that.

    details: {gene: [ {chrom, pos, ref, alt, hgvs, hgvsc, hgvsp, gt, zygosity, consequence, location,
                       clinvar_sig, clinvar_stars, clinvar_id, clinvar_url, af, af_population,
                       af_population_label, cadd, revel, score, evidence}, ... ]}  best variant first.
    Only the top max_genes genes are kept."""
    apply_sex(variants, sex)
    cfg = cfg or Config()
    boost = lambda z, s: 1 - (1 - s) * 0.7 if consanguineous and z == "hom" else s  # noqa: E731
    by_gene = {}
    for v in variants:
        if not v.gene:
            continue
        s, ev = score_variant(v, ancestry)
        if s >= min_score:
            by_gene.setdefault(v.gene, []).append((s, ev, v))
    calls, details = [], {}
    for gene, items in by_gene.items():
        items.sort(key=lambda t: -t[0])
        zyg, score, _ = _hits(items, _cis)
        family = _with_parents(items, parents, cfg, boost) if parents else None
        calls.append(GeneCall(gene, round(boost(zyg, score), 4), zyg, family=family))
        rows = []
        for s, ev, v in items:
            origin = origin_text(v, parents) if parents else None
            if origin:
                ev = ev + [{"kind": "family", "text": origin[0], "strength": origin[1]}]
            af, pop = pick_af(v, ancestry)
            rows.append({"chrom": v.chrom, "pos": v.pos, "ref": v.ref, "alt": v.alt, "hgvs": v.hgvs,
                         "hgvsc": v.hgvsc, "hgvsp": v.hgvsp, "gt": v.gt, "zygosity": v.zygosity,
                         "consequence": v.consequence, "location": v.location,
                         "clinvar_sig": v.clinvar_sig, "clinvar_stars": v.clinvar_stars,
                         "clinvar_id": v.clinvar_id, "clinvar_url": clinvar_url(v.clinvar_id),
                         "af": af, "af_population": pop, "af_population_label": POP_LABEL.get(pop, pop),
                         "cadd": v.cadd, "revel": v.revel, "score": s, "evidence": ev})
        details[gene] = rows
    calls.sort(key=lambda c: -c.score)
    if len(calls) > max_genes:
        calls = sorted(sorted(calls, key=lambda c: -kept_by(c))[:max_genes], key=lambda c: -c.score)
    keep = {c.symbol for c in calls}
    return calls, {g: d for g, d in details.items() if g in keep}


def kept_by(call):
    """What decides whether a gene makes the list: its score, times its better factor with parents' DNA."""
    return call.family[0] * max(call.family[2:]) if call.family else call.score


def analyze_vcf(path_or_text, db: VariantDB | None = None, sample=None, ancestry="unknown", sex=None,
                consanguineous=False, min_score=0.05, mother=None, father=None, parents=("healthy", "healthy"),
                family_file=False, cfg=None):
    """One call for a web server: -> (calls, details, warnings).

    mother / father: the parents' own VCFs, or with family_file their sample names in this one.
    parents: each parent's health (healthy | affected | unknown)."""
    db = db if db is not None else VariantDB()
    if family_file:
        variants = read_vcf(path_or_text, sample=sample, mother=mother, father=father)
    else:
        variants = read_vcf(path_or_text, sample=sample)
        if mother is not None or father is not None:
            attach_parents(variants, mother, father)
    problem = family_check(variants)
    if problem:
        for v in variants:
            v.parents = None
    annotate(variants, db, sex=sex)
    warnings = ([problem] if problem else []) + list(db.warnings)
    names = variants[0].meta.get("samples") or [] if variants else []
    if sample is None and len(names) > 1:
        warnings.append(f"This file holds {len(names)} samples; the first one ({names[0]}) was read as the patient.")
    if variants and not any(v.pop_af for v in variants):
        warnings.append("This VCF carries no population frequencies (gnomAD); rarity is unknown except for "
                        "ClinVar-listed variants. Annotate it with VEP (--af_gnomade --af_gnomadg) for better results.")
    if variants and not any(v.annotation_source in ("vep", "snpeff") for v in variants):
        warnings.append("No VEP/SnpEff annotation: protein effects come from gene coordinates only, so missense "
                        "and synonymous changes cannot be told apart (except for ClinVar-listed variants).")
    calls, details = gene_calls(variants, ancestry=ancestry, sex=sex, consanguineous=consanguineous,
                                min_score=min_score, parents=parents if any(v.parents for v in variants) else None, cfg=cfg)
    return calls, details, warnings
