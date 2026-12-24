"""Extra indicators beyond symptoms: the TYPE of the patient's variant, and how often healthy people
carry an equally suspicious variant in the same gene (GeneRates, at the end).

Many genes cause different diseases through different kinds of variant: loss of function
(nonsense, frameshift, canonical splice, deletions) vs missense (often gain of function or
dominant negative). SCN1A, FGFR3, PTPN11, RET and COL7A1 are classic examples. Phenopacket Store
records each patient's variant, so P(variant type | disease) can be learned from OTHER published
patients (never from the patient's own paper).

Variant types: "lof", "missense", "other" (in-frame indels, synonymous, unknown effect).
"""
from __future__ import annotations

import glob
import json
import math
import os
import pickle
import re
from bisect import bisect_left
from collections import Counter
from dataclasses import replace

TYPES = ("lof", "missense", "other")
_MISSENSE = re.compile(r"p\.\(?[A-Z][a-z]{2}\d+[A-Z][a-z]{2}\)?$")
_SPLICE = re.compile(r"c\.-?\d+[+-][12]\D|c\.-?\d+[+-][12]$")
_SEVERITY = {"lof": 2, "missense": 1, "other": 0}


def classify(vd: dict) -> str:
    """Variant type of a phenopacket variationDescriptor."""
    ex = {e.get("syntax"): e.get("value", "") for e in vd.get("expressions", [])}
    if vd.get("structuralType") or (not ex and vd.get("label")):
        label = (vd.get("structuralType", {}) or {}).get("label", "") + " " + vd.get("label", "")
        return "lof" if re.search(r"del|loss|inversion|transloc", label, re.I) else "other"
    p, c = ex.get("hgvs.p", ""), ex.get("hgvs.c", "")
    if "fs" in p or "Ter" in p or "*" in p.split(":")[-1] or "Met1?" in p:
        return "lof"
    if _SPLICE.search(c.split(":")[-1]):
        return "lof"
    if _MISSENSE.search(p):
        return "lof" if p.rstrip(")").endswith("Ter") else "missense"
    return "other"


def load_variant_types(folder: str, cache: str | None = None) -> dict:
    """{case id: {gene: variant type}}; the most severe type when a gene has several alleles."""
    if cache and os.path.exists(cache):
        with open(cache, "rb") as fh:
            return pickle.load(fh)
    out = {}
    for path in glob.glob(os.path.join(folder, "**", "*.json"), recursive=True):
        try:
            with open(path, encoding="utf-8") as fh:
                pp = json.load(fh)
        except (OSError, ValueError):
            continue
        cid = pp.get("id", os.path.basename(path))
        genes = {}
        for interp in pp.get("interpretations", []):
            for gi in interp.get("diagnosis", {}).get("genomicInterpretations", []):
                vd = gi.get("variantInterpretation", {}).get("variationDescriptor", {})
                sym = vd.get("geneContext", {}).get("symbol") or gi.get("gene", {}).get("symbol")
                if not sym or not vd:
                    continue
                t = classify(vd)
                if sym not in genes or _SEVERITY[t] > _SEVERITY[genes[sym]]:
                    genes[sym] = t
        if genes:
            out[cid] = genes
    if cache:
        with open(cache, "wb") as fh:
            pickle.dump(out, fh, protocol=pickle.HIGHEST_PROTOCOL)
    return out


def background(cfg) -> dict:
    """The fixed background mix (cfg.variant_class_bg "lof,missense,other"); falls back to
    10/78/12 when the setting names a mode ("auto", "gene")."""
    try:
        vals = [float(x) for x in cfg.variant_class_bg.split(",")]
    except ValueError:
        vals = [0.10, 0.78, 0.12]
    return dict(zip(TYPES, vals))


def gnomad_counts(path: str) -> dict:
    """{gene: (rare loss-of-function sites, rare missense sites)} observed in gnomAD v4.1
    (MANE Select transcript, else the canonical one). Used for realistic exome decoys and for
    the per-gene background ('gene' mode)."""
    import csv
    out, rank = {}, {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            g = row.get("gene")
            try:
                lof, mis = float(row["lof.obs"]), float(row["mis.obs"])
            except (KeyError, TypeError, ValueError):
                continue
            r = 2 if row.get("mane_select") == "true" else 1 if row.get("canonical") == "true" else 0
            if g and r >= rank.get(g, 0) and r > 0:
                out[g], rank[g] = (lof, mis), r
    return out


def gene_background(counts: dict, other: float = 0.05, pseudo: float = 2.0) -> dict:
    """{gene: {type: share}} of rare variants a healthy exome carries in that gene."""
    out = {}
    for g, (lof, mis) in counts.items():
        pl = (lof + pseudo * 0.045) / (lof + mis + pseudo)
        out[g] = {"lof": (1 - other) * pl, "missense": (1 - other) * (1 - pl), "other": other}
    return out


class VariantFit:
    """P(variant type | disease) for one patient (their own paper left out), plus the background
    the Belief divides by: fixed (cfg.variant_class_bg), "auto" (this patient's candidate list),
    or "gene" (each gene's gnomAD mix, needs gene_bg)."""

    def __init__(self, p_type, cfg, gene_bg=None):
        self.p_type, self.cfg, self.gene_bg = p_type, cfg, gene_bg
        self.mode = cfg.variant_class_bg if cfg.variant_class_bg in ("auto", "gene") else "fixed"

    def backgrounds(self, calls) -> dict:
        """{gene: {type: share}} for every call."""
        fixed = background(self.cfg)
        if self.mode == "auto":   # the patient's own candidate list, pulled toward the fixed mix
            n = {t: 0 for t in TYPES}
            for c in calls:
                if getattr(c, "vclass", "") in n:
                    n[c.vclass] += 1
            tot, k = sum(n.values()), 20.0
            mix = {t: (n[t] + k * fixed[t]) / (tot + k) for t in TYPES}
            return {c.symbol: mix for c in calls}
        if self.mode == "gene" and self.gene_bg:
            return {c.symbol: self.gene_bg.get(c.symbol, fixed) for c in calls}
        return {c.symbol: fixed for c in calls}

    def factor(self, disease, vtype, bg) -> float:
        if vtype not in TYPES or self.cfg.variant_class_weight <= 0:
            return 1.0
        if self.cfg.variant_class_boost_only and vtype != "lof":
            return 1.0
        f = (self.p_type(disease, vtype) / max(bg[vtype], 1e-6)) ** self.cfg.variant_class_weight
        return max(1.0, f) if self.cfg.variant_class_boost_only else f

    def __call__(self, disease, vtype):   # fixed-background factor (kept for simple use and tests)
        return self.factor(disease, vtype, background(self.cfg))


class VariantTypes:
    """P(variant type | disease) from published patients, leaving out chosen papers."""

    def __init__(self, cases, types: dict, paper_of):
        self.counts = {}        # disease -> {paper: [lof, missense, other]}
        tot = [0, 0, 0]
        for c in cases:
            g = c.genes[0][0] if c.genes else None
            t = types.get(c.case_id, {}).get(g)
            if t is None or not c.diseases:
                continue
            k = TYPES.index(t)
            p = paper_of(c)
            for d in c.diseases:
                self.counts.setdefault(d, {}).setdefault(p, [0, 0, 0])[k] += 1
            tot[k] += 1
        n = max(sum(tot), 1)
        self.mean = [x / n for x in tot]      # average over pathogenic variants

    def weigher(self, keep_paper, cfg, gene_bg=None) -> VariantFit:
        """A VariantFit: P(type | disease) from the kept papers' patients, smoothed toward the
        pathogenic-variant average with cfg.variant_class_prior_n pseudo-patients."""
        a = cfg.variant_class_prior_n
        memo = {}

        def p_type(d, t):
            if d not in memo:
                cnt = [0, 0, 0]
                for p, c in self.counts.get(d, {}).items():
                    if keep_paper(p):
                        cnt = [x + y for x, y in zip(cnt, c)]
                n = sum(cnt)
                memo[d] = [(cnt[k] + a * self.mean[k]) / (n + a) for k in range(3)]
            return memo[d][TYPES.index(t)]
        return VariantFit(p_type, cfg, gene_bg)


class GeneRates:
    """Share of healthy people whose own exome has a variant at least this suspicious in a gene."""

    def __init__(self, people):
        """people: one list of (gene, score, ...) per healthy person, scored like the patient's."""
        self.n, self.scores = len(people), {}
        for person in people:
            for gene, score, *_ in person:
                self.scores.setdefault(gene, []).append(score)
        for v in self.scores.values():
            v.sort()

    def save(self, path):
        """Counts only: {gene: {score: number of people}}. Scores are rounded up, so a patient's variant still
        counts as no more suspicious than the same variant in a healthy person."""
        genes = {g: {str(k): n for k, n in sorted(Counter(math.ceil(s * 1000 - 1e-6) / 1000 for s in v).items())}
                 for g, v in sorted(self.scores.items())}
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            json.dump({"people": self.n, "genes": genes}, fh, separators=(",", ":"))

    @classmethod
    def load(cls, path):
        with open(path, encoding="utf-8") as fh:
            raw = json.load(fh)
        out = cls([])
        out.n = raw["people"]
        out.scores = {g: sorted(float(s) for s, n in c.items() for _ in range(n)) for g, c in raw["genes"].items()}
        return out

    def rate(self, gene, score) -> float:
        v = self.scores.get(gene, ())
        return (len(v) - bisect_left(v, score - 1e-9)) / max(self.n, 1)

    def apply(self, calls, cfg) -> list:
        """The gene calls with their scores lowered by cfg.gene_rate_weight / gene_rate_eps."""
        w, eps = cfg.gene_rate_weight, cfg.gene_rate_eps
        if w <= 0:
            return calls
        return [replace(c, score=c.score * (eps / (eps + self.rate(c.symbol, c.score))) ** w) for c in calls]
