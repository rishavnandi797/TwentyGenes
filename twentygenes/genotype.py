"""Candidate genes from the patient's sequencing.

Phase 1 uses SYNTHETIC candidate lists (true gene(s) + realistic decoys) so you can
benchmark without patient data. Later, swap in real lists with load_candidates_tsv(),
for example from Exomiser output: one row per gene with a 0-1 variant score and zygosity.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np


@dataclass
class GeneCall:
    symbol: str
    score: float      # 0-1: how damaging the gene's best variant looks
    zygosity: str     # het | hom | hemi | comphet
    vclass: str = ""  # variant type: lof | missense | other ("" = unknown); see twentygenes/indicators.py
    dom: float = 1.0  # parents' DNA: weight of a dominant disease / a recessive one (twentygenes/family.py)
    rec: float = 1.0
    family: tuple | None = None   # (score, zygosity, dom, rec) with parents' DNA; used once family.apply_family is called


def synth_candidates(true_genes, kb, rng, n_decoys: int = 150, n_unknown: int = 0, unknown_pool=None,
                     true_vclass=None, vclass_bg=None, vclass_rng=None, exome=None):
    """true_genes: [(symbol, zygosity)]. Returns a shuffled list of GeneCall.

    n_decoys  : decoys drawn from known disease genes
    n_unknown : decoys drawn from genes with NO known disease (most real rare variants sit in
                such genes; they matter for the new-disease test). unknown_pool lists real gene
                names (from gnomAD/HPA); without it, placeholder names are used.

    True variants get scores from Beta(5,2) (mean ~0.71); decoys from Beta(2,4)
    (mean ~0.33). The distributions overlap on purpose so the variant score alone
    is not enough to find the answer.

    true_vclass {gene: variant type} and vclass_bg {type: share} (with its own vclass_rng, so the
    main random stream and hence paired runs are unchanged) give every call a variant type:
    the true genes their real one, decoys one drawn from the background.

    exome (realistic exome simulation, see scripts/leakfree_benchmark.py --exome gnomad):
      {"weight": {gene: rare variants gnomAD sees in it}, "types": {gene: {type: share}},
       "type_scores": bool}. Decoy genes are drawn in proportion to weight (genes with many rare
       variants turn up in more exomes), each decoy's variant type comes from its gene's own mix,
       and with type_scores every score depends on the variant type, as a pipeline's would.
    """
    truth = {g for g, _ in true_genes}
    pool = [g for g in kb.gene_pool() if g not in truth]
    def _pick(cands, n):
        if exome is None or not exome.get("weight"):
            return rng.choice(len(cands), size=n, replace=False)
        wt = exome["weight"]
        med = float(np.median(list(wt.values()))) if wt else 1.0
        w = np.array([wt.get(g, med) for g in cands], float)
        return rng.choice(len(cands), size=n, replace=False, p=w / w.sum())
    picks = [pool[i] for i in _pick(pool, min(n_decoys, len(pool)))]
    if n_unknown:
        upool = sorted(set(unknown_pool or []) - set(kb.gene_pool()) - truth)
        if len(upool) >= n_unknown:
            picks += [upool[i] for i in _pick(upool, n_unknown)]
        else:
            picks += [f"UNCHAR{i}" for i in range(n_unknown)]
    calls = [GeneCall(g, float(rng.beta(5, 2)), z) for g, z in true_genes]
    for g in picks:
        r = rng.random()
        z = "het" if r < 0.85 else ("hom" if r < 0.95 else "comphet")
        calls.append(GeneCall(g, float(rng.beta(2, 4)), z))
    if vclass_bg and vclass_rng is not None:
        truth_v = true_vclass or {}
        gene_types = (exome or {}).get("types") or {}
        for c in calls:
            if c.symbol in truth:
                c.vclass = truth_v.get(c.symbol, "")
                continue
            mix = gene_types.get(c.symbol, vclass_bg)
            types = list(mix)
            w = np.array([mix[t] for t in types], float)
            c.vclass = types[vclass_rng.choice(len(types), p=w / w.sum())]
        if exome and exome.get("type_scores"):
            for c in calls:
                a, b = (_TRUE_SCORE if c.symbol in truth else _DECOY_SCORE).get(c.vclass, (5, 2) if c.symbol in truth else (2, 4))
                c.score = float(vclass_rng.beta(a, b))
    rng.shuffle(calls)
    return calls


# variant score by type in a realistic pipeline: broken-gene variants look damaging whether or not
# they cause the disease (pre-registered, Experiment 4)
_TRUE_SCORE = {"lof": (6, 1.5), "missense": (4, 2.5), "other": (3, 3)}
_DECOY_SCORE = {"lof": (4, 2), "missense": (2, 4), "other": (2, 5)}


def load_candidates_tsv(path: str):
    """TSV with columns: gene, score, zygosity."""
    out = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.append(GeneCall(row["gene"], float(row["score"]), row.get("zygosity", "het")))
    return out


def inheritance_fits(modes: set, zygosity: str, sex: str | None) -> bool:
    """Does this genotype fit any of the disease's inheritance modes?"""
    if not modes:
        return True
    two_hits = zygosity in ("hom", "comphet")
    for m in modes:
        if m in ("AD", "XLD", "MT", "YL"):
            return True
        if m == "AR" and two_hits:
            return True
        if m in ("XLR", "XL"):
            if two_hits or zygosity == "hemi":
                return True
            if m == "XL" or (sex or "").upper() == "MALE":
                return True  # male X variants are often reported as het; XL is ambiguous
    return False


def inheritance_weight(modes: set, call: GeneCall, sex: str | None, mismatch: float) -> float:
    """Prior weight of a disease with these inheritance modes: 1 if the genotype fits, `mismatch` if not, times what
    the parents' DNA says (call.dom / call.rec, both 1 without it). The best-fitting mode counts."""
    if not modes:             # mode unknown: a single hit can only act alone
        return call.dom if call.zygosity == "het" else max(call.dom, call.rec)
    best = mismatch
    for m in modes:
        if inheritance_fits({m}, call.zygosity, sex):
            alone = m in ("AD", "XLD", "YL") or (m == "XL" and call.zygosity == "het")
            best = max(best, call.dom if alone else 1.0 if m == "MT" else call.rec)
    return best
