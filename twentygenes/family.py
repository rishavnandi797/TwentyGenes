"""Parents' DNA: what a variant's origin says about it.

A healthy person carries hundreds of genes with a rare, possibly damaging variant, nearly all of them inherited.
So a single-copy variant that a healthy parent also has is rarely the cause of a dominant disease, while one that
neither parent has (a new mutation) often is. Recessive causes are different: healthy parents are expected to carry
them. That is why every gene gets two factors, one for dominant and one for recessive diseases.

A parent's state for one variant:
  2, 1        number of copies the parent carries
  ABSENT      the family VCF says 0/0 with enough reads
  UNLISTED    not seen, but not shown to be absent (separate file, or too few reads)
  None        no information

The factors are likelihood ratios from published family studies, not fitted to patients (Config.parent_*).
"""
from __future__ import annotations

ABSENT, UNLISTED = 0, -1
STATUSES = ("healthy", "affected", "unknown")
MIN_READS = 8                 # fewer reads in a parent can miss a variant
MISMATCH_SHARE = 0.10         # more of the child's variants than this in neither parent: the files don't fit together


def parent_state(fmt: dict, k: int):
    """State of one parent for ALT number k, from the parent's column of a family VCF."""
    alleles = fmt.get("GT", ".").replace("|", "/").split("/")
    n = alleles.count(str(k))
    if n:
        return min(n, 2)
    if "." in alleles or not alleles[0]:
        return None
    ad = [int(x) if x.isdigit() else 0 for x in fmt.get("AD", "").split(",")]
    if len(ad) > k and ad[k] >= 2:
        return UNLISTED                             # some reads show it: missed, or in part of the parent's cells
    depth = int(fmt["DP"]) if fmt.get("DP", "").isdigit() else sum(ad)
    return ABSENT if depth >= MIN_READS else UNLISTED


def _has(state):
    return state is not None and state > 0


def cis_by_parents(a, b):
    """True if two variants came from the same parent, so they don't hit both copies of the gene."""
    if not a.parents or not b.parents or None in a.parents or None in b.parents:
        return False
    return any(_has(a.parents[i]) and _has(b.parents[i]) and not _has(a.parents[1 - i]) and not _has(b.parents[1 - i])
               for i in (0, 1))


def dominant_factor(v, status, cfg) -> float:
    """How much a variant's origin raises or lowers it as the single cause of a dominant disease."""
    if not v.parents or v.chrom == "MT":            # mitochondrial variants vary too much between mother and child
        return 1.0
    seen = list(zip(v.parents, status))
    if v.zygosity == "hemi":
        seen = seen[:1] if v.chrom == "X" else seen[1:]     # a boy's X comes from his mother, his Y from his father
    seen = [(s, st) for s, st in seen if s is not None]
    if not seen:
        return 1.0
    carriers = [st for s, st in seen if _has(s)]
    if carriers:
        return (cfg.parent_inherited if "healthy" in carriers else cfg.parent_affected if "affected" in carriers else 1.0)
    if any(st == "affected" for _, st in seen):
        return cfg.parent_affected_lacks            # the affected parent doesn't have it
    if len(seen) == 1 and v.zygosity != "hemi":     # only one parent known: it may come from the other
        return cfg.parent_one_lacks if seen[0][1] == "healthy" else 1.0
    return cfg.parent_new if all(s == ABSENT for s, _ in seen) else cfg.parent_new_unsure


def recessive_factor(zygosity, used, status, cfg) -> float:
    """The same for a recessive disease. used: the variant(s) that hit both copies."""
    if zygosity == "het":
        return 1.0
    for v in used:
        if v.parents:
            m, f = v.parents
            hit = (m == 2, f == 2 or (v.chrom == "X" and zygosity == "hemi" and _has(f)))
            if any(h and st == "healthy" for h, st in zip(hit, status)):
                return cfg.parent_same_genotype     # a healthy parent has the same two hits
    if zygosity == "hemi" and used and used[0].parents and used[0].chrom == "X" and not _has(used[0].parents[0]):
        return dominant_factor(used[0], status, cfg)        # new on a boy's X
    return 1.0


def family_check(variants):
    """None, or why the parents' data can't be used: too many of the child's variants are in neither parent."""
    vs = [v for v in variants if v.parents and v.chrom not in ("X", "Y", "MT")]
    known = [v for v in vs if None not in v.parents]
    if not known:                                   # one parent: a variant on both copies must be in that parent too
        known = [v for v in vs if v.zygosity == "hom" and v.parents != (None, None)]
    if len(known) < 50:
        return None
    share = sum(not any(_has(s) for s in v.parents) for v in known) / len(known)
    if share <= MISMATCH_SHARE:
        return None
    return (f"The family's files don't fit together ({100 * share:.0f}% of the variants checked are missing where they were "
            "expected), so the parents' DNA was not used. Common reasons are swapped samples and files made or filtered "
            "in different ways. This is not a test of family relationships.")


def origin_text(v, status):
    """(plain-English origin, strength word) or None."""
    if not v.parents or v.chrom == "MT":
        return None
    names = ("mother", "father")
    carriers = [i for i in (0, 1) if _has(v.parents[i])]
    word = lambda i: names[i] if status[i] == "unknown" else f"{status[i]} {names[i]}"  # noqa: E731
    if carriers:
        healthy = any(status[i] == "healthy" for i in carriers)
        return ("Also found in the " + " and the ".join(word(i) for i in carriers) + ".",
                "against" if healthy and v.zygosity == "het" else "supporting")
    known = [i for i in (0, 1) if v.parents[i] is not None and not (v.zygosity == "hemi" and i == (1 if v.chrom == "X" else 0))]
    if not known:
        return None
    sure = all(v.parents[i] == ABSENT for i in known)
    if len(known) == 2 or v.zygosity == "hemi":
        where = "either parent" if len(known) == 2 else f"the {names[known[0]]}"
        return (f"Not found in {where}: probably new in the child." if sure else
                f"Not listed for {where}: possibly new in the child, or missed in a parent.", "strong" if sure else "moderate")
    return f"Not found in the {word(known[0])}; the other parent is unknown.", "supporting"


def apply_family(calls):
    """Gene calls as the parents' DNA changes them (calls without parents' data stay as they are)."""
    from dataclasses import replace
    return [replace(c, score=c.family[0], zygosity=c.family[1], dom=c.family[2], rec=c.family[3], family=None) if c.family else c
            for c in calls]
