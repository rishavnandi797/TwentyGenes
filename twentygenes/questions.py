"""Pick the next question: the symptom whose answer is expected to shrink uncertainty the most."""
from __future__ import annotations

import numpy as np

from .costs import allowed, cost
from .model import noise


def _entropy(p, axis=-1):
    p = np.clip(p, 1e-300, 1.0)
    return -(p * np.log(p)).sum(axis=axis)


PHENOTYPIC_ABNORMALITY = "HP:0000118"


def organ_terms(kb) -> list:
    """The organ-system terms: direct children of 'Phenotypic abnormality' that the knowledge has."""
    out = kb.__dict__.get("_organ_terms")
    if out is None:
        out = sorted(t for t, ps in kb.onto.parents.items()
                     if PHENOTYPIC_ABNORMALITY in ps and t in kb.term_index)
        kb.__dict__["_organ_terms"] = out
    return out


def explainer_units(belief, k: int) -> list:
    """The k units (genes outside the most likely explanation) that best account for the 'yes'
    symptoms it leaves unexplained: prior x the best chance of one leftover symptom. A second cause
    that fits one or two leftover findings can rank too low to supply questions otherwise."""
    hyp, _ = belief.top_hypothesis()
    groups, left = belief.explain(hyp)
    if not left or not hyp:
        return []
    taken = {belief.unit_genes[i] for i in hyp}
    Y, _ = belief.unit_probs(left) if len(belief.units) <= 3000 else belief.probs_for(np.arange(len(belief.units)), left)
    score = belief.unit_prior * np.asarray(Y).max(1)
    score[[i for i, g in enumerate(belief.unit_genes) if g in taken]] = 0
    order = [int(i) for i in np.argsort(-score)[:k] if score[i] > 0]
    return order


def question_pool(belief, top_units: int | None = None) -> list:
    """Symptoms worth asking about: annotated features of the current front-runners and their parents."""
    kb, onto = belief.kb, belief.kb.onto
    top_units = top_units or belief.cfg.question_pool_units
    leaders = np.argsort(-belief.unit_marginals())[:top_units]

    yes = [t for t, a in belief.answers.items() if a == "yes"]
    no = [t for t, a in belief.answers.items() if a == "no"]
    implied_yes = onto.implied(yes)  # already known present (asked term or a more specific one is "yes")
    no_set = set(no)

    pool = set()
    for i in leaders:
        if belief.unit_rows[i] < 0:
            # possible new disease: ask about the organ systems its evidence points to,
            # and about features seen in matched patients with variants in the same gene
            g = belief.unit_genes[i]
            ev = belief.evidence
            if ev is not None:
                pool.update(t for t in ev.organs.get(g, ()) if t in kb.term_index)
            for prof in belief.matchmaker.get(g, []):
                pool.update(t for t in prof if onto.depth(t) >= 2 and t in kb.term_index)
            if belief.cfg.gene_profile_weight > 0:
                for d in belief.known_rows(g):   # the gene's known diseases (phenotypic expansion)
                    pool.update(kb.direct_terms[d])
            continue
        for t in kb.direct_terms[belief.unit_rows[i]]:
            pool.add(t)
            for p in onto.parents.get(t, ()):
                if onto.depth(p) >= 2:
                    pool.add(p)
    if belief.cfg.explainer_units > 0:
        for i in explainer_units(belief, belief.cfg.explainer_units):
            if belief.unit_rows[i] >= 0:
                for t in kb.direct_terms[belief.unit_rows[i]]:
                    pool.add(t)
                    for p in onto.parents.get(t, ()):
                        if onto.depth(p) >= 2:
                            pool.add(p)
    if belief.cfg.organ_questions:
        # broad review-of-systems questions ("any heart problems?"): a 'yes' in an organ system the
        # leading explanation doesn't touch is a lead to a further cause, wherever it ranks
        pool.update(organ_terms(kb))
    out = sorted(
        t for t in pool
        if t not in belief.answers and t not in implied_yes and not (onto.ancestors(t) & no_set)
    )
    if belief.cfg.demographic_filter:   # nothing about the other sex's anatomy, nothing too early for the age
        out = [t for t in out if allowed(t, onto, belief.age, belief.sex)]
    return out


def _answer_probs(belief, terms, hyp_idx):
    """P(yes | h) for each kept hypothesis and term, shape (H, T)."""
    leak = belief.leaks(terms)
    first, second, third = belief.h_first[hyp_idx], belief.h_second[hyp_idx], belief.h_third[hyp_idx]
    # only the units that appear in the kept hypotheses; position len(units) = "no unit"
    used = np.unique(np.concatenate([first, second, third]))
    used = used[used >= 0]
    remap = np.full(len(belief.units) + 1, len(used))
    remap[used] = np.arange(len(used))
    py, pn = belief.probs_for(used, terms)
    # pad with a zero row so "no unit" contributes a factor of 1
    py = np.vstack([py, np.zeros((1, py.shape[1]), py.dtype)])
    pn = np.vstack([pn, np.zeros((1, pn.shape[1]), pn.dtype)])
    first, second, third = remap[first], remap[second], remap[third]
    y_prod = (1 - py[first]) * (1 - py[second]) * (1 - py[third])
    n_prod = (1 - pn[first]) * (1 - pn[second]) * (1 - pn[third])
    fp, fn = noise(belief.cfg, True)            # the answer will be to a question
    p = 1 - y_prod * (1 - leak)
    a = p * (1 - fn) + (1 - p) * fp
    pn = 1 - n_prod * (1 - leak)
    b = pn * fn + (1 - pn) * (1 - fp)
    return a / (a + b)


def information_gain(belief, terms, mass: float = 0.999, max_hyps: int | None = None):
    if not terms:
        return np.array([])
    max_hyps = max_hyps or belief.cfg.ig_max_hyps
    # only the explanations that carry 99.9% of the probability matter for choosing a question
    order = np.argsort(-belief.post)
    cut = int(np.searchsorted(np.cumsum(belief.post[order]), mass)) + 1
    keep = order[:min(cut, max_hyps)]
    post = belief.post[keep] / belief.post[keep].sum()
    q = _answer_probs(belief, terms, keep)                  # (H, T)
    p_yes = post @ q                                        # (T,)
    post_yes = post[:, None] * q / np.maximum(p_yes, 1e-300)
    post_no = post[:, None] * (1 - q) / np.maximum(1 - p_yes, 1e-300)
    if belief.cfg.ig_target == "genes":
        # the goal is the gene set: hypotheses naming different entries of the same gene(s) are
        # pooled, so a question that only tells subtypes of one gene apart is worth nothing
        lab = _gene_set_labels(belief, keep)
        n = lab.max() + 1
        M = np.zeros((n, len(keep)))
        M[lab, np.arange(len(keep))] = 1.0
        post, post_yes, post_no = M @ post, M @ post_yes, M @ post_no
    h_after = p_yes * _entropy(post_yes, 0) + (1 - p_yes) * _entropy(post_no, 0)
    return (_entropy(post) - h_after) * (1 - belief.cfg.p_unknown_answer)


def _gene_set_labels(belief, hyp_idx):
    """An integer label per hypothesis: equal for hypotheses that name the same set of genes."""
    gid = np.append(belief._gene_id, -1)          # unit index -1 ("no unit") -> gene -1
    g = np.stack([gid[belief.h_first[hyp_idx]], gid[belief.h_second[hyp_idx]],
                  gid[belief.h_third[hyp_idx]]], axis=1)
    g = np.sort(g, axis=1)
    _, lab = np.unique(g, axis=0, return_inverse=True)
    return np.asarray(lab).ravel()


def prefilter(belief, terms, n):
    """Cheap screen: keep terms whose predicted frequency differs most across likely units."""
    if len(terms) <= n:
        return terms
    marg = belief.unit_marginals()
    lead = np.argsort(-marg)[:50]
    w = marg[lead] / max(marg[lead].sum(), 1e-300)
    sub, _ = belief.probs_for(lead, terms)
    mean = w @ sub
    var = w @ (sub - mean) ** 2
    order = np.argsort(-var)[:n]
    return [terms[i] for i in order]


def has_unexplained(belief) -> bool:
    """Does the most likely explanation leave a 'yes' symptom unaccounted for (no cause in it gives
    the symptom a 5% chance)? A hint that a further cause is missing."""
    hyp, _ = belief.top_hypothesis()
    return bool(belief.explain(hyp)[1])


def choose_question(belief, n_asked: int = 0):
    """Returns (term, expected information gain) or (None, 0.0) if nothing is worth asking.

    cfg.cost_slack > 0: the cheapest question within that fraction of the best gain. With
    cfg.cost_slack_questions > 0 this applies only to the first that many questions (n_asked =
    questions already asked); after that the most informative question is asked.

    With cfg.cost_weight > 0, cheap questions come first: the score is information per
    cost ** cost_weight (costs 1 / 3 / 10 / 30, see twentygenes/costs.py), so an expensive test is
    picked only when it is worth that many cheap questions.

    cfg.picker "confirm" / "hybrid": see choose_confirming."""
    if belief.cfg.picker in ("confirm", "hybrid"):
        return choose_confirming(belief)
    pool = prefilter(belief, question_pool(belief), belief.cfg.candidate_questions)
    if not pool:
        return None, 0.0
    ig = information_gain(belief, pool)
    w, slack = belief.cfg.cost_weight, belief.cfg.cost_slack
    if belief.cfg.cost_slack_questions and n_asked >= belief.cfg.cost_slack_questions:
        slack = 0.0
    if slack > 0 and belief.cfg.slack_unexplained and has_unexplained(belief):
        slack = 0.0     # a symptom the leading explanation can't account for: look for another cause
    if slack > 0 and len(ig) and ig.max() > 0:
        # cheapest question that is nearly as informative as the best one (ties: more informative)
        c = np.array([cost(t, belief.kb.onto) for t in pool], float)
        ok = ig >= (1 - slack) * ig.max()
        j = int(np.lexsort((-ig, np.where(ok, c, np.inf)))[0])
        return pool[j], float(ig[j])
    score = ig / np.array([cost(t, belief.kb.onto) for t in pool], float) ** w if w > 0 else ig
    j = int(np.argmax(score))
    return pool[j], float(ig[j])


def choose_confirming(belief):
    """Ask about what the leading candidates should have ('confirm what is expected').

    Pool: features of the cfg.confirm_units leading explanations. "confirm" picks the most
    characteristic one: max over those explanations of P(t | u) x log(P(t | u) / background(t)), i.e.
    frequent in a leader and rare in general, so a "yes" is strong evidence for it. "hybrid" picks the
    most informative (expected information gain) feature from the same pool, which also separates the
    leaders from each other."""
    cfg = belief.cfg
    pool = question_pool(belief, top_units=cfg.confirm_units)
    if not pool:
        return None, 0.0
    ig = information_gain(belief, pool)
    if cfg.picker == "hybrid":
        j = int(np.argmax(ig))
        return pool[j], float(ig[j])
    lead = np.argsort(-belief.unit_marginals())[:cfg.confirm_units]
    py, _ = belief.probs_for(lead, pool)
    bg = np.maximum(belief.leaks(pool), 1e-6)
    char = (py * np.log(np.maximum(py, 1e-9) / bg)).max(0)
    j = int(np.argmax(char))
    return pool[j], float(ig[j])


def choose_random(belief, rng):
    pool = question_pool(belief)
    if not pool:
        return None, 0.0
    return pool[int(rng.integers(len(pool)))], 0.0
