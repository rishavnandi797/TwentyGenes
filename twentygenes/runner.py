"""Run one simulated patient through one strategy and record every step."""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from .costs import cost
from .model import Belief
from .pacing import entropy, estimate_remaining, target_entropy
from .questions import choose_question, choose_random

STRATEGIES = {
    #  name        uses DNA  pairs  question picker  age-aware  new-disease hypotheses
    "twentygenes": dict(dna=True, pairs=True,  picker="ig",     age=True,  new=True),
    "random":     dict(dna=True,  pairs=True,  picker="random", age=True,  new=True),
    "pheno_only": dict(dna=False, pairs=False, picker="ig",     age=True,  new=False),
    "no_age":     dict(dna=True,  pairs=True,  picker="ig",     age=False, new=True),
    "no_pairs":   dict(dna=True,  pairs=False, picker="ig",     age=True,  new=True),
    "no_new":     dict(dna=True,  pairs=True,  picker="ig",     age=True,  new=False),
    "static":     dict(dna=True,  pairs=True,  picker=None,     age=True,  new=True),  # all features up front
    "pheno_static": dict(dna=False, pairs=False, picker=None,   age=True,  new=False),  # symptoms only, all up front
    "pheno_random": dict(dna=False, pairs=False, picker="random", age=True, new=False),  # control for pheno_only
}
STRATEGIES["nextclue"] = STRATEGIES["twentygenes"]  # old name, so commands and result files from before the rename still work


def _snapshot(belief, truth, step, question=None, answer=None):
    ranked = belief.ranked_genes()
    rank = {g: i + 1 for i, (g, _) in enumerate(ranked)}
    true_ranks = [rank.get(g, 99999) for g in truth]
    # ties for the best-ranked true gene (genes with identical symptom profiles get identical scores)
    probs = dict(ranked)
    if belief.cfg.sim_weight > 0:        # blended ranking: compare by the blended score instead
        probs = {g: float(np.exp(s)) for g, s in belief.gene_scores().items()}
    best_true = min(truth, key=lambda g: rank.get(g, 99999)) if truth else None
    if best_true in probs:
        pt = probs[best_true]
        true_better = sum(p > pt and not np.isclose(p, pt, rtol=1e-9, atol=0) for p in probs.values())
        true_tied = sum(bool(np.isclose(p, pt, rtol=1e-9, atol=0)) for p in probs.values()) - 1
    else:
        true_better, true_tied = "", ""
    hyp, p_top_h = belief.top_hypothesis()
    map_genes = tuple(sorted({belief.unit_genes[i] for i in hyp}))
    top_gene, top_prob = ranked[0] if ranked else ("", 0.0)
    set_genes, set_prob = belief.leading_genes(), belief.confidence()
    # the named set under other naming lines (belief.named_genes), to compare lines in one run
    alt = {}
    for line in (0.4, 0.3, 0.2):
        s = belief.named_genes(line)
        alt[f"set_genes_l{int(line * 100)}"] = "|".join(s)
        alt[f"set_correct_l{int(line * 100)}"] = int(set(s) == set(truth))
    # second system, for the agreement check: the gene the similarity ranking alone puts first
    sim_top = ""
    if len(belief.units) <= 3000:
        gs = belief.gene_similarity()
        sim_top = max(gs, key=gs.get) if gs else ""
    # subtype check: which known disease entry leads within the best-ranked true gene
    true_entry = ""
    if best_true is not None and len(belief.units):
        marg = belief.unit_marginals()
        idx = [i for i, g in enumerate(belief.unit_genes) if g == best_true and belief.unit_rows[i] >= 0]
        if idx:
            true_entry = belief.kb.diseases[belief.unit_rows[max(idx, key=lambda i: marg[i])]]
    return dict(step=step, question=question or "", answer=answer or "", true_entry=true_entry,
                true_genes="|".join(sorted(truth)), n_true=len(truth),
                worst_true_rank=max(true_ranks), best_true_rank=min(true_ranks),
                true_better=true_better, true_tied=true_tied,
                top_gene=top_gene, top_prob=round(top_prob, 5),
                top_is_new=int(bool(top_gene) and belief.gene_is_new(top_gene)),
                top_new_ratio=(round(belief.new_known_ratio(top_gene), 4) if top_gene else ""),
                map_genes="|".join(map_genes), map_size=len(map_genes), map_prob=round(p_top_h, 5),
                map_correct=int(set(map_genes) == set(truth)),
                set_genes="|".join(set_genes), set_prob=round(set_prob, 5),
                set_correct=int(set(set_genes) == set(truth)),
                p_unsolved=round(belief.p_unsolved(), 5),
                p_new=round(belief.p_new_disease(), 5), sim_top=sim_top, **alt)


def run_case(sim, kb, cfg, strategy, candidates, rng, n_initial=3, max_questions=10,
             evidence=None, matchmaker=None, hide_genes=(), demo=None, vclass_fit=None, hide_rows=(),
             rankers=(), all_steps=None):
    """demo: optional callable(disease ids) -> weight per disease from the patient's sex, age and
    vital status (see twentygenes.leakfree.Demographics); used when cfg.demo_weight > 0.
    rankers: [(the same genes with other scores, config), ...] (cfg.gene_rate_rank_only). The last one ranks and
    names the genes in the returned steps, while `candidates` and `cfg` still choose the questions. all_steps:
    optional list that receives the steps as ranked by `candidates` (what a run without rankers returns), then by
    each ranker."""
    spec = STRATEGIES[strategy]
    cfg = replace(cfg, use_age=spec["age"])
    truth = [g for g, _ in sim.true_genes]
    # medical history (cfg.use_history): age when the disease began, and past features from the chart
    hist = cfg.use_history
    use_onset = hist and cfg.history_parts in ("both", "onset")
    use_past = hist and cfg.history_parts in ("both", "terms")
    def make(cands, cfg=cfg):
        return Belief(kb, cfg, cands if spec["dna"] else None, sim.age_years, sim.sex,
                      allow_pairs=spec["pairs"], evidence=evidence, matchmaker=matchmaker,
                      hide_genes=hide_genes, hide_rows=hide_rows, allow_new=spec["new"],
                      onset_age=getattr(sim, "onset_age", None) if use_onset else None,
                      demo=demo if cfg.demo_weight > 0 else None,
                      vclass_fit=vclass_fit if cfg.variant_class_weight > 0 else None)
    belief = make(candidates)       # chooses the questions
    if rankers and spec["picker"] is None:
        raise ValueError("rankers need a strategy that asks questions")
    everyone = [belief] + [make(c, replace(rc, use_age=spec["age"])) for c, rc in rankers]
    logs = [(b, []) for b in (everyone if all_steps is not None else everyone[-1:])]

    def tell(term, answer, **kw):
        for b in everyone:
            b.set_answer(term, answer, **kw)

    def log(k, *qa, **extra):
        for b in everyone:
            b.update()
        for b, out in logs:
            out.append(dict(_snapshot(b, truth, k, *qa), **extra))

    if spec["picker"] is None:
        for t in sim.present:
            belief.set_answer(t, "yes")
        for t in sim.excluded:
            belief.set_answer(t, "no")
        belief.update()
        snap = _snapshot(belief, truth, 0)
        return [dict(snap, step=k, cost=0, total_cost=0) for k in range(max_questions + 1)]  # flat line

    past = sim.history_terms(kb) if use_past and hasattr(sim, "history_terms") else []
    initial = sim.initial_terms(n_initial, kb)
    for t in past + initial:
        tell(t, "yes")
    log(0, "|".join(initial), "initial", n_history=len(past), cost=0, total_cost=0)
    total = 0
    n_open = 0
    for k in range(1, max_questions + 1):
        stuck = (cfg.open_when_unnamed >= 0 and k - 1 >= cfg.open_when_unnamed
                 and not belief.leading_genes())    # no gene named yet after that many questions
        if (cfg.open_questions and n_open < cfg.open_questions and spec["picker"] is not None
                and hasattr(sim, "volunteer") and (belief.confidence() >= cfg.stop_confidence or stuck)):
            # confident: before stopping, ask "anything else?" - one more recorded symptom, if any
            t = sim.volunteer(belief.answers, kb)
            if t is not None:
                n_open += 1
                tell(t, "yes")
                total += 1
                log(k, t, "volunteered", cost=1, total_cost=total)
                continue
        if spec["picker"] == "ig":
            q, ig = choose_question(belief, n_asked=k - 1)
            # what the website would recommend at this point (logged for scripts/fit_pacing.py)
            need = max(entropy(belief.post) - target_entropy(belief.post, cfg.stop_confidence), 0.0)
            left = (estimate_remaining(belief, ig)[0] if q else 0) or ""
            for _, out in logs:
                out[-1].update(need=round(need, 5), next_gain=round(ig, 5), est_remaining=left)
        else:
            q, _ = choose_random(belief, rng)
        if q is None:
            for _, out in logs:
                out.append(dict(out[-1], step=k, question="", answer=""))
            continue
        a = sim.answer(q)
        tell(q, a, asked=True)
        c = cost(q, kb.onto)
        total += c
        log(k, q, a, cost=c, total_cost=total)
    if all_steps is not None:
        all_steps.extend(out for _, out in logs)
    return logs[-1][1]
