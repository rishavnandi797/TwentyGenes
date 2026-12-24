"""Bayesian belief over explanations: no genetic cause, one disease, or two diseases.

A "unit" is one (disease, gene) pair the patient could have. disease = -1 means
"a disease nobody has described yet" in that gene (a new disease gene, or a known gene
causing a new set of symptoms). Its symptom profile comes from gene evidence (mouse
knockouts, tissue expression), other patients with variants in the same gene (matchmaking),
and otherwise a generic "average rare disease" profile.

A "hypothesis" is a tuple of unit indices: () = unsolved, (i,) = one cause, (i, j) = two causes,
(i, j, k) = three causes.

Likelihood of a symptom under a hypothesis (noisy-OR):
    P(yes | {A, B, C}) = 1 - (1 - pA)(1 - pB)(1 - pC)(1 - leak)
"""
from __future__ import annotations

import numpy as np

from .config import Config
from .genotype import inheritance_weight


def answer_prob_yes(p_present, cfg):
    """P(answer 'yes') when the feature is truly present with probability p_present."""
    return p_present * (1 - cfg.answer_false_negative) + (1 - p_present) * cfg.answer_false_positive


def answer_prob_no(p_present, cfg):
    """P(answer 'no'). Never near zero: a missed or unexamined feature is common."""
    return p_present * cfg.answer_false_negative + (1 - p_present) * (1 - cfg.answer_false_positive)

def noise(cfg, asked):
    """(false positive, false negative) rate for a recorded symptom (asked=False) or an answered
    question (asked=True). asked may be a boolean array; returns arrays then."""
    fp_a = cfg.asked_false_positive if cfg.asked_false_positive >= 0 else cfg.answer_false_positive
    fn_a = cfg.asked_false_negative if cfg.asked_false_negative >= 0 else cfg.answer_false_negative
    asked = np.asarray(asked)
    return (np.where(asked, fp_a, cfg.answer_false_positive),
            np.where(asked, fn_a, cfg.answer_false_negative))


def onset_fit(kb, rows, onset_age, cfg):
    """How well the age when symptoms began fits each disease's typical onset (HPO onset class).

    1 inside the onset window (with some slack: onset dates are rough), cfg.onset_mismatch
    outside it. A disease with no onset annotation gets the average over annotated diseases, so
    missing data neither helps nor hurts it."""
    from .knowledge import ONSETS
    table = np.ones(len(ONSETS) + 1)
    for code, (_, lo, hi) in enumerate(ONSETS, start=1):
        slack = max(1.0, 0.5 * hi)
        table[code] = 1.0 if (lo - 1.0) <= onset_age <= hi + slack else cfg.onset_mismatch
    all_codes = kb.disease_onset
    table[0] = table[all_codes[all_codes > 0]].mean() if (all_codes > 0).any() else 1.0
    return table[kb.disease_onset[np.asarray(rows, int)]]


class Belief:
    def __init__(self, kb, cfg: Config, candidates=None, age_years=None, sex=None, allow_pairs=True,
                 evidence=None, matchmaker=None, hide_genes=(), allow_new=True, onset_age=None, demo=None,
                 vclass_fit=None, hide_rows=()):
        """Initialize a Belief instance.

        Parameters
        ----------
        kb : KnowledgeBase
            The knowledge base containing gene-disease associations and HPO terms.
        cfg : Config
            Configuration object containing model parameters.
        candidates : list, optional
            List of candidate genes for the patient.
        age_years : float, optional
            Age of the patient in years.
        sex : str, optional
            Sex of the patient ("male" or "female").
        allow_pairs : bool, optional
            Whether to allow pairs of genes in the analysis.
        evidence : GeneEvidence, optional
            Evidence for gene involvement (constraint, mouse, tissue).
        matchmaker : dict, optional
            Mapping from gene to set of HPO terms of another patient with a variant in that gene.
        hide_genes : tuple, optional
            Genes to treat as undiscovered (leave-one-gene-out test).
        allow_new : bool, optional
            Whether to include "new disease in this gene" hypotheses.
        onset_age : float, optional
            Age (years) when the first symptoms began.
        demo : callable, optional
            Function to compute weight per disease from sex / age / vital status.
        vclass_fit : VariantFit, optional
            Variant type evidence.
        evidence   : GeneEvidence (constraint, mouse, tissue); optional
        matchmaker : {gene: [set of HPO terms of another patient with a variant in that gene]}
        hide_genes : treat these genes' known diseases as undiscovered (leave-one-gene-out test)
        allow_new  : include "new disease in this gene" hypotheses
        onset_age  : medical history: age (years) when the first symptoms began; optional
        demo       : callable(disease ids) -> weight per disease from sex / age / vital status; optional
        vclass_fit : twentygenes.indicators.VariantFit (variant type evidence); optional
        """
        self.kb, self.cfg = kb, cfg
        self.demo = demo
        self.vclass_fit = vclass_fit
        self.age, self.sex = age_years, sex
        self.onset_age = onset_age
        self.allow_pairs = allow_pairs and candidates is not None
        self.evidence = evidence
        self.matchmaker = matchmaker or {}
        self.hide = set(hide_genes)
        self.hide_rows = set(hide_rows)   # single disease entries hidden (phenotypic-expansion test)
        self.allow_new = allow_new and candidates is not None
        self.answers: dict = {}           # term -> "yes" | "no" | "unknown"
        self.asked: set = set()           # terms answered as questions (vs recorded)
        self._cache: dict = {}            # ("leak", term) -> background rate
        self._col: dict = {}              # term -> column in _PY / _PN
        self._n_cols = 0
        self._build_units(candidates)
        self._PY = np.zeros((len(self.units), 0), np.float32)
        self._PN = np.zeros((len(self.units), 0), np.float32)
        self.hyps, self.post = [()], np.array([1.0])
        self.update()

    # ------------------------------------------------------------------ setup
    def known_rows(self, g):
        """The gene's known disease entries the model may use (none if the gene is hidden)."""
        if g in self.hide:
            return []
        return [d for d in self.kb.gene_diseases.get(g, []) if d not in self.hide_rows]

    def _build_units(self, candidates):
        kb, cfg, ev = self.kb, self.cfg, self.evidence
        units, known_w, new_w = [], [], []
        if candidates is None:  # phenotype-only baseline: every gene-linked disease, flat prior
            for g in kb.gene_diseases:
                ds = self.known_rows(g)
                for d in ds:
                    units.append((d, g))
                    known_w.append(1.0 / len(ds))
        else:
            vbg = self.vclass_fit.backgrounds(candidates) if self.vclass_fit is not None else {}
            for call in candidates:
                score = max(call.score, 1e-3)   
                ds = self.known_rows(call.symbol)
                for d in ds:
                    units.append((d, call.symbol))
                    w = score * inheritance_weight(kb.inheritance[d], call, self.sex, cfg.inheritance_mismatch) / len(ds)
                    if cfg.constraint_known and ev is not None:
                        w *= ev.constraint_factor(call.symbol, call.zygosity)
                    if self.vclass_fit is not None and getattr(call, "vclass", ""):
                        w *= self.vclass_fit.factor(kb.diseases[d], call.vclass, vbg[call.symbol])
                    known_w.append(w)
            if self.allow_new:
                for call in candidates:
                    known = bool(self.known_rows(call.symbol))
                    w = max(call.score, 1e-3) * (cfg.expansion_factor if known else 1.0)
                    w *= inheritance_weight(set(), call, self.sex, cfg.inheritance_mismatch)
                    if ev is not None:
                        w *= ev.constraint_factor(call.symbol, call.zygosity)
                    units.append((-1, call.symbol))
                    new_w.append(w)
        self.units = units
        self.unit_rows = np.array([d for d, _ in units], dtype=int)
        self.unit_genes = [g for _, g in units]
        _ids = {}
        self._gene_id = np.array([_ids.setdefault(g, len(_ids)) for g in self.unit_genes], dtype=int)
        self.is_new = self.unit_rows < 0
        kw, nw = np.array(known_w, float), np.array(new_w, float)
        f_new = cfg.p_new_disease if (len(nw) and nw.sum() > 0) else 0.0
        if not (len(kw) and kw.sum() > 0):
            f_new = 1.0 if len(nw) else 0.0
        if len(kw) and self.onset_age is not None:
            kw = kw * onset_fit(kb, [d for d, _ in units[:len(kw)]], self.onset_age, cfg)
        common = kb.__dict__.get("disease_common")
        if len(kw) and common is not None and cfg.common_weight != 1.0:
            # more common (not rare per Mondo) diseases are seen more often: coarse prevalence prior
            kw = kw * np.where(common[[d for d, _ in units[:len(kw)]]], cfg.common_weight, 1.0)
        prev = kb.__dict__.get("disease_prev")
        if len(kw) and prev is not None and cfg.prevalence_weight > 0:
            # Orphanet prevalence prior: more prevalent diseases are met more often
            kw = kw * np.clip(prev[[d for d, _ in units[:len(kw)]]], 1e-3, 1e3) ** cfg.prevalence_weight
        if len(kw) and self.demo is not None:
            kw = kw * np.asarray(self.demo([kb.diseases[d] for d, _ in units[:len(kw)]]), float)
        parts = []
        if len(kw):
            parts.append(kw / kw.sum() * (1 - f_new) if kw.sum() > 0 else kw)
        if len(nw):
            parts.append(nw / nw.sum() * f_new if nw.sum() > 0 else nw)
        self.unit_prior = np.concatenate(parts) if parts else np.zeros(0)

    def probs_for(self, unit_idx, terms):
        """(p_yes, p_no) for a SUBSET of units. Uses the cache when it can; otherwise computes
        just these rows without caching (keeps the 7,000-disease baseline fast and small)."""
        unit_idx = np.asarray(unit_idx, dtype=int)
        if len(self.units) <= 3000:   # normal case (a few hundred candidates): caching every column is cheap
            py, pn = self.unit_probs(terms)
            return py[unit_idx], pn[unit_idx]
        if all(t in self._col for t in terms):
            cols = [self._col[t] for t in terms]
            return self._PY[np.ix_(unit_idx, cols)], self._PN[np.ix_(unit_idx, cols)]
        py = np.zeros((len(unit_idx), len(terms)), np.float32)
        pn = np.zeros_like(py)
        known = ~self.is_new[unit_idx]
        if known.any():
            ky, kn = self.kb.prob_matrices(self.unit_rows[unit_idx[known]], terms, self.age, self.cfg)
            ky, kn = self._known_extras(unit_idx[known], terms, ky, kn)
            py[known], pn[known] = ky, kn
        if (~known).any():
            _, newp = self._new_disease_probs(terms, unit_idx[~known])
            py[~known] = newp
            pn[~known] = newp
        return py, pn

    def _matched_frac(self, g, terms):
        """Share of matched patients (other patients with a variant in gene g) showing each term,
        an exact match fully and a close parent partly. (n patients, fractions) or (0, None)."""
        profiles = self.matchmaker.get(g)
        if not profiles:
            return 0, None
        cfg, onto = self.cfg, self.kb.onto
        n = len(profiles)
        frac = np.zeros(len(terms))
        for j, t in enumerate(terms):
            best = 0.0
            for anc, d in onto.ancestor_distances(t).items():
                if d <= cfg.backoff_max_steps and (d == 0 or onto.depth(anc) >= cfg.backoff_min_depth):
                    hits = sum(anc in prof for prof in profiles)
                    if hits:
                        best = max(best, hits / n * cfg.backoff_beta ** d)
            frac[j] = best
        return n, frac

    def _organ_hits(self, genes, terms):
        """(gene has mouse/tissue evidence, gene x term: the term sits in an affected organ system)."""
        ev, onto = self.evidence, self.kb.onto
        if not hasattr(self, "_organ_bit_all"):
            universe = sorted({o for g in set(self.unit_genes) for o in ev.organs.get(g, ())})
            self._organ_bit_all = {o: 1 << k for k, o in enumerate(universe[:62])}
        bit = self._organ_bit_all
        tmask = np.array([sum(bit[o] for o in onto.ancestors(t) if o in bit) for t in terms], np.int64)
        gmask = np.array([sum(bit.get(o, 0) for o in ev.organs.get(g, ())) for g in genes], np.int64)
        return gmask > 0, (gmask[:, None] & tmask[None, :]) != 0

    def _known_extras(self, idx, terms, ky, kn):
        """Optional evidence for KNOWN diseases (off by default):
        matchmaker_known w: other patients with a variant in the same gene raise a symptom's
            probability to at most w x their smoothed share (they can only raise it).
        organ_known w: a symptom in an organ system the gene's mouse knockout / tissue data
            points to gets a floor of w x the new-disease organ-boosted rate."""
        cfg = self.cfg
        if cfg.matchmaker_known <= 0 and cfg.organ_known <= 0:
            return ky, kn
        ky, kn = np.array(ky, copy=True), np.array(kn, copy=True)
        genes = [self.unit_genes[i] for i in idx]
        if cfg.matchmaker_known > 0 and self.matchmaker:
            k = cfg.matchmaker_pseudocount
            base = np.minimum(cfg.new_disease_scale * self.leaks(terms), 0.5)
            memo = {}
            for r, g in enumerate(genes):
                if g not in memo:
                    n, frac = self._matched_frac(g, terms)
                    memo[g] = None if not n else cfg.matchmaker_known * (n * np.minimum(frac, 0.9) + k * base) / (n + k)
                if memo[g] is not None:
                    ky[r] = np.maximum(ky[r], memo[g])
                    kn[r] = np.maximum(kn[r], memo[g])
        if cfg.organ_known > 0 and self.evidence is not None and self.evidence.organs:
            base = np.minimum(cfg.new_disease_scale * self.leaks(terms), 0.5)
            has, hit = self._organ_hits(genes, terms)
            floor = np.where(hit, np.minimum(base * cfg.organ_boost, 0.6) * cfg.organ_known, 0.0)
            floor[~has] = 0.0
            ky, kn = np.maximum(ky, floor), np.maximum(kn, floor)
        return ky, kn

    def _new_disease_probs(self, terms, idx=None):
        """P(symptom | undescribed disease in gene g) for 'new disease' units (all, or idx)."""
        cfg, onto = self.cfg, self.kb.onto
        idx = np.where(self.is_new)[0] if idx is None else np.asarray(idx, dtype=int)
        out = np.zeros((len(idx), len(terms)))
        if not len(idx) or not terms:
            return idx, out
        base = np.minimum(cfg.new_disease_scale * self.leaks(terms), 0.5)
        out[:] = base
        ev = self.evidence
        genes = [self.unit_genes[i] for i in idx]
        if ev is not None and ev.organs:
            # organ systems as bits: term mask = organ systems it sits under; gene mask = affected systems
            if not hasattr(self, "_organ_bit"):
                universe = sorted({o for i in np.where(self.is_new)[0]
                                   for o in ev.organs.get(self.unit_genes[i], ())})
                self._organ_bit = {o: 1 << k for k, o in enumerate(universe)}
            bit = self._organ_bit
            tmask = np.array([sum(bit[o] for o in onto.ancestors(t) if o in bit) for t in terms], np.int64)
            gmask = np.array([sum(bit.get(o, 0) for o in ev.organs.get(g, ())) for g in genes], np.int64)
            has = gmask > 0
            hit = (gmask[:, None] & tmask[None, :]) != 0
            boosted = np.minimum(np.where(hit, base * cfg.organ_boost, base * cfg.organ_miss), 0.6)
            out[has] = boosted[has]
        if cfg.gene_profile_weight > 0:
            # phenotypic expansion: a new disease in a known gene often shares symptoms with the
            # gene's known diseases, so borrow part of their (best) symptom probabilities
            for r, g in enumerate(genes):
                rows = self.known_rows(g)
                if rows:
                    py, _ = self.kb.prob_matrices(rows, list(terms), self.age, cfg)
                    out[r] = np.maximum(out[r], cfg.gene_profile_weight * py.max(0))
        k_all = cfg.matchmaker_pseudocount
        beta_all = cfg.matchmaker_beta if cfg.matchmaker_beta > 0 else cfg.backoff_beta
        for r, g in enumerate(genes):
            profiles = self.matchmaker.get(g)
            if profiles:  # other patients with a variant in this gene
                k, beta = k_all, beta_all
                if self.known_rows(g):   # a gene with known diseases: its matched patients mostly have one of them
                    k = cfg.known_gene_mm_pseudocount or k
                    beta = cfg.known_gene_mm_beta or beta
                n = len(profiles)
                frac = np.zeros(len(terms))
                for j, t in enumerate(terms):
                    # credit an exact match fully, a match on a close parent partly
                    # (other patient: "absence seizure", this one: "focal seizure" -> parent "seizure")
                    best = 0.0
                    for anc, d in onto.ancestor_distances(t).items():
                        if d <= cfg.backoff_max_steps and (d == 0 or onto.depth(anc) >= cfg.backoff_min_depth):
                            hits = sum(anc in prof for prof in profiles)
                            if hits:
                                best = max(best, hits / n * beta ** d)
                    frac[j] = best
                # matched patients can only RAISE a symptom's probability: their records are
                # sparse, so a symptom they don't list may simply not have been written down
                out[r] = np.maximum(out[r], (n * np.minimum(frac, 0.9) + k * out[r]) / (n + k))
        return idx, out

    # ------------------------------------------------------------------ evidence
    def set_answer(self, term: str, answer: str, asked: bool = False):
        """asked=True: the answer to a question (may get its own noise rates, cfg.asked_false_*)."""
        t = self.kb.onto.canonical(term)
        self.answers[t] = answer
        if asked:
            self.asked.add(t)
        else:
            self.asked.discard(t)

    def unit_probs(self, terms):
        """(p_yes, p_no) arrays of shape (n_units, len(terms))."""
        # cache: one growing (units x terms) matrix per answer type; a term's column index in _col
        missing = list(dict.fromkeys(t for t in terms if t not in self._col))
        if missing:
            n = len(self.units)
            py, pn = np.zeros((n, len(missing)), np.float32), np.zeros((n, len(missing)), np.float32)
            known = np.where(~self.is_new)[0]
            if len(known):
                ky, kn = self.kb.prob_matrices(self.unit_rows[known], missing, self.age, self.cfg)
                ky, kn = self._known_extras(known, missing, ky, kn)
                py[known], pn[known] = ky, kn
            new_idx, newp = self._new_disease_probs(missing)
            if len(new_idx):
                py[new_idx] = newp
                pn[new_idx] = newp   # no onset data for undescribed diseases
            start = self._n_cols
            need = start + len(missing)
            if need > self._PY.shape[1]:
                cap = max(need, 2 * self._PY.shape[1], 64)
                for name in ("_PY", "_PN"):
                    old = getattr(self, name)
                    grown = np.zeros((n, cap), np.float32)
                    grown[:, :start] = old[:, :start]
                    setattr(self, name, grown)
            self._PY[:, start:need] = py
            self._PN[:, start:need] = pn
            for j, t in enumerate(missing):
                self._col[t] = start + j
            self._n_cols = need
        idx = [self._col[t] for t in terms]
        return self._PY[:, idx], self._PN[:, idx]

    def _unit_breadth(self):
        """Per unit: expected number of features (sum of direct-annotation frequencies) relative to
        the median known disease. Undescribed-disease units count as the median (1.0)."""
        if getattr(self, "_E", None) is None:
            rel = self.kb.breadth()
            E = np.ones(len(self.units))
            known = ~self.is_new
            E[known] = rel[self.unit_rows[known]]
            self._E = E
        return self._E

    def leaks(self, terms):
        """Per-term background rate: chance of the symptom from causes outside the hypothesis."""
        missing = [t for t in terms if ("leak", t) not in self._cache]
        if missing:
            for t, v in zip(missing, self.kb.background(missing, self.cfg)):
                self._cache[("leak", t)] = float(v)
        return np.array([self._cache[("leak", t)] for t in terms])

    # ------------------------------------------------------------------ posterior
    def update(self):
        cfg = self.cfg
        yes = [t for t, a in self.answers.items() if a == "yes"]
        no = [t for t, a in self.answers.items() if a == "no"]
        Y, _ = self.unit_probs(yes)
        _, N = self.unit_probs(no)
        leak_y, leak_n = self.leaks(yes), self.leaks(no)
        n_units = len(self.units)
        fp_y, fn_y = noise(cfg, [t in self.asked for t in yes])
        fp_n, fn_n = noise(cfg, [t in self.asked for t in no])
        no_base = np.log(fn_n * leak_n + (1 - leak_n) * (1 - fp_n)).sum()   # "no"s under no cause
        cap = cfg.no_evidence_cap
        yes_base = np.log(leak_y * (1 - fn_y) + (1 - leak_y) * fp_y)       # each "yes" under no cause
        ycap = cfg.yes_lr_cap
        tau = cfg.pheno_temperature
        if tau != 1.0:   # recorded symptoms count tau x their log-ratio vs no cause; asked ones in full
            ta = tau if cfg.temper_asked else 1.0
            tau_y = np.where([t in self.asked for t in yes], ta, tau)
            tau_n = np.where([t in self.asked for t in no], ta, tau)
            no_base_t = np.log(fn_n * leak_n + (1 - leak_n) * (1 - fp_n))
        # Breadth: recorded symptoms are a SAMPLE of a patient's features, so a disease listing 60
        # features "explains" any one recorded symptom less specifically than one listing 10. Each
        # recorded (not asked) "yes" costs breadth_weight x log(expected features / median).
        n_rec = sum(1 for t in yes if t not in self.asked)
        bw = cfg.breadth_weight * n_rec
        E = self._unit_breadth() if bw > 0 else None

        def ll(y_prod, n_prod):
            # y_prod / n_prod = product over causes of (1 - p): chance no cause produces the feature
            py_ = 1 - y_prod * (1 - leak_y)
            pn_ = 1 - n_prod * (1 - leak_n)
            p_yes = py_ * (1 - fn_y) + (1 - py_) * fp_y
            p_no = pn_ * fn_n + (1 - pn_) * (1 - fp_n)
            n_terms = np.log(p_no)
            if tau != 1.0:
                n_terms = no_base_t + tau_n * (n_terms - no_base_t)
            n_part = n_terms.sum(-1)
            if cap > 0:   # a run of (noisy) "no"s can't push an explanation down by more than cap
                n_part = no_base + np.maximum(n_part - no_base, -cap)
            y_part = np.log(p_yes)
            if tau != 1.0:
                y_part = yes_base + tau_y * (y_part - yes_base)
            if ycap > 0:  # no single "yes" can favour an explanation by more than ycap nats
                y_part = yes_base + np.minimum(y_part - yes_base, ycap)
            return y_part.sum(-1) + n_part

        def breadth(*units):
            if E is None:
                return 0.0
            return bw * np.log(sum(E[u] for u in units) / len(units))

        hyps, logp = [()], [np.log(cfg.p_unsolved)
                            + np.log(leak_y * (1 - fn_y) + (1 - leak_y) * fp_y).sum() + no_base]
        if n_units == 0:
            self.hyps, self.post = hyps, np.array([1.0])
            self.h_first = self.h_second = self.h_third = np.array([-1])
            self._marg = None
            self._sets = None
            return

        p_multi = (cfg.p_two_causes + cfg.p_three_causes) if self.allow_pairs else 0.0
        p_single = (1 - cfg.p_unsolved) * (1 - p_multi)
        single_ll = ll(1 - Y, 1 - N) - breadth(np.arange(n_units))
        single_lp = np.log(p_single) + np.log(self.unit_prior + 1e-300) + single_ll
        hyps += [(i,) for i in range(n_units)]
        logp += list(single_lp)

        if self.allow_pairs and n_units > 1:
            order = np.argsort(-single_lp)
            top, seen = [], set()
            for i in order:  # best unit per gene, up to K genes
                g = self.unit_genes[i]
                if g not in seen:
                    seen.add(g)
                    top.append(i)
                if len(top) >= cfg.top_k_for_pairs:
                    break
            top = np.array(top)
            pr = self.unit_prior
            z_pair = max((1 - np.sum(pr ** 2)) / 2, 1e-12)
            # Pair each leading unit with EVERY unit, not just with other leaders: the second
            # cause often explains only a few symptoms, so alone it ranks far down the list.
            gene_id = self._gene_id
            A = np.repeat(top, n_units)
            B = np.tile(np.arange(n_units), len(top))
            ok = gene_id[A] != gene_id[B]
            A, B = A[ok], B[ok]
            A, B = np.minimum(A, B), np.maximum(A, B)        # (leader, leader) pairs appear twice
            key = np.unique(A.astype(np.int64) * n_units + B)
            A, B = key // n_units, key % n_units
            pair_lp = np.empty(len(A))
            step = max(1, 2_000_000 // max(1, Y.shape[1] + N.shape[1]))   # bound memory
            for s in range(0, len(A), step):
                a, b = A[s:s + step], B[s:s + step]
                pair_lp[s:s + step] = ll((1 - Y[a]) * (1 - Y[b]), (1 - N[a]) * (1 - N[b])) - breadth(a, b)
            pair_lp += (np.log((1 - cfg.p_unsolved) * cfg.p_two_causes) + np.log(pr[A] + 1e-300)
                        + np.log(pr[B] + 1e-300) - np.log(z_pair))
            if len(pair_lp) > cfg.max_pairs:                # drop pairs with negligible weight
                keep = np.argpartition(-pair_lp, cfg.max_pairs)[:cfg.max_pairs]
                A, B, pair_lp = A[keep], B[keep], pair_lp[keep]
            hyps += list(zip(A.tolist(), B.tolist()))
            logp += list(pair_lp)

            # Three causes: grow the best pairs by one more unit from a third gene.
            if cfg.p_three_causes > 0 and n_units > 2 and len(A):
                seed = np.argsort(-pair_lp)[:cfg.triple_seed_pairs]
                A2, B2 = A[seed], B[seed]
                C = np.tile(np.arange(n_units), len(seed))
                A3, B3 = np.repeat(A2, n_units), np.repeat(B2, n_units)
                ok = (gene_id[C] != gene_id[A3]) & (gene_id[C] != gene_id[B3])
                trip = np.sort(np.stack([A3[ok], B3[ok], C[ok]], 1), 1)
                key = np.unique((trip[:, 0].astype(np.int64) * n_units + trip[:, 1]) * n_units + trip[:, 2])
                T1, rest = key // (n_units * n_units), key % (n_units * n_units)
                T2, T3 = rest // n_units, rest % n_units
                tri_lp = np.empty(len(T1))
                step3 = max(1, step // 2)
                for s in range(0, len(T1), step3):
                    a, b, c = T1[s:s + step3], T2[s:s + step3], T3[s:s + step3]
                    tri_lp[s:s + step3] = ll((1 - Y[a]) * (1 - Y[b]) * (1 - Y[c]),
                                             (1 - N[a]) * (1 - N[b]) * (1 - N[c])) - breadth(a, b, c)
                # prior: P(three causes) spread over all unit triples in proportion to their priors
                p1, p2, p3 = pr.sum(), np.sum(pr ** 2), np.sum(pr ** 3)
                z_tri = max((p1 ** 3 - 3 * p1 * p2 + 2 * p3) / 6, 1e-12)
                tri_lp += (np.log((1 - cfg.p_unsolved) * cfg.p_three_causes) + np.log(pr[T1] + 1e-300)
                           + np.log(pr[T2] + 1e-300) + np.log(pr[T3] + 1e-300) - np.log(z_tri))
                if len(tri_lp) > cfg.max_triples:
                    keep = np.argpartition(-tri_lp, cfg.max_triples)[:cfg.max_triples]
                    T1, T2, T3, tri_lp = T1[keep], T2[keep], T3[keep], tri_lp[keep]
                hyps += list(zip(T1.tolist(), T2.tolist(), T3.tolist()))
                logp += list(tri_lp)

        logp = np.array(logp)
        logp -= logp.max()
        post = np.exp(logp)
        self.hyps, self.post = hyps, post / post.sum()
        # array form of the hypotheses: first / second / third unit (-1 = none)
        self.h_first = np.array([h[0] if h else -1 for h in hyps], dtype=int)
        self.h_second = np.array([h[1] if len(h) > 1 else -1 for h in hyps], dtype=int)
        self.h_third = np.array([h[2] if len(h) > 2 else -1 for h in hyps], dtype=int)
        self._marg = None
        self._sets = None

    # ------------------------------------------------------------------ outputs
    def unit_marginals(self) -> np.ndarray:
        """P(unit is part of the explanation), for every unit."""
        if self._marg is None:
            n = len(self.units)
            m = np.zeros(n + 1)
            np.add.at(m, self.h_first, self.post)
            np.add.at(m, self.h_second, self.post)
            np.add.at(m, self.h_third, self.post)
            self._marg = m[:n]          # index -1 lands in the spare last slot
        return self._marg

    def gene_marginals(self) -> dict:
        # a hypothesis never holds two units of the same gene, so unit marginals add up per gene
        out = {}
        for g, p in zip(self.unit_genes, self.unit_marginals()):
            if p > 0:
                out[g] = out.get(g, 0.0) + float(p)
        return out

    def ranked_genes(self):
        if self.cfg.sim_weight > 0:
            sc = self.gene_scores()
            return sorted(self.gene_marginals().items(), key=lambda kv: -sc[kv[0]])
        return sorted(self.gene_marginals().items(), key=lambda kv: -kv[1])

    # ------------------------------------------------------------------ second system: similarity
    def unit_similarity(self) -> np.ndarray:
        """Semantic similarity of the 'yes' symptoms to each KNOWN unit's disease (NaN for new-disease
        units): for each symptom, the information content (-log share of diseases annotated) of the
        most specific term it shares with the disease, averaged over symptoms (Resnik best match, as
        in Phenomizer). Independent of the frequencies and noise settings of the Bayesian model."""
        kb = self.kb
        ic = kb.__dict__.get("_ic")
        if ic is None:
            share = np.asarray((kb.F > 0).sum(axis=0)).ravel() / max(1, kb.F.shape[0])
            ic = -np.log(np.maximum(share, 1.0 / kb.F.shape[0]))
            kb.__dict__["_ic"] = ic
        yes = [t for t, a in self.answers.items() if a == "yes"]
        out = np.full(len(self.units), np.nan)
        known = np.where(~self.is_new)[0]
        if not yes or not len(known):
            return out
        anc = [[kb.term_index[a] for a in kb.onto.ancestors(t) if a in kb.term_index] for t in yes]
        cols = sorted({c for a in anc for c in a})
        if not cols:
            return out
        pos = {c: k for k, c in enumerate(cols)}
        has = (kb.F[self.unit_rows[known]][:, cols] > 0).toarray()        # (known units, cols)
        icc = ic[cols]
        best = np.zeros((len(known), len(yes)))
        for j, a in enumerate(anc):
            if a:
                idx = [pos[c] for c in a]
                best[:, j] = (has[:, idx] * icc[idx]).max(1)
        out[known] = best.mean(1)
        return out

    def gene_similarity(self) -> dict:
        """{gene: best similarity over its known diseases}; genes without one get the average."""
        sim = self.unit_similarity()
        out = {}
        for g, s in zip(self.unit_genes, sim):
            if not np.isnan(s):
                out[g] = max(out.get(g, -np.inf), float(s))
        fill = float(np.mean(list(out.values()))) if out else 0.0
        for g in self.unit_genes:
            out.setdefault(g, fill)
        return out

    def gene_scores(self) -> dict:
        """Blended ranking score: log P(gene involved) + cfg.sim_weight x similarity."""
        sim = self.gene_similarity()
        return {g: np.log(max(p, 1e-300)) + self.cfg.sim_weight * sim.get(g, 0.0)
                for g, p in self.gene_marginals().items()}

    def p_unsolved(self) -> float:
        return float(self.post[0])

    def p_new_disease(self, known_gene=None) -> float:
        """Probability that an undescribed disease is involved. known_gene=True: only in genes that have
        known diseases (a new or atypical form); False: only in genes with none."""
        is_new = self.is_new
        if known_gene is not None:
            kg = np.array([bool(self.known_rows(g)) for g in self.unit_genes], dtype=bool)
            is_new = is_new & (kg if known_gene else ~kg)
        is_new = np.append(is_new, False)   # index -1 -> False
        return float(self.post[is_new[self.h_first] | is_new[self.h_second] | is_new[self.h_third]].sum())

    def new_known_ratio(self, gene) -> float:
        """P(the gene's 'new disease' explanation) / P(its known diseases); inf when it has no known one."""
        m = self.unit_marginals()
        known = sum(m[i] for i, g in enumerate(self.unit_genes) if g == gene and not self.is_new[i])
        new = sum(m[i] for i, g in enumerate(self.unit_genes) if g == gene and self.is_new[i])
        return new / known if known > 0 else float("inf")

    def gene_is_new(self, gene) -> bool:
        """Is this gene's probability mostly on the 'new disease' explanation (new > new_label_margin x known)?"""
        m = self.unit_marginals()
        known = sum(m[i] for i, g in enumerate(self.unit_genes) if g == gene and not self.is_new[i])
        new = sum(m[i] for i, g in enumerate(self.unit_genes) if g == gene and self.is_new[i])
        return new > self.cfg.new_label_margin * known

    def unit_label(self, i) -> str:
        d, g = self.units[i]
        return f"{g} - {self.new_label(g)}" if d < 0 else f"{g} - {self.kb.disease_names[d]}"

    def new_label(self, gene) -> str:
        """Wording for a gene's 'new disease' explanation. For a gene with known diseases the model can't
        tell an unlisted disease from a listed one whose patients show more than its annotation
        (Experiment 17), so it says both."""
        return "possible new or atypical form of a known disease" if self.known_rows(gene) else "possible new disease"

    def top_hypothesis(self):
        i = int(np.argmax(self.post))
        return self.hyps[i], float(self.post[i])

    def gene_set_posterior(self):
        """[(genes tuple, probability)], summed over hypotheses that name the same genes."""
        if self._sets is None:
            acc = {}
            for h, p in zip(self.hyps, self.post):
                if p < 1e-9:
                    continue
                key = tuple(sorted({self.unit_genes[i] for i in h}))
                acc[key] = acc.get(key, 0.0) + float(p)
            self._sets = sorted(acc.items(), key=lambda kv: -kv[1])
        return self._sets

    def leading_genes(self):
        """Genes named as causes, best first: each P(involved) >= 0.5, plus (cfg.second_name_line)
        further genes that explain symptoms the named ones leave unexplained."""
        return self.named_genes()

    def named_genes(self, line=None):
        """Genes with P(involved) >= 0.5, best first. With 0 < line < 0.5 (default
        cfg.second_name_line) and at least one gene named, a further gene with P >= line is named too
        if the named genes leave a 'yes' symptom unexplained (under a 5% chance from each) and this
        gene's most likely disease gives one of those symptoms at least that chance. Repeats, best
        gene first, so a third cause can be named the same way."""
        line = self.cfg.second_name_line if line is None else line
        ranked = self.ranked_genes()
        named = [g for g, p in ranked if p >= 0.5]
        yes = [t for t, a in self.answers.items() if a == "yes"]
        if not named or not yes or not (0 < line < 0.5):
            return tuple(named)
        extra = [g for g, p in ranked if line <= p < 0.5]
        if not extra:
            return tuple(named)
        marg = self.unit_marginals()
        best = {}
        for i, g in enumerate(self.unit_genes):
            if g not in best or marg[i] > marg[best[g]]:
                best[g] = i
        genes = named + extra
        Y, _ = self.probs_for([best[g] for g in genes], yes)
        row = {g: Y[k] >= 0.05 for k, g in enumerate(genes)}
        cover = np.any([row[g] for g in named], axis=0)
        for g in extra:
            if cover.all():
                break
            if (row[g] & ~cover).any():
                named.append(g)
                cover |= row[g]
        return tuple(named)

    def next_gene(self):
        """(gene, P(involved)) of the most likely gene that is NOT among the leading genes.

        The sum over all non-leading genes is not shown: it is mostly tiny chances spread over
        hundreds of decoys and overstated how often a cause was missed on dev."""
        lead = set(self.leading_genes())
        return next(((g, p) for g, p in self.ranked_genes() if g not in lead), (None, 0.0))

    def confidence(self) -> float:
        """How sure Twenty Genes is of its answer: the leading genes (or 'unsolved' if there are none).

        = the weakest leading gene's P(involved), capped by 1 - P(the most likely OTHER gene is
        involved). Small chances that 'some decoy gene is a second cause' are spread over hundreds
        of genes; they don't make the leading answer less certain, so they don't count, while a
        specific rival gene does.
        """
        ranked = self.ranked_genes()
        named = set(self.leading_genes())
        lead = [p for g, p in ranked if g in named]
        rival = next((p for g, p in ranked if g not in named), 0.0)
        core = min(lead) if lead else self.p_unsolved()
        return float(min(core, 1 - rival))

    def top_gene_sets(self, n=5):
        order = np.argsort(-self.post)[:n]
        return [(tuple(sorted({self.unit_genes[i] for i in self.hyps[k]})), float(self.post[k])) for k in order]

    def explain(self, hyp=None, threshold=0.05):
        """Which unit in the hypothesis best explains each 'yes' symptom."""
        if hyp is None:
            hyp, _ = self.top_hypothesis()
        yes = [t for t, a in self.answers.items() if a == "yes"]
        Y, _ = self.unit_probs(yes)
        groups = {i: [] for i in hyp}     # unit index -> symptoms it explains (label: unit_label(i))
        unexplained = []
        for j, t in enumerate(yes):
            if not hyp:
                unexplained.append(t)
                continue
            best = max(hyp, key=lambda i: Y[i, j])
            (groups[best] if Y[best, j] >= threshold else unexplained).append(t)
        return groups, unexplained
