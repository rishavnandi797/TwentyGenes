"""Leak-free evaluation and learning disease profiles from patients.

Two leaks inflate benchmark numbers built on Phenopacket Store:
  1. The patient's own paper is often cited in HPO's disease annotations (76% of cases), so the
     model has already "read" the patient. Fix: leave-one-paper-out knowledge (`without_papers`).
  2. Exam-mode answers are simulated from the same HPO profiles the model uses. Fix: answer
     unrecorded symptoms from OTHER published patients with the same disease (`Cohort.answerer`).

`learned_annotations` rebuilds disease profiles from patient records, for the data-amount experiment.
"""
from __future__ import annotations

import re
from collections import defaultdict

from .config import Config
from .knowledge import parse_hpoa


def paper_of(case) -> str | None:
    """'PMID_12345_patient_3' -> 'PMID:12345' (Phenopacket Store ids start with the source paper)."""
    m = re.match(r"PMID_(\d+)", case.case_id)
    return f"PMID:{m[1]}" if m else None


class RawAnnotations:
    """phenotype.hpoa with each annotation's references kept, matching a built Knowledge."""

    def __init__(self, kb, hpoa_path: str, cfg: Config | None = None):
        self.ann, self.nots, _, _, _, self.onset_rows = parse_hpoa(hpoa_path, kb.onto, cfg or Config())
        self._onto = kb.onto
        self.by_ref = defaultdict(set)            # reference -> diseases citing it
        self.onset_by_ref = defaultdict(set)      # reference -> diseases whose onset cites it
        for d, lst in self.onset_rows.items():
            for _, refs in lst:
                for r in refs:
                    self.onset_by_ref[r].add(d)
        for d, lst in self.ann.items():
            for *_, refs in lst:
                for r in refs:
                    self.by_ref[r].add(d)
        for d, lst in self.nots.items():
            for _, refs in lst:
                for r in refs:
                    self.by_ref[r].add(d)

    def add_text(self, mined: dict, freq: float, ref: str = "MONDO_DEF") -> list:
        """Add text-mined symptoms ({disease: [terms]}) the disease isn't already annotated with (or
        with something more specific). Returns the diseases that changed."""
        return self.add_terms({d: [(t, freq) for t in ts] for d, ts in mined.items()}, ref)

    def add_terms(self, terms_by_disease: dict, ref: str) -> list:
        """Add symptoms with their own frequencies ({disease: [(term, freq)]}) that the disease isn't
        already annotated with (or with something more specific). Returns the diseases that changed."""
        changed = []
        for d, terms in terms_by_disease.items():
            if d not in self.ann:
                continue
            have = set()
            for t, *_ in self.ann[d]:
                have |= self._onto.ancestors(t)
            new = []
            for t, f in terms:
                t = self._onto.canonical(t)
                if t in self._onto and t not in have:
                    new.append((t, f))
                    have.add(t)
            if new:
                self.ann[d] = list(self.ann[d]) + [(t, f, 0, (ref,)) for t, f in new]
                self.by_ref[ref].add(d)
                changed.append(d)
        return changed

    def without_papers(self, papers, diseases=None, only=None):
        """(ann, nots) overrides with every annotation that cites any of `papers` removed.

        An annotation citing a removed paper AND another source is removed too (pre-registered:
        its frequency may have been counted from the removed paper). Only diseases that change
        are returned, unless `diseases` lists extra ones to include.
        """
        papers = set(papers)
        touched = set(diseases or ())
        for p in papers:
            touched |= self.by_ref.get(p, set())
        if only is not None:
            touched &= set(only)
        ann = {d: [(t, f, oc) for t, f, oc, refs in self.ann.get(d, []) if not papers & set(refs)] for d in touched}
        nots = {d: {t for t, refs in self.nots.get(d, []) if not papers & set(refs)} for d in touched}
        return ann, nots

    def onsets_without(self, papers) -> dict:
        """{disease: onset code (0 = unknown)} for diseases whose onset annotation cites any of
        `papers`, recomputed from their other onset annotations."""
        papers = set(papers)
        touched = set()
        for p in papers:
            touched |= self.onset_by_ref.get(p, set())
        return {d: min((c for c, refs in self.onset_rows[d] if not papers & set(refs)), default=0)
                for d in touched}


AGE_BINS = (1, 5, 12, 18, 40)   # years: <1, 1-5, 5-12, 12-18, 18-40, 40+


def age_bin(age):
    return None if age is None else sum(age >= b for b in AGE_BINS)


class Demographics:
    """How typical a patient's sex, age at visit and vital status are for each disease, learned
    from OTHER published patients (the patient's own paper is left out by `keep_paper`).

    For each part the weight is P(value | disease) / P(value overall), smoothed toward the
    overall rate with `strength` pseudo-patients, raised to cfg.demo_weight. A disease with no
    other patients gets 1 (no effect)."""

    def __init__(self, cases, strength=4.0):
        self.by_disease = defaultdict(list)       # disease -> [(paper, sex, age bin, deceased)]
        self.strength = strength
        tot = {"sex": defaultdict(float), "age": defaultdict(float), "vital": defaultdict(float)}
        for c in cases:
            sex = (c.sex or "").upper() if (c.sex or "").upper() in ("MALE", "FEMALE") else None
            rec = (paper_of(c), sex, age_bin(c.age_years), getattr(c, "deceased", None))
            for d in c.diseases:
                self.by_disease[d].append(rec)
            for k, v in zip(("sex", "age", "vital"), rec[1:]):
                if v is not None:
                    tot[k][v] += 1
        self.base = {k: {v: n / sum(t.values()) for v, n in t.items()} for k, t in tot.items()}

    def weigher(self, sex, age, deceased, keep_paper, cfg):
        """callable(disease ids) -> weights, for Belief(demo=...)."""
        parts = set(cfg.demo_parts.split(","))
        sex = (sex or "").upper() if (sex or "").upper() in ("MALE", "FEMALE") else None
        mine = {"sex": sex if "sex" in parts else None,
                "age": age_bin(age) if "age" in parts else None,
                "vital": deceased if ("vital" in parts and deceased) else None}  # only "deceased" is informative
        idx = {"sex": 1, "age": 2, "vital": 3}
        cache = {}

        def one(d):
            if d not in cache:
                recs = [r for r in self.by_disease.get(d, []) if keep_paper(r[0])]
                w = 1.0
                for k, v in mine.items():
                    if v is None:
                        continue
                    known = [r[idx[k]] for r in recs if r[idx[k]] is not None]
                    p0 = self.base[k].get(v, 1e-3)
                    p = (sum(x == v for x in known) + self.strength * p0) / (len(known) + self.strength)
                    w *= (p / p0) ** cfg.demo_weight
                cache[d] = w
            return cache[d]

        return lambda ids: [one(d) for d in ids]


class Cohort:
    """Published patients grouped by disease, for answering questions and learning profiles."""

    def __init__(self, cases, kb):
        self.onto = kb.onto
        self.by_disease = defaultdict(list)       # disease -> [(paper, implied present, excluded)]
        self.records = []                         # the same records, each patient once
        for c in cases:
            if len(c.genes) != 1:
                continue
            rec = (paper_of(c), frozenset(kb.onto.implied(c.present)), frozenset(c.excluded))
            self.records.append(rec)
            for d in c.diseases:
                self.by_disease[d].append(rec)

    def patients(self, diseases, keep_paper):
        return [r for d in diseases for r in self.by_disease.get(d, []) if keep_paper(r[0])]

    def counts(self, records, term):
        """(had it, recorded without it, didn't mention it) among `records`."""
        anc = self.onto.ancestors(term)
        y = n = 0
        for _, present, excluded in records:
            if term in present:
                y += 1
            elif anc & excluded:
                n += 1
        return y, n, len(records) - y - n

    def answerer(self, diseases, keep_paper, unmentioned_weight=0.5, prior="half"):
        """term -> P(yes) from other patients with the same disease, or None if none inform it.

        Unmentioned symptoms count as half an absence (pre-registered): papers rarely list what a
        patient did NOT have, so ignoring them overstates P(yes) and counting them fully understates it.
        prior: what fills the gap when few patients inform the answer. "general" (the benchmarks' default)
        adds one patient with the symptom's rate among all published patients. "half" (every result before
        2026-12-24) adds half a patient who had it with chance 50%: with one other patient, every symptom
        that patient lacks is still a "yes" 25% of the time.
        """
        records = self.patients(diseases, keep_paper)
        everyone = [r for r in self.records if keep_paper(r[0])] if prior == "general" else []
        cache = {}

        def p_yes(term):
            if term not in cache:
                if not records:
                    cache[term] = None
                else:
                    y, n, u = self.counts(records, term)
                    denom = y + n + unmentioned_weight * u
                    if prior == "general" and denom > 0:
                        a, b, c = self.counts(everyone, term)
                        cache[term] = (y + a / (a + b + unmentioned_weight * c)) / (denom + 1)
                    else:
                        cache[term] = None if denom <= 0 else (y + 0.25) / (denom + 0.5)
            return cache[term]
        return p_yes


def learned_annotations(kb, raw: RawAnnotations, cohort: Cohort, always_remove, pool, learn_papers,
                        prior_weight=1.0, unmentioned_weight=0.5, min_patients_new_term=1, only=None):
    """Disease profiles rebuilt from patient data, for the data-amount experiment.

    For each disease d, the papers in `pool` that contribute usable patients of d are its learning
    papers. Every HPO annotation of d citing one of them (or citing `always_remove`, e.g. the test
    patient's paper) is dropped; then symptom frequencies are re-estimated from d's patients whose
    paper is in `learn_papers` (a subset of the pool):
        f = (had it + w * f_hpo) / (had it + without it + 0.5 * unmentioned + w)
    where f_hpo is what the remaining HPO annotations say (0 if nothing) and w = prior_weight.
    A symptom HPO doesn't list is added when >= min_patients_new_term patients had it.
    Only annotations whose source can be re-learned are removed, so learning from 100% of the
    pool puts all of that information back, as patient data.
    `only` limits the work to those diseases. Returns (ann, nots) overrides for Knowledge.with_annotations.
    """
    always_remove, pool, learn_papers = set(always_remove), set(pool), set(learn_papers)
    todo = set()
    for p in always_remove:
        todo |= raw.by_ref.get(p, set())
    todo |= {d for d, recs in cohort.by_disease.items() if any(p in pool for p, _, _ in recs)}
    if only is not None:
        todo &= set(only)
    ann, nots = {}, {}
    for d in todo:
        if d not in kb.disease_index:
            continue
        rm = always_remove | {p for p, _, _ in cohort.by_disease.get(d, []) if p in pool}
        base = [(t, f, oc) for t, f, oc, refs in raw.ann.get(d, []) if not rm & set(refs)]
        nots[d] = {t for t, refs in raw.nots.get(d, []) if not rm & set(refs)}
        recs = cohort.patients([d], lambda p: p in learn_papers and p not in always_remove)
        if not recs:
            ann[d] = base
            continue
        hpo_f, hpo_oc = {}, {}
        for t, f, oc in base:
            hpo_f[t] = max(f, hpo_f.get(t, 0.0))
            hpo_oc.setdefault(t, oc)
        terms = set(hpo_f)
        seen = defaultdict(int)
        for _, present, _ in recs:
            for t in present:
                seen[t] += 1
        # only the most specific recorded terms; ancestors come back through propagation
        terms |= {t for t, k in seen.items() if k >= min_patients_new_term}
        out = []
        for t in terms:
            y, n, u = cohort.counts(recs, t)
            f0 = hpo_f.get(t, 0.0)
            f = (y + prior_weight * f0) / (y + n + unmentioned_weight * u + prior_weight)
            if f > 0:
                out.append((t, float(f), hpo_oc.get(t, 0)))
        ann[d] = out
    return ann, nots
