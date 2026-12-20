"""Simulated patients built from published phenopackets.

Three answer modes for features the case report doesn't mention ("unrecorded"):
  closed - answered "no". Optimistic: treats every unreported feature as checked and absent.
  sparse - mostly "unknown". Pessimistic: like reading only the paper, nobody can examine the patient.
  exam   - imputed from the true disease's HPO frequency (and the patient's age), as if a
           clinician examined the patient. Closest to clinical use, but it borrows the same HPO
           knowledge the model uses, so treat its absolute numbers as optimistic.
  record - only the patient's own record: recorded present "yes", recorded excluded "no", anything
           else "unknown", no added noise. The real patient's real findings, nothing imputed.
  cohort - imputed from OTHER published patients with the same disease (other papers), not from
           HPO: P(yes) = patients who had it / (had it + recorded without it + half of those who
           didn't mention it). "unknown" when no other patient informs it. See twentygenes/leakfree.py.
Recorded features are answered from the record in every mode, with a little noise
(missed features, wrong answers) except in closed mode.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .config import Config
from .phenopackets_io import Case

MODES = ("closed", "sparse", "exam", "cohort", "record")


@dataclass
class SimPatient:
    case_id: str
    present: set
    excluded: set
    age_years: float | None
    sex: str | None
    true_genes: list                      # [(symbol, zygosity)]
    true_rows: list = field(default_factory=list)  # knowledge-base disease indices (for exam mode)
    onto: object = None
    kb: object = None
    rng: object = None
    mode: str = "exam"
    miss_rate: float = 0.10               # present feature answered "unknown"
    unknown_rate: float = 0.85            # unrecorded feature answered "unknown" (sparse mode)
    flip_rate: float = 0.03               # answer is wrong
    cohort: object = None                 # cohort mode: term -> P(yes) from other patients, or None
    onset_age: float | None = None        # medical history: age when the disease began
    feature_onset: dict = field(default_factory=dict)  # present term -> age it began
    deceased: bool | None = None          # vital status, when recorded
    _implied_present: set = field(default=None, repr=False)

    def __post_init__(self):
        if self.mode == "realistic":      # old name
            self.mode = "sparse"
        assert self.mode in MODES, self.mode
        self._implied_present = self.onto.implied(self.present)
        # an excluded feature can't also be implied present (matters for merged dual cases)
        self.excluded = {e for e in self.excluded if e not in self._implied_present}

    def truth(self, term: str) -> str:
        if term in self._implied_present:
            return "yes"
        if self.onto.ancestors(term) & self.excluded:
            return "no"
        return "unrecorded"

    def _impute(self, term: str) -> str:
        """Exam mode: does the patient have this feature? Draw it once and remember it."""
        f = 0.0
        if self.true_rows:
            _, p_by_now = self.kb.prob_matrices(self.true_rows, [term], self.age_years, Config())
            f = float(p_by_now.max())
        return self._remember(term, self.rng.random() < f)

    def _remember(self, term: str, has_it: bool) -> str:
        """Fix the drawn answer so asking again (or about a related term) stays consistent."""
        if has_it:
            self._implied_present |= self.onto.ancestors(term)
            return "yes"
        self.excluded.add(term)
        return "no"

    def answer(self, term: str) -> str:
        t = self.truth(term)
        if t == "unrecorded":
            if self.mode == "closed":
                return "no"
            if self.mode == "record":
                return "unknown"
            if self.mode == "sparse":
                r = self.rng.random()
                if r < self.unknown_rate:
                    return "unknown"
                return "yes" if r < self.unknown_rate + self.flip_rate else "no"
            if self.mode == "cohort":
                p = self.cohort(term) if self.cohort else None
                if p is None:
                    return "unknown"
                t = self._remember(term, self.rng.random() < p)
            else:
                t = self._impute(term)
        if self.mode in ("closed", "record"):
            return t
        r = self.rng.random()
        if t == "yes":
            if r < self.miss_rate:
                return "unknown"
            return "no" if r < self.miss_rate + self.flip_rate else "yes"
        return "yes" if r < self.flip_rate else "no"

    def volunteer(self, answers: dict, kb):
        """An open question ("anything else?"): one recorded symptom, at random, that the answers so
        far don't already cover (neither asked nor implied by a 'yes'). None if there is none."""
        yes = [t for t, a in answers.items() if a == "yes"]
        known = self.onto.implied(yes) | set(answers)
        left = sorted(t for t in self.present if t in kb.term_index and t not in known)
        if not left:
            return None
        return left[int(self.rng.integers(len(left)))]

    def history_terms(self, kb) -> list:
        """Past medical history: recorded features that began at least half a year before this
        visit (the record gives their onset). Known from the chart, so they cost nothing to ask."""
        if self.age_years is None:
            return []
        return sorted(t for t, a in self.feature_onset.items()
                      if t in self.present and t in kb.term_index and a <= self.age_years - 0.5)

    def initial_terms(self, k: int, kb) -> list:
        """The clinician's first few observations: k random recorded features."""
        usable = sorted(t for t in self.present if t in kb.term_index)
        if not usable:
            return []
        idx = self.rng.choice(len(usable), size=min(k, len(usable)), replace=False)
        return [usable[i] for i in idx]


def _rows(case: Case, kb):
    return [kb.disease_index[d] for d in case.diseases if d in kb.disease_index]


def _still_excluded(terms, other: Case, kb, age, rare=0.05) -> set:
    """Exclusions from one report that the OTHER patient's disease rarely causes."""
    keep = {t for t in terms if t not in kb.term_index}
    terms = sorted(set(terms) - keep)
    rows = _rows(other, kb)
    if not terms or not rows:
        return keep | set(terms)
    _, p = kb.prob_matrices(rows, terms, age, Config())
    return keep | {t for t, v in zip(terms, p.max(0)) if v < rare}


def from_case(case: Case, kb, rng, mode="exam") -> SimPatient:
    return SimPatient(case.case_id, set(case.present), set(case.excluded), case.age_years,
                      case.sex, list(case.genes), _rows(case, kb), onto=kb.onto, kb=kb, rng=rng, mode=mode,
                      onset_age=getattr(case, "onset_age", None),
                      feature_onset=dict(getattr(case, "feature_onset", {}) or {}),
                      deceased=getattr(case, "deceased", None))


def merge_cases(*args, mode="exam") -> SimPatient:
    """Synthetic multi-cause patient: merge_cases(a, b, [c, ...], kb, rng).

    Union of all patients' features and causal genes. Uses the youngest age so the
    age-aware model isn't handed an easy case.

    A symptom one report rules out was checked in a patient WITHOUT the other diseases. So it
    stays ruled out only if each other disease rarely causes it (or that report rules it out
    too). Otherwise it becomes unrecorded, and exam mode decides it from all the diseases.
    """
    if isinstance(args[-1], str):                          # merge_cases(a, b, kb, rng, "exam")
        *args, mode = args
    *cases, kb, rng = args
    ages = [c.age_years for c in cases if c.age_years is not None]
    age = min(ages) if ages else None
    excluded = set()
    for i, c in enumerate(cases):
        keep = set(c.excluded)
        for j, o in enumerate(cases):
            if j != i and keep:
                keep = (keep & o.excluded) | _still_excluded(keep - o.excluded, o, kb, age)
        excluded |= keep
    present = set().union(*(c.present for c in cases))
    return SimPatient("+".join(c.case_id for c in cases), present, excluded, age, cases[0].sex,
                      [g for c in cases for g in c.genes], [r for c in cases for r in _rows(c, kb)],
                      onto=kb.onto, kb=kb, rng=rng, mode=mode)
