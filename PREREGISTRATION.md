# Pre-registration: leak-free test of Twenty Genes' questions, and the data-amount experiment

Written 2026-12-10, **before** either experiment was run. Nothing below may be changed after
seeing results. Any later change goes in a dated "Deviations" section at the end, with the reason.

## Why
The head-to-head comparison with LIRICAL (README, "Head-to-head") showed two leaks that may
explain Twenty Genes' apparent question gain:
1. For 76% of Phenopacket Store patients, their own paper is cited in HPO's disease annotations.
2. In "exam" mode, unrecorded symptoms are answered by simulating the patient from the same HPO
   profiles the model uses.

## Experiment 1: do Twenty Genes' questions help without the leaks?

**Leak fixes**
- Leave-one-paper-out: for each test patient, every HPO annotation citing the patient's paper is
  removed, including annotations that also cite another source. Other patients from the same paper
  are also removed from the matchmaker database.
- Cohort answers: a symptom the patient's record does not mention is answered from OTHER published
  patients with the same disease, from other papers: P(yes) = (had + 0.25) / (had + recorded
  without + 0.5 x didn't mention + 0.5). "Unknown" if no other patient exists. Then the usual
  noise: 10% of present symptoms answered "unknown", 3% of answers wrong.

**Patients.** Dev split, single-cause, one patient per gene (seed 21), limited to patients whose
disease has at least one patient from another paper. Expected about 170.

**Strategies.** Symptoms only (pheno_only, pheno_random, pheno_static) and with DNA candidates
(nextclue, random, static; 150 known-disease decoys + 100 unknown-gene decoys). 3 starting
symptoms, 15 questions.

**Primary endpoint.** Symptoms-only top-1 accuracy for the true gene (ties counted as broken at
random), after 15 Twenty Genes questions.

**Pass line.** Twenty Genes' questions are judged to help if BOTH hold:
- (a) top-1 after 15 Twenty Genes questions minus top-1 at the start is >= 10 percentage points, with
  the paired 95% bootstrap interval excluding 0;
- (b) top-1 after 15 Twenty Genes questions minus top-1 after 15 random questions is > 0, with the
  paired 95% bootstrap interval excluding 0.

**Secondary (reported, not pass/fail).** The same for the DNA mode; top-5; comparison with every
recorded symptom given at once; how many answers were "unknown".

**Pre-committed interpretation.** If (a) or (b) fails, Twenty Genes' question-asking is not shown to
help, and the project pivots to reverse phenotyping of uncertain variants rather than re-tuning
until it passes.

## Experiment 2: does more patient data make Twenty Genes more accurate?

**Design.** Papers are split by a hash of their PMID into an answer pool A and a learning pool L.
Test patients come from A, with answers from other A papers (as in Experiment 1). Every HPO
annotation citing an L paper is removed, then disease profiles are re-learned from the patients in
a fraction of L: 0%, 25%, 50%, 100% (nested). f = (had + f_hpo) / (had + without + 0.5 x didn't
mention + 1), where f_hpo is what the remaining HPO annotations say. A symptom HPO doesn't list is
added if at least 2 learning patients had it. Reference arm: plain HPO with only the test paper removed.

**Patients.** Dev split, single-cause, one per gene (seed 22), with at least one other A-paper
patient of the same disease.

**Endpoint.** Symptoms-only top-1 after 15 Twenty Genes questions, at each fraction.

**Pre-committed interpretation.**
- If top-1 at 100% exceeds top-1 at 50% with the paired 95% interval excluding 0, more patient data
  is still helping, and collecting more is worthwhile.
- If not, the curve has flattened. More of this kind of data is not the bottleneck, and effort goes
  to the method (likelihood-ratio scoring) and to real clinical answers instead.

## Experiment 3 (added 2026-12-14, before any run): subtype pooling and extra indicators
Question: do richer disease profiles (borrowing from a gene's other subtypes, or from related
diseases in the same Mondo group) and extra indicators (variant type, per-gene question scoring,
sex/age/vital status, inheritance, onset history) raise accuracy?

- **Design.** Clean DNA + questions design (`--matchmaker split --onset-leakfree`), history on,
  `cost_slack` 0, 15 questions, dev split only. The test split is not touched.
- **Stage 1, screen:** 60 patients, seed 31, one arm per option, paired against a baseline run
  with the same code. An arm goes to stage 2 if top-1 after 15 questions is at least +3.3 points
  (2 patients) over the baseline, or top-3 is +3.3 with no top-1 loss. Ablations (an indicator
  switched off) are reported but don't advance.
- **Stage 2, confirmation:** 145 patients, seed 21, at most the 4 best arms plus the best
  combination. **Pass line:** top-1 after 15 questions, paired gain over the baseline with a 95%
  bootstrap interval whose lower bound is above 0. Secondary (reported, not pass lines): top-1
  at the first visit, top-3, top-10, and subtype accuracy (the true gene's leading disease entry
  is the patient's own) on patients whose gene has more than one entry.
- **Defaults** change only for an arm that passes stage 2.
- **Variant type caveat (fixed in advance):** decoy genes get a variant type drawn from an
  assumed background (10% loss-of-function, 78% missense, 12% other). A gene-level gain from
  variant type depends on that assumption and is reported as an upper bound; the subtype
  accuracy result doesn't depend on it.

## Deviations
- **2026-12-10, before any full run (found in a 3-patient smoke test).** Experiment 2, "every HPO
  annotation citing an L paper is removed", now means: for each disease, annotations citing an L
  paper that contributes usable patients *of that disease*. Some cited papers have no usable
  patients (e.g. two-gene cases), so removing their annotations deleted information that 100%
  learning could never restore, and 100% would not mean "all the data". This fixes a design bug; it
  was not prompted by results (the smoke test had 3 patients and 3 questions).
- **2026-12-10, same smoke test.** Experiment 2: a symptom HPO doesn't list is added if at least
  **1** (not 2) learning patient had it. With 2, a disease known from a single case report could
  never be re-learned (0 annotations even at 100%), whereas HPO curators annotate single reports.
  Design bug, not result-driven.
- **2026-12-11, operational only.** Both runs used fewer worker processes than the default (2 for
  Experiment 1, 1 for Experiment 2) because the machine ran out of memory. Every patient has a
  fixed seed, so results don't depend on the number of workers.

## Results (2026-12-11, recorded after the runs; the design above is unchanged)
- **Experiment 1: FAIL.** 172 patients. Symptoms-only top-1: 2.6% at the start, 5.2% after 15
  Twenty Genes questions, 1.7% after 15 random questions, 5.8% with every recorded symptom.
  - (a) +2.6 points [-0.9, +6.1]: not met.
  - (b) +3.5 points [+0.0, +7.0]: not met; the lower bound doesn't exclude 0.
  - Secondary, with DNA candidates: 41.9% at the start, 51.7% after questions, 38.4% with random
    questions. Questions vs start: +9.9 [+2.9, +16.9]. Questions vs random: +13.4 [+5.2, +21.5].
- **Experiment 2: flattened.** 86 patients. After-questions top-1: 7.0% (0%), 7.0% (25%),
  9.3% (50%), 7.0% (100%). 100% vs 50%: -2.3 [-7.0, +2.3].
- **Control (added after the results, not pre-registered).** Run to rule out a bug in paper
  removal: the same 172 patients and pipeline with the patient's own paper NOT removed
  (`scripts/leakfree_control.py`).
  - Symptoms-only top-1: 37.1% at the start, 29.9% after questions, 56.7% with every recorded
    symptom. With DNA: 86.6% at the start, 72.7% after questions.
  - The collapse is therefore real: it comes from removing the patient's own paper.
- **Per the pre-committed interpretation,** the symptoms-only question-asking is not shown to help.
  The project pivots to the DNA-first use (reverse phenotyping), where the secondary result is
  positive.

## Experiment 4 (added 2026-12-14, before any run): variant type under realistic exomes, and tuning at equal effort
**Part A, variant type robustness.** Experiment 3's gain depended on the assumed decoy variant mix. Decoys are now simulated three ways, each with its own baseline (paired):
- **E1 "gnomAD exome":** decoy genes drawn in proportion to how many rare variants gnomAD v4.1 observes in them (loss-of-function + missense), each with a variant type from that gene's own gnomAD ratio (plus 5% "other").
- **E2 "gnomAD exome + pipeline scores":** as E1, but a decoy's variant score depends on its type, as in a real pipeline (loss-of-function Beta(4,2), missense Beta(2,4), other Beta(2,5)); true variants' scores also depend on type (Beta(6,1.5) / Beta(4,2.5) / Beta(3,3)).
- **E3 "pessimistic":** decoy types 20% loss-of-function, 70% missense, 10% other (Experiment 3's failing check).

The model's background for the likelihood ratio is one of: fixed (10/78/12), **auto** (from the patient's own candidate list), or **gene** (each gene's own gnomAD ratio).
- 145 dev patients, seed 21, same design as Experiment 3 (`--matchmaker split --onset-leakfree`, history on, `cost_slack` 0, 15 questions).
- **Pass line:** a background mode is **robust** if its top-1 gain after 15 questions over the same-scenario baseline has a 95% bootstrap lower bound above 0 in **all three** scenarios. If several are robust, the one with the best worst-case gain is recommended. Only a robust mode may become a default.

**Part B, tuning at equal effort.** Same 15-question budget with `cost_slack` 0, so effort stays the same. Earlier values were tuned on leaky data. Only parameters that don't depend on the benchmark's case mix are tuned. The two- and three-cause, unsolved and new-disease priors are excluded, because every benchmark patient has one known cause.
- Parameters: `answer_false_negative`, `answer_false_positive`, `leak`, `backoff_beta`, `matchmaker_pseudocount`, `inheritance_mismatch`, `onset_mismatch`, `yes_age_floor`, `freq_shrink`; one value below and one above the current value each.
- **Screen:** 60 patients, seed 31, one parameter at a time. A value is kept if top-1 at 15 q is at least +3.3 over the baseline. Kept values are combined greedily: add one, keep it if the combination still improves.
- **Confirmation:** the combination on 145 patients, seed 21. **Pass:** paired top-1 gain at 15 q with a 95% interval above 0. Only then do defaults change.

## Experiment 5 (added 2026-12-15, before any run): leak-free head-to-head with DNA vs LIRICAL
**Question.** Twenty Genes is meant to be used after a DNA test, but it has only been compared with LIRICAL on symptoms alone. With the same patients, the same symptoms and the same variants, and each patient's paper removed from both tools, which ranks the right gene first more often?

**Patients.** The 200 dev patients of the earlier head-to-head (`compare/dev_leakfree`: single cause, one per gene). All 200 papers are removed from both tools' annotations: LIRICAL uses `data_leakfree`, and Twenty Genes uses its knowledge base minus the same papers. A patient whose phenopacket records no variant in the causal gene is left out; the count is reported.

**Synthetic exome** (one per patient, fixed seed). It stands for a rare-variant VCF (population frequency < 1%) after standard filtering:
- **True variants** come from the phenopacket: consequence from its HGVS (loss-of-function / missense / in-frame / splice region), and zygosity from its allelic state. Two heterozygous variants in one gene are written as two variants.
- **350 decoy coding variants.** Genes are drawn from all gnomAD v4.1 genes in proportion to their observed rare loss-of-function + missense count. Each variant's type follows that gene's gnomAD ratio, with 5% in-frame or splice-region. 95% are heterozygous and 5% homozygous.
- **150 decoy synonymous variants,** genes drawn the same way.
- **Frequency:** decoys are absent from gnomAD 25% of the time, otherwise log10 AF is uniform on [−5, −2]. True variants are absent 60% of the time, otherwise uniform on [−6, −4].
- **REVEL** for missense variants: decoys Beta(1.5, 4), true variants Beta(4, 1.8).
- In males, variants on chrX outside the pseudoautosomal regions are written as 1/1.
- **ClinVar is not used by either tool.** The patient's own paper is often the ClinVar submission, so it would leak.

**Inputs.**
- **Twenty Genes** reads the VCF through its own VCF path (`twentygenes/variants.py`, VEP-style CSQ annotations, ClinVar off).
- **LIRICAL 2.4.2** gets the same variants through its Java API (`scripts/lirical/BatchGenotype.java`). It scores them with the rules its Exomiser adapter uses: loss-of-function 1.0, missense = REVEL, in-frame 0.85, splice region 0.8, synonymous 0.1. Frequency is given in percent, and absent = 0.
- **LIRICAL settings:** CLI defaults (OMIM + DECIPHER, uniform pre-test probability, deleteriousness threshold 0.8, background frequency 0.1), and diseases without a deleterious variant are kept in the ranking.
- **Twenty Genes settings:** defaults, without matched patients and without medical history, because LIRICAL has neither.

**Arms** (top-1 by gene, ties counted against the true gene; a gene LIRICAL can't link to a disease counts as a miss):
- **A1 first visit:** the same 3 starting symptoms, plus the VCF.
- **A2 all recorded:** every recorded present and excluded symptom, plus the VCF.
- **A3 after questions:** Twenty Genes asks 15 questions from the first visit, with answers from the patient's record. LIRICAL gets the same symptoms and answers.
- **A4:** Twenty Genes after 15 questions vs LIRICAL with all recorded symptoms.

**Pass line.** Paired top-1 difference with a 95% bootstrap interval.
- **"Twenty Genes beats LIRICAL with DNA"** only if the interval is above 0 in **both A1 and A2**.
- **"LIRICAL beats Twenty Genes"** if it is below 0 in both.
- Otherwise the result is mixed and is reported arm by arm.
- A3 and A4 measure the question loop and are reported, but they don't decide the verdict.

**Secondary (no pass line):**
- top-3 and top-10
- the subset of patients whose true gene both tools can rank
- a sensitivity run with uninformative REVEL (true missense also Beta(1.5, 4))

## Experiment 6 (added 2026-12-15, before any run): symptoms the true disease doesn't explain, and a larger DNA head-to-head
**Why.** An exploratory probe (`scripts/anomaly_probe.py`, Experiment 5's 200 patients, Twenty Genes defaults) found:
- Leak-free, about a third of a patient's recorded symptoms aren't explained by the true disease (1.0 of 3 at the first visit, 3.4 of 10.6 with all recorded).
- In the misses, the leading wrong gene is ahead mainly through symptoms it explains and the true disease doesn't (first visit: +3.95 nats of a 3.19-nat mean gap; the variant prior favours the true gene by 0.55). "No" answers are a small part.
- The winning wrong disease lists a median of 55–58 symptoms; the true disease (after its paper is removed) lists 10–14. Broad diseases "explain" stray findings.
- One added stray finding (a symptom of a random other disease) lowers first-visit top-1 from 30.5% to 25.0%.

**Part A: fixes** (new options, off by default):
- `breadth_weight` w: recorded symptoms are a sample of the patient's features, so each recorded "yes" costs w × log(the disease's expected number of features ÷ the median disease's). Answered questions are exempt. For two or three causes the mean of their expected counts is used.
- `yes_lr_cap` c: no single "yes" favours an explanation by more than c nats over "unsolved".
- A higher false-positive floor for recorded symptoms only (`answer_false_positive`, with `asked_false_positive` held at 0.02).

Candidates: `breadth_weight` 0.25 / 0.5 / 1.0; `yes_lr_cap` 1.5 / 2.5; recorded false positive 0.05 / 0.10.
- **A1, screen:** Experiment 5's 200 patients and VCFs, Twenty Genes only, first visit and all recorded (`anomaly_probe.py`). The candidate with the highest mean top-1 gain over the two arms advances if that gain is at least +3.0 points and neither arm loses more than 1.0 point. Otherwise Part A stops.
- **A2, published-patient benchmark:** the clean design of Experiments 3–4 (145 patients, seed 21, `--matchmaker split --onset-leakfree`, history on, `cost_slack` 0, 15 questions). Passes if top-1 at 15 questions is not significantly worse (the 95% interval's upper bound is above 0) and the point change is at least −2.0.
- **A3, new patients:** the 155 new patients of Part B, the candidate vs defaults, Twenty Genes only. Passes if the paired top-1 gain at the first visit has a 95% interval above 0 and all recorded is not significantly worse.
- **The candidate becomes the default only if A2 and A3 pass.**

**Part B: a firmer DNA head-to-head**
- **New patients:** one patient for each of the 155 dev genes not used in Experiment 5 (`compare_export.py`, seed 12, every remaining dev gene). Their 155 papers are removed from both tools (a separate LIRICAL data copy). Everything else is as in Experiment 5: the exome simulation (seed 5), arms A1–A4, LIRICAL settings, Twenty Genes defaults, scoring with ties against the truth.
- **Primary:** the pooled 355 patients (Experiment 5's 200 + the 155 new), A1 and A2, with the same verdict rule as Experiment 5: "Twenty Genes beats LIRICAL with DNA" only if the paired 95% interval is above 0 in both.
- **Secondary (no pass line):**
  - the 155 new patients alone
  - Twenty Genes with the Part A candidate vs LIRICAL
  - **Twenty Genes with its full mechanics:** matched published patients and gene evidence, as in the published-patient benchmark. Answers come only from half A of the other papers and matched patients only from half B, so the third leak can't happen. LIRICAL has nothing equivalent, so this is reported, not decisive.
  - robustness: top-1 after 1 or 2 added stray findings

## Experiment 7 (added 2026-12-16, before any run): the DNA head-to-head vs LIRICAL on the TEST split
**Why.** Experiment 6 found "Twenty Genes beats LIRICAL with DNA" on 355 dev patients. Every setting was chosen on dev, so the claim needs held-out genes. This is the first use of the test split. It runs once, and nothing is tuned after it.

**Frozen before the run.**
- Twenty Genes defaults as of this entry (`breadth_weight` 0, `yes_lr_cap` 0).
- LIRICAL 2.4.2 with Experiment 5's settings.
- Code checksums (sha256, first 12 characters): `config.py` e137aca4561e, `model.py` db3cff0e2708, `knowledge.py` b4d0f56b8c7f, `variants.py` c7fd6c6369d8, `scripts/dna_h2h.py` 820b2afe192a, `scripts/compare_export.py` 85fcc69db83f.
- Any code change needed to make the run work is logged as a deviation.

**Patients.**
- One single-cause patient for every test-split gene: all 311 (`compare_export.py --split test --seed 41 --pid-prefix T`).
- All their papers are removed from both tools (`setup_leakfree`, a separate LIRICAL data copy).
- Synthetic exomes as in Experiment 5 (`dna_h2h.py build`, seed 5).
- Scoring as before: top-1 by gene, ties against the truth, paired 95% bootstrap interval. A gene LIRICAL can't link to a disease counts as a LIRICAL miss.

**Primary:** arms A1 (first visit + VCF) and A2 (all recorded + VCF).
- **"Twenty Genes beats LIRICAL with DNA on held-out genes"** only if the interval is above 0 in both.
- **Mixed** if it is above 0 in exactly one.
- **No difference shown** if neither interval is above 0 and neither is below 0.
- If either interval is below 0, LIRICAL is reported as ahead in that arm.

**Secondary (no pass line):**
- A3 and A4
- top-3 and top-10
- the genes both tools can rank
- Twenty Genes with full mechanics (`--matched`: matched patients from half L of the papers + gene evidence)
- robustness to 1–2 stray findings (`anomaly_probe.py`, defaults)

## Experiment 8 (added 2026-12-16, before any run): robustness to stray symptoms, and questions answered from the patient's own record
**Why.** Experiments 6–7 found two things:
- **Stray symptoms hurt.** One stray symptom lowers first-visit top-1 by about 6 points. Broad wrong diseases "explain" symptoms the true disease doesn't list.
- **Questions add no top-1 with DNA** on the test split. In those runs, answers came from other published patients with the same disease (the cohort simulator). On average 8.6 of 15 answers were "unknown", and a third of patients got no answer at all.

**Split.** Dev only. The test split was used once in Experiment 7 and isn't reused. Experiment 6 showed that any setting tied to how many symptoms a disease lists is distorted by the leak-free design. No candidate here uses breadth.

**Part A: robustness.**
- **New option `pheno_temperature` τ** (default 1, off): each recorded (not asked) symptom's log-likelihood ratio against "no cause" is multiplied by τ. This covers "yes" and "no". Answered questions keep full weight. The DNA prior then counts for relatively more.
- **Candidates:**
  - `pheno_temperature` 0.5 and 0.75
  - `yes_lr_cap` 1.5 and 2.0
  - recorded false positive 0.10 (`answer_false_positive` 0.10, `asked_false_positive` 0.02)
- **Measure:** `anomaly_probe.py` gives top-1 at the first visit and with all recorded symptoms, each clean and with one added stray finding. The robustness score is the mean of the two "+1 stray" top-1s.
- **A1, screen:** Experiment 5's 200 patients. The best robustness gain advances if:
  - it is at least +3.0 points
  - neither clean arm loses more than 1.0 point

  Otherwise Part A stops.
- **A2, confirm on new patients:** Experiment 6's 155 patients. Passes if the paired 95% interval of the robustness gain is above 0 and neither clean arm is significantly worse.
- **A3, published-patient benchmark:** as in Experiment 6 (145 patients, 15 questions). Passes if the 95% interval's upper bound is above 0 and the point change is at least −2.0.
- **Adoption:** the candidate becomes the default only if A2 and A3 pass.

**Part B: questions answered from the patient's own record.**
- **New simulator mode `record`:**
  - a symptom recorded as present → "yes"
  - recorded as excluded → "no"
  - anything else → "unknown"
  - no added noise

  These are the real patient's real findings: the nearest stand-in for clinical answers in this data. Caveat: what authors chose to record (and to rule out) is shaped by the diagnosis.
- **Run:** Twenty Genes with DNA, defaults, 15 questions, on the 355 dev head-to-head patients. Arm name `tg_record`.
- **Primary:** top-1 after 15 questions vs Twenty Genes at the first visit, same patients, paired 95% bootstrap. "Questions help with record answers" only if the interval is above 0.
- **Secondary (no pass line):**
  - the answer mix
  - top-3 and top-10
  - LIRICAL given the same answers (vs LIRICAL at the first visit, and vs Twenty Genes)
  - if Part A's candidate passed A1: the same run with the candidate

## Experiment 9 (added 2026-12-17, before any run): temper recorded symptoms and answers equally
**Why.** In Experiment 8, `pheno_temperature` 0.5 (recorded symptoms at half weight, answers at full weight) gained about 6 points on the DNA head-to-head. It lost 4.8 on the published-patient benchmark, and most of that loss came during the questions: −1.4 at the start, −4.8 after 15 questions. The likely cause is the mismatch: answers outweigh the tempered symptoms. A single setting for all symptom evidence removes the mismatch.

**Candidate (one, no screen):** `pheno_temperature` 0.5 with a new option `temper_asked` on, so answered questions are tempered too. Everything else stays at defaults. Dev only.

**Checks:**
- **B1, published-patient benchmark:** as in Experiments 6–8 (145 patients, seed 21, 15 questions). Passes if top-1 at 15 questions has a 95% interval with its upper bound above 0 and a point change of at least −2.0.
- **B2, DNA head-to-head after questions:** pooled 355, answers from other published patients (the cohort simulator, as in Experiments 5–6), Twenty Genes with the candidate vs defaults. Passes if top-1 after 15 questions is not significantly worse (the interval's upper bound is above 0).
- The first-visit and all-recorded arms have no answered questions, so they equal Experiment 8's results (+6.2 and +5.1, pooled 355). They are carried over, not rerun.
- **Adoption:** the candidate becomes the default only if B1 and B2 pass.
- **Secondary:** top-1 at the start of the benchmark; patients won and lost; top-3 and top-10.

## Experiment 10 (added 2026-12-17, before any run): cheap questions only at first
**Why.** The 2026-12-17 investigation found that `cost_slack` 0.4 halves question effort (about 19 vs 39 units per patient). It also lowers the exact gene set for two- and three-cause patients by 8.3 points (23.3% vs 31.7%, 300 dev patients, seed 5). The existing option `cost_slack_questions` N uses cheap questions only for the first N, then the most informative ones. That could keep most of the effort saving and recover the second causes.

**Candidates:** `cost_slack_questions` 5 and 10, with `cost_slack` 0.4. **Reference:** current defaults (cheap questions throughout). **Effort yardstick:** the plain picker (`cost_slack` 0). Dev only, 15 questions.

**Steps:**
- **C1, screen:** the multi-cause benchmark on seed 5 (the patients of the investigation: 300 dev patients; 150 one cause, 75 two, 45 three, 30 hidden gene). The N with the higher exact set for two + three causes advances; on a tie, the lower mean effort.
- **C2, confirm on fresh patients:** the same design on seed 6, which hasn't been used. Candidate vs current defaults, paired. Passes if the exact-set gain for two + three causes has a 95% interval above 0.
- **Guard G1:** on seed 6, single-cause patients' exact set is not significantly worse (the interval's upper bound is above 0).
- **Guard G2:** the leak-free published-patient benchmark (145 patients, seed 21, as in Experiments 6–9 but with `cost_slack` 0.4 instead of 0). Candidate vs current defaults. Passes if top-1 at 15 questions has an interval with its upper bound above 0 and a point change of at least −2.0.
- **Guard G3, effort:** on seed 6, the candidate's mean question effort is at most 75% of the plain picker's.
- **Adoption:** the candidate becomes the default only if C2, G1, G2 and G3 all pass.
- **Secondary:** exact set by number of causes, all true genes in the top 5, false second cause, and the hidden-gene patients.

## Experiment 11 (added 2026-12-18, before any run): more two- and three-cause diagnoses without hurting single-cause patients
**Why.** In the existing seed-5 and seed-6 runs under current defaults, a wrong gene is almost never named. Two- and three-cause misses are under-naming: a true gene stays below 50% or never surfaces (dual misses on seed 5: 24 of 48 have every true gene in the top 5). Naming the most likely gene set instead of the genes at 50% or more changes the two-cause exact set only 31 → 33 of 75 (seed 6). So the target is gathering evidence for the extra cause during the questions, not the naming rule.

**Candidates** (each with all other settings at defaults; dev only, 15 questions):
- **M1** `slack_unexplained` on (new option): the cheap picker (`cost_slack` 0.4) is replaced by the most informative question only while the most likely explanation leaves a "yes" symptom unexplained.
- **M2** `ig_target` "genes": a question's value is its information about the gene set, so telling apart subtypes of the leading gene counts for nothing.
- **M3** M1 + M2.
- **M4** prior: `p_two_causes` 0.15 and `p_three_causes` 0.08.

**Reference:** current defaults.

**Steps:**
- **S1, screen:** the multi-cause benchmark on seed 5 (300 dev patients: 150 one cause, 75 two, 45 three, 30 hidden gene); the reference is the existing `results/final/x9_multi_old.csv`. A candidate is eligible if, on single-cause patients, the exact set falls by at most 2.0 points and false second causes rise by at most 2.0 points (point values). The eligible candidate with the largest two + three cause exact-set gain advances, if that gain is at least +5.0; on a tie, the lower mean effort. Otherwise the experiment stops.
- **C, confirm on fresh patients:** the same design on seed 7, not used before. Candidate vs defaults, paired. Passes if the two + three cause exact-set gain has a 95% interval above 0.
- **Guard G1:** on seed 7, single-cause exact set: interval upper bound above 0 and point change at least −2.0.
- **Guard G1b:** on seed 7, false second causes in single-cause patients are not significantly more frequent (interval lower bound at or below 0).
- **Guard G2:** the leak-free published-patient benchmark as in Experiment 10 (145 patients, seed 21, 15 questions). Passes if top-1 at 15 questions has an interval with its upper bound above 0 and a point change of at least −2.0.
- **Guard G3, effort:** on seed 7, mean question effort at most 1.5× the defaults'.
- **Adoption:** the candidate becomes the default only if C, G1, G1b, G2 and G3 all pass.
- **Secondary:** exact set by number of causes, all true genes in the top 5, most likely gene set exact, hidden-gene patients.

## Experiment 12 (added 2026-12-18, before any run): a lower naming line for a cause that explains leftover symptoms
**Why.** Experiment 11 found that two- and three-cause misses are under-naming: the extra gene often ranks high but stays below the 50% naming line. A new option `second_name_line` x names a further gene with P(involved) ≥ x. It applies only when at least one gene is already at 50% or more, the named genes leave a "yes" symptom unexplained (under a 5% chance from each), and this gene's most likely disease gives one of those leftover symptoms at least a 5% chance. It repeats, best gene first. The model and the questions are unchanged; only which genes are named (and the confidence of that set) changes.

**Candidates:** x = 0.4, 0.3, 0.2. **Reference:** current defaults (x off). Dev only, 15 questions. The benchmark logs the named set under all three lines in one run (`set_genes_l40` / `_l30` / `_l20`), scored with `scripts/multi_score.py --line NN`.

**Steps:**
- **S1, screen:** seed 5 (300 dev patients: 150 one cause, 75 two, 45 three, 30 hidden gene), one defaults run that logs all lines. A line is eligible if, on single-cause patients, the exact set falls by at most 2.0 points and false second causes rise by at most 2.0 points (point values). The eligible line with the largest two + three causes exact-set gain advances, if that gain is at least +5.0; on a tie, the higher line. Otherwise the experiment stops.
- **C, confirm on fresh patients:** the same design on seed 8, not used before. Passes if the two + three causes exact-set gain has a 95% interval above 0.
- **Guard G1:** on seed 8, single-cause exact set: interval upper bound above 0 and point change at least −2.0.
- **Guard G1b:** on seed 8, false second causes in single-cause patients: interval lower bound at or below 0 and point change at most +2.0.
- **Guard G2:** the leak-free published-patient benchmark (145 patients, seed 21, 15 questions, as in Experiment 11). These are single-cause patients and the ranking doesn't change, so the measure is the exact named set at 15 questions: interval upper bound above 0 and point change at least −2.0.
- **Adoption:** the line becomes the default only if C, G1, G1b and G2 all pass.
- **Secondary:** exact set by number of causes, hidden-gene patients, and precision of confident calls (confidence ≥ 0.5) on the published-patient benchmark.

## Experiment 13 (added 2026-12-18, before any run): organ-system (review-of-systems) questions
**Why.** Experiment 12's follow-up found that in 56 of 120 multi-cause patients the named gene explains every symptom found, because the second disease's features never come up. The question pool holds only the leading explanations' symptoms. Broad organ-system questions ("any heart problems?", the children of "Phenotypic abnormality") can reveal an organ system the leading explanation doesn't touch, wherever the second cause ranks. A new option `organ_questions` always adds them to the pool. The information-gain picker (and `cost_slack`) still decide whether to ask them. Most cost 1. A smoke run on 20 throwaway patients (seed 99, never used for a decision) showed they are asked about 1.5 times in 15 questions. Its numbers are not used.

**Candidates** (others at defaults; dev only, 15 questions):
- **O1** `organ_questions` on.
- **O2** O1 + `slack_unexplained`: after an organ "yes" that the leading explanation can't account for, the most informative follow-up questions are asked.
- **O3** O2 + `ig_target` "genes" (Experiment 11's M3 plus organ questions).

**Reference:** current defaults.

**Steps:** as in Experiment 11.
- **S1, screen:** seed 5 (300 dev patients), reference `x12_s5_default.csv`. A candidate is eligible if single-cause exact set falls by at most 2.0 and false second causes rise by at most 2.0 (points). The eligible one with the largest two + three causes exact-set gain advances, if that gain is at least +5.0; on a tie, the lower mean effort. Otherwise stop.
- **C, confirm:** seed 8, not used before. Two + three causes exact-set gain with a 95% interval above 0.
- **G1:** seed 8 single-cause exact set: interval upper bound above 0 and point at least −2.0.
- **G1b:** seed 8 false second causes: interval lower bound at or below 0 and point at most +2.0.
- **G2:** published-patient benchmark (145, seed 21, 15 questions), top-1 at 15 questions vs `x11_bench_default.csv`: interval upper bound above 0 and point at least −2.0.
- **G3:** seed 8 mean question effort at most 1.5× the defaults'.
- **Adoption:** only if C, G1, G1b, G2 and G3 all pass.
- **Secondary:** exact set by number of causes, all true genes in the top 5, hidden-gene patients, organ questions asked per patient and their answers.

## Experiment 14 (added 2026-12-19, before any run): more evidence about a further cause
**Why.** In about half the multi-cause patients, the second disease's features never come up in 15 questions (Experiment 12 follow-up). An exploratory check on throwaway patients (seed 99, 30 two-/three-cause patients, never used for a decision) found two more losses:
- The question scorer always hits its cap of 1,500 explanations. It drops a median 6% of the probability (13% at the 90th percentile), and a missed true gene keeps a median 86% of its weight.
- In 19% of question choices, the missed true gene isn't among the 25 leading units that supply the questions.

**Candidates** (others at defaults; dev only, 15 questions, each open question uses one of the 15):
- **E1** `open_questions` 2 (new): once confidence reaches 0.9, ask an open question ("anything else?"), up to twice. It reveals one recorded symptom, at random, not yet covered. It costs 1, and the simulated answer comes from the patient's own record only.
- **E2** `open_questions` 4.
- **E3** `explainer_units` 10 (new): the question pool also gets the symptoms of the 10 units, outside the most likely explanation, that best explain its leftover "yes" symptoms.
- **E4** `ig_max_hyps` 6000 (new setting; default 1500).
- **E5** E1 + E3 + E4.

**Reference:** current defaults. Steps, lines and guards as in Experiment 13:
- **S1:** seed 5 vs `x12_s5_default.csv`. Eligible if single-cause exact set falls by at most 2.0 and false second causes rise by at most 2.0 (points). The largest two + three causes exact-set gain advances if at least +5.0; on a tie, the lower mean effort. Otherwise stop.
- **C:** seed 9, not used before. Two + three causes exact-set gain with a 95% interval above 0.
- **G1:** seed 9 single-cause exact set: interval upper bound above 0 and point at least −2.0.
- **G1b:** seed 9 false second causes: interval lower bound at or below 0 and point at most +2.0.
- **G2:** published-patient benchmark (145, seed 21, 15 questions), top-1 at 15 questions vs `x11_bench_default.csv`: interval upper bound above 0 and point at least −2.0.
- **G3:** seed 9 mean question effort at most 1.5× the defaults'.
- **Adoption:** only if C, G1, G1b, G2 and G3 all pass.
- **Secondary:** exact set by number of causes, all true genes in the top 5, hidden-gene patients, open questions asked per patient.

## Experiment 15 (added 2026-12-19, before any run): fewer unsolved cases and a more accurate "new disease"
**Why.** Exploratory look at the current-default runs (seeds 5 and 9, `x15_s5_e2.csv`, `x15_s9_e2.csv`):
- 12 of 300 single-cause patients end with no gene named (none at 50%+). P(unsolved) is under 0.5 in all of them. Every one had the true gene leading at some step, and mostly "no" answers then pushed it under 50%.
- These patients never reach 90% confidence, so they never get the "anything else?" questions (Experiment 14).
- Hidden-gene ("new disease") patients do worst: 11 of 60 are solved; 15 of 60 end with nothing named, 10 of those with the true gene not first.
- 10 of 37 "new disease" flags were on patients without a hidden gene.

**Candidates** (others at defaults; dev only, 15 questions):
- **F1** `open_when_unnamed` 5 (new): the open questions are also asked while no gene is named after 5 questions, not only once confident. Still at most 4 in total.
- **F2** `open_when_unnamed` 0: the same from the first question.
- **F3** `p_new_disease` 0.35 (default 0.25, tuned 2026-12-10 under old defaults).
- **F4** `matchmaker_pseudocount` 0.25 (default 0.5): trust matched patients more.

**Reference:** current defaults (including `open_questions` 4).

**Design:** 300 dev patients per run, `--dual 0.2 --triple 0.1 --holdout 0.3`: 60 two-cause, 90 hidden-gene, 30 three-cause, 120 single-cause. 15 questions. Scored with `scripts/multi_score.py`.

**Primary measure P:** exact named set, single-cause and hidden-gene patients pooled (210). Ending with nothing named or a wrong gene both count as misses.

**Steps:**
- **S1, screen:** seed 10 (not used before), defaults rerun plus each candidate. A candidate is eligible if, in point values, single-cause exact set falls by at most 2.0, wrong gene named (single + hidden) rises by at most 2.0, and two + three causes exact set falls by at most 3.0. The eligible candidate with the largest gain in P advances, if that gain is at least +3.0; on a tie, the lower mean effort. Otherwise stop.
- **C, confirm:** seed 11, not used before. Gain in P with a 95% interval above 0.
- **G1:** seed 11 single-cause exact set: interval upper bound above 0 and point at least −2.0.
- **G1b:** seed 11 wrong gene named (single + hidden): interval lower bound at or below 0 and point at most +2.0.
- **G1c:** seed 11 false second cause in single-cause patients: interval lower bound at or below 0 and point at most +2.0.
- **G1d:** seed 11 two + three causes exact set: interval upper bound above 0 and point at least −3.0.
- **G2:** published-patient benchmark (145, seed 21, 15 questions), top-1 at 15 questions vs `x15_bench_e2.csv` (current defaults): interval upper bound above 0 and point at least −2.0.
- **G3:** seed 11 mean question effort at most 1.5× the defaults'.
- **Adoption:** only if C, G1, G1b, G1c, G1d, G2 and G3 all pass.
- **Secondary:** nothing named (single + hidden); hidden gene named exactly and flagged new; "new disease" flags on single-cause patients; all true genes in the top 5.

## Experiment 16 (added 2026-12-20, before any screen or confirmation run): a stronger undescribed-disease profile, then "anything else?" while unsolved
**Why.** In Experiment 15, F1 (`open_when_unnamed` 5) named the hidden gene more often but also wrong genes (11.1% → 25.6%). In those wrong cases (seed 10) the true gene was mostly second and the decoy only just over 50%. Nearly every hidden gene had two matched patients, but their evidence counted for little. A matched patient with only a close parent of a symptom gets credit 0.5 per ontology step. Exploratory check on throwaway patients (seed 99, 60 hidden-gene patients, never used for decisions), all with `open_when_unnamed` 5, hidden-gene exact / wrong gene vs defaults:
- trigger alone: +5.0 / +8.3
- + `matchmaker_pseudocount` 0.25: +11.7 / +1.7
- + `matchmaker_beta` 0.8 (new): +15.0 / +1.7
- + `new_disease_scale` 3.0: +3.3 / −1.7

**Candidates** (others at defaults; dev only, 15 questions):
- **H1** `open_when_unnamed` 5 + `matchmaker_beta` 0.8
- **H2** `open_when_unnamed` 5 + `matchmaker_pseudocount` 0.25
- **H3** `open_when_unnamed` 5 + both
- **H4** `matchmaker_beta` 0.8 alone (profile change without the trigger)

**Reference:** current defaults.

**Design:** as Experiment 15 (300 dev patients, `--dual 0.2 --triple 0.1 --holdout 0.3`; 120 single-cause, 90 hidden-gene, 60 two-cause, 30 three-cause). Primary measure P: exact named set for single-cause + hidden-gene patients (210).

**Steps:** as Experiment 15, with fresh seeds. Seed 10 shaped these candidates, so the screen moves to seed 12.
- **S1, screen:** seed 12 (not used before), defaults plus H1–H4. The same eligibility lines as Experiment 15: single-cause exact −2.0 at most; wrong gene named (single + hidden) +2.0 at most; two + three causes exact −3.0 at most. The eligible candidate with the largest gain in P advances, if at least +3.0; on a tie, the lower mean effort. Otherwise stop.
- **C, confirm:** seed 11 (not used before): gain in P with a 95% interval above 0.
- **Guards G1, G1b, G1c, G1d, G2, G3:** exactly as in Experiment 15 (seed 11; published-patient benchmark vs `x15_bench_e2.csv`).
- **Adoption:** only if C and every guard pass.

## Experiment 17 (added 2026-12-20, before any screen or confirmation run): fewer false "new disease" labels
**Why.** Since Experiment 16, more patients whose disease is listed get the "new disease" label (seed 11: 13 vs 4 of 210). In every case the gene is known and usually right, and its "new disease" explanation outweighs its known diseases. A likely cause: the matched patients of a known gene mostly have its known disease, and with more credit (`matchmaker_beta` 0.8, `matchmaker_pseudocount` 0.25) the "new disease" explanation becomes a looser copy of it.

**New test group:** `run_benchmark.py --expansion F` adds F × n patients after the others (the first n stay the same for a seed). Each has a gene with two or more known disease entries; only the patient's own entry is hidden (`hide_rows`), so the gene stays known. These are phenotypic-expansion patients: the right call is the gene, ideally with the "new disease" label.

**Exploratory check** (throwaway seed 99, never used for decisions):
- A label-only margin can't separate the two groups. False labels had new/known ratios of 22 and 8,285; true expansion labels ranged from 1.2 to 12 million. `new_label_margin` 3 changed nothing, so it isn't a candidate.
- `matchmaker_known` 1.0 cut expansion labels from 40% to 12.5%.

**Candidates** (others at defaults; dev only, 15 questions):
- **K1** `known_gene_mm_beta` 0.5 + `known_gene_mm_pseudocount` 0.5: genes with known diseases keep the matched-patient weighting from before Experiment 16
- **K2** `known_gene_mm_beta` 0.5 only
- **K3** `matchmaker_known` 1.0: matched patients also raise the gene's known diseases
- **K4** `expansion_factor` 0.1 (default 0.2): lower prior for a new disease in a known gene

**Reference:** current defaults (after Experiment 16).

**Design:** `--n 300 --dual 0.2 --triple 0.1 --holdout 0.3 --expansion 0.3`: 120 single-cause, 60 two-cause, 30 three-cause, 90 hidden-gene, 90 expansion patients. 15 questions.

**Primary measure P:** share of patients with a listed disease (single + two + three causes, 210) whose top gene carries the "new disease" label. Lower is better.

**Steps:**
- **S1, screen:** seed 13 (not used before). Eligible if, in point values:
  - listed-disease exact set falls by at most 2.0
  - single-cause + hidden-gene exact set falls by at most 2.0
  - wrong gene named (single + hidden) rises by at most 2.0
  - hidden gene named and labelled new falls by at most 3.0
  - expansion exact set falls by at most 3.0
  - expansion named and labelled new falls by at most 5.0

  The eligible candidate with the largest cut in P advances if the cut is at least 2.0 points; on a tie, the lower mean effort. Otherwise stop.
- **C, confirm:** seed 14 (not used before). The change in P has a 95% interval below 0.
- **Guards (seed 14):**
  - **G1** listed-disease exact: upper bound above 0, point at least −2.0
  - **G1b** single + hidden exact: upper bound above 0, point at least −2.0
  - **G1c** wrong gene named (single + hidden): lower bound at or below 0, point at most +2.0
  - **G1d** hidden gene named and labelled new: point at least −3.0
  - **G1e** expansion exact: point at least −3.0
  - **G1f** expansion named and labelled new: point at least −5.0
  - **G2** published-patient top-1 at 15 questions vs `x17_bench_h3.csv` (current defaults): upper bound above 0, point at least −2.0
  - **G3** mean effort at most 1.5× the defaults'
- **Adoption:** only if C and every guard pass.

## Experiment 17 results (2026-12-20, dev)
- **S1, screen (seed 13), vs a defaults rerun (`x18_s13_default.csv`).** P = share of listed-disease patients (210) whose top gene is labelled "new disease"; defaults 6.7% (single 2.5%, two + three causes 12.2%).

| Candidate | **P** | Listed exact | Hidden named + new | Expansion exact | Expansion named + new | Eligible |
|---|---|---|---|---|---|---|
| K1 known genes keep old weighting | −5.7 [−9.0, −2.9] | +0.0 | +3.3 | **−8.9** | **−14.4** | no |
| K2 known genes keep old `matchmaker_beta` | −3.8 | −0.5 | +5.6 | **−5.6** | **−11.1** | no |
| K3 `matchmaker_known` 1.0 | −5.2 [−9.0, −1.9] | +0.0 | −1.1 | +8.9 | **−22.2** | no |
| K4 `expansion_factor` 0.1 | −3.3 | **−2.4** | +2.2 | −1.1 | **−5.6** | no |

  Single + hidden exact and wrong genes stayed within their lines for all four. **No candidate is eligible; the experiment stops and nothing is adopted.** No confirmation or guard runs; seed 14 stays unused.
- **Reading.** Every change that removes false labels on listed diseases removes correct labels on expansion patients about two to four times as often. On this benchmark the label can't tell "a listed disease whose patients show more than its annotation" from "a disease of this gene that isn't listed". K3 is the notable trade: expansion patients get the right gene more often (+8.9), but the label then names a listed disease of that gene instead of "new disease".
- **Defaults on the new expansion group** (90 patients, known gene, own entry hidden): 57.8% named exactly, 36.7% named with the "new disease" label, 26.7% nothing named, 15.6% wrong gene.

## Experiment 16 results (2026-12-20, dev)
- **S1, screen (seed 12), vs a defaults rerun (`x17_s12_default.csv`).** P = exact set, single-cause + hidden-gene patients (210):

| Candidate | **P** | 1 cause exact | Wrong gene named (1 + hidden) | 2 + 3 causes exact | Hidden exact | Eligible |
|---|---|---|---|---|---|---|
| H1 trigger + `matchmaker_beta` 0.8 | +3.8 [−1.4, +9.5] | −1.7 | **+2.4** | +2.2 | +11.1 | no (wrong gene) |
| H2 trigger + `matchmaker_pseudocount` 0.25 | +0.5 | −1.7 | **+5.2** | +2.2 | +3.3 | no (wrong gene) |
| H3 trigger + both | **+7.6** [+2.4, +13.3] | +0.0 | +0.0 | −2.2 | +17.8 | yes |
| H4 `matchmaker_beta` 0.8 alone | +2.9 | −1.7 | +1.0 | +1.1 | +8.9 | yes (below +3.0) |

  H3 advances.
- **C, confirm (seed 11, `x17_s11_default.csv` vs `x17_s11_h3.csv`):** P +10.5 [+5.2, +16.2], 67.1% → 77.6%. **PASS.**
- **G1** single-cause exact: +2.5 [−2.5, +7.5]. PASS.
- **G1b** wrong gene named (single + hidden): +1.0 [−2.9, +4.8]. PASS.
- **G1c** false second cause: +0.8 [+0.0, +2.5]. PASS.
- **G1d** two + three causes exact: +5.6 [−3.3, +14.4]. PASS.
- **G2** published-patient top-1 at 15 questions (`x17_bench_h3.csv` vs `x15_bench_e2.csv`): 42.1% → 42.1%, +0.0 [−8.3, +8.3]. PASS.
- **G3** mean effort 17.6 → 17.7 (1.0×). PASS.
- **Adopted** (2026-12-20): `open_when_unnamed` 5, `matchmaker_beta` 0.8, `matchmaker_pseudocount` 0.25.
- **Secondary (seed 11):**
  - Hidden-gene exact 35.6% → 56.7% (+21.1 [+10.0, +32.2]); nothing named 45.6% → 23.3%; wrong gene 18.9% → 20.0%.
  - Single-cause nothing named 6.7% → 3.3%.
  - All true genes in the top 5 (single + hidden) +7.1 [+3.3, +11.4].
  - **Cost:** "new disease" labels on patients whose disease is known rose: single-cause 1.7% → 4.2%, two + three causes 2.2% → 8.9% (+6.7 [+1.1, +13.3]). The gene is usually still right; the label "new disease" is not.
- **Deviation:** none from the steps. The screen seed moved from 10 to 12 before any run, as pre-registered, because seed 10 had shaped the candidates.
- **Website:** shows the same "anything else?" step when no gene is named after 5 questions.

## Experiment 15 results (2026-12-19, dev)
- **S1, screen (seed 10), vs a defaults rerun (`x16_s10_default.csv`).** P = exact set, single-cause + hidden-gene patients (210):

| Candidate | **P** | 1 cause exact | Wrong gene named (1 + hidden) | 2 + 3 causes exact | Hidden exact | Hidden nothing named | Eligible |
|---|---|---|---|---|---|---|---|
| F1 `open_when_unnamed` 5 | +4.8 [+1.0, +8.6] | +0.8 | **+6.2** [+1.9, +10.5] | −1.1 | +10.0 | −24.4 | no (wrong gene) |
| F2 `open_when_unnamed` 0 | +3.8 [−1.4, +9.0] | −0.8 | **+3.8** | −2.2 | +10.0 | −18.9 | no (wrong gene) |
| F3 `p_new_disease` 0.35 | +4.3 [+0.5, +8.6] | +3.3 | −1.4 | **−8.9** | +5.6 | −4.4 | no (2 + 3 causes) |
| F4 `matchmaker_pseudocount` 0.25 | +2.9 [+0.0, +6.2] | +1.7 | +1.4 | −1.1 | +4.4 | −7.8 | yes |

  Only F4 is eligible, and its gain (+2.9) is below the +3.0 line. **The experiment stops; nothing is adopted.** No confirmation or guard runs.
- **Reading.** Asking "anything else?" in unsolved states (F1) cuts hidden-gene patients with nothing named from 57.8% to 33.3%. Hidden-gene exact rises +10.0 [+2.2, +17.8]. But wrong genes named in hidden-gene patients rise from 11.1% to 25.6%: the extra findings lift a decoy's known disease past 50% more often than the true gene's undescribed disease. The wrong-gene line blocked trading "unsolved" for wrong answers. A higher new-disease prior (F3) helps single-cause and hidden-gene patients but costs two-/three-cause patients 8.9 points.
- **Defaults rerun:** single-cause exact 93.3%, hidden-gene exact 31.1% (nothing named 57.8%), two + three causes exact 46.7%.

## Experiment 14 results (2026-12-19, dev)
- **S1, screen (seed 5), vs defaults (`x12_s5_default.csv`):**

| Candidate | 1 cause exact | False 2nd cause | 2 causes exact | 3 causes exact | **2 + 3 exact** | Effort |
|---|---|---|---|---|---|---|
| E1 `open_questions` 2 | +0.7 | −0.7 | +4.0 | +6.7 | +5.0 [−2.5, +12.5] | 19.1 → 18.6 |
| **E2 `open_questions` 4** | +1.3 | −0.7 | +9.3 | +6.7 | **+8.3 [+0.8, +15.8]** | 19.1 → 18.0 |
| E3 `explainer_units` 10 | +0.0 | +0.0 | −1.3 | +0.0 | −0.8 [−2.5, +0.0] | 19.1 → 19.1 |
| E4 `ig_max_hyps` 6000 | +2.0 | +0.0 | +1.3 | +0.0 | +0.8 [−3.3, +5.0] | 19.1 → 18.8 |
| E5 E1 + E3 + E4 | +2.0 | +0.0 | +6.7 | +4.4 | +5.8 [−1.7, +13.3] | 19.1 → 18.7 |

  All eligible. **E2 advances.** Open questions asked per patient: 2.5 (one cause 2.54, two 2.61, three 2.53).
- **C, fresh patients (seed 9), E2 vs defaults:** two + three causes exact set 15.8 → 24.2, **+8.3 [+3.3, +14.2]. Pass.** Two causes 24.0 → 38.7, +14.7 [+6.7, +24.0]; three causes 2.2 → 0.0. All true genes in the top 5: +8.3 [+0.8, +15.8]. Hidden gene: +0.0.
- **G1, single cause:** 90.7 → 91.3, +0.7 [+0.0, +2.0]. Pass.
- **G1b, false second cause:** 0.0 → 0.0. Pass.
- **G2, published-patient benchmark (145, same patients as `x11_bench_default.csv`):** top-1 at 15 questions 42.1 → 42.1, +0.0 [−2.8, +2.8]. Pass. Top-3 −2.1 [−5.5, +0.7], top-10 +0.7; exact named set +0.0. About 0.8 open questions per patient; effort 17.0 → 16.9.
- **G3, effort (seed 9):** 18.3 → 17.3, 0.95×. Pass.

**Decision: adopted.** `open_questions` 4 is the default (`twentygenes/config.py`). `explainer_units` stays 0 and `ig_max_hyps` stays 1500.
- **Scope:** the open question is part of the simulated question loop (`twentygenes/runner.py`). It was added to the website the same day, outside the experiment.
- **Note for later comparisons:** reference runs made before this change have open questions off.

## Experiment 13 results (2026-12-18, dev)
- **S1, screen (seed 5), vs defaults (`x12_s5_default.csv`):**

| Candidate | 1 cause exact | False 2nd cause | 2 causes exact | 3 causes exact | **2 + 3 exact** | Effort |
|---|---|---|---|---|---|---|
| O1 organ questions | +0.7 | +0.0 | +1.3 | +0.0 | +0.8 [−4.2, +6.7] | 19.1 → 19.1 |
| O2 O1 + `slack_unexplained` | +3.3 | +0.0 | +2.7 | +0.0 | +1.7 [−5.8, +9.2] | 19.1 → 25.5 |
| **O3 O2 + `ig_target` genes** | +2.0 | −0.7 | +8.0 | +0.0 | **+5.0 [−1.7, +11.7]** | 19.1 → 25.9 |

  All eligible. **O3 advances**, at exactly the +5.0 line. Without organ questions, the same settings (Experiment 11's M3) scored +5.8 on these patients, so organ questions added nothing on top in the screen.
- **Organ questions asked (seed 5, O3):** 2.0 per single-cause patient (93% "no"), 0.9 per two-cause and 0.9 per three-cause patient (about 30% "yes"). The picker uses them mostly to rule diseases out, not to find a further cause.
- **C, fresh patients (seed 8), O3 vs defaults:** two + three causes exact set 26.7 → 29.2, **+2.5 [−4.2, +9.2]. Fail.** Two causes +6.7 [−2.7, +17.3], three causes −4.4.
- **G1, single cause:** 92.7 → 93.3, +0.7 [−4.0, +4.7]. Pass.
- **G1b, false second cause:** 0.7 → 0.7. Pass.
- **G2, published-patient benchmark (145):** top-1 at 15 questions 42.1 → 43.4, +1.4 [−5.5, +8.3]. Pass. Top-3 −4.8, top-10 +0.0; effort there 17.0 → 30.5.
- **G3, effort (seed 8):** 18.4 → 25.1, 1.36×. Pass.

**Decision: not adopted; defaults unchanged** (`organ_questions` off).

## Experiment 12 results (2026-12-18, dev)
- **Check:** the screen run's default named set equals `x12_s5_default.csv` (the change only adds logged columns).
- **S1, screen (seed 5), vs defaults:**

| Line | 1 cause exact | False 2nd cause | 2 causes exact | 3 causes exact | **2 + 3 exact** |
|---|---|---|---|---|---|
| 0.4 | +0.0 | +0.0 | +0.0 | +0.0 | +0.0 |
| 0.3 | +0.0 | +0.7 | +0.0 | +2.2 | +0.8 [+0.0, +2.5] |
| 0.2 | +0.0 | +0.7 | +1.3 | +4.4 | **+2.5 [+0.0, +5.8]** |

  All lines are eligible, but the best gain (+2.5 at 0.2) is below the +5.0 line. **The experiment stops; not adopted.** No confirmation or guard runs.
- **Exploratory follow-up** (not part of the test; `scripts/naming_diag.py`, same 120 seed-5 multi-cause patients, last step): 128 true genes are not named.
  - Only 8 have P(involved) ≥ 0.2. Most sit at 1–20%. They rank in the top 5 only because hundreds of decoys sit far lower.
  - In 56 of the 120 patients, the named genes explain every "yes" symptom. The missed disease's distinctive features never came up.
  - The largest group a lower line could reach is 17 genes at 5–20% that explain a leftover symptom. Naming them would need a line near 0.05, with an untested cost in false second causes.

## Experiment 11 results (2026-12-18, dev)
- **Reference check:** the defaults rerun on seed 5 (`x12_s5_default.csv`) reproduces `x9_multi_old.csv` exactly. Δ is against the rerun.
- **S1, screen (seed 5), vs defaults:**

| Candidate | 1 cause exact | False 2nd cause | 2 causes exact | 3 causes exact | **2 + 3 exact** | Effort |
|---|---|---|---|---|---|---|
| M1 `slack_unexplained` | +1.3 | +0.0 | +1.3 | +0.0 | +0.8 [−5.0, +6.7] | 19.1 → 26.0 |
| M2 `ig_target` genes | +2.7 | −0.7 | +4.0 | +0.0 | +2.5 [−3.3, +8.3] | 19.1 → 19.1 |
| **M3 M1 + M2** | +2.0 | −0.7 | +9.3 | +0.0 | **+5.8 [−0.8, +12.5]** | 19.1 → 26.1 |
| M4 prior 0.15 / 0.08 | +2.0 | +0.0 | +2.7 | +0.0 | +1.7 [−3.3, +6.7] | 19.1 → 18.8 |

  All four are eligible. **M3 advances** (+5.8, above the +5.0 line). Hidden-gene patients: M3 +13.3, M4 −6.7. The three-cause exact set stays at 2.2% under every candidate.
- **C, fresh patients (seed 7), M3 vs defaults:** two + three causes exact set 32.5 → 34.2, **+1.7 [−5.0, +8.3]. Fail.** Two causes 46.7 → 48.0, three causes 8.9 → 11.1.
- **G1, single cause:** 90.0 → 88.7, −1.3 [−6.0, +3.3]. Pass.
- **G1b, false second cause:** 0.0 → 0.0. Pass.
- **G2, published-patient benchmark (145, reference `x11_bench_default.csv`, same patients):** top-1 at 15 questions 42.1 → 40.7, −1.4 [−8.3, +6.2]. Pass. Top-3 64.8 → 60.0, top-10 80.7 → 82.8. Effort there 17.0 → 29.5.
- **G3, effort (seed 7):** 19.2 → 25.6, 1.33×. Pass.
- **Secondary (seed 7):** all true genes in the top 5, two + three causes, 59.2 → 70.0, +10.8 [+2.5, +19.2] (two causes +10.7, three +11.1). On seed 5 the same measure was −1.7 [−10.0, +6.7], so the ranking gain is not consistent across seeds. Hidden gene +0.0.

**Decision: not adopted; defaults unchanged** (`slack_unexplained` off, `ig_target` "units"). The screen gain did not hold on fresh patients.

## Experiment 10 results (2026-12-17, dev)
- **C1, screen (seed 5), each vs current defaults, two + three causes exact set:**
  - N = 5: +5.0 [−1.7, +11.7], effort 19.1 → 36.6
  - N = 10: +2.5 [−2.5, +8.3], effort 19.1 → 30.6
  - **N = 5 advances.**
- **C2, fresh patients (seed 6), N = 5 vs current defaults:** exact set 26.7 → 25.0, −1.7 [−7.5, +4.2]. **Fail.**
  - All true genes in the top 5: 67.5 → 61.7.
  - The plain picker on the same patients: +4.2 [−2.5, +11.7], also not significant.
- **G1, single cause:** 88.7 → 93.3, +4.7 [+0.0, +10.0]. **Pass.**
- **G2, published-patient benchmark (145):** top-1 at 15 questions 42.1 → 42.1, +0.0 [−6.2, +6.9]. **Pass.** Top-3 64.8 → 60.0, top-10 80.7 → 75.2.
- **G3, effort:** 35.7 vs the plain picker's 39.6, which is 90% (the limit was 75%). **Fail.** After the first five questions, the plain picker chooses costly questions, so most of the saving is lost.

**Decision: not adopted; defaults unchanged** (`cost_slack` 0.4, `cost_slack_questions` 0).
- **Revised reading of the 2026-12-17 investigation:** the `cost_slack` cost to multi-cause patients was −8.3 on seed 5 but only −4.2 (not significant) on seed 6. It is probably smaller than first estimated.

## Experiment 9 deviations (2026-12-17)
- **Added safety check (decided before it ran):** after B1 and B2 passed, the unit test for a two-cause fixture patient failed under the candidate. The single-cause GENEA now leads the true pair. B1 and B2 use single-cause patients only, so the multi-cause benchmark of 2026-12-11 is added: 300 dev patients, seed 5 (150 one cause, 75 two, 45 three, 30 hidden gene), 15 questions, `nextclue`, old vs new defaults, paired.
- **Rule:** the adoption stands unless either:
  - the exact set named after 15 questions, two- and three-cause patients pooled, is significantly worse (95% interval entirely below 0)
  - single-cause patients get a false second cause significantly more often

  If either happens, the defaults go back to off.

## Experiment 9 results (2026-12-17, dev)
Candidate: `pheno_temperature` 0.5 with `temper_asked` on (recorded symptoms and answers both at half weight).

- **B1, published-patient benchmark (145):**
  - top-1 at 15 questions 42.8 → 43.4, +0.7 [−7.6, +7.6]: **pass**
  - start 39.3 → 37.9; top-3 61.4 → 63.4; top-10 79.3 → 86.2
  - by the end, 17 patients won and 16 lost (Experiment 8's version: 14 won, 21 lost)
- **B2, DNA head-to-head after questions** (pooled 355, cohort answers): top-1 33.0 → 37.5, +4.5 [+0.3, +8.7]: **pass**.
  - First visit +6.2 and all recorded +5.1, carried over from Experiment 8.
  - Against LIRICAL: +11.0 / +12.4 / +10.7. LIRICAL's after-questions arm has the default run's answers, not this run's.
- **Adopted per the rule, then reverted by the added safety check.** Multi-cause benchmark, 300 dev patients, 15 questions, old → new defaults, paired:

| Patients | Measure | Old | New | Δ [95% CI] |
|---|---|---|---|---|
| 1 cause (150) | exact set | 87.3 | 84.0 | −3.3 [−8.7, +2.0] |
| 1 cause | true gene in top 5 | 96.7 | 100.0 | +3.3 [+0.7, +6.7] |
| 1 cause | false second cause | 0.7 | 0.0 | −0.7 [−2.0, +0.0] |
| 2 causes (75) | exact set | 36.0 | 12.0 | −24.0 [−34.7, −13.3] |
| 3 causes (45) | exact set | 2.2 | 0.0 | −2.2 [−6.7, +0.0] |
| **2 + 3 causes (120)** | **exact set** | **23.3** | **7.5** | **−15.8 [−23.3, −8.3]** |
| 2 + 3 causes | all true genes in top 5 | 55.0 | 51.7 | −3.3 [−12.5, +5.8] |
| hidden gene (30) | exact set | 30.0 | 13.3 | −16.7 [−33.3, +0.0] |

**Decision: defaults stay off.** The multi-cause exact set is significantly worse. With half-weight symptoms, the symptoms only a second cause explains no longer outweigh the prior against two causes, so the model names one gene.
- **Side finding:** under current defaults, the two-cause exact set is 36.0%, against 62.7% in the 2026-12-11 run (`results/multi_300b.csv`). Explained the same day (exploratory, README section "Why multi-cause accuracy fell after 2026-12-11"): `cost_slack` 0.4 accounts for −8.3, and `freq_shrink` making the simulated patients vaguer for −7.5.

## Experiment 8 deviations (2026-12-16)
- **Scoring script written after the pre-registration:** `scripts/exp8_score.py`. It reads the probe files and ranks and computes the pre-registered measures; no rule changed.
- **Base reruns:** `probe8_base.json` on both sets was rerun with the new code. It reproduces Experiment 6's defaults exactly (30.5 / 32.0 and 30.3 / 29.0).
- **Correction to Experiment 7's write-up:** the answer counts quoted there (4.8 yes / 9.6 no / 0.6 unknown) came from the symptoms-only export run, not the DNA question run. In the DNA run the 15 answers average 1.8 yes, 4.7 no and 8.6 unknown, and 105 of 311 patients get no answer.

## Experiment 8 results (2026-12-16, dev)
**Part A: robustness to stray symptoms.**

A1 screen, Experiment 5's 200 patients, top-1. "Robustness" is the mean of the two "+1 stray" arms.

| Candidate | First visit | All recorded | FV +1 stray | AR +1 stray | Robustness Δ [95% CI] |
|---|---|---|---|---|---|
| defaults | 30.5 | 32.0 | 25.0 | 31.0 | – |
| `pheno_temperature` 0.5 | 36.0 | 36.5 | 30.0 | 36.0 | **+5.0 [+2.2, +7.8]** |
| `pheno_temperature` 0.75 | 31.5 | 34.5 | 26.0 | 33.0 | +1.5 [+0.2, +3.0] |
| `yes_lr_cap` 1.5 | 34.0 | 30.0 | 23.0 | 23.0 | −5.0 [−9.0, −1.2] |
| `yes_lr_cap` 2.0 | 32.5 | 30.5 | 21.5 | 28.0 | −3.2 [−6.5, −0.2] |
| recorded false positive 0.10 | 34.0 | 31.5 | 28.0 | 30.0 | +1.0 [−1.0, +3.0] |

`pheno_temperature` 0.5 advanced (+5.0, no clean arm worse).
- **A2, 155 new patients:** robustness +4.8 [+2.3, +7.7]; first visit 30.3 → 37.4 (+7.1 [+3.2, +11.6]); all recorded 29.0 → 34.8 (+5.8 [+1.9, +10.3]). **Pass.**
- **A3, published-patient benchmark (145):** top-1 at 15 questions 42.8 → 37.9, **−4.8 [−13.1, +2.1]**. The point change is below −2.0, so it **fails**. At the start (no questions) the change is −1.4, with 4 patients won and 6 lost. By the end, 14 are won and 21 lost. The loss comes mostly during the questions, where answers keep full weight while recorded symptoms count half.
- **Decision: not adopted.** `pheno_temperature` stays 1.
- **Note:** the per-stray loss isn't smaller with the candidate. Pooled 355 first visit: defaults 30.4 → 24.8 with one stray (−5.6), candidate 36.6 → 29.9 (−6.7). The gain is a higher overall level, not robustness as such.

**Part B: questions answered from the patient's own record** (pooled 355, top-1).
- **Answers:** 0.38 yes, 0.24 no and 14.38 unknown of 15 per patient; 217 of 355 patients get no answer at all. The model's questions are almost never about something the paper recorded.
- **Primary:** Twenty Genes after 15 record-answered questions vs its first visit: 30.4 vs 30.4, **+0.0 [−2.0, +2.0]**. "Questions help with record answers" is **not shown**, and with so few answers the test has little power.
- LIRICAL given the same answers: 25.6 → 24.5 (−1.1 [−3.4, +0.8]). Twenty Genes vs LIRICAL after the same answers: +5.9 [+1.7, +10.4]; top-10 74.1 vs 54.1.
- **With `pheno_temperature` 0.5:** first visit 36.6 → 34.6 after record questions (−2.0 [−4.5, +0.3]), with 0.93 answers per patient.
- **Upper bound from the real record:** giving Twenty Genes every recorded finding (all recorded, about 10.6 symptoms) instead of 3 changes top-1 from 30.4 to 30.7 with defaults, and from 36.6 to 35.8 with the candidate. More real symptoms don't raise top-1 in this setup.

## Experiment 7 deviations (2026-12-16)
- **Secondary script fix:** `anomaly_probe.py`, which wasn't in the frozen list, crashed on a test patient whose gene has no disease unit. It now treats such a gene as explaining no symptoms (a one-line guard), and only the probe was rerun. Neither tool's ranking code changed.
- **Operational:** exporting the 311 patients took about 17 hours (vs about 30 minutes for 155 dev patients), most likely because memory was short. LIRICAL used 2 threads and a 3 GB heap. Results don't depend on either.
- 311 patients, 310 papers removed (two patients share a paper). Every patient has a variant in the causal gene. 502 of 155,353 variants are in genes LIRICAL doesn't know.

## Experiment 7 results (2026-12-16, TEST split, run once)
311 patients, one per test gene. 236 have a gene LIRICAL can link to a disease; the other 75 count as LIRICAL misses, as pre-registered. Top-1 by gene, ties against the truth, Δ = Twenty Genes − LIRICAL [95% paired bootstrap].

| Arm | Twenty Genes | LIRICAL | Δ top-1 | TG top-10 | LIRICAL top-10 |
|---|---|---|---|---|---|
| A1 first visit + VCF | 30.2 | 24.8 | **+5.5 [+0.6, +10.3]** | 70.1 | 47.6 |
| A2 all recorded + VCF | 27.7 | 21.5 | **+6.1 [+1.9, +10.0]** | 68.8 | 45.7 |
| A3 after 15 questions, same answers | 28.0 | 24.1 | +3.9 [+0.0, +8.0] | 67.2 | 43.7 |
| A4 TG after questions vs LIRICAL all recorded | 28.0 | 21.5 | +6.4 [+1.6, +11.3] | 67.2 | 45.7 |

**Verdict: "Twenty Genes beats LIRICAL with DNA on held-out genes"** (both primary intervals above 0).

Secondary:
- **Genes both tools can rank (n = 236):** A1 +7.2 [+0.8, +13.6], A2 +8.1 [+3.0, +13.1], A3 +5.1 [−0.4, +10.6].
- **Full mechanics** (matched patients + gene evidence):
  - vs LIRICAL: A1 +6.4 [+1.6, +11.3], A2 +9.0 [+4.8, +13.2], A3 +6.1 [+1.9, +10.6]
  - vs defaults: +1.0 [−0.3, +2.3], +2.9 [+1.3, +4.8], +2.3 [−1.3, +5.8]
- **Questions:** on the test split, 15 questions don't raise Twenty Genes' top-1 (30.2 at the first visit → 28.0). On dev they added +2.6.
- **Stray findings (defaults):**
  - first visit 30.2 → 23.5 (+1) → 17.0 (+2)
  - all recorded 27.7 → 23.8 → 21.2
  - the true disease leaves 1.1 of 3 first-visit symptoms unexplained (58% of patients have at least one)
- **Dev vs test:** top-1 margins are close (dev, pooled 355: +4.8 / +7.3; test: +5.5 / +6.1), so there's no sign the dev results were overfitted.

## Experiment 6 deviations (2026-12-16)
- **Extra secondary arm:** Twenty Genes with full mechanics *and* the Part A candidate (`tg_full_bw05`), run because the candidate had advanced. Reported, not decisive.
- **Extra analysis after the runs (not pre-registered):** removing a patient's paper shrinks the true disease's annotation list, and a penalty on broad diseases rewards exactly that. Measured on the 355 head-to-head patients: the true disease's breadth drops to a median 0.6× of its full value in 73% of patients (from about 2× the median disease to below the median). The screen and A3 were rerun with each disease's breadth taken from the full annotations (`anomaly_probe.py --full-breadth`). Every other part of the model still uses the leak-free annotations. The patient's own paper then counts toward the true disease's breadth, which makes this check slightly conservative.
- **Report subset fix:** with several runs pooled, `dna_h2h.py report` had built the "genes both tools can rank" subset from the union of LIRICAL's gene lists, which widened it to 344. It now builds the subset per run: 160 + 119 = 279. The all-patient numbers are unaffected.
- **Operational:** all runs used 2 workers; LIRICAL used 2 threads and a 3 GB heap. The published-patient baseline (`x6_base.csv`) is byte-identical to the earlier `cv_base.csv`.

## Experiment 6 results (2026-12-16)
**Part A: fixes for symptoms the true disease doesn't explain.**

A1 screen, Experiment 5's 200 patients, top-1:

| Candidate | First visit | All recorded | Mean gain |
|---|---|---|---|
| defaults | 30.5 | 32.0 | – |
| `breadth_weight` 0.25 | 35.0 | 35.5 | +4.0 |
| `breadth_weight` 0.5 | **44.5** | **37.5** | **+9.75** |
| `breadth_weight` 1.0 | 27.0 | 20.5 | −7.5 |
| `yes_lr_cap` 1.5 | 34.0 | 30.0 | +0.75 |
| `yes_lr_cap` 2.5 | 31.5 | 33.0 | +1.0 |
| recorded false positive 0.05 | 30.0 | 32.0 | −0.25 |
| recorded false positive 0.10 | 34.0 | 31.5 | +1.5 |

`breadth_weight` 0.5 advanced.
- **A2, published-patient benchmark (145):** top-1 at 15 questions 42.8 → 39.3, **−3.4 [−11.0, +4.1]**; at the start 39.3 → 35.9. The interval includes 0, but the point change is below the −2.0 line. **Fail.**
- **A3, 155 new patients:** first visit 30.3 → 41.3, +11.0 [+5.2, +16.8]; all recorded 29.0 → 38.1, +9.0 [+2.6, +16.1]. **Pass.**
- **Decision: not adopted** (A2 failed). `breadth_weight` and `yes_lr_cap` stay off.
- **The A1/A3 gain is an evaluation artifact.** With breadth from the full annotations, `breadth_weight` 0.5 gives:

| Set | First visit, defaults → candidate | All recorded, defaults → candidate |
|---|---|---|
| 200 | 30.5 → 28.0 | 32.0 → 27.5 |
| 155 | 30.3 → 31.0 | 29.0 → 31.0 |
| pooled 355 | 30.4 → 29.3 | 30.7 → 29.0 |

The penalty was finding "the disease whose paper was just removed". In use, that disease's existing papers are all present, so the signal doesn't exist. The A2 failure agrees: those patients' true diseases are broad (median breadth 2.97×), and the candidate lost mostly on broad ones at the start (median 4.6× among losses, 1.9× among gains).

**Part B: firmer DNA head-to-head** (Twenty Genes defaults vs LIRICAL, top-1 by gene, ties against the truth, Δ [95% paired bootstrap]).

| Arm | 355 pooled: TG | LIRICAL | Δ | 155 new alone: Δ |
|---|---|---|---|---|
| A1 first visit + VCF | 30.4 | 25.6 | **+4.8 [+0.8, +8.7]** | +4.5 [−1.3, +10.3] |
| A2 all recorded + VCF | 30.7 | 23.4 | **+7.3 [+3.4, +11.3]** | +6.5 [+0.6, +12.3] |
| A3 after 15 questions, same answers | 33.0 | 26.8 | +6.2 [+2.3, +10.1] | +2.6 [−2.6, +7.7] |
| A4 TG after questions vs LIRICAL all recorded | 33.0 | 23.4 | +9.6 [+4.8, +14.4] | +7.7 [+1.3, +14.8] |

**Verdict: "Twenty Genes beats LIRICAL with DNA"** (pre-registered rule: both A1 and A2 intervals above 0 on the pooled 355). Top-10 pooled: 73.0 vs 54.4 (A1), 74.6 vs 49.3 (A2). On the 279 patients whose gene both tools can rank: A1 +6.1 [+1.1, +11.1], A2 +9.3 [+3.9, +14.7].

Secondary:
- **Full mechanics** (matched patients from half L of the papers + gene evidence; answers from half A), pooled 355 vs LIRICAL: A1 +5.9 [+2.3, +9.9], A2 +10.1 [+5.9, +14.1], A3 +6.2 [+1.7, +10.7]. Against Twenty Genes defaults: A1 +1.1 [+0.3, +2.3], A2 +2.8 [+1.1, +4.5], A3 +0.0 [−3.4, +3.4].
- **With the candidate** (`tg_bw05`, `tg_full_bw05`): pooled +17.5 / +14.4 and +18.6 / +20.6 vs LIRICAL (A1 / A2). These numbers carry the artifact above and are **not** evidence of a real gain.
- **Robustness to stray findings** (defaults, pooled 355, top-1): first visit 30.4 → 24.8 (+1) → 19.7 (+2); all recorded 30.7 → 29.0 → 27.0. One stray symptom still costs about 6 points at the first visit. The problem the probe found is real and unsolved.

## Experiment 5 deviations (2026-12-15)
- **Sensitivity run (flat REVEL) covers A1, A2 and A4 only.** A3 (LIRICAL given Twenty Genes' answers) was skipped there to save about 20 minutes of LIRICAL time; A4 needs no extra LIRICAL run. The main run has all four arms.
- **Operational:** LIRICAL ran with 2 threads and a 3 GB heap because of limited memory. Results don't depend on it.
- No patient was left out: all 200 have a variant in the causal gene. 315 of 99,914 variants (0.3%) are in genes LIRICAL doesn't know and are dropped on its side only.

## Experiment 5 results (2026-12-15)
200 patients; 160 have a true gene that LIRICAL can link to a disease (the other 40 count as LIRICAL misses, as pre-registered). Top-1 by gene, ties against the truth; Δ = Twenty Genes − LIRICAL [95% paired bootstrap].

| Arm | Twenty Genes | LIRICAL | Δ top-1 | TG top-10 | LIRICAL top-10 |
|---|---|---|---|---|---|
| A1 first visit + VCF | 30.5 | 25.5 | +5.0 [−0.5, +10.5] | 72.0 | 57.0 |
| A2 all recorded + VCF | 32.0 | 24.0 | **+8.0 [+2.5, +13.5]** | 73.5 | 50.5 |
| A3 after 15 questions, same answers to both | 35.0 | 26.0 | **+9.0 [+3.0, +15.0]** | 72.5 | 52.0 |
| A4 TG after questions vs LIRICAL all recorded | 35.0 | 24.0 | **+11.0 [+4.0, +18.0]** | 72.5 | 50.5 |

**Verdict: mixed.** A2 is above 0 but A1's interval includes 0, so the pre-registered claim "Twenty Genes beats LIRICAL with DNA" is **not** made. LIRICAL is not ahead in any arm.

Secondary:
- **Genes both tools can rank (n = 160):** A1 +6.2 [−0.6, +13.1], A2 +10.0 [+3.1, +17.5], A3 +11.2 [+3.8, +18.1], A4 +13.8 [+5.6, +22.5]. Same pattern.
- **Flat REVEL (true missense no better than decoys):** A1 24.5 vs 20.0, +4.5 [−1.0, +10.0]; A2 29.5 vs 21.5, +8.0 [+2.5, +13.5]; A4 29.0 vs 21.5, +7.5 [+1.0, +13.5]. Same pattern, both tools lower.
- Twenty Genes is also ahead at top-3 and top-10 in every arm (top-10 by +15 to +23 points).

## Experiment 4 deviations (2026-12-15)
- **Operational:** the Part B confirmation was queued behind Part A but its queue script never started; it was run by hand after Part A, with the same command and settings.
- **Operational:** the project was renamed (package `nextclue/` → `twentygenes/`) while Part A's last scenario was running. The code didn't change. The E3 baseline is row-for-row identical to Experiment 3's baseline (2,320 rows), which confirms the code and draws are unchanged.
- `--workers 2`, as before.

## Experiment 4 results (2026-12-15)
**Part A** (145 patients, top-1 at 15 q, gain vs the same scenario's baseline [95% CI]):

| Scenario | Baseline | fixed | auto | gene |
|---|---|---|---|---|
| E1 gnomAD exome | 40.7 | +13.1 [+4.8, +21.4] | +18.6 [+11.0, +26.2] | +17.9 [+10.3, +26.2] |
| E2 + type-aware scores | 41.4 | +9.0 [+1.4, +17.2] | +13.1 [+5.5, +21.4] | +9.0 [+0.7, +17.9] |
| E3 20% LoF decoys | 42.8 | +3.4 [−4.8, +11.1] | +1.4 [−6.9, +9.7] | −0.7 [−9.7, +8.3] |

**No background mode is robust** (none clears E3). The best worst case is fixed (+3.4). Variant type stays off.

**Part B:** screen (60 patients, baseline 53.3%): only `answer_false_negative` 0.08 kept (+5.0). The other 17 values ranged from −11.7 to +1.7, all below the +3.3 keep line. Confirmation (145 patients, baseline 42.8%): 42.8%, **+0.0 [−6.2, +6.2]: FAIL**. No defaults change.

## Experiment 3 deviations (2026-12-14)
- **Added to the screen after it began:** `matchmaker_known` 0.5 / 1.0 and `organ_known` 1.0 (known diseases borrowing from matched patients and mouse/tissue organs), as extra indicators. Same screen rules; none advanced.
- **Added after stage 2 began:** a sensitivity run of variant type with a 20% loss-of-function background (`variant_class_bg` 0.20,0.70,0.10), to check the caveat above. Not a pass line.
- **Operational:** `--workers 2`. Seeds fix every patient, so results don't depend on it.

## Experiment 3 results (2026-12-14)
- **Stage 1** (60 patients, baseline 53.3% top-1 at 15 q): only variant type w 1 advanced (+3.3). Gene pooling (−5 to −11.7), group pooling (−5, −11.7), per-gene question scoring (−3.3), demographics (−6.7), matched patients for known diseases (−5, 0), organ data for known diseases (−11.7) and disease text (+1.7) didn't.
- **Stage 2** (145 patients, baseline 42.8%): variant type w 1 **passes**, 55.9% (+13.1 [+4.8, +21.4]). With disease text: 53.8% (+11.0 [+3.4, +19.3]). Subtype accuracy 69.1% → 72.1% (n=68).
- **Sensitivity (not pre-registered):** with a 20% loss-of-function decoy background the gain is −0.7 [−8.3, +6.9]. As stated in advance, the gene-level gain depends on the decoy assumption; it is an upper bound. The default stays off until a real-exome test.
