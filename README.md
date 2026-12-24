# Twenty Genes

Twenty Genes helps find the gene behind a rare disease. It takes a patient's candidate genes from sequencing, their symptoms and their age. Then it asks the next most useful question, one at a time, until one explanation is clear. That explanation can be one gene, two or three genes, a disease nobody has described yet, or "unsolved".

> **Research prototype.** This is not a medical device and must not be used for decisions about real patients.

## Results at a glance

**Head-to-head with LIRICAL, with DNA, on held-out genes** (test split, run once, pre-registered as Experiment 7). The patients are 311 published patients, one per test gene. The exomes are simulated: each patient's real variants plus 500 gnomAD-weighted decoys. Each patient's own paper is removed from both tools' disease annotations. Top-1 means the true gene is ranked first:

| Symptoms given, plus the VCF | Twenty Genes | LIRICAL 2.4.2 | Difference [95% CI] |
|---|---|---|---|
| First visit (3 symptoms) | 30.2% | 24.8% | +5.5 [+0.6, +10.3] |
| Every recorded symptom | 27.7% | 21.5% | +6.1 [+1.9, +10.0] |
| After 15 questions (same answers to both) | 28.0% | 24.1% | +3.9 [+0.0, +8.0] |

Top-10 is about 70% for Twenty Genes and 46–48% for LIRICAL. On 355 dev patients the margins were similar (+4.8 and +7.3).

**With real exomes** (Experiment 20, the 355 dev patients' own variants placed in 1000 Genomes exomes): Twenty Genes ranks the true gene first in 28.7% at the first visit and 30.1% with every recorded symptom, LIRICAL's better setting in 18.6% and 17.5%. Neither tool had REVEL scores, which LIRICAL normally uses.

**What the experiments found.** Details for each are in [PREREGISTRATION.md](PREREGISTRATION.md).
- **Symptoms-only benchmarks are inflated by a leak.** HPO's disease annotations cite the patient's own paper in 76% of cases. With that paper removed, symptoms-only top-1 falls from 37–57% to 3–6%, for every tool. All results here are leak-free unless marked otherwise.
- **The DNA is the biggest input.** Candidate genes raise top-1 about tenfold. With symptoms alone, LIRICAL is ahead (8.7% vs 5.0%). With DNA, Twenty Genes is ahead.
- **Questions don't yet add top-1** once the DNA is in. Answers simulated from other published patients are too noisy, and a patient's own record answers almost none of the questions (0.6 of 15). Part of this came from the test: simulated patients said "yes" far too often when few published patients share their disease. With more realistic answers, questions raised top-1 from 46% to 59% on 253 dev patients (exploratory, after Experiment 27). Testing the question loop properly needs patients who were actually asked.
- **Frequency shrinkage** (`freq_shrink`) stopped the questions from hurting: top-3 after 15 questions improved by +9.0 [+0.7, +17.2]. Many HPO frequencies are counts from single case reports, such as "1/1", and the model was treating them as obligatory features.
- **When Twenty Genes is confident (≥ 90%), the genes it names are right 99% of the time** (222 of 224 simulated patients with one, two or three causes). These simulated answers are optimistic. Patients with two or three diseases often stop before the last cause is named.
- **Tested and not adopted:**
  - disease subtype pooling
  - variant-type priors (they depend on the decoy model)
  - Orphanet signs and a prevalence prior
  - a symptom-similarity blend
  - down-weighting symptom evidence (it helps single-cause patients but hides second causes)
  - asking cheap questions only at first
  - softer evidence against rival causes

  Each is kept as an option that is off by default.

## Setup

```powershell
git clone https://github.com/rishavnandi797/TwentyGenes.git
cd TwentyGenes
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
py tests/test_twentygenes.py
```
The tests build a tiny made-up dataset and should end with `ALL TESTS PASSED`.

**Data.** None is included, except counts of how often 256 public 1000 Genomes participants carry suspicious variants in each gene (`twentygenes/gene_rates.json`). One command downloads it from the original sources into `data/` and builds everything:
```powershell
py scripts/setup_all.py            # everything: about 400 MB to download, a few minutes to build
py scripts/setup_all.py --core     # only what the benchmarks need: HPO, Phenopacket Store, gene evidence
```
It runs the individual `download_*.py` and `build_*.py` scripts in order. Running it again skips files already downloaded. The website works with `--core` too, with fewer features: no VCF annotation and no disease descriptions. Note the HPO release in your results: it appears in the `#version` lines of the downloaded files.

**Download without git.** Each [release](https://github.com/rishavnandi797/TwentyGenes/releases) has the whole project as a zip. Unzip it, then run the same commands from `py -m venv .venv` on.

## Use it

**Website.** Run `py web/server.py` and open http://localhost:8000.
- **Enter a patient:**
  - search symptoms by name or HP id
  - set age, sex, ancestry and consanguinity
  - upload a GRCh38 VCF or paste candidate genes (`GENE score zygosity`), or both
- **Ranking an uploaded VCF:** genes in which healthy people often carry similar variants rank lower. The rates (`twentygenes/gene_rates.json`) come from 256 people in the 1000 Genomes Project. An answer of "no" also counts for less there than when choosing the questions, because symptoms are often missed.
- **Parents' DNA (optional):** add the parents' VCFs, or name their samples in a family VCF. Variants that neither parent has count for more, and single copies shared with a healthy parent count for less. In a pre-registered test on made-up families (253 published patients) the true gene came first after questions in 68% instead of 50%. It has not been tested on real families, and it can push down a cause inherited from a healthy parent.
- **Try a published patient:** this runs leak-free, with the real gene hidden among decoys.
- **Answering:** questions are answered Yes / No / Don't know.
- **Side panel:** it shows the leading explanations, the gene ranking, the symptoms each cause explains, and the exact variants behind each gene (ClinVar, frequency, consequence and plain-English evidence).
- **Disease panel:** clicking a disease shows its MONDO definition, typical features, a general care guide, and live ClinicalTrials.gov studies.
- **Example:** a synthetic example VCF with two planted causes is linked on the page.

**Command line:**
```powershell
py scripts/demo.py --case "data/phenopackets/<folder>/<file>.json"
py scripts/demo.py --terms HP:0001250,HP:0001263 --age 2 --genes my_candidates.tsv
```

**Privacy and scope.**
- The VCF is read on the machine running the server and never leaves it. Only the disease name and gene symbol go to ClinicalTrials.gov. Full details: [Privacy policy](PRIVACY.md).
- Twenty Genes stops at a molecular diagnosis and pointers to care. The care guide is general and educational. It does not recommend specific drugs or doses, and it does not design gene edits.

## How it works

1. **Hypotheses.** Each candidate gene brings its diseases from HPO's `genes_to_disease.txt`. The model keeps a probability over:
   - "unsolved"
   - one disease
   - two diseases (a 10% prior)
   - three diseases (5%)
   - "a new disease in this gene". For a gene that already has known diseases, the website says "a new or atypical form of a known disease": the model can't tell a disease of the gene not described yet from a broader form of a listed one (Experiment 17 in `PREREGISTRATION.md`).
2. **Prior from DNA.** The variant score is multiplied by inheritance fit: a single heterozygous hit in a recessive gene is down-weighted 50×. It is then divided by the number of diseases linked to the gene. A gene's new-disease prior uses gnomAD constraint.
3. **Symptom likelihood.**
   - HPO frequencies are shrunk toward 0.6 and carried up the ontology. A broader annotated term gives partial credit.
   - Multiple causes combine as a noisy-OR, with a per-symptom background rate, so common findings like developmental delay count as weak evidence.
   - Answers are noisy: 15% false "no" and 2% false "yes".
4. **Age.** A "no" is weighted by the chance the feature would have started by the patient's age, so a missing late-onset feature in a toddler barely counts. Medical history gives the onset age and past problems.
5. **Next question.** Among symptoms where the leading explanations disagree, it picks the one with the highest expected information gain, discounted by the chance of a "don't know". By default it asks the cheapest question within 40% of the best gain (`cost_slack`). That halves the effort, at a small cost for patients with two or three causes. Once confident, the benchmark's question loop also asks up to four open questions ("anything else?", `open_questions`), each revealing one more finding from the patient's record. On fresh dev patients this raised the exact two-cause diagnosis from 24% to 39%, with single-cause accuracy unchanged (Experiment 14 in `PREREGISTRATION.md`). The website asks the same "Anything else?" step before it stops. The open questions are also asked when no gene has reached 50% after five questions (`open_when_unnamed`).
6. **Confidence** is measured on the set of genes, because the gene is what a lab confirms. It stops at 90%, and a fitted table estimates how many more questions are likely needed.
7. **New diseases.** The profile of a "new disease in this gene" comes from matched patients with variants in the same gene, as GeneMatcher would provide, plus mouse knockout and tissue data. A matched patient with only a close parent of a symptom counts for 0.8 per ontology step (`matchmaker_beta`). Together with asking "anything else?" while no gene is named, this raised the exact diagnosis of fresh dev patients whose gene's diseases were hidden from 36% to 57% (Experiment 16 in `PREREGISTRATION.md`). Single-cause accuracy did not fall. The cost: more "new disease" labels on patients whose disease is known.

Every tunable number is in [`twentygenes/config.py`](twentygenes/config.py), with notes on what was tried.

| Module | Role |
|---|---|
| `ontology.py`, `knowledge.py`, `phenopackets_io.py` | HPO, disease × symptom matrices, patient records |
| `model.py` | The belief over 0–3 causes, confidence, explanations |
| `questions.py`, `costs.py`, `pacing.py` | Question choice, question cost, recommended number of questions |
| `variants.py`, `genotype.py` | VCF reading, ClinVar, ancestry-aware frequency, variant scores, gene calls |
| `family.py` | Parents' DNA: where each variant came from and what that says |
| `simulate.py`, `runner.py`, `leakfree.py` | Simulated patients and the leak-free benchmark machinery |
| `diseaseinfo.py` | Disease descriptions, care guide, ClinicalTrials.gov |
| `evidence.py`, `orphanet.py`, `pooling.py`, `indicators.py`, `rarity.py`, `textmine.py` | Gene evidence, plus optional knowledge sources (off by default) |

## Benchmarks

The cases are split **by gene** into `dev` and `test`. Tuning uses only `dev`. The test split was used once, for Experiment 7.

```powershell
# simulated patients with 1-3 causes or a hidden gene (quick, but its answers come from the same annotations: optimistic)
py scripts/run_benchmark.py --n 300 --dual 0.25 --triple 0.15 --holdout 0.1 --split dev --max-q 15 --workers 2 --out results/multi.csv
# add --expansion 0.3 for extra patients whose own disease entry is hidden while the gene keeps its others
py scripts/summarize.py results/multi.csv
py scripts/multi_score.py results/a.csv results/b.csv           # paired comparison of two runs

# leak-free published-patient benchmark (own paper removed; answers and matched patients from separate papers)
py scripts/leakfree_benchmark.py questions --seed 21 --strategies twentygenes --max-q 15 --onset-leakfree --matchmaker split --answer-prior half --set use_history=true --out results/bench.csv
py scripts/question_metrics.py results/bench.csv

# head-to-head with LIRICAL, with DNA (needs Java 21 and LIRICAL 2.4.2 in tools/)
py scripts/dna_h2h.py build       --run compare/dna_leakfree
py scripts/dna_h2h.py twentygenes --run compare/dna_leakfree --answer-prior half
py scripts/dna_h2h.py lirical     --run compare/dna_leakfree
py scripts/dna_h2h.py report      --run compare/dna_leakfree
```
- `--set name=value` tries any config value without editing code.
- `--workers N` sets how many patients run in parallel. Results don't depend on it.
- `--answer-prior` sets how `leakfree_benchmark.py` and `dna_h2h.py` simulate answers when few published patients inform them. The default is more realistic; `half` reproduces results up to Experiment 27. Don't compare results after questions across the two.
- Strategies such as `random`, `pheno_only`, `no_age`, `no_pairs` and `static` switch off one part of the model for comparison.
- **LIRICAL is not part of this repository.** `scripts/lirical/` holds small Java drivers that call it, so it loads its data once, and one that annotates variants with its transcript files. Exomiser can be compared the same way (`scripts/compare_run.py`), for symptoms only.

## Limitations

- **Simulated exomes and published patients.** The DNA comparisons use real causal variants with synthetic decoys. LIRICAL runs without its own Exomiser variant annotation. The patients are published case reports, mostly single-cause.
- **Simulated answers.** No dataset records real answers to Twenty Genes' questions, so the question loop's real value is untested.
- **Two- and three-cause patients are merged published patients,** not a real cohort.
- **Accuracy is still low in absolute terms.** Both tools rank the right gene first for under a third of patients.
- **No ancestry benchmark.** Phenopacket Store has no structured ancestry, so accuracy can't be split by ancestry group.
- **Variants not covered:** structural variants, CNVs and repeats, SpliceAI, and GRCh37.

## License and data

The code is under the MIT license ([LICENSE](LICENSE)). The data is not included, except the per-gene counts in `twentygenes/gene_rates.json`, which come from 1000 Genomes Project exomes (Zenodo 22967674, CC0). The download scripts fetch the rest from its sources, each under its own terms: HPO, Phenopacket Store, ClinVar, gnomAD, MONDO, Orphanet (CC BY 4.0) and others. LIRICAL and Exomiser are separate programs under their own licenses.
