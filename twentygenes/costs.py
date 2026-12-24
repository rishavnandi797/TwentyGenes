"""How much it costs to answer a question about a symptom, and who can be asked about it.

Rough relative costs, by what it takes to find out:
  1   ask or look   history, or a bedside exam (face, limbs, skin, growth, behaviour)
  3   basic test    routine blood/urine labs, ECG, eye exam with a lamp, hearing test
  10  specialist    imaging (MRI, X-ray, echo, ultrasound), EEG, EMG/nerve conduction,
                    enzyme assays, specialist eye tests (ERG, retina)
  30  invasive      biopsy, histology, electron microscopy

The tiers come from the term's place in HPO plus words in its name. They are a heuristic
(a geneticist would reclassify some terms), not a price list. See twentygenes/questions.py for how
the question picker trades information against cost.

`allowed(term, age, sex)` drops questions that make no sense for the patient: sex-specific
anatomy of the other sex, and features that can't be judged yet at the patient's age
(puberty in a toddler, intellectual disability in an infant).
"""
from __future__ import annotations

import re

TIERS = {1: "ask or look", 3: "basic test", 10: "specialist test or imaging", 30: "biopsy"}

# HPO branches (the term or an ancestor) -> cost, checked from most to least specific
BRANCH_COST = [
    ("HP:0025354", 10),   # Abnormal cellular phenotype
    ("HP:0012443", 10),   # Abnormal brain morphology (MRI)
    ("HP:0001627", 10),   # Abnormal heart morphology (echo)
    ("HP:0011675", 3),    # Arrhythmia (ECG)
    ("HP:0001871", 3),    # Abnormality of blood and blood-forming tissues (blood count)
    ("HP:0001939", 3),    # Abnormality of metabolism/homeostasis (labs)
    ("HP:0003110", 3),    # Abnormality of urine homeostasis (urine test)
    ("HP:0000077", 10),   # Abnormality of the kidney (ultrasound; function words -> labs below)
]

# words in the name -> cost (first match wins; checked before the branches)
WORDS = [
    (30, r"biops|histolog|electron microscop|on muscle|muscle fib|fiber type|fibre|ragged|"
         r"inclusion bod|vacuol|deposits? in|ultrastruct|in tissue"),
    (10, r"tumou?r|carcinoma|neoplas|lymphoma|sarcoma|blastoma|adenoma|synostosis|diastasis|"
         r"empyema|effusion|pneumothorax|fistula"),
    (10, r"\bmri\b|magnetic resonance|white matter|cerebral cortex|cortical|cerebell|corpus callosum|"
         r"ventricul|hippocamp|basal ganglia|brainstem|pontine|myelinat|leukodystroph|"
         r"radiograph|x-ray|metaphys|epiphys|diaphys|ossific|vertebra|bone age|osteopeni|bone mineral|"
         r"cortical thick|sclerosis of|cyst|echocardi|valv|septal defect|ventricular|atrial|aort|"
         r"ultrasound|nephrocalcin|renal (?:cyst|hypoplas|agenes|dysplas)|"
         r"\beeg\b|electroencephal|hypsarrhythm|spike|discharge|\bemg\b|electromyograph|nerve conduction|"
         r"denervation|evoked potential|electroretinogra|\berg\b|retin|macula|fundus|optic (?:atrophy|disc|nerve)|"
         r"choroid|enzyme|\bactivity\b|deficiency of|mitochondrial"),
    (3, r"circulating|concentration|serum|plasma|urine|urinary|\blevel|acidosis|alkalosis|emia\b|uria\b|"
        r"creatine kinase|hormone|thyroid|cholesterol|anemia|anaemia|thrombocyt|neutropeni|leukopeni|"
        r"lymphopeni|immunoglobulin|antibod|ecg|electrocardiogra|qt interval|"
        r"hearing|deafness|audio|cataract|corneal|lens|glaucoma|visual acuity|myopia|hyperopia|astigmat|"
        r"proteinuria|hematuria|renal insufficiency|kidney failure|liver enzyme|transaminase"),
]

# overrides: things the family can tell you even though they sit in a lab-heavy branch
ASK_WORDS = r"bleeding|bruis|petechia|recurrent|infection|fever|vomit|diarrh|constipat|feeding|" \
            r"failure to thrive|seizure|pain|fatigue|weakness|dehydrat|lethargy|jaundice|" \
            r"intolerance|sweat|odor|odour"

_cache: dict = {}


def cost(term: str, onto) -> int:
    """Relative cost of finding out whether the patient has `term` (1, 3, 10 or 30)."""
    if term in _cache:
        return _cache[term]
    name = onto.name(term).lower() if term in onto else ""
    anc = onto.ancestors(term) if term in onto else frozenset()
    c = None
    if re.search(ASK_WORDS, name) and not re.search(WORDS[0][1], name):
        c = 1
    elif "HP:0011675" in anc:     # arrhythmia: an ECG, whatever the name says ("atrial", "ventricular")
        c = 3
    if c is None:
        for v, pat in WORDS:
            if re.search(pat, name):
                c = v
                break
    if c is None:
        c = next((v for t, v in BRANCH_COST if t in anc), 1)
    _cache[term] = c
    return c


# ---------------------------------------------------------------- demographics
MALE_ONLY = ("HP:0010461",)     # Abnormality of the male genitalia
FEMALE_ONLY = ("HP:0010460",)   # Abnormality of the female genitalia
MALE_WORDS = r"testi|scrot|penis|penile|cryptorchid|hypospadia|micropenis|spermat|azoosperm|prostat|" \
             r"erectile|\bmale\b"
FEMALE_WORDS = r"uter|ovar|vagin|vulv|menstru|menarche|amenorrh|menorrhag|clitor|labia|\bfemale\b|" \
               r"oligomenorrh|polycystic ovar"
# features that can't be judged before this age (years)
MIN_AGE = [
    (r"menopaus", 35.0),
    (r"erectile|infertil|azoosperm|oligosperm", 15.0),
    (r"puberty|pubertal|menarche|menstru|amenorrh|gynecomast|hypogonad", 9.0),
    (r"learning disab|dyslexi|dyscalcul|attention deficit|adhd", 5.0),
    (r"intellectual disab|mental retard", 2.0),
    (r"dementia|cognitive decline", 3.0),
]


def allowed(term: str, onto, age=None, sex=None) -> bool:
    """Can this patient sensibly be asked about `term`?"""
    name = onto.name(term).lower() if term in onto else ""
    anc = onto.ancestors(term) if term in onto else frozenset()
    if sex == "FEMALE" and (any(t in anc for t in MALE_ONLY) or re.search(MALE_WORDS, name)):
        return False
    if sex == "MALE" and (any(t in anc for t in FEMALE_ONLY) or re.search(FEMALE_WORDS, name)):
        return False
    if age is not None:
        for pat, lo in MIN_AGE:
            if age < lo and re.search(pat, name):
                return False
    return True


def phrase(term: str, onto, age=None) -> str:
    """The question as it would be put to the patient or a parent."""
    name = onto.name(term) if term in onto else term
    who = "Has your child" if age is not None and age < 16 else "Have you"
    how = {1: "{who} had", 3: "Does a basic test show", 10: "Does a specialist test or scan show",
           30: "Does a biopsy show"}[cost(term, onto)]
    return f"{how.format(who=who)}: {name.lower()}?"
