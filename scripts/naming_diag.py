"""Exploratory (Experiment 12 follow-up): why a lower naming line names so few missed causes.
Same seed-5 multi-cause patients; at the last step, for each true gene not named: its P(involved),
its rank, and whether the named genes leave any 'yes' symptom unexplained.

  py scripts/naming_diag.py --n 300 --dual 0.25 --triple 0.15 --holdout 0.1 --split dev --max-q 15 --seed 5 --workers 1 --strategies twentygenes --out results/final/x13_diag.csv

Single-cause and hidden-gene patients are skipped. Run with --workers 1: the patch is in-process.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
import run_benchmark as rb
import twentygenes.runner as runner
orig = runner._snapshot

def snap(belief, truth, step, question=None, answer=None):
    s = orig(belief, truth, step, question, answer)
    if step == 15:
        p = dict(belief.ranked_genes()); rank = {g: i + 1 for i, (g, _) in enumerate(belief.ranked_genes())}
        named = belief.named_genes(0)
        miss = [g for g in truth if g not in named]
        yes = [t for t, a in belief.answers.items() if a == "yes"]
        import numpy as np
        marg = belief.unit_marginals(); best = {}
        for i, g in enumerate(belief.unit_genes):
            if g not in best or marg[i] > marg[best[g]]: best[g] = i
        left = []
        if named and yes:
            Y, _ = belief.probs_for([best[g] for g in named], yes)
            left = [t for j, t in enumerate(yes) if (Y[:, j] < 0.05).all()]
        expl = []
        for g in miss:
            if g in best and left:
                Ym, _ = belief.probs_for([best[g]], left)
                expl.append(int((Ym >= 0.05).sum()))
            else:
                expl.append(0)
        s.update(diag_miss="|".join(f"{g}:{p.get(g, 0):.3f}:{rank.get(g, 99999)}:{e}" for g, e in zip(miss, expl)),
                 diag_left=len(left), diag_nyes=len(yes), diag_named=len(named))
    return s

runner._snapshot = snap
rp = rb.run_patient
rb.run_patient = lambda task: [] if task[1] in ("single", "new") else rp(task)
rb.main()
