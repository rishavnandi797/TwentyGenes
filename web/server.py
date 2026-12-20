"""Twenty Genes web app: a local website that runs the real model.

  py web/server.py            then open http://localhost:8000
  py web/server.py --port 8080 --host 0.0.0.0     (reachable from other devices on your network)

Uses only the Python standard library. The model, knowledge base and gene evidence are loaded
once at startup (~10 s). Each browser tab gets its own session, kept in memory.
Research prototype only - not for clinical decisions.
"""
import argparse
import json
import math
import os
import pickle
import re
import sys
import threading
import time
import uuid
import zlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.config import Config  # noqa: E402
from twentygenes.diseaseinfo import DiseaseInfo, care_guide, describe, fetch_trials  # noqa: E402
from twentygenes.evidence import GeneEvidence  # noqa: E402
from twentygenes.genotype import GeneCall, synth_candidates  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.model import Belief  # noqa: E402
from twentygenes.pacing import estimate_remaining, load_table  # noqa: E402
from twentygenes.costs import TIERS, cost, phrase  # noqa: E402
from twentygenes.questions import choose_question  # noqa: E402
from twentygenes.variants import POPULATIONS, VariantDB, analyze_vcf  # noqa: E402
from twentygenes.simulate import from_case  # noqa: E402
from twentygenes.leakfree import Cohort, RawAnnotations, paper_of  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ZYGOSITY = {"het", "hom", "hemi", "comphet"}
SESSION_TTL = 6 * 3600

S = {}                      # shared state, filled by load()
LOCK = threading.Lock()     # the knowledge base keeps caches; one model step at a time
SESSIONS = {}


# ------------------------------------------------------------------ startup
def load(kb_path):
    t0 = time.time()
    kb = Knowledge.load(kb_path)
    data_dir = os.path.dirname(os.path.abspath(kb_path))
    evidence = GeneEvidence.load(os.path.join(data_dir, "evidence.pkl"))
    cases = []
    cache = os.path.join(data_dir, "cases_cache.pkl")
    if os.path.exists(cache):              # written by scripts/run_benchmark.py
        with open(cache, "rb") as fh:
            cases = pickle.load(fh)
    matchmaker = {}                         # published patients by gene, like GeneMatcher
    for c in cases:
        matchmaker.setdefault(c.genes[0][0], []).append((paper_of(c), kb.onto.implied(c.present)))
    # For the leak-free "Try a published patient": each annotation's source papers, and the other
    # published patients with the same disease (to answer what the record doesn't say).
    hpoa = os.path.join(data_dir, "phenotype.hpoa")
    S["raw"] = RawAnnotations(kb, hpoa, Config()) if cases and os.path.exists(hpoa) else None
    S["cohort"] = Cohort(cases, kb) if cases else None
    names = sorted((kb.onto.name(t), t) for t in kb.term_index)
    genes = sorted(set(kb.gene_pool()) | set(evidence.all_genes()))
    S["info"] = DiseaseInfo.load(os.path.join(data_dir, "disease_info.pkl"))
    S["vdb"] = VariantDB(data_dir)
    S.update(kb=kb, evidence=evidence, cases=cases, matchmaker=matchmaker, cfg=Config(),
             term_names=[(n.lower(), n, t) for n, t in names], genes=genes, gene_set=set(genes))
    print(f"loaded {len(kb.term_index)} symptoms, {len(genes)} genes, {len(cases)} example patients "
          f"in {time.time() - t0:.0f}s")


# ------------------------------------------------------------------ helpers
def search_terms(q, limit=12):
    q = q.strip().lower()
    if not q:
        return []
    kb = S["kb"]
    if re.fullmatch(r"hp:\d{7}", q):
        t = kb.onto.canonical(q.upper())
        return [{"id": t, "name": kb.onto.name(t)}] if t in kb.term_index else []
    starts, words, inside = [], [], []
    for low, name, t in S["term_names"]:
        if low.startswith(q):
            starts.append((len(name), name, t))
        elif f" {q}" in f" {low}":
            words.append((len(name), name, t))
        elif q in low:
            inside.append((len(name), name, t))
    hits = sorted(starts) + sorted(words) + sorted(inside)
    return [{"id": t, "name": n} for _, n, t in hits[:limit]]


def parse_genes(text):
    """Lines of: GENE [score 0-1] [zygosity]. Commas, tabs or spaces."""
    calls, problems = [], []
    for line in (text or "").splitlines():
        parts = [p for p in re.split(r"[,\t ]+", line.strip()) if p]
        if not parts or parts[0].startswith("#") or parts[0].lower() == "gene":
            continue
        sym = parts[0].upper()
        score, zyg = 0.5, "het"
        for p in parts[1:]:
            if p.lower() in ZYGOSITY:
                zyg = p.lower()
            else:
                try:
                    score = min(1.0, max(0.0, float(p)))
                except ValueError:
                    problems.append(f"could not read '{p}' for {sym}")
        if sym not in S["gene_set"]:
            problems.append(f"{sym}: no known disease or gene evidence (kept, as a possible new disease)")
        calls.append(GeneCall(sym, score, zyg))
    return calls, problems


def term_list(terms):
    kb = S["kb"]
    return [{"id": t, "name": kb.onto.name(t)} for t in terms]


def state(sess):
    b, kb, cfg = sess["belief"], S["kb"], S["cfg"]
    out = {"sid": sess["sid"], "mode": "genes" if sess["candidates"] else "phenotype-only",
           "n_candidates": len(sess["candidates"] or []), "age": sess["age"], "sex": sess["sex"],
           "example": bool(sess.get("sim")),
           "answers": [{"id": t, "name": kb.onto.name(t), "answer": a} for t, a in b.answers.items()],
           "n_asked": sess["n_asked"], "total_cost": sess.get("total_cost", 0),
           "onset_age": sess.get("onset_age"), "history": term_list(sess.get("past", []))}
    sets = []
    for k in np.argsort(-b.post)[:6]:
        hyp = b.hyps[int(k)]
        sets.append({"p": float(b.post[k]),
                     "units": [{"gene": b.unit_genes[i], "new": bool(b.is_new[i]),
                                "known_gene": bool(b.known_rows(b.unit_genes[i])),
                                "row": None if b.is_new[i] else int(b.units[i][0]),
                                "disease": None if b.is_new[i] else kb.disease_names[b.units[i][0]]}
                               for i in hyp]})
    out["explanations"] = sets
    if sess["candidates"]:
        out["genes"] = [{"gene": g, "p": float(p), "new": b.gene_is_new(g), "known_gene": bool(b.known_rows(g))}
                        for g, p in b.ranked_genes()[:10]]
    else:  # phenotype-only: rank diseases
        m = b.unit_marginals()
        out["genes"] = [{"gene": kb.disease_names[b.units[i][0]], "p": float(m[i]), "new": False}
                        for i in np.argsort(-m)[:10]]
    det = sess.get("details") or {}
    if det:   # the exact variants behind the genes on screen
        shown = {u["gene"] for s in sets for u in s["units"]} | {g["gene"] for g in out["genes"]}
        out["variants"] = {g: det[g][:3] for g in shown if g in det}
    out["p_unsolved"] = b.p_unsolved()
    out["p_new"] = b.p_new_disease()
    out["p_new_known"] = b.p_new_disease(known_gene=True)   # of which: new or atypical form, gene with known diseases
    groups, unexplained = b.explain()
    out["explained"] = [{"label": b.unit_label(i), "terms": term_list(ts)} for i, ts in groups.items() if ts]
    out["unexplained"] = term_list(unexplained)

    gsets = b.gene_set_posterior()
    out["gene_sets"] = [{"genes": list(g), "p": p} for g, p in gsets[:5]]
    top_p = b.confidence()
    out["confidence"] = top_p
    out["leading"] = list(b.leading_genes()) if sess["candidates"] else []
    g2, p2 = b.next_gene() if sess["candidates"] else (None, 0.0)
    out["next_gene"] = {"gene": g2, "p": p2} if g2 else None
    done, reason = False, ""
    open_q = None
    if top_p >= cfg.stop_confidence and not sess.get("keep_going"):
        if (sess.get("n_open", 0) < cfg.open_questions and not sess.get("nothing_else")
                and sess["n_asked"] < sess["max_q"]):
            # before stopping: "anything else?" - a finding not entered yet can reveal a further cause
            open_q = {"n": sess.get("n_open", 0) + 1, "max": cfg.open_questions}
        else:
            done, reason = True, "confident"
    elif sess["n_asked"] >= sess["max_q"]:
        done, reason = True, "question limit"
    elif (cfg.open_when_unnamed >= 0 and sess["n_asked"] >= cfg.open_when_unnamed and sess["candidates"]
          and not out["leading"] and sess.get("n_open", 0) < cfg.open_questions and not sess.get("nothing_else")):
        # no gene named yet: "anything else?" - a finding not entered yet can settle it (Experiment 16)
        open_q = {"n": sess.get("n_open", 0) + 1, "max": cfg.open_questions, "why": "unnamed"}
    q, rec = None, None
    if not done and open_q is None:
        term, ig = choose_question(b, n_asked=sess["n_asked"])
        if term is None:
            done, reason = True, "no useful questions left"
        else:
            c = cost(term, kb.onto)
            q = {"id": term, "name": kb.onto.name(term), "info_gain": float(ig),
                 "parents": [kb.onto.name(p) for p in kb.onto.parents.get(term, [])][:2],
                 "text": phrase(term, kb.onto, sess["age"]), "cost": c, "cost_label": TIERS[c]}
            est, low, high = estimate_remaining(b, ig)
            left = sess["max_q"] - sess["n_asked"]
            table = load_table()
            rec = {"estimate": est, "low": low, "high": high, "limit_left": left,
                   "over_limit": est is not None and est > left,
                   "horizon": table["horizon"] if table else None}
    sess["question"] = q["id"] if q else None
    out.update(question=q, done=done, reason=reason, recommended=rec, open_question=open_q)
    if done and sess.get("sim"):
        out["truth"] = [g for g, _ in sess["sim"].true_genes]
        out["truth_diseases"] = sess["truth_diseases"]
    return out


def pool_of(paper):
    """'A' or 'L' by a hash of the paper id: the same split as scripts/leakfree_benchmark.py.
    In the example, answers come only from half A and matched patients only from half B ('L'),
    so a question taken from a matched patient is never answered by that same patient."""
    return "A" if zlib.crc32((paper or "").encode()) % 2 == 0 else "L"


def new_session(terms, age, sex, candidates, max_q, sim=None, truth_diseases=None, exclude_paper=None,
                onset_age=None, past=(), kb=None, mm_pool=None):
    """past: medical-history terms (earlier problems), counted like present symptoms;
    onset_age: age when the first symptoms began, matched against each disease's typical onset.
    kb: a leak-free copy for example patients (default: the full knowledge base).
    exclude_paper / mm_pool: matched patients never come from that paper, and only from that half."""
    kb = kb or S["kb"]
    mm = {}
    if candidates:
        for c in candidates:
            prof = [p for pap, p in S["matchmaker"].get(c.symbol, [])
                    if pap != exclude_paper and (mm_pool is None or pool_of(pap) == mm_pool)][:2]
            if prof:
                mm[c.symbol] = prof
    b = Belief(kb, S["cfg"], candidates or None, age, sex, evidence=S["evidence"], matchmaker=mm,
               onset_age=onset_age)
    for t in list(past) + list(terms):
        b.set_answer(t, "yes")
    b.update()
    sid = uuid.uuid4().hex
    sess = dict(sid=sid, belief=b, candidates=candidates, age=age, sex=sex, n_asked=0, max_q=max_q,
                sim=sim, truth_diseases=truth_diseases or [], history=[], touched=time.time(),
                onset_age=onset_age, past=list(past), total_cost=0)
    SESSIONS[sid] = sess
    return sess


def prune_sessions():
    now = time.time()
    for sid in [s for s, v in SESSIONS.items() if now - v["touched"] > SESSION_TTL]:
        del SESSIONS[sid]


# ------------------------------------------------------------------ API
class BadInput(ValueError):
    """A request value the page should report back as a 400, not a server error."""


def number(body, key, label, lo, hi, default=None, integer=False):
    """Read an optional number from the request, or raise BadInput with a readable message."""
    v = body.get(key)
    if v in (None, ""):
        return default
    try:
        x = float(v)
    except (TypeError, ValueError):
        raise BadInput(f"{label} must be a number.")
    if not math.isfinite(x) or not lo <= x <= hi:
        raise BadInput(f"{label} must be between {lo:g} and {hi:g}.")
    return int(round(x)) if integer else x


def string_list(body, key):
    v = body.get(key) or []
    return [t for t in v if isinstance(t, str)] if isinstance(v, list) else []


def api_start(body):
    kb = S["kb"]
    terms = [kb.onto.canonical(t) for t in string_list(body, "terms")]
    terms = [t for t in dict.fromkeys(terms) if t in kb.term_index]
    if not terms:
        return 400, {"error": "Add at least one symptom."}
    age = number(body, "age", "Age", 0, 120)
    onset = number(body, "onset_age", "Age when symptoms began", 0, 120)
    max_q = number(body, "max_q", "Max questions", 1, 100, default=15, integer=True)
    sex = body.get("sex") if body.get("sex") in ("FEMALE", "MALE") else None
    ancestry = body.get("ancestry") if body.get("ancestry") in POPULATIONS else "unknown"
    consang = bool(body.get("consanguineous"))
    candidates, problems = parse_genes(body.get("genes", ""))
    details = {}
    if consang:   # same rule as the VCF pipeline: shared ancestry makes homozygous recessive causes likelier
        for c in candidates:
            if c.zygosity == "hom":
                c.score = 1 - (1 - c.score) * 0.7
    if body.get("vcf"):
        import base64
        try:
            raw = base64.b64decode(body["vcf"])
        except ValueError:
            return 400, {"error": "Could not read the uploaded file."}
        try:
            calls, details, warn = analyze_vcf(raw, S["vdb"], ancestry=ancestry, sex=sex, consanguineous=consang)
        except Exception as e:  # malformed VCF
            return 400, {"error": f"Could not read the VCF: {e}"}
        typed = {c.symbol for c in candidates}
        candidates = candidates + [c for c in calls if c.symbol not in typed]   # typed lines win
        problems = [p for p in problems if "no known disease" not in p] + warn
        if not calls:
            problems.append("No rare, possibly damaging variants passed the filters in this VCF.")
    past = [kb.onto.canonical(t) for t in string_list(body, "history")]
    past = [t for t in dict.fromkeys(past) if t in kb.term_index and t not in terms]
    sess = new_session(terms, age, sex, candidates, max_q, onset_age=onset, past=past)
    sess["details"] = details
    sess["ancestry"], sess["consanguineous"] = ancestry, consang
    out = state(sess)
    out["warnings"] = problems
    if body.get("vcf"):
        out["warnings"].insert(0, f"Read the VCF: {len(details)} genes with rare, possibly damaging variants kept "
                                  f"(ancestry: {POPULATIONS[ancestry]}).")
    return 200, out


def api_example(body):
    if not S["cases"]:
        return 400, {"error": "No example patients: run scripts/run_benchmark.py once to build data/cases_cache.pkl."}
    kb = S["kb"]
    rng = np.random.default_rng()
    raw, cohort = S.get("raw"), S.get("cohort")
    # Prefer a patient whose disease has other published patients in half A of the other papers,
    # so "From record" has something to answer from (as in the clean benchmark's eligibility rule).
    for _ in range(200):
        case = S["cases"][int(rng.integers(len(S["cases"])))]
        paper = paper_of(case)
        if cohort is None or cohort.patients(case.diseases, lambda p: p != paper and pool_of(p) == "A"):
            break
    # Leak-free, like a real new patient whose case isn't published yet (see "Results at a glance" in README.md):
    # 1. the patient's own paper is removed from the disease knowledge (symptoms and onset);
    # 2. symptoms the record doesn't mention are answered from OTHER published patients with the
    #    same disease (half A of the other papers), or "don't know" - never from the model's own table;
    # 3. matched patients come only from the other half (B) and never from this paper.
    if raw is not None:
        kbp = kb.with_annotations(*raw.without_papers([paper])).with_onsets(raw.onsets_without([paper]))
    else:
        kbp = kb
    keep = lambda p: p != paper and pool_of(p) == "A"  # noqa: E731
    sim = from_case(case, kbp, rng, mode="cohort")
    sim.cohort = cohort.answerer(case.diseases, keep) if cohort else None
    cands = synth_candidates(sim.true_genes, kbp, rng, 150, 100, S["genes"])
    terms = sim.initial_terms(3, kbp)
    max_q = number(body, "max_q", "Max questions", 1, 100, default=15, integer=True)
    sess = new_session(terms, sim.age_years, sim.sex, cands, max_q, sim=sim,
                       truth_diseases=[kb.disease_names[r] for r in sim.true_rows], exclude_paper=paper,
                       onset_age=sim.onset_age, past=[t for t in sim.history_terms(kbp) if t not in terms],
                       kb=kbp, mm_pool="L")
    out = state(sess)
    out["warnings"] = [] if raw is not None else [
        "phenotype.hpoa not found, so this example is NOT leak-free: the patient's own paper is in the knowledge."]
    out["example_note"] = (f"Published patient {case.case_id}, with {len(cands)} candidate genes "
                           "(the real one hidden among decoys). The answer is revealed at the end. "
                           "Their own paper is removed from what Twenty Genes knows, as for a real new patient.")
    return 200, out


def api_answer(body):
    sess = SESSIONS.get(body.get("sid", ""))
    if not sess:
        return 404, {"error": "Session expired. Start again."}
    term, ans = body.get("term"), body.get("answer")
    if ans == "auto":
        if not sess.get("sim"):
            return 400, {"error": "Auto-answer only works for example patients."}
        ans = sess["sim"].answer(term)
    if ans not in ("yes", "no", "unknown") or term not in S["kb"].term_index:
        return 400, {"error": "Bad answer."}
    b = sess["belief"]
    sess["history"].append(term)
    b.set_answer(term, ans)
    b.update()
    sess["n_asked"] += 1
    sess["total_cost"] = sess.get("total_cost", 0) + cost(term, S["kb"].onto)
    return 200, state(sess)


NOTHING_ELSE = "__nothing_else__"   # history marker for an "anything else?" answered "nothing else"


def api_volunteer(body):
    """Answer to the open question "anything else?": one more finding the patient has (term), "auto"
    (example patients: one more finding from the published record), or "none" (nothing else)."""
    sess = SESSIONS.get(body.get("sid", ""))
    if not sess:
        return 404, {"error": "Session expired. Start again."}
    b, term = sess["belief"], body.get("term")
    if term == "auto":
        if not sess.get("sim"):
            return 400, {"error": "From record only works for example patients."}
        term = sess["sim"].volunteer(b.answers, b.kb) or "none"
    if term == "none":
        sess["nothing_else"] = True
        sess["history"].append(NOTHING_ELSE)
        return 200, state(sess)
    term = S["kb"].onto.canonical(term or "")
    if term not in b.kb.term_index:
        return 400, {"error": "Pick a symptom from the list."}
    b.set_answer(term, "yes")
    b.update()
    sess["history"].append(term)
    sess.setdefault("open_terms", []).append(term)
    sess["n_open"] = sess.get("n_open", 0) + 1
    sess["n_asked"] += 1
    sess["total_cost"] = sess.get("total_cost", 0) + 1
    return 200, state(sess)


def api_undo(body):
    sess = SESSIONS.get(body.get("sid", ""))
    if not sess:
        return 404, {"error": "Session expired. Start again."}
    if sess["history"] and sess["history"][-1] == NOTHING_ELSE:
        sess["history"].pop()
        sess["nothing_else"] = False
        return 200, state(sess)
    if sess["history"] and sess["history"][-1] in sess.get("open_terms", []):
        term = sess["history"].pop()
        sess["open_terms"].remove(term)
        sess["n_open"] -= 1
        sess["n_asked"] = max(0, sess["n_asked"] - 1)
        sess["total_cost"] = max(0, sess.get("total_cost", 0) - 1)
        sess["belief"].answers.pop(term, None)
        sess["belief"].update()
        return 200, state(sess)
    if sess["history"]:
        term = sess["history"].pop()
        sess["total_cost"] = max(0, sess.get("total_cost", 0) - cost(term, S["kb"].onto))
        sess["belief"].answers.pop(term, None)
        sess["belief"].update()
        sess["n_asked"] = max(0, sess["n_asked"] - 1)
    return 200, state(sess)


def api_more(body):
    """Keep asking after a stop."""
    sess = SESSIONS.get(body.get("sid", ""))
    if not sess:
        return 404, {"error": "Session expired. Start again."}
    sess["max_q"] = sess["n_asked"] + 5
    sess["keep_going"] = True
    return 200, state(sess)


POST = {"/api/start": api_start, "/api/example": api_example, "/api/answer": api_answer,
        "/api/undo": api_undo, "/api/more": api_more, "/api/volunteer": api_volunteer}


def _plain(o):
    """numpy values -> plain JSON values."""
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, (set, frozenset, tuple)):
        return list(o)
    raise TypeError(f"{type(o).__name__} is not JSON serializable")


class Handler(BaseHTTPRequestHandler):
    def _send(self, code, payload, ctype="application/json"):
        data = payload if isinstance(payload, bytes) else json.dumps(payload, default=_plain).encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        path, _, query = self.path.partition("?")
        params = dict(p.split("=", 1) for p in query.split("&") if "=" in p)
        from urllib.parse import unquote_plus
        if path in ("/", "/index.html"):
            with open(os.path.join(HERE, "index.html"), "rb") as fh:
                return self._send(200, fh.read(), "text/html; charset=utf-8")
        if path.startswith("/examples/"):   # synthetic example files only
            name = os.path.basename(path)
            full = os.path.join(HERE, "examples", name)
            if re.fullmatch(r"[\w.-]+\.vcf", name) and os.path.isfile(full):
                with open(full, "rb") as fh:
                    return self._send(200, fh.read(), "text/plain; charset=utf-8")
            return self._send(404, {"error": "not found"})
        if path == "/api/terms":
            return self._send(200, search_terms(unquote_plus(params.get("q", ""))))
        if path == "/api/disease":   # description + general care guide for one diagnosis
            try:
                row = int(params.get("row", ""))
                assert 0 <= row < len(S["kb"].diseases)
            except (ValueError, AssertionError):
                return self._send(400, {"error": "bad disease"})
            gene = unquote_plus(params.get("gene", "")) or None
            with LOCK:
                out = {"about": describe(S["kb"], row, gene, info=S["info"]),
                       "care": care_guide(S["kb"], row, gene, info=S["info"])}
            return self._send(200, out)
        if path == "/api/trials":    # ClinicalTrials.gov: only the disease name and gene are sent
            cond = unquote_plus(params.get("cond", ""))[:200]
            gene = unquote_plus(params.get("gene", ""))[:30] or None
            return self._send(200, fetch_trials(cond, gene) if cond else {"ok": False, "trials": []})
        if path == "/api/genes":
            q = unquote_plus(params.get("q", "")).upper()
            return self._send(200, [g for g in S["genes"] if g.startswith(q)][:10] if q else [])
        self._send(404, {"error": "not found"})

    def do_POST(self):
        fn = POST.get(self.path)
        if not fn:
            return self._send(404, {"error": "not found"})
        try:
            body = json.loads(self.rfile.read(int(self.headers.get("Content-Length") or 0)) or b"{}")
            if not isinstance(body, dict):
                raise BadInput("Expected a JSON object.")
        except (ValueError, UnicodeDecodeError) as e:   # includes JSONDecodeError and BadInput
            return self._send(400, {"error": str(e) if isinstance(e, BadInput) else "Could not read the request."})
        try:
            with LOCK:
                prune_sessions()
                code, out = fn(body)
                if "sid" in out and out["sid"] in SESSIONS:
                    SESSIONS[out["sid"]]["touched"] = time.time()
            self._send(code, out)
        except BadInput as e:
            self._send(400, {"error": str(e)})
        except Exception as e:  # keep the server up; show the error in the page
            import traceback
            traceback.print_exc()
            self._send(500, {"error": f"{type(e).__name__}: {e}"})

    def log_message(self, fmt, *args):
        pass


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kb", default=os.path.join(ROOT, "data", "knowledge.pkl"))
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8000)
    args = ap.parse_args()
    load(args.kb)
    print(f"Twenty Genes running at http://localhost:{args.port}  (Ctrl+C to stop)")
    ThreadingHTTPServer((args.host, args.port), Handler).serve_forever()


if __name__ == "__main__":
    main()
