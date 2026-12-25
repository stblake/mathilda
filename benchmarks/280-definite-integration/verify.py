#!/usr/bin/env python3.11
"""verify.py -- benchmark 280: check every corpus record's expected value against
two numeric oracles that are independent of Integrate.

    PY=/usr/local/bin/python3.11; B=benchmarks/280-definite-integration
    $PY $B/build_corpus.py && $PY $B/verify.py --jobs 6            # every record
    $PY $B/verify.py --ids rat-001,rat-007                          # some records
    $PY $B/verify.py --family rational --out /tmp/v.jsonl

For each record and each parameter sample (one point when there is none):
  1. one Mathilda process (./Mathilda -file) substitutes the sample and prints
     the FullForm of the integrand, the limits and the expected value, N[expected, 50],
     and NIntegrate[f, ..., WorkingPrecision -> 40] (with the record's breakpoints
     as extra nodes; Method -> "PrincipalValue" for a pv record; a second Method,
     "DoubleExponential", when the first does not agree);
  2. Python evaluates the expected FullForm with mpmath (fullform.py) and
     integrates the integrand FullForm with mpmath.quad at 50 digits (quadosc
     when the record gives osc; the symmetrised integrand around each pv pole);
  3. verdict per sample: OK when the expected value agrees with at least one
     oracle to 1e-20 relative and with N[expected] (Mathilda) and mpmath's
     evaluation of it to 1e-30; BAD when it disagrees with every oracle that
     produced a number beyond 1e-12 (a corpus error); WEAK otherwise (oracles
     agree only loosely; listed for a hand check).

Divergent records are not integrated: verify.py only checks that they parse.
Output: one JSON line per record (status = worst sample status) in --out
(default: the scratch file verify.jsonl next to the corpus).
"""
import argparse
import concurrent.futures as cf
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import mpmath
from mpmath import mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import fullform  # noqa: E402

GTIMEOUT = "/usr/local/bin/gtimeout"


def m_rules(sample):
    return "{" + ", ".join(f"{k} -> {v}" for k, v in sample.items()) + "}"


def lim_with_nodes(lim, pts):
    v, lo, hi = lim
    nodes = [lo] + list(pts) + [hi]
    return "{" + v + ", " + ", ".join(nodes) + "}"


def mathilda_script(r, sample):
    s = m_rules(sample)
    lims = r["lims"]
    lines = ["$HistoryLength = 0;", f"vS = {s};",
             f"vF = ({r['integrand']}) /. vS;",
             "vL = {" + ", ".join("{" + ", ".join(t) + "}" for t in lims) + "} /. vS;",
             'Print["@@F ", ToString[FullForm[vF]]];',
             'Print["@@L ", ToString[FullForm[vL]]];']
    if r["kind"] != "divergent":
        exp = r["expected"]
        lines += [f"vE = ({exp}) /. vS;",
                  "If[Head[vE] === ConditionalExpression, "
                  "Print[\"@@C \", ToString[FullForm[vE[[2]]]]]; vE = vE[[1]]];",
                  'Print["@@E ", ToString[FullForm[vE]]];',
                  'Print["@@NE ", ToString[FullForm[N[vE, 50]]]];']
        pts = r["pts"] + r["pv"]
        if len(lims) == 1:
            spec = lim_with_nodes(lims[0], sorted(set(pts), key=lambda p: float(eval_m(p))) if pts else [])
        else:
            spec = ", ".join("{" + ", ".join(t) + "}" for t in lims)
        meth = ', Method -> "PrincipalValue"' if r["kind"] == "pv" else ""
        lines += [f"vI = TimeConstrained[Quiet[NIntegrate @@ Join[{{vF}}, {{{spec}}} /. vS, "
                  f"{{WorkingPrecision -> 40{meth}}}]], 60, $TimedOut];",
                  'Print["@@NI ", ToString[FullForm[vI]]];',
                  f"vI2 = TimeConstrained[Quiet[NIntegrate @@ Join[{{vF}}, {{{spec}}} /. vS, "
                  f"{{WorkingPrecision -> 40, Method -> \"DoubleExponential\"}}]], 60, $TimedOut];",
                  'Print["@@NJ ", ToString[FullForm[vI2]]];']
    return "\n".join(lines) + "\n"


def eval_m(text):
    """Evaluate a breakpoint literal ('Pi/2', '8 Pi', '-1/Sqrt[2]', 'Log[3]', '0.347') with mpmath."""
    t = text.strip()
    t = re.sub(r"([A-Za-z]+)\[", lambda m: m.group(1).lower() + "(", t).replace("]", ")")
    t = re.sub(r"\bPi\b", "pi", t)
    t = re.sub(r"\bE\b", "e", t)
    t = t.replace("^", "**")
    t = re.sub(r"(\d|\))\s+(?=[a-z(\d])", r"\1*", t)     # implicit multiplication
    t = re.sub(r"(\d)(?=[a-z(])", r"\1*", t)
    return mpmath.mpf(eval(t, {"__builtins__": {}}, {"pi": mp.pi, "sqrt": mpmath.sqrt, "e": mp.e,
                                                    "log": mpmath.log, "cos": mpmath.cos, "sin": mpmath.sin,
                                                    "mpf": mpmath.mpf}))


def parse_num(s):
    """FullForm of a number printed by Mathilda -> mpmath number, else None."""
    if s is None:
        return None
    try:
        v = fullform.evaluate(fullform.parse(s))
    except Exception:  # noqa: BLE001
        return None
    return v if isinstance(v, (mpmath.mpf, mpmath.mpc, int)) else None


def run_mathilda(script, binary, timeout=150):
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False,
                                     dir=os.environ.get("DEFINT_TMP", tempfile.gettempdir())) as fh:
        fh.write(script)
        path = fh.name
    try:
        p = subprocess.run([GTIMEOUT, "-s", "KILL", str(timeout), binary, "-file", path],
                           capture_output=True, text=True, cwd=ROOT, stdin=subprocess.DEVNULL)
        out = p.stdout
    finally:
        os.unlink(path)
    vals = {}
    for line in out.splitlines():
        m = re.match(r"^@@([A-Z]+) (.*)$", line)
        if m:
            vals[m.group(1)] = m.group(2)
    return vals


def relerr(a, b):
    if a is None or b is None:
        return None
    try:
        d = abs(mpmath.mpmathify(a) - mpmath.mpmathify(b))
        s = max(abs(mpmath.mpmathify(b)), mpmath.mpf(1) if abs(mpmath.mpmathify(b)) < 1e-30 else 0)
        return float(d / s) if s else float(d)
    except Exception:  # noqa: BLE001
        return None


def mp_quad(r, ftree, lims_tree):
    """mpmath integral of the integrand (FullForm tree) over the limits."""
    mp.dps = 50
    vars_ = [t[0] for t in r["lims"]]
    f = fullform.compile_fn(ftree, vars_)
    lims = []
    for L in lims_tree[2]:
        a = fullform.ev(L[2][1], {})
        b = fullform.ev(L[2][2], {})
        lims.append((L[2][1], L[2][2], a, b))
    if len(vars_) == 1:
        a, b = lims[0][2], lims[0][3]
        pts = sorted({eval_m(p) for p in r["pts"]})
        if r["kind"] == "pv":
            total = mpmath.mpf(0)
            poles = sorted({eval_m(p) for p in r["pv"]})
            # symmetric windows around each pole, half-width h
            gaps = [poles[k + 1] - poles[k] for k in range(len(poles) - 1)]
            h = min([abs(poles[0] - a), abs(b - poles[-1])] + [g / 2 for g in gaps] + [mpmath.mpf(1)])
            h = h / 2
            for p in poles:
                # Gauss-Legendre: tanh-sinh nodes crowd t = 0, where the two halves cancel
                total += mpmath.quad(lambda t: f(p + t) + f(p - t), [0, h], method="gauss-legendre")
            edges = [a] + sum([[p - h, p + h] for p in poles], []) + [b]
            for k in range(0, len(edges), 2):
                lo, hi = edges[k], edges[k + 1]
                inner = [q for q in pts if lo < q < hi]
                total += mpmath.quad(f, [lo] + inner + [hi])
            return total
        if r.get("per") and b == mpmath.inf:
            P = eval_m(r["per"])
            offs = sorted(q - a for q in pts if a < q < a + P)   # breakpoints inside one period
            return mpmath.nsum(lambda k: mpmath.quad(f, [a + k * P] + [a + k * P + o for o in offs]
                                                     + [a + (k + 1) * P]), [0, mpmath.inf])
        if r["osc"] and (b == mpmath.inf or a == -mpmath.inf):
            w = eval_m(r["osc"]) if isinstance(r["osc"], str) else mpmath.mpf(r["osc"])
            per = 2 * mp.pi / w
            # a finite stretch (tanh-sinh copes with endpoint singularities and kinks)
            # around the breakpoints, quadosc on the oscillatory tails beyond it
            fin = [q for q in pts if a < q < b]
            lo = a if a != -mpmath.inf else (min(fin + [mpmath.mpf(0)]) - per)
            hi = b if b != mpmath.inf else (max(fin + [lo if a != -mpmath.inf else mpmath.mpf(0)]) + per)
            total = mpmath.quad(f, [lo] + [q for q in fin if lo < q < hi] + [hi])
            if b == mpmath.inf:
                total += mpmath.quadosc(f, [hi, mpmath.inf], omega=w)
            if a == -mpmath.inf:
                total += mpmath.quadosc(f, [-mpmath.inf, lo], omega=w)
            return total
        return mpmath.quad(f, [a] + [q for q in pts if a < q < b] + [b])
    # iterated integral, outer variable first; inner limits may depend on outer variables
    mp.dps = 30 if len(vars_) == 2 else 20
    lim_fns = []
    for k, L in enumerate(lims):
        lo_f = fullform.compile_fn(L[0], vars_[:k])
        hi_f = fullform.compile_fn(L[1], vars_[:k])
        lim_fns.append((lo_f, hi_f))

    def inner(k, outer):
        lo = lim_fns[k][0](*outer)
        hi = lim_fns[k][1](*outer)
        if k == len(vars_) - 1:
            return mpmath.quad(lambda t: f(*(outer + [t])), [lo, hi])
        return mpmath.quad(lambda t: inner(k + 1, outer + [t]), [lo, hi])

    return inner(0, [])


def _quad_child(r, F, L, conn):
    try:
        q = mp_quad(r, fullform.parse(F), fullform.parse(L))
        if isinstance(q, mpmath.mpc) and q.imag == 0:
            q = q.real
        conn.send(("ok", mpmath.nstr(q, 60) if not isinstance(q, mpmath.mpc)
                   else (mpmath.nstr(q.real, 60), mpmath.nstr(q.imag, 60))))
    except Exception as e:  # noqa: BLE001
        conn.send(("err", f"{type(e).__name__}: {e}"[:200]))


QUAD_SECS = 180


def mp_quad_limited(r, F, L):
    """mp_quad in a child process with a time limit (mpmath.quad on a wildly
    oscillating integrand can run for hours)."""
    import multiprocessing as mpr
    ctx = mpr.get_context("fork")
    a, b = ctx.Pipe(duplex=False)
    p = ctx.Process(target=_quad_child, args=(r, F, L, b))
    p.start()
    if a.poll(QUAD_SECS):
        kind, val = a.recv()
        p.join()
    else:
        p.kill()
        p.join()
        return None, f"mpmath.quad timed out after {QUAD_SECS} s"
    if kind == "err":
        return None, val
    mp.dps = 50
    if isinstance(val, tuple):
        return mpmath.mpc(mpmath.mpf(val[0]), mpmath.mpf(val[1])), None
    return mpmath.mpf(val), None


def verify_sample(r, sample, binary):
    res = {"sample": sample}
    v = run_mathilda(mathilda_script(r, sample), binary)
    res["raw"] = v
    if "F" not in v:
        res["status"] = "ERROR"
        res["why"] = "Mathilda did not print the integrand"
        return res
    if r["kind"] == "divergent":
        res["status"] = "OK"
        return res
    mp.dps = 50
    try:
        etree = fullform.parse(v["E"])
        ev_mp = fullform.evaluate(etree)
    except Exception as e:  # noqa: BLE001
        ev_mp = None
        res["e_err"] = str(e)
    ne = parse_num(v.get("NE"))
    ni = parse_num(v.get("NI"))
    nj = parse_num(v.get("NJ"))
    q, err = mp_quad_limited(r, v["F"], v["L"])
    if err:
        res["q_err"] = err
    ref = ev_mp if ev_mp is not None else ne
    res.update(expected_mp=str(ev_mp)[:60] if ev_mp is not None else None,
               expected_N=v.get("NE", "")[:60], quad=str(q)[:60] if q is not None else None,
               nint=v.get("NI", "")[:60], nint2=v.get("NJ", "")[:60])
    errs = {"quad": relerr(q, ref), "nint": relerr(ni, ref), "nint2": relerr(nj, ref)}
    res["errs"] = errs
    res["e_consistency"] = relerr(ne, ev_mp) if (ne is not None and ev_mp is not None) else None
    got = [e for e in errs.values() if e is not None and e == e]   # drop nan (quad hit a 0/0 node)
    tol = r.get("tol") or 1e-20
    if ref is None:
        res["status"] = "ERROR"
        res["why"] = "expected value did not evaluate"
    elif not got:
        res["status"] = "WEAK"
        res["why"] = "no oracle produced a number"
    elif min(got) <= tol:
        res["status"] = "OK"
    elif min(got) > 1e-12:
        res["status"] = "BAD"
    else:
        res["status"] = "WEAK"
    if res["status"] == "OK" and res["e_consistency"] is not None and res["e_consistency"] > 1e-30:
        res["status"] = "WEAK"
        res["why"] = "N[expected] in Mathilda and mpmath disagree"
    return res


ORDER = {"OK": 0, "WEAK": 1, "ERROR": 2, "BAD": 3}


def verify_record(r, binary):
    t0 = time.time()
    samples = r["samples"] or [{}]
    outs = [verify_sample(r, s, binary) for s in samples]
    st = max((o["status"] for o in outs), key=lambda s: ORDER[s])
    return {"id": r["id"], "status": st, "expr": r["expr"], "expected": r["expected"],
            "samples": outs, "secs": round(time.time() - t0, 1)}


def collect(paths, out):
    best = {}
    for p in paths:
        for fn in ([p] if os.path.exists(p) else []):
            for line in open(fn):
                try:
                    o = json.loads(line)
                except Exception:  # noqa: BLE001
                    continue
                k = (o["expr"], o["expected"])
                if k not in best or ORDER[o["status"]] < ORDER[best[k]["status"]]:
                    best[k] = o
    recs = [json.loads(line) for line in open(os.path.join(HERE, "corpus.jsonl"))]
    rows, missing, notok = [], [], []
    for r in recs:
        o = best.get((r["expr"], r["expected"]))
        if o is None:
            missing.append(r["id"])
            continue
        o = dict(o)
        o["id"] = r["id"]
        rows.append(o)
        if o["status"] != "OK":
            notok.append(f"{r['id']}:{o['status']}")
    with open(out, "w") as fh:
        for o in rows:
            fh.write(json.dumps(o) + "\n")
    c = {}
    for o in rows:
        c[o["status"]] = c.get(o["status"], 0) + 1
    print("collected", c, "missing", len(missing))
    print("MISSING", ",".join(missing))
    print("NOTOK", " ".join(notok))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--ids")
    ap.add_argument("--family")
    ap.add_argument("--fam", help="read families/<name>.py directly (no corpus.jsonl; safe while "
                    "other family files are being edited)")
    ap.add_argument("--prefix")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--out", default=os.path.join(HERE, "results", "verify.jsonl"))
    ap.add_argument("--only-new", action="store_true", help="skip ids already OK in --out")
    ap.add_argument("--collect", nargs="+", help="merge earlier verify outputs (matched to the current "
                    "corpus.jsonl by integral text and expected value) into --out, list what is missing")
    a = ap.parse_args()
    if a.collect:
        collect(a.collect, a.out)
        return
    if a.fam:
        import build_corpus
        recs = [r for r in build_corpus.all_records(only=a.fam)]
    else:
        recs = [json.loads(line) for line in open(os.path.join(HERE, "corpus.jsonl"))]
    if a.ids:
        want = set(a.ids.split(","))
        recs = [r for r in recs if r["id"] in want]
    if a.family:
        recs = [r for r in recs if r["family"] == a.family]
    if a.prefix:
        recs = [r for r in recs if r["id"].startswith(a.prefix)]
    done = {}
    if a.only_new and os.path.exists(a.out):
        for line in open(a.out):
            o = json.loads(line)
            done[o["id"]] = o
        recs = [r for r in recs if not (r["id"] in done and done[r["id"]]["status"] == "OK"
                                        and done[r["id"]]["expr"] == r["expr"]
                                        and done[r["id"]]["expected"] == r["expected"])]
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    results = dict(done)
    partial = open(a.out + ".partial", "a")   # survives a kill; the sorted file is written at the end
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(verify_record, r, os.path.abspath(a.binary)): r for r in recs}
        for fu in cf.as_completed(futs):
            o = fu.result()
            results[o["id"]] = o
            partial.write(json.dumps(o) + "\n")
            partial.flush()
            s0 = o["samples"][0]
            print(f"{o['id']:10s} {o['status']:5s} {o['secs']:6.1f}s errs={s0.get('errs')} "
                  f"{s0.get('why', '')} {s0.get('q_err', '')} {s0.get('e_err', '')}", flush=True)
    with open(a.out, "w") as fh:
        for k in sorted(results):
            fh.write(json.dumps(results[k]) + "\n")
    c = {}
    for o in results.values():
        c[o["status"]] = c.get(o["status"], 0) + 1
    print(c)


if __name__ == "__main__":
    main()
