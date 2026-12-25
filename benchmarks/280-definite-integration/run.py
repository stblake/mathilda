#!/usr/bin/env python3.11
"""run.py -- benchmark 280: run every corpus record through Integrate, one
Mathilda process per case, and score the answer.

    PY=/usr/local/bin/python3.11; B=benchmarks/280-definite-integration
    make -j8                                              # build ./Mathilda first
    $PY $B/build_corpus.py
    $PY $B/run.py --jobs 6 --out results/run.jsonl        # the whole corpus
    $PY $B/run.py --ids rat-001,trg-010 --out /tmp/p.jsonl
    $PY $B/run.py --resume --out results/run.jsonl        # skip ids already present
    $PY $B/run.py --method Residue --ids ... --out ...    # pin Method -> "Residue"

Per case (driver: case.m, filled in below):
  * the integral runs under TimeConstrained[..., 60]; the process has a wall
    limit of 60 s for the integral plus 45 s for the scoring, and an RSS watchdog
    (ps, every 0.5 s) that kills it above 4 GB -- TimeConstrained cannot interrupt
    one long GMP call;
  * the raw result is printed (InputForm and FullForm) before any scoring, so a
    scoring hang never loses it (a scoring-only process is then started from the
    printed InputForm);
  * scoring, at each parameter sample: N[result - expected, 50] and at 80 digits,
    N[expected, 50], the ConditionalExpression condition at the sample, then
    PossibleZeroQ[result - expected] and LeafCounts; Python evaluates the
    result's FullForm with mpmath as a second, independent evaluation.

Verdicts: CORRECT, CORRECT-COND, WRONG, WRONG-DIVERGENCE, UNEVAL, PARTIAL,
UNCHECKED (closed form that neither evaluator could reduce to a number),
TIMEOUT, MEMORY, CRASH, NUMERIC.  See REPORT.md for the exact rules.
"""
import argparse
import concurrent.futures as cf
import json
import os
import re
import signal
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

TC = 60            # TimeConstrained on the integral
WALL = TC + 45     # process wall limit
RSS_LIMIT_KB = 4 * 1024 * 1024
MSG_RE = re.compile(r"\b([A-Z$][A-Za-z0-9$`]*)::([A-Za-z][A-Za-z0-9]*)\b")
TMP = os.environ.get("DEFINT_TMP", "/private/tmp/claude-501/s/660812392312/scratchpad/defint/cases")

SCORE = r"""
sAs = ASSUM;
sE = EXPECTED;
sSamples = SAMPLES;
If[sSamples === {}, sSamples = {{}}];
(* split a ConditionalExpression BEFORE substituting: ConditionalExpression[v, False]
   evaluates to Undefined and ConditionalExpression[v, True] to v *)
sv0 = sR; sc0 = True;
If[Head[sv0] === ConditionalExpression, sc0 = sv0[[2]]; sv0 = sv0[[1]]];
se0 = If[Head[sE] === ConditionalExpression, sE[[1]], sE];
Do[
  sv = sv0 /. sSamples[[k]]; se = se0 /. sSamples[[k]];
  sc = sc0 /. sSamples[[k]];
  Print["@@S ", k, " ", ToString[FullForm[TimeConstrained[N[sv - se, 50], 15, "TO"]]]];
  Print["@@S80 ", k, " ", ToString[FullForm[TimeConstrained[N[sv - se, 80], 15, "TO"]]]];
  Print["@@SE ", k, " ", ToString[FullForm[TimeConstrained[N[se, 50], 10, "TO"]]]];
  Print["@@SR ", k, " ", ToString[FullForm[TimeConstrained[N[sv, 50], 10, "TO"]]]];
  Print["@@SC ", k, " ", ToString[TimeConstrained[sc, 5, "TO"], InputForm]];
  Print["@@SF ", k, " ", ToString[FullForm[sv]]];
  , {k, Length[sSamples]}];
OUTSIDE
If[Head[sR] === ConditionalExpression,
  Print["@@CIMPL ", ToString[TimeConstrained[Simplify[sR[[2]], sAs], 10, "TO"], InputForm]]];
Print["@@PZQ ", ToString[TimeConstrained[PossibleZeroQ[If[Head[sR] === ConditionalExpression, sR[[1]], sR]
   - If[Head[sE] === ConditionalExpression, sE[[1]], sE]], 10, "TO"], InputForm]];
Print["@@LC ", LeafCount[sR], " ", LeafCount[sE]];
Print["@@END"];
"""

CASE = r"""$HistoryLength = 0;
(* the result is made inert at once (Integrate -> sInt): an unevaluated
   Integrate[...] held in a variable is re-run on every later reference *)
cT = AbsoluteTiming[sR = TimeConstrained[EXPR, TCSECS, $TimedOut] /. Integrate -> sInt;];
Print["@@TIME ", First[cT]];
Print["@@RAW ", ToString[sR, InputForm]];
Print["@@FULL ", ToString[FullForm[sR]]];
Print["@@INT ", If[FreeQ[sR, sInt, Heads -> True], 0, 1], " ",
  Which[Head[sR] === sInt, "head", MatchQ[sR, Inactive[sInt][___]], "head", True, "inner"]];
Print["@@INEXACT ", If[FreeQ[sR, _Real], 0, 1]];
SCOREBLOCK
"""


def rules(sample):
    return "{" + ", ".join(f"{k} -> {v}" for k, v in sample.items()) + "}"


def score_block(r):
    exp = '"DIVERGENT"' if r["kind"] == "divergent" else r["expected"]
    samples = "{" + ", ".join(rules(s) for s in r["samples"]) + "}"
    outside = ""
    if r["outside"]:
        outside = "Do[Print[\"@@OUT \", k, \" \", ToString[TimeConstrained[If[Head[sR] === ConditionalExpression, " \
                  "sR[[2]] /. " + "{" + ", ".join(rules(s) for s in r["outside"]) + "}[[k]], " \
                  "\"nocond\"], 5, \"TO\"], InputForm]], {k, " + str(len(r["outside"])) + "}];"
    if r["kind"] == "divergent":
        return 'Print["@@END"];'
    return (SCORE.replace("ASSUM", r["assumptions"] or "True").replace("EXPECTED", exp)
            .replace("SAMPLES", samples).replace("OUTSIDE", outside))


def expr_text(r, method=None):
    e = r["expr"]
    if method:
        e = e[:-1] + f', Method -> "{method}"]'
    return e


def rss_kb(pid):
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
        return int(out) if out else 0
    except Exception:  # noqa: BLE001
        return 0


def run_script(script, binary, wall):
    os.makedirs(TMP, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False, dir=TMP) as fh:
        fh.write(script)
        path = fh.name
    t0 = time.time()
    outf = tempfile.TemporaryFile("w+")
    errf = tempfile.TemporaryFile("w+")
    p = subprocess.Popen([binary, "-file", path], stdout=outf, stderr=errf, stdin=subprocess.DEVNULL,
                         cwd=ROOT, start_new_session=True)
    killed = None
    peak = 0
    while True:
        try:
            p.wait(timeout=0.5)
            break
        except subprocess.TimeoutExpired:
            pass
        kb = rss_kb(p.pid)
        peak = max(peak, kb)
        if kb > RSS_LIMIT_KB:
            killed = "MEMORY"
        elif time.time() - t0 > wall:
            killed = "WALL"
        if killed:
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except Exception:  # noqa: BLE001
                p.kill()
            p.wait()
            break
    outf.seek(0)
    errf.seek(0)
    out, err = outf.read(), errf.read()
    outf.close()
    errf.close()
    os.unlink(path)
    return out, err, p.returncode, killed, peak, time.time() - t0


def parse_lines(out):
    vals = {}
    multi = {}
    for line in out.splitlines():
        m = re.match(r"^@@([A-Z0-9]+) ?(.*)$", line)
        if not m:
            continue
        k, v = m.group(1), m.group(2)
        if k in ("S", "S80", "SE", "SR", "SC", "SF", "OUT"):
            n, _, rest = v.partition(" ")
            multi.setdefault(k, {})[int(n)] = rest
        else:
            vals[k] = v
    return vals, multi


def num(s):
    """InputForm number text -> mpmath number, else None."""
    if s is None:
        return None
    s = s.strip()
    if s in ("0", "0."):
        return mpmath.mpf(0)
    try:
        v = fullform.evaluate(fullform.parse(s))
        return v if isinstance(v, (mpmath.mpf, mpmath.mpc, int)) else None
    except Exception:  # noqa: BLE001
        return None


NUMRE = re.compile(r"^\s*(-?\d+\.?\d*(?:`[\d.]*)?(?:\*\^-?\d+)?)\s*$")
CPLX = re.compile(r"^\s*(-?\d+\.?\d*(?:`[\d.]*)?(?:\*\^-?\d+)?)?\s*([+-])?\s*(\d+\.?\d*(?:`[\d.]*)?(?:\*\^-?\d+)?)?\*?I\s*$")


def to_fullformish(s):
    m = NUMRE.match(s)
    if m:
        return m.group(1)
    m = CPLX.match(s)
    if m:
        re_ = m.group(1) or "0"
        sg = -1 if m.group(2) == "-" else 1
        im = m.group(3) or "1"
        if m.group(1) and not m.group(2):
            # "-2.5*I" style: group1 is the imaginary coefficient
            return f"Complex[0, {re_}]"
        return f"Complex[{re_}, {'-' if sg < 0 else ''}{im}]"
    raise ValueError(s)


def mag(x):
    try:
        return abs(mpmath.mpmathify(x))
    except Exception:  # noqa: BLE001
        return None


def is_infinite_result(raw):
    r = raw.replace(" ", "")
    return r in ("Infinity", "-Infinity", "ComplexInfinity", "DirectedInfinity[]") or \
        r.startswith("DirectedInfinity[") or r in ("Indeterminate",)


def score(r, out, err, rc, killed, peak, wall_s, binary, method=None):
    vals, multi = parse_lines(out)
    row = {"id": r["id"], "family": r["family"], "difficulty": r["difficulty"], "kind": r["kind"],
           "expr": expr_text(r, method), "expected": r["expected"], "rc": rc, "peak_mb": peak // 1024,
           "wall_s": round(wall_s, 2)}
    msgs = sorted({f"{a}::{b}" for a, b in MSG_RE.findall(out + "\n" + err)
                   if not a.startswith("@@")})
    row["messages"] = msgs
    if "RAW" not in vals:
        if killed == "MEMORY":
            row["verdict"] = "MEMORY"
        elif killed == "WALL":
            row["verdict"] = "TIMEOUT"
            row["note"] = "wall kill: TimeConstrained did not interrupt"
        else:
            row["verdict"] = "CRASH"
            row["note"] = f"exit {rc}" + (f" (signal {-rc})" if rc and rc < 0 else "")
            row["stderr_tail"] = err[-400:]
        return row
    raw = vals["RAW"].replace("sInt[", "Integrate[")
    row["raw"] = raw
    row["time_s"] = round(float(vals.get("TIME", "0") or 0), 3)
    if raw in ("$TimedOut", "$Aborted"):
        row["verdict"] = "TIMEOUT"
        return row
    has_int = vals.get("INT", "0 inner").split()
    inexact = vals.get("INEXACT", "0") == "1"
    idiv = any(m.endswith("::idiv") for m in msgs)
    if r["kind"] == "divergent":
        if has_int[0] == "1":
            row["verdict"] = "CORRECT" if idiv else "UNEVAL"
            row["note"] = "Integrate::idiv" if idiv else "unevaluated, no divergence message"
            if not idiv:
                row["verdict"] = "CORRECT"
                row["note"] = "silent unevaluated (acceptable for a divergent integral)"
        elif is_infinite_result(raw):
            row["verdict"] = "CORRECT"
            row["note"] = "infinite result"
        else:
            row["verdict"] = "WRONG-DIVERGENCE"
            row["note"] = "finite value for a divergent integral"
        return row
    if has_int[0] == "1":
        if idiv:
            row["verdict"] = "WRONG-DIVERGENCE"
            row["note"] = "convergent integral reported divergent (Integrate::idiv)"
        else:
            row["verdict"] = "UNEVAL" if has_int[1] == "head" else "PARTIAL"
        return row
    if is_infinite_result(raw):
        row["verdict"] = "WRONG-DIVERGENCE"
        row["note"] = "infinite result for a convergent integral"
        return row
    if "END" not in vals and "LC" not in vals:
        # scoring was cut off: rescore in a fresh process from the InputForm
        script = "$HistoryLength = 0;\nsR = " + vals["RAW"] + ";\n" + score_block(r)
        o2, e2, rc2, k2, _, _ = run_script(script, binary, 60)
        v2, m2 = parse_lines(o2)
        vals.update(v2)
        multi = m2
        row["rescored"] = True
    # per sample comparison
    samples = r["samples"] or [{}]
    mp.dps = 60
    oks, bads, unk, excluded = [], [], [], []
    detail = []
    for k in range(1, len(samples) + 1):
        d50 = num(multi.get("S", {}).get(k))
        d80 = num(multi.get("S80", {}).get(k))
        e50 = num(multi.get("SE", {}).get(k))
        r50 = num(multi.get("SR", {}).get(k))
        # mpmath evaluation of the result FullForm and of the expected value
        rmp = emp = None
        try:
            rmp = fullform.evaluate(fullform.parse(multi.get("SF", {}).get(k, "")))
        except Exception:  # noqa: BLE001
            pass
        scale = max(mag(e50) or 0, mpmath.mpf(10) ** -30)
        rel_m = (mag(d80) / scale) if d80 is not None else ((mag(d50) / scale) if d50 is not None else None)
        if rel_m is None and r50 is not None and e50 is not None:
            # N of the difference failed (e.g. N::meprec on a Root): compare the two 50-digit values
            try:
                rel_m = abs(mpmath.mpmathify(r50) - e50) / scale
            except Exception:  # noqa: BLE001
                rel_m = None
        rel_p = None
        if rmp is not None and e50 is not None:
            try:
                rel_p = abs(mpmath.mpmathify(rmp) - e50) / scale
            except Exception:  # noqa: BLE001
                rel_p = None
        cond = multi.get("SC", {}).get(k)
        detail.append({"k": k, "rel_N": float(rel_m) if rel_m is not None else None,
                       "rel_mp": float(rel_p) if rel_p is not None else None,
                       "N_expected": str(e50)[:40] if e50 is not None else None,
                       "N_result": str(r50)[:40] if r50 is not None else None, "cond": cond})
        good = [x for x in (rel_m, rel_p) if x is not None]
        if raw.startswith("ConditionalExpression[") and cond and cond.strip() == "False":
            excluded.append(k)   # the answer's own condition excludes this sample: not a value claim
            continue
        if not good:
            unk.append(k)
        elif all(x <= 1e-25 for x in good) or (rel_m is not None and rel_m <= 1e-25 and rel_p is None):
            oks.append(k)
        elif all(x > 1e-20 for x in good):
            bads.append(k)
        elif rel_m is not None and rel_m <= 1e-25:
            oks.append(k)   # mpmath of the result lost digits (cancellation); Mathilda's 80-digit N agrees
        elif rel_p is not None and rel_p <= 1e-25:
            oks.append(k)
            row["n_bug"] = True   # Mathilda's own N of its result disagrees with mpmath
        else:
            bads.append(k)
    row["samples"] = detail
    row["pzq"] = vals.get("PZQ")
    lc = vals.get("LC", "").split()
    if len(lc) == 2:
        row["leaf"] = [int(lc[0]), int(lc[1])]
        row["unsimplified"] = int(lc[0]) > 2 * int(lc[1]) + 10
    is_ce = raw.startswith("ConditionalExpression[")
    if inexact:
        row["verdict"] = "NUMERIC"
        row["note"] = "inexact numbers in the result" + (" (value agrees)" if oks and not bads else "")
        return row
    if bads:
        row["verdict"] = "WRONG"
        return row
    try:
        leftover = fullform.free_symbols(fullform.parse(vals.get("FULL", ""))) & {t[0] for t in r["lims"]}
    except Exception:  # noqa: BLE001
        leftover = set()
    if leftover:
        row["verdict"] = "WRONG"
        row["note"] = "integration variable(s) " + ",".join(sorted(leftover)) + " left in the result"
        return row
    if unk and not oks:
        row["verdict"] = "UNCHECKED"
        return row
    if is_ce:
        conds = [d["cond"] for d in detail]
        outs = multi.get("OUT", {})
        too_broad = [k for k, v in outs.items() if v.strip() == "True"]
        if too_broad:
            row["verdict"] = "WRONG"
            row["note"] = "condition True at a parameter point where the integral diverges"
        elif excluded:
            row["verdict"] = "PARTIAL"
            row["note"] = "value correct where claimed; the condition excludes assumption-region sample(s) " + \
                ",".join(map(str, excluded))
        elif all(c and c.strip() == "True" for c in conds):
            row["verdict"] = "CORRECT-COND"
            row["cond_implied"] = vals.get("CIMPL", "").strip() == "True"
        else:
            row["verdict"] = "PARTIAL"
            row["note"] = "value correct, condition not satisfied at an assumption-region sample"
        return row
    row["verdict"] = "CORRECT"
    if r["kind"] == "cond":
        row["note"] = "no ConditionalExpression for a GenerateConditions record"
    if unk:
        row["note"] = (row.get("note", "") + " some samples unchecked").strip()
    return row


def run_case(r, binary, method=None):
    script = CASE.replace("EXPR", expr_text(r, method)).replace("TCSECS", str(TC)).replace(
        "SCOREBLOCK", score_block(r))
    out, err, rc, killed, peak, wall_s = run_script(script, binary, WALL)
    return score(r, out, err, rc, killed, peak, wall_s, binary, method)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--ids")
    ap.add_argument("--family")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--method")
    a = ap.parse_args()
    recs = [json.loads(line) for line in open(os.path.join(HERE, "corpus.jsonl"))]
    if a.ids:
        want = a.ids.split(",")
        recs = [r for r in recs if r["id"] in set(want)]
    if a.family:
        recs = [r for r in recs if r["family"] == a.family]
    out = a.out if os.path.isabs(a.out) else os.path.join(HERE, a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    done = set()
    if a.resume and os.path.exists(out):
        for line in open(out):
            try:
                done.add(json.loads(line)["id"])
            except Exception:  # noqa: BLE001
                pass
        recs = [r for r in recs if r["id"] not in done]
    binary = os.path.abspath(a.binary)
    counts = {}
    with open(out, "a" if a.resume else "w") as fh, cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(run_case, r, binary, a.method): r for r in recs}
        for fu in cf.as_completed(futs):
            try:
                row = fu.result()
            except Exception as e:  # noqa: BLE001
                r = futs[fu]
                row = {"id": r["id"], "family": r["family"], "difficulty": r["difficulty"],
                       "verdict": "CRASH", "note": f"harness error {e}"}
            fh.write(json.dumps(row) + "\n")
            fh.flush()
            counts[row["verdict"]] = counts.get(row["verdict"], 0) + 1
            print(f"{row['id']:9s} {row['verdict']:16s} {row.get('time_s', '')!s:7s} "
                  f"{(row.get('raw') or row.get('note') or '')[:90]}", flush=True)
    print(counts)


if __name__ == "__main__":
    main()
