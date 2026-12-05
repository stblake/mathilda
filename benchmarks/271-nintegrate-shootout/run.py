#!/usr/bin/env python3.11
"""run.py -- runs benchmark 271 (the NIntegrate shootout): every case of
corpus.jsonl in Mathilda, scipy, mpmath, Maxima and the Wolfram kernel, and
writes one JSON line per (case, system).

    /usr/local/bin/python3.11 benchmarks/271-nintegrate-shootout/run.py \\
        --binary ./Mathilda --out results/v0.7005.jsonl
    ... run.py --systems mathilda --cases S01,O03 --out results/probe.jsonl
    ... run.py --systems mathilda --reuse results/baseline_v0.7005.jsonl --out results/new.jsonl

--reuse copies the rows of every system NOT being run from an earlier results
file, so a new Mathilda build is re-measured in a few minutes and the report
still has all five columns.

Process model.  One process per (case, system), under `gtimeout -s KILL` and a
resident-memory cap on the process group (polled; macOS does not enforce
RLIMIT_AS).  Inside the process the integral is evaluated once (the warm-up:
its value and its messages are what is recorded), timed once more, and then,
if that call took under 0.3 s, timed as 3 batches of n calls (n chosen so a
batch takes about 0.1 s, at most 2000) -- the reported time is the best batch
mean.  A call of 0.3 s or more is reported as that single timed call.  Startup,
parsing and imports are never timed.  The timed repeats run under Quiet (Wolfram
and Mathilda) or with warnings ignored (Python), so message printing is not
counted.

Status per row:
    OK           digits >= 6 (machine) or >= WP/2 (WorkingPrecision cases)
    INACCURATE   2 <= digits below that threshold
    WRONG        fewer than 2 correct digits (relative error > 1%)
    UNSUPPORTED  the system has no routine for the case (no command line)
    N/A          the column is not run for this case (mpmath above 2-D)
    TIMEOUT      killed by gtimeout before a value was printed
    MEMOUT       killed at the RSS cap
    ERROR        the system answered with an error or a non-number (kept in `value`)
    UNAVAILABLE  the system could not be started at all (e.g. no kernel licence)

Each row: id, group, system, status, value (the printed answer, full
precision), digits (-log10 of the relative error against the corpus reference,
absolute when the reference is 0; capped at 16 machine / WP), time_s (best,
per call), n_repeats, warm_s (first call), messages (Head::tag, warning class,
QUADPACK ier), method (the routine), wall_s (the whole process), note.

Timing runs are best serial: --jobs N runs up to N *systems* concurrently,
each system's cases still one at a time (Wolfram always one kernel at a time).
"""
import argparse
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import mpmath

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CORPUS = os.path.join(HERE, "corpus.jsonl")
PY = os.environ.get("BENCH_PYTHON", "/usr/local/bin/python3.11")
MAXIMA = os.environ.get("MAXIMA", "/usr/local/bin/maxima")
WOLFRAM = os.environ.get("WOLFRAMSCRIPT", "/Applications/Mathematica.app/Contents/MacOS/wolframscript")
GTIMEOUT = shutil.which("gtimeout") or "/usr/local/bin/gtimeout"
SYSTEMS = ["mathilda", "scipy", "mpmath", "maxima", "wolfram"]
TIMEOUT = {"mathilda": 90, "scipy": 90, "mpmath": 90, "maxima": 90, "wolfram": 150}

# --------------------------------------------------------------- scripts per system
# Mathilda and the Wolfram kernel share one script: EXPR is substituted verbatim.
WL_SCRIPT = r"""$HistoryLength = 0;
bw = First[AbsoluteTiming[br = EXPR;]];
Print["@@VAL ", ToString[br, InputForm]];
Print["@@WARM ", Round[10^9 bw]];
bt1 = First[AbsoluteTiming[Quiet[EXPR];]];
If[bt1 < 0.3,
  bn = Max[1, Min[2000, Ceiling[0.1/Max[bt1, 10.^-6]]]];
  bbest = Min[Table[First[AbsoluteTiming[Quiet[Do[EXPR, {bn}]]]]/bn, {3}]],
  bn = 1; bbest = bt1];
Print["@@TIME ", Round[10^9 bbest], " ", bn];
"""

PY_PRELUDE_SCIPY = r"""
import sys, time, math, cmath, warnings
from math import *
import numpy as np
import scipy.special as sp
from scipy.integrate import quad, dblquad, tplquad, nquad
from scipy.stats import qmc
inf = float("inf")

def contour(f, pts):
    # a polygonal contour: each segment z(t) = a + t (b - a), t in [0, 1]
    s = 0j
    for a, b in zip(pts[:-1], pts[1:]):
        a, b = complex(a), complex(b)
        s += quad(lambda t: f(a + t * (b - a)) * (b - a), 0, 1, complex_func=True)[0]
    return s

def sobol(g, d, m):
    X = qmc.Sobol(d, scramble=True, seed=271).random_base2(m)
    return float(np.mean(g(X)))

def run():
    return EXPR

def fmt(v):
    return repr(complex(v)) if isinstance(v, complex) else repr(float(v))
"""

PY_PRELUDE_MPMATH = r"""
import sys, time, warnings
from mpmath import *
mp.dps = DPS

def run():
    return EXPR

def fmt(v):
    if isinstance(v, mpc) and v.imag != 0:
        return "(" + nstr(v.real, DPS + 3) + ")+(" + nstr(v.imag, DPS + 3) + ")*I"
    if isinstance(v, mpc):
        v = v.real
    return nstr(v, DPS + 3)
"""

PY_TIMING = r"""
msgs = set()
with warnings.catch_warnings(record=True) as W:
    warnings.simplefilter("always")
    t0 = time.perf_counter()
    v = run()
    w = time.perf_counter() - t0
    for x in W:
        txt = str(x.message).strip().splitlines()
        msgs.add(type(x.message).__name__ + ": " + (txt[0][:90] if txt else ""))
print("@@VAL", fmt(v), flush=True)
print("@@WARM", int(w * 1e9), flush=True)
for m_ in sorted(msgs):
    print("@@MSG", m_, flush=True)
warnings.simplefilter("ignore")
t0 = time.perf_counter(); run(); t1 = time.perf_counter() - t0
if t1 < 0.3:
    n = max(1, min(2000, int(math.ceil(0.1 / max(t1, 1e-6)))))
    best = 1e99
    for _ in range(3):
        t0 = time.perf_counter()
        for _ in range(n):
            run()
        best = min(best, (time.perf_counter() - t0) / n)
else:
    n, best = 1, t1
print("@@TIME", int(best * 1e9), n, flush=True)
"""

MAXIMA_SCRIPT = r"""display2d:false$ ratprint:false$ load(brmbrg)$ IER:0$
Q(r) := (if listp(r) and length(r) = 4 then (if r[4] # 0 then IER: max(IER, r[4]), r[1]) else error("quad failed", r))$
fpprec: FPPREC$ brombergtol: 10b0^(-TOL)$ brombergabs: 0b0$ brombergit: 16$
PRE
t0: elapsed_real_time()$ rr: errcatch(EXPR)$ bw: elapsed_real_time() - t0$
if rr = [] then print("@@ERR") else print("@@VAL", string(rectform(first(rr))))$
print("@@IER", IER)$ print("@@WARM", round(bw*10^9))$
t0: elapsed_real_time()$ errcatch(EXPR)$ bt1: elapsed_real_time() - t0$
if bt1 < 0.3 then (bn: max(1, min(2000, ceiling(0.1/max(bt1, 1e-6)))), bbest: 1e10, for k thru 3 do (t0: elapsed_real_time(), for i thru bn do errcatch(EXPR), bbest: min(bbest, (elapsed_real_time() - t0)/bn))) else (bn: 1, bbest: bt1)$
print("@@TIME", round(bbest*10^9), bn)$
"""

MSG_RE = re.compile(r"\b([A-Z$][A-Za-z0-9$`]*)::([A-Za-z][A-Za-z0-9]*)\b")


# --------------------------------------------------------------- process runner
def _rss_kb(pgid):
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-g", str(pgid)], capture_output=True, text=True).stdout
        return sum(int(x) for x in out.split() if x.strip().isdigit())
    except Exception:  # noqa: BLE001
        return 0


def run_proc(cmd, timeout, rss_gb, cwd=ROOT, env=None):
    """Run cmd under gtimeout -s KILL in its own process group; poll the group's RSS.
    Returns (stdout, stderr, status) with status in {"done", "timeout", "memout"}."""
    full = [GTIMEOUT, "-s", "KILL", str(timeout)] + cmd
    t0 = time.time()
    with tempfile.TemporaryFile("w+") as fo, tempfile.TemporaryFile("w+") as fe:
        p = subprocess.Popen(full, stdout=fo, stderr=fe, stdin=subprocess.DEVNULL, cwd=cwd, env=env,
                             start_new_session=True, text=True)
        status = "done"
        while True:
            try:
                p.wait(timeout=0.5)
                break
            except subprocess.TimeoutExpired:
                if _rss_kb(p.pid) > rss_gb * 1024 * 1024:
                    status = "memout"
                    os.killpg(p.pid, signal.SIGKILL)
                    p.wait()
                    break
                if time.time() - t0 > timeout + 30:
                    os.killpg(p.pid, signal.SIGKILL)
                    p.wait()
                    status = "timeout"
                    break
        if status == "done" and p.returncode in (124, 137, -9):
            status = "timeout"
        fo.seek(0)
        fe.seek(0)
        return fo.read(), fe.read(), status, time.time() - t0


# --------------------------------------------------------------- value parsing / scoring
mpmath.mp.dps = 120
NUM_RE = re.compile(r"(?<![A-Za-z_\d.])(\d+\.\d*|\.\d+|\d+)([eE][-+]?\d+)?")


def parse_value(s):
    """Any system's printed real/complex number -> mpmath mpc; None if not a number."""
    s = s.strip()
    if not s:
        return None
    if not s.startswith("Complex[") and re.search(r"[A-Za-z_]{2,}|\[", s.replace("%i", "I")):
        return None        # unevaluated NIntegrate[..], $Aborted, Indeterminate, nan, inf, quad_qags(..)
    m = re.fullmatch(r"Complex\[(.*),(.*)\]", s)
    if m:
        a, b = parse_value(m.group(1)), parse_value(m.group(2))
        return None if a is None or b is None else mpmath.mpc(a.real, b.real)
    s = re.sub(r"`[\d.]*", "", s)               # precision marks  1.23`30.
    s = s.replace("*^", "e")
    s = re.sub(r"(\d)[bB]([-+]?\d+)", r"\1e\2", s)    # Maxima bigfloat 1.2b-5
    s = s.replace("%i", "I")
    if re.fullmatch(r"\(?[-+0-9.eE]+[-+][0-9.eE]*j\)?|[-+0-9.eE]*j", s):  # Python complex repr
        try:
            return mpmath.mpc(complex(s))
        except ValueError:
            pass
    s = s.replace("^", "**")
    s = NUM_RE.sub(lambda m: f"mpf('{m.group(0)}')", s)
    try:
        v = eval(s, {"I": mpmath.mpc(0, 1), "mpf": mpmath.mpf, "__builtins__": {}})  # noqa: S307 -- trusted local output
        return mpmath.mpc(v)
    except Exception:  # noqa: BLE001
        return None


def ref_value(case):
    return mpmath.mpc(mpmath.mpf(case["ref"]), mpmath.mpf(case.get("ref_im", "0")))


def digits(case, v):
    cap = case["wp"] or 16
    r = ref_value(case)
    err = abs(v - r)
    scale = abs(r) if r != 0 else 1
    if err == 0:
        return float(cap)
    d = -float(mpmath.log10(err / scale))
    return round(max(min(d, cap), -99.0), 2) + 0.0


def classify(case, d):
    thr = (case["wp"] / 2) if case["wp"] else 6
    if d >= thr:
        return "OK"
    return "INACCURATE" if d >= 2 else "WRONG"


def harvest(out):
    vals = {}
    for line in out.splitlines():
        m = re.match(r"^@@(VAL|WARM|TIME|IER|ERR|MSG)\b ?(.*)$", line)
        if m:
            if m.group(1) == "MSG":
                vals.setdefault("MSG", []).append(m.group(2).strip())
            else:
                vals[m.group(1)] = m.group(2).strip()
    return vals


# --------------------------------------------------------------- per system
def mathilda_like(system, case, binary, tmpdir, timeout, rss_gb):
    expr = case.get("wolfram", case["expr"]) if system == "wolfram" else case["expr"]
    path = os.path.join(tmpdir, f"{system}_{case['id']}.m")
    with open(path, "w") as fh:
        fh.write(WL_SCRIPT.replace("EXPR", expr))
    cmd = [WOLFRAM, "-file", path] if system == "wolfram" else [binary, "-file", path]
    out, err, st, wall = run_proc(cmd, timeout, rss_gb)
    v = harvest(out)
    warm_part = out.split("@@WARM")[0] + "\n" + err
    msgs = sorted({f"{a}::{b}" for a, b in MSG_RE.findall(warm_part)})
    return v, msgs, st, wall, out + err


def python_like(system, case, tmpdir, timeout, rss_gb):
    if system == "scipy":
        src = PY_PRELUDE_SCIPY.replace("EXPR", case["scipy"]) + PY_TIMING
    else:
        dps = case["wp"] or 15
        src = PY_PRELUDE_MPMATH.replace("DPS", str(dps)).replace("EXPR", case["mpmath"]) + PY_TIMING
    path = os.path.join(tmpdir, f"{system}_{case['id']}.py")
    with open(path, "w") as fh:
        fh.write(src)
    out, err, st, wall = run_proc([PY, "-I", path], timeout, rss_gb, cwd=tmpdir)
    v = harvest(out)
    msgs = v.get("MSG", [])
    if "@@VAL" not in out and err.strip():
        tail = [ln for ln in err.strip().splitlines() if ln.strip()]
        v["ERR"] = tail[-1][:200] if tail else "error"
    return v, msgs, st, wall, out + err


def maxima_run(case, tmpdir, timeout, rss_gb):
    wp = case["wp"] or 16
    src = (MAXIMA_SCRIPT.replace("FPPREC", str(wp + 10)).replace("TOL", str(wp))
           .replace("PRE", case.get("maxima_pre") or "").replace("EXPR", case["maxima"]))
    # Maxima echoes every input line of --batch-string; markers are matched at line start only
    out, err, st, wall = run_proc([MAXIMA, "--very-quiet", "--batch-string=" + src], timeout, rss_gb, cwd=tmpdir)
    v = harvest(out)
    warm_part = out.split("@@WARM")[0]
    msgs = []
    ier = v.get("IER", "0").strip()
    if ier and ier != "0":
        msgs.append(f"QUADPACK ier={ier}")
    for r_, n_ in re.findall(r"MESSAGE FROM ROUTINE (\w+).*?ERROR NUMBER = (\d+)", warm_part, re.S):
        msgs.append(f"{r_} error {n_}")
    if "ERR" in v or ("@@VAL" not in out and st == "done"):
        seg = out.split("rr:errcatch", 1)[-1].split("@@ERR", 1)[0]     # the timed call's output only
        lines = [ln.strip() for ln in seg.splitlines()[1:] if ln.strip() and not ln.startswith("@@")]
        errl = [ln for ln in lines if re.search(r"error|not a float|undefined|Unable|failed|signalled", ln, re.I)]
        v["ERR"] = (errl[0] if errl else (lines[-1] if lines else "error"))[:200]
    return v, sorted(set(msgs)), st, wall, out + err


def run_one(system, case, args, tmpdir):
    rec = {"id": case["id"], "group": case["group"], "system": system, "status": None, "value": "",
           "digits": None, "time_s": None, "n_repeats": 0, "warm_s": None, "messages": [], "method": "",
           "wall_s": None, "note": ""}
    if system == "scipy":
        rec["method"] = case.get("scipy_method", "")
        if not case.get("scipy"):
            rec["status"] = "UNSUPPORTED"
            rec["note"] = "machine precision only" if case["wp"] else "no routine"
            return rec
    elif system == "mpmath":
        rec["method"] = "mp.quad / mp.quadosc (tanh-sinh)"
        if not case.get("mpmath"):
            rec["status"] = "N/A"
            rec["note"] = "not run (above 2-D, or a kink/peak without break points)"
            return rec
    elif system == "maxima":
        rec["method"] = case.get("maxima_method", "")
        if not case.get("maxima"):
            rec["status"] = "UNSUPPORTED"
            rec["note"] = "no Maxima routine for this case"
            return rec
    elif system == "mathilda":
        rec["method"] = "NIntegrate (Automatic)"
    elif system == "wolfram":
        rec["method"] = "NIntegrate (Automatic)"

    t = args.timeout or TIMEOUT[system]
    if system in ("mathilda", "wolfram"):
        v, msgs, st, wall, raw = mathilda_like(system, case, args.binary, tmpdir, t, args.rss_gb)
    elif system in ("scipy", "mpmath"):
        v, msgs, st, wall, raw = python_like(system, case, tmpdir, t, args.rss_gb)
    else:
        v, msgs, st, wall, raw = maxima_run(case, tmpdir, t, args.rss_gb)
    rec["wall_s"] = round(wall, 3)
    rec["messages"] = msgs
    if "VAL" in v:
        rec["value"] = v["VAL"]
    if "WARM" in v:
        try:
            rec["warm_s"] = float(v["WARM"]) / 1e9
        except ValueError:
            pass
    if "TIME" in v:
        parts = v["TIME"].split()
        try:
            rec["time_s"] = float(parts[0]) / 1e9
            rec["n_repeats"] = int(float(parts[1]))
        except (ValueError, IndexError):
            pass
    if rec["time_s"] is None and rec["warm_s"] is not None:
        rec["time_s"] = rec["warm_s"]
        rec["note"] = "time from the first call (the timing loop did not finish)"
    if "VAL" not in v:
        if st == "memout":
            rec["status"] = "MEMOUT"
        elif st == "timeout":
            rec["status"] = "TIMEOUT"
        elif system == "wolfram" and re.search(r"licen[cs]e|activat|Unable to (start|launch)", raw, re.I):
            rec["status"] = "UNAVAILABLE"
            rec["note"] = raw.strip()[-200:]
        else:
            rec["status"] = "ERROR"
            rec["value"] = v.get("ERR", raw.strip()[-200:])
        rec["time_s"] = None
        return rec
    num = parse_value(rec["value"])
    if num is None:
        rec["status"] = "ERROR"
        rec["note"] = (rec["note"] + "; " if rec["note"] else "") + "not a number"
        return rec
    rec["digits"] = digits(case, num)
    rec["status"] = classify(case, rec["digits"])
    return rec


# --------------------------------------------------------------- driver
def load_corpus(ids=None, groups=None):
    out = []
    for line in open(CORPUS):
        c = json.loads(line)
        if ids and c["id"] not in ids:
            continue
        if groups and c["id"][0] not in groups and c["group"] not in groups:
            continue
        out.append(c)
    return out


def version(system, binary):
    try:
        if system == "mathilda":
            return subprocess.run([binary, "-v"], capture_output=True, text=True, timeout=60).stdout.splitlines()[0].split(" (")[0]
        if system == "scipy":
            return "scipy " + subprocess.run([PY, "-c", "import scipy; print(scipy.__version__)"], capture_output=True, text=True, timeout=60).stdout.strip()
        if system == "mpmath":
            return "mpmath " + subprocess.run([PY, "-c", "import mpmath; print(mpmath.__version__)"], capture_output=True, text=True, timeout=60).stdout.strip()
        if system == "maxima":
            return subprocess.run([MAXIMA, "--version"], capture_output=True, text=True, timeout=60).stdout.strip()
        if system == "wolfram":
            o = subprocess.run([GTIMEOUT, "-s", "KILL", "120", WOLFRAM, "-code", "$Version"], capture_output=True,
                               text=True, timeout=130).stdout.strip()
            return ("Wolfram " + o.split(" for ")[0]) if o else ""
    except Exception:  # noqa: BLE001
        return ""
    return ""


def _here(p):
    return p if os.path.isabs(p) or os.path.exists(p) else os.path.join(HERE, p)


def rescore(src, out):
    """Re-score stored values against the current corpus references (after gen_corpus.py changed them)."""
    C = {c["id"]: c for c in load_corpus()}
    lines = []
    for line in open(src):
        r = json.loads(line)
        if not r.get("meta") and r["id"] in C and r["status"] in ("OK", "INACCURATE", "WRONG"):
            v = parse_value(r["value"])
            if v is not None:
                r["digits"] = digits(C[r["id"]], v)
                r["status"] = classify(C[r["id"]], r["digits"])
        lines.append(json.dumps(r))
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"rescored {src} -> {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--systems", default=",".join(SYSTEMS), help="comma list of " + ",".join(SYSTEMS))
    ap.add_argument("--cases", default="", help="comma list of case ids (default all)")
    ap.add_argument("--groups", default="", help="comma list of group letters (S,E,C,I,O,P,X,V,B,D,M,H,R,G,W)")
    ap.add_argument("--binary", default=os.path.join(ROOT, "Mathilda"), help="Mathilda binary (default ./Mathilda at repo root)")
    ap.add_argument("--out", default=os.path.join(HERE, "results", "run.jsonl"),
                    help="results JSONL (relative paths are taken from this benchmark's folder)")
    ap.add_argument("--reuse", default="", help="copy rows of systems not run from this earlier results file")
    ap.add_argument("--update", default="", help="start from this results file and replace only the (case, system) rows run now")
    ap.add_argument("--rescore", default="", help="recompute digits/status of this results file against the current corpus (no runs); writes --out")
    ap.add_argument("--jobs", "-j", type=int, default=1, help="systems run concurrently (<= 4; cases within a system are serial)")
    ap.add_argument("--timeout", type=int, default=0, help="per-process seconds (default per system: %s)" % TIMEOUT)
    ap.add_argument("--rss-gb", type=float, default=3.0, help="resident-memory cap per process group")
    args = ap.parse_args()
    args.binary = os.path.abspath(args.binary)
    out = args.out if os.path.isabs(args.out) else os.path.join(HERE, args.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if args.rescore:
        return rescore(_here(args.rescore), out)
    systems = [s for s in args.systems.split(",") if s]
    for s in systems:
        if s not in SYSTEMS:
            sys.exit(f"unknown system {s}")
    cases = load_corpus(set(filter(None, args.cases.split(","))), set(filter(None, args.groups.split(","))))
    if not cases:
        sys.exit("no cases selected")
    tmpdir = tempfile.mkdtemp(prefix="b271-")
    meta = {"meta": True, "date": time.strftime("%Y-%m-%d %H:%M"), "binary": args.binary,
            "versions": {s: version(s, args.binary) for s in systems}, "jobs": args.jobs,
            "cases": len(cases), "systems": systems}
    if "wolfram" in systems and not meta["versions"].get("wolfram"):
        print("wolfram kernel did not answer $Version: column UNAVAILABLE", file=sys.stderr)
    rows = []
    lock = threading.Lock()

    def sysrun(s):
        unavailable = s == "wolfram" and not meta["versions"].get("wolfram")
        for c in cases:
            if unavailable:
                r = {"id": c["id"], "group": c["group"], "system": s, "status": "UNAVAILABLE", "value": "",
                     "digits": None, "time_s": None, "n_repeats": 0, "warm_s": None, "messages": [],
                     "method": "", "wall_s": None, "note": "kernel did not start"}
            else:
                r = run_one(s, c, args, tmpdir)
            with lock:
                rows.append(r)
                t = f"{r['time_s']:.3g}s" if r["time_s"] is not None else "-"
                print(f"{s:9s} {c['id']:4s} {r['status']:11s} {t:>10s} d={r['digits']} {';'.join(r['messages'])[:60]}",
                      flush=True)

    with ThreadPoolExecutor(max_workers=max(1, min(args.jobs, 4))) as ex:
        list(ex.map(sysrun, systems))
    if args.reuse:
        src = args.reuse if os.path.isabs(args.reuse) else os.path.join(HERE, args.reuse)
        ids = {c["id"] for c in cases}
        for line in open(src):
            r = json.loads(line)
            if r.get("meta"):
                for s, v in r.get("versions", {}).items():
                    if s not in systems:
                        meta["versions"][s] = v + " (reused)"
                continue
            if r["system"] not in systems and r["id"] in ids:
                rows.append(r)
    if args.update:
        done = {(r["id"], r["system"]) for r in rows}
        for line in open(_here(args.update)):
            r = json.loads(line)
            if r.get("meta"):
                # keep the original run's meta; record this partial rerun under "updates"
                upd = {"date": meta["date"], "systems": systems, "cases": [c["id"] for c in cases],
                       "versions": meta["versions"]}
                meta = dict(r)
                meta.setdefault("updates", []).append(upd)
                meta["versions"] = dict(r.get("versions", {}), **upd["versions"])
                continue
            if (r["id"], r["system"]) not in done:
                rows.append(r)
        cases = load_corpus()
    order = {c["id"]: i for i, c in enumerate(cases)}
    rows.sort(key=lambda r: (order[r["id"]], SYSTEMS.index(r["system"])))
    with open(out, "w") as fh:
        fh.write(json.dumps(meta) + "\n")
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    shutil.rmtree(tmpdir, ignore_errors=True)
    print(f"{len(rows)} rows -> {out}")


if __name__ == "__main__":
    main()
