#!/usr/bin/env python3
"""Experiment 273: GroebnerBasis against grobx on grobx's whole benchmark corpus.

    python3 fetch.py                                   # once: corpus + manifest
    GB_PY=venv/bin/python python3 run.py               # the timed run (resumable)
    GB_PY=venv/bin/python python3 run.py --correctness # short timeouts, agreement only
    python3 table.py results/raw.jsonl                 # tables

Options (see --help): --only REGEX (matched against "set/family/id"),
--sets tuning,holdout,..., --systems mathilda,grobx,grobx-exact,m2[,m2-f4],
--timeout S (default 600), --reps N, --max-published S, --mem-gb G,
--shard K/N, --out FILE, --force, --dry-run.

The instances are grobx's own files (data/corpus/, msolve's input format), so
every program gets exactly grobx's input.  Mathilda gets the same polynomials
with the variables renamed v1..vn in the file's order (the corpus uses names
such as C, D, E, I, N and x_1 that Mathilda would read as builtins or
patterns); the order is grevlex with the first variable largest, as in
msolve's format.

Timing, as in experiment 272: one thread (MATHILDA_MP_THREADS=1, grobx
threads=1), a fresh process per run after a warm-up call on a two-variable
system.  Mathilda: AbsoluteTiming around GroebnerBasis (the parse of the
input is not timed).  grobx: time.perf_counter around grobx.groebner(text),
which includes its parse and formatting, as grobx.com's own figures do.
Best of --reps runs (default 3); one run once a run passes 5 s.

Limits: a run that passes --timeout is TIMEOUT.  Mathilda's call runs inside
TimeConstrained[..., timeout], and every process is also killed from here at
timeout + slack (slack covers Mathilda's parse of the larger inputs).  A
process whose resident set passes --mem-gb is killed and recorded as OOM.
Every child runs in its own session and is killed with its process group.

Macaulay2 (system m2): `gens gb I` in QQ[v1..vn] or ZZ/p[v1..vn] with
MonomialOrder => GRevLex, allowableThreads = 1, `M2 --script`, timed by
elapsedTiming around the gb call alone (startup and parse excluded).  m2-f4,
not run by default: groebnerBasis(I, Strategy => "F4"), GF(p) only.

Correctness: every finished basis is normalised -- each element divided by
the coefficient of its largest exponent tuple, coefficients reduced mod p
over GF(p) -- and the normalised set is hashed (sha256 of the sorted
canonical element strings).  A reduced basis is unique for the order, so
equal digests are the whole check.  The digest is stored with the run, so a
resumed run compares against systems measured in an earlier session;
table.py does the comparison (reference: grobx checker=0 where it finished,
else grobx's default).

Output: one JSON line per (instance, system), appended to --out.  A row
already in --out is skipped unless --force, so an interrupted run resumes
where it stopped.
"""
import argparse
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from fractions import Fraction

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)       # lifted bases over Q have 10^4-digit coefficients

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(HERE, "data")
CORPUS = os.path.join(DATA, "corpus", "grobx-corpus")
MCACHE = os.path.join(DATA, "m")
MATHILDA = os.environ.get("MATHILDA", os.path.join(ROOT, "Mathilda"))
GB_PY = os.environ.get("GB_PY", os.path.join(HERE, "venv", "bin", "python"))
SYSTEMS = ("mathilda", "grobx", "grobx-exact", "m2", "m2-f4")
M2 = os.environ.get("M2", "/usr/local/bin/M2")


# ---------------------------------------------------------------- instances

def load_manifest():
    with open(os.path.join(DATA, "instances.json")) as fh:
        return json.load(fh)["instances"]


def published_grobx(e):
    """grobx 0.202's published one-thread time; else its 8-thread time; else
    the newest older version's one-thread time (31 instances lack the first).
    Returns (seconds or None, which, timed_out)."""
    pub = e.get("published", {})
    g = pub.get("grobx", {})
    for th, tag in (("1", "t1"), ("8", "t8")):
        if th in g:
            r = g[th]
            return r.get("seconds"), tag, bool(r.get("timeout"))
    for k in sorted(pub, reverse=True):
        if k.startswith("grobx ") and "1" in pub[k]:
            r = pub[k]["1"]
            return r.get("seconds"), k.split()[1] + " t1", bool(r.get("timeout"))
    return None, None, False


def read_ms(e):
    with open(os.path.join(CORPUS, e["file"])) as fh:
        text = fh.read()
    head, char, body = text.split("\n", 2)
    xs = [v.strip() for v in head.split(",")]
    return text, xs, int(char), body


IDENT = re.compile(r"[A-Za-z][A-Za-z0-9_]*")


def mathilda_input(e):
    """The instance as a Mathilda file (cached): `vars` and `sys`, with the
    variables renamed v1..vn."""
    os.makedirs(MCACHE, exist_ok=True)
    path = os.path.join(MCACHE, e["id"] + ".m")
    src = os.path.join(CORPUS, e["file"])
    if os.path.exists(path) and os.path.getmtime(path) >= os.path.getmtime(src):
        return path
    _, xs, _, body = read_ms(e)
    ren = {v: "v%d" % (i + 1) for i, v in enumerate(xs)}
    body = IDENT.sub(lambda m: ren[m.group(0)], body).strip().rstrip(",")
    with open(path + ".part", "w") as fh:
        fh.write("vars = {%s};\n" % ", ".join(ren[v] for v in xs))
        fh.write("sys = {%s};\n" % body)
    os.replace(path + ".part", path)
    return path


# ---------------------------------------------------------------- normalising

TERM = re.compile(r"([+-]?)([^+-]+)")


def parse_text(poly, xs):
    """'x1^2-3/2*x2*x3+5' -> {exponent tuple: Fraction}."""
    idx = {v: i for i, v in enumerate(xs)}
    out = {}
    s = poly.replace(" ", "").replace("\n", "")
    for sign, body in TERM.findall(s):
        c = Fraction(1)
        e = [0] * len(xs)
        for f in body.split("*"):
            if not f:
                continue
            if f[0].isdigit():
                c *= Fraction(f)
            else:
                v, _, k = f.partition("^")
                e[idx[v]] += int(k) if k else 1
        if sign == "-":
            c = -c
        out[tuple(e)] = out.get(tuple(e), 0) + c
    return {k: v for k, v in out.items() if v}


def split_basis(text):
    t = text.strip()
    if t.startswith("["):
        t = t[1:]
    t = t.rstrip(":").rstrip()
    if t.endswith("]"):
        t = t[:-1]
    return [q for q in t.split(",") if q.strip()]


def digest(basis, p):
    """A list of {exp: coeff} -> (sha256 of the normalised set, its size)."""
    out = set()
    for d in basis:
        if p:
            d = {k: int(Fraction(v).numerator * pow(Fraction(v).denominator, -1, p)) % p
                 for k, v in d.items()}
            d = {k: v for k, v in d.items() if v}
            if not d:
                continue
            inv = pow(d[max(d)], -1, p)
            d = {k: v * inv % p for k, v in d.items()}
        else:
            d = {k: Fraction(v) for k, v in d.items() if v}
            if not d:
                continue
            lead = d[max(d)]
            d = {k: v / lead for k, v in d.items()}
        out.add(";".join("%s:%s" % (",".join(map(str, k)), v) for k, v in sorted(d.items())))
    h = hashlib.sha256("\n".join(sorted(out)).encode()).hexdigest()
    return h[:32], len(out)


# ---------------------------------------------------------------- processes

def rss_kb(pid):
    """Resident set of the process group led by pid (kilobytes)."""
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-g", str(pid)],
                             capture_output=True, text=True, timeout=5).stdout
        return sum(int(x) for x in out.split() if x.isdigit())
    except Exception:
        return 0


def run_proc(cmd, limit, mem_kb, cwd=None, env=None, stdin=None):
    """Run cmd in its own session; kill its group past `limit` wall seconds or
    `mem_kb` resident.  Returns (status, stdout, stderr, peak_kb) with status
    'ok', 'TIMEOUT', 'OOM' or 'EXIT <code>'."""
    with tempfile.TemporaryFile() as fo, tempfile.TemporaryFile() as fe:
        p = subprocess.Popen(cmd, stdout=fo, stderr=fe, cwd=cwd, env=env,
                             stdin=subprocess.PIPE if stdin is not None else subprocess.DEVNULL,
                             start_new_session=True)
        if stdin is not None:
            p.stdin.write(stdin.encode())
            p.stdin.close()
        t0 = time.monotonic()
        status, peak, wait = None, 0, 0.05
        try:
            while True:
                try:
                    p.wait(timeout=wait)
                    break
                except subprocess.TimeoutExpired:
                    pass
                wait = min(1.0, wait * 1.5)
                if time.monotonic() - t0 > limit:
                    status = "TIMEOUT"
                    break
                r = rss_kb(p.pid)
                peak = max(peak, r)
                if mem_kb and r > mem_kb:
                    status = "OOM"
                    break
        finally:
            if p.poll() is None:
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                p.wait()
        fo.seek(0)
        fe.seek(0)
        out = fo.read().decode(errors="replace")
        err = fe.read().decode(errors="replace")
    if status is None:
        status = "ok" if p.returncode == 0 else "EXIT %d" % p.returncode
    return status, out, err, peak


def first_message(*texts):
    for t in texts:
        for line in t.splitlines():
            if "::" in line or "rror" in line:
                return line.strip()[:200]
    return None


# ---------------------------------------------------------------- runners

MSCRIPT = r"""
Get["%(input)s"];
GroebnerBasis[%(warm)s, MonomialOrder -> DegreeReverseLexicographic%(mod)s];
r = AbsoluteTiming[TimeConstrained[
      GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic%(mod)s],
      %(timeout)d]];
Which[
  r[[2]] === $Aborted, Print["TIMEOUT ", r[[1]]],
  Head[r[[2]]] =!= List, Print["UNEVAL ", r[[1]]],
  True,
    Print["TIME ", ToString[NumberForm[r[[1]], {12, 5}]]];
    Print["N ", Length[r[[2]]]];
    Scan[Print["B ", ToString[InputForm[CoefficientRules[#, vars]]]] &, r[[2]]]];
"""
BRULE = re.compile(r"\{([\d, ]+)\} -> (-?\d+(?:/\d+)?)")


def run_mathilda(e, a):
    p = e["prime"]
    mod = ", Modulus -> %d" % p if p else ""
    warm = ("{v1 + v2, v1 v2 - 1}, {v1, v2}" if e["nvars"] >= 2 else "{v1^2 - 1}, {v1}")
    with tempfile.TemporaryDirectory() as td:
        m = os.path.join(td, "case.m")
        with open(m, "w") as fh:
            fh.write(MSCRIPT % dict(input=mathilda_input(e), warm=warm, mod=mod,
                                    timeout=a.timeout))
        env = dict(os.environ, MATHILDA_MP_THREADS=str(a.threads))
        slack = 60 + e["bytes"] / 50e3        # parse + output of the larger inputs
        st, out, err, peak = run_proc([MATHILDA, "-file", m], a.timeout + slack,
                                      a.mem_gb * 2**20, cwd=ROOT, env=env)
    res = {"peak_mb": round(peak / 1024)}
    tm = re.search(r"^TIME (\S+)", out, re.M)
    if st != "ok" or not tm:
        if st == "ok" and re.search(r"^TIMEOUT", out, re.M):
            st = "TIMEOUT"
        elif st == "ok" and re.search(r"^UNEVAL", out, re.M):
            st = "UNEVAL"
        elif st == "ok":
            st = "ERR"
        res.update(status=st)
        msg = first_message(out, err)
        if msg:
            res["msg"] = msg
        return None, None, res
    t = float(tm.group(1))
    if t > a.timeout:
        res.update(status="TIMEOUT", over=t)
        return None, None, res
    basis = []
    for line in out.splitlines():
        if line.startswith("B "):
            basis.append({tuple(int(x) for x in ex.split(",")): Fraction(c)
                          for ex, c in BRULE.findall(line)})
    n = int(re.search(r"^N (\d+)", out, re.M).group(1))
    if n != len(basis):
        res.update(status="ERR", msg="printed %d of %d elements" % (len(basis), n))
        return None, None, res
    msg = first_message(out, err)
    if msg:
        res["msg"] = msg
    return t, digest(basis, p), res


GCHILD = r"""
import json, sys, time
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
import grobx
req = json.load(sys.stdin)
text = open(req["file"]).read()
p = req["p"]
kw = dict(threads=req["threads"], order="grevlex")
if req["checker"] is not None:
    kw["checker"] = req["checker"]
grobx.groebner("x,y\n%d\nx+y,\nx*y-1\n" % p, **kw)      # warm-up: one-time initialisation
ver = getattr(grobx, "__version__", "?")
t = time.perf_counter()
try:
    r = grobx.groebner(text, deadline=req["deadline_ms"], **kw)
except Exception as ex:                    # the deadline, or a refusal
    t = time.perf_counter() - t
    print(json.dumps({"time": t, "error": str(ex)[:200], "version": ver}))
    sys.exit(0)
t = time.perf_counter() - t
print(json.dumps({"time": t, "basis": r.basis, "version": ver}))
"""


def run_grobx(e, a, checker=None):
    _, xs, p, _ = read_ms(e)
    req = dict(file=os.path.join(CORPUS, e["file"]), p=p, threads=a.threads, checker=checker,
               deadline_ms=int(a.timeout * 1000))
    st, out, err, peak = run_proc([GB_PY, "-I", "-c", GCHILD], a.timeout + 10,
                                  a.mem_gb * 2**20, stdin=json.dumps(req))
    res = {"peak_mb": round(peak / 1024)}
    if st != "ok":
        res["status"] = st
        if err.strip():
            res["msg"] = err.strip().splitlines()[-1][:200]
        return None, None, res
    r = json.loads(out)
    res["version"] = r["version"]
    if "error" in r:
        timed_out = r["time"] >= 0.95 * a.timeout
        res.update(status="TIMEOUT" if timed_out else "ERR", msg=r["error"])
        return None, None, res
    if r["time"] > a.timeout:
        res.update(status="TIMEOUT", over=r["time"])
        return None, None, res
    basis = [parse_text(q, xs) for q in split_basis(r["basis"])]
    return r["time"], digest(basis, p), res


M2SCRIPT = r"""
allowableThreads = 1;
R = %(ring)s[%(vars)s, MonomialOrder => GRevLex];
I = ideal(%(warm)s);
%(call)s;
load "%(input)s";
r = elapsedTiming %(call)s;
print("TIME " | toString(r#0));
G = flatten entries r#1;
print("N " | toString(#G));
scan(G, g -> print("B " | toString g));
"""


def m2_input(e):
    """The instance as a Macaulay2 file (cached): `I = ideal(...)` in the
    variables v1..vn of the ring the driver script defines."""
    os.makedirs(MCACHE, exist_ok=True)
    path = os.path.join(MCACHE, e["id"] + ".m2")
    src = os.path.join(CORPUS, e["file"])
    if os.path.exists(path) and os.path.getmtime(path) >= os.path.getmtime(src):
        return path
    _, xs, _, body = read_ms(e)
    ren = {v: "v%d" % (i + 1) for i, v in enumerate(xs)}
    body = IDENT.sub(lambda m: ren[m.group(0)], body).strip().rstrip(",")
    with open(path + ".part", "w") as fh:
        fh.write("I = ideal(%s);\n" % body)
    os.replace(path + ".part", path)
    return path


def run_m2(e, a, f4=False):
    """Macaulay2's default engine: gens gb I over QQ or ZZ/p, GRevLex, one
    thread; elapsedTiming around the gb call alone.  f4: groebnerBasis(I,
    Strategy => "F4") (GF(p) only), grobx.com's "Macaulay2 F4" column."""
    p = e["prime"]
    n = e["nvars"]
    warm = "v1+v2, v1*v2-1" if n >= 2 else "v1^2-1"
    with tempfile.TemporaryDirectory() as td:
        m = os.path.join(td, "case.m2")
        with open(m, "w") as fh:
            fh.write(M2SCRIPT % dict(ring="ZZ/%d" % p if p else "QQ",
                                     vars=",".join("v%d" % (i + 1) for i in range(n)),
                                     warm=warm, input=m2_input(e),
                                     call='groebnerBasis(I, Strategy => "F4")' if f4
                                     else "gens gb I"))
        slack = 5 + e["bytes"] / 50e3        # startup + parse; M2 has no deadline of its own
        st, out, err, peak = run_proc([M2, "--script", m], a.timeout + slack,
                                      a.mem_gb * 2**20, cwd=td)
    res = {"peak_mb": round(peak / 1024)}
    tm = re.search(r"^TIME (\S+)", out, re.M)
    if st != "ok" or not tm:
        res["status"] = st if st != "ok" else "ERR"
        msg = first_message(err, out)
        if msg:
            res["msg"] = msg
        return None, None, res
    t = float(tm.group(1))
    if t > a.timeout:
        res.update(status="TIMEOUT", over=t)
        return None, None, res
    xs = ["v%d" % (i + 1) for i in range(n)]
    basis = [parse_text(line[2:], xs) for line in out.splitlines() if line.startswith("B ")]
    nn = int(re.search(r"^N (\d+)", out, re.M).group(1))
    if nn != len(basis):
        res.update(status="ERR", msg="printed %d of %d elements" % (len(basis), nn))
        return None, None, res
    return t, digest(basis, p), res


def m2_version():
    st, out, _, _ = run_proc([M2, "--script", "/dev/stdin"], 60, 0,
                             stdin='print version#"VERSION"\n')
    return out.strip() or "?"


def measure(fn, reps):
    """Best of `reps` fresh-process runs; one run once a run passes 5 s."""
    times, dg, res = [], None, {}
    for _ in range(reps):
        t, d, res = fn()
        if t is None:
            return times, dg, res
        times.append(t)
        if dg is not None and d != dg:
            res["unstable"] = True        # two runs disagree with each other
        dg = d
        if t > 5:
            break
    return times, dg, res


def mathilda_version():
    with tempfile.TemporaryDirectory() as td:
        m = os.path.join(td, "v.m")
        with open(m, "w") as fh:
            fh.write('Print[$Version]\n')
        st, out, _, _ = run_proc([MATHILDA, "-file", m], 60, 0, cwd=ROOT)
    return out.strip().splitlines()[-1].split(" (")[0] if out.strip() else "?"


# ---------------------------------------------------------------- driver

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--correctness", action="store_true",
                    help="agreement only: one run each, --timeout 30, --max-published 1, "
                         "out results/correctness.jsonl (each overridable)")
    ap.add_argument("--only", default=None, help="regex on 'set/family/id'")
    ap.add_argument("--sets", default=None, help="comma list of corpus sets (default: all)")
    ap.add_argument("--systems", default="mathilda,grobx,grobx-exact,m2",
                    help="comma list of %s" % ",".join(SYSTEMS))
    ap.add_argument("--timeout", type=int, default=None, help="seconds per run (default 600)")
    ap.add_argument("--reps", type=int, default=None, help="runs per row (default 3)")
    ap.add_argument("--max-published", type=float, default=None,
                    help="only instances grobx's published 1-thread time is below this")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--mem-gb", type=float, default=8.0, help="RSS cap per process")
    ap.add_argument("--out", default=None)
    ap.add_argument("--shard", default=None,
                    help="K/N: run only every N-th job, from the K-th (0-based), to split "
                         "the run over N concurrent processes (give each its own --out)")
    ap.add_argument("--force", action="store_true", help="re-run rows already in --out")
    ap.add_argument("--dry-run", action="store_true", help="list the jobs and exit")
    a = ap.parse_args()
    if a.correctness:
        a.timeout = 30 if a.timeout is None else a.timeout
        a.reps = 1 if a.reps is None else a.reps
        a.max_published = 1.0 if a.max_published is None else a.max_published
        a.out = a.out or os.path.join(HERE, "results", "correctness.jsonl")
    a.timeout = 600 if a.timeout is None else a.timeout
    a.reps = 3 if a.reps is None else a.reps
    a.out = a.out or os.path.join(HERE, "results", "raw.jsonl")
    systems = [s for s in a.systems.split(",") if s]
    for s in systems:
        if s not in SYSTEMS:
            ap.error("unknown system %r" % s)
    # the references first, so each Mathilda row can report agreement at once
    systems = [s for s in ("grobx-exact", "grobx", "mathilda", "m2", "m2-f4") if s in systems]
    if not os.path.isdir(CORPUS):
        sys.exit("no corpus: run python3 fetch.py first")

    jobs = []
    for e in load_manifest():
        key = "%s/%s/%s" % (e["set"], e["family"], e["id"])
        if a.only and not re.search(a.only, key):
            continue
        if a.sets and e["set"] not in a.sets.split(","):
            continue
        pt, _, pto = published_grobx(e)
        if a.max_published is not None and (pt is None or pto or pt >= a.max_published):
            continue
        jobs.append((pt if pt is not None else 1e9, e))
    jobs.sort(key=lambda j: (j[0], j[1]["id"]))   # fastest first: early rows cover the most cases
    if a.shard:
        k, n = (int(x) for x in a.shard.split("/"))
        jobs = jobs[k::n]

    done = set()
    if os.path.exists(a.out) and not a.force:
        for line in open(a.out):
            if line.strip():
                r = json.loads(line)
                done.add((r["id"], r["system"], r.get("threads", 1)))
    if a.dry_run:
        for pt, e in jobs:
            todo = [s for s in systems if (e["id"], s, a.threads) not in done
                    and not (s == "grobx-exact" and e["prime"])
                    and not (s == "m2-f4" and not e["prime"])]
            print("%-45s %-8s grobx-pub %-10s todo %s" % (e["id"], e["set"], "%.4g" % pt, ",".join(todo)))
        print("%d instances" % len(jobs))
        return

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    mver = mathilda_version() if "mathilda" in systems else None
    m2ver = ("Macaulay2 " + m2_version()) if any(s.startswith("m2") for s in systems) else None
    with open(a.out, "a") as fh:
        for pt, e in jobs:
            dig = {}
            for s in systems:
                if s == "grobx-exact" and e["prime"]:
                    continue                       # checker=0 is the Q column
                if s == "m2-f4" and not e["prime"]:
                    continue                       # M2's F4 is for finite fields
                if (e["id"], s, a.threads) in done:
                    continue
                if s == "mathilda":
                    fn = lambda: run_mathilda(e, a)
                elif s == "grobx":
                    fn = lambda: run_grobx(e, a)
                elif s == "m2":
                    fn = lambda: run_m2(e, a)
                elif s == "m2-f4":
                    fn = lambda: run_m2(e, a, f4=True)
                else:
                    fn = lambda: run_grobx(e, a, checker=0)
                load = os.getloadavg()[0]
                t0 = time.time()
                times, dg, res = measure(fn, a.reps)
                row = {"id": e["id"], "instance": e["instance"], "family": e["family"],
                       "set": e["set"], "prime": e["prime"], "system": s,
                       "threads": a.threads, "timeout": a.timeout,
                       "mode": "correctness" if a.correctness else "timed",
                       "status": "ok" if times else res.pop("status", "ERR"),
                       "time": min(times) if times else None, "times": times,
                       "published_grobx": pt if pt < 1e9 else None,
                       "load": round(load, 1), "wall": round(time.time() - t0, 2)}
                if times:
                    row["digest"], row["basis_len"] = dg
                if times and "status" in res:      # a later repetition failed
                    row["later_rep"] = res.pop("status")
                row.update(res)
                if s == "mathilda":
                    row["version"] = mver
                if s.startswith("m2"):
                    row["version"] = m2ver
                if dg is not None:
                    dig[s] = dg[0]
                ref = dig.get("grobx-exact") or dig.get("grobx")
                if s in ("mathilda", "m2", "m2-f4") and dg is not None and ref is not None:
                    row["agrees"] = dg[0] == ref
                print(json.dumps({k: v for k, v in row.items() if k not in ("times",)}), flush=True)
                fh.write(json.dumps(row) + "\n")
                fh.flush()


if __name__ == "__main__":
    main()
