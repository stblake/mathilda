#!/usr/bin/env python3.11
"""run.py -- runs benchmark 270 (the matrix permanent) in Mathilda, PARI/GP,
FriCAS, AXIOM, Maxima, sympy, a vectorised numpy Glynn and thewalrus, and writes
one TSV of raw rows per column under results/<label>/.

    python3.11 benchmarks/270-permanent/run.py --label base --mathilda /path/to/Mathilda
    python3.11 benchmarks/270-permanent/run.py --label base --systems pari,maxima --subs int,real
    python3.11 benchmarks/270-permanent/run.py --label base --columns mathilda,mathilda-1t -j 4

Resumable: a (case, column) already in results/<label>/<column>.tsv is skipped
(--fresh starts the named columns over).

Columns
    mathilda            Permanent[m] (Automatic), MATHILDA_MP_THREADS=--threads
    mathilda-1t         the same, MATHILDA_MP_THREADS=1 (per-core comparison)
    mathilda:<Method>   Method -> "Glynn" | "Ryser" | "MixedCoefficient" |
                        "MemoizedExpansion", on the corpus subset (subset=true),
                        --threads threads
    mathilda:SparseArray  Permanent[SparseArray[...]], sparse family only
    pari                matpermanent(M)
    fricas, axiom       permanent(m :: SquareMatrix(n, R)) (Permanent package)
    maxima              permanent(M)
    sympy               Matrix(M).per()
    numpy               Glynn's formula, Gray code over the high bits, a 2^k block
                        of sign vectors per step as one matmul (float64/complex128)
    thewalrus           thewalrus.perm(M) (its default, method "bbfg"), from the
                        venv in .venv/ (absent if the venv is missing)

Timing.  Every column times the permanent call alone, inside its own system, after
the matrix is built: a single call when it takes >= 0.05 s, otherwise the mean of
repeated calls over ~0.2 s (at most 200).  Startup, parsing and the matrix
literal are not timed.  Mathilda also reports CPU time (Timing), so the
multithreaded column can be read against the single-threaded one.

Limits.  --timeout seconds of wall time per (case, column) (the process is
killed at timeout + 20 s, start-up included), and an RSS cap (--rss-gb) on the
whole process group, polled every 0.2 s: macOS does not enforce RLIMIT_AS, so
`ulimit -v` would be a no-op here.  A TIMEOUT or MEMOUT on one size of a
sub-family marks every larger size of that sub-family SKIP for that column
(it would only cost another timeout).

Status: OK, TIMEOUT, MEMOUT, SKIP, ERROR (message in the value field), ABSENT
(the system has no permanent for that arithmetic type).  The value field holds a
normalised answer: integers and residues in decimal, rationals p/q, reals and
complexes as re|im at 120 digits, symbolic answers as an exact fingerprint
FP:<value at point 1>;<value at point 2> (the polynomial evaluated at two fixed
rational points).  report.py compares every column with Mathilda.
"""
import argparse
import json
import os
import random
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

import mpmath

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CORPUS = os.path.join(HERE, "corpus.jsonl")
GP = os.environ.get("GP", "/usr/local/bin/gp")
FRICAS = os.environ.get("FRICAS", "/opt/local/bin/fricas")
AXIOM_ROOT = os.environ.get("AXIOM_ROOT", os.path.expanduser("~/axiom/mnt/MACOSX"))
AXIOM = os.path.join(AXIOM_ROOT, "bin", "AXIOMsys")
MAXIMA = os.environ.get("MAXIMA", "/usr/local/bin/maxima")
PY = os.environ.get("BENCH_PYTHON", "python3.11")
VENV_PY = os.path.join(HERE, ".venv", "bin", "python")

METHODS = ["Glynn", "Ryser", "MixedCoefficient", "MemoizedExpansion"]
COMPETITORS = ["pari", "fricas", "axiom", "maxima", "sympy", "numpy", "thewalrus"]
# "oracle": Mathilda on the same doubles lifted to 40 digits (SetPrecision), for the
# machine families only -- not a timing column, the accuracy reference for report.py
ALL_COLUMNS = (["mathilda", "mathilda-1t"] + [f"mathilda:{m}" for m in METHODS] + ["mathilda:SparseArray"]
               + COMPETITORS + ["oracle"])
# columns that run Mathilda's multithreaded kernels: their own pool (--mt-jobs)
MT_COLUMNS = {"mathilda", "mathilda:SparseArray", "oracle"} | {f"mathilda:{m}" for m in METHODS}

# which arithmetic kinds each competitor accepts; anything else is ABSENT
SUPPORTS = {
    "pari": {"int", "rat", "real", "cplx", "mp", "mod", "sym"},
    "fricas": {"int", "rat", "real", "cplx", "mp", "mod", "sym"},
    "axiom": {"int", "rat", "real", "cplx", "mp", "mod", "sym"},
    "maxima": {"int", "rat", "real", "cplx", "mp", "mod", "sym"},
    "sympy": {"int", "rat", "real", "cplx", "mp", "sym"},
    # float arithmetic only; on an exact integer input the answer is approximate
    "numpy": {"int", "real", "cplx"},
    "thewalrus": {"int", "real", "cplx"},
}

REPEAT_BELOW = 0.05   # s: a faster first call is re-timed as a mean over repeats
REPEAT_BUDGET = 0.2   # s
REPEAT_MAX = 200


# ------------------------------------------------------------------ corpus
def load_corpus(subs=None, ids=None):
    out = []
    for line in open(CORPUS):
        c = json.loads(line)
        if subs and c["sub"] not in subs and c["family"] not in subs:
            continue
        if ids and c["id"] not in ids:
            continue
        out.append(c)
    return out


def dense(c):
    if "rows" in c:
        return c["rows"]
    n = c["n"]
    M = [["0"] * n for _ in range(n)]
    for i, j, v in c["sparse"]:
        M[i - 1][j - 1] = str(v)
    return M


# ------------------------------------------------------------------ normalisation / verification
mpmath.mp.dps = 130
NUM_RE = re.compile(r"(?<![A-Za-z_\d.])(\d+\.\d*|\.\d+|\d+)([eE][-+]?\d+)?")


def _num_env():
    return {"I": mpmath.mpc(0, 1), "float": lambda m, e, b: mpmath.mpf(m) * mpmath.mpf(b) ** e,
            "complex": lambda a, b: mpmath.mpc(a, b), "mpf": mpmath.mpf, "__builtins__": {}}


def parse_numeric(s):
    """Any system's printed real/complex number -> mpmath mpc (or mpf)."""
    s = s.strip()
    s = re.sub(r"`[\d.]*", "", s)                 # Mathilda precision marks
    s = s.replace("*^", "e")
    s = re.sub(r"(\d)\s+E\s*([-+]?\d+)", r"\1e\2", s)   # PARI " E-5"
    s = re.sub(r"(\d)[bB]([-+]?\d+)", r"\1e\2", s)       # Maxima bigfloat 1.2b-5
    s = s.replace("%i", "I").replace("^", "**")
    s = re.sub(r"\$\w+(\([^)]*\))?", "", s)
    s = NUM_RE.sub(lambda m: f"mpf('{m.group(0)}')", s)
    return eval(s, _num_env())  # noqa: S307 -- trusted local system output


def split_terms(s):
    """Split a flat sum at depth-0 '+'/'-' (keeps each term's sign)."""
    terms, depth, cur = [], 0, []
    prev = ""
    for ch in s:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if depth == 0 and ch in "+-" and cur and prev not in "*/^(e+-" and "".join(cur).strip():
            terms.append("".join(cur))
            cur = [ch]
        else:
            cur.append(ch)
        if not ch.isspace():
            prev = ch
    if "".join(cur).strip():
        terms.append("".join(cur))
    return terms


def fp_point(k):
    """Two fixed exact evaluation points for symbolic answers (Schwartz-Zippel)."""
    def val(name):
        r = random.Random(f"{name}#{k}")
        return Fraction(r.randint(-97, 97) or 1, r.randint(1, 13))
    return val


SYM_RE = re.compile(r"[A-Za-z_][A-Za-z_0-9]*")


def fingerprint(s):
    s = s.replace("^", "**").replace("%i", "I")
    names = set(SYM_RE.findall(s))
    out = []
    for k in (1, 2):
        val = fp_point(k)
        env = {n: val(n) for n in names}
        env["__builtins__"] = {}
        tot = Fraction(0)
        for t in split_terms(s):
            t = t.strip()
            if t.startswith("+"):
                t = t[1:]
            tot += Fraction(eval(t, env))  # noqa: S307
        out.append(str(tot))
    return "FP:" + ";".join(out)


def fmt_num(v, digits=120):
    v = mpmath.mpc(v)
    return mpmath.nstr(v.real, digits) + "|" + mpmath.nstr(v.imag, digits)


def normalise(c, raw):
    kind = c["kind"]
    s = raw.strip()
    if kind in ("int", "mod"):
        s = re.sub(r"^Mod\((-?\d+),\s*\d+\)$", r"\1", s)
        s = re.sub(r"^index\((\d+)\).*$", r"\1", s)
        try:
            v = int(s)
        except ValueError:
            # a float answer to an exact input (numpy / thewalrus)
            return fmt_num(parse_numeric(s))
        return str(v % c["mod"]) if kind == "mod" else str(v)
    if kind == "rat":
        return str(Fraction(s.replace(" ", "")))
    if kind in ("real", "cplx", "mp"):
        return fmt_num(parse_numeric(s))
    if kind == "sym":
        return fingerprint(s)
    return s


# ------------------------------------------------------------------ process control
def group_rss_kb(pgid):
    try:
        out = subprocess.run(["ps", "-A", "-o", "pgid=,rss="], capture_output=True, text=True).stdout
    except Exception:
        return 0
    tot = 0
    for line in out.splitlines():
        p = line.split()
        if len(p) == 2 and p[0] == str(pgid):
            tot += int(p[1])
    return tot


def run_proc(cmd, args, stdin=None, env=None, cwd=None):
    """Run cmd in its own process group; returns (stdout, stderr, killed) where
    killed is None, "TIMEOUT" or "MEMOUT"."""
    t0 = time.time()
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE if stdin is not None else subprocess.DEVNULL,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace",
                         env=env, cwd=cwd or HERE, start_new_session=True)
    if stdin is not None:
        try:
            p.stdin.write(stdin)
            p.stdin.close()
        except BrokenPipeError:
            pass
    killed = None
    wall = args.timeout + 20
    # read pipes on threads so a chatty child never blocks
    import threading
    bufs = {"o": [], "e": []}
    to = threading.Thread(target=lambda: bufs["o"].append(p.stdout.read()))
    te = threading.Thread(target=lambda: bufs["e"].append(p.stderr.read()))
    to.start()
    te.start()
    while p.poll() is None:
        time.sleep(0.2)
        if time.time() - t0 > wall:
            killed = "TIMEOUT"
        elif group_rss_kb(p.pid) > args.rss_gb * 2**20:
            killed = "MEMOUT"
        if killed:
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            break
    p.wait()
    try:
        os.killpg(p.pid, signal.SIGKILL)       # stray children (FriCAS/AXIOM spawn helpers)
    except (ProcessLookupError, PermissionError):
        pass
    to.join(5)
    te.join(5)
    return "".join(bufs["o"]), "".join(bufs["e"]), killed


# most specific first: the first pattern that occurs anywhere wins
ERR_PATTERNS = [re.compile(x) for x in (
    r"Heap exhausted[^\n]*\n[^\n]*", r"[^\n]*must be[^\n]*", r"\*\*\*(?!\s*Warning)[^\n]*",
    r"[A-Za-z]*Error[^\n]*", r"Killed[^\n]*", r"Segmentation[^\n]*", r"stack overflow[^\n]*",
    r"error[^\n]*")]


def first_error(*texts):
    """The most specific error line of a failed run (else its last line)."""
    for pat in ERR_PATTERNS:
        for t in texts:
            m = pat.search(t or "")
            if m:
                return " ".join(m.group(0).split())[:200]
    lines = "\n".join(texts).strip().splitlines()
    return (lines or ["exited without an answer"])[-1][:200]


def parse_tv(out):
    """@@T <wall> [cpu] and @@V <value> markers."""
    t = cpu = v = None
    for line in out.splitlines():
        line = line.strip()
        if line.startswith("@@T "):
            p = line[4:].split()
            t = float(p[0])
            if len(p) > 1 and p[1] not in ("-", "None"):
                try:
                    cpu = float(p[1])
                except ValueError:
                    pass
        elif line.startswith("@@V "):
            v = line[4:]
        elif line.startswith("@@E "):
            v = "ERR " + line[4:]
    return t, cpu, v


# ------------------------------------------------------------------ Mathilda
def m_entry(c, e):
    k = c["kind"]
    if k == "real":
        return e.replace("e", "*^")
    if k == "cplx":
        a, b = e.split("|")
        return f"Complex[{a.replace('e', '*^')}, {b.replace('e', '*^')}]"
    if k == "mp":
        return f"{e}`{c['prec']}"
    return e


M_DRIVER = r'''
m = %(mat)s;
call := %(call)s;
r = TimeConstrained[MemoryConstrained[
  Module[{c1, t1, v, k, tt, cc},
    {c1, {t1, v}} = Timing[AbsoluteTiming[call]];
    If[t1 < %(below)s,
      k = Min[%(rmax)s, Max[2, Ceiling[%(budget)s/Max[t1, 10.^-4]]]];
      {cc, {tt, v}} = Timing[AbsoluteTiming[Do[call, {k - 1}]; call]];
      t1 = tt/k; c1 = cc/k];
    {t1, c1, v}], %(mem)s, $MemOut], %(tl)s, $TimedOut];
Which[
  r === $TimedOut, Print["@@S TIMEOUT"],
  r === $MemOut, Print["@@S MEMOUT"],
  True, Print["@@T ", CForm[r[[1]]], " ", CForm[r[[2]]]];
        Print["@@V ", ToString[InputForm[r[[3]]], PageWidth -> Infinity]]];
'''


def mathilda_src(c, column):
    if column == "mathilda:SparseArray":
        rules = ", ".join(f"{{{i}, {j}}} -> {v}" for i, j, v in c["sparse"])
        mat = f"SparseArray[{{{rules}}}, {{{c['n']}, {c['n']}}}]"
    else:
        mat = "{" + ",\n ".join("{" + ", ".join(m_entry(c, e) for e in row) + "}" for row in dense(c)) + "}"
    opts = []
    if c["kind"] == "mod":
        opts.append(f"Modulus -> {c['mod']}")
    if column.startswith("mathilda:") and column != "mathilda:SparseArray":
        opts.append(f'Method -> "{column.split(":")[1]}"')
    call = "Permanent[m" + "".join(", " + o for o in opts) + "]"
    if column == "oracle":
        # the same input values lifted to more digits: 40 for doubles, d + 40 for d-digit input
        call = f"Permanent[SetPrecision[m, {c['prec'] + 40 if c['kind'] == 'mp' else 40}]]"
    return mat, call


def run_mathilda(c, column, args):
    mat, call = mathilda_src(c, column)
    src = M_DRIVER % dict(mat=mat, call=call, tl=args.timeout, mem=int(args.rss_gb * 0.8 * 2**30),
                          below=REPEAT_BELOW, budget=REPEAT_BUDGET, rmax=REPEAT_MAX)
    path = os.path.join(args.tmp, f"m_{c['id']}_{column.replace(':', '_')}.m")
    with open(path, "w") as fh:
        fh.write(src)
    env = dict(os.environ)
    env["MATHILDA_MP_THREADS"] = "1" if column == "mathilda-1t" else str(args.threads)
    out, err, killed = run_proc([args.mathilda, "-file", path], args, env=env, cwd=ROOT)
    os.unlink(path)
    if killed:
        return killed, None, None, "-"
    if "@@S TIMEOUT" in out:
        return "TIMEOUT", None, None, "-"
    if "@@S MEMOUT" in out:
        return "MEMOUT", None, None, "-"
    t, cpu, v = parse_tv(out)
    if t is None or v is None:
        return "ERROR", None, None, first_error(err, out)
    if "Permanent[" in v:
        return "ERROR", t, cpu, "unevaluated"
    return "OK", t, cpu, v


# ------------------------------------------------------------------ PARI/GP
def gp_entry(c, e):
    k = c["kind"]
    if k == "cplx":
        a, b = e.split("|")
        return f"{a}+({b})*I"
    return e


GP_DRIVER = r'''default(parisizemax, %(mem)s);
\p %(prec)s
M = %(mat)s;
t0 = getabstime(); p = matpermanent(M); t1 = (getabstime() - t0) / 1000.;
if (t1 < %(below)s, k = 0; t0 = getabstime(); until (getabstime() - t0 >= %(budgetms)s || k >= 10000, p = matpermanent(M); k++); t1 = (getabstime() - t0) / 1000. / k);
printf("@@T %%.9f\n", t1);
print("@@V ", p);
\q
'''


def run_pari(c, args):
    rows = dense(c)
    mat = "[" + ";".join(",".join(gp_entry(c, e) for e in row) for row in rows) + "]"
    if c["kind"] == "mod":
        mat = f"Mod(1, {c['mod']}) * {mat}"
    # PARI has no IEEE double: \p 15 is its smallest real, a 64-bit mantissa
    prec = c.get("prec", 15 if c["kind"] in ("real", "cplx") else 38)
    src = GP_DRIVER % dict(mem=int(args.rss_gb * 0.8 * 2**30), prec=prec, mat=mat,
                           below=REPEAT_BELOW, budgetms=int(REPEAT_BUDGET * 1000))
    out, err, killed = run_proc([GP, "-q", "-D", "colors=no", "-D", "linewrap=0"], args, stdin=src)
    if killed:
        return killed, None, None, "-"
    t, cpu, v = parse_tv(out)
    if t is None or v is None:
        return "ERROR", None, None, first_error(err, out)
    return "OK", t, None, v


# ------------------------------------------------------------------ FriCAS / AXIOM
def spad_entry(c, e):
    k = c["kind"]

    def real(s):
        if "e" in s:
            m, x = s.split("e")
            return f"({m}*10.0^({int(x)}))"
        return s

    if k == "real":
        return real(e)
    if k == "cplx":
        a, b = e.split("|")
        return f"complex({real(a)}, {real(b)})"
    return e


SPAD_RING = {"int": "Integer", "rat": "Fraction(Integer)", "real": "DoubleFloat",
             "cplx": "Complex(DoubleFloat)", "mp": "Float", "sym": "Polynomial(Integer)"}

SPAD_DRIVER = r''')set messages time off
)set output algebra off
%(pre)s
m : SquareMatrix(%(n)s, %(ring)s) := matrix %(mat)s;
u : Integer := integer(INTERNAL_-TIME_-UNITS_-PER_-SECOND$Lisp)$SExpression;
t0 : Integer := integer(GET_-INTERNAL_-REAL_-TIME()$Lisp)$SExpression;
p := permanent(m);
t1 : Integer := integer(GET_-INTERNAL_-REAL_-TIME()$Lisp)$SExpression;
k : Integer := 1;
t2 : Integer := t1;
if (t1 - t0) * %(inv)s < u then (k := 0; while (t2 - t1) * %(binv)s < u and k < %(rmax)s repeat (p := permanent(m); k := k + 1; t2 := integer(GET_-INTERNAL_-REAL_-TIME()$Lisp)$SExpression));
tf : TextFile := open("%(out)s", "output");
if k = 1 then writeLine!(tf, unparse((t1 - t0)::InputForm)) else writeLine!(tf, unparse((t2 - t1)::InputForm));
writeLine!(tf, unparse((u * k)::InputForm));
writeLine!(tf, unparse(%(val)s::InputForm));
close!(tf);
)quit
'''


def run_spad(c, system, args):
    rows = dense(c)
    n = c["n"]
    pre = ""
    if c["kind"] == "mod":
        ring = f"PrimeField({c['mod']})"
        val = "(convert(p)@Integer)"
    else:
        ring = SPAD_RING[c["kind"]]
        val = "p"
    if c["kind"] == "mp":
        pre = f"digits({c['prec']})"
    if system == "axiom":
        pre = ")set quit unprotected\n" + pre
    mat = "[" + ",".join("[" + ",".join(spad_entry(c, e) for e in row) + "]" for row in rows) + "]"
    outf = os.path.join(args.tmp, f"spad-{system}-{c['id']}.txt")   # no "_": the SPAD escape
    src = SPAD_DRIVER % dict(pre=pre, n=n, ring=ring, mat=mat, out=outf, val=val, rmax=10000,
                             inv=int(round(1 / REPEAT_BELOW)), binv=int(round(1 / REPEAT_BUDGET)))
    if system == "fricas":
        out, err, killed = run_proc([FRICAS, "-nosman"], args, stdin=src)
    else:
        # AXIOM's )read of a file dies ("memory may be damaged"); stdin works
        out, err, killed = run_proc([AXIOM, "-noclef"], args, stdin=src,
                                    env=dict(os.environ, AXIOM=AXIOM_ROOT))
    lines = open(outf).read().splitlines() if os.path.exists(outf) else []
    for f in (outf,):
        if os.path.exists(f):
            os.unlink(f)
    if killed:
        return killed, None, None, "-"
    if len(lines) < 3:
        errm = re.findall(r"(?:Error|error|Cannot|cannot|>> System error)[^\n]*(?:\n[^\n]*){0,3}", out)
        return "ERROR", None, None, (" ".join(errm[0].split()) if errm else
                                     "exited without an answer after: " + " ".join(out[-120:].split()))[:200]
    t = int(lines[0]) / int(lines[1])         # ticks / (ticks per second x repeats)
    return "OK", t, None, "".join(lines[2:])


# ------------------------------------------------------------------ Maxima
def mx_entry(c, e):
    k = c["kind"]
    if k == "cplx":
        a, b = e.split("|")
        return f"({a})+({b})*%i"
    if k == "mp":
        return e + "b0"
    if k == "real" and "e" not in e and "." not in e:
        return e + ".0"
    return e


MX_DRIVER = r'''display2d:false$ linel:1000000$ ratprint:false$ keepfloat:%(keepfloat)s$ bftorat:true$
%(pre)s
M:%(mat)s$
%(conv)s
t0:elapsed_real_time()$ c0:elapsed_run_time()$
p:permanent(M)$
t1:elapsed_real_time()-t0$ c1:elapsed_run_time()-c0$
if t1 < %(below)s then (k:min(%(rmax)s, max(2, ceiling(%(budget)s/max(t1, 0.0001)))), t0:elapsed_real_time(), c0:elapsed_run_time(), for i thru k do p:permanent(M), t1:(elapsed_real_time()-t0)/k, c1:(elapsed_run_time()-c0)/k)$
print("@@T", t1, c1)$
%(post)s
s:openw("%(vfile)s")$ printf(s, "~a~%%", string(p))$ close(s)$
'''


def run_maxima(c, args):
    rows = dense(c)
    mat = "matrix(" + ",".join("[" + ",".join(mx_entry(c, e) for e in row) + "]" for row in rows) + ")"
    kind = c["kind"]
    pre, conv, post = "", "", "p:ratdisrep(p)$"
    if kind == "mod":
        pre = f"modulus:{c['mod']}$"
        conv = "M:rat(M)$"
    if kind == "mp":
        pre = f"fpprec:{c['prec']}$"
        post = "p:bfloat(ratdisrep(p))$"
    if kind == "cplx":
        post = "p:rectform(ratdisrep(p))$"
    if kind == "sym":
        post = "p:expand(ratdisrep(p))$"
    vfile = os.path.join(args.tmp, f"mx_{c['id']}.val")
    src = MX_DRIVER % dict(keepfloat="true" if kind in ("real", "cplx") else "false", pre=pre, mat=mat,
                           conv=conv, post=post, below=REPEAT_BELOW, budget=REPEAT_BUDGET, rmax=REPEAT_MAX,
                           vfile=vfile)
    path = os.path.join(args.tmp, f"mx_{c['id']}.mac")
    with open(path, "w") as fh:
        fh.write(src)
    out, err, killed = run_proc([MAXIMA, "--very-quiet", f"--batch-string=batchload(\"{path}\")$"], args)
    os.unlink(path)
    v = None
    if os.path.exists(vfile):
        v = open(vfile).read().strip()
        os.unlink(vfile)
    if killed:
        return killed, None, None, "-"
    t = cpu = None
    for line in out.splitlines():
        if line.startswith("@@T "):
            p = line.split()
            t, cpu = float(p[1]), float(p[2])
    if t is None or not v:
        return "ERROR", None, None, first_error(out, err)
    return "OK", t, cpu, v


# ------------------------------------------------------------------ Python children
PY_CHILD = r'''
import json, sys, time
case = json.load(open(sys.argv[1]))
system = sys.argv[2]
kind = case["kind"]
n = case["n"]
if "rows" in case:
    rows = case["rows"]
else:
    rows = [["0"] * n for _ in range(n)]
    for i, j, v in case["sparse"]:
        rows[i - 1][j - 1] = str(v)
BELOW, BUDGET, RMAX = @BELOW@, @BUDGET@, @RMAX@

def timed(f):
    c0 = time.process_time(); t0 = time.perf_counter(); v = f(); t = time.perf_counter() - t0
    c = time.process_time() - c0
    if t < BELOW:
        k = min(RMAX, max(2, int(BUDGET / max(t, 1e-4)) + 1))
        c0 = time.process_time(); t0 = time.perf_counter()
        for _ in range(k):
            v = f()
        t = (time.perf_counter() - t0) / k; c = (time.process_time() - c0) / k
    return v, t, c

if system == "sympy":
    from sympy import Matrix, Integer, Rational, Float, Symbol, I, expand, re, im
    def ent(e):
        if kind == "int": return Integer(e)
        if kind == "rat": return Rational(e)
        if kind == "real": return Float(e, 17)
        if kind == "cplx":
            a, b = e.split("|"); return Float(a, 17) + I * Float(b, 17)
        if kind == "mp": return Float(e, case["prec"] + 2)
        if kind == "sym":
            if e.lstrip("-").isdigit(): return Integer(e)
            return Symbol(e)
    M = Matrix([[ent(e) for e in row] for row in rows])
    v, t, c = timed(lambda: M.per())
    if kind == "cplx":
        v = expand(v); s = "(%s)+(%s)*I" % (re(v), im(v))
    elif kind == "mp":
        s = str(v.evalf(case["prec"] + 2)) if hasattr(v, "evalf") else str(v)
    else:
        s = str(v)
else:
    import numpy as np
    dt = complex if kind == "cplx" else float
    def ent(e):
        if kind == "cplx":
            a, b = e.split("|"); return complex(float(a), float(b))
        return float(e)
    A = np.array([[ent(e) for e in row] for row in rows], dtype=dt)
    if system == "numpy":
        def glynn(A):
            # Glynn: perm = 2^-(n-1) sum_delta (prod_k delta_k) prod_j sum_i delta_i a_ij,
            # delta_0 = +1.  The n-1 free signs split into kb low bits, enumerated
            # as one (2^kb x kb) +-1 matrix (a single matmul per step), and the
            # remaining high bits, walked in Gray-code order one row update apiece.
            n = A.shape[0]
            if n == 1:
                return A[0, 0]
            m = n - 1
            kb = min(m, 12)
            hb = m - kb
            idx = np.arange(1 << kb)
            bits = ((idx[:, None] >> np.arange(kb)[None, :]) & 1)
            D = (1 - 2 * bits).astype(A.dtype)                 # +-1, (2^kb, kb)
            sgn_low = np.where(bits.sum(1) % 2, -1.0, 1.0)
            low = D @ A[1:1 + kb]                              # (2^kb, n)
            hi_rows = A[1 + kb:]
            v = A[0] + hi_rows.sum(0)                          # all high deltas +1
            total = 0
            sgn_hi = 1.0
            g_old = 0
            for s in range(1 << hb):
                if s:
                    g = s ^ (s >> 1)
                    b = (g ^ g_old).bit_length() - 1
                    if g & (1 << b):                           # delta_b: +1 -> -1
                        v = v - 2 * hi_rows[b]
                    else:
                        v = v + 2 * hi_rows[b]
                    g_old = g
                    sgn_hi = -sgn_hi
                total += sgn_hi * (sgn_low @ np.prod(low + v[None, :], axis=1))
            return total / 2.0 ** m
        v, t, c = timed(lambda: glynn(A))
    else:
        from thewalrus import perm
        W = np.ones((8, 8), dtype=A.dtype)                     # JIT warm-up, untimed
        perm(W)
        perm(A[:4, :4].copy())
        v, t, c = timed(lambda: perm(A))
    if kind == "cplx":
        s = "(%r)+(%r)*I" % (float(np.real(v)), float(np.imag(v)))
    else:
        s = repr(float(np.real(v)))
print("@@T %.9g %.9g" % (t, c))
print("@@V " + s)
'''


def run_python(c, system, args):
    py = VENV_PY if system == "thewalrus" else (shutil.which(PY) or PY)
    if not os.path.exists(py):
        return "ABSENT", None, None, "no venv (.venv) with thewalrus"
    cpath = os.path.join(args.tmp, f"py_{system}_{c['id']}.json")
    with open(cpath, "w") as fh:
        json.dump(c, fh)
    src = (PY_CHILD.replace("@BELOW@", str(REPEAT_BELOW)).replace("@BUDGET@", str(REPEAT_BUDGET))
           .replace("@RMAX@", str(REPEAT_MAX)))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
    out, err, killed = run_proc([py, "-c", src, cpath, system], args, env=env)
    os.unlink(cpath)
    if killed:
        return killed, None, None, "-"
    t, cpu, v = parse_tv(out)
    if t is None or v is None:
        return "ERROR", None, None, first_error(err, out)
    return "OK", t, cpu, v


# ------------------------------------------------------------------ dispatch
def applies(c, column):
    """None if the column runs this case, else the status to record."""
    if column == "mathilda:SparseArray":
        return None if c["family"] == "sparse" else "N/A"
    if column.startswith("mathilda:"):
        return None if c["subset"] else "N/A"
    if column == "oracle":
        return None if c["kind"] in ("real", "cplx", "mp") else "N/A"
    if column in SUPPORTS and c["kind"] not in SUPPORTS[column]:
        return "ABSENT"
    return None


def run_one(c, column, args):
    if column.startswith("mathilda") or column == "oracle":
        st, t, cpu, v = run_mathilda(c, column, args)
    elif column == "pari":
        st, t, cpu, v = run_pari(c, args)
    elif column in ("fricas", "axiom"):
        st, t, cpu, v = run_spad(c, column, args)
    elif column == "maxima":
        st, t, cpu, v = run_maxima(c, args)
    else:
        st, t, cpu, v = run_python(c, column, args)
    if st == "OK" and t is not None and t > args.timeout:
        st = "TIMEOUT"
    norm = "-"
    if st == "OK":
        if v.startswith("ERR "):
            st, norm = "ERROR", v[4:]
        else:
            try:
                norm = normalise(c, v)
            except Exception as e:  # noqa
                st, norm = "ERROR", f"unparsable answer: {v[:150]} ({type(e).__name__})"
    elif v not in (None, "-"):
        norm = v
    return [c["id"], column, st, "-" if t is None else f"{t:.6g}", "-" if cpu is None else f"{cpu:.6g}", norm]


def done_keys(path):
    out = {}
    if os.path.exists(path):
        for line in open(path):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 6:
                out[p[0]] = p[2]
    return out


LOCK = None


def run_chain(column, sub_cases, args, outdir):
    """One sub-family, ascending n, for one column; a timeout skips the rest."""
    path = os.path.join(outdir, f"{column.replace(':', '_')}.tsv")
    have = done_keys(path)
    blocked = False
    for c in sorted(sub_cases, key=lambda c: c["n"]):
        if c["id"] in have:
            if have[c["id"]] in ("TIMEOUT", "MEMOUT", "SKIP"):
                blocked = True          # a smaller n already ran out of time or memory
            continue
        na = applies(c, column)
        if na:
            row = [c["id"], column, na, "-", "-", "-"]
        elif blocked:
            row = [c["id"], column, "SKIP", "-", "-", "smaller n timed out"]
        else:
            row = run_one(c, column, args)
            if row[2] in ("TIMEOUT", "MEMOUT"):
                blocked = True
        with LOCK:
            with open(path, "a") as fh:
                fh.write("\t".join(str(x).replace("\t", " ").replace("\n", " ") for x in row) + "\n")
            if row[2] not in ("N/A", "ABSENT", "SKIP"):
                print(f"  {column:22s} {c['id']:16s} {row[2]:8s} {row[3]:>10s}", file=sys.stderr, flush=True)


def versions(args):
    v = {}
    try:
        v["mathilda"] = subprocess.run([args.mathilda, "--version"], capture_output=True, text=True,
                                       timeout=30).stdout.strip().splitlines()[0]
    except Exception:
        v["mathilda"] = "?"
    try:
        v["pari"] = "PARI/GP " + subprocess.run([GP, "-q"], input="print(Strprintf(\"%d.%d.%d\", version()[1], "
                                                "version()[2], version()[3]))\n\\q\n", capture_output=True,
                                                text=True, timeout=30).stdout.strip()
    except Exception:
        v["pari"] = "?"
    try:
        o = subprocess.run([FRICAS, "-nosman"], input=")quit\n", capture_output=True, text=True, timeout=60).stdout
        v["fricas"] = (re.findall(r"Version: (.*)", o) or ["?"])[0].strip()
    except Exception:
        v["fricas"] = "?"
    try:
        o = subprocess.run([AXIOM, "-noclef"], input=")set quit unprotected\n)quit\n", capture_output=True,
                           text=True, timeout=60, env=dict(os.environ, AXIOM=AXIOM_ROOT)).stdout
        v["axiom"] = (re.findall(r"Version: (.*)", o) or ["?"])[0].strip()
    except Exception:
        v["axiom"] = "?"
    try:
        o = subprocess.run([MAXIMA, "--version"], capture_output=True, text=True, timeout=60).stdout
        v["maxima"] = o.strip().splitlines()[0]
    except Exception:
        v["maxima"] = "?"
    pyv = "import sys, numpy, sympy; print(sys.version.split()[0], numpy.__version__, sympy.__version__)"
    try:
        o = subprocess.run([PY, "-c", pyv], capture_output=True, text=True, timeout=60).stdout.split()
        v["sympy"] = f"sympy {o[2]} (Python {o[0]})"
        v["numpy"] = f"numpy {o[1]} (Python {o[0]})"
    except Exception:
        pass
    if os.path.exists(VENV_PY):
        o = subprocess.run([VENV_PY, "-c", "import thewalrus, numba, numpy; print(thewalrus.__version__, "
                            "numba.__version__, numpy.__version__)"], capture_output=True, text=True,
                           timeout=120).stdout.split()
        if o:
            v["thewalrus"] = f"thewalrus {o[0]} (numba {o[1]}, numpy {o[2]})"
    return v


def main():
    global LOCK
    import threading
    LOCK = threading.Lock()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--label", default="base", help="results/<label>/")
    ap.add_argument("--columns", default=",".join(ALL_COLUMNS),
                    help="comma list; 'mathilda*' expands to every Mathilda column")
    ap.add_argument("--systems", default="", help="alias of --columns")
    ap.add_argument("--subs", default="", help="sub-families or families to run (default all)")
    ap.add_argument("--ids", default="")
    ap.add_argument("--timeout", type=int, default=60, help="seconds per (case, column)")
    ap.add_argument("--rss-gb", type=float, default=3.0, help="RSS cap per process group")
    ap.add_argument("-j", "--jobs", type=int, default=6, help="single-threaded columns in parallel")
    ap.add_argument("--mt-jobs", type=int, default=1, help="multithreaded Mathilda columns in parallel")
    ap.add_argument("--threads", type=int, default=8, help="MATHILDA_MP_THREADS for the threaded columns")
    ap.add_argument("--mathilda", default=os.path.join(ROOT, "Mathilda"),
                    help="the Mathilda binary (copy it out of a tree that is being rebuilt)")
    ap.add_argument("--fresh", action="store_true")
    args = ap.parse_args()
    args.mathilda = os.path.abspath(args.mathilda)
    cols = []
    for x in filter(None, (args.systems or args.columns).split(",")):
        if x == "all":
            cols += ALL_COLUMNS
        elif x == "mathilda*":
            cols += [c for c in ALL_COLUMNS if c.startswith("mathilda")]
        elif x in ALL_COLUMNS:
            cols.append(x)
        else:
            sys.exit(f"unknown column {x}; known: {', '.join(ALL_COLUMNS)}")
    subs = set(filter(None, args.subs.split(",")))
    ids = set(filter(None, args.ids.split(",")))
    cases = load_corpus(subs, ids)
    outdir = os.path.join(HERE, "results", args.label)
    os.makedirs(outdir, exist_ok=True)
    args.tmp = os.path.join("/tmp", f"b270-{os.getpid()}")   # no "_" anywhere: AXIOM drops it from strings
    os.makedirs(args.tmp, exist_ok=True)
    if args.fresh:
        for col in cols:
            p = os.path.join(outdir, f"{col.replace(':', '_')}.tsv")
            if os.path.exists(p):
                os.unlink(p)
    by_sub = {}
    for c in cases:
        by_sub.setdefault(c["sub"], []).append(c)
    # interleave columns so that the slow systems' chains spread over the run
    st_chains = [(col, s) for s in by_sub for col in cols if col not in MT_COLUMNS]
    mt_chains = [(col, s) for s in by_sub for col in cols if col in MT_COLUMNS]
    random.Random(270).shuffle(st_chains)
    t0 = time.time()
    print(f"{len(cases)} cases, {len(cols)} columns, {len(st_chains)} + {len(mt_chains)} chains", file=sys.stderr)
    with ThreadPoolExecutor(max(1, args.jobs)) as ex1, ThreadPoolExecutor(max(1, args.mt_jobs)) as ex2:
        futs = [ex2.submit(run_chain, col, by_sub[s], args, outdir) for col, s in mt_chains]
        futs += [ex1.submit(run_chain, col, by_sub[s], args, outdir) for col, s in st_chains]
        for f in futs:
            f.result()
    vers = versions(args)
    with open(os.path.join(outdir, "meta.json"), "w") as fh:
        json.dump(dict(date=time.strftime("%Y-%m-%d %H:%M"), versions=vers, timeout=args.timeout,
                       rss_gb=args.rss_gb, jobs=args.jobs, mt_jobs=args.mt_jobs, threads=args.threads,
                       wall=round(time.time() - t0), mathilda_binary=args.mathilda,
                       load=os.getloadavg()), fh, indent=1)
    print(f"done in {time.time() - t0:.0f}s -> {outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
