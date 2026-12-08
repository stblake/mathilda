#!/usr/bin/env python3
"""
trager_fricas_stress.py -- nightly differential stress test of Mathilda's
Trager integrator (Integrate[f, x, Method -> "Trager" | "TragerKauers"])
against the Risch--Trager--Bronstein integrator of FriCAS.

Every integrand of tests/data/trager_stress_corpus.m is an algebraic function
over ONE simple radical r(x)^(1/n) with rational coefficients.  Each one is run

  * through Mathilda's raw workers Integrate`Trager[f, x] and
    Integrate`TragerKauers[f, x] (one fresh Mathilda process per case and
    method, the worker under TimeConstrained, plus a process timeout, so a
    crash or hang loses only that one run).  The worker returns the
    antiderivative, {"not elementary", reason} (a proof) or {"failed", reason}
    (a decline).  An antiderivative F is verified inside Mathilda by
    PossibleZeroQ[D[F, x] - f] AND by a 40-digit numeric check of
    D[F, x] - f at 3 rational points;
  * through FriCAS (`fricas -nosman`, one process per case, per-case
    timeout).  Its answer r is verified inside FriCAS by
    complexNumeric(eval(D(r, x) - f, x, p), 40) at the same 3 points.  A
    result containing FriCAS's own unevaluated integral(...) counts as
    "non-elementary" (FriCAS's algebraic integrator is complete for this
    class, so an unevaluated integral is its proof), never as an answer.

The points are chosen by Mathilda (phase 0) from a fixed candidate list so that
f is finite and every radicand is a positive real: derivatives, not
antiderivative values, are compared, and both systems take the principal real
root there, so branch cuts do not enter.

Classification (per Mathilda method):
  AGREE-ELEM          both give a verified antiderivative
  AGREE-NONELEM       Mathilda proves non-elementary, FriCAS stays unevaluated
  MATHILDA-ONLY       verified antiderivative in Mathilda only (when FriCAS
                      stayed unevaluated this is a FriCAS bug: the verified
                      antiderivative is itself the proof of elementarity)
  FRICAS-ONLY         FriCAS gives a verified antiderivative, Mathilda declined
                      ("failed" / unevaluated) or timed out          [ratchet]
  DISAGREE            Mathilda proves non-elementary while FriCAS gives a
                      verified antiderivative, or while the corpus' theorem-
                      backed `expect` field says "elem"            [HARD fail]
  WRONG               a Mathilda antiderivative fails its derivative check
                                                                   [HARD fail]
  NONELEM-UNCONFIRMED Mathilda proves non-elementary, FriCAS errored/timed out
                      or gave a wrong answer
  NEITHER             Mathilda declined, FriCAS has no verified antiderivative
  TIMEOUT / ERROR     the Mathilda run timed out (FriCAS not elementary) / the
                      Mathilda process crashed or printed no result

A FriCAS antiderivative that fails ITS derivative check is reported in the
"FriCAS wrong" list and treated as "no answer" for the comparison (it is not a
Mathilda failure).

Usage (from the repository root):
    python3 tools/trager_fricas_stress.py                 # full run, reports
    python3 tools/trager_fricas_stress.py --check         # nightly gate
    python3 tools/trager_fricas_stress.py --filter goursat --limit 10 --jobs 6
    python3 tools/trager_fricas_stress.py --timeout 30
    python3 tools/trager_fricas_stress.py --emit-random   # regenerate the
        seeded "random" and "deriv" corpus sections (printed to stdout)
    python3 tools/trager_fricas_stress.py --general       # the general-curve
        corpus (tests/data/trager_general_corpus.m), see below
    python3 tools/trager_fricas_stress.py --emit-general  # its seeded sections

GENERAL MODE (--general).  The corpus tests/data/trager_general_corpus.m holds
integrands that are NOT over one simple radical: nested radicals that do not
unnest, composita of several radicals, and functions f(x, y) on explicit plane
curves F(x, y) = 0 (a fifth corpus field).  Only Method -> "Trager" runs (the
general engine has no Kauers variant yet), with Trager`$GeneralCurves = True:

  * radical-expression cases go through Integrate`Trager[f, x] as above; the
    engine that answered (Trager`$LastEngine: "Radical" when the simple-radical,
    Kummer or Unnest routes took it, "General" otherwise) is recorded;
  * curve cases go through Trager`TragerIntegrateCurve[f, {F, y}, x].  The
    antiderivative R(x, y) is verified exactly (the numerator of
    dR/dx - f, with y' = -F_x/F_y, reduced modulo F in y, is zero by
    PossibleZeroQ) and at three points (p, y0), y0 a simple real root of
    F(p, y), to 40 digits.  FriCAS integrates the same f with y the algebraic
    kernel rootOf(F, Y) and verifies its answer exactly: D(r, x) - f must be
    zero in its algebraic-function arithmetic (no numeric check: FriCAS cannot
    evaluate rootOf numerically).

The general run also takes, straight from tests/data/ddi_vol1_corpus.m ("Diabolically
Difficult Integrals", Vol. 1), every NESTED-radical integrand that is purely
algebraic and free of parameters (a radical whose radicand holds a radical;
the -inst instantiations of the parametric problems), with the book's verdict
as expect: ids "ddi-<id>", families "ddi-<chapter>" (load_ddi_nested).  Many
of them unnest or reduce by x = t^k and are taken by the radical engine; the
engine column of the report says which.

Reports go to tests/data/trager_general_report.{md,json}; the FRICAS-ONLY
ratchet is BASELINE_GENERAL.

--check exits 1 on any WRONG or DISAGREE, or when a method's FRICAS-ONLY count
exceeds BASELINE[method] (lower BASELINE when gaps close -- it ratchets).
Without fricas on PATH (or at /opt/local/bin/fricas) it prints a note and exits
0.  Python 3 standard library only.
"""
import argparse
import concurrent.futures as cf
import json
import os
import random
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from fractions import Fraction

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CORPUS = os.path.join(REPO, "tests", "data", "trager_stress_corpus.m")
REPORT_MD = os.path.join(REPO, "tests", "data", "trager_stress_report.md")
REPORT_JSON = os.path.join(REPO, "tests", "data", "trager_stress_report.json")

METHODS = ("Trager", "TragerKauers")
GENERAL_METHODS = ("Trager",)
GENERAL_CORPUS = os.path.join(REPO, "tests", "data", "trager_general_corpus.m")
DDI_CORPUS = os.path.join(REPO, "tests", "data", "ddi_vol1_corpus.m")

# Ratchet: the FRICAS-ONLY count observed on the full corpus.  Lower it when a
# gap closes; --check fails when the count rises above it.
BASELINE = {"Trager": 0, "TragerKauers": 58}
BASELINE_GENERAL = {"Trager": 1}   # ddi euler 6-iii-n3 (genus 7, ramified divisor powers); inverse_function_2-iv is integrated since v0.7041 (61 s, a TIMEOUT at the 60 s limit)

HARD = ("WRONG", "DISAGREE")
CLASSES = ("AGREE-ELEM", "AGREE-NONELEM", "MATHILDA-ONLY", "FRICAS-ONLY",
           "DISAGREE", "WRONG", "NONELEM-UNCONFIRMED", "NEITHER", "TIMEOUT",
           "ERROR")

# Candidate evaluation points (phase 0 keeps the first three good ones).
CANDIDATES = ["3/7", "5/4", "7/3", "13/5", "2/9", "11/3", "17/4", "6/5",
              "29/7", "1/11", "23/3", "31/9", "-1/3", "-3/7", "-5/4", "-7/3",
              "-13/5", "-11/3", "-17/4", "-29/7"]

TOL_EXP = 20            # |D[F] - f| <= 10^-20 * Max[1, |f|]
VERIFY_BUDGET = 60      # seconds of verification on top of --timeout


def find_fricas():
    p = os.environ.get("FRICAS_BIN") or shutil.which("fricas")
    if not p and os.path.exists("/opt/local/bin/fricas"):
        p = "/opt/local/bin/fricas"
    return p


def find_mathilda():
    return os.environ.get("MATHILDA_BIN") or os.path.join(REPO, "Mathilda")


# --------------------------------------------------------------------------
# Corpus
# --------------------------------------------------------------------------

LINE_RE = re.compile(r'^\s*\{\s*"([^"]+)"\s*,\s*"([^"]+)"\s*,\s*"([^"]+)"\s*,'
                     r'\s*"([^"]*)"\s*(?:,\s*"([^"]+)"\s*)?\}\s*,?\s*$')
TOKEN_RE = re.compile(r"\s*(Sqrt\[|\d+|x|y|a|[-+*/^()\]])")


def check_syntax(f):
    """The corpus syntax: integers, x, + - * / ^ ( ), Sqrt[ ] (and the parameter
    a of --param, the curve coordinate y of a general-corpus curve case).  Products are always written with '*' (FriCAS reads
    juxtaposition as application)."""
    pos, prev = 0, None
    depth = []
    for m in TOKEN_RE.finditer(f):
        if m.start() != pos:
            raise ValueError(f"bad character at {pos}: {f!r}")
        tok = m.group(1)
        if tok in ("x", "y", "a", "(", "Sqrt[") or tok.isdigit():
            if prev is not None and (prev in ("x", "y", "a", ")", "]") or prev.isdigit()):
                raise ValueError(f"implicit product before {tok!r}: {f!r}")
        if tok in ("(", "Sqrt["):
            depth.append(tok)
        elif tok in (")", "]"):
            if not depth or (depth.pop() == "(") != (tok == ")"):
                raise ValueError(f"unbalanced {tok!r}: {f!r}")
        prev = tok
        pos = m.end()
    if pos != len(f.rstrip()) or depth:
        raise ValueError(f"unparsable or unbalanced: {f!r}")


def to_fricas(f):
    check_syntax(f)
    return f.replace("Sqrt[", "sqrt(").replace("]", ")").replace(" ", "")


def to_fricas_curve(f):
    """A curve case's f(x, y) for FriCAS, y the kernel ry = rootOf(F, Y)."""
    return re.sub(r"\by\b", "ry", to_fricas(f))


A0 = "1/7"      # the parameter value of the --param derivative checks


def parametrize(f):
    """--param: the corpus integrand with one integer coefficient k turned into
    (k+a) -- the middle one that is not part of an exponent -- or None.  a is a
    transcendental constant: both systems integrate over Q(a), and both
    derivative checks take a = A0."""
    toks = [(m.start(1), m.end(1), m.group(1)) for m in TOKEN_RE.finditer(f)]
    elig, depth, exp_depth, prev = [], 0, None, None
    for s, e, tok in toks:
        if tok in ("(", "Sqrt["):
            depth += 1
            if tok == "(" and prev == "^" and exp_depth is None:
                exp_depth = depth
        elif tok in (")", "]"):
            if exp_depth == depth:
                exp_depth = None
            depth -= 1
        elif tok.isdigit() and prev != "^" and exp_depth is None:
            elig.append((s, e, tok))
        prev = tok
    if not elig:
        return None
    s, e, tok = elig[(len(elig) - 1) // 2]
    return f[:s] + "(" + tok + "+a)" + f[e:]


def load_corpus(path):
    cases, seen = [], set()
    with open(path) as fh:
        text = fh.read()
    # blank out (* ... *) comments, keeping line numbers
    text = re.sub(r"\(\*.*?\*\)", lambda m: "\n" * m.group(0).count("\n"),
                  text, flags=re.S)
    if True:
        for ln, line in enumerate(text.split("\n"), 1):
            m = LINE_RE.match(line)
            if not m:
                continue
            cid, fam, f, expect, curve = m.groups()
            if cid in seen:
                raise SystemExit(f"{path}:{ln}: duplicate id {cid}")
            seen.add(cid)
            check_syntax(f)
            if curve:
                check_syntax(curve)
            elif re.search(r"\by\b", f):
                raise SystemExit(f"{path}:{ln}: {cid} uses y without a curve")
            cases.append({"id": cid, "family": fam, "f": f, "expect": expect,
                          "curve": curve})
    return cases


def _radicands(f):
    """The radicands of f: arguments of Sqrt[...] and bases of (...)^(p/q)."""
    out = []
    for m in re.finditer(r"Sqrt\[", f):
        d = 0
        for j in range(m.end() - 1, len(f)):
            d += {"[": 1, "]": -1}.get(f[j], 0)
            if d == 0:
                out.append(f[m.end():j])
                break
    for m in re.finditer(r"\)\^\(\s*-?\d+\s*/\s*\d+\s*\)", f):
        d = 0
        for j in range(m.start(), -1, -1):
            d += {")": 1, "(": -1}.get(f[j], 0)
            if d == 0:
                out.append(f[j + 1:m.start()])
                break
    return out


def _has_radical(s):
    return "Sqrt[" in s or re.search(r"\^\(\s*-?\d+\s*/\s*\d+\s*\)", s) is not None


def load_ddi_nested(path=DDI_CORPUS):
    """The nested-radical integrands of the DDI corpus: in the corpus syntax
    (so algebraic: no Log/Exp/trig), without parameters, with a radical inside
    a radicand.  Book verdict kept as expect."""
    rx = re.compile(r'^\s*\{"([^"]+)",\s*"([^"]+)",\s*"([^"]+)",\s*"([^"]*)",\s*"([^"]*)"\}')
    cases = []
    if not os.path.exists(path):
        return cases
    for line in open(path):
        m = rx.match(line)
        if not m:
            continue
        cid, fam, f, expect, ref = m.groups()
        try:
            check_syntax(f)
        except ValueError:
            continue
        if re.search(r"\ba\b", f) or not any(_has_radical(r) for r in _radicands(f)):
            continue
        cases.append({"id": "ddi-" + cid, "family": "ddi-" + fam, "f": f,
                      "expect": expect if expect in ("elem", "nonelem") else "",
                      "curve": None, "ref": ref})
    return cases


# --------------------------------------------------------------------------
# Seeded generators (the "deriv-*" and "random" corpus sections)
# --------------------------------------------------------------------------
# Polynomials are lists of ints, lowest degree first.

def ptrim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p or [0]


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                  for i in range(n)])


def pscale(a, c):
    return ptrim([c * v for v in a])


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            r[i + j] += u * v
    return ptrim(r)


def pder(a):
    return ptrim([i * a[i] for i in range(1, len(a))]) if len(a) > 1 else [0]


def pdeg(a):
    a = ptrim(a)
    return -1 if a == [0] else len(a) - 1


def pgcd_deg(a, b):
    """degree of gcd(a, b) over Q (Euclid on Fractions)."""
    a = [Fraction(v) for v in ptrim(a)]
    b = [Fraction(v) for v in ptrim(b)]
    while pdeg(b) >= 0 and b != [0]:
        while pdeg(a) >= pdeg(b) and a != [0]:
            c = a[-1] / b[-1]
            s = pdeg(a) - pdeg(b)
            a = ptrim([a[i] - (c * b[i - s] if i >= s else 0)
                       for i in range(len(a))])
            if a == [0]:
                break
        a, b = b, a
    return pdeg(a)


def squarefree(p):
    return pdeg(p) >= 1 and pgcd_deg(p, pder(p)) == 0


def pstr(p):
    """Polynomial in corpus syntax, highest degree first, explicit '*'."""
    p = ptrim(p)
    terms = []
    for i in range(len(p) - 1, -1, -1):
        c = p[i]
        if c == 0:
            continue
        mono = "" if i == 0 else ("x" if i == 1 else f"x^{i}")
        a = abs(c)
        if mono == "":
            body = str(a)
        elif a == 1:
            body = mono
        else:
            body = f"{a}*{mono}"
        terms.append(("-" if c < 0 else "+", body))
    if not terms:
        return "0"
    s = ("-" if terms[0][0] == "-" else "") + terms[0][1]
    for sg, body in terms[1:]:
        s += f" {sg} {body}"
    return s


def par(p):
    s = pstr(p)
    return s if re.fullmatch(r"x|\d+", s) else f"({s})"


def rand_poly(rng, deg, lo=-3, hi=3, monic=False):
    while True:
        p = [rng.randint(lo, hi) for _ in range(deg + 1)]
        if monic:
            p[-1] = 1
        if p[-1] != 0:
            return p


def rand_radicand(rng, deg):
    while True:
        r = rand_poly(rng, deg, monic=rng.random() < 0.6)
        if squarefree(r):
            return r


def gen_seeded(seed=20261029):
    """The two seeded sections: 'deriv-alg' / 'deriv-log' are derivatives of
    known elementary functions (expect elem); 'random' is R(x) r(x)^(k/n) with
    small integer coefficients (no expectation)."""
    rng = random.Random(seed)
    out = []
    # d/dx (A r^(k/n)) = (n r A' + k A r') / (n r) * r^(k/n)
    for i in range(20):
        n = rng.choice([2, 2, 3, 3, 4, 5, 6])
        k = rng.choice([kk for kk in range(-n + 1, n) if kk != 0 and
                        Fraction(kk, n).denominator == n])
        r = rand_radicand(rng, rng.randint(2, 5))
        A = rand_poly(rng, rng.randint(0, 2))
        num = padd(pscale(pmul(r, pder(A)), n), pscale(pmul(A, pder(r)), k))
        if num == [0]:
            continue
        e = Fraction(k, n)
        out.append((f"deriv-alg-{i + 1:02d}", "deriv-alg",
                    f"{par(num)}/({n}*{par(r)})*{par(r)}^({e.numerator}/{e.denominator})",
                    "elem"))
    # d/dx (1/2) log((P + Q y)/(P - Q y)), y^2 = r:
    #   y * ((2 r Q' + Q r') P - 2 r P' Q) / (2 r (P^2 - Q^2 r))
    i = 0
    while i < 25:
        r = rand_radicand(rng, rng.randint(3, 6))
        P = rand_poly(rng, rng.randint(1, 3))
        Q = rand_poly(rng, rng.randint(0, 1))
        num = padd(pmul(padd(pscale(pmul(r, pder(Q)), 2), pmul(Q, pder(r))), P),
                   pscale(pmul(pmul(r, pder(P)), Q), -2))
        den = padd(pmul(P, P), pscale(pmul(pmul(Q, Q), r), -1))
        if num == [0] or pdeg(den) < 1:
            continue
        i += 1
        out.append((f"deriv-log-{i:02d}", "deriv-log",
                    f"{par(num)}/(2*{par(r)}*{par(den)})*Sqrt[{pstr(r)}]", "elem"))
    # random R(x) r(x)^(k/n)
    for i in range(60):
        n = rng.choice([2, 2, 2, 3, 3, 3, 4, 4, 5, 6])
        k = rng.choice([kk for kk in range(-n + 1, n) if kk != 0 and
                        Fraction(kk, n).denominator == n])
        r = rand_radicand(rng, rng.randint(1, 4))
        p = rand_poly(rng, rng.randint(0, 2))
        q = rand_poly(rng, rng.randint(0, 2))
        e = Fraction(k, n)
        rad = (f"Sqrt[{pstr(r)}]" if e == Fraction(1, 2)
               else f"{par(r)}^({e.numerator}/{e.denominator})")
        f = f"{par(p)}*{rad}" if pdeg(q) <= 0 and q == [1] else \
            f"{par(p)}/{par(q)}*{rad}"
        out.append((f"random-{i + 1:03d}", "random", f, ""))
    return out


def corpus_line(cid, fam, f, expect, curve=None):
    if curve:
        return f'  {{"{cid}", "{fam}", "{f}", "{expect}", "{curve}"}}'
    return f'  {{"{cid}", "{fam}", "{f}", "{expect}"}}'


# --------------------------------------------------------------------------
# The general-curve corpus generators (--emit-general)
# --------------------------------------------------------------------------
# Bivariate polynomials are dicts {(i, j): c} for c x^i y^j.

def bnorm(a):
    return {k: v for k, v in a.items() if v != 0}


def badd(*ps):
    r = {}
    for p in ps:
        for k, v in p.items():
            r[k] = r.get(k, 0) + v
    return bnorm(r)


def bmul(a, b):
    r = {}
    for (i, j), u in a.items():
        for (k, l), v in b.items():
            r[(i + k, j + l)] = r.get((i + k, j + l), 0) + u * v
    return bnorm(r)


def bscale(a, c):
    return bnorm({k: c * v for k, v in a.items()})


def bdx(a):
    return bnorm({(i - 1, j): i * v for (i, j), v in a.items() if i > 0})


def bdy(a):
    return bnorm({(i, j - 1): j * v for (i, j), v in a.items() if j > 0})


def bstr(a):
    """Corpus syntax, y-degree then x-degree descending, explicit '*'."""
    if not a:
        return "0"
    terms = []
    for (i, j) in sorted(a, key=lambda k: (-k[1], -k[0])):
        c = a[(i, j)]
        mono = "*".join(([("x" if i == 1 else f"x^{i}")] if i else []) +
                        ([("y" if j == 1 else f"y^{j}")] if j else []))
        body = str(abs(c)) if not mono else (mono if abs(c) == 1 else f"{abs(c)}*{mono}")
        terms.append(("-" if c < 0 else "+", body))
    out = ("-" if terms[0][0] == "-" else "") + terms[0][1]
    for sg, body in terms[1:]:
        out += f" {sg} {body}"
    return out


def bparse(s):
    """The inverse of bstr for the curve strings of GENERAL_CURVES."""
    out = {}
    for sg, body in re.findall(r"([-+]?)\s*([^-+]+)", s.replace(" ", "")):
        c, i, j = 1, 0, 0
        for f in body.split("*"):
            m = re.fullmatch(r"([xy])(?:\^(\d+))?", f)
            if m:
                e = int(m.group(2) or 1)
                if m.group(1) == "x":
                    i += e
                else:
                    j += e
            else:
                c *= int(f)
        out[(i, j)] = out.get((i, j), 0) + (-c if sg == "-" else c)
    return bnorm(out)


def rand_b(rng, dx, dy, lo=-2, hi=2, terms=3):
    while True:
        a = bnorm({(rng.randint(0, dx), rng.randint(0, dy)): rng.randint(lo, hi)
                   for _ in range(terms)})
        if a:
            return a


def is_square_poly(p):
    """p (ints, lowest first) a square in Q[x]?  Leading-term square root."""
    p = [Fraction(v) for v in ptrim(p)]
    d = pdeg(p)
    if d < 0:
        return True
    if d % 2:
        return False
    lc = p[-1]
    num, den = lc.numerator, lc.denominator
    rn, rd = int(round(abs(num) ** 0.5)), int(round(den ** 0.5))
    if num < 0 or rn * rn != num or rd * rd != den:
        return False
    h = d // 2
    q = [Fraction(0)] * (h + 1)
    q[h] = Fraction(rn, rd)
    for k in range(h - 1, -1, -1):
        # coefficient of x^(h + k) in q^2 equals p[h + k]
        acc = sum(q[i] * q[h + k - i] for i in range(k + 1, h + 1) if 0 <= h + k - i <= h)
        q[k] = (p[h + k] - acc) / (2 * q[h])
    sq = [Fraction(0)] * (2 * h + 1)
    for i in range(h + 1):
        for j in range(h + 1):
            sq[i + j] += q[i] * q[j]
    return sq == p


# The explicit curves of the "curve-g<genus>" families (monic in y, absolutely
# irreducible; genus by AlgebraicCurveGenus).  y^3 - x^4 - x is a simple
# radical curve: there the general engine is compared with the radical one.
GENERAL_CURVES = [
    ("y^3 - y - x", 0), ("y^3 + x*y + x^3", 0), ("y^3 - x*y - 1", 0),
    ("y^4 - x*y^2 - x^3", 0),
    ("y^3 - x^2*y - x", 1), ("y^3 + y - x^2", 1), ("y^3 + 2*x*y - x^2 - 1", 1),
    ("y^4 + x*y - x^3", 2), ("y^5 - y - x^2", 2),
    ("y^3 + x^2*y - x^4 - 1", 3), ("y^4 + y - x^3", 3), ("y^3 - x^4 - x", 3),
]


def gen_general(seed=20261208):
    """The seeded sections of the general corpus:

    nested-deriv / nested-log    d/dx (A S) and d/dx log(U + S), S = Sqrt[P +
                                 Q Sqrt[R]] with P^2 - Q^2 R not a square (so
                                 S does not unnest)             expect elem
    nested-cube                  R(x) (P + Sqrt[R])^(1/3) and its derivative
    nested-random                p/q S, p/(q S)
    compositum-deriv/-log        d/dx (A (Sqrt[R1] + R2^(1/3))), d/dx log(U +
                                 Sqrt[R1] + R2^(1/3))           expect elem
    compositum-random            p/(q (Sqrt[R1] + R2^(1/3))), Sqrt[R1]/(q +
                                 R2^(1/3)) ...
    curve-g<g>                   per curve F: dA/dx, d log(p + q y), their sum
                                 (expect elem); random p(x, y)/q(x) and
                                 p(x)/(q(x) y) (expect elem when g = 0)."""
    rng = random.Random(seed)
    out = []

    def nested(rng):
        while True:
            P = rand_poly(rng, rng.randint(0, 2))
            Q = rand_poly(rng, rng.randint(0, 1))
            R = rand_radicand(rng, rng.randint(1, 3))
            if Q == [0] or is_square_poly(R):
                continue
            if is_square_poly(padd(pmul(P, P), pscale(pmul(pmul(Q, Q), R), -1))):
                continue
            q = "" if Q == [1] else ("-" if Q == [-1] else f"{par(Q)}*")
            inner = f"{pstr(P)} + {q}Sqrt[{pstr(R)}]" if P != [0] else f"{q}Sqrt[{pstr(R)}]"
            inner = inner.replace("+ -", "- ")
            return P, Q, R, f"Sqrt[{inner}]", inner
    # nested: derivatives of A S  (S' = (P' + Q' sqrt R + Q R'/(2 sqrt R))/(2 S))
    for i in range(12):
        P, Q, R, S, inner = nested(rng)
        A = rand_poly(rng, rng.randint(0, 2))
        dS = (f"({pstr(pder(P))} + {pstr(pder(Q))}*Sqrt[{pstr(R)}] + "
              f"{par(Q)}*{par(pder(R))}/(2*Sqrt[{pstr(R)}]))/(2*{S})")
        out.append((f"nested-deriv-{i + 1:02d}", "nested-deriv",
                    f"{par(pder(A))}*{S} + {par(A)}*{dS}", "elem", None))
    # nested: d/dx log(U + S) = (U' + S')/(U + S)
    for i in range(8):
        P, Q, R, S, inner = nested(rng)
        U = rand_poly(rng, rng.randint(0, 1))
        dS = (f"({pstr(pder(P))} + {pstr(pder(Q))}*Sqrt[{pstr(R)}] + "
              f"{par(Q)}*{par(pder(R))}/(2*Sqrt[{pstr(R)}]))/(2*{S})")
        out.append((f"nested-log-{i + 1:02d}", "nested-log",
                    f"({pstr(pder(U))} + {dS})/({pstr(U)} + {S})", "elem", None))
    # nested: random
    for i in range(10):
        P, Q, R, S, inner = nested(rng)
        p = rand_poly(rng, rng.randint(0, 2))
        q = rand_poly(rng, rng.randint(0, 2))
        f = f"{par(p)}/({pstr(q)})*{S}" if i % 2 == 0 else f"{par(p)}/(({pstr(q)})*{S})"
        out.append((f"nested-random-{i + 1:02d}", "nested-random", f, "", None))
    # nested cube roots: T = (P + Sqrt[R])^(1/3), and Sqrt[P + R^(1/3)]
    for i in range(8):
        P = rand_poly(rng, rng.randint(0, 2))
        R = rand_radicand(rng, rng.randint(1, 3))
        p = rand_poly(rng, rng.randint(0, 1))
        q = rand_poly(rng, rng.randint(0, 2))
        if i < 4:
            f = f"{par(p)}/({pstr(q)})*({pstr(P)} + Sqrt[{pstr(R)}])^(1/3)"
        else:
            f = f"{par(p)}/({pstr(q)})*Sqrt[{pstr(P)} + {par(R)}^(1/3)]"
        out.append((f"nested-cube-{i + 1:02d}", "nested-cube", f.replace("+ -", "- "), "", None))

    def comp(rng):
        R1 = rand_radicand(rng, rng.randint(1, 2))
        R2 = rand_radicand(rng, rng.randint(1, 2))
        return R1, R2, f"(Sqrt[{pstr(R1)}] + {par(R2)}^(1/3))"
    # compositum: d/dx (A W), W = Sqrt[R1] + R2^(1/3)
    for i in range(10):
        R1, R2, W = comp(rng)
        A = rand_poly(rng, rng.randint(0, 2))
        dW = (f"({par(pder(R1))}/(2*Sqrt[{pstr(R1)}]) + "
              f"{par(pder(R2))}/(3*{par(R2)}^(2/3)))")
        out.append((f"compositum-deriv-{i + 1:02d}", "compositum-deriv",
                    f"{par(pder(A))}*{W} + {par(A)}*{dW}", "elem", None))
    for i in range(8):
        R1, R2, W = comp(rng)
        U = rand_poly(rng, rng.randint(0, 1))
        dW = (f"({par(pder(R1))}/(2*Sqrt[{pstr(R1)}]) + "
              f"{par(pder(R2))}/(3*{par(R2)}^(2/3)))")
        out.append((f"compositum-log-{i + 1:02d}", "compositum-log",
                    f"({pstr(pder(U))} + {dW})/({pstr(U)} + {W[1:-1]})", "elem", None))
    for i in range(14):
        R1, R2, W = comp(rng)
        p = rand_poly(rng, rng.randint(0, 2))
        q = rand_poly(rng, rng.randint(0, 1))
        shape = i % 4
        if shape == 0:
            f = f"{par(p)}/(({pstr(q)})*{W})"
        elif shape == 1:
            f = f"{par(p)}*Sqrt[{pstr(R1)}]/({pstr(q)} + {par(R2)}^(1/3))"
        elif shape == 2:
            f = f"{par(p)}/({pstr(q)})*(Sqrt[{pstr(R1)}] + Sqrt[{pstr(R2)}])"
        else:
            f = f"{par(p)}/(Sqrt[{pstr(R1)}] + Sqrt[{pstr(R2)}] + {pstr(q)})"
        out.append((f"compositum-random-{i + 1:02d}", "compositum-random",
                    f.replace("+ -", "- "), "", None))
    # explicit curves
    X = lambda p: {(i, 0): v for i, v in enumerate(ptrim(p)) if v}
    for ci, (Fs, g) in enumerate(GENERAL_CURVES):
        F = bparse(Fs)
        n = max(j for (_, j) in F)
        Fx, Fy = bdx(F), bdy(F)
        fam = f"curve-g{g}"
        tag = f"curve{ci + 1:02d}"
        ex0 = "elem" if g == 0 else ""
        # dA/dx = (A_x F_y - A_y F_x)/F_y
        A = rand_b(rng, 2, n - 1)
        while not bdy(A):
            A = rand_b(rng, 2, n - 1)
        num = badd(bmul(bdx(A), Fy), bscale(bmul(bdy(A), Fx), -1))
        out.append((f"{tag}-alg", fam, f"({bstr(num)})/({bstr(Fy)})", "elem", Fs))
        # d log u = (u_x F_y - u_y F_x)/(F_y u), u = p(x) + q(x) y
        u = badd(X(rand_poly(rng, rng.randint(1, 2))),
                 bmul(X(rand_poly(rng, rng.randint(0, 1))), {(0, 1): 1}))
        num = badd(bmul(bdx(u), Fy), bscale(bmul(bdy(u), Fx), -1))
        out.append((f"{tag}-log", fam, f"({bstr(num)})/(({bstr(Fy)})*({bstr(u)}))", "elem", Fs))
        # their sum c dA + dlog u over the common denominator F_y u
        c = rng.choice([1, 2, -1])
        numA = badd(bmul(bdx(A), Fy), bscale(bmul(bdy(A), Fx), -1))
        tot = badd(bscale(bmul(numA, u), c), num)
        out.append((f"{tag}-mix", fam, f"({bstr(tot)})/(({bstr(Fy)})*({bstr(u)}))", "elem", Fs))
        # random p(x, y)/q(x), p(x)/(q(x) y), y^k/F_y
        p = rand_b(rng, 2, n - 1)
        q = rand_poly(rng, rng.randint(1, 2))
        out.append((f"{tag}-rand1", fam, f"({bstr(p)})/({pstr(q)})", ex0, Fs))
        p1 = rand_poly(rng, rng.randint(0, 1))
        q1 = rand_poly(rng, rng.randint(1, 2))
        out.append((f"{tag}-rand2", fam, f"{par(p1)}/(({pstr(q1)})*y)", ex0, Fs))
        k = rng.randint(0, n - 2)
        out.append((f"{tag}-holo", fam,
                    f"{'1' if k == 0 else ('y' if k == 1 else f'y^{k}')}/({bstr(Fy)})", ex0, Fs))
    return [(a, b, tidy(f), d, e) for a, b, f, d, e in out]


def tidy(f):
    """Cosmetic: '+ -c' -> '- c', '(0 + ' -> '(', '*1/(' -> '/('."""
    prev = None
    while prev != f:
        prev = f
        f = f.replace("+ -", "- ").replace("(0 + ", "(").replace("*1/(", "/(")
        f = re.sub(r"(^|[(\[])-1\*", r"\1-", f)
    check_syntax(f)
    return f


# --------------------------------------------------------------------------
# Mathilda
# --------------------------------------------------------------------------

def run_proc(cmd, timeout, stdin=None, cwd=REPO):
    t0 = time.time()
    try:
        pr = subprocess.run(cmd, input=stdin, capture_output=True, text=True,
                            timeout=timeout, cwd=cwd)
        return pr.stdout, pr.stderr, pr.returncode, time.time() - t0, False
    except subprocess.TimeoutExpired as e:
        def dec(s):
            return s.decode(errors="replace") if isinstance(s, bytes) else (s or "")
        return dec(e.stdout), dec(e.stderr), None, time.time() - t0, True


def mathilda_script(path, body):
    with open(path, "w") as fh:
        fh.write(body)


POINTS_TMPL = r"""
Stress`OkQ[f_, bases_, p_] := Module[{fv, bv},
  fv = Quiet[N[f /. x -> p, 30]]; bv = Quiet[N[bases /. x -> p, 30]];
  NumberQ[fv] && Im[fv] == 0 && Abs[fv] < 10^8 &&
    AllTrue[bv, (NumberQ[#] && Im[#] == 0 && # > 1/100) &]];
Stress`Pts[f_] := Module[{bases, good},
  bases = Cases[{f}, Power[b_, e_Rational] :> b, {0, Infinity}];
  good = Select[CANDS, Stress`OkQ[f, bases, #] &];
  If[Length[good] < 3,
    good = Join[good, Select[CANDS, (!MemberQ[good, #] &&
      NumberQ[Quiet[N[f /. x -> #, 30]]]) &]]];
  Take[good, UpTo[3]]];
Stress`CurvePts[f_, F_] := Module[{good = {}},
  Do[If[Length[good] < 3,
    With[{Fp = Expand[F /. x -> p]},
      If[Exponent[Fp, y] == Exponent[F, y] && Discriminant[Fp, y] =!= 0,
        Do[With[{r0 = Root[Function[Evaluate[Fp /. y -> Slot[1]]], k]},
          With[{rv = Quiet[N[r0, 30]], fv = Quiet[N[f /. {x -> p, y -> r0}, 30]]},
            If[NumberQ[rv] && Im[rv] == 0 && NumberQ[fv] && Im[fv] == 0 && Abs[fv] < 10^8 &&
               Length[good] < 3 && FreeQ[good, {p, _}],
              AppendTo[good, {p, r0}]]]], {k, Exponent[Fp, y]}]]]], {p, CANDS}];
  good];
"""


def mathilda_points(mbin, cases, tmpdir):
    """Phase 0: three evaluation points per case, all cases in one process
    (with a per-case fallback if that process fails)."""
    cands = "{" + ", ".join(CANDIDATES) + "}"
    pre = POINTS_TMPL.replace("CANDS", cands)

    def call(c):
        if c.get("curve"):
            return f'Stress`CurvePts[({c["f"]}), ({c["curve"]})]'
        return f'Stress`Pts[({c["f"]}) /. a -> {A0}]'

    def batch(cs):
        body = pre + "".join(
            f'Print["@@PTS {c["id"]} ", InputForm[TimeConstrained['
            f'{call(c)}, 20, {{}}]]];\n' for c in cs)
        path = os.path.join(tmpdir, f"pts_{cs[0]['id']}.m")
        mathilda_script(path, body)
        out, _, rc, _, to = run_proc([mbin, "-file", path], 30 + 20 * len(cs))
        res = {}
        for m in re.finditer(r"^@@PTS (\S+) \{(.*)\}\s*$", out, re.M):
            body = m.group(2).strip()
            if body.startswith("{"):
                # curve points {p, Root[...]}: kept as Mathilda input strings
                res[m.group(1)] = ["{" + t.strip().rstrip(",").strip() for t in
                                   body[1:].split("}, {")] if body else []
                res[m.group(1)] = [t if t.endswith("}") else t + "}"
                                   for t in res[m.group(1)]]
            else:
                res[m.group(1)] = [s.strip() for s in body.split(",") if s.strip()]
        return res

    res = {}
    for i in range(0, len(cases), 50):
        res.update(batch(cases[i:i + 50]))
    for c in cases:
        if c["id"] not in res:
            res.update(batch([c]))
        c["points"] = res.get(c["id"]) or ([] if c.get("curve") else CANDIDATES[:3])


RUN_TMPL = r"""
PRELUDE
f = (INTEGRAND);
pts = POINTS;
{t, r} = AbsoluteTiming[TimeConstrained[Quiet[WORKER[f, x]], TIMEOUT, $Aborted]];
Print["@@TIME ", InputForm[N[t]]];
Print["@@RES ", InputForm[r]];
status = Which[
  r === $Aborted, "timeout",
  ListQ[r] && Length[r] == 2 && StringQ[r[[1]]], r[[1]],
  !FreeQ[r, Integrate | WORKER], "unevaluated",
  True, "elem"];
Print["@@STATUS ", status];
Print["@@ENGINE ", Trager`$LastEngine];
If[status === "elem",
  d = Quiet[D[r, x] - f];
  Print["@@PZQ ", TimeConstrained[Quiet[PossibleZeroQ[d]], 30, $Aborted]];
  Do[
    Module[{dv = TimeConstrained[Quiet[N[(d /. a -> A0) /. x -> p, 40]], 10, $Aborted],
            fv = Quiet[N[(f /. a -> A0) /. x -> p, 40]], ok},
      ok = If[NumberQ[dv] && NumberQ[fv],
        If[Abs[dv] <= 10^-TOL Max[1, Abs[fv]], "ok", "bad"], "na"];
      Print["@@NUM ", InputForm[p], " ", ok, " ",
        InputForm[If[NumberQ[dv], N[Abs[dv], 6], dv]]]],
    {p, pts}]];
Print["@@DONE"];
"""


CURVE_TMPL = r"""
Trager`$GeneralCurves = True;
Integrate`Trager[x, x];
f = (INTEGRAND);
F = (CURVE);
pts = POINTS;
{t, r} = AbsoluteTiming[TimeConstrained[Quiet[Trager`TragerIntegrateCurve[f, {F, y}, x]], TIMEOUT, $Aborted]];
Print["@@TIME ", InputForm[N[t]]];
Print["@@RES ", InputForm[r]];
status = Which[
  r === $Aborted, "timeout",
  ListQ[r] && Length[r] == 2 && StringQ[r[[1]]], r[[1]],
  !FreeQ[r, Trager`TragerIntegrateCurve], "unevaluated",
  True, "elem"];
Print["@@STATUS ", status];
Print["@@ENGINE ", Trager`$LastEngine];
If[status === "elem",
  (* dR/dx on the curve: y' = -F_x/F_y; the numerator reduced modulo F *)
  d = Quiet[D[r, x] - D[r, y] D[F, x]/D[F, y] - f];
  Print["@@PZQ ", TimeConstrained[Quiet[PossibleZeroQ[Expand[
    PolynomialRemainder[Expand[Numerator[Together[d]]], Expand[F], y]]]], 30, $Aborted]];
  Do[
    Module[{dv = TimeConstrained[Quiet[N[d /. {x -> pt[[1]], y -> pt[[2]]}, 40]], 10, $Aborted],
            fv = Quiet[N[f /. {x -> pt[[1]], y -> pt[[2]]}, 40]], ok},
      ok = If[NumberQ[dv] && NumberQ[fv],
        If[Abs[dv] <= 10^-TOL Max[1, Abs[fv]], "ok", "bad"], "na"];
      Print["@@NUM ", InputForm[pt[[1]]], " ", ok, " ",
        InputForm[If[NumberQ[dv], N[Abs[dv], 6], dv]]]],
    {pt, pts}]];
Print["@@DONE"];
"""


def run_mathilda(mbin, case, method, timeout, tmpdir, general=False):
    if case.get("curve"):
        body = (CURVE_TMPL.replace("INTEGRAND", case["f"])
                .replace("CURVE", case["curve"])
                .replace("POINTS", "{" + ", ".join(case["points"]) + "}")
                .replace("TIMEOUT", str(timeout)).replace("TOL", str(TOL_EXP)))
    else:
        body = (RUN_TMPL.replace("PRELUDE", "Trager`$GeneralCurves = True;" if general else "")
                .replace("INTEGRAND", case["f"])
                .replace("POINTS", "{" + ", ".join(case["points"]) + "}")
                .replace("WORKER", "Integrate`" + method)
                .replace("TIMEOUT", str(timeout)).replace("TOL", str(TOL_EXP))
                .replace("A0", A0))
    path = os.path.join(tmpdir, f"{case['id']}_{method}.m")
    mathilda_script(path, body)
    out, err, rc, wall, to = run_proc([mbin, "-file", path],
                                      timeout + VERIFY_BUDGET)
    rec = {"wall": round(wall, 3)}

    def grab(tag):
        m = re.search(rf"^@@{tag} (.*)$", out, re.M)
        return m.group(1).strip() if m else None
    t = grab("TIME")
    rec["time"] = float(re.sub(r"`.*", "", t)) if t and re.match(r"[\d.]", t) else None
    rec["result"] = grab("RES")
    eng = grab("ENGINE")
    if eng in ("Radical", "General"):
        rec["engine"] = eng
    st = grab("STATUS")
    if to and st is None:
        rec.update(status="TIMEOUT", detail="process timeout")
        rec["time"] = rec["time"] or round(wall, 3)
        return rec
    if st is None:
        rec.update(status="ERROR",
                   detail=f"rc={rc}; " + (err.strip()[-400:] or out.strip()[-400:]))
        return rec
    if st == "timeout":
        rec.update(status="TIMEOUT", detail="TimeConstrained")
    elif st == "not elementary":
        rec.update(status="NONELEM", detail=rec["result"])
    elif st in ("failed", "unevaluated", "implementation incomplete"):
        rec.update(status="DECLINE", detail=rec["result"])
    elif st == "elem":
        pzq = grab("PZQ")
        nums = re.findall(r"^@@NUM (\S+) (ok|bad|na) (.*)$", out, re.M)
        rec["pzq"] = pzq
        rec["numeric"] = [list(n) for n in nums]
        # The 40-digit numeric check is decisive: a PossibleZeroQ False
        # contradicted by three exact-point checks is a PossibleZeroQ false
        # negative (reported separately), not a wrong antiderivative.
        bad = any(n[1] == "bad" for n in nums)
        okn = sum(n[1] == "ok" for n in nums)
        if bad:
            rec["status"] = "WRONG"
        elif okn == len(nums) and okn >= 2:
            rec["status"] = "ELEM"
            if pzq == "False":
                rec["pzq_false_negative"] = True
                rec["detail"] = "PossibleZeroQ[D[F, x] - f] is False, numeric check passes"
        elif pzq == "True":
            rec["status"] = "ELEM"
            rec["detail"] = "verified by PossibleZeroQ only (numeric check incomplete)"
        else:
            rec["status"] = "WRONG"
            rec["detail"] = ("could not be verified (PossibleZeroQ %s, %d/%d points)"
                             % (pzq, okn, len(nums)))
    else:
        rec.update(status="ERROR", detail=f"unknown status {st}")
    return rec


# --------------------------------------------------------------------------
# FriCAS
# --------------------------------------------------------------------------

def fricas_script(case, outfile):
    curve = case.get("curve")
    f = to_fricas_curve(case["f"]) if curve else to_fricas(case["f"])
    L = [")set output algebra off", ")set messages type off",
         f'tf : TextFile := open("{outfile}", "output")',
         'writeLine!(tf, "START")', "flush(tf)"]
    if curve:
        Fy = re.sub(r"\by\b", "Y", to_fricas(curve))
        L.append(f"ry := rootOf({Fy}, Y)")
    L += [f"f := {f}",
         ")set messages time on",
         "r := integrate(f, x)",
         ")set messages time off",
         'writeLine!(tf, concat("RES ", unparse(r::InputForm)))', "flush(tf)"]
    if curve:
        # exact: D(r, x) - f in FriCAS's algebraic-function arithmetic
        L += ["z := D(r, x) - f",
              'writeLine!(tf, if zero?(z) then "ZERO true" else "ZERO false")',
              "flush(tf)", 'writeLine!(tf, "DONE")', "close!(tf)", ")quit"]
        return "\n".join(L) + "\n"
    for p in case["points"]:
        L.append(f"c := complexNumeric(eval(eval(D(r, x) - f, a, {A0}), x, {p}), 40)")
        L.append(f"cf := complexNumeric(eval(eval(f, a, {A0}), x, {p}), 40)")
        L.append(f'writeLine!(tf, concat(["NUM {p} ", '
                 f'unparse(convert(sqrt(norm(c)))@InputForm), " ", '
                 f'unparse(convert(sqrt(norm(cf)))@InputForm)]))')
        L.append("flush(tf)")
    L += ['writeLine!(tf, "DONE")', "close!(tf)", ")quit"]
    return "\n".join(L) + "\n"


def fricas_float(s):
    s = s.strip()
    m = re.fullmatch(r"float\((-?\d+),\s*(-?\d+),\s*(\d+)\)", s)
    if m:
        mant, ex, base = int(m.group(1)), int(m.group(2)), int(m.group(3))
        return Fraction(mant) * Fraction(base) ** ex
    try:
        return Fraction(s)
    except (ValueError, ZeroDivisionError):
        return None


def run_fricas(fbin, case, timeout, tmpdir):
    outfile = os.path.join(tmpdir, f"{case['id']}_fricas.txt")
    if os.path.exists(outfile):
        os.unlink(outfile)
    # each FriCAS in a directory of its own: a session writes its history
    # file into the working directory, and concurrent sessions sharing one
    # failed with "File is not writable"
    wdir = os.path.join(tmpdir, f"{case['id']}_fricas_wd")
    os.makedirs(wdir, exist_ok=True)
    out, err, rc, wall, to = run_proc([fbin, "-nosman"], timeout,
                                      stdin=fricas_script(case, outfile), cwd=wdir)
    rec = {"wall": round(wall, 3)}
    m = re.search(r"Time: .*?= ([\d.]+) sec", out)
    rec["time"] = float(m.group(1)) if m else None
    lines = open(outfile).read().splitlines() if os.path.exists(outfile) else []
    res = [ln[4:] for ln in lines if ln.startswith("RES ")]
    rec["result"] = res[0] if res else None
    if not res:
        if to:
            rec.update(status="TIMEOUT", time=rec["time"] or round(wall, 3))
        else:
            em = re.search(r">> (?:Error detected within library code:\s*)?(.*?)\n",
                           out)
            rec.update(status="ERROR",
                       detail=(em.group(1).strip() if em else out.strip()[-300:]))
        return rec
    r = res[0]
    if r == "r":            # integrate signalled an error, r was never bound
        em = re.search(r">> (?:Error detected within library code:\s*)?(.*?)\n\s*\n",
                       out, re.S)
        rec.update(status="ERROR", result=None,
                   detail=(re.sub(r"\s+", " ", em.group(1)).strip() if em
                           else "integrate failed"))
        return rec
    if "integral(" in r:
        rec["status"] = "NONELEM"
        return rec
    if r.startswith("["):
        rec.update(status="ERROR", detail="list of results (parameter case split)")
        return rec
    if case.get("curve"):
        # An answer FriCAS cannot reduce to zero still counts as an answer, so
        # that a Mathilda non-elementary verdict against it surfaces as DISAGREE
        # for a look by hand rather than hiding as NONELEM-UNCONFIRMED.
        rec["status"] = "ELEM"
        if "ZERO true" not in lines:
            rec["detail"] = "unverified (D(r, x) - f not reduced to zero by FriCAS)"
        return rec
    nums = []
    for ln in lines:
        mm = re.match(r"NUM (\S+) (float\([^)]*\)|\S+) (float\([^)]*\)|\S+)$", ln)
        if mm:
            dv, fv = fricas_float(mm.group(2)), fricas_float(mm.group(3))
            if dv is None or fv is None:
                nums.append([mm.group(1), "na", mm.group(2)])
            else:
                ok = dv <= Fraction(1, 10 ** TOL_EXP) * max(1, fv)
                nums.append([mm.group(1), "ok" if ok else "bad",
                             f"{float(dv):.3g}"])
    rec["numeric"] = nums
    if any(n[1] == "bad" for n in nums):
        rec["status"] = "BAD"
    elif any(n[1] == "ok" for n in nums):
        rec["status"] = "ELEM"
    else:
        rec.update(status="ELEM", detail="unverified (numeric check failed to run)")
    return rec


# --------------------------------------------------------------------------
# Classification and reports
# --------------------------------------------------------------------------

def classify(m, fr, expect):
    ms, fs = m["status"], fr["status"]
    f_elem = fs == "ELEM"
    if ms == "WRONG":
        return "WRONG"
    if ms == "NONELEM":
        if f_elem or expect == "elem":
            return "DISAGREE"
        return "AGREE-NONELEM" if fs == "NONELEM" else "NONELEM-UNCONFIRMED"
    if ms == "ELEM":
        return "AGREE-ELEM" if f_elem else "MATHILDA-ONLY"
    if ms in ("DECLINE", "TIMEOUT") and f_elem:
        return "FRICAS-ONLY"
    if ms == "DECLINE":
        return "NEITHER"
    return ms            # TIMEOUT / ERROR


def trunc(s, n=160):
    s = "" if s is None else str(s)
    return s if len(s) <= n else s[:n] + "..."


def md_cell(s, n=120):
    return trunc(s, n).replace("|", "\\|").replace("\n", " ")


def tstats(xs):
    xs = [v for v in xs if v is not None]
    if not xs:
        return "-", "-", "-", 0
    return (f"{statistics.median(xs):.3f}", f"{statistics.mean(xs):.3f}",
            f"{max(xs):.3f}", len(xs))


RESULT_CAP = 4000


def json_capped(rec):
    """rec with every "result" string longer than RESULT_CAP truncated."""
    def cap(d):
        if isinstance(d, dict):
            return {k: (v[:RESULT_CAP] + "...[truncated]" if k == "result" and isinstance(v, str)
                        and len(v) > RESULT_CAP else cap(v)) for k, v in d.items()}
        return d
    return cap(rec)


def write_reports(recs, args, elapsed):
    counts = {mt: {c: 0 for c in CLASSES} for mt in METHODS}
    fams = {}
    for r in recs:
        for mt in METHODS:
            counts[mt][r["class"][mt]] += 1
            fams.setdefault(r["family"], {m2: {} for m2 in METHODS})
            d = fams[r["family"]][mt]
            d[r["class"][mt]] = d.get(r["class"][mt], 0) + 1
    L = ["# Trager vs FriCAS stress report" + (" (general curves)" if args.general else ""), "",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by "
         f"`tools/trager_fricas_stress.py{' --general' if args.general else ''}` over "
         f"`tests/data/{os.path.basename(args.corpus)}` "
         f"({len(recs)} cases, timeout {args.timeout} s per case and system, "
         f"{args.jobs} jobs, {elapsed:.0f} s wall).", "",
         "Classes: see the docstring of the tool.  WRONG and DISAGREE are hard "
         "failures; FRICAS-ONLY ratchets against `BASELINE`.", "",
         "## Summary", "",
         "| class | " + " | ".join(METHODS) + " |",
         "|---|" + "---:|" * len(METHODS)]
    for c in CLASSES:
        L.append(f"| {c} | " + " | ".join(str(counts[mt][c]) for mt in METHODS) + " |")
    fst = {}
    for r in recs:
        fst[r["fricas"]["status"]] = fst.get(r["fricas"]["status"], 0) + 1
    L += ["", "FriCAS outcomes: " + ", ".join(f"{k} {v}" for k, v in sorted(fst.items()))
          + " (BAD = FriCAS antiderivative failed its own derivative check).", ""]
    L += ["## Per family", "",
          "| family | n | " + " | ".join(METHODS) + " |",
          "|---|---:|" + "---|" * len(METHODS)]
    for fam in sorted(fams):
        n = sum(fams[fam][METHODS[0]].values())
        cells = [", ".join(f"{k} {v}" for k, v in sorted(fams[fam][mt].items()))
                 for mt in METHODS]
        L.append(f"| {fam} | {n} | " + " | ".join(cells) + " |")
    engs = {}
    for r in recs:
        e = r["mathilda"][METHODS[0]].get("engine")
        if e:
            engs.setdefault(r["family"], {}).setdefault(e, 0)
            engs[r["family"]][e] += 1
    if args.general:
        L += ["", "### Engine reached (Trager`$LastEngine)", "",
              "| family | Radical | General |", "|---|---:|---:|"]
        for fam in sorted(engs):
            L.append(f"| {fam} | {engs[fam].get('Radical', 0)} | {engs[fam].get('General', 0)} |")
    # timing
    L += ["", "## Timing (seconds; Mathilda: AbsoluteTiming of the worker; "
          "FriCAS: its own `Time:` total for integrate)", "",
          "| system | median | mean | max | n |", "|---|---:|---:|---:|---:|"]
    for mt in METHODS:
        L.append(f"| Mathilda {mt} | " + " | ".join(
            map(str, tstats([r["mathilda"][mt].get("time") for r in recs]))) + " |")
    L.append("| FriCAS | " + " | ".join(
        map(str, tstats([r["fricas"].get("time") for r in recs]))) + " |")
    slow = []
    for r in recs:
        ft = r["fricas"].get("time")
        for mt in METHODS:
            t = r["mathilda"][mt].get("time")
            if t is not None and ft is not None and t > 0.1 and \
                    t > 10 * max(ft, 0.01):
                slow.append((r["id"], mt, t, ft))
    L += ["", f"### Mathilda > 10x slower than FriCAS ({len(slow)})", ""]
    if slow:
        L += ["| id | method | Mathilda s | FriCAS s |", "|---|---|---:|---:|"]
        L += [f"| {a} | {b} | {c:.3f} | {d:.2f} |" for a, b, c, d in slow]
    # problem lists
    L += ["", "## Hard failures and gaps", ""]
    for title, pred in (("WRONG", lambda r, mt: r["class"][mt] == "WRONG"),
                        ("DISAGREE", lambda r, mt: r["class"][mt] == "DISAGREE"),
                        ("FRICAS-ONLY", lambda r, mt: r["class"][mt] == "FRICAS-ONLY")):
        rows = [(r, mt) for r in recs for mt in METHODS if pred(r, mt)]
        L += [f"### {title} ({len(rows)})", ""]
        for r, mt in rows:
            m = r["mathilda"][mt]
            L.append(f"- `{r['id']}` [{mt}] `{r['f']}`"
                     + (f" on `{r['curve']} = 0`" if r.get("curve") else "")
                     + f" -- Mathilda: {m['status']} "
                     f"`{md_cell(m.get('result'), 200)}`; FriCAS: "
                     f"{r['fricas']['status']} `{md_cell(r['fricas'].get('result'), 200)}`")
        L.append("")
    pzf = [(r, mt) for r in recs for mt in METHODS
           if r["mathilda"][mt].get("pzq_false_negative")]
    L += [f"### PossibleZeroQ false negatives ({len(pzf)})", "",
          "Verified antiderivatives (40-digit check at every point) for which "
          "`PossibleZeroQ[D[F, x] - f]` returned False -- a PossibleZeroQ bug, "
          "not an integrator bug.", ""]
    for r, mt in pzf:
        L.append(f"- `{r['id']}` [{mt}] `{r['f']}`: "
                 f"`{md_cell(r['mathilda'][mt].get('result'), 200)}`")
    L.append("")
    badf = [r for r in recs if r["fricas"]["status"] == "BAD"]
    L += [f"### FriCAS answers failing their derivative check ({len(badf)})", ""]
    for r in badf:
        L.append(f"- `{r['id']}` `{r['f']}`: `{md_cell(r['fricas'].get('result'), 200)}` "
                 f"numeric {r['fricas'].get('numeric')}")
    L += ["", "## All cases", "",
          "| id | family | integrand | expect | " +
          " | ".join(f"{mt} | s" for mt in METHODS) + " | FriCAS | s | " +
          " | ".join(f"class {mt}" for mt in METHODS) + " |",
          "|---|---|---|---|" + "---|---:|" * len(METHODS) + "---|---:|" +
          "---|" * len(METHODS)]

    def ts(v):
        return "-" if v is None else f"{v:.3f}"
    for r in recs:
        fr = r["fricas"]
        integrand = r["f"] + (f"  on  {r['curve']} = 0" if r.get("curve") else "")
        cells = []
        for mt in METHODS:
            m = r["mathilda"][mt]
            st = m["status"] + (f" ({m['engine']})" if args.general and m.get("engine") else "")
            cells.append(f"{st} | {ts(m.get('time'))}")
        L.append(f"| {r['id']} | {r['family']} | `{md_cell(integrand, 110)}` | "
                 f"{r['expect']} | " + " | ".join(cells) + f" | {fr['status']} | "
                 f"{ts(fr.get('time'))} | " +
                 " | ".join(r["class"][mt] for mt in METHODS) + " |")
    with open(args.report_md, "w") as fh:
        fh.write("\n".join(L) + "\n")
    # result strings are capped: FriCAS answers over large residue fields run
    # to megabytes (an 83 MB report); the Markdown shows 200 characters anyway
    recs = [json_capped(r) for r in recs]
    with open(args.report_json, "w") as fh:
        json.dump({"generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
                   "timeout": args.timeout, "counts": counts,
                   "baseline": BASELINE_GENERAL if args.general else BASELINE,
                   "cases": recs}, fh, indent=1)
    return counts


def main():
    global METHODS
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--filter", default=None, help="regex on id, family or integrand")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--corpus", default=CORPUS)
    ap.add_argument("--report-md", default=None)
    ap.add_argument("--report-json", default=None)
    ap.add_argument("--param", action="store_true",
                    help="parametric run: one integer coefficient of each integrand becomes "
                         "k+a (a symbolic parameter); the derivative checks take a = 1/7; "
                         "reports go to trager_stress_param_report.*, no FRICAS-ONLY ratchet")
    ap.add_argument("--emit-random", action="store_true",
                    help="print the seeded corpus sections and exit")
    ap.add_argument("--general", action="store_true",
                    help="the general-curve corpus (nested radicals, composita, explicit "
                         "curves), Method -> Trager only, reports trager_general_report.*")
    ap.add_argument("--no-ddi", action="store_true",
                    help="--general without the nested-radical integrands of ddi_vol1_corpus.m")
    ap.add_argument("--emit-general", action="store_true",
                    help="print the seeded sections of the general corpus and exit")
    args = ap.parse_args()

    if args.emit_random:
        print(",\n".join(corpus_line(*t) for t in gen_seeded()))
        return 0
    if args.emit_general:
        print(",\n".join(corpus_line(*t) for t in gen_general()))
        return 0

    fbin = find_fricas()
    if not fbin:
        print("trager_fricas_stress: fricas not found -- skipping (exit 0)")
        return 0
    mbin = find_mathilda()
    if not os.path.exists(mbin):
        print(f"trager_fricas_stress: Mathilda binary {mbin} not found")
        return 1

    baseline = BASELINE
    if args.general:
        METHODS = GENERAL_METHODS
        baseline = BASELINE_GENERAL
        if args.corpus == CORPUS:
            args.corpus = GENERAL_CORPUS
        if args.param:
            raise SystemExit("--param and --general do not combine")
    cases = load_corpus(args.corpus)
    if args.general and not args.no_ddi:
        cases += load_ddi_nested()
    if args.filter:
        rx = re.compile(args.filter)
        cases = [c for c in cases if rx.search(c["id"]) or rx.search(c["family"])
                 or rx.search(c["f"])]
    if args.param:
        pc = []
        for c in cases:
            fp = parametrize(c["f"])
            if fp is not None:
                check_syntax(fp)
                # the corpus' theorem-backed expect is about the unparametrised f
                pc.append(dict(c, id=c["id"] + "-p", f=fp, expect=""))
        cases = pc
    if args.limit:
        cases = cases[:args.limit]
    partial = bool(args.filter or args.limit)
    stem = ("trager_stress_param_report" if args.param else
            "trager_general_report" if args.general else "trager_stress_report")
    # A partial run must not overwrite the checked-in full report.
    if args.report_md is None:
        args.report_md = os.path.join(os.path.dirname(REPORT_MD), stem + ".md") if not partial else \
            os.path.join(tempfile.gettempdir(), stem + ".md")
    if args.report_json is None:
        args.report_json = os.path.join(os.path.dirname(REPORT_JSON), stem + ".json") if not partial else \
            os.path.join(tempfile.gettempdir(), stem + ".json")

    t0 = time.time()
    tmpdir = tempfile.mkdtemp(prefix="trager_stress_")
    print(f"trager_fricas_stress: {len(cases)} cases, {args.jobs} jobs, "
          f"timeout {args.timeout} s; scratch {tmpdir}", flush=True)
    mathilda_points(mbin, cases, tmpdir)

    lock = threading.Lock()
    done = [0]

    def work(c):
        rec = {"id": c["id"], "family": c["family"], "f": c["f"],
               "expect": c["expect"], "points": c["points"],
               "fricas_input": (to_fricas_curve(c["f"]) if c.get("curve")
                                else to_fricas(c["f"])), "mathilda": {}}
        if c.get("curve"):
            rec["curve"] = c["curve"]
        for mt in METHODS:
            rec["mathilda"][mt] = run_mathilda(mbin, c, mt, args.timeout, tmpdir,
                                               general=args.general)
        rec["fricas"] = run_fricas(fbin, c, args.timeout, tmpdir)
        rec["class"] = {mt: classify(rec["mathilda"][mt], rec["fricas"], c["expect"])
                        for mt in METHODS}
        with lock:
            done[0] += 1
            flag = " <<<" if any(rec["class"][mt] in HARD + ("FRICAS-ONLY",)
                                 for mt in METHODS) else ""
            cls = " ".join(f"{mt} {rec['class'][mt]:<20}" for mt in METHODS)
            print(f"[{done[0]:3d}/{len(cases)}] {c['id']:<22} {cls}"
                  f" F {rec['fricas']['status']}{flag}", flush=True)
        return rec

    with cf.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        recs = list(ex.map(work, cases))
    fails = [r["fricas"].get("detail") for r in recs if r["fricas"]["status"] == "ERROR"]
    if recs and len(fails) == len(recs):
        # every FriCAS run failed: the harness, not the integrals (a sandbox
        # that keeps FriCAS from writing its result file under $TMPDIR -- set
        # TMPDIR to a writable directory)
        print(f"trager_fricas_stress: every FriCAS run failed ({fails[0]}); no report written")
        return 2
    shutil.rmtree(tmpdir, ignore_errors=True)
    counts = write_reports(recs, args, time.time() - t0)

    print("\n%-20s" % "class" + "".join(" %13s" % mt for mt in METHODS))
    for c in CLASSES:
        print("%-20s" % c + "".join(" %13d" % counts[mt][c] for mt in METHODS))
    print(f"reports: {args.report_md}, {args.report_json}")

    fail = False
    for mt in METHODS:
        for c in HARD:
            if counts[mt][c]:
                fail = True
                ids = [r["id"] for r in recs if r["class"][mt] == c]
                print(f"FAIL [{mt}] {c}: {', '.join(ids)}")
        n = counts[mt]["FRICAS-ONLY"]
        if args.param:
            pass        # the parametric run reports its gaps; BASELINE is the plain corpus'
        elif not partial and n > baseline[mt]:
            fail = True
            print(f"FAIL [{mt}] FRICAS-ONLY {n} > BASELINE {baseline[mt]}")
        elif not partial and n < baseline[mt]:
            print(f"note [{mt}] FRICAS-ONLY {n} < BASELINE {baseline[mt]}: "
                  f"lower the BASELINE (ratchet)")
    if args.check:
        return 1 if fail else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
