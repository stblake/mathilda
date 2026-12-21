#!/usr/bin/env python3.11
"""277-hypergeometric -- the Python column (SciPy, mpmath, sympy).  See
hypergeometric.m for the cases, labels and CHECK formula.

    HPC_PYTHON=/usr/local/bin/python3.11 python3 benchmarks/run_all.py --only 277
    python3.11 benchmarks/277-hypergeometric/hypergeometric.py

What each class runs on (the natural tool, the fastest that has the function):
  mreal  scipy.special hyp0f1 / hyp1f1 / hyperu / hyp2f1; 3F2 has no SciPy
         equivalent, so mpmath.hyp3f2 at mp.dps = 15.  The regularized heads
         have no SciPy equivalent either: F(...) * rgamma(b) (SciPy's own rgamma).
  mcplx  scipy for 0F1, 1F1, 2F1 (complex z, real parameters); hyperu takes no
         complex z in SciPy, so U and 3F2 go to mpmath at dps 15.
  mpfr*  mpmath at mp.dps = 30 / 100 (inputs rounded to that precision first,
         outside the timing, as N[pts, 30] is on the .m side).
  exact  sympy: hyper([...], [...], z).evalf(30) on exact Rationals (sympy has
         no Kummer U: SKIP); the regularized ones as (hyper / gamma(b)).evalf(30).
  vec.*  one SciPy ufunc call on a numpy array of 10^5 points; the mpmath-only
         cases (3F2, U complex) loop mpmath over the array at dps 15, timed
         once (bench_once), as the .m side times every packed case once.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from harness import bench, bench_once, check, require
from fractions import Fraction
import math, cmath
import numpy as np
import scipy.special as sc
import mpmath
import sympy

require(["scipy.special:hyp0f1", "scipy.special:hyp1f1", "scipy.special:hyperu",
         "scipy.special:hyp2f1", "mpmath:hyp3f2", "sympy:hyper"])

PTS = {}
PTSC = {}
VEC = {}
PTS["0F1"] = [("1/2", "5/2"),
    ("3/2", "-1/2"),
    ("13/4", "41/4"),
    ("21/2", "-121/4"),
    ("101/2", "301/2"),
    ("3/2", "-2001/2"),
    ("-5/2", "7/2"),
    ("1/3", "1/10"),
    ("7/3", "-1/100"),
    ("5", "50"),
    ("21/2", "2001/2"),
    ("1/2", "-401/4"),
    ("2", "1/1000"),
    ("40", "-400"),
    ("3/4", "250"),
    ("2/3", "-7"),
    ("9", "-81/2"),
    ("1/5", "3"),
    ("17/2", "-1"),
    ("6", "20")]
PTSC["0F1"] = [("1/2", "5/2", "1"),
    ("3/2", "-1/2", "2"),
    ("13/4", "41/4", "-3"),
    ("21/2", "-121/4", "5"),
    ("101/2", "301/2", "10"),
    ("3/2", "-2001/2", "1"),
    ("-5/2", "7/2", "1/2"),
    ("1/3", "1/10", "1/10"),
    ("7/3", "-1/100", "1/7"),
    ("5", "50", "50"),
    ("21/2", "2001/2", "-20"),
    ("1/2", "-401/4", "3"),
    ("2", "1/1000", "1/3"),
    ("40", "-400", "40"),
    ("3/4", "250", "-5"),
    ("2/3", "-7", "1"),
    ("9", "-81/2", "1"),
    ("1/5", "3", "2"),
    ("17/2", "-1", "-1/2"),
    ("6", "20", "4")]
VEC["0F1"] = (['3/2'], "-50", "50", "1/2")
PTS["1F1"] = [("1/2", "3/2", "5/2"),
    ("1", "2", "-40"),
    ("-5/2", "7/2", "10"),
    ("13/4", "1/4", "-30"),
    ("1/3", "5/3", "100"),
    ("10", "20", "-50"),
    ("-20", "3/2", "5"),
    ("2", "5/2", "1/100"),
    ("101/2", "51/2", "-301/4"),
    ("3/4", "-5/2", "7/2"),
    ("1/2", "3/2", "-200"),
    ("7", "1/2", "25"),
    ("1/5", "9/5", "2/5"),
    ("-7/2", "1/3", "-12"),
    ("40", "41/2", "-3"),
    ("2/3", "4", "-500"),
    ("1", "1/2", "1/2"),
    ("-30", "5", "20"),
    ("5/2", "3/2", "300"),
    ("1/4", "7", "-7/10")]
PTSC["1F1"] = [("1/2", "3/2", "5/2", "1"),
    ("1", "2", "-40", "3"),
    ("-5/2", "7/2", "10", "2"),
    ("13/4", "1/4", "-30", "-5"),
    ("1/3", "5/3", "100", "10"),
    ("10", "20", "-50", "1"),
    ("-20", "3/2", "5", "1"),
    ("2", "5/2", "1/100", "1/10"),
    ("101/2", "51/2", "-301/4", "4"),
    ("3/4", "-5/2", "7/2", "1/2"),
    ("1/2", "3/2", "-200", "7"),
    ("7", "1/2", "25", "-3"),
    ("1/5", "9/5", "2/5", "1"),
    ("-7/2", "1/3", "-12", "2"),
    ("40", "41/2", "-3", "1"),
    ("2/3", "4", "-500", "20"),
    ("1", "1/2", "1/2", "1/2"),
    ("-30", "5", "20", "3"),
    ("5/2", "3/2", "300", "-10"),
    ("1/4", "7", "-7/10", "1/5")]
VEC["1F1"] = (['1/2', '3/2'], "-30", "30", "1/2")
PTS["U"] = [("1/2", "3/2", "5/2"),
    ("1", "2", "1/10"),
    ("-5/2", "7/2", "10"),
    ("13/4", "1/4", "30"),
    ("1/3", "5/3", "100"),
    ("10", "20", "50"),
    ("2", "5/2", "1/100"),
    ("3/4", "-5/2", "7/2"),
    ("1/2", "3/2", "200"),
    ("7", "1/2", "1/4"),
    ("-3", "1/2", "2"),
    ("3/2", "3", "5"),
    ("1/5", "9/5", "2/5"),
    ("5/2", "1/2", "1/2"),
    ("2/3", "4", "3"),
    ("1", "1", "1"),
    ("7/2", "5/2", "15"),
    ("1/4", "-1/3", "8"),
    ("4", "2", "1/5"),
    ("3/2", "1/2", "40")]
PTSC["U"] = [("1/2", "3/2", "5/2", "1"),
    ("1", "2", "1/10", "1/10"),
    ("-5/2", "7/2", "10", "2"),
    ("13/4", "1/4", "30", "-5"),
    ("1/3", "5/3", "100", "10"),
    ("10", "20", "50", "3"),
    ("2", "5/2", "1/100", "1/10"),
    ("3/4", "-5/2", "7/2", "1/2"),
    ("1/2", "3/2", "200", "7"),
    ("7", "1/2", "1/4", "1"),
    ("-3", "1/2", "2", "1"),
    ("3/2", "3", "5", "-2"),
    ("1/5", "9/5", "2/5", "1"),
    ("5/2", "1/2", "1/2", "1/2"),
    ("2/3", "4", "3", "3"),
    ("1", "1", "1", "1"),
    ("7/2", "5/2", "15", "-4"),
    ("1/4", "-1/3", "8", "2"),
    ("4", "2", "1/5", "1/5"),
    ("3/2", "1/2", "40", "9")]
VEC["U"] = (['1/2', '3/2'], "1/100", "50", "1")
PTS["2F1"] = [("1/2", "1/4", "3/2", "1/2"),
    ("1/3", "2/3", "5/6", "27/32"),
    ("1", "1", "2", "-1/2"),
    ("1/2", "1/2", "1", "99/100"),
    ("2", "3", "4", "-5"),
    ("1/4", "3/4", "7/2", "-50"),
    ("-10", "3/2", "5/2", "3"),
    ("1", "2", "3", "1/2"),
    ("10", "20", "15", "1/4"),
    ("3/2", "1/2", "2", "-1"),
    ("1/2", "1/3", "1/4", "19/20"),
    ("1", "1", "1/2", "-3/4"),
    ("-20", "1/2", "3/2", "-2"),
    ("5/2", "7/2", "1", "9/10"),
    ("1/5", "2/5", "7/5", "-9/10"),
    ("3", "-5/2", "1/2", "1/3"),
    ("1/3", "1", "4/3", "-100"),
    ("7/4", "1/4", "5/2", "-1/9"),
    ("2/3", "5/3", "1/2", "3/5"),
    ("1", "3/2", "5/2", "-20")]
PTSC["2F1"] = [("1/2", "1/4", "3/2", "1/2", "1/2"),
    ("1/3", "2/3", "5/6", "27/32", "1/4"),
    ("1", "1", "2", "-1/2", "1/3"),
    ("1/2", "1/2", "1", "99/100", "1/10"),
    ("2", "3", "4", "-5", "3"),
    ("1/4", "3/4", "7/2", "-50", "10"),
    ("-10", "3/2", "5/2", "3", "1"),
    ("1", "2", "3", "1/2", "3"),
    ("10", "20", "15", "1/4", "1/4"),
    ("3/2", "1/2", "2", "-1", "1"),
    ("1/2", "1/3", "1/4", "19/20", "1/100"),
    ("1", "1", "1/2", "-3/4", "1/2"),
    ("-20", "1/2", "3/2", "-2", "1"),
    ("5/2", "7/2", "1", "9/10", "1/10"),
    ("1/5", "2/5", "7/5", "-9/10", "1/5"),
    ("3", "-5/2", "1/2", "1/3", "1/3"),
    ("1/3", "1", "4/3", "-100", "5"),
    ("7/4", "1/4", "5/2", "-1/9", "1/9"),
    ("2/3", "5/3", "1/2", "3/5", "1/5"),
    ("1", "3/2", "5/2", "-20", "2")]
VEC["2F1"] = (['1/2', '1/3', '3/2'], "-5", "19/20", "1/2")
PTS["3F2"] = [("1/2", "1/4", "1", "3/2", "2", "1/2"),
    ("1", "1", "1", "2", "2", "-1/2"),
    ("1/3", "2/3", "1", "3/2", "5/2", "9/10"),
    ("1", "2", "3", "4", "5", "-3/4"),
    ("-5", "1/2", "3/2", "2", "5/2", "2"),
    ("1/2", "1/2", "1/2", "1", "1", "1/4"),
    ("2", "1/2", "1/3", "7/2", "5/2", "-10"),
    ("1", "1", "1", "2", "2", "1"),
    ("3/4", "5/4", "1", "7/4", "9/4", "-99/100"),
    ("1/5", "1", "2", "3", "5/2", "1/3"),
    ("1/2", "1", "1", "3/2", "2", "-2"),
    ("1", "1", "1/2", "3", "5/2", "3/5"),
    ("-3", "2", "1/2", "5/2", "1", "-4"),
    ("1/3", "1/3", "1/3", "4/3", "4/3", "-1/3"),
    ("2", "2", "2", "3", "3", "1/10")]
PTSC["3F2"] = [("1/2", "1/4", "1", "3/2", "2", "1/2", "1/2"),
    ("1", "1", "1", "2", "2", "-1/2", "1/4"),
    ("1/3", "2/3", "1", "3/2", "5/2", "9/10", "1/100"),
    ("1", "2", "3", "4", "5", "-3/4", "1/4"),
    ("-5", "1/2", "3/2", "2", "5/2", "2", "1"),
    ("1/2", "1/2", "1/2", "1", "1", "1/4", "1/4"),
    ("2", "1/2", "1/3", "7/2", "5/2", "-10", "3"),
    ("1", "1", "1", "2", "2", "1", "1/3"),
    ("3/4", "5/4", "1", "7/4", "9/4", "-99/100", "1/100"),
    ("1/5", "1", "2", "3", "5/2", "1/3", "1/5"),
    ("1/2", "1", "1", "3/2", "2", "-2", "1"),
    ("1", "1", "1/2", "3", "5/2", "3/5", "1/5"),
    ("-3", "2", "1/2", "5/2", "1", "-4", "2"),
    ("1/3", "1/3", "1/3", "4/3", "4/3", "-1/3", "1/3"),
    ("2", "2", "2", "3", "3", "1/10", "1/10")]
VEC["3F2"] = (['1/2', '1/3', '1', '3/2', '2'], "-9/10", "9/10", "3/10")

N = 10**5
FR = lambda s: Fraction(s)


def tup(t):
    """A tuple of rational strings -> (params..., z) as Fractions; a complex
    point carries its imaginary part as one extra trailing string."""
    return [FR(x) for x in t]


def fl(t, cplx):
    v = [float(x) for x in t]
    if cplx:
        im = v.pop()
        v[-1] = complex(v[-1], im)
    return v


def mp(t, cplx):
    v = [mpmath.mpf(x.numerator) / x.denominator for x in t]
    if cplx:
        im = v.pop()
        v[-1] = mpmath.mpc(v[-1], im)
    return v


def chk(vals):
    s = 0.0
    for v in vals:
        v = complex(v)
        a = abs(v)
        s += math.log(a) + (v.real + v.imag) / a
    return round(10**6 * s)


def chk_mp(vals):
    s = mpmath.mpf(0)
    for v in vals:
        v = mpmath.mpc(v)
        a = abs(v)
        s += mpmath.log(a) + (v.real + v.imag) / a
    return int(mpmath.nint(10**6 * s))


def chk_vec(v):
    v = np.asarray(v, dtype=complex)
    return round(10**6 * float(np.sum(v.real + v.imag)) / len(v))


# ---- the evaluators -----------------------------------------------------

def m3f2(a1, a2, a3, b1, b2, z):
    return complex(mpmath.hyp3f2(a1, a2, a3, b1, b2, z))


# machine: name -> (real fn, complex fn); each takes (params..., z) floats.
MACH = {
    "0F1": (sc.hyp0f1, sc.hyp0f1),
    "1F1": (sc.hyp1f1, sc.hyp1f1),
    "U":   (sc.hyperu, lambda a, b, z: complex(mpmath.hyperu(a, b, z))),
    "2F1": (sc.hyp2f1, sc.hyp2f1),
    "3F2": (m3f2, m3f2),
    "0F1R": (lambda b, z: sc.hyp0f1(b, z) * sc.rgamma(b),
             lambda b, z: sc.hyp0f1(b, z) * sc.rgamma(b)),
    "1F1R": (lambda a, b, z: sc.hyp1f1(a, b, z) * sc.rgamma(b),
             lambda a, b, z: sc.hyp1f1(a, b, z) * sc.rgamma(b)),
    "2F1R": (lambda a, b, c, z: sc.hyp2f1(a, b, c, z) * sc.rgamma(c),
             lambda a, b, c, z: sc.hyp2f1(a, b, c, z) * sc.rgamma(c)),
}
MPF = {
    "0F1": mpmath.hyp0f1, "1F1": mpmath.hyp1f1, "U": mpmath.hyperu,
    "2F1": mpmath.hyp2f1, "3F2": mpmath.hyp3f2,
    "0F1R": lambda b, z: mpmath.hyp0f1(b, z) * mpmath.rgamma(b),
    "1F1R": lambda a, b, z: mpmath.hyp1f1(a, b, z) * mpmath.rgamma(b),
    "2F1R": lambda a, b, c, z: mpmath.hyp2f1(a, b, c, z) * mpmath.rgamma(c),
}


def sym_eval(f, t):
    R = [sympy.Rational(x.numerator, x.denominator) for x in t]
    if f in ("0F1", "0F1R"):
        e, g = sympy.hyper([], [R[0]], R[1]), R[0]
    elif f in ("1F1", "1F1R"):
        e, g = sympy.hyper([R[0]], [R[1]], R[2]), R[1]
    elif f in ("2F1", "2F1R"):
        e, g = sympy.hyper([R[0], R[1]], [R[2]], R[3]), R[2]
    else:
        e, g = sympy.hyper(R[0:3], R[3:5], R[5]), None
    if f.endswith("R"):
        e = e / sympy.gamma(g)
    return e.evalf(30)


def run_fn(f):
    b = f.rstrip("R") if f != "3F2" else f
    pr = [fl(tup(t), False) for t in PTS[b]]
    pc = [fl(tup(t), True) for t in PTSC[b]]
    fr, fc = MACH[f]
    out = {}

    def ev(fn, pts):
        out["r"] = [fn(*t) for t in pts]

    bench(f + ".mreal", lambda: ev(fr, pr)); check(f + ".mreal", chk(out["r"]))
    bench(f + ".mcplx", lambda: ev(fc, pc)); check(f + ".mcplx", chk(out["r"]))
    g = MPF[f]
    for lab, dps, cplx in (("mpfr30r", 30, False), ("mpfr30c", 30, True),
                           ("mpfr100r", 100, False)):
        mpmath.mp.dps = dps
        pts = [mp(tup(t), cplx) for t in (PTSC[b] if cplx else PTS[b])]
        bench(f + "." + lab, lambda: ev(g, pts))
        check(f + "." + lab, chk_mp(out["r"]))
    mpmath.mp.dps = 15
    if f == "U":
        print("SKIP\t%s\t%s" % (f + ".exact", "sympy:KummerU"), flush=True)
    else:
        ex = [tup(t) for t in PTS[b]]
        bench(f + ".exact", lambda: out.__setitem__("r", [sym_eval(f, t) for t in ex]))
        check(f + ".exact", chk_mp([mpmath.mpc(complex(v)) for v in out["r"]]))
    prm, lo, hi, im = VEC[b]
    prm = [float(Fraction(x)) for x in prm]
    lo, hi, im = float(Fraction(lo)), float(Fraction(hi)), float(Fraction(im))
    zs = lo + (hi - lo) * np.arange(N) / (N - 1)
    zc = zs + 1j * im
    for lab, z, fn in (("vec.real", zs, fr), ("vec.cplx", zc, fc)):
        if f in ("3F2",) or (f == "U" and lab == "vec.cplx"):
            # no SciPy ufunc: an mpmath loop at dps 15
            bench_once(f + "." + lab, lambda: out.__setitem__("r", [fn(*prm, x) for x in z]))
        else:
            bench(f + "." + lab, lambda: out.__setitem__("r", fn(*prm, z)))
        check(f + "." + lab, chk_vec(out["r"]))


for f in ("0F1", "1F1", "U", "2F1", "3F2", "0F1R", "1F1R", "2F1R"):
    run_fn(f)


# Issue #195.
def chk1(v):
    v = complex(v)
    return round(10**6 * (math.log(abs(v)) + (v.real + v.imag) / abs(v))) \
        if v == v and abs(v) not in (0.0, math.inf) else "nan"


r = {}
bench("2F1.issue195.machine", lambda: r.__setitem__("v", sc.hyp2f1(-700, 1.5, 2.5, 2.0 + 1j)))
check("2F1.issue195.machine", chk1(r["v"]))
mpmath.mp.dps = 30
a, b2, c, z = mpmath.mpf(-700), mpmath.mpf(3) / 2, mpmath.mpf(5) / 2, mpmath.mpc(2, 1)
bench("2F1.issue195.mpfr30", lambda: r.__setitem__("v", mpmath.hyp2f1(a, b2, c, z)))
check("2F1.issue195.mpfr30", chk1(r["v"]))
mpmath.mp.dps = 15
bench("2F1.issue195.exact", lambda: r.__setitem__("v", sympy.hyper(
    [-700, sympy.Rational(3, 2)], [sympy.Rational(5, 2)], 2 + sympy.I).evalf(30)))
check("2F1.issue195.exact", chk1(r["v"]))
