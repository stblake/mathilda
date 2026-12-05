#!/usr/bin/env python3.11
"""gen_corpus.py -- builds corpus.jsonl for benchmark 271 (the NIntegrate shootout).

    /usr/local/bin/python3.11 benchmarks/271-nintegrate-shootout/gen_corpus.py

Every case is one definite integral asked of five systems.  The reference value
is computed HERE, once, with mpmath at max(55, WP + 30) digits (or from a closed form); it is
never taken from any system under test.  Expressions and references follow
tests/data/nintegrate_review/cases.py (the 219-case battery of the NIntegrate
review) where a case appears there; its id is kept in `battery`.

One JSON object per line:

    id        "<group letter><nn>", e.g. "S01", "W03"
    group     one of GROUPS (README.md lists them)
    title     a short human label
    wp        null for machine precision, else the WorkingPrecision in digits
    expr      the Mathilda call (NIntegrate[...]); also the Wolfram call unless
              `wolfram` overrides it
    scipy     a Python expression evaluated in run.py's scipy namespace (math,
              cmath, numpy as np, scipy.special as sp, quad/dblquad/tplquad/
              nquad, the helpers cquad/contour/sobol), or null = UNSUPPORTED
    scipy_method   label for the report (which routine)
    mpmath    a Python expression in run.py's mpmath namespace, run at
              mp.dps = wp (or 15 for a machine case), or null = not run (N/A)
    maxima    a Maxima expression (the helper Q(r) unwraps a QUADPACK result
              list and records its ier), or null = UNSUPPORTED
    maxima_pre     Maxima definitions evaluated before the timed expression
    maxima_method  label
    ref       the reference as a decimal string (40 significant digits);
              complex references carry ref_im too (max(40, WP + 15) digits)
    battery   the id of the matching case in the review battery, if any
"""
import json
import os

from mpmath import (mp, mpf, mpc, quad, quadosc, inf, pi, e, sqrt, log, exp, sin, cos, atan, erf, erfc,
                    euler, besselj, besseli, sinh, ci, si, gamma, tanh, e1, ei, fresnelc)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corpus.jsonl")
mp.dps = 50
j = mpc(0, 1)

GROUPS = {
    "S": "smooth 1-D",
    "E": "endpoint singularity",
    "C": "interior singularity / kink",
    "I": "infinite range 1-D",
    "O": "oscillatory",
    "P": "narrow peak",
    "X": "complex integrand / contour",
    "V": "principal value",
    "B": "2-D/3-D/4-D box",
    "D": "variable (dependent) bounds",
    "M": "infinite multi-D",
    "H": "6-D and above",
    "R": "Boole region",
    "G": "geometric region (x ∈ reg)",
    "W": "WorkingPrecision 30/40/50/100",
}

CASES = []


def add(cid, title, expr, ref, scipy=None, scipy_method="", maxima=None, maxima_method="", mpmath=None,
        wp=None, maxima_pre="", battery=None, wolfram=None):
    c = {"id": cid, "group": GROUPS[cid[0]], "title": title, "wp": wp, "expr": expr,
         "scipy": scipy, "scipy_method": scipy_method if scipy else "",
         "mpmath": mpmath, "maxima": maxima, "maxima_pre": maxima_pre,
         "maxima_method": maxima_method if maxima else "", "battery": battery}
    if wolfram:
        c["wolfram"] = wolfram
    nd = max(40, (wp or 0) + 15)           # stored digits: enough to score a WP-100 answer
    with mp.workdps(nd + 15):
        v = mpc(ref() if callable(ref) else ref)
        c["ref"] = mp.nstr(v.real, nd, min_fixed=-10 ** 6, max_fixed=10 ** 6) if v.real != 0 else "0"
        if v.imag != 0:
            c["ref_im"] = mp.nstr(v.imag, nd, min_fixed=-10 ** 6, max_fixed=10 ** 6)
    CASES.append(c)


def q1(f, a, b, *, sm="quad (QAGS)", mx=None, pts=None, mm="quad_qags", mpm=True, **kw):
    """A 1-D finite-range case: scipy quad, Maxima quad_qags (or quad_qagp with pts),
    mpmath quad.  `f` is the integrand as a Python lambda body in x (math names)."""
    pl = f", points={pts}" if pts else ""
    sc = f"quad(lambda x: {f}, {a}, {b}{pl}, limit=200)[0]"
    if pts:
        sm = "quad (QAGP, points=)"
    mp_ = f"quad(lambda x: {f}, [{a}, {', '.join(map(str, pts or []))}{', ' if pts else ''}{b}])" if mpm else None
    ma, mb = (str(v).replace("pi", "%pi") for v in (a, b))      # Maxima spells pi %pi
    if mx and pts:
        mxx = f"Q(quad_qagp({mx}, x, {ma}, {mb}, {list(pts)}))"
        mm = "quad_qagp"
    elif mx:
        mxx = f"Q(quad_qags({mx}, x, {ma}, {mb}))"
    else:
        mxx = None
    return dict(scipy=sc, scipy_method=sm, maxima=mxx, maxima_method=mm, mpmath=mp_, **kw)


# ------------------------------------------------------------------ S: smooth 1-D
add("S01", "exp(-x^2) on [0,1]", "NIntegrate[Exp[-x^2], {x, 0, 1}]", lambda: sqrt(pi) / 2 * erf(1),
    **q1("exp(-x*x)", 0, 1, mx="exp(-x^2)"))
add("S02", "1/(1+x^2) on [0,1]", "NIntegrate[1/(1 + x^2), {x, 0, 1}]", lambda: pi / 4,
    **q1("1/(1+x*x)", 0, 1, mx="1/(1+x^2)"), battery="A04")
add("S03", "exp(-x) sin 3x on [0,10]", "NIntegrate[Exp[-x] Sin[3 x], {x, 0, 10}]",
    lambda: quad(lambda x: exp(-x) * sin(3 * x), [0, 10]), **q1("exp(-x)*sin(3*x)", 0, 10, mx="exp(-x)*sin(3*x)"),
    battery="A07")
add("S04", "sqrt(1+x^3) on [0,2]", "NIntegrate[Sqrt[1 + x^3], {x, 0, 2}]",
    lambda: quad(lambda x: sqrt(1 + x ** 3), [0, 2]), **q1("sqrt(1+x**3)", 0, 2, mx="sqrt(1+x^3)"), battery="A08")
add("S05", "1/(2+cos x) on [0,2pi]", "NIntegrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]", lambda: 2 * pi / sqrt(3),
    **q1("1/(2+cos(x))", 0, "2*pi", mx="1/(2+cos(x))"), battery="A09")
add("S06", "log(1+x)/(1+x^2) on [0,1]", "NIntegrate[Log[1 + x]/(1 + x^2), {x, 0, 1}]", lambda: pi / 8 * log(2),
    **q1("log(1+x)/(1+x*x)", 0, 1, mx="log(1+x)/(1+x^2)"), battery="A10")
add("S07", "exp(x^2) on [-3,3]", "NIntegrate[Exp[x^2], {x, -3, 3}]",
    lambda: quad(lambda x: exp(x ** 2), [-3, 0, 3]), **q1("exp(x*x)", -3, 3, mx="exp(x^2)"), battery="A13")

# ------------------------------------------------------------------ E: endpoint singularities
add("E01", "1/sqrt(x) on [0,1]", "NIntegrate[1/Sqrt[x], {x, 0, 1}]", 2,
    **q1("1/sqrt(x)", 0, 1, mx="1/sqrt(x)"), battery="B01")
add("E02", "log x on [0,1]", "NIntegrate[Log[x], {x, 0, 1}]", -1, **q1("log(x)", 0, 1, mx="log(x)"), battery="B02")
add("E03", "x^-0.9 on [0,1]", "NIntegrate[x^(-0.9), {x, 0, 1}]", 10,
    **q1("x**-0.9", 0, 1, mx="x^(-0.9)"), battery="B03")
add("E04", "log x/sqrt x on [0,1]", "NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}]", -4,
    **q1("log(x)/sqrt(x)", 0, 1, mx="log(x)/sqrt(x)"), battery="B04")
add("E05", "1/sqrt(1-x^2) on [-1,1]", "NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}]", lambda: pi,
    **q1("1/sqrt(1-x*x)", -1, 1, mx="1/sqrt(1-x^2)"), battery="B05")
add("E06", "1/sqrt(x(1-x)) on [0,1]", "NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}]", lambda: pi,
    **q1("1/sqrt(x*(1-x))", 0, 1, mx="1/sqrt(x*(1-x))"), battery="B09")
add("E07", "x^(-1/3)(1-x)^(-2/3) on [0,1]", "NIntegrate[x^(-1/3) (1 - x)^(-2/3), {x, 0, 1}]",
    lambda: gamma(mpf(2) / 3) * gamma(mpf(1) / 3),
    **q1("x**(-1/3)*(1-x)**(-2/3)", 0, 1, mx="x^(-1/3)*(1-x)^(-2/3)"), battery="B14")

# ------------------------------------------------------------------ C: interior singularities / kinks
add("C01", "1/sqrt|x-0.3| on [0,1]", "NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}]",
    lambda: 2 * sqrt(mpf('0.3')) + 2 * sqrt(mpf('0.7')), **q1("1/sqrt(abs(x-0.3))", 0, 1, mx="1/sqrt(abs(x-0.3))",
                                                               mpm=False), battery="C10")
add("C02", "1/sqrt|x-0.3| with the point given", "NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 0.3, 1}]",
    lambda: 2 * sqrt(mpf('0.3')) + 2 * sqrt(mpf('0.7')),
    **q1("1/sqrt(abs(x-0.3))", 0, 1, mx="1/sqrt(abs(x-0.3))", pts=[0.3]), battery="C02")
add("C03", "|x-1/3| on [0,1]", "NIntegrate[Abs[x - 1/3], {x, 0, 1}]", lambda: mpf(5) / 18,
    **q1("abs(x-1/3)", 0, 1, mx="abs(x-1/3)", mpm=False), battery="C03")
add("C04", "log|x-0.3| on [0,1]", "NIntegrate[Log[Abs[x - 0.3]], {x, 0, 1}]",
    lambda: sum(t * log(t) - t for t in (mpf('0.3'), mpf('0.7'))),
    **q1("log(abs(x-0.3))", 0, 1, mx="log(abs(x-0.3))", mpm=False), battery="C11")
add("C05", "floor(x^2) on [0,3]", "NIntegrate[Floor[x^2], {x, 0, 3}]",
    lambda: sum(k * (sqrt(k + 1) - sqrt(k)) for k in range(9)),
    **q1("math.floor(x*x)", 0, 3, mx="floor(x^2)", mpm=False), battery="C14")
add("C06", "max(sin x, cos x) on [0,pi]", "NIntegrate[Max[Sin[x], Cos[x]], {x, 0, Pi}]", lambda: sqrt(2) + 1,
    **q1("max(sin(x), cos(x))", 0, "pi", mx="max(sin(x), cos(x))", mpm=False), battery="C09")
add("C07", "|sin x| on [0,10]", "NIntegrate[Abs[Sin[x]], {x, 0, 10}]", lambda: 6 + (1 - cos(10 - 3 * pi)),
    **q1("abs(sin(x))", 0, 10, mx="abs(sin(x))", mpm=False), battery="C13")

# ------------------------------------------------------------------ I: infinite ranges
add("I01", "exp(-x^2) on R", "NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}]", lambda: sqrt(pi),
    scipy="quad(lambda x: exp(-x*x), -inf, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(exp(-x^2), x, minf, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: exp(-x*x), [-inf, inf])", battery="D01")
add("I02", "1/(1+x^4) on [0,inf)", "NIntegrate[1/(1 + x^4), {x, 0, Infinity}]", lambda: pi / (2 * sqrt(2)),
    scipy="quad(lambda x: 1/(1+x**4), 0, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(1/(1+x^4), x, 0, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: 1/(1+x**4), [0, inf])", battery="D07")
add("I03", "x^3/(e^x-1) on [0,inf)", "NIntegrate[x^3/(Exp[x] - 1), {x, 0, Infinity}]", lambda: pi ** 4 / 15,
    scipy="quad(lambda x: x**3/math.expm1(x) if x > 0 else 0.0, 0, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(x^3/(exp(x)-1), x, 0, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: x**3/expm1(x), [0, inf])", battery="D08")
add("I04", "exp(-x) log x on [0,inf)", "NIntegrate[Exp[-x] Log[x], {x, 0, Infinity}]", lambda: -euler,
    scipy="quad(lambda x: exp(-x)*log(x), 0, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(exp(-x)*log(x), x, 0, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: exp(-x)*log(x), [0, inf])", battery="D05")
add("I05", "1/(sqrt x (1+x)) on [0,inf)", "NIntegrate[1/(Sqrt[x] (1 + x)), {x, 0, Infinity}]", lambda: pi,
    scipy="quad(lambda x: 1/(sqrt(x)*(1+x)), 0, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(1/(sqrt(x)*(1+x)), x, 0, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: 1/(sqrt(x)*(1+x)), [0, inf])", battery="D11")
add("I06", "1/x^1.1 on [1,inf)", "NIntegrate[1/x^1.1, {x, 1, Infinity}]", 10,
    scipy="quad(lambda x: x**-1.1, 1, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(x^(-1.1), x, 1, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: x**mpf('-1.1'), [1, inf])", battery="D04")
add("I07", "exp(-(x-100)^2) on R (off-centre)", "NIntegrate[Exp[-(x - 100)^2], {x, -Infinity, Infinity}]",
    lambda: sqrt(pi),
    scipy="quad(lambda x: exp(-(x-100)**2), -inf, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(exp(-(x-100)^2), x, minf, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: exp(-(x-100)**2), [-inf, inf])", battery="D13")
add("I08", "1/cosh x on R", "NIntegrate[1/Cosh[x], {x, -Infinity, Infinity}]", lambda: pi,
    scipy="quad(lambda x: 1/math.cosh(x) if abs(x) < 700 else 0.0, -inf, inf)[0]", scipy_method="quad (QAGI)",
    maxima="Q(quad_qagi(1/cosh(x), x, minf, inf))", maxima_method="quad_qagi",
    mpmath="quad(lambda x: sech(x), [-inf, inf])", battery="D15")

# ------------------------------------------------------------------ O: oscillatory
add("O01", "sin x/x on [0,inf)", "NIntegrate[Sin[x]/x, {x, 0, Infinity}]", lambda: pi / 2,
    scipy="quad(lambda x: math.sin(x)/x if x else 1.0, 0, 1)[0] + quad(lambda x: 1/x, 1, inf, weight='sin', wvar=1)[0]",
    scipy_method="quad on [0,1] + QAWF (weight='sin') on [1,inf)",
    maxima="Q(quad_qags(sin(x)/x, x, 0, 1)) + Q(quad_qawf(1/x, x, 1, 1, sin))",
    maxima_method="quad_qags [0,1] + quad_qawf [1,inf)",
    mpmath="quadosc(lambda x: sin(x)/x, [0, inf], omega=1)", battery="E01")
add("O02", "cos x/(1+x^2) on [0,inf)", "NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}]", lambda: pi / (2 * e),
    scipy="quad(lambda x: 1/(1+x*x), 0, inf, weight='cos', wvar=1)[0]", scipy_method="QAWF (weight='cos')",
    maxima="Q(quad_qawf(1/(1+x^2), x, 0, 1, cos))", maxima_method="quad_qawf",
    mpmath="quadosc(lambda x: cos(x)/(1+x*x), [0, inf], omega=1)", battery="E02")
add("O03", "J0(x) on [0,inf)", "NIntegrate[BesselJ[0, x], {x, 0, Infinity}]", 1,
    scipy="quad(lambda x: sp.j0(x), 0, inf, limit=2000)[0]", scipy_method="quad (QAGI, limit=2000; no Bessel weight)",
    maxima="Q(quad_qagi(bessel_j(0, x), x, 0, inf))", maxima_method="quad_qagi (no Bessel weight)",
    mpmath="quadosc(lambda x: besselj(0, x), [0, inf], zeros=lambda n: besseljzero(0, n))", battery="E07")
add("O04", "sin(x^2) on [0,inf)", "NIntegrate[Sin[x^2], {x, 0, Infinity}]", lambda: sqrt(pi / 8),
    scipy="quad(lambda u: 0.5/math.sqrt(u) if u else 0.0, 0, 1, weight='sin', wvar=1)[0] + "
          "quad(lambda u: 0.5/math.sqrt(u), 1, inf, weight='sin', wvar=1)[0]",
    scipy_method="u = x^2, then QAWO on [0,1] + QAWF on [1,inf)",
    maxima="Q(quad_qags(sin(x^2), x, 0, 1)) + Q(quad_qawf(1/(2*sqrt(u)), u, 1, 1, sin))",
    maxima_method="quad_qags [0,1] + (u = x^2) quad_qawf",
    mpmath="quadosc(lambda x: sin(x*x), [0, inf], zeros=lambda n: sqrt(pi*n))", battery="E03")
add("O05", "cos x/sqrt x on [0,inf)", "NIntegrate[Cos[x]/Sqrt[x], {x, 0, Infinity}]", lambda: sqrt(pi / 2),
    scipy="quad(lambda x: math.cos(x)/math.sqrt(x), 0, 1)[0] + quad(lambda x: 1/math.sqrt(x), 1, inf, weight='cos', wvar=1)[0]",
    scipy_method="quad on [0,1] + QAWF (weight='cos') on [1,inf)",
    maxima="Q(quad_qags(cos(x)/sqrt(x), x, 0, 1)) + Q(quad_qawf(1/sqrt(x), x, 1, 1, cos))",
    maxima_method="quad_qags [0,1] + quad_qawf [1,inf)",
    mpmath="quadosc(lambda x: cos(x)/sqrt(x), [0, inf], omega=1)", battery="E13")
add("O06", "x sin 100x on [0,2pi]", "NIntegrate[x Sin[100 x], {x, 0, 2 Pi}]", lambda: -2 * pi / 100,
    scipy="quad(lambda x: x, 0, 2*pi, weight='sin', wvar=100)[0]", scipy_method="QAWO (weight='sin')",
    maxima="Q(quad_qawo(x, x, 0, 2*%pi, 100, sin))", maxima_method="quad_qawo",
    mpmath="quad(lambda x: x*sin(100*x), linspace(0, 2*pi, 101))", battery="E05")
add("O07", "sin 50x/(1+x) on [0,10]", "NIntegrate[Sin[50 x]/(1 + x), {x, 0, 10}]",
    lambda: quad(lambda x: sin(50 * x) / (1 + x), mp.linspace(0, 10, 200)),
    scipy="quad(lambda x: 1/(1+x), 0, 10, weight='sin', wvar=50)[0]", scipy_method="QAWO (weight='sin')",
    maxima="Q(quad_qawo(1/(1+x), x, 0, 10, 50, sin))", maxima_method="quad_qawo",
    mpmath="quad(lambda x: sin(50*x)/(1+x), linspace(0, 10, 161))", battery="E19")
add("O08", "exp(-x) cos 1000x on [0,inf)", "NIntegrate[Cos[1000 x] Exp[-x], {x, 0, Infinity}]",
    lambda: mpf(1) / (1 + 10 ** 6),
    scipy="quad(lambda x: exp(-x), 0, inf, weight='cos', wvar=1000)[0]", scipy_method="QAWF (weight='cos')",
    maxima="Q(quad_qawf(exp(-x), x, 0, 1000, cos))", maxima_method="quad_qawf",
    mpmath="quadosc(lambda x: cos(1000*x)*exp(-x), [0, inf], omega=1000)", battery="E06")
add("O09", "cos(10^4 x^2) on [0,1]", "NIntegrate[Cos[10^4 x^2], {x, 0, 1}]",
    lambda: sqrt(pi / (2 * mpf(10) ** 4)) * fresnelc(sqrt(2 * mpf(10) ** 4 / pi)),
    **q1("cos(1e4*x*x)", 0, 1, mx="cos(10^4*x^2)", mpm=False, sm="quad (QAGS, limit=200)"), battery="E11")
add("O10", "sin(e^x) on [0,inf) (phase substitution)", "NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]",
    lambda: pi / 2 - si(1),
    scipy="quad(lambda u: 1/u, 1, inf, weight='sin', wvar=1)[0]", scipy_method="u = e^x, then QAWF",
    maxima="Q(quad_qawf(1/u, u, 1, 1, sin))", maxima_method="(u = e^x) quad_qawf",
    mpmath="quadosc(lambda u: sin(u)/u, [1, inf], omega=1)", battery="E21")

# ------------------------------------------------------------------ P: narrow peaks
add("P01", "1/(10^-6+x^2) on [-1,1]", "NIntegrate[1/(10^-6 + x^2), {x, -1, 1}]", lambda: 2000 * atan(1000),
    **q1("1/(1e-6+x*x)", -1, 1, mx="1/(10^-6+x^2)", mpm=False), battery="F01")
add("P02", "exp(-10^4 (x-0.3)^2) on [0,1]", "NIntegrate[Exp[-10^4 (x - 0.3)^2], {x, 0, 1}]",
    lambda: sqrt(pi) / 100, **q1("exp(-1e4*(x-0.3)**2)", 0, 1, mx="exp(-10^4*(x-0.3)^2)", mpm=False), battery="F02")
add("P03", "exp(-10^4 (x-7.3)^2) on [0,20]", "NIntegrate[Exp[-10^4 (x - 7.3)^2], {x, 0, 20}]",
    lambda: sqrt(pi) / 100, **q1("exp(-1e4*(x-7.3)**2)", 0, 20, mx="exp(-10^4*(x-7.3)^2)", mpm=False),
    battery="F08")
add("P04", "exp(-10^6 (x-0.123456)^2) on [0,10]", "NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}]",
    lambda: sqrt(pi) / 1000,
    **q1("exp(-1e6*(x-0.123456)**2)", 0, 10, mx="exp(-10^6*(x-0.123456)^2)", mpm=False), battery="F04")
add("P05", "sech^2(1000(x-0.7)) on [0,1]", "NIntegrate[Sech[1000 (x - 0.7)]^2, {x, 0, 1}]",
    lambda: (tanh(300) + tanh(700)) / 1000,
    **q1("1/math.cosh(1000*(x-0.7))**2 if abs(x-0.7) < 0.7 else 0.0", 0, 1, mx="sech(1000*(x-0.7))^2", mpm=False),
    battery="F06")
add("P06", "1/((x-0.5)^2+10^-8) on [0,1]", "NIntegrate[1/((x - 0.5)^2 + 10^-8), {x, 0, 1}]",
    lambda: 2 * mpf(10) ** 4 * atan(mpf('0.5e4')),
    **q1("1/((x-0.5)**2+1e-8)", 0, 1, mx="1/((x-0.5)^2+10^-8)", mpm=False), battery="F05")

# ------------------------------------------------------------------ X: complex
add("X01", "exp(ix) on [0,pi]", "NIntegrate[Exp[I x], {x, 0, Pi}]", lambda: 2 * j,
    scipy="quad(lambda x: cmath.exp(1j*x), 0, pi, complex_func=True)[0]", scipy_method="quad(complex_func=True)",
    maxima="Q(quad_qags(cos(x), x, 0, %pi)) + %i*Q(quad_qags(sin(x), x, 0, %pi))",
    maxima_method="quad_qags on re and im", mpmath="quad(lambda x: exp(1j*x), [0, pi])", battery="G01")
add("X02", "1/(x+i) on [-1,1]", "NIntegrate[1/(x + I), {x, -1, 1}]", lambda: -j * pi / 2,
    scipy="quad(lambda x: 1/(x+1j), -1, 1, complex_func=True)[0]", scipy_method="quad(complex_func=True)",
    maxima="Q(quad_qags(x/(x^2+1), x, -1, 1)) + %i*Q(quad_qags(-1/(x^2+1), x, -1, 1))",
    maxima_method="quad_qags on re and im", mpmath="quad(lambda x: 1/(x+1j), [-1, 1])", battery="G05")
add("X03", "exp(i x^2) on [0,inf)", "NIntegrate[Exp[I x^2], {x, 0, Infinity}]", lambda: sqrt(pi / 8) * (1 + j),
    scipy="(quad(lambda u: 0.5/math.sqrt(u) if u else 0.0, 0, 1, weight='cos', wvar=1)[0] + "
          "quad(lambda u: 0.5/math.sqrt(u), 1, inf, weight='cos', wvar=1)[0]) + 1j*("
          "quad(lambda u: 0.5/math.sqrt(u) if u else 0.0, 0, 1, weight='sin', wvar=1)[0] + "
          "quad(lambda u: 0.5/math.sqrt(u), 1, inf, weight='sin', wvar=1)[0])",
    scipy_method="u = x^2, QAWO + QAWF on re and im",
    maxima="Q(quad_qags(cos(x^2), x, 0, 1)) + Q(quad_qawf(1/(2*sqrt(u)), u, 1, 1, cos)) + "
           "%i*(Q(quad_qags(sin(x^2), x, 0, 1)) + Q(quad_qawf(1/(2*sqrt(u)), u, 1, 1, sin)))",
    maxima_method="quad_qags + (u = x^2) quad_qawf on re and im",
    mpmath="quadosc(lambda x: exp(1j*x*x), [0, inf], zeros=lambda n: sqrt(pi*n))", battery="G08")
add("X04", "contour 1/z around the square", "NIntegrate[1/z, {z, 1, I, -1, -I, 1}]", lambda: 2 * pi * j,
    scipy="contour(lambda z: 1/z, [1, 1j, -1, -1j, 1])", scipy_method="4 segments, quad(complex_func=True)",
    mpmath="quad(lambda z: 1/z, [1, 1j, -1, -1j, 1])", battery="G03")
add("X05", "1/(z^2+1) on a rectangle", "NIntegrate[1/(z^2 + 1), {z, -2, 2, 2 + 2 I, -2 + 2 I, -2}]", lambda: pi,
    scipy="contour(lambda z: 1/(z*z+1), [-2, 2, 2+2j, -2+2j, -2])", scipy_method="4 segments, quad(complex_func=True)",
    mpmath="quad(lambda z: 1/(z*z+1), [-2, 2, 2+2j, -2+2j, -2])", battery="G07")

# ------------------------------------------------------------------ V: principal value
add("V01", "PV 1/x on [-1,2]", 'NIntegrate[1/x, {x, -1, 0, 2}, Method -> "PrincipalValue"]', lambda: log(2),
    scipy="quad(lambda x: 1.0, -1, 2, weight='cauchy', wvar=0)[0]", scipy_method="QAWC (weight='cauchy')",
    maxima="Q(quad_qawc(1, x, 0, -1, 2))", maxima_method="quad_qawc", battery="K01")
add("V02", "PV cos x/x on [-1,2]", 'NIntegrate[Cos[x]/x, {x, -1, 0, 2}, Method -> "PrincipalValue"]',
    lambda: ci(2) - ci(1),
    scipy="quad(math.cos, -1, 2, weight='cauchy', wvar=0)[0]", scipy_method="QAWC (weight='cauchy')",
    maxima="Q(quad_qawc(cos(x), x, 0, -1, 2))", maxima_method="quad_qawc", battery="K04")
add("V03", "PV 1/(x-0.3) on [0,1]", 'NIntegrate[1/(x - 0.3), {x, 0, 0.3, 1}, Method -> "PrincipalValue"]',
    lambda: log(mpf('0.7') / mpf('0.3')),
    scipy="quad(lambda x: 1.0, 0, 1, weight='cauchy', wvar=0.3)[0]", scipy_method="QAWC (weight='cauchy')",
    maxima="Q(quad_qawc(1, x, 0.3, 0, 1))", maxima_method="quad_qawc", battery="K03")
add("V04", "PV e^x/x on [-1,1]", 'NIntegrate[Exp[x]/x, {x, -1, 0, 1}, Method -> "PrincipalValue"]',
    lambda: ei(1) - ei(-1),
    scipy="quad(math.exp, -1, 1, weight='cauchy', wvar=0)[0]", scipy_method="QAWC (weight='cauchy')",
    maxima="Q(quad_qawc(exp(x), x, 0, -1, 1))", maxima_method="quad_qawc", battery="K07")

# ------------------------------------------------------------------ B: boxes
add("B01", "x y on [0,1]^2", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}]", mpf(1) / 4,
    scipy="dblquad(lambda y, x: x*y, 0, 1, 0, 1)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(x*y, y, 0, 1))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags", mpmath="quad(lambda x, y: x*y, [0, 1], [0, 1])", battery="H01")
add("B02", "exp(-x-y-z) on [0,1]^3", "NIntegrate[Exp[-x - y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]",
    lambda: (1 - 1 / e) ** 3,
    scipy="tplquad(lambda z, y, x: exp(-x-y-z), 0, 1, 0, 1, 0, 1)[0]", scipy_method="tplquad",
    maxima_pre="g2(x, y) := Q(quad_qags(exp(-x-y-z), z, 0, 1))$ g1(x) := Q(quad_qags(lambda([y], g2(x, y)), y, 0, 1))$",
    maxima="Q(quad_qags(g1, x, 0, 1))", maxima_method="nested quad_qags", battery="H02")
add("B03", "log(x+y) on [0,1]^2", "NIntegrate[Log[x + y], {x, 0, 1}, {y, 0, 1}]", lambda: 2 * log(2) - mpf(3) / 2,
    scipy="dblquad(lambda y, x: log(x+y) if x+y > 0 else -800.0, 0, 1, 0, 1)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(log(x+y), y, 0, 1))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags", mpmath="quad(lambda x, y: log(x+y), [0, 1], [0, 1])", battery="H18")
add("B04", "1/sqrt(x^2+y^2) on [0,1]^2", "NIntegrate[1/Sqrt[x^2 + y^2], {x, 0, 1}, {y, 0, 1}]",
    lambda: 2 * log(1 + sqrt(2)),
    scipy="dblquad(lambda y, x: 1/math.hypot(x, y) if x or y else 0.0, 0, 1, 0, 1)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(1/sqrt(x^2+y^2), y, 0, 1))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags", mpmath="quad(lambda x, y: 1/sqrt(x*x+y*y), [0, 1], [0, 1])", battery="H06")
add("B05", "sin(x y) on [0,pi]x[0,1]", "NIntegrate[Sin[x y], {x, 0, Pi}, {y, 0, 1}]",
    lambda: euler + log(pi) - ci(pi),
    scipy="dblquad(lambda y, x: sin(x*y), 0, pi, 0, 1)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(sin(x*y), y, 0, 1))$", maxima="Q(quad_qags(g, x, 0, %pi))",
    maxima_method="nested quad_qags", mpmath="quad(lambda x, y: sin(x*y), [0, pi], [0, 1])", battery="H19")
add("B06", "exp(-|x|^2) on [0,1]^4", "NIntegrate[Exp[-a^2 - b^2 - c^2 - d^2], {a, 0, 1}, {b, 0, 1}, {c, 0, 1}, {d, 0, 1}]",
    lambda: (sqrt(pi) / 2 * erf(1)) ** 4,
    scipy="nquad(lambda a, b, c, d: exp(-a*a-b*b-c*c-d*d), [[0, 1]]*4)[0]", scipy_method="nquad",
    maxima_pre=("g3(a, b, c) := Q(quad_qags(exp(-a^2-b^2-c^2-d^2), d, 0, 1))$ "
                "g2(a, b) := Q(quad_qags(lambda([c], g3(a, b, c)), c, 0, 1))$ "
                "g1(a) := Q(quad_qags(lambda([b], g2(a, b)), b, 0, 1))$"),
    maxima="Q(quad_qags(g1, a, 0, 1))", maxima_method="nested quad_qags", battery="H07")

# ------------------------------------------------------------------ D: variable bounds
add("D01", "x y over the triangle", "NIntegrate[x y, {x, 0, 1}, {y, 0, x}]", mpf(1) / 8,
    scipy="dblquad(lambda y, x: x*y, 0, 1, 0, lambda x: x)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(x*y, y, 0, x))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags", mpmath="quad(lambda x: quad(lambda y: x*y, [0, x]), [0, 1])", battery="H03")
add("D02", "x^2 y, x^2 <= y <= sqrt x", "NIntegrate[x^2 y, {x, 0, 1}, {y, x^2, Sqrt[x]}]", mpf(3) / 56,
    scipy="dblquad(lambda y, x: x*x*y, 0, 1, lambda x: x*x, lambda x: math.sqrt(x))[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(x^2*y, y, x^2, sqrt(x)))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags",
    mpmath="quad(lambda x: quad(lambda y: x*x*y, [x*x, sqrt(x)]), [0, 1])", battery="H21")
add("D03", "volume of the tetrahedron", "NIntegrate[1, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}]", mpf(1) / 6,
    scipy="tplquad(lambda z, y, x: 1.0, 0, 1, 0, lambda x: 1-x, 0, lambda x, y: 1-x-y)[0]", scipy_method="tplquad",
    maxima_pre="g2(x, y) := Q(quad_qags(1, z, 0, 1-x-y))$ g1(x) := Q(quad_qags(lambda([y], g2(x, y)), y, 0, 1-x))$",
    maxima="Q(quad_qags(g1, x, 0, 1))", maxima_method="nested quad_qags", battery="H23")
add("D04", "1/sqrt(1-x^2-y^2) over the disk", "NIntegrate[1/Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}]",
    lambda: 2 * pi,
    scipy="dblquad(lambda y, x: 1/math.sqrt(max(1-x*x-y*y, 1e-300)), -1, 1, lambda x: -math.sqrt(1-x*x), lambda x: math.sqrt(1-x*x))[0]",
    scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(1/sqrt(1-x^2-y^2), y, -sqrt(1-x^2), sqrt(1-x^2)))$",
    maxima="Q(quad_qags(g, x, -1, 1))", maxima_method="nested quad_qags", battery="H27")

# ------------------------------------------------------------------ M: infinite multi-D
add("M01", "exp(-x^2-y^2) on R^2", "NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]",
    lambda: pi,
    scipy="dblquad(lambda y, x: exp(-x*x-y*y), -inf, inf, -inf, inf)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qagi(exp(-x^2-y^2), y, minf, inf))$", maxima="Q(quad_qagi(g, x, minf, inf))",
    maxima_method="nested quad_qagi", mpmath="quad(lambda x, y: exp(-x*x-y*y), [-inf, inf], [-inf, inf])",
    battery="H04")
add("M02", "exp(-x y) on [1,inf)^2", "NIntegrate[Exp[-x y], {x, 1, Infinity}, {y, 1, Infinity}]", lambda: e1(1),
    scipy="dblquad(lambda y, x: exp(-x*y), 1, inf, 1, inf)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qagi(exp(-x*y), y, 1, inf))$", maxima="Q(quad_qagi(g, x, 1, inf))",
    maxima_method="nested quad_qagi", mpmath="quad(lambda x, y: exp(-x*y), [1, inf], [1, inf])", battery="H17")
add("M03", "1/(1+x^2+y^2)^2 on R^2", "NIntegrate[1/(1 + x^2 + y^2)^2, {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]",
    lambda: pi,
    scipy="dblquad(lambda y, x: 1/(1+x*x+y*y)**2, -inf, inf, -inf, inf)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qagi(1/(1+x^2+y^2)^2, y, minf, inf))$", maxima="Q(quad_qagi(g, x, minf, inf))",
    maxima_method="nested quad_qagi", mpmath="quad(lambda x, y: 1/(1+x*x+y*y)**2, [-inf, inf], [-inf, inf])")
add("M04", "1/(1+x^2+y^2+z^2)^2 on R^3", "NIntegrate[1/(1 + x^2 + y^2 + z^2)^2, {x, -Infinity, Infinity}, {y, -Infinity, Infinity}, {z, -Infinity, Infinity}]",
    lambda: pi ** 2,
    scipy="tplquad(lambda z, y, x: 1/(1+x*x+y*y+z*z)**2, -inf, inf, -inf, inf, -inf, inf)[0]", scipy_method="tplquad",
    maxima_pre=("g2(x, y) := Q(quad_qagi(1/(1+x^2+y^2+z^2)^2, z, minf, inf))$ "
                "g1(x) := Q(quad_qagi(lambda([y], g2(x, y)), y, minf, inf))$"),
    maxima="Q(quad_qagi(g1, x, minf, inf))", maxima_method="nested quad_qagi")
add("M05", "exp(-y) sin^2 x on [0,pi]x[0,inf)", "NIntegrate[Exp[-y] Sin[x]^2, {x, 0, Pi}, {y, 0, Infinity}]",
    lambda: pi / 2,
    scipy="dblquad(lambda y, x: exp(-y)*sin(x)**2, 0, pi, 0, inf)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qagi(exp(-y)*sin(x)^2, y, 0, inf))$", maxima="Q(quad_qags(g, x, 0, %pi))",
    maxima_method="quad_qags over nested quad_qagi", mpmath="quad(lambda x, y: exp(-y)*sin(x)**2, [0, pi], [0, inf])",
    battery="H22")

# ------------------------------------------------------------------ H: 6-D and above
_v6 = "a, b, c, d, f, g"
add("H01", "(a+...+g)^2 on [0,1]^6", "NIntegrate[(a + b + c + d + f + g)^2, " + ", ".join(f"{{{v}, 0, 1}}" for v in _v6.split(", ")) + "]",
    mpf('9.5'),
    scipy="sobol(lambda X: X.sum(axis=1)**2, 6, 20)", scipy_method="scrambled Sobol, 2^20 points (scipy.stats.qmc)",
    battery="H08")
add("H02", "cos(a+...+g) on [0,1]^6", "NIntegrate[Cos[a + b + c + d + f + g], " + ", ".join(f"{{{v}, 0, 1}}" for v in _v6.split(", ")) + "]",
    lambda: (((exp(j) - 1) / j) ** 6).real,
    scipy="sobol(lambda X: np.cos(X.sum(axis=1)), 6, 20)", scipy_method="scrambled Sobol, 2^20 points")
_v8 = [f"x{i}" for i in range(1, 9)]
add("H03", "exp(-|x|^2) on [0,1]^8", "NIntegrate[Exp[-(" + " + ".join(v + "^2" for v in _v8) + ")], " +
    ", ".join(f"{{{v}, 0, 1}}" for v in _v8) + "]", lambda: (sqrt(pi) / 2 * erf(1)) ** 8,
    scipy="sobol(lambda X: np.exp(-(X*X).sum(axis=1)), 8, 20)", scipy_method="scrambled Sobol, 2^20 points")
_v10 = [f"x{i}" for i in range(1, 11)]
add("H04", "exp(-|x|^2) on [0,1]^10", "NIntegrate[Exp[-(" + " + ".join(v + "^2" for v in _v10) + ")], " +
    ", ".join(f"{{{v}, 0, 1}}" for v in _v10) + "]", lambda: (sqrt(pi) / 2 * erf(1)) ** 10,
    scipy="sobol(lambda X: np.exp(-(X*X).sum(axis=1)), 10, 20)", scipy_method="scrambled Sobol, 2^20 points",
    battery="H09b")

# ------------------------------------------------------------------ R: Boole regions
add("R01", "Boole[x^2+y^2<=1] on [-1,1]^2 (= pi)", "NIntegrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]",
    lambda: pi,
    scipy="dblquad(lambda y, x: 1.0 if x*x+y*y <= 1 else 0.0, -1, 1, -1, 1)[0]", scipy_method="dblquad of the indicator",
    maxima_pre="g(x) := Q(quad_qags(charfun(x^2+y^2 <= 1), y, -1, 1))$", maxima="Q(quad_qags(g, x, -1, 1))",
    maxima_method="nested quad_qags of charfun", battery="H10")
add("R02", "Boole[y<x^2] on [0,1]^2 (= 1/3)", "NIntegrate[Boole[y < x^2], {x, 0, 1}, {y, 0, 1}]", mpf(1) / 3,
    scipy="dblquad(lambda y, x: 1.0 if y < x*x else 0.0, 0, 1, 0, 1)[0]", scipy_method="dblquad of the indicator",
    maxima_pre="g(x) := Q(quad_qags(charfun(y < x^2), y, 0, 1))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags of charfun", battery="H26")
add("R03", "Boole[x>y] on [0,1]^2 (= 1/2)", "NIntegrate[Boole[x > y], {x, 0, 1}, {y, 0, 1}]", mpf(1) / 2,
    scipy="dblquad(lambda y, x: 1.0 if x > y else 0.0, 0, 1, 0, 1)[0]", scipy_method="dblquad of the indicator",
    maxima_pre="g(x) := Q(quad_qags(charfun(x > y), y, 0, 1))$", maxima="Q(quad_qags(g, x, 0, 1))",
    maxima_method="nested quad_qags of charfun", battery="J13")
add("R04", "x^2 + y^2 Boole[x<0] on [-1,1]x[0,1]", "NIntegrate[x^2 + y^2 Boole[x < 0], {x, -1, 1}, {y, 0, 1}]",
    mpf(1),
    scipy="dblquad(lambda y, x: x*x + (y*y if x < 0 else 0.0), -1, 1, 0, 1)[0]", scipy_method="dblquad",
    maxima_pre="g(x) := Q(quad_qags(x^2 + y^2*charfun(x < 0), y, 0, 1))$", maxima="Q(quad_qags(g, x, -1, 1))",
    maxima_method="nested quad_qags of charfun", battery="J24")
add("R05", "Boole[r<=1]/r on [-1,1]^3 (= 2 pi)",
    "NIntegrate[Boole[x^2 + y^2 + z^2 <= 1]/Sqrt[x^2 + y^2 + z^2], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]",
    lambda: 2 * pi,
    scipy="tplquad(lambda z, y, x: (1/math.sqrt(x*x+y*y+z*z) if 0 < x*x+y*y+z*z <= 1 else 0.0), -1, 1, -1, 1, -1, 1)[0]",
    scipy_method="tplquad of the indicator", battery="H20")

# ------------------------------------------------------------------ G: geometric regions, {x, y} ∈ reg
# scipy/Maxima get the region as the iterated integral a user would write: dependent bounds
# (split where a bound changes formula); curves and surfaces need the parametrisation
# written by hand (said so in the routine column). mpmath only where a 2-D/1-D map is the
# natural call.
NQ2 = "nested quad_qags"


def gadd(cid, title, expr, ref, **kw):
    """add() with the Wolfram column given the ASCII spelling of ∈ (its script reader
    does not take the UTF-8 character)."""
    kw.setdefault("wolfram", expr.replace(" ∈ ", " \\[Element] "))
    add(cid, title, expr, ref, **kw)


gadd("G01", "exp(-x^2-y^2) over the unit disk", "NIntegrate[Exp[-x^2 - y^2], {x, y} ∈ Disk[]]",
    lambda: pi * (1 - exp(-1)),
    scipy="dblquad(lambda y, x: exp(-x*x-y*y), -1, 1, lambda x: -math.sqrt(1-x*x), lambda x: math.sqrt(1-x*x))[0]",
    scipy_method="dblquad, dependent bounds",
    maxima_pre="g(x) := Q(quad_qags(exp(-x^2-y^2), y, -sqrt(1-x^2), sqrt(1-x^2)))$",
    maxima="Q(quad_qags(g, x, -1, 1))", maxima_method=NQ2, battery="R03")
gadd("G02", "exp(x) cos(y) over Disk[{1, 2}, 1/2]", "NIntegrate[Exp[x] Cos[y], {x, y} ∈ Disk[{1, 2}, 1/2]]",
    lambda: quad(lambda r, t: r * exp(1 + r * cos(t)) * cos(2 + r * sin(t)), [0, mpf(1) / 2], [0, 2 * pi]),
    scipy="dblquad(lambda y, x: exp(x)*cos(y), 0.5, 1.5, lambda x: 2-math.sqrt(max(0.25-(x-1)**2, 0)), lambda x: 2+math.sqrt(max(0.25-(x-1)**2, 0)))[0]",
    scipy_method="dblquad, dependent bounds",
    maxima_pre="g(x) := Q(quad_qags(exp(x)*cos(y), y, 2-sqrt(1/4-(x-1)^2), 2+sqrt(1/4-(x-1)^2)))$",
    maxima="Q(quad_qags(g, x, 1/2, 3/2))", maxima_method=NQ2)
gadd("G03", "sin(x+y) over a triangle", "NIntegrate[Sin[x + y], {x, y} ∈ Triangle[{{0, 0}, {2, 1}, {1, 3}}]]",
    lambda: quad(lambda x: quad(lambda y: sin(x + y), [x / 2, 3 * x]), [0, 1]) +
    quad(lambda x: quad(lambda y: sin(x + y), [x / 2, 5 - 2 * x]), [1, 2]),
    scipy="dblquad(lambda y, x: sin(x+y), 0, 1, lambda x: x/2, lambda x: 3*x)[0] + dblquad(lambda y, x: sin(x+y), 1, 2, lambda x: x/2, lambda x: 5-2*x)[0]",
    scipy_method="2 dblquad, dependent bounds",
    maxima_pre="g1(x) := Q(quad_qags(sin(x+y), y, x/2, 3*x))$ g2(x) := Q(quad_qags(sin(x+y), y, x/2, 5-2*x))$",
    maxima="Q(quad_qags(g1, x, 0, 1)) + Q(quad_qags(g2, x, 1, 2))", maxima_method="2 " + NQ2)
gadd("G04", "x^2 over the unit ball", "NIntegrate[x^2, {x, y, z} ∈ Ball[]]", lambda: 4 * pi / 15,
    scipy="tplquad(lambda z, y, x: x*x, -1, 1, lambda x: -math.sqrt(1-x*x), lambda x: math.sqrt(1-x*x), lambda x, y: -math.sqrt(max(1-x*x-y*y, 0)), lambda x, y: math.sqrt(max(1-x*x-y*y, 0)))[0]",
    scipy_method="tplquad, dependent bounds",
    maxima_pre=("g2(x, y) := Q(quad_qags(x^2, z, -sqrt(max(0, 1-x^2-y^2)), sqrt(max(0, 1-x^2-y^2))))$ "
                "g1(x) := Q(quad_qags(lambda([y], g2(x, y)), y, -sqrt(1-x^2), sqrt(1-x^2)))$"),
    maxima="Q(quad_qags(g1, x, -1, 1))", maxima_method=NQ2, battery="R04")
gadd("G05", "exp(x+y+z) over the unit tetrahedron",
    "NIntegrate[Exp[x + y + z], {x, y, z} ∈ Tetrahedron[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]]",
    lambda: quad(lambda s: exp(s) * s ** 2 / 2, [0, 1]),
    scipy="tplquad(lambda z, y, x: exp(x+y+z), 0, 1, 0, lambda x: 1-x, 0, lambda x, y: 1-x-y)[0]",
    scipy_method="tplquad, dependent bounds",
    maxima_pre="g2(x, y) := Q(quad_qags(exp(x+y+z), z, 0, 1-x-y))$ g1(x) := Q(quad_qags(lambda([y], g2(x, y)), y, 0, 1-x))$",
    maxima="Q(quad_qags(g1, x, 0, 1))", maxima_method=NQ2)
gadd("G06", "exp(x y) over an L-shaped polygon",
    "NIntegrate[Exp[x y], {x, y} ∈ Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}]]",
    lambda: quad(lambda x, y: exp(x * y), [0, 2], [0, 1]) + quad(lambda x, y: exp(x * y), [0, 1], [1, 2]),
    scipy="dblquad(lambda y, x: exp(x*y), 0, 2, 0, 1)[0] + dblquad(lambda y, x: exp(x*y), 0, 1, 1, 2)[0]",
    scipy_method="2 dblquad (the L split by hand)",
    maxima_pre="g1(x) := Q(quad_qags(exp(x*y), y, 0, 1))$ g2(x) := Q(quad_qags(exp(x*y), y, 1, 2))$",
    maxima="Q(quad_qags(g1, x, 0, 2)) + Q(quad_qags(g2, x, 0, 1))", maxima_method="2 " + NQ2)
gadd("G07", "x^2 over the annulus 1 <= r <= 2 (ImplicitRegion)",
    "NIntegrate[x^2, {x, y} ∈ ImplicitRegion[1 <= x^2 + y^2 <= 4, {x, y}]]", lambda: 15 * pi / 4,
    scipy=("dblquad(lambda y, x: x*x, -2, 2, lambda x: -math.sqrt(4-x*x), lambda x: math.sqrt(4-x*x))[0]"
           " - dblquad(lambda y, x: x*x, -1, 1, lambda x: -math.sqrt(1-x*x), lambda x: math.sqrt(1-x*x))[0]"),
    scipy_method="2 dblquad (outer disk minus inner, by hand)",
    maxima_pre=("g1(x) := Q(quad_qags(x^2, y, -sqrt(4-x^2), sqrt(4-x^2)))$ "
                "g2(x) := Q(quad_qags(x^2, y, -sqrt(1-x^2), sqrt(1-x^2)))$"),
    maxima="Q(quad_qags(g1, x, -2, 2)) - Q(quad_qags(g2, x, -1, 1))", maxima_method="2 " + NQ2, battery="R13")
gadd("G08", "x^2 over the lens of two unit disks (RegionIntersection)",
    "NIntegrate[x^2, {x, y} ∈ RegionIntersection[Disk[{0, 0}], Disk[{1, 0}]]]",
    lambda: quad(lambda x: 2 * x * x * sqrt(2 * x - x * x), [0, mpf(1) / 2]) +
    quad(lambda x: 2 * x * x * sqrt(1 - x * x), [mpf(1) / 2, 1]),
    scipy=("dblquad(lambda y, x: x*x, 0, 0.5, lambda x: -math.sqrt(2*x-x*x), lambda x: math.sqrt(2*x-x*x))[0]"
           " + dblquad(lambda y, x: x*x, 0.5, 1, lambda x: -math.sqrt(1-x*x), lambda x: math.sqrt(1-x*x))[0]"),
    scipy_method="2 dblquad (the lens split by hand)",
    maxima_pre=("g1(x) := Q(quad_qags(x^2, y, -sqrt(2*x-x^2), sqrt(2*x-x^2)))$ "
                "g2(x) := Q(quad_qags(x^2, y, -sqrt(1-x^2), sqrt(1-x^2)))$"),
    maxima="Q(quad_qags(g1, x, 0, 1/2)) + Q(quad_qags(g2, x, 1/2, 1))", maxima_method="2 " + NQ2)
gadd("G09", "exp(x) ds over the unit circle", "NIntegrate[Exp[x], {x, y} ∈ Circle[]]", lambda: 2 * pi * besseli(0, 1),
    scipy="quad(lambda t: exp(math.cos(t)), 0, 2*pi)[0]", scipy_method="quad of the parametrisation (by hand)",
    maxima="Q(quad_qags(exp(cos(t)), t, 0, 2*%pi))", maxima_method="quad_qags of the parametrisation (by hand)",
    mpmath="quad(lambda t: exp(cos(t)), [0, 2*pi])")
gadd("G10", "exp(z) dS over the unit sphere", "NIntegrate[Exp[z], {x, y, z} ∈ Sphere[]]", lambda: 4 * pi * sinh(1),
    scipy="dblquad(lambda t, p: exp(math.cos(p))*math.sin(p), 0, pi, 0, 2*pi)[0]",
    scipy_method="dblquad of the parametrisation (by hand)",
    maxima_pre="g(p) := Q(quad_qags(exp(cos(p))*sin(p), t, 0, 2*%pi))$", maxima="Q(quad_qags(g, p, 0, %pi))",
    maxima_method="nested quad_qags of the parametrisation (by hand)",
    mpmath="quad(lambda p, t: exp(cos(p))*sin(p), [0, pi], [0, 2*pi])")
gadd("G11", "exp(-x^2-y^2) over the unit disk, WP 30", "NIntegrate[Exp[-x^2 - y^2], {x, y} ∈ Disk[], WorkingPrecision -> 30]",
    lambda: pi * (1 - exp(-1)), wp=30, mpmath="quad(lambda r, t: r*exp(-r*r), [0, 1], [0, 2*pi])")
gadd("G12", "exp(-x^2-y^2-z^2) over the unit ball, WP 30",
    "NIntegrate[Exp[-x^2 - y^2 - z^2], {x, y, z} ∈ Ball[], WorkingPrecision -> 30]",
    lambda: 4 * pi * quad(lambda r: r ** 2 * exp(-r ** 2), [0, 1]), wp=30)

# ------------------------------------------------------------------ W: WorkingPrecision
BR = "bromberg (fpprec = WP + 10, tol 10^-WP, <= 2^16 points)"
add("W01", "exp(-x^2) on [0,1], WP 30", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 30]",
    lambda: sqrt(pi) / 2 * erf(1), wp=30, mpmath="quad(lambda x: exp(-x*x), [0, 1])",
    maxima="bromberg(exp(-x^2), x, 0b0, 1b0)", maxima_method=BR, battery="I01")
add("W02", "exp(-x^2) on [0,1], WP 50", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 50]",
    lambda: sqrt(pi) / 2 * erf(1), wp=50, mpmath="quad(lambda x: exp(-x*x), [0, 1])",
    maxima="bromberg(exp(-x^2), x, 0b0, 1b0)", maxima_method=BR, battery="I02")
add("W03", "exp(-x^2) on [0,1], WP 100", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 100]",
    lambda: sqrt(pi) / 2 * erf(1), wp=100, mpmath="quad(lambda x: exp(-x*x), [0, 1])",
    maxima="bromberg(exp(-x^2), x, 0b0, 1b0)", maxima_method=BR)
add("W04", "log x/sqrt x on [0,1], WP 30", "NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}, WorkingPrecision -> 30]", -4,
    wp=30, mpmath="quad(lambda x: log(x)/sqrt(x), [0, 1])", battery="I03")
add("W05", "1/(1+x^2) on [0,inf), WP 50", "NIntegrate[1/(1 + x^2), {x, 0, Infinity}, WorkingPrecision -> 50]",
    lambda: pi / 2, wp=50, mpmath="quad(lambda x: 1/(1+x*x), [0, inf])", battery="I05")
add("W06", "sin x/x on [0,inf), WP 30", "NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 30]",
    lambda: pi / 2, wp=30, mpmath="quadosc(lambda x: sin(x)/x, [0, inf], omega=1)", battery="I04")
add("W07", "exp(-x^2-y^2) on [0,1]^2, WP 40", "NIntegrate[Exp[-x^2 - y^2], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 40]",
    lambda: (sqrt(pi) / 2 * erf(1)) ** 2, wp=40, mpmath="quad(lambda x, y: exp(-x*x-y*y), [0, 1], [0, 1])",
    maxima_pre="g(x) := bromberg(exp(-x^2-y^2), y, 0b0, 1b0)$", maxima="bromberg(g, 0b0, 1b0)",
    maxima_method="nested " + BR, battery="I38")
add("W08", "1/sqrt(1-x^2) on [-1,1], WP 40", "NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}, WorkingPrecision -> 40]",
    lambda: pi, wp=40, mpmath="quad(lambda x: 1/sqrt(1-x*x), [-1, 1])", battery="I48")
add("W09", "exp(-x) log x on [0,inf), WP 30", "NIntegrate[Exp[-x] Log[x], {x, 0, Infinity}, WorkingPrecision -> 30]",
    lambda: -euler, wp=30, mpmath="quad(lambda x: exp(-x)*log(x), [0, inf])", battery="I37")
add("W10", "J0(x) on [0,inf), WP 30", "NIntegrate[BesselJ[0, x], {x, 0, Infinity}, WorkingPrecision -> 30]", 1,
    wp=30, mpmath="quadosc(lambda x: besselj(0, x), [0, inf], zeros=lambda n: besseljzero(0, n))", battery="I47")
add("W11", "sin(x^2) on [0,inf), WP 30", "NIntegrate[Sin[x^2], {x, 0, Infinity}, WorkingPrecision -> 30]",
    lambda: sqrt(pi / 8), wp=30, mpmath="quadosc(lambda x: sin(x*x), [0, inf], zeros=lambda n: sqrt(pi*n))",
    battery="I42")


def main():
    ids = [c["id"] for c in CASES]
    assert len(ids) == len(set(ids)), "duplicate case id"
    with open(OUT, "w") as fh:
        for c in CASES:
            fh.write(json.dumps(c, ensure_ascii=False) + "\n")
    by = {}
    for c in CASES:
        by[c["group"]] = by.get(c["group"], 0) + 1
    print(f"{len(CASES)} cases -> {OUT}")
    for g, n in by.items():
        print(f"  {n:3d}  {g}")


if __name__ == "__main__":
    main()
