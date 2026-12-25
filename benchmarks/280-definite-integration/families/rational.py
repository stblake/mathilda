"""Rational functions over (-oo, oo) and [0, oo): high-degree and repeated complex
poles, expanded and factored denominators, symbolic parameters, poles on the
contour (principal values and divergence).

Generated whole-line cases: denominators prod ((x - p)^2 + q^2)^m with integer
p, q, random integer numerators of degree <= deg D - 2; the value is
2 pi i * sum of the residues in the upper half plane (exact Gaussian-rational
arithmetic in _exact.py), a rational multiple of Pi.  Principal values add
pi i * the residues at the real simple poles.
"""
import random
from fractions import Fraction as Fr

from _exact import GQ, I, padd, pmul, poly_from_roots, poly_text, residue, times_text, frac_text
from spec import DIVERGENT, rec

FAMILY = "rational"
PREFIX = "rat"
TITLE = "rational functions over the line and the half line"
ORDER = 1

R = []
INF = ("x", "-Infinity", "Infinity")
HALF = ("x", "0", "Infinity")

# ---------------------------------------------------------------- classics
R.append(rec("1/(1 + x^2)", INF, "Pi", d="easy"))
R.append(rec("1/(1 + x^4)", INF, "Pi/Sqrt[2]", d="easy"))
R.append(rec("x^2/(1 + x^4)", INF, "Pi/Sqrt[2]", d="easy"))
R.append(rec("1/(1 + x^6)", INF, "2 Pi/3", d="easy"))
R.append(rec("x^4/(1 + x^6)", INF, "2 Pi/3", d="medium"))
R.append(rec("1/(1 + x^8)", INF, "Pi Csc[Pi/8]/4", d="medium", src="GR 3.241.2 (m=1, n=8 over the line)"))
R.append(rec("1/(1 + x^10)", INF, "Pi/5 Csc[Pi/10]", d="medium", src="GR 3.241.2"))
R.append(rec("1/(1 + x^12)", INF, "Pi/6 Csc[Pi/12]", d="hard", src="GR 3.241.2"))
R.append(rec("x^6/(1 + x^12)", INF, "Pi/6 Csc[7 Pi/12]", d="hard", src="GR 3.241.2"))
R.append(rec("1/(x^2 + x + 1)", INF, "2 Pi/Sqrt[3]", d="easy"))
R.append(rec("1/(x^2 + x + 1)^2", INF, "4 Pi/(3 Sqrt[3])", d="medium"))
R.append(rec("1/(x^4 + x^2 + 1)", INF, "Pi/Sqrt[3]", d="medium"))
R.append(rec("(x^2 + 1)/(x^4 + 1)", INF, "Sqrt[2] Pi", d="easy"))
R.append(rec("1/(x^4 + 2 x^2 + 2)", INF, "Pi/2 Sqrt[(Sqrt[2] - 1)]", d="hard", src="derived: x^4+2x^2+2, roots x^2 = -1 +- I"))
R.append(rec("x^2/(x^2 + 1)^2", INF, "Pi/2", d="easy"))
R.append(rec("x^4/(x^2 + 1)^4", INF, "Pi/16", d="medium"))
R.append(rec("1/((x^2 + 1) (x^2 + 4) (x^2 + 9))", INF, "Pi/60", d="easy"))
R.append(rec("1/((x^2 + 1)^2 (x^2 + 2))", INF, "Pi (Sqrt[2] - 1)/2", d="medium",
             src="derived: partial fractions in x^2"))
R.append(rec("1/(x^3 + 1)", HALF, "2 Pi/(3 Sqrt[3])", d="medium", src="GR 3.241.2"))
R.append(rec("x/(x^3 + 1)", HALF, "2 Pi/(3 Sqrt[3])", d="medium", src="GR 3.241.2"))
R.append(rec("1/(x^3 + 8)", HALF, "Pi/(6 Sqrt[3])", d="medium", src="GR 3.241.2 scaled"))
R.append(rec("1/(x^4 + 1)", HALF, "Pi/(2 Sqrt[2])", d="easy"))
R.append(rec("1/(x^5 + 1)", HALF, "Pi/5 Csc[Pi/5]", d="hard", src="GR 3.241.2"))
R.append(rec("x^2/(x^5 + 1)", HALF, "Pi/5 Csc[3 Pi/5]", d="hard", src="GR 3.241.2"))
R.append(rec("x^3/(x^7 + 1)", HALF, "Pi/7 Csc[4 Pi/7]", d="hard", src="GR 3.241.2"))
R.append(rec("1/(x^6 + 1)", HALF, "Pi/3", d="medium"))
R.append(rec("x/(x^6 + 1)", HALF, "Pi/(3 Sqrt[3])", d="medium", src="GR 3.241.2"))
R.append(rec("1/(x^9 + 1)", HALF, "Pi/9 Csc[Pi/9]", d="hard", src="GR 3.241.2"))
R.append(rec("x^4/(x^9 + 1)", HALF, "Pi/9 Csc[5 Pi/9]", d="hard", src="GR 3.241.2"))
R.append(rec("x^2/(x^3 + 1)^2", HALF, "1/3", d="easy"))
R.append(rec("1/((x + 1)^2 (x + 2))", HALF, "1 - Log[2]", d="easy"))
R.append(rec("1/(x^2 + 3 x + 2)", HALF, "Log[2]", d="easy"))
R.append(rec("(x - 1)/(x^3 - 1)", HALF, "2 Pi/(3 Sqrt[3])", d="medium", pts=["1"],
             src="derived: cancels to 1/(x^2+x+1); the removable point x=1"))
R.append(rec("1/(x^2 + 1)", ("x", "1", "Infinity"), "Pi/4", d="easy"))
R.append(rec("1/(x^4 + 1)", ("x", "1", "Infinity"),
             "(Pi - 2 Log[1 + Sqrt[2]])/(4 Sqrt[2])",
             d="hard", src="derived: x -> 1/x gives int_0^1 x^2/(1+x^4)"))
R.append(rec("1/(x^4 + 1)", ("x", "-1", "1"), "(Pi + 2 ArcCoth[Sqrt[2]])/(2 Sqrt[2])", d="medium",
             src="derived: antiderivative of 1/(1+x^4)"))

# ---------------------------------------------- symbolic parameters
R.append(rec("1/(x^2 + a^2)^2", INF, "Pi/(2 a^3)", assum="a > 0", samples=[{"a": "2"}, {"a": "3/7"}], d="easy"))
R.append(rec("1/((x^2 + a^2) (x^2 + b^2))", INF, "Pi/(a b (a + b))", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "5"}, {"a": "1/3", "b": "4"}], d="medium", src="GR 3.252"))
R.append(rec("x^2/((x^2 + a^2) (x^2 + b^2))", INF, "Pi/(a + b)", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "5"}, {"a": "1/3", "b": "4"}], d="medium"))
R.append(rec("1/(x^2 + a^2)^3", HALF, "3 Pi/(16 a^5)", assum="a > 0", samples=[{"a": "2"}, {"a": "5/3"}], d="easy"))
R.append(rec("1/(x^2 + 2 b x + c)", INF, "Pi/Sqrt[c - b^2]", assum="c > b^2",
             samples=[{"b": "1", "c": "5"}, {"b": "-2", "c": "7"}], d="medium"))
R.append(rec("1/(x^4 + a^4)", HALF, "Pi/(2 Sqrt[2] a^3)", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}], d="medium"))
R.append(rec("x^(n - 1)/(1 + x^(2 n))", HALF, "Pi/(2 n)", assum="n > 0",
             samples=[{"n": "3"}, {"n": "5/2"}], d="medium", src="derived: u = x^n"))
R.append(rec("1/(x^n + 1)", HALF, "Pi/n Csc[Pi/n]", assum="n > 1",
             samples=[{"n": "3"}, {"n": "7/2"}], d="hard", src="GR 3.241.2"))
R.append(rec("1/((x + a) (x + b))", HALF, "Log[a/b]/(a - b)", assum="a > 0 && b > 0 && a != b",
             samples=[{"a": "2", "b": "5"}, {"a": "1/3", "b": "4"}], d="medium"))
R.append(rec("1/((x^2 + a^2) (x^2 + 1))", HALF, "Pi/(2 a (a + 1))", assum="a > 0",
             samples=[{"a": "2"}, {"a": "1/5"}], d="medium"))

# --------------------------- half-line x^m/(1+x^n) and 1/prod(x + a_k)
for (m, n) in [(0, 3), (1, 4), (2, 4), (0, 5), (3, 5), (1, 6), (3, 6), (2, 7), (5, 8), (0, 10), (6, 11), (4, 12)]:
    R.append(rec(f"x^{m}/(1 + x^{n})" if m else f"1/(1 + x^{n})", HALF, f"Pi/{n} Csc[{m + 1} Pi/{n}]",
                 d="hard" if n >= 7 else "medium", src="GR 3.241.2"))

rng = random.Random(280)
for sets in [(1, 2, 3), (1, 3, 4), (2, 3, 5, 7), (1, 2, 4, 8), (1, 2, 3, 4, 5), (1, 5, 6)]:
    # int_0^oo 1/prod(x + a_k) = -sum_k c_k Log[a_k], c_k = 1/prod_{j!=k}(a_j - a_k)
    terms = []
    for k, ak in enumerate(sets):
        c = Fr(1)
        for j, aj in enumerate(sets):
            if j != k:
                c /= (aj - ak)
        terms.append((-c, ak))
    exp = " + ".join(f"({frac_text(c)}) Log[{a}]" for c, a in terms if a != 1)
    den = " ".join(f"(x + {a})" for a in sets)
    R.append(rec(f"1/({den})", HALF, exp, d="medium", src="derived: partial fractions"))


# ---------------------------------- generated: residues in the upper half plane
def whole_line(num, quads, reals=(), pv=False):
    """num: integer coefficients (constant first); quads: [(p, q, m)] for
    ((x-p)^2+q^2)^m; reals: real simple poles (pv)."""
    roots = []
    for p, q, m in quads:
        roots.append((GQ(p, q), m))
        roots.append((GQ(p, -q), m))
    for r in reals:
        roots.append((GQ(r), 1))
    numq = [GQ(c) for c in num]
    tot = GQ()
    for k, (r, m) in enumerate(roots):
        res = residue(numq, roots, 1, k)
        if r.im > 0:
            tot = tot + 2 * I * res
        elif r.im == 0:
            tot = tot + I * res
    assert tot.im == 0, tot
    return tot.re, poly_from_roots(roots)


def quad_text(p, q, m):
    inner = f"x^2 + {q * q}" if p == 0 else (f"(x - {p})^2 + {q * q}" if p > 0 else f"(x + {-p})^2 + {q * q}")
    return f"({inner})" + (f"^{m}" if m > 1 else "")


GEN = [
    ([1, 0, 1], [(0, 1, 1), (1, 2, 1)]),
    ([3, -1], [(1, 1, 2), (-1, 3, 1)]),
    ([0, 0, 1, 0, 2], [(0, 1, 2), (2, 1, 2)]),
    ([5], [(0, 2, 3)]),
    ([1, 1], [(1, 1, 1), (2, 1, 1), (3, 1, 1)]),
    ([2, -3, 1, 4], [(0, 1, 1), (1, 1, 1), (-1, 2, 1)]),
    ([1], [(0, 1, 4), (0, 2, 1)]),
    ([7, 0, -1, 0, 0, 0, 1], [(0, 1, 2), (0, 3, 2)]),
    ([1, 2, 3, 4, 5, 6], [(1, 1, 1), (-1, 1, 1), (0, 2, 1), (2, 3, 1)]),
    ([1, 0, 0, 0, 0, 0, 0, 0, 1], [(0, 1, 1), (1, 1, 1), (-1, 1, 1), (2, 2, 1), (-2, 1, 1)]),
    ([4, -1, 2], [(3, 2, 3)]),
    ([0, 1], [(-2, 1, 2), (1, 3, 1)]),
    ([1], [(0, 1, 1), (1, 1, 1), (2, 1, 1), (3, 1, 1), (4, 1, 1), (5, 1, 1)]),
    ([1, 0, 1], [(1, 2, 5)]),
    ([9, -8, 7, -6], [(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)]),
]
for idx, (num, quads) in enumerate(GEN):
    val, den = whole_line(num, quads)
    degd = len(den) - 1
    numt = poly_text(num)
    # alternate factored / expanded denominators (expanded = must factor first)
    if idx % 2 == 0:
        dent = " ".join(quad_text(*q) for q in quads)
    else:
        dent = poly_text(den)
    R.append(rec(f"({numt})/({dent})", INF, times_text(val, "Pi"),
                 d="hard" if degd >= 8 or idx % 2 else "medium",
                 src="derived: residues in the upper half plane"))

# half-line even integrands generated the same way
for num, quads in [([1, 0, 1], [(0, 1, 2), (0, 2, 1)]), ([0, 0, 0, 0, 1], [(0, 1, 3), (0, 3, 1)]),
                   ([2, 0, 1], [(0, 1, 1), (0, 2, 1), (0, 5, 1)])]:
    val, den = whole_line(num, quads)
    R.append(rec(f"({poly_text(num)})/({poly_text(den)})", HALF, times_text(val / 2, "Pi"),
                 d="hard", src="derived: half of the residue sum (even integrand)"))

# ---------------------------------- poles on the contour: principal values
PVG = [
    ([1], [(0, 1, 1)], [1]),
    ([1], [(0, 1, 1)], [0, 2]),
    ([0, 1], [(1, 1, 1)], [-1]),
    ([1, 0, 1], [(0, 2, 1)], [1, -1]),
    ([1], [(0, 1, 2)], [3]),
    ([2, 1], [(1, 2, 1), (0, 1, 1)], [0]),
]
for num, quads, reals in PVG:
    val, den = whole_line(num, quads, reals, pv=True)
    dent = " ".join(quad_text(*q) for q in quads) + " " + " ".join(
        f"(x - {r})" if r > 0 else (f"(x + {-r})" if r < 0 else "x") for r in reals)
    integ = f"({poly_text(num)})/({dent})"
    R.append(rec(integ, INF, times_text(val, "Pi"), opts=["PrincipalValue -> True"],
                 pv=[str(r) for r in reals], d="hard", src="derived: 2 pi i UHP residues + pi i real residues"))
    R.append(rec(integ, INF, DIVERGENT, d="medium", src="derived: non-integrable pole on the real line"))

R.append(rec("1/x", ("x", "-1", "2"), "Log[2]", opts=["PrincipalValue -> True"], pv=["0"], d="easy"))
R.append(rec("1/(x - 1)", ("x", "0", "3"), "Log[2]", opts=["PrincipalValue -> True"], pv=["1"], d="easy"))
R.append(rec("1/(x^2 - 1)", ("x", "0", "Infinity"), "0", opts=["PrincipalValue -> True"], pv=["1"], d="medium",
             src="derived: (1/2) Log|(x-1)/(x+1)| vanishes at 0 and oo"))
R.append(rec("1/(x^2 - 1)", ("x", "0", "3"), "-Log[2]/2", opts=["PrincipalValue -> True"], pv=["1"], d="medium"))
R.append(rec("1/(x^3 - 1)", INF, "-Pi/Sqrt[3]", opts=["PrincipalValue -> True"], pv=["1"], d="hard",
             src="derived: 2 pi i Res_(e^(2 pi i/3)) + pi i Res_1"))
R.append(rec("x/(x^4 - 1)", ("x", "0", "Infinity"), "0", opts=["PrincipalValue -> True"], pv=["1"], d="hard",
             src="derived: u = x^2 gives (1/2) PV int_0^oo du/(u^2-1) = 0"))
R.append(rec("1/(x (x - 1) (x - 2))", ("x", "-1", "3"), "0", opts=["PrincipalValue -> True"], pv=["0", "1", "2"],
             d="hard", src="derived: odd about x=1 on the symmetric interval"))

R.append(rec("1/x^2", ("x", "-1", "1"), DIVERGENT, d="easy"))
R.append(rec("1/(x - 1)^2", ("x", "0", "2"), DIVERGENT, d="easy"))
R.append(rec("x/(1 + x^2)", INF, DIVERGENT, d="medium", src="classical: log divergence at both ends; PV = 0"))
R.append(rec("x/(1 + x^2)", INF, "0", opts=["PrincipalValue -> True"], d="medium",
             src="classical: Cauchy principal value at infinity", kind="pv"))
R.append(rec("1/(1 + x)", HALF, DIVERGENT, d="easy"))
R.append(rec("x^3/(1 + x^4)", HALF, DIVERGENT, d="easy"))
R.append(rec("1/(x^2 - 3 x + 2)", ("x", "0", "3"), DIVERGENT, d="medium"))

RECORDS = R
