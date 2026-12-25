"""Trigonometric rational integrals over [0, 2 Pi] and [0, Pi], power integrals over
[0, Pi/2], and classical parametric ones.

Generated cases: N(Cos x, Sin x) / prod (a + b Cos x + c Sin x)^m with
a^2 - b^2 - c^2 a perfect square, so the poles of the z = E^(I x) image are
Gaussian rationals; the value is 2 Pi * the sum of the residues inside the unit
circle of N(...) z^(M - n - 1) / prod F_k(z)^m_k (exact, _exact.py).
"""
from fractions import Fraction as Fr
from math import comb, factorial

from _exact import GQ, I, padd, pmul, ppow, pscale, residue, times_text, frac_text
from spec import DIVERGENT, rec

FAMILY = "trig"
PREFIX = "trg"
TITLE = "trigonometric rational integrals over a period"
ORDER = 2

R = []
P2 = ("x", "0", "2 Pi")
P1 = ("x", "0", "Pi")
PH = ("x", "0", "Pi/2")

# ------------------------------------------------------------ classics
R.append(rec("1/(2 + Cos[x])", P2, "2 Pi/Sqrt[3]", d="easy"))
R.append(rec("1/(5 - 4 Cos[x])", P2, "2 Pi/3", d="easy"))
R.append(rec("1/(2 + Sin[x])", P2, "2 Pi/Sqrt[3]", d="easy"))
R.append(rec("1/(3 + Cos[x] + Sin[x])", P2, "2 Pi/Sqrt[7]", d="medium", src="GR 3.613.1 type"))
R.append(rec("1/(2 + Cos[x])^2", P2, "4 Pi/(3 Sqrt[3])", d="medium"))
R.append(rec("1/(a + b Cos[x])", P2, "2 Pi/Sqrt[a^2 - b^2]", assum="a > b > 0",
             samples=[{"a": "3", "b": "1"}, {"a": "5/2", "b": "2"}], d="medium", src="GR 3.613.2"))
R.append(rec("1/(a + b Cos[x])^2", P2, "2 Pi a/(a^2 - b^2)^(3/2)", assum="a > b > 0",
             samples=[{"a": "3", "b": "1"}, {"a": "5/2", "b": "2"}], d="hard"))
R.append(rec("1/(a + b Cos[x])", P1, "Pi/Sqrt[a^2 - b^2]", assum="a > Abs[b]",
             samples=[{"a": "3", "b": "-1"}, {"a": "5/2", "b": "2"}], d="medium"))
R.append(rec("Sin[x]^2/(a + b Cos[x])", P2, "2 Pi (a - Sqrt[a^2 - b^2])/b^2", assum="a > b > 0",
             samples=[{"a": "3", "b": "1"}, {"a": "5/2", "b": "2"}], d="hard", src="GR 3.613 type"))
R.append(rec("Cos[n x]/(1 - 2 r Cos[x] + r^2)", P2, "2 Pi r^n/(1 - r^2)",
             assum="0 < r < 1 && Element[n, Integers] && n >= 0",
             samples=[{"r": "1/2", "n": "3"}, {"r": "1/3", "n": "5"}], d="hard", src="GR 3.616.7"))
R.append(rec("Cos[3 x]/(5 - 4 Cos[x])", P2, "Pi/12", d="medium", src="GR 3.616.7 (r = 1/2, n = 3)"))
R.append(rec("(1 - r^2)/(1 - 2 r Cos[x] + r^2)", P2, "2 Pi", assum="0 < r < 1",
             samples=[{"r": "1/2"}, {"r": "9/10"}], d="medium", src="Poisson kernel"))
R.append(rec("Cos[x]^2/(5 + 4 Cos[x])", P2, "5 Pi/12", d="medium", src="derived"))
R.append(rec("Exp[Cos[x]]", P2, "2 Pi BesselI[0, 1]", d="medium", src="DLMF 10.32.1"))
R.append(rec("Exp[a Cos[x]]", P1, "Pi BesselI[0, a]", assum="Element[a, Reals]",
             samples=[{"a": "2"}, {"a": "-3/2"}], d="medium", src="DLMF 10.32.1"))
R.append(rec("Exp[Cos[x]] Cos[Sin[x]]", P2, "2 Pi", d="medium", src="classical: mean value of Re e^z"))
R.append(rec("Exp[Cos[x]] Cos[Sin[x] - 3 x]", P2, "Pi/3", d="hard", src="classical: 2 Pi/n!, n=3"))
R.append(rec("Cos[Sin[x]]", P1, "Pi BesselJ[0, 1]", d="medium", src="DLMF 10.9.1"))
R.append(rec("Cos[x - Sin[x]]", P1, "Pi BesselJ[1, 1]", d="hard", src="Bessel integral DLMF 10.9.2"))
R.append(rec("Cos[3 x - 2 Sin[x]]", P1, "Pi BesselJ[3, 2]", d="hard", src="Bessel integral DLMF 10.9.2"))
R.append(rec("Log[5 - 4 Cos[x]]", P1, "2 Pi Log[2]", d="medium", src="GR 4.224.14: Pi Log[(a + Sqrt[a^2-b^2])/2]"))
R.append(rec("Log[1 - 2 r Cos[x] + r^2]", P1, "0", assum="0 < r < 1", samples=[{"r": "1/2"}, {"r": "4/5"}],
             d="hard", src="GR 4.224.9"))
R.append(rec("Log[1 - 2 r Cos[x] + r^2]", P1, "2 Pi Log[r]", assum="r > 1", samples=[{"r": "2"}, {"r": "7/3"}],
             d="hard", src="GR 4.224.9"))
R.append(rec("x Sin[x]/(1 + Cos[x]^2)", P1, "Pi^2/4", d="medium", src="classical (King)"))
R.append(rec("x/(1 + Sin[x])", P1, "Pi", d="medium", src="classical (King)"))
R.append(rec("Sin[x]^2/(5 + 3 Cos[x])", P1, "Pi/9", d="medium", src="derived (a - Sqrt[a^2 - b^2]) Pi/b^2"))
R.append(rec("1/(1 + Cos[x]^2)", P2, "Sqrt[2] Pi", d="medium"))
R.append(rec("1/(1 + Sin[x]^2)", PH, "Pi/(2 Sqrt[2])", d="easy"))
R.append(rec("1/(a^2 Cos[x]^2 + b^2 Sin[x]^2)", PH, "Pi/(2 a b)", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "3"}, {"a": "1/2", "b": "5"}], d="medium", src="GR 3.642.1"))
R.append(rec("1/(a^2 Cos[x]^2 + b^2 Sin[x]^2)^2", PH, "Pi (a^2 + b^2)/(4 a^3 b^3)", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "3"}, {"a": "1/2", "b": "5"}], d="hard", src="GR 3.642.3"))
R.append(rec("Tan[x]^(1/2)", PH, "Pi/Sqrt[2]", d="medium", src="GR 3.621 (Beta)"))
R.append(rec("Tan[x]^a", PH, "Pi/2 Sec[Pi a/2]", assum="-1 < a < 1", samples=[{"a": "1/3"}, {"a": "-1/2"}],
             d="hard", src="GR 3.622.1"))
R.append(rec("1/(1 + Tan[x])", PH, "Pi/4", d="easy", src="King"))
R.append(rec("Sin[x]^6", P2, "5 Pi/8", d="easy"))
R.append(rec("Sin[x]^4 Cos[x]^6", P2, "3 Pi/128", d="medium"))
R.append(rec("Cos[x]^10", P1, "63 Pi/256", d="easy"))
R.append(rec("Sin[x]^7 Cos[x]^5", PH, "1/120", d="easy", src="Beta: B(4,3)/2"))
R.append(rec("Sin[x]^(3/2)", PH, "Sqrt[Pi] Gamma[5/4]/(2 Gamma[7/4])", d="medium", src="GR 3.621.1"))
R.append(rec("Sin[x]^(1/3) Cos[x]^(1/5)", PH, "Beta[2/3, 3/5]/2", d="hard", src="GR 3.621.5"))
R.append(rec("Sin[x]^p", PH, "Sqrt[Pi] Gamma[(p + 1)/2]/(2 Gamma[p/2 + 1])", assum="p > -1",
             samples=[{"p": "5/2"}, {"p": "-1/3"}], d="hard", src="GR 3.621.1"))
R.append(rec("Sin[m x] Sin[n x]", P1, "0", assum="Element[m | n, Integers] && m > 0 && n > 0 && m != n",
             samples=[{"m": "2", "n": "5"}, {"m": "3", "n": "4"}], d="medium", src="orthogonality"))
R.append(rec("Sin[n x]^2", P1, "Pi/2", assum="Element[n, Integers] && n > 0",
             samples=[{"n": "3"}, {"n": "7"}], d="medium", src="orthogonality"))
R.append(rec("Sin[(2 n + 1) x]/Sin[x]", P1, "Pi", assum="Element[n, Integers] && n >= 0",
             samples=[{"n": "2"}, {"n": "5"}], d="hard", src="Dirichlet kernel"))
R.append(rec("Sin[7 x]/Sin[x]", P1, "Pi", d="medium", src="Dirichlet kernel"))
R.append(rec("Sin[6 x]^2/Sin[x]^2", P1, "6 Pi", d="hard", src="Fejer kernel"))
R.append(rec("Sin[x]/(Sin[x] + Cos[x])", PH, "Pi/4", d="easy", src="King"))
R.append(rec("Cos[x]^2/(1 + Exp[x])", ("x", "-Pi", "Pi"), "Pi/2", d="medium", src="King: x -> -x"))
R.append(rec("1/(1 + Sin[x]^4)", P2, "Pi Sqrt[2 + Sqrt[2]]/2^(1/4)", d="hard",
             src="derived: 1/(1+s^4) = (1/(1+I s^2) + 1/(1-I s^2))/2 and int dx/(1+c Sin^2) = 2 Pi/Sqrt[1+c]"))
R.append(rec("1/(2 - Cos[x])", ("x", "0", "Pi/2"), "(2 Pi)/(3 Sqrt[3])", d="medium",
             src="derived: (2/Sqrt[3]) ArcTan[Sqrt[3] Tan[x/2]] at x=Pi/2"))
R.append(rec("Sec[x]", ("x", "0", "Pi/2"), DIVERGENT, d="easy"))
R.append(rec("1/(1 - Cos[x])", P2, DIVERGENT, d="medium"))
R.append(rec("Tan[x]", P1, DIVERGENT, d="medium", src="classical: non-integrable pole at Pi/2; PV = 0"))
R.append(rec("Tan[x]", P1, "0", opts=["PrincipalValue -> True"], pv=["Pi/2"], d="hard", src="classical PV"))
R.append(rec("1/(Cos[x] - 1/2)", ("x", "0", "Pi"), "0",
             opts=["PrincipalValue -> True"], pv=["Pi/3"], d="hard",
             src="derived: t = Tan[x/2] gives PV int_0^oo 4 dt/(1 - 3 t^2) = 0"))


# ------------------------------------------------------ generated by residues
def trig_value(num_cs, factors):
    """num_cs: {(i, j): coeff} for Cos^i Sin^j; factors: [(a, b, c, m)] for
    (a + b Cos + c Sin)^m with a^2 - b^2 - c^2 a rational square."""
    zc = [GQ(Fr(1, 2)), GQ(), GQ(Fr(1, 2))]          # (1 + z^2)/2  = z cos
    zs = [GQ(0, Fr(1, 2)), GQ(), GQ(0, Fr(-1, 2))]    # (z^2 - 1)/(2i) = z sin
    n = max(i + j for (i, j) in num_cs)
    Nt = [GQ()]
    for (i, j), c in num_cs.items():
        term = pmul(pmul(ppow(zc, i), ppow(zs, j)), [GQ()] * 0 + [GQ(1)])
        term = pmul(term, [GQ()] * (n - i - j) + [GQ(1)])  # times z^(n-i-j)
        Nt = padd(Nt, pscale(term, Fr(c)))
    # factor (a + b cos + c sin) = F(z)/z, F = (b - i c)/2 z^2 + a z + (b + i c)/2
    roots = []
    lead = GQ(1)
    M = 0
    for a, b, c, m in factors:
        A2 = GQ(Fr(b, 1) / 2, -Fr(c, 1) / 2)
        disc = Fr(a) ** 2 - Fr(b) ** 2 - Fr(c) ** 2
        d = Fr(int(round(float(disc) ** 0.5 * 10**6)), 10**6)
        assert d * d == disc, (a, b, c)
        for sgn in (1, -1):
            r = (GQ(-a) + sgn * d) / (2 * A2) if A2.abs2() else None
            roots.append((r, m))
        lead = lead * powgq(A2, m)
        M += m
    zexp = M - n - 1
    numz = Nt
    if zexp > 0:
        numz = pmul(numz, [GQ()] * zexp + [GQ(1)])
    elif zexp < 0:
        roots.append((GQ(0), -zexp))
    tot = GQ()
    for k, (r, m) in enumerate(roots):
        if r.abs2() < 1:
            tot = tot + residue(numz, roots, lead, k)
        assert r.abs2() != 1
    val = 2 * tot   # 2 pi i * (1/i) * sum Res
    assert val.im == 0, val
    return val.re


def powgq(z, m):
    out = GQ(1)
    for _ in range(m):
        out = out * z
    return out


def cs_text(i, j):
    parts = []
    if i:
        parts.append("Cos[x]" + (f"^{i}" if i > 1 else ""))
    if j:
        parts.append("Sin[x]" + (f"^{j}" if j > 1 else ""))
    return " ".join(parts) if parts else "1"


def num_text(num):
    out = []
    for (i, j), c in num.items():
        c = Fr(c)
        mon = cs_text(i, j)
        if mon == "1":
            out.append(frac_text(c))
        elif c == 1:
            out.append(mon)
        elif c == -1:
            out.append("-" + mon)
        else:
            out.append(f"{frac_text(c)} {mon}")
    s = out[0]
    for t in out[1:]:
        s += (" - " + t[1:]) if t.startswith("-") else (" + " + t)
    return s


def fac_text(a, b, c, m):
    s = str(a)
    if b:
        s += (f" + {b} Cos[x]" if b > 0 else f" - {-b} Cos[x]") if abs(b) != 1 else (" + Cos[x]" if b > 0 else " - Cos[x]")
    if c:
        s += (f" + {c} Sin[x]" if c > 0 else f" - {-c} Sin[x]") if abs(c) != 1 else (" + Sin[x]" if c > 0 else " - Sin[x]")
    return f"({s})" + (f"^{m}" if m > 1 else "")


TG = [
    ({(0, 0): 1}, [(5, 3, 0, 1)]),
    ({(0, 0): 1}, [(5, 3, 0, 2)]),
    ({(0, 0): 1}, [(5, 3, 0, 3)]),
    ({(1, 0): 1}, [(5, 4, 0, 2)]),
    ({(2, 0): 1}, [(5, 4, 0, 1)]),
    ({(0, 0): 1}, [(3, 2, 2, 1)]),
    ({(0, 0): 1}, [(3, 2, 2, 2)]),
    ({(0, 1): 1}, [(3, 1, 2, 2)]),
    ({(0, 0): 1}, [(7, 2, 3, 1)]),
    ({(1, 1): 1}, [(7, 2, 3, 2)]),
    ({(0, 0): 1}, [(5, 3, 0, 1), (5, 0, 3, 1)]),
    ({(0, 0): 2, (1, 0): 1}, [(5, 4, 0, 1), (13, 5, 0, 1)]),
    ({(0, 0): 1}, [(13, 12, 0, 1), (5, 0, 4, 1)]),
    ({(3, 0): 1}, [(5, 3, 0, 2)]),
    ({(0, 2): 1, (1, 0): -1}, [(9, 4, 4, 2)]),
    ({(0, 0): 1}, [(13, 3, 4, 1), (3, 2, 1, 1)]),
    ({(2, 2): 1}, [(5, 4, 0, 3)]),
    ({(4, 0): 1}, [(5, -3, 0, 1)]),
    ({(0, 0): 1}, [(5, 4, 0, 1), (5, -4, 0, 1)]),
    ({(1, 0): 3, (0, 1): 2}, [(7, 2, 3, 1), (3, 1, 2, 1)]),
    ({(0, 0): 1}, [(17, 8, 0, 4)]),
    ({(0, 0): 1, (2, 0): 1}, [(25, 7, 0, 1), (25, 0, 24, 1)]),
]
for num, facs in TG:
    val = trig_value(num, facs)
    den = " ".join(fac_text(*f) for f in facs)
    nt = num_text(num)
    integ = f"1/({den})" if nt == "1" else f"({nt})/({den})"
    hard = len(facs) > 1 or any(f[3] >= 3 for f in facs)
    R.append(rec(integ, P2, times_text(val, "Pi"), d="hard" if hard else "medium",
                 src="derived: residues of the z = E^(I x) image inside the unit circle"))
    # functions of Cos alone are even: half on [0, Pi]
    if all(j == 0 for (i, j) in num) and all(f[2] == 0 for f in facs):
        R.append(rec(integ, P1, times_text(val / 2, "Pi"), d="hard" if hard else "medium",
                     src="derived: half period of an even integrand"))

# multiple-angle numerators: Cos[k x]/(a + b Cos x)
for k, a, b in [(2, 5, 4), (4, 5, 3), (5, 13, 12), (6, 5, 4)]:
    # Cos[k x] = Re z^k; value = 2 Pi/Sqrt[a^2-b^2] * r^k with r = (Sqrt[a^2-b^2] - a)/b
    s = Fr(int(round((a * a - b * b) ** 0.5)))
    r = (s - a) / b
    val = 2 * r ** k / s
    R.append(rec(f"Cos[{k} x]/({a} + {b} Cos[x])", P2, times_text(val, "Pi"), d="medium",
                 src="GR 3.613.2 with the Poisson expansion"))

RECORDS = R
