"""Fourier-type integrals: Dirichlet and sinc powers, Borwein products, Fresnel and
x^n-phase integrals, sin x/x^p, oscillatory times rational, Fourier transforms of
Gaussians and sech, principal values and divergent oscillatory integrals.

sinc powers: int_0^oo (Sin[x]/x)^n = Pi/(2^n (n-1)!) sum_k (-1)^k C(n,k) (n-2k)^(n-1).
Borwein products: int_0^oo prod_{k=0}^n Sin[a_k x]/(a_k x) =
Pi/(2^(n+1) n! prod a_k) sum_{g in {+-1}^n} (prod g) b_g^n Sign[b_g], b_g = a_0 + g.a
(computed exactly below).
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

from spec import DIVERGENT, rec

FAMILY = "fourier"
PREFIX = "fou"
TITLE = "Fourier-type and oscillatory integrals"
ORDER = 3

R = []
H = ("x", "0", "Infinity")
L = ("x", "-Infinity", "Infinity")


def times_text(q, sym):
    """q*sym, written sym/den or (num sym)/den."""
    q = F(q)
    if q.denominator == 1:
        return sym if q.numerator == 1 else f"{q.numerator} {sym}"
    if q.numerator == 1:
        return f"{sym}/{q.denominator}"
    return f"({q.numerator} {sym})/{q.denominator}"


def sinc_power(n):
    s = sum((-1) ** k * comb(n, k) * (n - 2 * k) ** (n - 1) for k in range(n // 2 + 1))
    return F(s, 2 ** n * factorial(n - 1))


def borwein(a):
    n = len(a) - 1
    s = F(0)
    for g in product([1, -1], repeat=n):
        b = a[0] + sum(gi * ai for gi, ai in zip(g, a[1:]))
        e = 1
        for gi in g:
            e *= gi
        s += e * b ** n * ((b > 0) - (b < 0))
    v = s / (2 ** (n + 1) * factorial(n))
    for ai in a:
        v /= ai
    return v


# ------------------------------------------------------------ Dirichlet / sinc
R.append(rec("Sin[x]/x", H, "Pi/2", osc="1", d="easy", src="classical Dirichlet"))
R.append(rec("Sin[x]/x", L, "Pi", osc="1", pts=["0"], d="easy", src="classical Dirichlet"))
R.append(rec("Sin[2 x]/x", H, "Pi/2", osc="2", d="easy"))
R.append(rec("Sin[a x]/x", H, "Pi/2", assum="a > 0", samples=[{"a": "3"}, {"a": "5"}], osc="1", d="medium"))
R.append(rec("Sin[a x]/x", H, "-Pi/2", assum="a < 0", samples=[{"a": "-2"}, {"a": "-3"}], osc="1", d="medium"))
R.append(rec("Sinc[x]", H, "Pi/2", osc="1", d="medium", src="Sinc = Sin[x]/x"))
R.append(rec("Sinc[x]^2", L, "Pi", osc="1", pts=["0"], d="medium"))
for n in range(2, 8):
    v = sinc_power(n)
    R.append(rec(f"Sin[x]^{n}/x^{n}", H, times_text(v, "Pi"), osc="1",
                 d="easy" if n == 2 else ("medium" if n <= 4 else "hard"),
                 src="GR 3.836.5: Pi/(2^n (n-1)!) sum (-1)^k C(n,k) (n-2k)^(n-1)"))
R.append(rec("Sin[x]^2/x^2", L, "Pi", osc="1", pts=["0"], d="easy"))
R.append(rec("Sin[a x]^2/x^2", H, "Pi a/2", assum="a > 0", samples=[{"a": "2"}, {"a": "3"}], osc="1", d="medium"))
R.append(rec("Sin[x]^3/x", H, "Pi/4", osc="1", d="medium", src="Sin^3 = (3 Sin[x] - Sin[3x])/4"))
R.append(rec("Sin[x]^5/x", H, "3 Pi/16", osc="1", d="medium", src="Sin^5 = (10 Sin x - 5 Sin 3x + Sin 5x)/16"))
R.append(rec("Sin[x]^3/x^2", H, "3 Log[3]/4", osc="1", d="hard",
             src="GR 3.827.1: (3 Sin x - Sin 3x)/4 over x^2, Frullani-type"))
R.append(rec("Sin[x]^4/x^2", H, "Pi/4", osc="1", d="medium",
             src="derived: Sin^4 = (4(1 - Cos 2x) - (1 - Cos 4x))/8 and int (1 - Cos bx)/x^2 = Pi b/2"))
R.append(rec("Sin[x] Cos[x]/x", H, "Pi/4", osc="2", d="easy"))
R.append(rec("Sin[x]^2 Cos[x]/x", H, "Log[3]/4", osc="1", d="hard",
             src="derived: Sin^2 Cos = (Cos x - Cos 3x)/4, Frullani"))
R.append(rec("Sin[x] Cos[x/2]/x", H, "Pi/2", osc="1/2", d="medium", src="Dirichlet discontinuous factor, |a| < 1"))
R.append(rec("Sin[x] Cos[x]/x", L, "Pi/2", osc="2", pts=["0"], d="medium", src="Dirichlet discontinuous factor, |a| = 1 (Pi/4 on the half line)"))
R.append(rec("Sin[x] Cos[2 x]/x", H, "0", osc="1", d="hard", src="Dirichlet discontinuous factor, |a| > 1"))
R.append(rec("Sin[3 x] Sin[x]/x^2", H, "Pi/2", osc="1", d="medium", src="GR 3.741.3: Pi Min[a,b]/2"))
R.append(rec("(1 - Cos[x])/x^2", H, "Pi/2", osc="1", d="easy"))
R.append(rec("(1 - Cos[a x])/x^2", H, "Pi a/2", assum="a > 0", samples=[{"a": "2"}, {"a": "3"}], osc="1",
             d="medium"))
R.append(rec("(Cos[x] - Cos[2 x])/x^2", H, "Pi/2", osc="1", d="medium", src="GR 3.784.4: Pi (b - a)/2"))
R.append(rec("(Cos[x] - Cos[3 x])/x", H, "Log[3]", osc="1", d="medium", src="Frullani"))
R.append(rec("(Cos[a x] - Cos[b x])/x", H, "Log[b/a]", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "2"}, {"a": "3", "b": "1"}], osc="1", d="hard", src="Frullani"))
R.append(rec("(Sin[x] - x Cos[x])/x^3", H, "Pi/4", osc="1", d="medium", src="GR 3.786 type; spherical Bessel j1"))
R.append(rec("Sin[Pi x]/(x (1 - x^2))", L, "2 Pi", pts=["-1", "0", "1"], osc="Pi", d="hard",
             src="derived: partial fractions, each piece a shifted Dirichlet integral; removable points +-1, 0"))

# ------------------------------------------------------------ Borwein products
for n in (2, 4, 6, 7):
    a = [F(1, 2 * k + 1) for k in range(n + 1)]
    v = borwein(a)
    integ = " ".join(["Sin[x]/x"] + [f"Sin[x/{2 * k + 1}]/(x/{2 * k + 1})" for k in range(1, n + 1)])
    if n < 7:
        R.append(rec(integ, H, times_text(v, "Pi"), d="hard", osc="1/15" if n == 2 else None,
                     src="Borwein-Borwein 2001: Pi/2 while sum_{k>=1} 1/(2k+1) <= 1",
                     tol=1e-17 if n == 4 else None,
                     note="NIntegrate reaches 1.5e-18 here, mpmath 2e-8" if n == 4 else ""))
    else:
        R.append(rec(integ, H, f"({v.numerator} Pi)/{v.denominator}", d="hard",
                     src="Borwein-Borwein 2001: the first product below Pi/2 (exact by the box-convolution formula)",
                     note="differs from Pi/2 by 1.5e-11 relative; NIntegrate at WorkingPrecision 40 agrees "
                          "with this value to 8e-30"))
R.append(rec("Sin[x]/x (Sin[x/2]/(x/2))^2", H, times_text(borwein([F(1), F(1, 2), F(1, 2)]), "Pi"), osc="1/2",
             d="hard", src="Borwein product, sum of the other frequencies = 1 (still Pi/2)"))
R.append(rec("Sin[x]/x (Sin[x/2]/(x/2))^3", H, times_text(borwein([F(1), F(1, 2), F(1, 2), F(1, 2)]), "Pi"),
             osc="1/2", d="hard", src="Borwein product, sum 3/2 > 1: 23 Pi/48 by the box-convolution formula"))

# ------------------------------------------------------------ Fresnel and x^n phases
R.append(rec("Sin[x^2]", H, "Sqrt[Pi/8]", d="medium", src="Fresnel"))
R.append(rec("Cos[x^2]", H, "Sqrt[Pi/8]", d="medium", src="Fresnel"))
R.append(rec("Exp[-x^2] Cos[x^2]", H, "Sqrt[Pi] Cos[Pi/8]/(2 2^(1/4))", d="hard",
             src="derived: Re (Sqrt[Pi]/2) (1 - I)^(-1/2)"))
R.append(rec("Exp[-x^2] Sin[x^2]", H, "Sqrt[Pi] Sin[Pi/8]/(2 2^(1/4))", d="hard",
             src="derived: Im (Sqrt[Pi]/2) (1 - I)^(-1/2)"))
R.append(rec("Cos[a x^2]", H, "Sqrt[Pi/(8 a)]", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}], d="hard",
             src="Fresnel scaled"))
R.append(rec("Sin[x^3]", H, "Gamma[1/3]/6", d="hard", src="GR 3.712.1: Gamma[1 + 1/n] Sin[Pi/(2n)]"))
R.append(rec("Cos[x^3]", H, "Gamma[4/3] Cos[Pi/6]", d="hard", src="GR 3.712.2: Gamma[1 + 1/n] Cos[Pi/(2n)]"))
R.append(rec("Sin[x^4]", H, "Gamma[5/4] Sin[Pi/8]", d="hard", src="GR 3.712.1"))
R.append(rec("Sin[x^2]/x", H, "Pi/4", d="medium", src="derived: u = x^2 gives (1/2) Dirichlet"))
# ------------------------------------------------------------ sin x/x^p, cos x/x^p
R.append(rec("Sin[x]/Sqrt[x]", H, "Sqrt[Pi/2]", osc="1", d="medium", src="GR 3.761.4: Gamma[mu] Sin[Pi mu/2]"))
R.append(rec("Cos[x]/Sqrt[x]", H, "Sqrt[Pi/2]", osc="1", d="medium", src="GR 3.761.9: Gamma[mu] Cos[Pi mu/2]"))
R.append(rec("Sin[x]/x^(3/2)", H, "Sqrt[2 Pi]", osc="1", d="medium", src="GR 3.761.4 (mu = -1/2)"))
R.append(rec("Cos[x]/x^(1/3)", H, "Gamma[2/3]/2", osc="1", d="hard", src="GR 3.761.9 (mu = 2/3)"))
R.append(rec("Sin[x] x^(-p)", H, "Gamma[1 - p] Cos[Pi p/2]", assum="0 < p < 2",
             samples=[{"p": "1/2"}, {"p": "3/2"}, {"p": "1/3"}], osc="1", d="hard", src="GR 3.761.4"))
R.append(rec("Sin[x]/(x + 1)", H, "Cos[1] (Pi/2 - SinIntegral[1]) + Sin[1] CosIntegral[1]", osc="1", d="hard",
             src="derived: u = x + 1, Sin[u - 1] expanded"))
R.append(rec("Cos[x]/(x + 1)", H, "Sin[1] (Pi/2 - SinIntegral[1]) - Cos[1] CosIntegral[1]", osc="1", d="hard",
             src="derived: u = x + 1, Cos[u - 1] expanded"))

# ------------------------------------------------------------ oscillatory x rational
R.append(rec("Cos[x]/(x^2 + 1)", H, "Pi/(2 E)", osc="1", d="easy", src="GR 3.723.2"))
R.append(rec("x Sin[x]/(x^2 + 1)", H, "Pi/(2 E)", osc="1", d="medium", src="GR 3.723.3"))
R.append(rec("Cos[3 x]/(x^2 + 4)", L, "Pi Exp[-6]/2", osc="3", d="medium", src="GR 3.723.2: Pi E^(-a b)/b over the line"))
R.append(rec("Sin[x]/(x (x^2 + 1))", H, "Pi (1 - 1/E)/2", osc="1", d="medium", src="GR 3.725.1"))
R.append(rec("Cos[x]/(x^2 + 1)^2", L, "Pi/E", osc="1", d="medium", src="derived: residue at I of a double pole"))
R.append(rec("Cos[a x]/(x^2 + 1)^2", L, "Pi (1 + a) Exp[-a]/2", assum="a > 0", samples=[{"a": "2"}, {"a": "3"}],
             osc="1", d="hard", src="derived: residue at I of a double pole"))
R.append(rec("x Sin[x]/(x^2 + 1)^2", L, "Pi/(2 E)", osc="1", d="hard", src="derived: double-pole residue"))
R.append(rec("Cos[x]/(x^4 + 1)", L, "Pi Exp[-1/Sqrt[2]] (Cos[1/Sqrt[2]] + Sin[1/Sqrt[2]])/Sqrt[2]", osc="1",
             d="hard", src="derived: residues -z E^(I k z)/4 at E^(I Pi/4), E^(3 I Pi/4)"))
R.append(rec("Cos[2 x]/(x^4 + 1)", L, "Pi Exp[-Sqrt[2]] (Cos[Sqrt[2]] + Sin[Sqrt[2]])/Sqrt[2]", osc="2",
             d="hard", src="derived: as above with k = 2"))
R.append(rec("Cos[x]/((x - 1)^2 + 1)", L, "Pi Cos[1]/E", osc="1", d="hard", src="derived: residue at 1 + I"))
R.append(rec("Sin[x]/((x - 1)^2 + 1)", L, "Pi Sin[1]/E", osc="1", d="hard", src="derived: residue at 1 + I"))
R.append(rec("Sin[x]/(x - 1)", ("x", "0", "2"), "2 Cos[1] SinIntegral[1]", opts=["PrincipalValue -> True"],
             pv=["1"], d="hard", src="derived: u = x - 1; the PV of Cos[u]/u over [-1, 1] vanishes"))
R.append(rec("Cos[x]/(x - 1)", ("x", "0", "2"), "-2 Sin[1] SinIntegral[1]", opts=["PrincipalValue -> True"],
             pv=["1"], d="hard", src="derived: u = x - 1"))

# ------------------------------------------------------------ Gaussian / sech transforms
R.append(rec("Exp[-x^2] Cos[2 x]", L, "Sqrt[Pi]/E", d="easy", src="GR 3.896.4"))
R.append(rec("Exp[-x^2] Cos[a x]", L, "Sqrt[Pi] Exp[-a^2/4]", assum="Element[a, Reals]",
             samples=[{"a": "2"}, {"a": "-3"}], d="medium", src="GR 3.896.4"))
R.append(rec("Exp[-a x^2] Cos[b x]", H, "Sqrt[Pi/a] Exp[-b^2/(4 a)]/2", assum="a > 0 && Element[b, Reals]",
             samples=[{"a": "2", "b": "3"}, {"a": "1/3", "b": "-1"}], d="medium", src="GR 3.896.4"))
R.append(rec("Exp[-x^2/2] Cos[x]", L, "Sqrt[2 Pi] Exp[-1/2]", d="easy"))
R.append(rec("Exp[-x^2] Sin[x]^2", L, "Sqrt[Pi] (1 - 1/E)/2", d="medium"))
R.append(rec("Exp[-x^2] Cos[x]^2", H, "Sqrt[Pi] (1 + 1/E)/4", d="medium"))
R.append(rec("Exp[-x^2] Sin[x] Sin[2 x]", L, "Sqrt[Pi] (Exp[-1/4] - Exp[-9/4])/2", d="hard",
             src="product to sum, GR 3.896.4"))
R.append(rec("Cos[2 x] Sech[x]", L, "Pi Sech[Pi]", d="medium", src="GR 3.981.3"))
R.append(rec("Cos[x] Sech[x]^2", L, "Pi/Sinh[Pi/2]", d="hard", src="GR 3.982.1: Pi a/Sinh[Pi a/2]"))
R.append(rec("x Sin[x]/Cosh[x]", L, "(Pi^2/2) Tanh[Pi/2] Sech[Pi/2]", d="hard",
             src="derived: d/da of Pi Sech[Pi a/2]"))

# ------------------------------------------------------------ divergent
R.append(rec("x Cos[x]", H, DIVERGENT, d="easy"))
R.append(rec("Sin[x]/x^2", H, DIVERGENT, d="easy", src="1/x at the origin"))
R.append(rec("(1 - Cos[x])/x", H, DIVERGENT, d="medium", src="logarithmic growth at infinity"))
R.append(rec("Sin[x] Log[x]", H, DIVERGENT, d="medium", src="Abel-summable to -EulerGamma, not convergent"))
R.append(rec("x Cos[x^2]", H, DIVERGENT, d="medium", src="u = x^2 gives (1/2) int Cos u"))
R.append(rec("Sin[x]^2/x^3", H, DIVERGENT, d="medium", src="1/x at the origin"))

RECORDS = R
