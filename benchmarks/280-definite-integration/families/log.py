"""Logarithmic integrands: x^m Log^n x, Log^n x over 1 -+ x, 1 -+ x^2, 1 + x^2
(zeta, eta, Catalan and Dirichlet-beta values), Log(1 +- x)/x and products of
logs (zeta values), Log over rational functions on [0, oo) with parameters,
Log Sin / Log Cos / Log Tan, polylogarithm-valued integrals, Log Log, and a few
divergent ones.

Series derivations: Log^n(x) x^k integrates over [0, 1] to (-1)^n n!/(k+1)^(n+1),
so a geometric or log-series expansion of the rest of the integrand sums to a
zeta-type value.  Mellin derivations: int_0^oo x^(s-1) R(x) is known in closed
form; d/ds at the point gives the Log weight.
"""
from spec import DIVERGENT, rec

FAMILY = "log"
PREFIX = "log"
TITLE = "logarithmic integrands"
ORDER = 5

R = []
U = ("x", "0", "1")
H = ("x", "0", "Infinity")

# --------------------------------------------- x^m Log^n x on [0, 1]
MN = "derived: (-1)^n n!/(m+1)^(n+1)"
R.append(rec("Log[x]^2", U, "2", d="easy", src=MN))
R.append(rec("Log[x]^3", U, "-6", d="easy", src=MN))
R.append(rec("Log[x]^5", U, "-120", d="easy", src=MN))
R.append(rec("x Log[x]", U, "-1/4", d="easy", src=MN))
R.append(rec("x^2 Log[x]^2", U, "2/27", d="easy", src=MN))
R.append(rec("x^3 Log[x]^3", U, "-3/128", d="easy", src=MN))
R.append(rec("Sqrt[x] Log[x]", U, "-4/9", d="easy", src=MN))
R.append(rec("Log[x]^2/Sqrt[x]", U, "16", d="medium", src=MN))
R.append(rec("Log[x]/x^(1/3)", U, "-9/4", d="medium", src=MN))
R.append(rec("x^a Log[x]", U, "-1/(a + 1)^2", assum="a > -1", samples=[{"a": "1/2"}, {"a": "-2/3"}, {"a": "3"}],
             d="medium", src=MN))
R.append(rec("x^a Log[x]^n", U, "(-1)^n n!/(a + 1)^(n + 1)", assum="a > -1 && Element[n, Integers] && n >= 0",
             samples=[{"a": "1/2", "n": "3"}, {"a": "2", "n": "2"}], d="hard", src=MN))

# ------------------------------- Log^n x/(1 -+ x), 1 - x^2, 1 + x^2: zeta values
R.append(rec("Log[x]/(1 - x)", U, "-Pi^2/6", d="easy", src="series: -Zeta[2]"))
R.append(rec("Log[x]^2/(1 - x)", U, "2 Zeta[3]", d="medium", src="series: 2 Zeta[3]"))
R.append(rec("Log[x]^3/(1 - x)", U, "-Pi^4/15", d="medium", src="series: -6 Zeta[4]"))
R.append(rec("Log[x]^4/(1 - x)", U, "24 Zeta[5]", d="medium", src="series: 24 Zeta[5]"))
R.append(rec("Log[x]/(1 + x)", U, "-Pi^2/12", d="easy", src="series: -eta(2)"))
R.append(rec("Log[x]^2/(1 + x)", U, "3 Zeta[3]/2", d="medium", src="series: 2 eta(3)"))
R.append(rec("Log[x]^3/(1 + x)", U, "-7 Pi^4/120", d="medium", src="series: -6 eta(4)"))
R.append(rec("Log[x]/(1 - x^2)", U, "-Pi^2/8", d="easy", src="series over odd k"))
R.append(rec("Log[x]^2/(1 - x^2)", U, "7 Zeta[3]/4", d="medium", src="series: 2 (7/8) Zeta[3]"))
R.append(rec("Log[x]/(1 + x^2)", U, "-Catalan", d="medium", src="series: -beta(2)"))
R.append(rec("Log[x]^2/(1 + x^2)", U, "Pi^3/16", d="medium", src="series: 2 beta(3)"))
R.append(rec("Log[x]^3/(1 + x^2)", U, "-6 DirichletBeta[4]", d="hard", src="series: -6 beta(4)"))
R.append(rec("Log[x]^2/(1 - x)^2", U, "Pi^2/3", d="medium", src="series: sum (k+1) 2/(k+1)^3 = 2 Zeta[2]"))
R.append(rec("Log[x]/(1 + x)^2", U, "-Log[2]", d="easy",
             src="derived: antiderivative x Log[x]/(1+x) - Log[1+x]"))
R.append(rec("x Log[x]/(1 + x^2)", U, "-Pi^2/48", d="medium", src="derived: u = x^2 gives (1/4) int Log[u]/(1+u)"))
R.append(rec("Log[x]^2/(1 + x + x^2)", U, "8 Pi^3/(81 Sqrt[3])", d="hard",
             src="derived: (1-x)/(1-x^3) series gives 2 L(3, chi_-3) = 8 Pi^3/(81 Sqrt[3])"))
R.append(rec("Log[x]/(1 + x + x^2)", U, "-(Zeta[2, 1/3] - Zeta[2, 2/3])/9", d="hard",
             src="derived: (1-x)/(1-x^3) series gives -L(2, chi_-3)"))
R.append(rec("Log[x]/(1 + x^4)", U, "-(Zeta[2, 1/8] - Zeta[2, 5/8])/64", d="hard",
             src="derived: series sum (-1)^k x^(4k) gives -sum (-1)^k/(4k+1)^2"))
R.append(rec("1/Log[x] + 1/(1 - x)", U, "EulerGamma", d="hard", src="classical (Euler)"))

# ------------------------------------------------------- [0, oo) Mellin types
R.append(rec("Log[x]/(1 + x^2)", H, "0", d="easy", src="x -> 1/x antisymmetry"))
R.append(rec("Log[x]^2/(1 + x^2)", H, "Pi^3/8", d="medium", src="twice the [0,1] value"))
R.append(rec("Log[x]^4/(1 + x^2)", H, "5 Pi^5/32", d="hard", src="48 beta(5), beta(5) = 5 Pi^5/1536"))
R.append(rec("Log[x]/(1 + x)^2", H, "0", d="easy", src="x -> 1/x antisymmetry"))
R.append(rec("Log[x]^2/(1 + x)^2", H, "Pi^2/3", d="medium", src="Mellin: d^2/ds^2 Pi (1-s)/Sin[Pi s] at s = 1"))
R.append(rec("Log[x]/(1 + x)^3", H, "-1/2", d="medium",
             src="Mellin: d/ds Gamma[s] Gamma[3-s]/2 at s=1 = (1/2)(psi(1) - psi(2)) = -1/2"))
R.append(rec("Log[x]/(1 + x^2)^2", H, "-Pi/4", d="medium", src="Mellin: d/ds B(s/2, 2 - s/2)/2 at s = 1"))
R.append(rec("Log[x]/(x^2 - 1)", H, "Pi^2/4", pts=["1"], d="medium", src="classical (removable point x = 1)"))
R.append(rec("Log[x]/(1 + x^3)", H, "-2 Pi^2/27", d="hard",
             src="Mellin: -Pi^2 Cos[Pi/n]/(n^2 Sin[Pi/n]^2), n = 3"))
R.append(rec("Log[x]/(1 + x^4)", H, "-Sqrt[2] Pi^2/16", d="hard",
             src="Mellin: -Pi^2 Cos[Pi/n]/(n^2 Sin[Pi/n]^2), n = 4"))
R.append(rec("Log[x]/(1 + x + x^2)", H, "0", d="medium", src="x -> 1/x antisymmetry"))
R.append(rec("Log[x]/(Sqrt[x] (1 + x))", H, "0", d="medium", src="Mellin: d/ds Pi Csc[Pi s] at s = 1/2"))
R.append(rec("Log[x]^2/(Sqrt[x] (1 + x))", H, "Pi^3", d="hard", src="Mellin: d^2/ds^2 Pi Csc[Pi s] at s = 1/2"))
R.append(rec("Log[1 + x]/x^(3/2)", H, "2 Pi", d="medium", src="by parts: 2 int x^(-1/2)/(1+x)"))
R.append(rec("Log[1 + x^2]/x^2", H, "Pi", d="easy", src="by parts: 2 int 1/(1+x^2)"))
R.append(rec("Log[1 + x^4]/x^2", H, "Sqrt[2] Pi", d="medium", src="by parts: 4 int x^2/(1+x^4)"))
R.append(rec("Log[1 + x]/(1 + x^2)", H, "Pi Log[2]/4 + Catalan", d="hard",
             src="derived: [0,1] part Pi Log[2]/8, [1,oo) part by x -> 1/x: Pi Log[2]/8 + Catalan"))
R.append(rec("Log[x]/(x^2 + a^2)", H, "Pi Log[a]/(2 a)", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}],
             d="medium", src="GR 4.231.8"))
R.append(rec("Log[x]^2/(x^2 + a^2)", H, "Pi (Log[a]^2 + Pi^2/4)/(2 a)", assum="a > 0",
             samples=[{"a": "2"}, {"a": "1/3"}], d="hard", src="derived: x = a u"))
R.append(rec("Log[x]/((x + a) (x + b))", H, "(Log[a]^2 - Log[b]^2)/(2 (a - b))", assum="a > 0 && b > 0 && a != b",
             samples=[{"a": "1", "b": "2"}, {"a": "3", "b": "1/2"}], d="hard", src="GR 4.232.3"))
R.append(rec("Log[x]/(x + a)^2", H, "Log[a]/a", assum="a > 0", samples=[{"a": "2"}, {"a": "1/5"}],
             d="medium", src="GR 4.231.6"))
R.append(rec("Log[a^2 + x^2]/(b^2 + x^2)", H, "Pi Log[a + b]/b", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "2"}, {"a": "3", "b": "1/2"}], d="hard", src="classical (Feynman in a; residue at I b)"))
R.append(rec("Log[x] x^(a - 1)/(1 + x)", H, "-Pi^2 Cos[Pi a]/Sin[Pi a]^2", assum="0 < a < 1",
             samples=[{"a": "1/3"}, {"a": "3/4"}], d="hard", src="Mellin: d/da Pi Csc[Pi a]"))
R.append(rec("Log[1 + x] x^(-a - 1)", H, "Pi/(a Sin[Pi a])", assum="0 < a < 1",
             samples=[{"a": "1/2"}, {"a": "1/3"}], d="hard", src="by parts: (1/a) int x^(-a)/(1+x)"))

# ------------------------------- Log(1 +- x)/x and products: zeta values
R.append(rec("Log[1 + x]/x", U, "Pi^2/12", d="easy", src="series: eta(2)"))
R.append(rec("Log[1 - x]/x", U, "-Pi^2/6", d="easy", src="series: -Zeta[2]"))
R.append(rec("Log[1 + x]^2/x", U, "Zeta[3]/4", d="hard", src="classical"))
R.append(rec("Log[1 - x]^2/x", U, "2 Zeta[3]", d="medium", src="u = 1 - x: int Log[u]^2/(1-u)"))
R.append(rec("Log[1 - x]^3/x", U, "-Pi^4/15", d="medium", src="u = 1 - x: -6 Zeta[4]"))
R.append(rec("Log[x] Log[1 - x]/x", U, "Zeta[3]", d="medium", src="series: sum 1/k^3"))
R.append(rec("Log[x]^2 Log[1 - x]/x", U, "-Pi^4/45", d="medium", src="series: -2 Zeta[4]"))
R.append(rec("Log[x] Log[1 + x]/x", U, "-3 Zeta[3]/4", d="medium", src="series: -eta(3)"))
R.append(rec("Log[x]^2 Log[1 + x]/x", U, "7 Pi^4/360", d="hard", src="series: 2 eta(4)"))
R.append(rec("Log[x] Log[1 - x]^2/x", U, "-Pi^4/180", d="hard", src="classical: -Zeta[4]/2"))
R.append(rec("Log[x] Log[1 - x]", U, "2 - Pi^2/6", d="medium", src="series"))
R.append(rec("Log[x] Log[1 + x]", U, "2 - 2 Log[2] - Pi^2/12", d="medium", src="series"))
R.append(rec("Log[1 - x] Log[1 + x]", U, "2 - Pi^2/6 + Log[2]^2 - 2 Log[2]", d="hard", src="classical"))
R.append(rec("Log[1 + x]^2", U, "2 Log[2]^2 - 4 Log[2] + 2", d="easy"))
R.append(rec("Log[(1 + x)/(1 - x)]/x", U, "Pi^2/4", d="medium", src="series: 2 sum 1/(2k+1)^2"))
R.append(rec("Log[1 - x]/(1 + x)", U, "Log[2]^2/2 - Pi^2/12", d="hard", src="classical"))
R.append(rec("Log[1 + x^2]/x", U, "Pi^2/24", d="easy", src="u = x^2: (1/2) eta(2)"))
R.append(rec("Log[1 + x^2]/x^2", U, "Pi/2 - Log[2]", d="medium", src="by parts"))
R.append(rec("Log[1 - x + x^2]/x", U, "-Pi^2/18", d="hard",
             src="Log[1+x^3] - Log[1+x]: (1/3) eta(2) - eta(2)"))
R.append(rec("Log[1 + x + x^2]/x", U, "Pi^2/9", d="hard", src="Log[1-x^3] - Log[1-x]"))
R.append(rec("Log[1 + x]/x", ("x", "0", "Infinity"), DIVERGENT, d="easy"))
R.append(rec("Log[x]/Sqrt[x (1 - x)]", U, "-2 Pi Log[2]", d="medium", src="x = Sin[t]^2: 4 int Log Sin"))
R.append(rec("Log[x]/Sqrt[1 - x^2]", U, "-Pi Log[2]/2", d="medium", src="x = Sin[t]"))

# ---------------------------------------- polylogarithm-valued integrals
R.append(rec("Log[1 - x]/x", ("x", "0", "1/2"), "Log[2]^2/2 - Pi^2/12", d="medium",
             src="-PolyLog[2, 1/2] = -(Pi^2/12 - Log[2]^2/2)"))
R.append(rec("Log[1 - x]/x", ("x", "0", "1/3"), "-PolyLog[2, 1/3]", d="medium", src="definition of PolyLog[2]"))
R.append(rec("Log[1 - x]/x", ("x", "0", "a"), "-PolyLog[2, a]", assum="0 < a < 1",
             samples=[{"a": "1/4"}, {"a": "9/10"}], d="medium", src="definition of PolyLog[2]"))
R.append(rec("Log[1 + x/2]/x", U, "-PolyLog[2, -1/2]", d="medium", src="series: -Li2(-1/2)"))
R.append(rec("Log[1 + a x]/x", U, "-PolyLog[2, -a]", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}],
             d="hard", src="series/analytic continuation: -Li2(-a)"))
R.append(rec("Log[x]/(x - 2)", U, "Pi^2/12 - Log[2]^2/2", d="hard",
             src="int_0^1 Log[x]/(x+c) = PolyLog[2, -1/c], c = -2: Li2(1/2)"))
R.append(rec("Log[x]/(x + 3)", U, "PolyLog[2, -1/3]", d="hard", src="int_0^1 Log[x]/(x+c) = PolyLog[2, -1/c]"))
R.append(rec("Log[x]/(x + c)", U, "PolyLog[2, -1/c]", assum="c > 0", samples=[{"c": "2"}, {"c": "1/2"}],
             d="hard", src="series, continued in c"))
R.append(rec("PolyLog[2, x]/x", U, "Zeta[3]", d="easy", src="series"))
R.append(rec("PolyLog[2, x]", U, "Pi^2/6 - 1", d="medium", src="series: sum 1/(k^2 (k+1))"))
R.append(rec("PolyLog[3, x]/x", U, "Pi^4/90", d="medium", src="series: Zeta[4]"))
R.append(rec("PolyLog[2, -x]/x", U, "-3 Zeta[3]/4", d="medium", src="series: -eta(3)"))
R.append(rec("PolyLog[2, x]/(1 - x)", U, DIVERGENT, d="medium", src="Li2(1) = Pi^2/6 at the pole"))
R.append(rec("Log[x] PolyLog[2, x]", U, "3 - Pi^2/3", d="hard",
             src="series: -sum 1/(k^2 (k+1)^2) = -(2 Zeta[2] - 3)"))

# --------------------------------------------- Log Sin, Log Cos, Log Tan
Q = ("x", "0", "Pi/2")
R.append(rec("Log[Sin[x]]", Q, "-Pi Log[2]/2", d="easy", src="Euler"))
R.append(rec("Log[Cos[x]]", Q, "-Pi Log[2]/2", d="easy", src="Euler"))
R.append(rec("Log[Tan[x]]", Q, "0", d="easy", src="King"))
R.append(rec("Log[Sin[x]]^2", Q, "Pi Log[2]^2/2 + Pi^3/24", d="hard", src="GR 4.224.7"))
R.append(rec("Log[Tan[x]]^2", Q, "Pi^3/8", d="medium", src="u = Tan[x]: int_0^oo Log[u]^2/(1+u^2)"))
R.append(rec("Log[Tan[x]]^4", Q, "5 Pi^5/32", d="hard", src="u = Tan[x]"))
R.append(rec("Log[Sin[x]] Log[Cos[x]]", Q, "Pi Log[2]^2/2 - Pi^3/48", d="hard", src="classical"))
R.append(rec("x Log[Sin[x]]", Q, "7 Zeta[3]/16 - Pi^2 Log[2]/8", d="hard", src="Fourier series of Log Sin"))
R.append(rec("Sin[x] Log[Sin[x]]", Q, "Log[2] - 1", d="medium", src="derived"))
R.append(rec("Log[Sin[x]]", ("x", "0", "Pi/4"), "-Catalan/2 - Pi Log[2]/4", d="hard", src="Clausen"))
R.append(rec("Log[Cos[x]]", ("x", "0", "Pi/4"), "Catalan/2 - Pi Log[2]/4", d="hard", src="Clausen"))
R.append(rec("Log[Tan[x]]", ("x", "0", "Pi/4"), "-Catalan", d="medium", src="u = Tan[x]: int_0^1 Log[u]/(1+u^2)"))
R.append(rec("Log[1 + Cos[x]]", ("x", "0", "Pi"), "-Pi Log[2]", d="medium", src="1 + Cos = 2 Cos[x/2]^2"))
R.append(rec("Log[2 Sin[x/2]]", ("x", "0", "Pi"), "0", d="medium", src="Clausen: -Cl2(Pi) = 0"))
R.append(rec("x Log[2 Sin[x/2]]", ("x", "0", "Pi"), "7 Zeta[3]/4", d="hard",
             src="Fourier: -sum Cos[k x]/k; int_0^Pi x Cos[k x] = ((-1)^k - 1)/k^2"))

# ------------------------------------------------------------ Log Log
R.append(rec("Log[Log[1/x]]", U, "-EulerGamma", d="medium", src="x = E^-t: Gamma'(1)"))
R.append(rec("x Log[Log[1/x]]", U, "-(EulerGamma + Log[2])/2", d="hard", src="x = E^-t: int E^(-2t) Log[t]"))
R.append(rec("Log[x] Log[Log[1/x]]", U, "EulerGamma - 1", d="hard", src="x = E^-t: -Gamma'(2)"))
R.append(rec("Log[Log[1/x]]/(1 + x^2)", U, "Pi/2 Log[Gamma[3/4] Sqrt[2 Pi]/Gamma[1/4]]", d="hard",
             src="Vardi's integral (u = Cot[theta])"))

# ----------------------------------------------------------- divergent
R.append(rec("Log[x]/x", U, DIVERGENT, d="easy"))
R.append(rec("Log[x]^2/x", U, DIVERGENT, d="easy"))
R.append(rec("Log[x]/(1 - x)^2", U, DIVERGENT, d="medium", src="~ -1/(1-x) at x = 1"))
R.append(rec("Log[1 + x]/x^2", U, DIVERGENT, d="medium", src="~ 1/x at 0"))
R.append(rec("Log[x]", H, DIVERGENT, d="easy"))
R.append(rec("1/(x Log[x])", ("x", "2", "Infinity"), DIVERGENT, d="medium", src="Log Log grows"))
R.append(rec("Log[x]/(x - 1)", H, DIVERGENT, d="medium", src="~ Log[x]/x at infinity"))

RECORDS = R
