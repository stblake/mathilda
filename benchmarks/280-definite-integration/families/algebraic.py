"""Algebraic integrands: Euler Beta integrals, radicals of quadratics, square roots
of cubics and quartics (complete elliptic integrals, Gamma(1/4)-type constants),
Ramanujan/Mellin integrals and nested radicals.

Beta forms used throughout (src "Beta"):
  int_0^1 x^(a-1) (1-x)^(b-1) dx = Beta[a, b]                     (DLMF 5.12.1)
  int_0^1 x^p (1-x^q)^r dx = Beta[(p+1)/q, r+1]/q                  (u = x^q)
  int_0^oo x^(s-1) (1+x^n)^(-r) dx = Beta[s/n, r - s/n]/n          (DLMF 5.12.3, u = x^n)
Elliptic: K(m) = int_0^1 dx/Sqrt[(1-x^2)(1-m x^2)], E(m) = int_0^1 Sqrt[(1-m x^2)/(1-x^2)] dx
(DLMF 19.2.8, parameter m = k^2, the convention of EllipticK[m]).
"""
from spec import DIVERGENT, rec, without

FAMILY = "algebraic"
PREFIX = "alg"
TITLE = "algebraic integrands: Beta, elliptic, Ramanujan/Mellin"
ORDER = 7

R = []
U = ("x", "0", "1")
HALF = ("x", "0", "Infinity")
INF = ("x", "-Infinity", "Infinity")

# ------------------------------------------------------------------ Beta on [0,1]
R.append(rec("Sqrt[x - x^2]", U, "Pi/8", d="easy", src="Beta[3/2, 3/2]"))
R.append(rec("x^(1/3) (1 - x)^(2/3)", U, "2 Pi/(9 Sqrt[3])", d="medium",
             src="Beta[4/3, 5/3] = (2/9) Gamma[1/3] Gamma[2/3]/2"))
R.append(rec("x^3 (1 - x)^(5/2)", U, "32/3003", d="easy", src="Beta[4, 7/2]"))
R.append(rec("x^(1/4) (1 - x)^(3/4)", U, "3 Sqrt[2] Pi/32", d="medium", src="Beta[5/4, 7/4]"))
R.append(rec("x^(a - 1) (1 - x)^(b - 1)", U, "Beta[a, b]", assum="a > 0 && b > 0",
             samples=[{"a": "1/2", "b": "3/2"}, {"a": "7/3", "b": "2/5"}, {"a": "4", "b": "5"}],
             d="medium", src="DLMF 5.12.1"))
R.append(rec("x^a (1 - x)^a", U, "Gamma[a + 1]^2/Gamma[2 a + 2]", assum="a > -1",
             samples=[{"a": "-1/2"}, {"a": "3/4"}, {"a": "3"}], d="medium", src="Beta[a+1, a+1]"))
R.append(rec("x^(3/2)/Sqrt[1 - x]", U, "3 Pi/8", d="easy", src="Beta[5/2, 1/2]"))
R.append(rec("x^3/Sqrt[1 - x]", U, "32/35", d="easy", src="Beta[4, 1/2]"))
R.append(rec("Sqrt[x]/Sqrt[1 - x]", U, "Pi/2", d="easy", src="Beta[3/2, 1/2]"))
R.append(rec("(1/x - 1)^(1/3)", U, "2 Pi/(3 Sqrt[3])", d="medium", src="Beta[2/3, 4/3]"))
R.append(rec("x^(a - 1)/(1 - x)^a", U, "Pi Csc[Pi a]", assum="0 < a < 1",
             samples=[{"a": "1/3"}, {"a": "3/4"}], d="medium", src="Beta[a, 1 - a], reflection formula"))
R.append(rec("x^p (1 - x)^q", U, "p! q!/(p + q + 1)!", assum="Element[p | q, Integers] && p >= 0 && q >= 0",
             samples=[{"p": "3", "q": "5"}, {"p": "7", "q": "2"}], d="hard", src="Beta[p+1, q+1] at integers"))

# --------------------------------------------- x^p (1 - x^q)^r on [0,1]
R.append(rec("1/Sqrt[1 - x^4]", U, "Gamma[1/4]^2/(4 Sqrt[2 Pi])", d="medium",
             src="Beta[1/4, 1/2]/4 (lemniscate constant)"))
R.append(rec("x^2/Sqrt[1 - x^4]", U, "Sqrt[Pi] Gamma[3/4]/(4 Gamma[5/4])", d="medium", src="Beta[3/4, 1/2]/4"))
R.append(rec("1/Sqrt[1 - x^3]", U, "Sqrt[Pi] Gamma[1/3]/(3 Gamma[5/6])", d="medium", src="Beta[1/3, 1/2]/3"))
R.append(rec("x/Sqrt[1 - x^3]", U, "Sqrt[Pi] Gamma[2/3]/(3 Gamma[7/6])", d="medium", src="Beta[2/3, 1/2]/3"))
R.append(rec("1/Sqrt[1 - x^6]", U, "Sqrt[Pi] Gamma[1/6]/(6 Gamma[2/3])", d="hard", src="Beta[1/6, 1/2]/6"))
R.append(rec("x^3/Sqrt[1 - x^2]", U, "2/3", d="easy", src="Beta[2, 1/2]/2"))
R.append(rec("1/(1 - x^3)^(1/3)", U, "2 Pi/(3 Sqrt[3])", d="medium", src="Beta[1/3, 2/3]/3"))
R.append(rec("1/(1 - x^n)^(1/n)", U, "Pi/n Csc[Pi/n]", assum="n > 1",
             samples=[{"n": "2"}, {"n": "5"}, {"n": "7/2"}], d="hard", src="Beta[1/n, 1 - 1/n]/n"))
R.append(rec("Sqrt[1 - x^4]", U, "Gamma[1/4]^2/(6 Sqrt[2 Pi])", d="medium", src="Beta[1/4, 3/2]/4"))
R.append(rec("Sqrt[x]/Sqrt[1 - x^4]", U, "Sqrt[Pi] Gamma[3/8]/(4 Gamma[7/8])", d="hard", src="Beta[3/8, 1/2]/4"))
R.append(rec("x^p/Sqrt[1 - x^2]", U, "Sqrt[Pi] Gamma[(p + 1)/2]/(2 Gamma[p/2 + 1])", assum="p > -1",
             samples=[{"p": "1/2"}, {"p": "4"}, {"p": "-1/3"}], d="hard", src="Beta[(p+1)/2, 1/2]/2"))

# ------------------------------------------ x^(s-1) (1 + x^n)^(-r) on [0, oo)
R.append(rec("Sqrt[x]/(1 + x)^2", HALF, "Pi/2", d="easy", src="Beta[3/2, 1/2]"))
R.append(rec("x^(1/3)/(1 + x)^2", HALF, "2 Pi/(3 Sqrt[3])", d="medium", src="Beta[4/3, 2/3]"))
R.append(rec("x^2/(1 + x)^(9/2)", HALF, "16/105", d="medium", src="Beta[3, 3/2]"))
R.append(rec("Sqrt[x]/(1 + x)^3", HALF, "Pi/8", d="easy", src="Beta[3/2, 3/2]"))
R.append(rec("x^(s - 1)/(1 + x)^a", HALF, "Beta[s, a - s]", assum="0 < s < a",
             samples=[{"s": "1/2", "a": "2"}, {"s": "5/3", "a": "4"}, {"s": "1/4", "a": "1/2"}],
             d="hard", src="DLMF 5.12.3"))
R.append(rec("x^(s - 1)/(1 + x)", HALF, "Pi Csc[Pi s]", assum="0 < s < 1",
             samples=[{"s": "1/3"}, {"s": "4/5"}], d="medium", src="DLMF 5.12.3 + reflection"))
R.append(rec("1/(Sqrt[x] (1 + x^2))", HALF, "Pi/Sqrt[2]", d="medium", src="Beta[1/4, 3/4]/2"))
R.append(rec("x^(-1/3)/(1 + x^2)", HALF, "Pi/Sqrt[3]", d="medium", src="(Pi/2) Csc[Pi/3]"))
R.append(rec("Sqrt[x]/(1 + x^3)", HALF, "Pi/3", d="medium", src="(Pi/3) Csc[Pi/2]"))
R.append(rec("x^(1/4)/(1 + x^2)", HALF, "Pi/2 Csc[5 Pi/8]", d="hard", src="(Pi/2) Csc[Pi s/2], s = 5/4"))
R.append(rec("x^(s - 1)/(1 + x^n)", HALF, "Pi/n Csc[Pi s/n]", assum="0 < s < n",
             samples=[{"s": "1/2", "n": "3"}, {"s": "5/2", "n": "4"}, {"s": "1", "n": "5/2"}],
             d="hard", src="GR 3.241.2"))
R.append(rec("Sqrt[x]/(1 + x^2)^2", HALF, "Sqrt[2] Pi/8", d="medium", src="Beta[3/4, 5/4]/2"))
R.append(rec("1/(1 + x^3)^(2/3)", HALF, "Gamma[1/3]^2/(3 Gamma[2/3])", d="hard", src="Beta[1/3, 1/3]/3"))
R.append(rec("1/Sqrt[1 + x^3]", HALF, "Gamma[1/3] Gamma[1/6]/(3 Sqrt[Pi])", d="hard", src="Beta[1/3, 1/6]/3"))
R.append(rec("1/Sqrt[1 + x^4]", HALF, "Gamma[1/4]^2/(4 Sqrt[Pi])", d="hard", src="Beta[1/4, 1/4]/4"))
R.append(rec("1/(Sqrt[x] (x + 1) (x + 4))", HALF, "Pi/6", d="medium",
             src="u = Sqrt[x]: 2 int du/((u^2+1)(u^2+4)) = Pi/(Sqrt[a] Sqrt[b] (Sqrt[a]+Sqrt[b]))"))
R.append(rec("1/(Sqrt[x] (x + a) (x + b))", HALF, "Pi/(Sqrt[a] Sqrt[b] (Sqrt[a] + Sqrt[b]))",
             assum="a > 0 && b > 0", samples=[{"a": "1", "b": "9"}, {"a": "2", "b": "1/3"}], d="hard",
             src="u = Sqrt[x], partial fractions"))

# ------------------------------------------------------ radicals of quadratics
R.append(rec("1/Sqrt[(x - 1) (4 - x)]", ("x", "1", "4"), "Pi", d="easy", src="classical"))
R.append(rec("1/Sqrt[(x - a) (b - x)]", ("x", "a", "b"), "Pi", assum="a < b",
             samples=[{"a": "-2", "b": "3"}, {"a": "1/2", "b": "7/3"}], d="medium", src="classical"))
R.append(rec("Sqrt[(x - 1) (3 - x)]", ("x", "1", "3"), "Pi/2", d="easy", src="half disk of radius 1"))
R.append(rec("x/Sqrt[(x - 1) (3 - x)]", ("x", "1", "3"), "2 Pi", d="medium", src="symmetry about x = 2"))
R.append(rec("Sqrt[4 - x^2]", ("x", "0", "2"), "Pi", d="easy", src="quarter disk"))
R.append(rec("x^2 Sqrt[1 - x^2]", U, "Pi/16", d="easy", src="Beta[3/2, 3/2]/2"))
R.append(rec("x^2 Sqrt[2 x - x^2]", ("x", "0", "2"), "5 Pi/8", d="medium",
             src="x = 1 + u: int (1+u)^2 Sqrt[1-u^2] over [-1,1] = Pi/2 + Pi/8"))
R.append(rec("Sqrt[a^2 - x^2]", ("x", "-a", "a"), "Pi a^2/2", assum="a > 0",
             samples=[{"a": "1"}, {"a": "5/3"}], d="medium", src="half disk"))
R.append(rec("1/(x^2 + 1)^(3/2)", INF, "2", d="easy", src="x = Tan[t]"))
R.append(rec("1/(x^2 + a^2)^(3/2)", INF, "2/a^2", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}], d="medium",
             src="x = a Tan[t]"))
R.append(rec("1/((x^2 + 1) Sqrt[x^2 + 2])", INF, "Pi/2", d="hard",
             src="antiderivative ArcTan[x/Sqrt[x^2 + 2]] (derivative checked)"))
R.append(rec("1/((1 + x^2) Sqrt[1 - x^2])", ("x", "-1", "1"), "Pi/Sqrt[2]", d="medium",
             src="x = Sin[t]: int_0^Pi dt/(1 + Sin[t]^2)"))
R.append(rec("1/(x^2 Sqrt[x^2 + 1])", ("x", "1", "Infinity"), "Sqrt[2] - 1", d="medium",
             src="antiderivative -Sqrt[x^2+1]/x"))
R.append(rec("1/((1 + x) Sqrt[x (1 - x)])", U, "Pi/Sqrt[2]", d="medium",
             src="GR 3.121: int_0^1 dx/((x+a) Sqrt[x(1-x)]) = Pi/Sqrt[a(a+1)]"))
R.append(rec("1/((x + a) Sqrt[x (1 - x)])", U, "Pi/Sqrt[a (a + 1)]", assum="a > 0",
             samples=[{"a": "1/2"}, {"a": "3"}], d="hard", src="GR 3.121"))
R.append(rec("1/((a - x) Sqrt[1 - x^2])", ("x", "-1", "1"), "Pi/Sqrt[a^2 - 1]", assum="a > 1",
             samples=[{"a": "2"}, {"a": "5/4"}], d="hard", src="x = Cos[t], GR 3.613.2"))
R.append(rec("Sqrt[(1 + x)/(1 - x)]", ("x", "-1", "1"), "Pi", d="medium", src="x = Cos[2t]"))
R.append(rec("(Sqrt[x^2 + 1] - x)^2", HALF, "2/3", d="medium",
             src="x = Sinh[t]: int E^(-2t) Cosh[t] dt = (1 + 1/3)/2"))
R.append(rec("(Sqrt[x^2 + 1] - x)^3", HALF, "3/8", d="medium", src="x = Sinh[t]: (1/2)(1/2 + 1/4)"))
R.append(rec("x (Sqrt[x^2 + 1] - x)^3", HALF, "1/5", d="hard",
             src="x = Sinh[t]: (1/2) int Sinh[2t] E^(-3t) dt = (1/2)(2/5)"))
R.append(rec("x^(s - 1) (Sqrt[x^2 + 1] - x)^a", HALF,
             "a Gamma[s] Gamma[(a - s)/2]/(2^(s + 1) Gamma[1 + (a + s)/2])", assum="0 < s < a",
             samples=[{"s": "1", "a": "2"}, {"s": "1/2", "a": "5/2"}, {"s": "3", "a": "7"}], d="hard",
             src="Ramanujan master theorem for (Sqrt[x^2+1]-x)^a; checked against the Sinh cases"))

# ----------------------------------------------------------- nested radicals
R.append(rec("Sqrt[1 + Sqrt[x]]", U, "8 (Sqrt[2] + 1)/15", d="medium",
             src="u = Sqrt[x], w = 1 + u: 2 int_1^2 (w-1) Sqrt[w] dw"))
R.append(rec("1/(Sqrt[x^2 + 1] Sqrt[x + Sqrt[x^2 + 1]])", HALF, "2", d="hard",
             src="x = Sinh[t]: int_0^oo E^(-t/2) dt"))
R.append(rec("1/Sqrt[x + Sqrt[x]]", U, "2 Sqrt[2] - 2 ArcSinh[1]", d="hard",
             src="u = Sqrt[x]: 2 int_0^1 Sqrt[u/(1+u)] du = 2 (Sqrt[2] - ArcSinh[1])"))
R.append(rec("Sqrt[1 - Sqrt[x]]", U, "8/15", d="easy", src="u = Sqrt[x]: 2 int_0^1 u Sqrt[1-u] du = 2 Beta[2, 3/2]"))
R.append(rec("1/Sqrt[1 + Sqrt[1 + x]]", ("x", "0", "3"), "4 Sqrt[2]/3", d="hard",
             src="w = Sqrt[1+x], v = 1 + w: int_2^3 2 (v - 1)/Sqrt[v] dv = [4/3 v^(3/2) - 4 v^(1/2)]_2^3"))

# ------------------------------------------------------------------ elliptic
R.append(rec("1/Sqrt[(1 - x^2) (1 - x^2/2)]", U, "EllipticK[1/2]", d="medium", src="DLMF 19.2.8"))
R.append(rec("1/Sqrt[(1 - x^2) (1 - m x^2)]", U, "EllipticK[m]", assum="0 < m < 1",
             samples=[{"m": "1/3"}, {"m": "9/10"}], d="hard", src="DLMF 19.2.8"))
R.append(rec("Sqrt[(1 - m x^2)/(1 - x^2)]", U, "EllipticE[m]", assum="0 < m < 1",
             samples=[{"m": "1/4"}, {"m": "4/5"}], d="hard", src="DLMF 19.2.8"))
R.append(rec("Sqrt[1 - x^2/4]/Sqrt[1 - x^2]", U, "EllipticE[1/4]", d="medium", src="DLMF 19.2.8"))
R.append(rec("1/Sqrt[(1 - x^2) (1 + x^2)]", U, "EllipticK[1/2]/Sqrt[2]", d="medium",
             src="= int_0^1 dx/Sqrt[1-x^4], DLMF 19.2"))
R.append(rec("1/Sqrt[x^3 - 1]", ("x", "1", "Infinity"), "Sqrt[Pi] Gamma[1/6]/(3 Gamma[2/3])", d="hard",
             src="x = t^(-1/3): Beta[1/6, 1/2]/3"))
R.append(rec("1/Sqrt[x^4 - 1]", ("x", "1", "Infinity"), "Gamma[1/4]^2/(4 Sqrt[2 Pi])", d="hard",
             src="x = t^(-1/4): Beta[1/4, 1/2]/4"))
R.append(rec("1/Sqrt[x (1 - x) (2 - x)]", U, "Sqrt[2] EllipticK[1/2]", d="hard",
             src="x = Sin[t]^2: 2 int dt/Sqrt[2 - Sin[t]^2]"))
R.append(rec("x^2/Sqrt[(1 - x^2) (1 - m x^2)]", U, "(EllipticK[m] - EllipticE[m])/m", assum="0 < m < 1",
             samples=[{"m": "1/2"}, {"m": "1/5"}], d="hard", src="DLMF 19.2 (x = Sin[t])"))
R.append(rec("1/((1 - x^2/3) Sqrt[(1 - x^2) (1 - x^2/2)])", U, "EllipticPi[1/3, 1/2]", d="hard",
             src="DLMF 19.2.7 (characteristic n = 1/3)"))
R.append(rec("Sqrt[4 Sin[t]^2 + Cos[t]^2]", ("t", "0", "2 Pi"), "8 EllipticE[3/4]", d="hard",
             src="perimeter of the ellipse a = 2, b = 1: 4 a E(1 - b^2/a^2)"))
R.append(rec("1/Sqrt[x (1 - x^2)]", U, "Gamma[1/4]^2/(2 Sqrt[2 Pi])", d="hard",
             src="u = x^2: (1/2) Beta[1/4, 1/2]"))
R.append(rec("1/Sqrt[1 - x^2] /Sqrt[2 - x^2]", ("x", "-1", "1"), "Sqrt[2] EllipticK[1/2]", d="hard",
             src="even: 2 (1/Sqrt[2]) K(1/2)"))

# ------------------------------------------- Ramanujan's x^a family (rational in disguise)
R.append(rec("1/((1 + x^2) (1 + x^Sqrt[2]))", HALF, "Pi/4", d="hard", src="classical: x -> 1/x symmetry"))
R.append(rec("1/((1 + x^2) (1 + x^Pi))", HALF, "Pi/4", d="hard", src="classical: x -> 1/x symmetry"))
R.append(rec("1/((1 + x^2) (1 + x^a))", HALF, "Pi/4", assum="Element[a, Reals]",
             samples=[{"a": "3"}, {"a": "-7/2"}, {"a": "1/3"}], d="hard", src="classical: x -> 1/x symmetry"))
R.append(rec("Log[x]/((1 + x^2) Sqrt[x])", HALF, "-Pi^2/(2 Sqrt[2])", d="hard",
             src="d/ds of (Pi/2) Csc[Pi s/2] at s = 1/2"))

# ------------------------------------------------------------------ divergent
R.append(rec("1/Sqrt[x^2 + 2 x + 2]", INF, DIVERGENT, d="easy"))
R.append(rec("Sqrt[x^2 + 1] - x", HALF, DIVERGENT, d="medium", src="~ 1/(2x) at infinity"))
R.append(rec("1/(1 + x^4)^(1/4)", HALF, DIVERGENT, d="medium", src="~ 1/x at infinity"))
R.append(rec("1/(x Sqrt[1 - x])", U, DIVERGENT, d="easy"))
R.append(rec("1/(1 - x)^(3/2)", U, DIVERGENT, d="easy"))
R.append(rec("x^(a - 1) (1 - x)^(b - 1)", U, DIVERGENT, assum="a < 0 && b > 0", d="hard",
             src="non-integrable x^(a-1) at 0", samples=[{"a": "-1/2", "b": "2"}]))

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    "1/((1 + x^2) (1 + x^a))",
})
