"""Inverse trigonometric and inverse hyperbolic integrands, Frullani integrals,
hyperbolic integrands (Bose/Fermi-type and Fourier transforms of Sech/Csch),
dilogarithm values at the golden ratio, the Ahmed and Coxeter integrals.

Substitutions used in the derivations: x = Tan[t] (ArcTan), x = Sin[t]
(ArcSin), x = Sec[t], x = Cosh[t]; int_0^(Pi/2) t/Sin[t] dt = 2 Catalan;
Frullani: int_0^oo (f(a x) - f(b x))/x dx = (f(0) - f(oo)) Log[b/a].
"""
from spec import DIVERGENT, rec, without

FAMILY = "invtrig"
PREFIX = "inv"
TITLE = "inverse trigonometric, inverse hyperbolic and hyperbolic integrands"
ORDER = 6

R = []
U = ("x", "0", "1")
H = ("x", "0", "Infinity")
L = ("x", "-Infinity", "Infinity")

# ----------------------------------------------------------- ArcTan / ArcCot
R.append(rec("ArcTan[x]", U, "Pi/4 - Log[2]/2", d="easy"))
R.append(rec("x ArcTan[x]", U, "Pi/4 - 1/2", d="easy"))
R.append(rec("ArcTan[x]/x", U, "Catalan", d="easy", src="series: beta(2)"))
R.append(rec("ArcTan[x]^2", U, "Pi^2/16 - Catalan + Pi Log[2]/4", d="hard",
             src="by parts; int_0^1 x ArcTan[x]/(1+x^2) = Catalan/2 - Pi Log[2]/8 (x = Tan[t])"))
R.append(rec("ArcTan[x]^2/x", U, "Pi Catalan/2 - 7 Zeta[3]/8", d="hard", src="classical"))
R.append(rec("ArcTan[x]/(1 + x)", U, "Pi Log[2]/8", d="medium", src="classical: x = (1-t)/(1+t)"))
R.append(rec("ArcTan[x]/x^2", ("x", "1", "Infinity"), "Pi/4 + Log[2]/2", d="medium", src="by parts"))
R.append(rec("ArcTan[x]/(1 + x^2)", H, "Pi^2/8", d="easy"))
R.append(rec("ArcTan[x]/(x (1 + x^2))", H, "Pi Log[2]/2", d="medium", src="derived: x = Tan[t] gives int_0^(Pi/2) t Cot[t]"))
R.append(rec("ArcTan[x]^2/x^2", H, "Pi Log[2]", d="hard", src="by parts: 2 int ArcTan[x]/(x (1+x^2))"))
R.append(rec("ArcTan[x]/(x Sqrt[1 + x^2])", H, "2 Catalan", d="hard", src="x = Tan[t]: int_0^(Pi/2) t/Sin[t]"))
R.append(rec("ArcTan[x]/(x Sqrt[1 - x^2])", U, "Pi/2 Log[1 + Sqrt[2]]", d="hard", src="classical (Feynman: differentiate ArcTan[a x] in a)"))
R.append(rec("ArcTan[a x]/(x Sqrt[1 - x^2])", U, "Pi/2 Log[a + Sqrt[1 + a^2]]", assum="a > 0",
             samples=[{"a": "2"}, {"a": "1/3"}], d="hard", src="differentiation in a"))
R.append(rec("ArcTan[x]/x^(3/2)", H, "Sqrt[2] Pi", d="medium",
             src="by parts: 2 int x^(-1/2)/(1+x^2) = 2 Pi/(2 Sin[Pi/4])"))
R.append(rec("ArcTan[Sqrt[x]]", U, "Pi/2 - 1", d="easy"))
R.append(rec("ArcTan[a x] ArcTan[b x]/x^2", H, "Pi/2 Log[(a + b)^(a + b)/(a^a b^b)]",
             assum="a > 0 && b > 0", samples=[{"a": "1", "b": "2"}, {"a": "1/2", "b": "3"}], d="hard",
             src="classical (differentiate in a and b)"))
R.append(rec("ArcCot[x]", U, "Pi/4 + Log[2]/2", d="easy"))
R.append(rec("ArcCot[x]", H, DIVERGENT, d="medium", src="~ 1/x at infinity"))
R.append(rec("ArcTan[x]/x", H, DIVERGENT, d="easy", src="~ Pi/(2x) at infinity"))
R.append(rec("x Cot[x]", ("x", "0", "Pi/2"), "Pi Log[2]/2", d="medium", src="by parts with Log Sin"))

# ----------------------------------------------------------- ArcSin / ArcCos
R.append(rec("ArcSin[x]", U, "Pi/2 - 1", d="easy"))
R.append(rec("ArcSin[x]/x", U, "Pi Log[2]/2", d="medium", src="x = Sin[t]: int t Cot[t]"))
R.append(rec("ArcSin[x]^2", U, "Pi^2/4 - 2", d="easy"))
R.append(rec("ArcSin[x]^3", U, "Pi^3/8 - 3 Pi + 6", d="medium", src="x = Sin[t], by parts"))
R.append(rec("ArcCos[x]^2", U, "Pi - 2", d="easy"))
R.append(rec("ArcSin[x]/Sqrt[1 - x^2]", U, "Pi^2/8", d="easy"))
R.append(rec("x ArcSin[x]/Sqrt[1 - x^2]", U, "1", d="medium"))
R.append(rec("ArcSin[x]^2/x^2", U, "4 Catalan - Pi^2/4", d="hard", src="x = Sin[t], by parts: 2 int t/Sin[t]"))
R.append(rec("ArcSin[x]/(x Sqrt[1 - x^2])", U, "2 Catalan", d="hard", src="x = Sin[t]"))
R.append(rec("ArcCos[x]/Sqrt[1 - x^2]", ("x", "-1", "1"), "Pi^2/2", d="easy"))
R.append(rec("ArcSin[Sqrt[x]]", U, "Pi/4", d="medium"))
R.append(rec("ArcSec[x]/x^2", ("x", "1", "Infinity"), "1", d="medium", src="x = Sec[t]: int t Sin[t]"))
R.append(rec("ArcSin[x]/x^2", U, DIVERGENT, d="easy", src="~ 1/x at 0"))
R.append(rec("ArcCos[x] x^n", U, "Sqrt[Pi] Gamma[(n + 2)/2]/((n + 1)^2 Gamma[(n + 1)/2])",
             assum="n > -1", samples=[{"n": "1"}, {"n": "1/2"}, {"n": "4"}], d="hard",
             src="by parts: (1/(n+1)) int x^(n+1)/Sqrt[1-x^2]"))

# ----------------------------------------------------- inverse hyperbolic
R.append(rec("ArcTanh[x]", U, "Log[2]", d="easy"))
R.append(rec("ArcTanh[x]/x", U, "Pi^2/8", d="medium", src="series: sum 1/(2k+1)^2"))
R.append(rec("ArcTanh[x]^2", U, "Pi^2/12", d="hard", src="classical"))
R.append(rec("ArcSinh[x]", U, "Log[1 + Sqrt[2]] - Sqrt[2] + 1", d="easy"))
R.append(rec("ArcSinh[x]/Sqrt[1 + x^2]", U, "ArcSinh[1]^2/2", d="easy"))
R.append(rec("ArcSinh[x]/x^2", ("x", "1", "Infinity"), "2 ArcSinh[1]", d="medium",
             src="by parts: ArcSinh[1] + int_1^oo 1/(x Sqrt[1+x^2])"))
R.append(rec("ArcCosh[x]", ("x", "1", "2"), "2 ArcCosh[2] - Sqrt[3]", d="easy"))
R.append(rec("ArcCosh[x]/x^2", ("x", "1", "Infinity"), "Pi/2", d="medium", src="x = Cosh[t]"))
R.append(rec("ArcTanh[x]/(1 - x)", U, DIVERGENT, d="medium", src="Log/(1-x) at x = 1"))

# ------------------------------------------------------------- Frullani
FR = "Frullani: (f(0) - f(oo)) Log[b/a]"
R.append(rec("(ArcTan[3 x] - ArcTan[x])/x", H, "Pi Log[3]/2", d="medium", src=FR))
R.append(rec("(ArcTan[a x] - ArcTan[b x])/x", H, "Pi/2 Log[a/b]", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "5"}, {"a": "7", "b": "1/2"}], d="hard", src=FR))
R.append(rec("(Tanh[a x] - Tanh[b x])/x", H, "Log[a/b]", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "5"}, {"a": "3", "b": "1/2"}], d="hard", src=FR))
R.append(rec("(Sech[2 x] - Sech[x])/x", H, "-Log[2]", d="hard", src=FR))
R.append(rec("(Exp[-a x^2] - Exp[-b x^2])/x", H, "Log[b/a]/2", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "3"}, {"a": "5", "b": "1/2"}], d="medium", src="Frullani in x^2"))
R.append(rec("(1/(1 + 2 x) - 1/(1 + 3 x))/x", H, "Log[3/2]", d="easy", src=FR))
R.append(rec("(ArcTan[x] - ArcTan[x/2])/x", H, "Pi Log[2]/2", d="medium", src=FR))
R.append(rec("(ArcCot[a x] - ArcCot[b x])/x", H, "Pi/2 Log[b/a]", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "5"}, {"a": "7", "b": "1/2"}], d="hard", src=FR))

# ---------------------------------------------------------- hyperbolic
R.append(rec("1/Cosh[x]", H, "Pi/2", d="easy"))
R.append(rec("1/Cosh[x]^2", H, "1", d="easy"))
R.append(rec("Sech[x]^3", H, "Pi/4", d="medium"))
R.append(rec("x/Sinh[x]", H, "Pi^2/4", d="medium", src="2 (1 - 2^-2) Gamma[2] Zeta[2]"))
R.append(rec("x^3/Sinh[x]", H, "Pi^4/8", d="medium", src="2 (1 - 2^-4) Gamma[4] Zeta[4]"))
R.append(rec("x/Cosh[x]", H, "2 Catalan", d="medium", src="2 Gamma[2] beta(2)"))
R.append(rec("x^2/Cosh[x]", H, "Pi^3/8", d="medium", src="2 Gamma[3] beta(3)"))
R.append(rec("x^2/Sinh[x]^2", H, "Pi^2/6", d="medium"))
R.append(rec("x^2/Cosh[x]^2", H, "Pi^2/12", d="medium"))
R.append(rec("x/(Sinh[x] Cosh[x])", H, "Pi^2/8", d="medium", src="2x/Sinh[2x]"))
R.append(rec("x/Sinh[x]^2", H, DIVERGENT, d="medium", src="~ 1/x at 0"))
R.append(rec("1/Sinh[x]", U, DIVERGENT, d="easy"))
R.append(rec("1 - Tanh[x]", H, "Log[2]", d="easy"))
R.append(rec("Log[Tanh[x]]", H, "-Pi^2/8", d="hard", src="series of Log[(1-q)/(1+q)], q = E^(-2x)"))
R.append(rec("Log[Cosh[x]] - x + Log[2]", H, "Pi^2/24", d="hard", src="= Log[1 + E^(-2x)]"))
R.append(rec("x^(s - 1)/Sinh[x]", H, "2 (1 - 2^(-s)) Gamma[s] Zeta[s]", assum="s > 1",
             samples=[{"s": "3/2"}, {"s": "5"}], d="hard", src="geometric series in E^(-2x)"))
R.append(rec("x^(s - 1)/Cosh[x]", H, "2 Gamma[s] DirichletBeta[s]", assum="s > 0",
             samples=[{"s": "1/2"}, {"s": "3"}], d="hard", src="geometric series in E^(-2x)"))
R.append(rec("Exp[a x]/Cosh[x]", L, "Pi/Cos[Pi a/2]", assum="-1 < a < 1",
             samples=[{"a": "1/2"}, {"a": "-1/3"}], d="hard", src="Mellin: u = E^(2x)"))
R.append(rec("Exp[x/3]/Cosh[x]", L, "2 Pi/Sqrt[3]", d="medium", src="Pi Sec[Pi a/2], a = 1/3"))
R.append(rec("Sin[a x]/Sinh[b x]", H, "Pi/(2 b) Tanh[Pi a/(2 b)]", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "2"}, {"a": "3", "b": "1/2"}], d="hard", src="GR 3.981.1"))
R.append(rec("Cos[a x]/Cosh[b x]", H, "Pi/(2 b) Sech[Pi a/(2 b)]", assum="Element[a, Reals] && b > 0",
             samples=[{"a": "1", "b": "2"}, {"a": "-3", "b": "1/2"}], d="hard", src="GR 3.981.3"))
R.append(rec("Sin[x]/Sinh[x]", H, "Pi/2 Tanh[Pi/2]", d="medium", src="GR 3.981.1"))
R.append(rec("Cos[x]/Cosh[x]", H, "Pi/2 Sech[Pi/2]", d="medium", src="GR 3.981.3"))
R.append(rec("Sinh[a x]/Sinh[b x]", H, "Pi/(2 b) Tan[Pi a/(2 b)]", assum="b > 0 && -b < a < b",
             samples=[{"a": "1", "b": "2"}, {"a": "-1/3", "b": "1/2"}], d="hard", src="GR 3.511.2"))
R.append(rec("Cosh[a x]/Cosh[b x]", H, "Pi/(2 b) Sec[Pi a/(2 b)]", assum="b > 0 && -b < a < b",
             samples=[{"a": "1", "b": "2"}, {"a": "-1/3", "b": "1/2"}], d="hard", src="GR 3.511.4"))
R.append(rec("1/(Cosh[x] + Cos[a])", H, "a/Sin[a]", assum="0 < a < Pi",
             samples=[{"a": "1"}, {"a": "5/2"}], d="hard", src="GR 3.513.2"))
R.append(rec("1/(Cosh[x] + 2)", H, "ArcCosh[2]/Sqrt[3]", d="medium",
             src="int_0^oo dx/(Cosh[x] + c) = Log[c + Sqrt[c^2-1]]/Sqrt[c^2-1], c > 1"))

# ------------------------------------------------ dilogarithm values
R.append(rec("Log[1 - x]/x", ("x", "0", "(Sqrt[5] - 1)/2"), "Log[GoldenRatio]^2 - Pi^2/10", d="hard",
             src="-PolyLog[2, 1/GoldenRatio] (Landen)"))
R.append(rec("Log[1 - x]/x", ("x", "0", "(3 - Sqrt[5])/2"), "Log[GoldenRatio]^2 - Pi^2/15", d="hard",
             src="-PolyLog[2, 1/GoldenRatio^2]"))
R.append(rec("Log[x]/(x + GoldenRatio)", U, "Log[GoldenRatio]^2/2 - Pi^2/15", d="hard",
             src="int_0^1 Log[x]/(x+c) = PolyLog[2, -1/c]; PolyLog[2, -1/GoldenRatio]"))
R.append(rec("Log[1 + x]/x", ("x", "0", "GoldenRatio - 1"), "Pi^2/15 - Log[GoldenRatio]^2/2",
             d="hard", src="-PolyLog[2, -1/GoldenRatio]"))

# ------------------------------------------------ Ahmed and Coxeter
R.append(rec("ArcTan[Sqrt[x^2 + 2]]/((x^2 + 1) Sqrt[x^2 + 2])", U, "5 Pi^2/96", d="hard", src="Ahmed (2002)"))
R.append(rec("ArcCos[Cos[x]/(1 + 2 Cos[x])]", ("x", "0", "Pi/2"), "5 Pi^2/24", d="hard", src="Coxeter"))

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    "ArcTan[x]/(x Sqrt[1 - x^2])",
    "x Cot[x]",
    "(ArcTan[3 x] - ArcTan[x])/x",
    "ArcTan[Sqrt[x^2 + 2]]/((x^2 + 1) Sqrt[x^2 + 2])",
    "ArcCos[Cos[x]/(1 + 2 Cos[x])]",
})
