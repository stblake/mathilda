"""Divergent integrals: a non-integrable endpoint or interior singularity, growth or
too slow decay at infinity, and oscillation without decay.  The correct
behaviour is Integrate::idiv, an unevaluated result or an infinite value; a
finite number is a WRONG-DIVERGENCE.  Each entry names the reason."""
from spec import DIVERGENT, rec, without

FAMILY = "divergent"
PREFIX = "div"
TITLE = "divergent integrals"
ORDER = 11

D = DIVERGENT
R = []


def dv(f, lim, why, d="medium", **kw):
    R.append(rec(f, lim, D, src="classical: " + why, d=d, **kw))


dv("1/x", ("x", "0", "1"), "1/x at 0", "easy")
dv("1/x", ("x", "1", "Infinity"), "1/x at oo", "easy")
dv("1/x", ("x", "-1", "1"), "1/x at 0 (PV = 0)", "easy")
dv("Log[x]/x", ("x", "0", "1"), "Log[x]^2/2 at 0", "easy")
dv("1/(x Log[x])", ("x", "2", "Infinity"), "Log[Log[x]] at oo")
dv("1/(x Sqrt[Log[x]])", ("x", "2", "Infinity"), "2 Sqrt[Log[x]] at oo")
dv("Sin[x]", ("x", "0", "Infinity"), "oscillation without decay")
dv("Cos[x]", ("x", "-Infinity", "Infinity"), "oscillation without decay")
dv("Cos[x]/x", ("x", "0", "1"), "1/x at 0")
dv("Sin[x]^2/x", ("x", "1", "Infinity"), "mean 1/(2x) at oo", "hard")
dv("Abs[Sin[x]]/x", ("x", "1", "Infinity"), "mean (2/Pi)/x at oo", "hard")
dv("Exp[x]", ("x", "0", "Infinity"), "growth", "easy")
dv("x^2", ("x", "0", "Infinity"), "growth", "easy")
dv("1/Sqrt[x]", ("x", "1", "Infinity"), "x^(-1/2) at oo", "easy")
dv("x^(-3/2)", ("x", "0", "1"), "x^(-3/2) at 0", "easy")
dv("Tan[x]", ("x", "0", "Pi/2"), "1/(Pi/2 - x) at Pi/2")
dv("1/Sin[x]", ("x", "0", "Pi/2"), "1/x at 0")
dv("Cot[x]", ("x", "0", "1"), "1/x at 0")
dv("1/(1 - x)", ("x", "0", "1"), "pole at 1", "easy")
dv("1/(1 - x^2)", ("x", "0", "1"), "pole at 1")
dv("Log[x]^2/x", ("x", "0", "1"), "Log^3/3 at 0")
dv("Exp[1/x]", ("x", "0", "1"), "essential growth at 0+")
dv("1/(Exp[x] - 1)", ("x", "0", "1"), "1/x at 0")
dv("1/Log[x]", ("x", "1/2", "1"), "1/(x - 1) at 1")
dv("1/Log[x]", ("x", "1/2", "2"), "1/(x - 1) at 1 inside (PV = LogIntegral[2] - LogIntegral[1/2])", "hard")
dv("Exp[-x]/x", ("x", "0", "Infinity"), "1/x at 0")
dv("BesselY[0, x]/x", ("x", "0", "1"), "Log[x]/x at 0", "hard")
dv("1/(x Sqrt[1 + x^2])", ("x", "0", "1"), "1/x at 0")
dv("Sec[x]^2", ("x", "0", "Pi"), "double pole at Pi/2 (the antiderivative Tan jumps)", "hard")
dv("1/(Cos[x] - 1)", ("x", "-1", "1"), "-2/x^2 at 0")
dv("Log[x]/(x - 1)^2", ("x", "1/2", "2"), "1/(x - 1) at 1", "hard")
dv("Coth[x]", ("x", "0", "1"), "1/x at 0")
dv("x Sin[x]", ("x", "0", "Infinity"), "growing oscillation")
dv("1/(x^4 - 1)", ("x", "0", "2"), "pole at 1")
dv("ArcTan[x]", ("x", "0", "Infinity"), "tends to Pi/2")
dv("Log[x]", ("x", "1", "Infinity"), "growth")
dv("Sin[1/x]/x^2", ("x", "0", "1"), "u = 1/x: int_1^oo Sin[u] du", "hard")
dv("1/(Sqrt[x] - 1)", ("x", "0", "4"), "pole at 1")
dv("Gamma[x]", ("x", "0", "1"), "1/x at 0", "hard")
dv("Zeta[x]", ("x", "0", "2"), "pole at 1", "hard")
dv("Csc[x]^2", ("x", "0", "1"), "1/x^2 at 0")
dv("1/(x^3 + 1)", ("x", "-2", "0"), "pole at -1")
dv("x^a", ("x", "0", "1"), "x^a, a < -1, at 0", assum="a < -1")
dv("Exp[a x]", ("x", "0", "Infinity"), "growth for a > 0", assum="a > 0")
dv("1/(x^2 - a^2)", ("x", "0", "Infinity"), "pole at x = a > 0 (PV = 0)", "hard", assum="a > 0")
dv("x^(s - 1) Exp[-x]", ("x", "0", "Infinity"), "x^(s-1) at 0 for s <= 0", "hard", assum="s < 0")
dv("Sin[x]/x^2", ("x", "0", "1"), "1/x at 0")
dv("(1 - Cos[x])/x^4", ("x", "0", "1"), "1/(2 x^2) at 0")
dv("Exp[x^2]", ("x", "-Infinity", "Infinity"), "growth", "easy")
dv("1/(x (1 + x))", ("x", "0", "Infinity"), "1/x at 0", "easy")
dv("x/(x^2 + 1)", ("x", "0", "Infinity"), "1/x at oo", "easy")
dv("Log[1 + x]/x^2", ("x", "0", "1"), "1/x at 0", "medium")
dv("1/(x^2 - 2 x + 1)", ("x", "0", "3"), "double pole at 1", "easy")
dv("Exp[-x] Log[x]/x", ("x", "0", "Infinity"), "Log[x]/x at 0", "hard")
dv("Sqrt[x]/(x - 4)", ("x", "0", "9"), "pole at 4", "medium")
dv("Cos[x]^2/x", ("x", "1", "Infinity"), "mean 1/(2x) at oo", "hard")
dv("1/(x^2 Log[x])", ("x", "1/2", "3/2"), "1/(x - 1) at 1", "hard")
dv("Exp[-x^2]/x^2", ("x", "-1", "1"), "1/x^2 at 0", "medium")
dv("1/(E^x - E)", ("x", "0", "2"), "pole at 1", "medium")
dv("x^3/(x^2 + 1)^(3/2)", ("x", "0", "Infinity"), "tends to 1", "medium")

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    "Exp[-x] Log[x]/x",
    "Log[x]/x",
    "Log[x]^2/x",
    "Log[1 + x]/x^2",
    "1/(x Log[x])",
})
