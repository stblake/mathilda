"""Parametric integrals.  Two kinds:
  * GenerateConditions -> True with no Assumptions: the answer should be a
    ConditionalExpression; scored at samples inside the convergence region (value
    and condition True) and at samples outside it (condition must be False there,
    since the integral diverges);
  * Assumptions that make a closed form valid (positivity, integrality, ordering).
"""
from spec import rec, without

FAMILY = "parametric"
PREFIX = "par"
TITLE = "parametric integrals: Assumptions and GenerateConditions"
ORDER = 9

R = []
GC = ["GenerateConditions -> True"]
H = ("x", "0", "Infinity")
U = ("x", "0", "1")
L = ("x", "-Infinity", "Infinity")


def cond(f, lim, val, c, inside, outside, d="medium", src="classical", **kw):
    R.append(rec(f, lim, f"ConditionalExpression[{val}, {c}]", opts=GC, samples=inside, outside=outside, d=d,
                 src=src, **kw))


cond("Exp[-a x]", H, "1/a", "Re[a] > 0", [{"a": "2"}, {"a": "1 + I"}], [{"a": "-1"}], d="easy")
cond("x^a", U, "1/(1 + a)", "Re[a] > -1", [{"a": "1/2"}, {"a": "-1/2 + I"}], [{"a": "-2"}], d="easy")
cond("x^(s - 1) Exp[-x]", H, "Gamma[s]", "Re[s] > 0", [{"s": "1/2"}, {"s": "2 + I"}], [{"s": "-1/2"}])
cond("Exp[-a x^2]", L, "Sqrt[Pi/a]", "Re[a] > 0", [{"a": "2"}, {"a": "1 + I"}], [{"a": "-1"}])
cond("x^(a - 1)/(1 + x)", H, "Pi Csc[Pi a]", "0 < Re[a] < 1", [{"a": "1/3"}, {"a": "1/2 + I"}],
     [{"a": "2"}, {"a": "-1/2"}], d="hard")
cond("x^(a - 1) (1 - x)^(b - 1)", U, "Beta[a, b]", "Re[a] > 0 && Re[b] > 0",
     [{"a": "1/2", "b": "3/2"}, {"a": "2 + I", "b": "1/3"}], [{"a": "-1/2", "b": "1"}, {"a": "1", "b": "-2"}])
cond("Exp[-a x] Cos[b x]", H, "a/(a^2 + b^2)", "Re[a] > Abs[Im[b]]",
     [{"a": "2", "b": "3"}, {"a": "1", "b": "1/2"}], [{"a": "-1", "b": "1"}], d="hard")
cond("Exp[-a x] Sin[b x]", H, "b/(a^2 + b^2)", "Re[a] > Abs[Im[b]]",
     [{"a": "2", "b": "3"}, {"a": "1", "b": "-1/2"}], [{"a": "-1", "b": "1"}], d="hard")
cond("x^3 Exp[-a x]", H, "6/a^4", "Re[a] > 0", [{"a": "2"}, {"a": "1/2 - I"}], [{"a": "-3"}])
cond("x^a Log[x]", U, "-1/(1 + a)^2", "Re[a] > -1", [{"a": "1/2"}, {"a": "3"}], [{"a": "-3/2"}])
cond("1/(1 + x^2)^a", L, "Sqrt[Pi] Gamma[a - 1/2]/Gamma[a]", "Re[a] > 1/2",
     [{"a": "1"}, {"a": "5/2"}], [{"a": "1/4"}], d="hard")
cond("BesselJ[0, b x] Exp[-a x]", H, "1/Sqrt[a^2 + b^2]", "Re[a] > Abs[Im[b]]",
     [{"a": "1", "b": "2"}, {"a": "3", "b": "1/2"}], [{"a": "-1", "b": "1"}], d="hard", src="DLMF 10.22.43")
cond("Sin[x]/x^a", H, "Gamma[1 - a] Cos[Pi a/2]", "0 < Re[a] < 2",
     [{"a": "1/2"}, {"a": "3/2"}], [{"a": "5/2"}, {"a": "-1/2"}], d="hard", osc="1",
     src="GR 3.761.4: int_0^oo x^(mu-1) Sin[x] = Gamma[mu] Sin[Pi mu/2], mu = 1 - a")
cond("Cos[x] x^(m - 1)", H, "Gamma[m] Cos[Pi m/2]", "0 < Re[m] < 1",
     [{"m": "1/2"}, {"m": "1/3"}], [{"m": "3/2"}, {"m": "-1/2"}], d="hard", osc="1", src="GR 3.761.9")
cond("1/(x^n + 1)", H, "(Pi/n) Csc[Pi/n]", "Re[n] > 1", [{"n": "3"}, {"n": "5/2"}], [{"n": "1/2"}], d="hard")
cond("Exp[-p x] Sin[q x]/x", H, "ArcTan[q/p]", "Re[p] > Abs[Im[q]]",
     [{"p": "1", "q": "2"}, {"p": "3", "q": "-1"}], [{"p": "-1", "q": "1"}], d="hard")
cond("x/(Exp[a x] - 1)", H, "Pi^2/(6 a^2)", "Re[a] > 0", [{"a": "1"}, {"a": "3/2"}], [{"a": "-1"}])
cond("Exp[-a x - b/x]/Sqrt[x]", H, "Sqrt[Pi/a] Exp[-2 Sqrt[a b]]", "Re[a] > 0 && Re[b] > 0",
     [{"a": "1", "b": "2"}, {"a": "3", "b": "1/3"}], [{"a": "-1", "b": "1"}], d="hard", src="GR 3.471.15")
cond("x^(s - 1)/(Exp[x] - 1)", H, "Gamma[s] Zeta[s]", "Re[s] > 1", [{"s": "2"}, {"s": "7/2"}], [{"s": "1/2"}],
     d="hard")
cond("Log[1 + a x]/x^2", ("x", "1", "Infinity"), "a Log[1 + a] - (1 + a) Log[1 + a] + a Log[a] + Log[1 + a]",
     "a > 0", [{"a": "1"}, {"a": "3"}], [], d="hard", src="derived", kind="skip")
R.pop()
cond("Exp[-x] x^n", H, "Gamma[n + 1]", "Re[n] > -1", [{"n": "3"}, {"n": "-1/2"}], [{"n": "-2"}], d="easy")
cond("1/(a^2 + x^2)", H, "Pi/(2 a)", "a > 0", [{"a": "2"}, {"a": "1/3"}], [], d="medium",
     note="for real a < 0 the value is -Pi/(2 a); the general condition is Re[a] != 0 with Pi/(2 Sqrt[a^2])")
cond("x^(s - 1) Log[1 + x]", U, "(HarmonicNumber[s] )/s - 0", "Re[s] > -1", [], [], kind="skip")
R.pop()

# ------------------------------------------------- Assumptions-dependent values
A = []


def asm(f, lim, val, assum, samples, d="medium", src="classical", **kw):
    R.append(rec(f, lim, val, assum=assum, samples=samples, d=d, src=src, **kw))


asm("Exp[-a x] Cos[b x]", H, "a/(a^2 + b^2)", "a > 0 && Element[b, Reals]", [{"a": "2", "b": "3"}, {"a": "1", "b": "-1/2"}])
asm("Sin[a x]/x", H, "-Pi/2", "a < 0", [{"a": "-1"}, {"a": "-7/3"}], osc="1", d="medium")
asm("Sin[a x]/x", H, "Pi Sign[a]/2", "Element[a, Reals]", [{"a": "2"}, {"a": "-1"}], osc="1", d="hard")
asm("Exp[-a^2 x^2]", L, "Sqrt[Pi]/Abs[a]", "Element[a, Reals] && a != 0", [{"a": "2"}, {"a": "-3"}], d="hard")
asm("Log[x]/(x^2 + a^2)", H, "Pi Log[a]/(2 a)", "a > 0", [{"a": "2"}, {"a": "1/3"}], d="hard", src="GR 4.231.8")
asm("1/Sqrt[a^2 - x^2]", ("x", "0", "a"), "Pi/2", "a > 0", [{"a": "1"}, {"a": "5/2"}])
asm("Sqrt[a^2 - x^2]", ("x", "-a", "a"), "Pi a^2/2", "a > 0", [{"a": "1"}, {"a": "5/2"}])
asm("x^(s - 1)/(1 + x)^(s + t)", H, "Beta[s, t]", "s > 0 && t > 0", [{"s": "1/2", "t": "3/2"}, {"s": "2", "t": "1/3"}],
    d="hard", src="GR 3.194.3")
asm("Exp[-a x - b/x]", H, "2 Sqrt[b/a] BesselK[1, 2 Sqrt[a b]]", "a > 0 && b > 0",
    [{"a": "1", "b": "2"}, {"a": "3", "b": "1/3"}], d="hard", src="GR 3.471.9")
asm("Exp[-a x^2] Cos[b x]", H, "Sqrt[Pi/a] Exp[-b^2/(4 a)]/2", "a > 0 && Element[b, Reals]",
    [{"a": "1", "b": "2"}, {"a": "1/3", "b": "-1"}], d="medium")
asm("x^2 Exp[-a x^2]", L, "Sqrt[Pi]/(2 a^(3/2))", "a > 0", [{"a": "1"}, {"a": "7/2"}], d="easy")
asm("Cos[a x] Exp[-x^2]", L, "Sqrt[Pi] Exp[-a^2/4]", "Element[a, Reals]", [{"a": "1"}, {"a": "-3"}])
asm("x^(a - 1)/(1 + x^b)", H, "(Pi/b) Csc[Pi a/b]", "0 < a < b", [{"a": "1/2", "b": "3"}, {"a": "2", "b": "5/2"}],
    d="hard", src="GR 3.241.2")
asm("Sin[a x] Sin[b x]/x^2", H, "Pi Min[a, b]/2", "a > 0 && b > 0", [{"a": "1", "b": "2"}, {"a": "3", "b": "2"}],
    d="hard", osc="1", src="GR 3.741.3", tol=1e-15)
asm("Sin[a x]/(x (x^2 + b^2))", H, "Pi (1 - Exp[-a b])/(2 b^2)", "a > 0 && b > 0",
    [{"a": "1", "b": "2"}, {"a": "3", "b": "1/2"}], d="hard", osc="1", src="GR 3.725.1")
asm("Cos[a x]/(x^2 + b^2)", H, "Pi Exp[-a b]/(2 b)", "a > 0 && b > 0", [{"a": "1", "b": "2"}, {"a": "2", "b": "1/2"}],
    d="medium", osc="1", src="GR 3.723.2")
asm("Exp[-a x] Log[x]", H, "-(EulerGamma + Log[a])/a", "a > 0", [{"a": "1"}, {"a": "5/2"}], d="medium", src="GR 4.331.1")
asm("x^n Exp[-x]", H, "n!", "Element[n, Integers] && n >= 0", [{"n": "0"}, {"n": "7"}], d="easy")
asm("Log[x]^n", U, "(-1)^n n!", "Element[n, Integers] && n >= 0", [{"n": "3"}, {"n": "6"}], d="medium")
asm("Sin[x]^(2 n)", ("x", "0", "Pi"), "Pi Binomial[2 n, n]/4^n", "Element[n, Integers] && n >= 0",
    [{"n": "2"}, {"n": "9"}], d="hard")
asm("LegendreP[n, x]^2", ("x", "-1", "1"), "2/(2 n + 1)", "Element[n, Integers] && n >= 0",
    [{"n": "3"}, {"n": "6"}], d="hard", src="orthogonality")
asm("Cos[m x] Cos[n x]", ("x", "0", "Pi"), "0", "Element[m | n, Integers] && m != n && m >= 0 && n >= 0",
    [{"m": "2", "n": "5"}, {"m": "0", "n": "3"}], d="hard", src="orthogonality")
asm("Exp[I n x]", ("x", "0", "2 Pi"), "0", "Element[n, Integers] && n != 0", [{"n": "1"}, {"n": "-4"}],
    d="medium", src="orthogonality")
asm("x^(c - 1) Exp[-x]", ("x", "0", "Infinity"), "Gamma[c]", "c > 0", [{"c": "1/3"}, {"c": "9/2"}], d="easy")
asm("1/(x^2 + a^2)", L, "Pi/Abs[a]", "Element[a, Reals] && a != 0", [{"a": "2"}, {"a": "-1/3"}], d="hard")
asm("1/(x^2 + a^2)", L, "Pi/a", "Re[a] > 0", [{"a": "2"}, {"a": "1 + I"}], d="hard",
    src="derived: residue at I a (Re[a] > 0 puts I a in the upper half plane)")
asm("x/(x^2 + a^2)^2", H, "1/(2 a^2)", "a > 0", [{"a": "1"}, {"a": "3/2"}], d="easy")
asm("Exp[-x] Cos[a x]^2", H, "(1/2) (1 + 1/(1 + 4 a^2))", "Element[a, Reals]", [{"a": "1"}, {"a": "1/3"}])
asm("BesselJ[0, a x]", H, "1/a", "a > 0", [{"a": "1"}, {"a": "5/2"}], d="medium", osc="1", src="DLMF 10.22.41",
    tol=1e-15)
asm("Sin[x]/(x (1 + a^2 x^2))", H, "Pi (1 - Exp[-1/a])/2", "a > 0", [{"a": "1"}, {"a": "1/2"}],
    d="hard", osc="1", src="GR 3.725.1 rescaled")
asm("x Exp[-a x] Sin[b x]", H, "2 a b/(a^2 + b^2)^2", "a > 0 && Element[b, Reals]",
    [{"a": "1", "b": "2"}, {"a": "3", "b": "-1"}], d="medium", src="Laplace of t Sin")
asm("(1 - Cos[a x])/x^2", H, "Pi a/2", "a > 0", [{"a": "1"}, {"a": "3"}], osc="1", d="medium")
asm("(1 - Cos[a x])/x^2", H, "Pi Abs[a]/2", "Element[a, Reals]", [{"a": "2"}, {"a": "-1"}], osc="1", d="hard")
asm("x^(a - 1) Log[x]/(1 + x)", H, "-Pi^2 Cot[Pi a] Csc[Pi a]", "0 < a < 1", [{"a": "1/3"}, {"a": "3/4"}],
    d="hard", src="d/da of Pi Csc[Pi a]")
asm("Exp[-a x] - Exp[-b x]", H, "1/a - 1/b", "a > 0 && b > 0", [{"a": "1", "b": "2"}, {"a": "1/3", "b": "4"}], d="easy")
asm("x^(p - 1) (1 - x^q)^(r - 1)", U, "Beta[p/q, r]/q", "p > 0 && q > 0 && r > 0",
    [{"p": "1", "q": "2", "r": "1/2"}, {"p": "3/2", "q": "3", "r": "2"}], d="hard", src="u = x^q")
asm("Exp[-x^2]", ("x", "a", "Infinity"), "Sqrt[Pi] Erfc[a]/2", "Element[a, Reals]", [{"a": "1"}, {"a": "-1/2"}])
asm("Exp[-a x] x^(s - 1)", H, "Gamma[s]/a^s", "a > 0 && s > 0", [{"a": "2", "s": "1/2"}, {"a": "1/3", "s": "3"}])
asm("Cos[b x]/Cosh[a x]", L, "(Pi/a) Sech[Pi b/(2 a)]", "a > 0 && Element[b, Reals]",
    [{"a": "1", "b": "2"}, {"a": "2", "b": "-1"}], d="hard", src="GR 3.981.3")
asm("Log[1 + a/x^2]", H, "Pi Sqrt[a]", "a > 0", [{"a": "1"}, {"a": "9/4"}], d="hard",
    src="derived: by parts, 2 a int_0^oo dx/(x^2 + a)")
asm("1/(a + b x^2)", L, "Pi/Sqrt[a b]", "a > 0 && b > 0", [{"a": "1", "b": "2"}, {"a": "3", "b": "1/3"}], d="easy")
asm("Exp[-a x] BesselJ[1, x]", H, "1 - a/Sqrt[1 + a^2]", "a > 0", [{"a": "1"}, {"a": "1/2"}], d="hard",
    src="DLMF 10.22.43 (nu = 1)")

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    ("Sin[a x]/x", "a < 0"),
    ("(1 - Cos[a x])/x^2", "a > 0"),
    "Exp[-a x^2] Cos[b x]",
    "x^2 Exp[-a x^2]",
    "Log[x]/(x^2 + a^2)",
    "Sqrt[a^2 - x^2]",
    "LegendreP[n, x]^2",
})
