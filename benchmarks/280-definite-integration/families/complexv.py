"""Complex-valued integrands (principal branches of Log and Power on the negative
axis), complex parameters, and complex limits (straight-line path; integrands
analytic on the segment)."""
from spec import DIVERGENT, rec

FAMILY = "complex"
PREFIX = "cpx"
TITLE = "complex integrands, parameters and limits"
ORDER = 15

R = []
R.append(rec("x^I", ("x", "0", "1"), "1/(1 + I)", d="easy"))
R.append(rec("x^(2 + 3 I)", ("x", "0", "1"), "1/(3 + 3 I)", d="easy"))
R.append(rec("x^(-1/2 + I)", ("x", "0", "1"), "1/(1/2 + I)", d="medium"))
R.append(rec("Exp[(-1 + I) x]", ("x", "0", "Infinity"), "(1 + I)/2", d="easy"))
R.append(rec("Exp[I x]", ("x", "0", "Pi"), "2 I", d="easy"))
R.append(rec("Exp[I x] x", ("x", "0", "2 Pi"), "-2 I Pi", d="easy"))
R.append(rec("Exp[-x^2 + I x]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi] Exp[-1/4]", d="medium"))
R.append(rec("Exp[-x^2 + 2 I x]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi]/E", d="medium"))
R.append(rec("Exp[-x^2 + (1 + I) x]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi] Exp[I/2]", d="medium",
             src="completing the square: ((1 + I)/2)^2 = I/2"))
R.append(rec("Exp[-(1 + I) x^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi/(1 + I)]", d="medium"))
R.append(rec("1/(x + I)", ("x", "0", "1"), "Log[2]/2 - I Pi/4", d="easy"))
R.append(rec("1/(x - I)^2", ("x", "-Infinity", "Infinity"), "0", d="medium"))
R.append(rec("1/(x^2 + 2 I)", ("x", "-Infinity", "Infinity"), "Pi (1 - I)/2", d="hard",
             src="derived: residue at -1 + I"))
R.append(rec("1/((x - I) (x + 2 I))", ("x", "-Infinity", "Infinity"), "2 Pi/3", d="hard",
             src="derived: 2 Pi I Res_(x = I) = 2 Pi I/(3 I)"))
R.append(rec("1/(x - I)", ("x", "-1", "1"), "I Pi/2", d="medium", src="derived: Log[1 - I] - Log[-1 - I]"))
R.append(rec("Log[x + I]", ("x", "0", "1"), "Log[2]/2 + Pi/4 - 1 + I (Log[2]/2 + Pi/4)", d="medium",
             src="derived: (x + I) Log[x + I] - x"))
R.append(rec("Log[x]", ("x", "-1", "1"), "-2 + I Pi", pts=["0"], d="medium", src="Log[-u] = Log[u] + I Pi"))
R.append(rec("Log[x]/(1 + x^2)", ("x", "-Infinity", "Infinity"), "I Pi^2/2", pts=["0"], d="hard"))
R.append(rec("Log[x]^2", ("x", "-1", "0"), "2 - Pi^2 - 2 I Pi", d="hard",
             src="derived: int_0^1 (Log[u] + I Pi)^2 du = 2 - 2 I Pi - Pi^2"))
R.append(rec("Sqrt[x]", ("x", "-1", "0"), "2 I/3", d="easy"))
R.append(rec("Sqrt[x]", ("x", "-1", "1"), "2/3 + 2 I/3", pts=["0"], d="medium"))
R.append(rec("(x - 1)^(1/3)", ("x", "0", "2"), "(3/4) (1 + Exp[I Pi/3])", pts=["1"], d="hard",
             src="principal branch: (-u)^(1/3) = u^(1/3) E^(I Pi/3)"))
R.append(rec("(x - 1)^(-1/3)", ("x", "0", "2"), "(3/2) (1 + Exp[-I Pi/3])", pts=["1"], d="hard",
             src="principal branch"))
R.append(rec("x^(1/4)", ("x", "-16", "0"), "(128/5) Exp[I Pi/4]", d="medium",
             src="(-u)^(1/4) = u^(1/4) E^(I Pi/4), int_0^16 u^(1/4) = (4/5) 32"))
R.append(rec("Sqrt[x] Exp[x]", ("x", "-1", "0"), "I (Sqrt[Pi]/2 Erf[1] - 1/E)", d="hard",
             src="derived: I int_0^1 Sqrt[u] E^-u du = I LowerGamma[3/2, 1]"))
R.append(rec("Log[1 - x]", ("x", "0", "2"), "-2 + I Pi", pts=["1"], d="hard",
             src="derived: principal branch, for x > 1 Log[1 - x] = Log[x - 1] + I Pi"))
R.append(rec("x Log[x]", ("x", "-1", "0"), "1/4 - I Pi/2", d="medium",
             src="derived: x = -u gives -int_0^1 u (Log[u] + I Pi) du"))
# complex parameters
R.append(rec("Exp[-a x]", ("x", "0", "Infinity"), "1/a", assum="Re[a] > 0",
             samples=[{"a": "1 + I"}, {"a": "2 - 3 I"}], d="medium"))
R.append(rec("Exp[-a x^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi/a]", assum="Re[a] > 0",
             samples=[{"a": "1 + I"}, {"a": "1/2 - 2 I"}], d="medium"))
R.append(rec("x^(s - 1) Exp[-x]", ("x", "0", "Infinity"), "Gamma[s]", assum="Re[s] > 0",
             samples=[{"s": "1/2 + I"}, {"s": "3 - 2 I"}], d="medium"))
R.append(rec("x^s", ("x", "0", "1"), "1/(1 + s)", assum="Re[s] > -1", samples=[{"s": "-1/2 + 5 I"}, {"s": "I"}],
             d="medium"))
R.append(rec("Exp[I a x]/(x^2 + 1)", ("x", "-Infinity", "Infinity"), "Pi Exp[-a]", assum="a > 0",
             samples=[{"a": "1"}, {"a": "2"}, {"a": "3"}], osc="1", d="hard",
             note="osc 1: the sample frequencies are integers, so 2 Pi periods stay whole"))
R.append(rec("x Exp[I x]/(x^2 + 1)", ("x", "-Infinity", "Infinity"), "I Pi/E", osc="1", d="hard"))
R.append(rec("Exp[I x]/(x^2 + 1)", ("x", "-Infinity", "Infinity"), "Pi/E", osc="1", d="medium"))
# complex limits (straight segment; integrand analytic along it)
R.append(rec("x^2", ("x", "0", "I"), "-I/3", d="easy"))
R.append(rec("Exp[x]", ("x", "0", "I Pi"), "-2", d="easy"))
R.append(rec("Exp[x]", ("x", "0", "1 + I"), "Exp[1 + I] - 1", d="easy"))
R.append(rec("Sin[x]", ("x", "0", "I"), "1 - Cosh[1]", d="easy"))
R.append(rec("Cos[x]", ("x", "-I", "I"), "2 I Sinh[1]", d="easy"))
R.append(rec("1/x", ("x", "1", "I"), "I Pi/2", d="medium"))
R.append(rec("x Exp[x^2]", ("x", "0", "1 + I"), "(Exp[2 I] - 1)/2", d="medium"))
R.append(rec("Log[x]", ("x", "1", "I"), "1 - Pi/2 - I", d="medium", src="derived: x Log[x] - x"))
R.append(rec("Sqrt[x]", ("x", "0", "I"), "(2/3) Exp[3 I Pi/4]", d="medium"))
R.append(rec("Exp[-x^2]", ("x", "0", "I"), "I Sqrt[Pi]/2 Erfi[1]", d="medium"))
R.append(rec("1/(1 + x^2)", ("x", "0", "2 I"), DIVERGENT, d="hard", src="pole at I on the segment"))
R.append(rec("1/(1 + x^2)", ("x", "0", "1 + I"), "ArcTan[1 + I]", d="medium"))
R.append(rec("Cosh[x]", ("x", "0", "I Pi/2"), "I", d="easy"))
R.append(rec("x^3 + I x", ("x", "1 - I", "1 + I"), "-2", d="easy",
             src="derived: [x^4/4 + I x^2/2]; (1 +- I)^4 = -4, (1 +- I)^2 = +-2 I"))

RECORDS = R
