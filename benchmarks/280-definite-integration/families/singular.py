"""Integrable singularities at an endpoint or inside the range, and slowly
convergent improper integrals that sit next to divergent ones."""
from spec import rec, without

FAMILY = "singular"
PREFIX = "sng"
TITLE = "integrable endpoint and interior singularities"
ORDER = 12

R = []
R.append(rec("1/Sqrt[x]", ("x", "0", "1"), "2", d="easy"))
R.append(rec("Log[x]", ("x", "0", "1"), "-1", d="easy"))
R.append(rec("Log[x]^2", ("x", "0", "1"), "2", d="easy"))
R.append(rec("Log[x]/Sqrt[x]", ("x", "0", "1"), "-4", d="easy"))
R.append(rec("x^(-2/3)", ("x", "0", "8"), "6", d="easy"))
R.append(rec("1/Sqrt[Abs[x]]", ("x", "-1", "1"), "4", pts=["0"], d="easy"))
R.append(rec("1/Sqrt[Abs[x - 1]]", ("x", "0", "2"), "4", pts=["1"], d="medium"))
R.append(rec("1/Sqrt[x (1 - x)]", ("x", "0", "1"), "Pi", d="easy"))
R.append(rec("1/Sqrt[1 - x^2]", ("x", "-1", "1"), "Pi", d="easy"))
R.append(rec("x^2/Sqrt[1 - x^2]", ("x", "-1", "1"), "Pi/2", d="easy"))
R.append(rec("1/(x^2)^(1/3)", ("x", "-1", "1"), "6", pts=["0"], d="medium"))
R.append(rec("Abs[x - 1]^(-1/3)", ("x", "0", "3"), "3/2 + (3/2) 2^(2/3)", pts=["1"], d="medium"))
R.append(rec("Log[Abs[x]]", ("x", "-1", "2"), "2 Log[2] - 3", pts=["0"], d="medium"))
R.append(rec("Log[Abs[x^2 - 1]]", ("x", "0", "2"), "3 Log[3] - 4", pts=["1"], d="medium",
             src="derived: int Log|x-1| + int Log(x+1)"))
R.append(rec("Log[Abs[x - 1/2]]", ("x", "0", "1"), "-1 - Log[2]", pts=["1/2"], d="medium"))
R.append(rec("Log[Sin[x]]", ("x", "0", "Pi"), "-Pi Log[2]", d="medium", src="classical"))
R.append(rec("Log[Abs[Cos[x]]]", ("x", "0", "Pi"), "-Pi Log[2]", pts=["Pi/2"], d="hard"))
R.append(rec("Log[Abs[Sin[x]]]", ("x", "0", "2 Pi"), "-2 Pi Log[2]", pts=["Pi"], d="hard"))
R.append(rec("1/Sqrt[Sin[x]]", ("x", "0", "Pi/2"), "Beta[1/4, 1/2]/2", d="medium", src="GR 3.621.1 (p = -1/2)"))
R.append(rec("1/Sqrt[Abs[Sin[x]]]", ("x", "0", "2 Pi"), "2 Beta[1/4, 1/2]", pts=["Pi"], d="hard"))
R.append(rec("Cot[x]^(1/3)", ("x", "0", "Pi/2"), "Pi/Sqrt[3]", d="medium", src="GR 3.622.1 (a = 1/3)"))
R.append(rec("1/(x^(1/3) (1 - x)^(2/3))", ("x", "0", "1"), "2 Pi/Sqrt[3]", d="medium", src="Beta[2/3, 1/3]"))
R.append(rec("Log[1 - x]", ("x", "0", "1"), "-1", d="easy"))
R.append(rec("Log[x] Log[1 - x]", ("x", "0", "1"), "2 - Pi^2/6", d="medium", src="classical"))
R.append(rec("Exp[-x]/Sqrt[x]", ("x", "0", "Infinity"), "Sqrt[Pi]", d="easy"))
R.append(rec("Exp[-x^2]/Sqrt[Abs[x]]", ("x", "-Infinity", "Infinity"), "Gamma[1/4]", pts=["0"], d="medium",
             src="derived: u = x^2"))
R.append(rec("Cos[x]/Sqrt[Abs[x]]", ("x", "-Infinity", "Infinity"), "Sqrt[2 Pi]", pts=["0"], osc="1", d="hard",
             src="classical Fresnel: int_0^oo Cos[x]/Sqrt[x] = Sqrt[Pi/2]"))
R.append(rec("Sign[x] Abs[x]^(-1/3)", ("x", "-1", "2"), "-3/2 + (3/2) 2^(2/3)", pts=["0"], d="medium"))
R.append(rec("CubeRoot[x - 1]^(-1)", ("x", "0", "2"), "0", pts=["1"], d="hard",
             src="derived: odd about x = 1, absolutely integrable"))
R.append(rec("Surd[x, 3]", ("x", "-1", "8"), "-3/4 + 12", pts=["0"], d="medium"))
R.append(rec("1/(x Log[x]^2)", ("x", "2", "E^4"), "1/Log[2] - 1/4", d="medium",
             src="derived: -1/Log[x] (the [2, oo) version decays like 1/Log[x]: no numeric oracle reaches 1e-6)"))
R.append(rec("Log[x]/x^2", ("x", "1", "Infinity"), "1", d="easy"))
R.append(rec("1/(x^2 Sqrt[x^2 - 1])", ("x", "1", "Infinity"), "1", d="medium"))
R.append(rec("1/(x Sqrt[x^2 - 1])", ("x", "1", "Infinity"), "Pi/2", d="medium"))
R.append(rec("Exp[-1/x]/x^2", ("x", "0", "1"), "1/E", d="easy"))
R.append(rec("Sin[1/x]", ("x", "0", "1"), "Sin[1] - CosIntegral[1]", d="hard",
             src="derived: u = 1/x, by parts", tol=1e-15, note="infinitely oscillating at 0"))
R.append(rec("Sin[1/x]/x", ("x", "0", "1"), "Pi/2 - SinIntegral[1]", d="hard",
             src="derived: u = 1/x", tol=1e-15, note="infinitely oscillating at 0"))
R.append(rec("x^2 Sin[1/x]", ("x", "0", "1"), "(Sin[1] + Cos[1] + CosIntegral[1])/6",
             d="hard", src="derived: u = 1/x, int_1^oo Sin[u]/u^4 by parts three times", tol=1e-15,
             note="infinitely oscillating at 0"))
R.append(rec("1/((1 + x) Sqrt[x])", ("x", "0", "Infinity"), "Pi", d="easy"))
R.append(rec("Log[x]/(1 - x)", ("x", "0", "1"), "-Pi^2/6", d="medium"))
R.append(rec("Log[x]/Sqrt[1 - x^2]", ("x", "0", "1"), "-Pi Log[2]/2", d="hard", src="GR 4.241.7"))
R.append(rec("Sqrt[x] Log[x]/(1 - x)", ("x", "0", "1"), "4 - Pi^2/2", d="hard",
             src="derived: -sum 1/(n + 3/2)^2 = -(Pi^2/2 - 4)"))
R.append(rec("x/Sqrt[Tan[x]]", ("x", "0", "Pi/2"), "Pi (Pi - 2 Log[2])/(4 Sqrt[2])", d="hard",
             src="derived: t = Tan[x], differentiate ArcTan[a t] in a, partial fractions in Sqrt[a]"))
R.append(rec("1/Sqrt[x^3 (1 - x)]", ("x", "1/2", "1"), "2", d="medium",
             src="derived: antiderivative -2 Sqrt[(1 - x)/x]"))
R.append(rec("(1 - x)^(-1/2) - 1", ("x", "0", "1"), "1", d="easy"))
R.append(rec("1/Sqrt[x] - 1/Sqrt[Sin[x]]", ("x", "0", "1"),
             "2 - Integrate[1/Sqrt[Sin[t]], {t, 0, 1}]", d="hard", src="derived", kind="skip"))
R.pop()
R.append(rec("(1/x - 1/Sin[x])", ("x", "0", "Pi/2"), "Log[Pi/4]", d="hard",
             src="derived: Log[x] - Log[Tan[x/2]] at Pi/2 minus its limit Log[2] at 0"))
R.append(rec("1/x - Cot[x]", ("x", "0", "Pi/2"), "Log[Pi/2]", d="hard",
             src="derived: Log[x] - Log[Sin[x]]: Log[Pi/2] at the top, 0 at 0"))
R.append(rec("1/x - 1/(Exp[x] - 1)", ("x", "0", "1"), "1 - Log[E - 1]", d="hard",
             src="derived: Log[x] - Log[1 - E^-x] - x"))
R.append(rec("1/Log[x] + 1/(1 - x)", ("x", "0", "1"), "EulerGamma", d="hard", src="classical (GR 4.283.1)"))
R.append(rec("1/(1 - x) + 1/Log[x]", ("x", "0", "1"), "EulerGamma", d="hard", src="classical, terms swapped"))
R.append(rec("(Exp[-x] - 1)/x + 1/(1 + x)", ("x", "0", "Infinity"), "-EulerGamma", d="hard",
             src="classical (GR 3.435)"))
R.append(rec("x^(a - 1) Log[x]", ("x", "0", "1"), "-1/a^2", assum="a > 0", samples=[{"a": "1/3"}, {"a": "5/2"}],
             d="medium"))
R.append(rec("x^(a - 1) (1 - x)^(-a)", ("x", "0", "1"), "Pi Csc[Pi a]", assum="0 < a < 1",
             samples=[{"a": "1/3"}, {"a": "3/4"}], d="medium"))
R.append(rec("1/Sqrt[(x - a) (b - x)]", ("x", "a", "b"), "Pi", assum="a < b",
             samples=[{"a": "0", "b": "3"}, {"a": "-2", "b": "1/2"}], d="medium"))
R.append(rec("Log[(1 + x)/(1 - x)]/x", ("x", "0", "1"), "Pi^2/4", d="medium", src="2 int ArcTanh[x]/x"))

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    "Exp[-x]/Sqrt[x]",
    "Log[x]^2",
    "Log[x]/(1 - x)",
    "1/Log[x] + 1/(1 - x)",
    "Log[x] Log[1 - x]",
    "Log[(1 + x)/(1 - x)]/x",
    "Log[x]/Sqrt[1 - x^2]",
    "1/Sqrt[(x - a) (b - x)]",
})
