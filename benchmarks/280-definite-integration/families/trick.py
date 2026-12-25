"""Symmetry and "trick" integrals: King's property, Glasser's master theorem, the
Feynman trick, the Ahmed, Serret and Coxeter integrals, Frullani-type tricks, and
famous values (22/7 - Pi, ...)."""
from spec import rec, without

FAMILY = "trick"
PREFIX = "trk"
TITLE = "symmetry and trick integrals"
ORDER = 13

R = []
# King's property: int_a^b f(x) = int_a^b f(a + b - x)
R.append(rec("Sin[x]^5/(Sin[x]^5 + Cos[x]^5)", ("x", "0", "Pi/2"), "Pi/4", d="medium", src="King"))
R.append(rec("Sqrt[Sin[x]]/(Sqrt[Sin[x]] + Sqrt[Cos[x]])", ("x", "0", "Pi/2"), "Pi/4", d="medium", src="King"))
R.append(rec("1/(1 + Tan[x]^Sqrt[2])", ("x", "0", "Pi/2"), "Pi/4", d="medium", src="King (Putnam 1980)"))
R.append(rec("1/(1 + Tan[x]^Pi)", ("x", "0", "Pi/2"), "Pi/4", d="medium", src="King"))
R.append(rec("Sqrt[Log[9 - x]]/(Sqrt[Log[9 - x]] + Sqrt[Log[x + 3]])", ("x", "2", "4"), "1", d="hard",
             src="King (Putnam 1987)"))
R.append(rec("x Sin[x]/(1 + Cos[x]^2)", ("x", "-Pi", "Pi"), "Pi^2/2", d="medium", src="King + parity"))
R.append(rec("x/(1 + Sin[x]^2)", ("x", "0", "Pi"), "Pi^2/(2 Sqrt[2])", d="hard", src="King: (Pi/2) int 1/(1+Sin^2)"))
R.append(rec("x Sin[x]^4", ("x", "0", "Pi"), "3 Pi^2/16", d="easy", src="King"))
R.append(rec("x Log[Sin[x]]", ("x", "0", "Pi"), "-Pi^2 Log[2]/2", d="hard", src="King + Log Sin"))
R.append(rec("Log[1 + Tan[x]]", ("x", "0", "Pi/4"), "Pi Log[2]/8", d="medium", src="King"))
R.append(rec("Log[1 + x]/(1 + x^2)", ("x", "0", "1"), "Pi Log[2]/8", d="medium", src="Serret"))
R.append(rec("ArcTan[x]/(x Sqrt[1 - x^2])", ("x", "0", "1"), "Pi Log[1 + Sqrt[2]]/2", d="hard", src="classical"))
R.append(rec("Cos[x]/(1 + Exp[x])", ("x", "-Pi/2", "Pi/2"), "1", d="medium", src="King: x -> -x"))
R.append(rec("x^2/(1 + 2^x)", ("x", "-1", "1"), "1/3", d="medium", src="King: x -> -x"))
R.append(rec("Cos[x]^4/(1 + Exp[3 x])", ("x", "-Pi/2", "Pi/2"), "3 Pi/16", d="hard", src="King: x -> -x"))
R.append(rec("1/((1 + x^2) (1 + x^2017))", ("x", "0", "Infinity"), "Pi/4", d="hard",
             src="x -> 1/x symmetry"))
R.append(rec("1/((1 + x^2) (1 + x^a))", ("x", "0", "Infinity"), "Pi/4", assum="Element[a, Reals]",
             samples=[{"a": "3/2"}, {"a": "-7"}, {"a": "Pi"}], d="hard", src="x -> 1/x symmetry"))
R.append(rec("Log[x]/(1 + x^2)", ("x", "0", "Infinity"), "0", d="medium", src="x -> 1/x antisymmetry"))
R.append(rec("Log[x]/(1 + x + x^2)", ("x", "0", "Infinity"), "0", d="hard", src="x -> 1/x antisymmetry"))
R.append(rec("Log[x]/(x^2 + 2 x Cos[1] + 1)", ("x", "0", "Infinity"), "0", d="hard", src="x -> 1/x antisymmetry"))
R.append(rec("Log[x] Exp[-x - 1/x]/x", ("x", "0", "Infinity"), "0", d="hard", src="x -> 1/x antisymmetry"))
R.append(rec("Sin[x]^3/(Sin[x]^3 + Cos[x]^3)", ("x", "0", "Pi/2"), "Pi/4", d="medium", src="King"))
# Glasser's master theorem: int_R F(x - sum a_k/(x - b_k)) = int_R F(x)
R.append(rec("Exp[-(x - 1/x)^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi]", pts=["0"], d="hard", src="Glasser"))
R.append(rec("1/((x - 1/x)^2 + 1)", ("x", "-Infinity", "Infinity"), "Pi", pts=["0"], d="hard", src="Glasser"))
R.append(rec("x^2/(x^4 + x^2 + 1)", ("x", "-Infinity", "Infinity"), "Pi/Sqrt[3]", d="medium",
             src="Glasser: 1/((x - 1/x)^2 + 3)"))
R.append(rec("Exp[-(x - 2/x)^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi]", pts=["0"], d="hard", src="Glasser"))
R.append(rec("Exp[-(x - 1/(x - 1))^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi]", pts=["1"], d="hard",
             src="Glasser (shifted pole)"))
R.append(rec("1/(1 + (x - 1/x)^4)", ("x", "-Infinity", "Infinity"), "Pi/Sqrt[2]", pts=["0"], d="hard", src="Glasser"))
R.append(rec("Exp[-x^2 - 1/x^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi] Exp[-2]", pts=["0"], d="hard",
             src="Glasser: x^2 + 1/x^2 = (x - 1/x)^2 + 2"))
# Feynman trick / differentiation under the integral sign
R.append(rec("(x - 1)/Log[x]", ("x", "0", "1"), "Log[2]", d="medium", src="Feynman"))
R.append(rec("(x^a - 1)/Log[x]", ("x", "0", "1"), "Log[1 + a]", assum="a > -1",
             samples=[{"a": "2"}, {"a": "-1/2"}], d="hard", src="Feynman"))
R.append(rec("(x^3 - x^2)/Log[x]", ("x", "0", "1"), "Log[4/3]", d="medium", src="Feynman"))
R.append(rec("(x - 1)^2/Log[x]", ("x", "0", "1"), "Log[3/4]", d="hard", src="Feynman"))
R.append(rec("Sin[x] Exp[-a x]/x", ("x", "0", "Infinity"), "ArcCot[a]", assum="a > 0",
             samples=[{"a": "1"}, {"a": "1/3"}], d="medium", src="Feynman"))
R.append(rec("Log[1 + a^2 x^2]/(1 + x^2)", ("x", "0", "Infinity"), "Pi Log[1 + a]", assum="a > 0",
             samples=[{"a": "2"}, {"a": "1/5"}], d="hard", src="Feynman"))
R.append(rec("Log[1 + x^2]/(1 + x^2)", ("x", "0", "Infinity"), "Pi Log[2]", d="medium", src="Feynman"))
R.append(rec("ArcTan[a x]/(x (1 + x^2))", ("x", "0", "Infinity"), "Pi Log[1 + a]/2", assum="a > 0",
             samples=[{"a": "1"}, {"a": "3"}], d="hard", src="Feynman"))
R.append(rec("Log[a^2 - 2 a Cos[x] + 1]", ("x", "0", "Pi"), "2 Pi Log[a]", assum="a > 1",
             samples=[{"a": "2"}, {"a": "9/4"}], d="hard", src="Feynman (Poisson)"))
R.append(rec("Exp[-x^2] Cos[2 b x]", ("x", "0", "Infinity"), "Sqrt[Pi] Exp[-b^2]/2", assum="Element[b, Reals]",
             samples=[{"b": "1"}, {"b": "-5/2"}], d="medium", src="Feynman"))
R.append(rec("(1 - Exp[-x])/x Exp[-x]", ("x", "0", "Infinity"), "Log[2]", d="medium", src="Frullani"))
R.append(rec("(Exp[-a x] - Exp[-b x])/x", ("x", "0", "Infinity"), "Log[b/a]", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "3"}, {"a": "5/2", "b": "1/2"}], d="medium", src="Frullani"))
R.append(rec("(Cos[a x] - Cos[b x])/x", ("x", "0", "Infinity"), "Log[b/a]", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "3"}, {"a": "2", "b": "1/2"}], osc="1", d="hard", src="Frullani",
             tol=1e-12, note="osc with the sample frequencies 1, 2, 3, 1/2"))
R.append(rec("(ArcTan[3 x] - ArcTan[x])/x", ("x", "0", "Infinity"), "Pi Log[3]/2", d="medium", src="Frullani"))
R.append(rec("(Tanh[2 x] - Tanh[x])/x", ("x", "0", "Infinity"), "Log[2]", d="hard", src="Frullani"))
R.append(rec("(Exp[-x^2] - Exp[-4 x^2])/x", ("x", "0", "Infinity"), "Log[2]", d="medium", src="Frullani in x^2"))
# famous values
R.append(rec("x^4 (1 - x)^4/(1 + x^2)", ("x", "0", "1"), "22/7 - Pi", d="easy", src="classical (Dalzell)"))
R.append(rec("x^8 (1 - x)^8 (25 + 816 x^2)/(3164 (1 + x^2))", ("x", "0", "1"), "355/113 - Pi", d="medium",
             src="classical (Lucas 2005)"))
R.append(rec("ArcTan[Sqrt[x^2 + 2]]/((x^2 + 1) Sqrt[x^2 + 2])", ("x", "0", "1"), "5 Pi^2/96", d="hard",
             src="Ahmed"))
R.append(rec("ArcCos[Cos[x]/(1 + 2 Cos[x])]", ("x", "0", "Pi/2"), "5 Pi^2/24", d="hard", src="Coxeter"))
R.append(rec("x/(Exp[x] - 1)", ("x", "0", "Infinity"), "Pi^2/6", d="easy", src="Bose integral"))
R.append(rec("x^3/(Exp[x] - 1)", ("x", "0", "Infinity"), "Pi^4/15", d="easy", src="Planck"))
R.append(rec("Log[x]^2/(1 + x^2)", ("x", "0", "Infinity"), "Pi^3/8", d="hard", src="classical"))
R.append(rec("Sin[x]^2/x^2", ("x", "-Infinity", "Infinity"), "Pi", osc="2", d="medium", src="classical"))
R.append(rec("Sin[Tan[x]]/Tan[x]", ("x", "0", "Pi/2"), "Pi (1 - 1/E)/2", d="hard",
             src="derived: t = Tan[x] gives int_0^oo Sin[t]/(t (1 + t^2))", tol=1e-15,
             note="infinitely oscillating near Pi/2"))
R.append(rec("Exp[Cos[x]] Cos[Sin[x]] Cos[x]", ("x", "0", "2 Pi"), "Pi", d="hard",
             src="Re E^(E^(I x)) E^(-I x) mean: coefficient of z^1 in E^z"))
R.append(rec("Log[Cos[x]] Log[Sin[x]]", ("x", "0", "Pi/2"), "Pi Log[2]^2/2 - Pi^3/48", d="hard",
             src="classical (GR 4.225 type)"))
R.append(rec("x Cot[x]", ("x", "0", "Pi/2"), "Pi Log[2]/2", d="medium", src="by parts + Log Sin"))
R.append(rec("x^2/Sin[x]^2", ("x", "0", "Pi/2"), "Pi Log[2]", d="hard", src="by parts + x Cot x"))
R.append(rec("Log[x] Log[1 - x]", ("x", "0", "1"), "2 - Pi^2/6", d="medium", src="series"))
R.append(rec("(1 - x)/(1 - x^5) Log[x]^0 x", ("x", "0", "1"), "Pi Cot[2 Pi/5]/5 - (Log[5] - Sqrt[5] Log[(1 + Sqrt[5])/2])/... ",
             d="hard", src="placeholder", kind="skip"))
R.pop()

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    "Sin[x]^2/x^2",
    "(Cos[a x] - Cos[b x])/x",
    "x/(Exp[x] - 1)",
    "x^3/(Exp[x] - 1)",
    "Log[x]/(1 + x^2)",
    "Log[x]^2/(1 + x^2)",
    "Log[x]/(1 + x + x^2)",
    "Log[x] Log[1 - x]",
})
