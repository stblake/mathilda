"""Adversarial traps for the fundamental theorem and for branch handling:
  * antiderivatives with jump discontinuities inside the range (the Weierstrass
    and ArcTan[k Tan[x]] forms over ranges that cross a pole of Tan), and
    rational ones whose real ArcTan form jumps at x = 0;
  * integrands that simplify only with absolute values (Sqrt[x^2], Sqrt[1 - Cos[x]],
    ArcTan[Tan[x]], Log[x^2]) and integrands complex on part of the range
    (principal branches of Log, Sqrt and Power);
  * symbolic parameters with NO Assumptions, sampled on both signs: a result must
    be right at every sample, or carry a condition that excludes it;
  * divergent integrals that an antiderivative or a symmetry argument would wrongly
    make finite.
"""
from spec import DIVERGENT, rec

FAMILY = "adversarial"
PREFIX = "adv"
TITLE = "antiderivative discontinuities, branch traps, sign-sampled parameters"
ORDER = 16

R = []
# ------------------------------------------- jump discontinuities of the antiderivative
R.append(rec("1/(2 + Cos[x])", ("x", "0", "4"), "(2/Sqrt[3]) (Pi + ArcTan[Tan[2]/Sqrt[3]])", pts=["Pi"], d="hard",
             src="derived: (2/Sqrt[3]) ArcTan[Tan[x/2]/Sqrt[3]] jumps by 2 Pi/Sqrt[3] at x = Pi"))
R.append(rec("1/(5 + 3 Cos[x])", ("x", "0", "7"), "(Pi + ArcTan[Tan[7/2]/2])/2", pts=["Pi"], d="hard",
             src="derived: (1/2) ArcTan[Tan[x/2]/2] jumps at x = Pi"))
R.append(rec("1/(2 + Sin[x])", ("x", "0", "10"),
             "(2/Sqrt[3]) (2 Pi + ArcTan[(2 Tan[5] + 1)/Sqrt[3]] - Pi/6)", pts=["Pi", "3 Pi"], d="hard",
             src="derived: (2/Sqrt[3]) ArcTan[(2 Tan[x/2] + 1)/Sqrt[3]] jumps at Pi and 3 Pi"))
R.append(rec("1/(1 + Cos[x]^2)", ("x", "0", "5"), "(2 Pi + ArcTan[Tan[5]/Sqrt[2]])/Sqrt[2]",
             pts=["Pi/2", "3 Pi/2"], d="hard", src="derived: ArcTan[Tan[x]/Sqrt[2]]/Sqrt[2] jumps at Pi/2, 3 Pi/2"))
R.append(rec("1/(1 + Sin[x]^2)", ("x", "0", "4"), "(Pi + ArcTan[Sqrt[2] Tan[4]])/Sqrt[2]", pts=["Pi/2"], d="hard",
             src="derived: ArcTan[Sqrt[2] Tan[x]]/Sqrt[2] jumps at Pi/2"))
R.append(rec("1/(1 + 3 Sin[x]^2)", ("x", "0", "7"), "(2 Pi + ArcTan[2 Tan[7]])/2", pts=["Pi/2", "3 Pi/2"], d="hard",
             src="derived: ArcTan[2 Tan[x]]/2 jumps at Pi/2, 3 Pi/2"))
R.append(rec("1/(3 - 2 Cos[x])", ("x", "-4", "4"), "(4/Sqrt[5]) (Pi + ArcTan[Sqrt[5] Tan[2]])", pts=["-Pi", "Pi"],
             d="hard", src="derived: even; (2/Sqrt[5]) ArcTan[Sqrt[5] Tan[x/2]] jumps at Pi"))
R.append(rec("(1 + x^2)/(1 + x^4)", ("x", "-1", "1"), "Pi/Sqrt[2]", pts=["0"], d="hard",
             src="derived: the real form ArcTan[(x^2 - 1)/(Sqrt[2] x)]/Sqrt[2] jumps at 0; 2 int_0^1 = Pi/Sqrt[2]"))
R.append(rec("(x^2 - 1)/(x^4 + 1)", ("x", "-1", "1"), "-Sqrt[2] Log[1 + Sqrt[2]]", d="medium",
             src="derived: -2 int_0^1 (1 - x^2)/(1 + x^4)"))
R.append(rec("(1 + x^2)/(1 - x^2 + x^4)", ("x", "-2", "2"), "2 ArcTan[2] + 2 ArcTan[8]/2 + 0",
             d="hard", src="derived", kind="skip"))
R.pop()
R.append(rec("(x^2 + 1)/(x^4 - x^2 + 1)", ("x", "-1", "1"), "Pi", pts=["0"], d="hard",
             src="derived: = (1/(1 + (x - 1/x)^2)) (1 + 1/x^2); u = x - 1/x maps (0, 1] onto (-oo, 0]: each half is Pi/2"))
R.append(rec("Sec[x]^2/(1 + Tan[x]^2)", ("x", "0", "3"), "3", pts=["Pi/2"], d="medium",
             src="identity: the integrand is 1 away from Pi/2 (removable)"))
R.append(rec("Tan[x]^2", ("x", "0", "Pi"), DIVERGENT, d="hard", src="Tan[x] - x would give -Pi; double pole at Pi/2"))
R.append(rec("1/(1 + Tan[x])", ("x", "0", "Pi"), DIVERGENT, d="hard",
             src="simple pole at 3 Pi/4 (King's x -> Pi - x would give Pi/2)"))
R.append(rec("1/x^3", ("x", "-1", "1"), DIVERGENT, d="medium", src="odd, but not integrable at 0"))
R.append(rec("Exp[1/x]/x^2", ("x", "-1", "1"), DIVERGENT, d="hard", src="-Exp[1/x] blows up as x -> 0+"))
R.append(rec("Exp[1/x]/x^2", ("x", "-1", "0"), "1/E", d="medium", src="-Exp[1/x] -> 0 as x -> 0-"))
R.append(rec("Exp[-1/x^2]/x^2", ("x", "-1", "1"), "Sqrt[Pi] Erfc[1]", pts=["0"], d="medium",
             src="derived: u = 1/x, 2 int_1^oo E^(-u^2)"))
# --------------------------------------------------- absolute values hidden in radicals
R.append(rec("Sqrt[1 - Cos[x]]", ("x", "0", "2 Pi"), "4 Sqrt[2]", d="medium", src="Sqrt[2] |Sin[x/2]|"))
R.append(rec("Sqrt[1 + Cos[2 x]]", ("x", "0", "Pi"), "2 Sqrt[2]", pts=["Pi/2"], d="medium", src="Sqrt[2] |Cos[x]|"))
R.append(rec("Sqrt[1 - Sin[2 x]]", ("x", "0", "Pi"), "2 Sqrt[2]", pts=["Pi/4"], d="medium", src="|Sin[x] - Cos[x]|"))
R.append(rec("Sqrt[1 + Sin[x]]", ("x", "0", "2 Pi"), "4 Sqrt[2]", pts=["3 Pi/2"], d="medium",
             src="|Sin[x/2] + Cos[x/2]|"))
R.append(rec("Sqrt[(1 - Cos[2 x])/2]", ("x", "0", "2 Pi"), "4", pts=["Pi"], d="medium", src="|Sin[x]|"))
R.append(rec("Sqrt[x^2]", ("x", "-1", "2"), "5/2", pts=["0"], d="easy"))
R.append(rec("(x^2)^(1/3)", ("x", "-1", "8"), "99/5", pts=["0"], d="medium"))
R.append(rec("Log[x^2]", ("x", "-1", "2"), "4 Log[2] - 6", pts=["0"], d="medium", src="2 Log|x|, not 2 Log[x]"))
R.append(rec("Sqrt[Tan[x]^2]", ("x", "-1", "1"), "-2 Log[Cos[1]]", pts=["0"], d="medium"))
R.append(rec("x Sqrt[x^2]", ("x", "-1", "2"), "7/3", pts=["0"], d="medium", src="x |x|: -1/3 + 8/3"))
R.append(rec("ArcTan[Tan[x]]", ("x", "0", "Pi"), "0", pts=["Pi/2"], d="hard", src="sawtooth x, x - Pi"))
R.append(rec("ArcSin[Sin[x]]", ("x", "0", "Pi"), "Pi^2/4", pts=["Pi/2"], d="hard", src="tent"))
R.append(rec("ArcCos[Cos[x]]", ("x", "0", "2 Pi"), "Pi^2", pts=["Pi"], d="hard", src="tent"))
R.append(rec("ArcTan[1/x]", ("x", "-1", "1"), "0", pts=["0"], d="medium", src="odd, jump at 0"))
R.append(rec("x ArcTan[1/x]", ("x", "-1", "1"), "1", pts=["0"], d="hard",
             src="derived: even; ArcTan[1/x] = Pi/2 - ArcTan[x] for x > 0"))
R.append(rec("ArcTan[1/x]", ("x", "-1", "2"), "ArcTan[1/2] + Log[5]/2 - Log[2]/2 + Pi/4 - Log[2]/2 - Pi/4 + Pi/4 - Pi/4",
             d="hard", src="derived", kind="skip"))
R.pop()
# ------------------------------------------- complex on part of the range (principal branches)
R.append(rec("1/Sqrt[x]", ("x", "-1", "1"), "2 - 2 I", pts=["0"], d="hard", src="(-u)^(-1/2) = -I u^(-1/2)"))
R.append(rec("Log[Sin[x]]", ("x", "0", "2 Pi"), "-2 Pi Log[2] + I Pi^2", pts=["Pi"], d="hard",
             src="Log of a negative number: Log|.| + I Pi on (Pi, 2 Pi)"))
R.append(rec("Sqrt[Sin[x]]", ("x", "0", "2 Pi"), "(1 + I) Beta[3/4, 1/2]", pts=["Pi"], d="hard",
             src="Sqrt of a negative number: I Sqrt|.| on (Pi, 2 Pi); int_0^Pi Sqrt[Sin] = Beta[3/4, 1/2]"))
R.append(rec("x^(1/3)", ("x", "-1", "1"), "(3/4) (1 + Exp[I Pi/3])", pts=["0"], d="hard", src="principal branch"))
R.append(rec("x/Sqrt[x^2 - 1]", ("x", "-2", "2"), "0", pts=["-1", "1"], d="hard",
             src="odd; Sqrt[x^2 - 1] is I Sqrt[1 - x^2] (even) inside (-1, 1)"))
R.append(rec("Log[x - 2]", ("x", "0", "1"), "Log[2] - 1 + I Pi - Log[2] + 2 Log[2] - Log[2]", d="hard",
             src="derived: int_0^1 (Log[2 - x] + I Pi) dx = 2 Log[2] - 1 + I Pi - Log[2]... checked numerically",
             kind="skip"))
R.pop()
R.append(rec("Log[x - 2]", ("x", "0", "1"), "2 Log[2] - 1 + I Pi", d="hard",
             src="derived: Log[x - 2] = Log[2 - x] + I Pi; int_0^1 Log[2 - x] = 2 Log[2] - 1"))
R.append(rec("Sqrt[x^2 - 1]", ("x", "0", "1"), "I Pi/4", d="medium", src="I Sqrt[1 - x^2]"))
# ------------------------------------- parameters with no Assumptions, sampled on both signs
R.append(rec("1/(x^2 + a^2)", ("x", "-Infinity", "Infinity"), "Pi/Abs[a]", samples=[{"a": "2"}, {"a": "-3"}],
             d="hard", src="classical"))
R.append(rec("Sin[a x]/x", ("x", "0", "Infinity"), "Pi Sign[a]/2", samples=[{"a": "2"}, {"a": "-1"}], osc="1",
             d="hard"))
R.append(rec("Exp[-a^2 x^2]", ("x", "-Infinity", "Infinity"), "Sqrt[Pi]/Abs[a]", samples=[{"a": "2"}, {"a": "-3"}],
             d="hard"))
R.append(rec("Abs[x - a]", ("x", "0", "1"), "Piecewise[{{1/2 - a, a <= 0}, {a^2 - a + 1/2, 0 < a < 1}}, a - 1/2]",
             samples=[{"a": "-1"}, {"a": "1/3"}, {"a": "2"}], pts=[], d="hard"))
R.append(rec("Sqrt[a^2 - x^2]", ("x", "-a", "a"), "Pi a Abs[a]/2", samples=[{"a": "2"}, {"a": "-2"}], d="hard",
             src="derived: reversed range for a < 0"))
R.append(rec("1/(x - a)", ("x", "0", "1"), "Log[Abs[1 - a]/Abs[a]]", samples=[{"a": "2"}, {"a": "-1"}], d="hard",
             src="the pole a lies outside [0, 1] at both samples"))
R.append(rec("Log[x^2 + a^2]", ("x", "0", "1"), "Log[1 + a^2] - 2 + 2 Abs[a] ArcTan[1/Abs[a]]",
             samples=[{"a": "1"}, {"a": "-2"}], d="hard"))
R.append(rec("1/Sqrt[x^2 + a^2]", ("x", "0", "1"), "ArcSinh[1/Abs[a]]", samples=[{"a": "2"}, {"a": "-1/2"}],
             d="hard"))
R.append(rec("x/(x^2 + a)^2", ("x", "0", "1"), "1/(2 a) - 1/(2 (1 + a))", samples=[{"a": "1"}, {"a": "-2"}],
             d="hard", src="x^2 + a has no zero in [0, 1] at either sample"))
R.append(rec("1/(1 + a Cos[x])", ("x", "0", "2 Pi"), "2 Pi/Sqrt[1 - a^2]", samples=[{"a": "1/2"}, {"a": "-1/2"}],
             d="hard"))
R.append(rec("1/(a + Cos[x])", ("x", "0", "2 Pi"), "2 Pi Sign[a]/Sqrt[a^2 - 1]", samples=[{"a": "2"}, {"a": "-2"}],
             d="hard", src="negative for a < -1"))
R.append(rec("1/(x^2 + 2 x Cos[t] + 1)", ("x", "0", "Infinity"), "t/Sin[t]", samples=[{"t": "1"}, {"t": "5/2"}],
             d="hard", src="GR 3.252.1 (0 < t < Pi at both samples)"))
R.append(rec("Exp[-a x] Sin[x]", ("x", "0", "Infinity"), "1/(1 + a^2)", samples=[{"a": "1"}, {"a": "1/3"}],
             d="medium", src="Laplace transform (samples inside a > 0)"))
R.append(rec("x^n", ("x", "0", "1"), "1/(n + 1)", samples=[{"n": "2"}, {"n": "-1/2"}], d="medium"))
R.append(rec("Cos[a x]/(1 + x^2)", ("x", "-Infinity", "Infinity"), "Pi Exp[-Abs[a]]", samples=[{"a": "1"}, {"a": "-2"}],
             osc="1", d="hard"))
R.append(rec("1/(1 + x^2)", ("x", "a", "b"), "ArcTan[b] - ArcTan[a]", samples=[{"a": "-2", "b": "3"}, {"a": "1", "b": "-1"}],
             d="medium"))
R.append(rec("1/x", ("x", "a", "b"), "Log[b/a]", samples=[{"a": "1", "b": "3"}, {"a": "-3", "b": "-1"}], d="hard",
             src="Log[b/a] (not Log[b] - Log[a]) holds for a, b of one sign"))

RECORDS = R
