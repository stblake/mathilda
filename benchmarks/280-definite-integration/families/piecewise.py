"""Piecewise, Abs, Floor, Max/Min, Sign, UnitStep, Boole, Clip and Round integrands
on finite and infinite ranges.  Derivations are in the src strings."""
from spec import DIVERGENT, rec

FAMILY = "piecewise"
PREFIX = "pw"
TITLE = "piecewise and non-smooth integrands"
ORDER = 10

R = []
R.append(rec("Abs[x]", ("x", "-1", "2"), "5/2", pts=["0"], d="easy"))
R.append(rec("Abs[x^2 - 1]", ("x", "-2", "2"), "4", pts=["-1", "1"], d="easy"))
R.append(rec("Abs[x^3 - x]", ("x", "-2", "2"), "5", pts=["-1", "0", "1"], d="easy"))
R.append(rec("Abs[Sin[x]]", ("x", "0", "10 Pi"), "20", pts=[f"{k} Pi" for k in range(1, 10)], d="easy"))
R.append(rec("Abs[Cos[x]]", ("x", "0", "3 Pi/2"), "3", pts=["Pi/2"], d="easy"))
R.append(rec("Abs[Sin[x] - Cos[x]]", ("x", "0", "Pi"), "2 Sqrt[2]", pts=["Pi/4"], d="medium",
             src="derived: Sqrt[2] |Sin[x - Pi/4]|"))
R.append(rec("Abs[Log[x]]", ("x", "1/E", "E"), "2 - 2/E", pts=["1"], d="medium"))
R.append(rec("Abs[x - 1] Exp[-x]", ("x", "0", "Infinity"), "2/E", pts=["1"], d="medium",
             src="derived: antiderivative -x E^-x of (x-1) E^-x"))
R.append(rec("Abs[Sin[x]] Exp[-x]", ("x", "0", "Infinity"), "Coth[Pi/2]/2", d="hard",
             pts=[f"{k} Pi" for k in range(1, 6)], src="derived: geometric sum over periods", per="Pi"))
R.append(rec("Abs[x] Exp[-x^2]", ("x", "-Infinity", "Infinity"), "1", pts=["0"], d="easy"))
R.append(rec("Exp[-Abs[x]] Cos[x]", ("x", "-Infinity", "Infinity"), "1", pts=["0"], osc="1", d="medium",
             src="classical: 2 Re 1/(1 - I)"))
R.append(rec("Exp[-Abs[x - 2]]", ("x", "-Infinity", "Infinity"), "2", pts=["2"], d="easy"))
R.append(rec("Abs[x - a]", ("x", "0", "1"), "a^2/2 + (1 - a)^2/2", assum="0 < a < 1",
             samples=[{"a": "1/3"}, {"a": "4/5"}], d="medium"))
R.append(rec("Abs[x - a]", ("x", "0", "2 a"), "a^2", assum="a > 0", samples=[{"a": "1"}, {"a": "7/3"}], d="medium"))
R.append(rec("Floor[x]", ("x", "0", "5"), "10", pts=["1", "2", "3", "4"], d="easy"))
R.append(rec("Floor[x]^2", ("x", "0", "4"), "14", pts=["1", "2", "3"], d="easy"))
R.append(rec("Floor[x^2]", ("x", "0", "2"), "5 - Sqrt[2] - Sqrt[3]", pts=["1", "Sqrt[2]", "Sqrt[3]"], d="medium"))
R.append(rec("Floor[x] Exp[-x]", ("x", "0", "Infinity"), "1/(E - 1)", pts=["1", "2", "3", "4", "5"], d="hard",
             src="derived: (1 - 1/E) sum k E^-k", per="1"))
R.append(rec("Floor[x]/x^3", ("x", "1", "Infinity"), "Pi^2/12", pts=["2", "3", "4"], d="hard",
             src="derived: summation by parts gives Zeta[2]/2", per="1"))
R.append(rec("FractionalPart[x]/x^2", ("x", "1", "Infinity"), "1 - EulerGamma", pts=["2", "3", "4"], d="hard",
             src="classical", per="1"))
R.append(rec("Floor[1/x]", ("x", "0", "1"), DIVERGENT, d="hard", src="derived: sum 1/(k+1) diverges"))
R.append(rec("Floor[x] Sin[Pi x]", ("x", "0", "4"), "-4/Pi", pts=["1", "2", "3"], d="medium"))
R.append(rec("Ceiling[x]", ("x", "0", "3"), "6", pts=["1", "2"], d="easy"))
R.append(rec("Round[x]", ("x", "0", "3"), "9/2", pts=["1/2", "3/2", "5/2"], d="medium"))
R.append(rec("IntegerPart[x]", ("x", "-2", "2"), "0", pts=["-1", "0", "1"], d="medium",
             src="derived: -1 on (-2,-1), 0 on (-1,1), 1 on (1,2)"))
R.append(rec("Max[x, 1 - x]", ("x", "0", "1"), "3/4", pts=["1/2"], d="easy"))
R.append(rec("Min[x, x^2]", ("x", "0", "2"), "11/6", pts=["1"], d="easy"))
R.append(rec("Max[Sin[x], Cos[x]]", ("x", "0", "2 Pi"), "2 Sqrt[2]", pts=["Pi/4", "5 Pi/4"], d="medium"))
R.append(rec("Max[x^2, 1/2]", ("x", "-1", "1"), "2/3 + Sqrt[2]/3", pts=["-1/Sqrt[2]", "1/Sqrt[2]"], d="medium"))
R.append(rec("Min[1, 1/x^2]", ("x", "0", "Infinity"), "2", pts=["1"], d="medium"))
R.append(rec("Max[0, Sin[x]] Exp[-x]", ("x", "0", "Infinity"), "1/(2 (1 - Exp[-Pi]))",
             pts=[f"{k} Pi" for k in range(1, 6)], d="hard", src="derived: even periods only", per="2 Pi"))
R.append(rec("Max[x, a]", ("x", "0", "1"), "(1 + a^2)/2", assum="0 < a < 1",
             samples=[{"a": "1/3"}, {"a": "4/5"}], d="medium"))
R.append(rec("Min[x, a]", ("x", "0", "2 a"), "3 a^2/2", assum="a > 0", samples=[{"a": "1"}, {"a": "5/2"}], d="medium"))
R.append(rec("Max[Exp[-x], Exp[-2 x + 1]]", ("x", "0", "Infinity"), "Cosh[1]", pts=["1"], d="medium",
             src="derived: E^(1-2x) above E^-x for x < 1: (E - 1/E)/2 + 1/E"))
R.append(rec("Sign[x] Exp[-Abs[x]]", ("x", "-Infinity", "Infinity"), "0", pts=["0"], d="easy"))
R.append(rec("Sign[Sin[x]]", ("x", "0", "3 Pi"), "Pi", pts=["Pi", "2 Pi"], d="easy"))
R.append(rec("Sign[Sin[x]] Exp[-x]", ("x", "0", "Infinity"), "Tanh[Pi/2]",
             pts=[f"{k} Pi" for k in range(1, 6)], d="hard", src="derived: alternating geometric sum", per="Pi"))
R.append(rec("Sign[x - 1] x^2", ("x", "0", "2"), "2", pts=["1"], d="easy"))
R.append(rec("Sign[x] x", ("x", "-1", "1"), "1", pts=["0"], d="easy"))
R.append(rec("Sign[Cos[x]] Cos[x]", ("x", "0", "2 Pi"), "4", pts=["Pi/2", "3 Pi/2"], d="medium"))
R.append(rec("UnitStep[x - 1] Exp[-x]", ("x", "0", "Infinity"), "1/E", pts=["1"], d="easy"))
R.append(rec("HeavisideTheta[x - 1] x^2", ("x", "0", "2"), "7/3", pts=["1"], d="easy"))
R.append(rec("UnitStep[1 - x^2]", ("x", "-Infinity", "Infinity"), "2", pts=["-1", "1"], d="easy"))
R.append(rec("UnitStep[Cos[x]]", ("x", "0", "2 Pi"), "Pi", pts=["Pi/2", "3 Pi/2"], d="medium"))
R.append(rec("UnitStep[x - a] Exp[-x]", ("x", "0", "Infinity"), "Exp[-a]", assum="a > 0",
             samples=[{"a": "1"}, {"a": "5/2"}], d="medium"))
R.append(rec("HeavisideTheta[x] Exp[-x] Cos[x]", ("x", "-Infinity", "Infinity"), "1/2", pts=["0"], osc="1",
             d="medium"))
R.append(rec("Boole[x^2 < 2]", ("x", "0", "3"), "Sqrt[2]", pts=["Sqrt[2]"], d="easy"))
R.append(rec("Boole[Sin[x] > 1/2]", ("x", "0", "2 Pi"), "2 Pi/3", pts=["Pi/6", "5 Pi/6"], d="medium"))
R.append(rec("Boole[x^3 - 3 x + 1 > 0]", ("x", "-2", "2"),
             "2 + 4 Cos[4 Pi/9]", d="hard",
             pts=["-1.879385241571816768108218554", "0.3472963553338606977034332535", "1.532088886237956070404785301"],
             src="derived: roots 2 Cos[2 Pi/9], 2 Cos[4 Pi/9], 2 Cos[8 Pi/9] sum to 0",
             note="roots 2 Cos[2 Pi/9], 2 Cos[4 Pi/9], 2 Cos[8 Pi/9]"))
R.append(rec("Piecewise[{{x, x < 1}, {2 - x, x >= 1}}]", ("x", "0", "2"), "1", pts=["1"], d="easy"))
R.append(rec("Piecewise[{{x^2, x < 0}, {Sin[x], 0 <= x < Pi}}, 0]", ("x", "-1", "5"), "7/3", pts=["0", "Pi"],
             d="medium"))
R.append(rec("Piecewise[{{Exp[x], x < 0}, {Exp[-2 x], x >= 0}}]", ("x", "-Infinity", "Infinity"), "3/2", pts=["0"],
             d="medium"))
R.append(rec("Piecewise[{{1/Sqrt[x], 0 < x < 1}, {1/x^2, x >= 1}}]", ("x", "0", "Infinity"), "3", pts=["1"],
             d="medium"))
R.append(rec("Piecewise[{{Log[x], x < 1}, {-Log[x]/x^2, x > 1}}]", ("x", "0", "Infinity"), "-2", pts=["1"],
             d="medium", src="derived: int_0^1 Log = -1, int_1^oo Log/x^2 = 1"))
R.append(rec("Piecewise[{{Cos[x], Abs[x] < Pi/2}}, 0] Exp[-x^2]", ("x", "-Infinity", "Infinity"),
             "Sqrt[Pi] Exp[-1/4] Re[Erf[Pi/2 + I/2]]", pts=["-Pi/2", "Pi/2"], d="hard",
             src="derived: Re of the truncated Gaussian Fourier integral"))
R.append(rec("Clip[x, {-1, 1}]", ("x", "-2", "3"), "1", pts=["-1", "1"], d="easy"))
R.append(rec("Clip[Sin[x], {-1/2, 1/2}]", ("x", "0", "Pi"), "Pi/3 + 2 - Sqrt[3]", pts=["Pi/6", "5 Pi/6"],
             d="medium", src="derived: 2 (1 - Cos[Pi/6]) + (1/2) (2 Pi/3)"))
R.append(rec("Ramp[x - 1] Exp[-x]", ("x", "0", "Infinity"), "1/E", pts=["1"], d="easy"))
R.append(rec("Abs[x - 1/2] Log[x]", ("x", "0", "1"), "-1/8 - Log[2]/4", pts=["1/2"], d="hard",
             src="derived: antiderivatives of (x - 1/2) Log[x]"))
R.append(rec("Floor[Exp[x]]", ("x", "0", "Log[5]"), "4 Log[5] - Log[24]", pts=["Log[2]", "Log[3]", "Log[4]"],
             d="hard", src="derived: sum k (Log[k+1] - Log[k]), k = 1..4"))
R.append(rec("Floor[x] Floor[2 x]", ("x", "0", "2"), "5/2", pts=["1/2", "1", "3/2"], d="medium",
             src="derived: 0 on (0,1), 2 on (1,3/2), 3 on (3/2,2)"))
R.append(rec("Abs[Sin[x]]/x^2", ("x", "1", "Infinity"),
             "Sin[1] - CosIntegral[1] + 2 Sum[(-1)^k ..]", d="hard", src="derived", kind="skip"))
R.pop()  # (placeholder removed: no closed form)
R.append(rec("Abs[x]^(1/2)", ("x", "-1", "4"), "2/3 + 16/3", pts=["0"], d="easy"))
R.append(rec("Abs[x - 1]^(-1/2)", ("x", "0", "5"), "2 + 4", pts=["1"], d="medium"))
R.append(rec("Max[Abs[x], Abs[x - 1]]", ("x", "-1", "2"), "15/4", pts=["1/2"], d="medium",
             src="derived: |x - 1| left of 1/2, |x| right of it"))
R.append(rec("Abs[Abs[x] - 1]", ("x", "-2", "2"), "2", pts=["-1", "0", "1"], d="easy"))
R.append(rec("Abs[Cos[x]]^3", ("x", "0", "2 Pi"), "8/3", pts=["Pi/2", "3 Pi/2"], d="medium"))
R.append(rec("Sqrt[1 - Abs[x]]", ("x", "-1", "1"), "4/3", pts=["0"], d="easy"))
R.append(rec("UnitStep[Sin[x]] Sin[x]", ("x", "0", "4 Pi"), "4", pts=["Pi", "2 Pi", "3 Pi"], d="medium"))

RECORDS = R
