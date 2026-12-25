"""Iterated definite integrals (2 and 3 variables; constant and variable limits;
the first iterator is the outermost)."""
from spec import rec

FAMILY = "multiple"
PREFIX = "mul"
TITLE = "iterated (multiple) definite integrals"
ORDER = 14

R = []
X, Y, Z = ("x", "0", "1"), ("y", "0", "1"), ("z", "0", "1")
XI, YI = ("x", "0", "Infinity"), ("y", "0", "Infinity")

R.append(rec("x y", [X, Y], "1/4", d="easy"))
R.append(rec("(x + y)^2", [X, Y], "7/6", d="easy"))
R.append(rec("Exp[x + y]", [X, Y], "(E - 1)^2", d="easy"))
R.append(rec("1/(1 - x y)", [X, Y], "Pi^2/6", d="medium", src="classical (Beukers)"))
R.append(rec("1/(1 + x y)", [X, Y], "Pi^2/12", d="medium", src="classical"))
R.append(rec("1/(1 + x^2 y^2)", [X, Y], "Catalan", d="hard", src="classical: int_0^1 ArcTan[x]/x"))
R.append(rec("-Log[x y]/(1 - x y)", [X, Y], "2 Zeta[3]", d="hard", src="Beukers"))
R.append(rec("1/(1 + x + y)", [X, Y], "3 Log[3] - 4 Log[2]", d="medium"))
R.append(rec("Max[x, y]", [X, Y], "2/3", d="medium"))
R.append(rec("Abs[x - y]", [X, Y], "1/3", d="medium"))
R.append(rec("Sqrt[x^2 + y^2]", [X, Y], "(Sqrt[2] + ArcSinh[1])/3", d="hard", src="classical: mean distance to a corner"))
R.append(rec("x^y", [X, Y], "Log[2]", d="hard", src="derived: inner y integral (x - 1)/Log[x]"))
R.append(rec("1/(1 - x y)^2", [X, ("y", "0", "1/2")], "Log[2]", d="medium",
             src="derived: inner y gives 1/(2 (1 - x/2)) ... = Log[2]"))
R.append(rec("x y", [X, ("y", "0", "x")], "1/8", d="easy"))
R.append(rec("Exp[y/x]", [X, ("y", "0", "x")], "(E - 1)/2", d="medium"))
R.append(rec("Sin[x]/x", [("y", "0", "Pi"), ("x", "y", "Pi")], "2", d="hard",
             src="derived: swap the order: int_0^Pi Sin[x] dx"))
R.append(rec("Exp[-x^2]", [("y", "0", "1"), ("x", "y", "1")], "(1 - 1/E)/2", d="hard",
             src="derived: swap the order"))
R.append(rec("1", [("x", "-1", "1"), ("y", "-Sqrt[1 - x^2]", "Sqrt[1 - x^2]")], "Pi", d="medium"))
R.append(rec("x^2 + y^2", [("x", "-1", "1"), ("y", "-Sqrt[1 - x^2]", "Sqrt[1 - x^2]")], "Pi/2", d="hard"))
R.append(rec("Exp[-(x^2 + y^2)]", [("x", "-1", "1"), ("y", "-Sqrt[1 - x^2]", "Sqrt[1 - x^2]")], "Pi (1 - 1/E)",
             d="hard"))
R.append(rec("Exp[-(x^2 + y^2)]", [XI, YI], "Pi/4", d="medium"))
R.append(rec("1/(1 + x^2 + y^2)^2", [XI, YI], "Pi/4", d="hard", src="polar coordinates"))
R.append(rec("Exp[-x - y]/(x + y)", [("x", "0", "Infinity"), ("y", "0", "Infinity")], "1", d="hard",
             src="derived: u = x + y gives int_0^oo E^-u du"))
R.append(rec("Exp[-x - 2 y]", [XI, YI], "1/2", d="easy"))
R.append(rec("x y z", [X, Y, Z], "1/8", d="easy"))
R.append(rec("Exp[x + y + z]", [X, Y, Z], "(E - 1)^3", d="easy"))
R.append(rec("(x + y + z)^2", [X, Y, Z], "5/2", d="medium"))
R.append(rec("1/(1 - x y z)", [X, Y, Z], "Zeta[3]", d="hard", src="Beukers"))
R.append(rec("1", [X, ("y", "0", "1 - x"), ("z", "0", "1 - x - y")], "1/6", d="easy"))
R.append(rec("x y z", [X, ("y", "0", "1 - x"), ("z", "0", "1 - x - y")], "1/720", d="medium"))
R.append(rec("1/(1 + x y)^2", [X, Y], "Log[2]", d="medium", src="derived: inner 1/(1 + x)"))
R.append(rec("Cos[x y]", [X, ("y", "0", "Pi/2")], "SinIntegral[Pi/2]", d="medium",
             src="derived: inner y gives Sin[Pi x/2]/x"))
R.append(rec("x/(1 + x^2 y^2)", [X, ("y", "0", "1")], "Pi/4 - Log[2]/2", d="medium",
             src="derived: inner y gives ArcTan[x]; int_0^1 ArcTan = Pi/4 - Log[2]/2"))
R.append(rec("y Exp[-x y]", [XI, ("y", "1", "2")], "1", d="medium",
             src="derived: Fubini (positive integrand): int_1^2 int_0^oo y E^(-x y) dx dy = 1"))

RECORDS = R
