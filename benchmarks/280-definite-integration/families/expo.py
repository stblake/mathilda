"""Exponential x power: Gamma integrals, Gaussian moments, completed squares,
E^(-a x^2 - b/x^2), stretched exponentials, Bose/Fermi integrals (Zeta and eta
values), logarithmic moments (EulerGamma), error-function integrals, Laplace
transforms at a number and at a symbolic s > 0, Frullani-type and Gumbel
integrals, and divergent cases."""
from spec import DIVERGENT, rec

FAMILY = "expo"
PREFIX = "exp"
TITLE = "exponential, Gaussian, error-function and Laplace-transform integrals"
ORDER = 4

R = []
H = ("x", "0", "Infinity")
L = ("x", "-Infinity", "Infinity")
U = ("x", "0", "1")

# ------------------------------------------------------------ Gamma integrals
R.append(rec("x^5 Exp[-x]", H, "120", d="easy", src="Gamma[6]"))
R.append(rec("x^10 Exp[-x]", H, "3628800", d="easy", src="Gamma[11]"))
R.append(rec("x^5 Exp[-2 x]", H, "15/8", d="easy", src="5!/2^6"))
R.append(rec("x^(3/2) Exp[-x]", H, "3 Sqrt[Pi]/4", d="easy", src="Gamma[5/2]"))
R.append(rec("x^(-1/3) Exp[-x]", H, "Gamma[2/3]", d="medium", src="Gamma[2/3]"))
R.append(rec("x^(7/3) Exp[-3 x]", H, "Gamma[10/3]/3^(10/3)", d="medium", src="GR 3.381.4"))
R.append(rec("x^(s - 1) Exp[-a x]", H, "Gamma[s]/a^s", assum="s > 0 && a > 0",
             samples=[{"s": "5/2", "a": "3"}, {"s": "1/3", "a": "1/2"}], d="medium", src="GR 3.381.4"))
R.append(rec("x^n Exp[-a x]", H, "n!/a^(n + 1)", assum="Element[n, Integers] && n >= 0 && a > 0",
             samples=[{"n": "4", "a": "2"}, {"n": "7", "a": "1/3"}], d="medium", src="GR 3.351.3"))
R.append(rec("(x^3 - 2 x + 1) Exp[-x/2]", H, "90", d="easy",
             src="derived: 3! 2^4 - 2 (1!) 2^2 + 2 = 96 - 8 + 2"))
R.append(rec("x^2 Exp[-x]", U, "2 - 5/E", d="easy"))
R.append(rec("x Exp[x]", U, "1", d="easy"))
R.append(rec("x^4 Exp[-x]", ("x", "1", "Infinity"), "65/E", d="easy", src="e^-1 (1 + 4 + 12 + 24 + 24)"))
R.append(rec("Exp[-x]/(1 + x)", H, "E ExpIntegralE[1, 1]", d="medium", src="u = 1 + x"))
R.append(rec("Exp[-x]/x", ("x", "1", "Infinity"), "ExpIntegralE[1, 1]", d="easy", src="definition of E1"))
R.append(rec("Exp[-x] x^(-1/2)/(1 + x)", H, "Pi E Erfc[1]", d="hard",
             src="GR 3.363.2 type: int_0^oo x^(-1/2) E^(-x)/(x + b) = Pi E^b Erfc[Sqrt[b]]/Sqrt[b]"))

# ------------------------------------------------------------ Gaussian moments
R.append(rec("Exp[-x^2]", L, "Sqrt[Pi]", d="easy"))
R.append(rec("x^2 Exp[-x^2]", L, "Sqrt[Pi]/2", d="easy"))
R.append(rec("x^4 Exp[-x^2]", L, "3 Sqrt[Pi]/4", d="easy"))
R.append(rec("x^10 Exp[-x^2]", L, "945 Sqrt[Pi]/32", d="medium", src="Gamma[11/2]"))
R.append(rec("x^3 Exp[-x^2]", H, "1/2", d="easy"))
R.append(rec("x^(1/3) Exp[-x^2]", H, "Gamma[2/3]/2", d="medium", src="u = x^2"))
R.append(rec("x^(2 n) Exp[-x^2]", L, "(2 n)! Sqrt[Pi]/(4^n n!)", assum="Element[n, Integers] && n >= 0",
             samples=[{"n": "3"}, {"n": "6"}], d="hard", src="Gamma[n + 1/2]"))
R.append(rec("x^2 Exp[-a x^2]", L, "Sqrt[Pi]/(2 a^(3/2))", assum="a > 0", samples=[{"a": "2"}, {"a": "1/5"}],
             d="medium"))
R.append(rec("Exp[-x^2]", U, "Sqrt[Pi] Erf[1]/2", d="easy"))
R.append(rec("Exp[x^2]", U, "Sqrt[Pi] Erfi[1]/2", d="medium"))
R.append(rec("x^3 Exp[x^2]", U, "1/2", d="easy", src="u = x^2"))
R.append(rec("Exp[-(x - 3)^2/8]", L, "2 Sqrt[2 Pi]", d="easy"))
R.append(rec("Exp[-x^2 - x]", L, "Sqrt[Pi] Exp[1/4]", d="easy", src="completed square"))
R.append(rec("Exp[-2 x^2 + 3 x]", L, "Sqrt[Pi/2] Exp[9/8]", d="medium", src="completed square"))
R.append(rec("Exp[-a x^2 - b x]", L, "Sqrt[Pi/a] Exp[b^2/(4 a)]", assum="a > 0 && Element[b, Reals]",
             samples=[{"a": "2", "b": "3"}, {"a": "1/3", "b": "-1"}], d="medium", src="GR 3.323.2"))
R.append(rec("Exp[-x^2 - 2 x]", H, "Sqrt[Pi] E Erfc[1]/2", d="medium", src="completed square on the half line"))
R.append(rec("x Exp[-x^2 + x]", L, "Sqrt[Pi] Exp[1/4]/2", d="medium", src="completed square, mean 1/2"))
R.append(rec("Exp[-x^2] Cosh[x]", L, "Sqrt[Pi] Exp[1/4]", d="easy"))
R.append(rec("Exp[-x^2 - 1/x^2]", H, "Sqrt[Pi] Exp[-2]/2", d="medium", src="GR 3.325"))
R.append(rec("Exp[-a x^2 - b/x^2]", H, "Sqrt[Pi/a] Exp[-2 Sqrt[a b]]/2", assum="a > 0 && b > 0",
             samples=[{"a": "2", "b": "3"}, {"a": "1/3", "b": "1/2"}], d="hard", src="GR 3.325"))
R.append(rec("Exp[-x - 1/x]", H, "2 BesselK[1, 2]", d="hard", src="GR 3.471.9: 2 Sqrt[b/a] K_1(2 Sqrt[a b])"))
R.append(rec("Exp[-x - 1/x]/Sqrt[x]", H, "Sqrt[Pi] Exp[-2]", d="hard", src="GR 3.471.9 with nu = 1/2"))

# ------------------------------------------------------------ stretched exponentials
R.append(rec("Exp[-x^3]", H, "Gamma[4/3]", d="easy", src="Gamma[1 + 1/n]"))
R.append(rec("Exp[-x^4]", H, "Gamma[5/4]", d="easy", src="Gamma[1 + 1/n]"))
R.append(rec("Exp[-Sqrt[x]]", H, "2", d="easy"))
R.append(rec("Exp[-x^(1/3)]", H, "6", d="easy"))
R.append(rec("x Exp[-x^3]", H, "Gamma[2/3]/3", d="medium"))
R.append(rec("Exp[-x^n]", H, "Gamma[1 + 1/n]", assum="n > 0", samples=[{"n": "5"}, {"n": "2/3"}], d="hard",
             src="GR 3.326.1"))
R.append(rec("x^(m - 1) Exp[-x^n]", H, "Gamma[m/n]/n", assum="m > 0 && n > 0",
             samples=[{"m": "2", "n": "3"}, {"m": "1/2", "n": "5/2"}], d="hard", src="GR 3.326.2"))

# ------------------------------------------------------------ Bose / Fermi
R.append(rec("x/(Exp[x] - 1)", H, "Pi^2/6", d="easy", src="Gamma[2] Zeta[2]"))
R.append(rec("x^2/(Exp[x] - 1)", H, "2 Zeta[3]", d="medium", src="Gamma[3] Zeta[3]"))
R.append(rec("x^3/(Exp[x] - 1)", H, "Pi^4/15", d="easy", src="Planck"))
R.append(rec("x^5/(Exp[x] - 1)", H, "8 Pi^6/63", d="medium", src="120 Zeta[6]"))
R.append(rec("Sqrt[x]/(Exp[x] - 1)", H, "Sqrt[Pi] Zeta[3/2]/2", d="hard", src="Gamma[3/2] Zeta[3/2]"))
R.append(rec("x/(Exp[x] + 1)", H, "Pi^2/12", d="easy", src="Gamma[2] eta(2)"))
R.append(rec("x^2/(Exp[x] + 1)", H, "3 Zeta[3]/2", d="medium", src="Gamma[3] eta(3)"))
R.append(rec("x^3/(Exp[x] + 1)", H, "7 Pi^4/120", d="medium", src="Gamma[4] eta(4)"))
R.append(rec("x^(s - 1)/(Exp[x] - 1)", H, "Gamma[s] Zeta[s]", assum="s > 1",
             samples=[{"s": "5/2"}, {"s": "4"}, {"s": "3/2"}], d="hard", src="GR 3.411.1"))
R.append(rec("x^(s - 1)/(Exp[x] + 1)", H, "Gamma[s] (1 - 2^(1 - s)) Zeta[s]", assum="s > 0",
             samples=[{"s": "1/2"}, {"s": "3"}], d="hard", src="GR 3.411.3",
             note="at s = 1 the formula is Log[2] by continuity; samples avoid it"))
R.append(rec("x/(Exp[2 Pi x] - 1)", H, "1/24", d="medium", src="Gamma[2] Zeta[2]/(2 Pi)^2"))
R.append(rec("x^3/(Exp[a x] - 1)", H, "Pi^4/(15 a^4)", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}],
             d="medium"))
R.append(rec("1/(Exp[x] + 1)", H, "Log[2]", d="easy"))
R.append(rec("x Exp[-x]/(1 + Exp[-x])^2", L, "0", d="medium", src="odd integrand (logistic density times x)"))
R.append(rec("x^2 Exp[x]/(Exp[x] + 1)^2", L, "Pi^2/3", d="hard", src="variance of the logistic distribution"))

# ------------------------------------------------------------ logarithmic moments
R.append(rec("Exp[-x] Log[x]", H, "-EulerGamma", d="medium", src="Gamma'[1]"))
R.append(rec("Exp[-x] Log[x]^2", H, "EulerGamma^2 + Pi^2/6", d="hard", src="Gamma''[1]"))
R.append(rec("x Exp[-x] Log[x]", H, "1 - EulerGamma", d="medium", src="Gamma'[2] = Gamma[2] PolyGamma[2]"))
R.append(rec("Exp[-x^2] Log[x]", H, "-Sqrt[Pi] (EulerGamma + 2 Log[2])/4", d="hard", src="GR 4.333"))
R.append(rec("Exp[-x] Log[x]/Sqrt[x]", H, "-Sqrt[Pi] (EulerGamma + 2 Log[2])", d="hard",
             src="Gamma'[1/2] = Sqrt[Pi] PolyGamma[1/2]"))
R.append(rec("x^(s - 1) Exp[-x] Log[x]", H, "Gamma[s] PolyGamma[s]", assum="s > 0",
             samples=[{"s": "3"}, {"s": "1/4"}], d="hard", src="d/ds Gamma[s]"))
# Gumbel-type, truncated at 0 (the doubly exponential tail at +oo hangs the mpmath oracle)
G0 = ("x", "-Infinity", "0")
R.append(rec("Exp[x - Exp[x]]", G0, "1 - 1/E", d="medium", src="u = E^x gives int_0^1 E^-u"))
R.append(rec("x Exp[x - Exp[x]]", G0, "-EulerGamma - ExpIntegralE[1, 1]", d="hard",
             src="u = E^x gives int_0^1 Log[u] E^-u = -EulerGamma - E1(1)"))
R.append(rec("Exp[2 x - Exp[x]]", G0, "1 - 2/E", d="medium", src="u = E^x gives int_0^1 u E^-u"))

# ------------------------------------------------------------ Frullani-type
R.append(rec("(Exp[-x] - Exp[-3 x])/x", H, "Log[3]", d="easy", src="Frullani"))
R.append(rec("(Exp[-x^2] - Exp[-2 x^2])/x", H, "Log[2]/2", d="medium", src="Frullani in x^2"))
R.append(rec("(Exp[-x] - Exp[-x^2])/x", H, "-EulerGamma/2", d="hard",
             src="GR 3.469.3 type: int (E^-x^a - E^-x^b)/x = EulerGamma (a - b)/(a b)"))
R.append(rec("(Exp[-x] - 1/(1 + x))/x", H, "-EulerGamma", d="hard", src="classical (GR 3.427.2)"))
R.append(rec("(1/(1 + x^2) - Exp[-x])/x", H, "EulerGamma", d="hard", src="classical (GR 3.427.1 type)"))
R.append(rec("(Exp[-x] - Cos[x])/x", H, "0", osc="1", d="hard", src="GR 3.951 type: both give -EulerGamma - Log"))
R.append(rec("(1 - Exp[-x])/x", H, DIVERGENT, d="easy", src="1/x at infinity"))

# ------------------------------------------------------------ error functions
R.append(rec("Erfc[x]", H, "1/Sqrt[Pi]", d="easy"))
R.append(rec("x Erfc[x]", H, "1/4", d="medium", src="GR 6.281: Gamma[(n+2)/2]/((n+1) Sqrt[Pi])"))
R.append(rec("x^2 Erfc[x]", H, "1/(3 Sqrt[Pi])", d="medium", src="GR 6.281"))
R.append(rec("Erfc[x]^2", H, "(2 - Sqrt[2])/Sqrt[Pi]", d="hard", src="classical"))
R.append(rec("Erfc[a x]", H, "1/(a Sqrt[Pi])", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}], d="medium"))
R.append(rec("Erfc[Sqrt[x]]", H, "1/2", d="medium"))
R.append(rec("Exp[-x] Erf[x]", H, "Exp[1/4] Erfc[1/2]", d="hard", src="GR 6.282.1"))
R.append(rec("Exp[-x^2] Erf[x]", H, "Sqrt[Pi]/4", d="medium", src="(d/dx) Erf[x]^2"))
R.append(rec("Exp[-x^2] Erf[2 x]", H, "ArcTan[2]/Sqrt[Pi]", d="hard", src="GR 6.287 type: ArcTan[a]/Sqrt[Pi]"))
R.append(rec("Exp[-x^2] Erfc[x]", H, "Sqrt[Pi]/4", d="medium"))
R.append(rec("Erf[x]", U, "Erf[1] + (1/E - 1)/Sqrt[Pi]", d="easy", src="x Erf[x] + E^-x^2/Sqrt[Pi]"))
R.append(rec("Erf[x]/x^2", H, DIVERGENT, d="medium", src="Erf[x] ~ 2x/Sqrt[Pi] at the origin"))

# ------------------------------------------------------------ Laplace transforms, numeric s
R.append(rec("Exp[-2 x] Sin[3 x]", H, "3/13", d="easy", src="b/(s^2 + b^2)"))
R.append(rec("Exp[-x] Cos[x]", H, "1/2", d="easy"))
R.append(rec("Exp[-3 x] Sinh[2 x]", H, "2/5", d="easy"))
R.append(rec("Exp[-x] Cosh[x/2]", H, "4/3", d="easy"))
R.append(rec("Exp[-x] x Sin[x]", H, "1/2", d="easy", src="2 s/(s^2 + 1)^2"))
R.append(rec("Exp[-x] x^3 Cos[x]", H, "-3/2", d="medium", src="Re 6/(s - I)^4"))
R.append(rec("Exp[-x] x^5 Sin[x]", H, "-15", d="medium", src="Im 120/(s - I)^6"))
R.append(rec("Exp[-x] Sin[x]^2", H, "2/5", d="easy", src="2/(s (s^2 + 4))"))
R.append(rec("Exp[-2 x] BesselJ[0, x]", H, "1/Sqrt[5]", d="medium", src="1/Sqrt[s^2 + 1]"))
R.append(rec("Exp[-2 x] BesselI[0, x]", H, "1/Sqrt[3]", d="medium", src="1/Sqrt[s^2 - 1]"))
R.append(rec("Exp[-x] BesselJ[1, x]/x", H, "Sqrt[2] - 1", d="hard", src="Sqrt[s^2 + 1] - s"))
R.append(rec("Exp[-x]/Sqrt[x]", H, "Sqrt[Pi]", d="easy"))
R.append(rec("Exp[-2 x] Sin[x]/x", H, "ArcTan[1/2]", d="medium", src="ArcCot[s]"))
R.append(rec("Exp[-2 x] (1 - Cos[x])/x", H, "Log[5/4]/2", d="hard", src="(1/2) Log[1 + 1/s^2]"))
R.append(rec("Exp[-x] (Sin[x]/x)^2", H, "ArcTan[2] - Log[5]/4", d="hard",
             src="Laplace of Sin^2/t^2: ArcTan[2/s] - (s/4) Log[1 + 4/s^2]"))
R.append(rec("Exp[-x] Erf[Sqrt[x]]", H, "1/Sqrt[2]", d="medium", src="1/(s Sqrt[s + 1])"))
R.append(rec("Exp[-x] Sin[Sqrt[x]]", H, "Sqrt[Pi] Exp[-1/4]/2", d="hard",
             src="Sqrt[Pi]/(2 s^(3/2)) E^(-1/(4 s))"))
R.append(rec("Exp[-x] Cos[Sqrt[x]]/Sqrt[x]", H, "Sqrt[Pi] Exp[-1/4]", d="hard", src="Sqrt[Pi/s] E^(-1/(4 s))"))
R.append(rec("Exp[-4 x] Erfc[1/(2 Sqrt[x])]", H, "Exp[-2]/4", d="hard", src="Laplace: E^(-a Sqrt[s])/s, a = 1"))
R.append(rec("Exp[-4 x - 1/(4 x)]/Sqrt[Pi x]", H, "Exp[-2]/2", d="hard", src="Laplace: E^(-Sqrt[s])/Sqrt[s]"))

# ------------------------------------------------------------ Laplace transforms, symbolic s
SS = [{"s": "2"}, {"s": "1/3"}]
R.append(rec("Exp[-s x] Sin[x]", H, "1/(s^2 + 1)", assum="s > 0", samples=SS, d="easy"))
R.append(rec("Exp[-s x] x^3", H, "6/s^4", assum="s > 0", samples=SS, d="easy"))
R.append(rec("Exp[-s x] Sinh[x]", H, "1/(s^2 - 1)", assum="s > 1", samples=[{"s": "2"}, {"s": "7/3"}], d="medium"))
R.append(rec("Exp[-s x] x Cos[x]", H, "(s^2 - 1)/(s^2 + 1)^2", assum="s > 0", samples=SS, d="medium"))
R.append(rec("Exp[-s x] Sin[x]^2", H, "2/(s (s^2 + 4))", assum="s > 0", samples=SS, d="medium"))
R.append(rec("Exp[-s x] BesselJ[0, x]", H, "1/Sqrt[s^2 + 1]", assum="s > 0", samples=SS, d="medium"))
R.append(rec("Exp[-s x]/Sqrt[x]", H, "Sqrt[Pi/s]", assum="s > 0", samples=SS, d="easy"))
R.append(rec("Exp[-s x] Sin[x]/x", H, "ArcCot[s]", assum="s > 0", samples=SS, d="medium"))
R.append(rec("Exp[-s x] Erf[Sqrt[x]]", H, "1/(s Sqrt[s + 1])", assum="s > 0", samples=SS, d="hard"))
R.append(rec("Exp[-s x] Erfc[1/(2 Sqrt[x])]", H, "Exp[-Sqrt[s]]/s", assum="s > 0", samples=SS, d="hard",
             src="Laplace table: Erfc[a/(2 Sqrt[t])] -> E^(-a Sqrt[s])/s"))
R.append(rec("Exp[-s x] x^(-1/2) Exp[-1/(4 x)]", H, "Sqrt[Pi/s] Exp[-Sqrt[s]]", assum="s > 0", samples=SS,
             d="hard", src="Laplace table: E^(-a^2/(4t))/Sqrt[Pi t] -> E^(-a Sqrt[s])/Sqrt[s]"))
R.append(rec("Exp[-s x] (Exp[-x] - Exp[-2 x])/x", H, "Log[(s + 2)/(s + 1)]", assum="s > 0", samples=SS, d="hard",
             src="Frullani shifted by s"))

# ------------------------------------------------------------ divergent
R.append(rec("x^(-2) Exp[-x]", H, DIVERGENT, d="easy"))
R.append(rec("x^(-3/2) Exp[-x]", H, DIVERGENT, d="easy"))
R.append(rec("Exp[x^2]", H, DIVERGENT, d="easy"))
R.append(rec("1/(Exp[x] - 1)", H, DIVERGENT, d="medium", src="1/x at the origin"))
R.append(rec("Exp[-Exp[x]]", L, DIVERGENT, d="hard", src="u = E^x gives int_0 E^-u/u"))
R.append(rec("Exp[-x] Log[x]/x", H, DIVERGENT, d="medium", src="Log[x]/x at the origin"))

RECORDS = R
