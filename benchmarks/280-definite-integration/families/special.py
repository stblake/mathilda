"""Special-function integrands: Bessel (Mellin, Lipschitz-Hankel, Weber-Schafheitlin
incl. the discontinuous cases), Gamma/LogGamma, erf, exponential and
trigonometric integrals, complete elliptic integrals, Airy, polylogarithms and
orthogonal polynomials."""
from spec import DIVERGENT, rec, without

FAMILY = "special"
PREFIX = "spf"
TITLE = "special-function integrands"
ORDER = 8

R = []
U = ("x", "0", "1")
HALF = ("x", "0", "Infinity")
INF = ("x", "-Infinity", "Infinity")

# ------------------------------------------------------------- Bessel J alone
R.append(rec("BesselJ[0, x]", HALF, "1", osc="1", d="easy", src="DLMF 10.22.41"))
R.append(rec("BesselJ[3, x]", HALF, "1", osc="1", d="easy", src="DLMF 10.22.41"))
R.append(rec("BesselJ[nu, x]", HALF, "1", assum="nu > -1", samples=[{"nu": "1/2"}, {"nu": "3"}], osc="1",
             d="medium", src="DLMF 10.22.41"))
R.append(rec("BesselJ[1, x]/x", HALF, "1", osc="1", d="easy", src="DLMF 10.22.43: 1/nu"))
R.append(rec("BesselJ[nu, x]/x", HALF, "1/nu", assum="nu > 0", samples=[{"nu": "2"}, {"nu": "7/2"}], osc="1",
             d="medium", src="DLMF 10.22.43"))
R.append(rec("BesselJ[0, x]/Sqrt[x]", HALF, "Gamma[1/4]/(Sqrt[2] Gamma[3/4])", osc="1", d="medium",
             src="DLMF 10.22.43: int x^mu J_nu = 2^mu Gamma((nu+mu+1)/2)/Gamma((nu-mu+1)/2)"))
R.append(rec("x^(1/4) BesselJ[1, x]", HALF, "2^(1/4) Gamma[9/8]/Gamma[7/8]", osc="1", d="hard", src="DLMF 10.22.43"))
R.append(rec("x^mu BesselJ[nu, x]", HALF, "2^mu Gamma[(nu + mu + 1)/2]/Gamma[(nu - mu + 1)/2]",
             assum="nu > -1 && -nu - 1 < mu < 1/2",
             samples=[{"mu": "-1/2", "nu": "1"}, {"mu": "1/4", "nu": "2"}, {"mu": "-3/2", "nu": "3"}], osc="1",
             d="hard", src="DLMF 10.22.43"))
R.append(rec("BesselJ[0, x]^2", HALF, DIVERGENT, d="medium", src="~ (1 + Sin[2x])/(Pi x) at infinity"))
R.append(rec("BesselJ[1, x]^2/x", HALF, "1/2", osc="2", d="medium", src="DLMF 10.22.57 limit mu = nu: 1/(2 nu)"))
R.append(rec("BesselJ[1, x]^2/x^2", HALF, "4/(3 Pi)", osc="2", d="hard", src="DLMF 10.22.57 (lambda = 2)"))
R.append(rec("BesselJ[1, x] BesselJ[0, x]/x", HALF, "2/Pi", osc="2", d="medium",
             src="DLMF 10.22.57: 2 Sin[Pi (mu - nu)/2]/(Pi (mu^2 - nu^2))"))
R.append(rec("BesselJ[2, x] BesselJ[1, x]/x", HALF, "2/(3 Pi)", osc="2", d="medium", src="DLMF 10.22.57"))
R.append(rec("BesselJ[2, x] BesselJ[0, x]/x", HALF, "0", osc="2", d="hard", src="DLMF 10.22.57"))
R.append(rec("BesselJ[3, x] BesselJ[0, x]/x", HALF, "-2/(9 Pi)", osc="2", d="hard", src="DLMF 10.22.57"))
R.append(rec("BesselJ[nu, x]^2/x", HALF, "1/(2 nu)", assum="nu > 0", samples=[{"nu": "1/2"}, {"nu": "3"}],
             osc="2", d="hard", src="DLMF 10.22.57"))

# --------------------------------------------------- Lipschitz-Hankel and Laplace
R.append(rec("Exp[-x] BesselJ[0, x]", HALF, "1/Sqrt[2]", d="easy", src="DLMF 10.22.49"))
R.append(rec("Exp[-x] BesselJ[1, 2 x]", HALF, "(Sqrt[5] - 1)/(2 Sqrt[5])", d="medium", src="DLMF 10.22.49"))
R.append(rec("Exp[-a x] BesselJ[0, b x]", HALF, "1/Sqrt[a^2 + b^2]", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "3"}, {"a": "5/2", "b": "1/2"}], d="medium", src="DLMF 10.22.49"))
R.append(rec("Exp[-a x] BesselJ[nu, b x]", HALF, "b^(-nu) (Sqrt[a^2 + b^2] - a)^nu/Sqrt[a^2 + b^2]",
             assum="a > 0 && b > 0 && nu > -1",
             samples=[{"a": "1", "b": "2", "nu": "1/2"}, {"a": "3", "b": "1", "nu": "2"}], d="hard",
             src="DLMF 10.22.49"))
R.append(rec("x Exp[-x] BesselJ[0, x]", HALF, "1/(2 Sqrt[2])", d="medium",
             src="-d/da of 1/Sqrt[a^2+b^2]: a/(a^2+b^2)^(3/2)"))
R.append(rec("Exp[-a x] BesselJ[1, b x]/x", HALF, "(Sqrt[a^2 + b^2] - a)/b", assum="a > 0 && b > 0",
             samples=[{"a": "1", "b": "1"}, {"a": "2", "b": "7"}], d="hard", src="GR 6.611.1 integrated in a"))
R.append(rec("Exp[-x] BesselY[0, x]", HALF, "-Sqrt[2] ArcSinh[1]/Pi", d="hard",
             src="GR 6.611.2: -(2/Pi) ArcSinh[a/b]/Sqrt[a^2+b^2]"))
R.append(rec("Exp[-2 x] BesselI[0, x]", HALF, "1/Sqrt[3]", d="medium", src="GR 6.611.4: 1/Sqrt[a^2 - b^2]"))
R.append(rec("Exp[-a x] BesselI[0, b x]", HALF, "1/Sqrt[a^2 - b^2]", assum="a > b > 0",
             samples=[{"a": "2", "b": "1"}, {"a": "7/3", "b": "2"}], d="hard", src="GR 6.611.4"))
R.append(rec("BesselJ[0, Sqrt[x]] Exp[-x]", HALF, "Exp[-1/4]", d="hard",
             src="Laplace transform of J0(2 Sqrt[a t]) = E^(-a/s)/s, a = 1/4"))

# ------------------------------------------------------------- Gaussian x Bessel
R.append(rec("x Exp[-x^2] BesselJ[0, x]", HALF, "Exp[-1/4]/2", d="medium", src="DLMF 10.22.51"))
R.append(rec("x Exp[-x^2] BesselI[0, x]", HALF, "Exp[1/4]/2", d="medium", src="DLMF 10.22.51 with b -> I b"))
R.append(rec("Exp[-x^2] BesselJ[0, x]", HALF, "Sqrt[Pi] Exp[-1/8] BesselI[0, 1/8]/2", d="hard",
             src="GR 6.618.1"))
R.append(rec("x^2 Exp[-x^2] BesselJ[1, x]", HALF, "Exp[-1/4]/4", d="hard",
             src="GR 6.631.4: b^nu/(2a^2)^(nu+1) E^(-b^2/(4a^2))"))
R.append(rec("x^(nu + 1) Exp[-a^2 x^2] BesselJ[nu, b x]", HALF, "b^nu/(2 a^2)^(nu + 1) Exp[-b^2/(4 a^2)]",
             assum="a > 0 && b > 0 && nu > -1",
             samples=[{"a": "1", "b": "2", "nu": "0"}, {"a": "1/2", "b": "1", "nu": "3/2"}], d="hard",
             src="GR 6.631.4"))

# ------------------------------------------------ Weber-Schafheitlin, discontinuous
R.append(rec("BesselJ[0, 2 x] Cos[x]", HALF, "1/Sqrt[3]", osc="1", d="hard",
             src="DLMF 10.22.59: int J0(a x) Cos(b x) = 1/Sqrt[a^2 - b^2] for b < a"))
R.append(rec("BesselJ[0, x] Cos[2 x]", HALF, "0", osc="1", d="hard", src="DLMF 10.22.59: 0 for b > a"))
R.append(rec("BesselJ[0, 2 x] Sin[x]", HALF, "0", osc="1", d="hard", src="DLMF 10.22.60: 0 for b < a"))
R.append(rec("BesselJ[0, x] Sin[2 x]", HALF, "1/Sqrt[3]", osc="1", d="hard",
             src="DLMF 10.22.60: 1/Sqrt[b^2 - a^2] for b > a"))
R.append(rec("BesselJ[0, a x] Cos[b x]", HALF, "1/Sqrt[a^2 - b^2]", assum="0 < b < a",
             samples=[{"a": "2", "b": "1"}, {"a": "3", "b": "1/2"}], osc="1", d="hard", src="DLMF 10.22.59"))
R.append(rec("BesselJ[0, a x] Sin[b x]", HALF, "1/Sqrt[b^2 - a^2]", assum="0 < a < b",
             samples=[{"a": "1", "b": "2"}, {"a": "1/2", "b": "3"}], osc="1", d="hard", src="DLMF 10.22.60"))
R.append(rec("BesselJ[0, x] Sin[x]", HALF, DIVERGENT, d="hard",
             src="b = a: the integrand has mean ~ Sin[Pi/4]/Sqrt[2 Pi x]"))
R.append(rec("BesselJ[1, 2 x] BesselJ[0, x]", HALF, "1/2", osc="1", d="hard",
             src="DLMF 10.22.56: int J1(a x) J0(b x) = 1/a for b < a"))
R.append(rec("BesselJ[1, x] BesselJ[0, 2 x]", HALF, "0", osc="1", d="hard", src="DLMF 10.22.56: 0 for b > a"))
R.append(rec("BesselJ[1, 2 x] BesselJ[1, x]/x", HALF, "1/4", osc="1", d="hard",
             src="DLMF 10.22.56: int J_nu(a x) J_nu(b x)/x = (b/a)^nu/(2 nu), b <= a"))
R.append(rec("BesselJ[2, x] BesselJ[2, 3 x]/x", HALF, "1/36", osc="1", d="hard", src="DLMF 10.22.56"))
R.append(rec("BesselJ[0, 2 x] BesselJ[0, x]", HALF, "EllipticK[1/4]/Pi", osc="1", d="hard",
             src="GR 6.512.1: (2/(Pi a)) K(b^2/a^2), b < a", tol=1e-15,
             note="1/x oscillatory tail with two frequencies"))

# ------------------------------------------------------------------- Bessel K
R.append(rec("BesselK[0, x]", HALF, "Pi/2", d="easy", src="DLMF 10.43.19"))
R.append(rec("x BesselK[0, x]", HALF, "1", d="easy", src="DLMF 10.43.19"))
R.append(rec("x^2 BesselK[1, x]", HALF, "2", d="easy", src="DLMF 10.43.19"))
R.append(rec("x^(s - 1) BesselK[nu, x]", HALF, "2^(s - 2) Gamma[(s - nu)/2] Gamma[(s + nu)/2]",
             assum="s > Abs[nu]", samples=[{"s": "1", "nu": "1/3"}, {"s": "5/2", "nu": "2"}, {"s": "3/2", "nu": "-1"}],
             d="hard", src="DLMF 10.43.19"))
R.append(rec("BesselK[0, x]^2", HALF, "Pi^2/4", d="hard", src="GR 6.576.4"))
R.append(rec("BesselK[0, x] Cos[x]", HALF, "Pi/(2 Sqrt[2])", d="hard", src="GR 6.671.14: Pi/(2 Sqrt[1 + b^2])"))

# --------------------------------------------------------------- Gamma family
R.append(rec("LogGamma[x]", U, "Log[2 Pi]/2", d="medium", src="Raabe"))
R.append(rec("LogGamma[x]", ("x", "a", "a + 1"), "Log[2 Pi]/2 + a Log[a] - a", assum="a > 0",
             samples=[{"a": "2"}, {"a": "1/3"}], d="hard", src="Raabe"))
R.append(rec("LogGamma[x] Cos[2 Pi x]", U, "1/4", d="hard", src="Kummer's Fourier series of LogGamma"))
R.append(rec("LogGamma[x] Sin[2 Pi x]", U, "(EulerGamma + Log[2 Pi])/(2 Pi)", d="hard",
             src="Kummer's Fourier series of LogGamma"))
R.append(rec("x LogGamma[x]", U, "Log[2 Pi]/4 - Log[Glaisher]", d="hard",
             src="Kummer series with x = 1/2 - sum Sin[2 Pi k x]/(Pi k); Zeta'(2) via Glaisher"))
R.append(rec("PolyGamma[0, x]", ("x", "1", "3"), "Log[2]", d="easy", src="antiderivative LogGamma"))

# ------------------------------------------------------------------- erf family
R.append(rec("Erfc[x]", HALF, "1/Sqrt[Pi]", d="easy", src="by parts"))
R.append(rec("Erfc[a x]", HALF, "1/(a Sqrt[Pi])", assum="a > 0", samples=[{"a": "2"}, {"a": "1/3"}], d="medium"))
R.append(rec("Erfc[x]^2", HALF, "(2 - Sqrt[2])/Sqrt[Pi]", d="hard", src="GR 6.282"))
R.append(rec("x Erfc[x]", HALF, "1/4", d="easy", src="by parts"))
R.append(rec("Exp[-x] Erf[x]", HALF, "Exp[1/4] Erfc[1/2]", d="medium", src="GR 6.282.1"))
R.append(rec("Exp[-x^2] Erf[x]", HALF, "Sqrt[Pi]/4", d="medium", src="d/dx Erf[x]^2"))
R.append(rec("Erfc[x]/Sqrt[x]", HALF, "2 Gamma[3/4]/Sqrt[Pi]", d="hard",
             src="Mellin: int x^(s-1) Erfc[x] = Gamma[(s+1)/2]/(s Sqrt[Pi])"))
R.append(rec("Erf[x] Exp[-(x - 1)^2]", INF, "Sqrt[Pi] Erf[1/Sqrt[2]]", d="hard",
             src="GR 6.282: int Erf[a x] E^(-(x-b)^2) = Sqrt[Pi] Erf[a b/Sqrt[1+a^2]]"))
R.append(rec("Erf[x]", U, "Erf[1] - (1 - Exp[-1])/Sqrt[Pi]", d="easy", src="antiderivative x Erf + E^(-x^2)/Sqrt[Pi]"))
R.append(rec("Exp[-x] Erf[Sqrt[x]]", HALF, "1/Sqrt[2]", d="medium", src="Laplace: 1/(s Sqrt[s + 1])"))
R.append(rec("1 - Erf[x]^2", HALF, "Sqrt[2/Pi]", d="hard", src="2 Erfc - Erfc^2"))
R.append(rec("Erf[x]/x", HALF, DIVERGENT, d="easy"))

# --------------------------------------------------------- exponential integrals
R.append(rec("ExpIntegralE[1, x]", HALF, "1", d="easy", src="DLMF 6.7.1"))
R.append(rec("ExpIntegralE[1, x]^2", HALF, "2 Log[2]", d="hard", src="GR 6.228"))
R.append(rec("ExpIntegralE[3, x]", HALF, "1/3", d="medium", src="DLMF 8.19: int E_n = 1/n"))
R.append(rec("ExpIntegralE[n, x]", HALF, "1/n", assum="n > 0", samples=[{"n": "2"}, {"n": "7/2"}], d="hard",
             src="DLMF 8.19"))
R.append(rec("Exp[-x] ExpIntegralE[1, x]", HALF, "Log[2]", d="medium", src="Laplace of E1: Log[1+p]/p"))
R.append(rec("Exp[-p x] ExpIntegralE[1, x]", HALF, "Log[1 + p]/p", assum="p > -1 && p != 0",
             samples=[{"p": "2"}, {"p": "-1/2"}], d="hard", src="GR 6.224.1"))
R.append(rec("ExpIntegralE[1, x]/Sqrt[x]", HALF, "2 Sqrt[Pi]", d="medium", src="Mellin Gamma[s]/s"))
R.append(rec("Exp[x] ExpIntegralE[1, 2 x]", HALF, "Log[2]", d="hard", src="u = 2x and GR 6.224.1 at p = -1/2"))
R.append(rec("Exp[-x] ExpIntegralEi[-x]", HALF, "-Log[2]", d="hard", src="Ei(-x) = -E1(x)"))
R.append(rec("ExpIntegralEi[x]", U, "ExpIntegralEi[1] - E + 1", d="medium", src="antiderivative x Ei(x) - E^x"))
R.append(rec("LogIntegral[x]", U, "-Log[2]", d="hard", src="classical"))

# ---------------------------------------------------------- sine/cosine integrals
R.append(rec("Exp[-x] SinIntegral[x]", HALF, "Pi/4", d="medium", src="Laplace: ArcCot[p]/p"))
R.append(rec("Exp[-p x] SinIntegral[x]", HALF, "ArcCot[p]/p", assum="p > 0", samples=[{"p": "2"}, {"p": "1/3"}],
             d="hard", src="GR 6.251"))
R.append(rec("Exp[-x] CosIntegral[x]", HALF, "-Log[2]/2", d="medium", src="Laplace: -Log[1+p^2]/(2p)"))
R.append(rec("Exp[-p x] CosIntegral[x]", HALF, "-Log[1 + p^2]/(2 p)", assum="p > 0",
             samples=[{"p": "3"}, {"p": "1/2"}], d="hard", src="GR 6.252"))
R.append(rec("SinIntegral[x] - Pi/2", HALF, "-1", osc="1", d="hard",
             src="antiderivative x si(x) + Cos[x] tends to 0 at infinity"))
R.append(rec("CosIntegral[x]", HALF, "0", osc="1", pts=["1"], d="hard", src="antiderivative x Ci(x) - Sin[x] tends to 0"))
R.append(rec("CosIntegral[x]^2", HALF, "Pi/2", osc="1", pts=["1"], d="hard", src="GR 6.255.1"))
R.append(rec("(SinIntegral[x] - Pi/2)^2", HALF, "Pi/2", osc="1", d="hard", src="GR 6.255.2"))
R.append(rec("CosIntegral[x] (SinIntegral[x] - Pi/2)", HALF, "Log[2]", osc="2", pts=["1"], d="hard", src="GR 6.255.3"))
R.append(rec("SinIntegral[x]", U, "SinIntegral[1] + Cos[1] - 1", d="easy", src="antiderivative x Si + Cos"))
R.append(rec("SinIntegral[x]", ("x", "0", "Pi"), "Pi SinIntegral[Pi] - 2", d="easy", src="antiderivative x Si + Cos"))

# --------------------------------------------------------- elliptic integrands
R.append(rec("EllipticK[x^2]", U, "2 Catalan", d="hard", src="classical: int_0^1 K(k) dk"))
R.append(rec("EllipticE[x^2]", U, "1/2 + Catalan", d="hard", src="classical: int_0^1 E(k) dk"))
R.append(rec("EllipticK[x]", U, "2", d="medium", src="int_0^1 K(m) dm"))
R.append(rec("EllipticE[x]", U, "4/3", d="medium", src="int_0^1 E(m) dm"))
R.append(rec("x EllipticK[x^2]", U, "1", d="medium", src="m = k^2: (1/2) int K(m) dm"))
R.append(rec("x EllipticE[x^2]", U, "2/3", d="medium", src="m = k^2: (1/2) int E(m) dm"))
R.append(rec("EllipticK[x]/Sqrt[x]", U, "4 Catalan", d="hard", src="m = k^2: 2 int K(k^2) dk"))
R.append(rec("EllipticK[x^2]/(1 + x)", U, "Pi^2/8", d="hard", src="classical (Landen)"))

# -------------------------------------------------------------------- Airy
R.append(rec("AiryAi[x]", HALF, "1/3", d="easy", src="DLMF 9.10.11"))
R.append(rec("AiryAi[x]", ("x", "-Infinity", "0"), "2/3", d="hard", src="DLMF 9.10.11 and 9.10.12",
             note="oscillation with growing frequency: only the NIntegrate oracle reaches 1e-20"))
R.append(rec("AiryAi[x]^2", HALF, "AiryAiPrime[0]^2", d="hard", src="antiderivative x Ai^2 - Ai'^2"))
R.append(rec("x AiryAi[x]", HALF, "-AiryAiPrime[0]", d="medium", src="Ai'' = x Ai"))
R.append(rec("x^(a - 1) AiryAi[x]", HALF, "Gamma[a]/(3^((a + 2)/3) Gamma[(a + 2)/3])", assum="a > 0",
             samples=[{"a": "1/2"}, {"a": "3"}, {"a": "5/2"}], d="hard", src="DLMF 9.10.17"))
R.append(rec("AiryAi[x]/Sqrt[x]", HALF, "Sqrt[Pi]/(3^(5/6) Gamma[5/6])", d="hard", src="DLMF 9.10.17"))
R.append(rec("AiryAi[x] AiryAiPrime[x]", HALF, "-AiryAi[0]^2/2", d="medium", src="d/dx Ai^2/2"))

# ---------------------------------------------------------------- polylogarithms
R.append(rec("PolyLog[2, x]/x", U, "Zeta[3]", d="medium", src="Li3' = Li2/x"))
R.append(rec("PolyLog[2, x]", U, "Pi^2/6 - 1", d="medium", src="by parts"))
R.append(rec("PolyLog[3, x]", U, "Zeta[3] - Pi^2/6 + 1", d="hard", src="by parts twice"))
R.append(rec("PolyLog[2, -x]/x", U, "-3 Zeta[3]/4", d="medium", src="Li3(-1)"))
R.append(rec("PolyLog[2, x] Log[x]", U, "3 - Pi^2/3", d="hard", src="series: -sum 1/(k^2 (k+1)^2)"))
R.append(rec("x PolyLog[2, x]", U, "Pi^2/12 - 3/8", d="hard", src="series: sum 1/(k^2 (k+2))"))
R.append(rec("PolyLog[3, x]/x", U, "Pi^4/90", d="medium", src="Li4(1)"))
R.append(rec("PolyLog[2, x]/(1 - x)", U, DIVERGENT, d="medium", src="Li2(1)/(1-x) at x = 1"))

# ------------------------------------------------------- orthogonal polynomials
R.append(rec("LegendreP[3, x]^2", ("x", "-1", "1"), "2/7", d="easy", src="2/(2n+1)"))
R.append(rec("LegendreP[2, x] LegendreP[4, x]", ("x", "-1", "1"), "0", d="easy", src="orthogonality"))
R.append(rec("x LegendreP[2, x] LegendreP[3, x]", ("x", "-1", "1"), "6/35", d="medium",
             src="x P2 = (3 P3 + 2 P1)/5"))
R.append(rec("LegendreP[n, x]^2", ("x", "-1", "1"), "2/(2 n + 1)", assum="Element[n, Integers] && n >= 0",
             samples=[{"n": "3"}, {"n": "6"}], d="hard", src="DLMF 18.3"))
R.append(rec("LegendreP[3, x]", U, "-1/8", d="easy"))
R.append(rec("ChebyshevT[3, x]^2/Sqrt[1 - x^2]", ("x", "-1", "1"), "Pi/2", d="medium", src="DLMF 18.3"))
R.append(rec("ChebyshevT[2, x] ChebyshevT[4, x]/Sqrt[1 - x^2]", ("x", "-1", "1"), "0", d="medium", src="DLMF 18.3"))
R.append(rec("ChebyshevU[2, x]^2 Sqrt[1 - x^2]", ("x", "-1", "1"), "Pi/2", d="medium", src="DLMF 18.3"))
R.append(rec("HermiteH[3, x]^2 Exp[-x^2]", INF, "48 Sqrt[Pi]", d="medium", src="2^n n! Sqrt[Pi]"))
R.append(rec("LaguerreL[2, x]^2 Exp[-x]", HALF, "1", d="medium", src="DLMF 18.3"))

# kept in another family file (no duplicate records in the corpus)
RECORDS = without(R, {
    "Erfc[x]",
    "x Erfc[x]",
    "Erfc[x]^2",
    "Erfc[a x]",
    "Exp[-x] Erf[x]",
    "Exp[-x^2] Erf[x]",
    "Erf[x]",
    "Exp[-2 x] BesselI[0, x]",
    "Exp[-x] Erf[Sqrt[x]]",
    "PolyLog[2, x]/x",
    "PolyLog[2, x]",
    "PolyLog[3, x]/x",
    "PolyLog[2, -x]/x",
    "PolyLog[2, x]/(1 - x)",
})
