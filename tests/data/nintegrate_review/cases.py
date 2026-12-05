# NIntegrate battery: (id, group, setup, mathilda_expr, ref, opts)
# ref: string evaluated in mpmath namespace (mp.dps=50), or callable returning value; list for vector.
# opts: req = required digits; expect in {"value","uneval","diverge","msg"}; abs = use absolute error.
from mpmath import mp, mpf, mpc, quad, quadosc, inf, pi, e, sqrt, log, exp, sin, cos, tan, atan, asinh, \
    erf, euler, besselj, besseli, besselk, besseli, ci, si, fresnelc, gamma, cosh, tanh, sech, zeta
mp.dps = 50
j = mpc(0, 1)

def q(f, *iv, **kw):
    return quad(f, *iv, **kw)

C = []
def add(i, g, expr, ref, setup="", **o):
    C.append(dict(id=i, group=g, expr=expr, ref=ref, setup=setup, **o))

# ---------------- A: basic smooth ----------------
add("A01", "A", "NIntegrate[x^2, {x, 0, 1}]", lambda: mpf(1)/3)
add("A02", "A", "NIntegrate[Exp[x], {x, 0, 1}]", lambda: e - 1)
add("A03", "A", "NIntegrate[Sin[x], {x, 0, Pi}]", lambda: mpf(2))
add("A04", "A", "NIntegrate[1/(1 + x^2), {x, 0, 1}]", lambda: pi/4)
add("A05", "A", "NIntegrate[x^10 - 3 x^5 + 2, {x, -2, 3}]", lambda: (mpf(3)**11 + 2**11)/11 - 3*(mpf(3)**6 - 2**6)/6 + 10)
add("A06", "A", "NIntegrate[Cos[x]^2, {x, 0, 2 Pi}]", lambda: pi)
add("A07", "A", "NIntegrate[Exp[-x] Sin[3 x], {x, 0, 10}]", lambda: q(lambda x: exp(-x)*sin(3*x), [0, 10]))
add("A08", "A", "NIntegrate[Sqrt[1 + x^3], {x, 0, 2}]", lambda: q(lambda x: sqrt(1+x**3), [0, 2]))
add("A09", "A", "NIntegrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]", lambda: 2*pi/sqrt(3))
add("A10", "A", "NIntegrate[Log[1 + x]/(1 + x^2), {x, 0, 1}]", lambda: pi/8*log(2))
add("A11", "A", "NIntegrate[Tan[x], {x, 0, 1.5}]", lambda: -log(cos(mpf('1.5'))))
add("A12", "A", "NIntegrate[x^20, {x, 0, 1}]", lambda: mpf(1)/21)
add("A13", "A", "NIntegrate[Exp[x^2], {x, -3, 3}]", lambda: q(lambda x: exp(x**2), [-3, 0, 3]))
add("A14", "A", "NIntegrate[Sin[x], {x, 1, 0}]", lambda: cos(1) - 1)
add("A15", "A", "NIntegrate[ArcTan[x], {x, 0, 1}]", lambda: pi/4 - log(2)/2)
add("A16", "A", "NIntegrate[x Exp[-x] Cos[x], {x, 0.5, 2.7}]", lambda: q(lambda x: x*exp(-x)*cos(x), [mpf('0.5'), mpf('2.7')]))
add("A17", "A", "NIntegrate[Exp[Sin[x]], {x, 0, 2 Pi}]", lambda: 2*pi*besseli(0, 1))
add("A18", "A", "NIntegrate[Sinh[x]/x, {x, 0, 1}]", lambda: q(lambda x: mp.sinh(x)/x, [0, 1]))

# ---------------- B: endpoint singularities ----------------
add("B01", "B", "NIntegrate[1/Sqrt[x], {x, 0, 1}]", lambda: mpf(2))
add("B02", "B", "NIntegrate[Log[x], {x, 0, 1}]", lambda: mpf(-1))
add("B03", "B", "NIntegrate[x^(-0.9), {x, 0, 1}]", lambda: mpf(10))
add("B04", "B", "NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}]", lambda: mpf(-4))
add("B05", "B", "NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}]", lambda: pi)
add("B06", "B", "NIntegrate[Log[Sin[x]], {x, 0, Pi/2}]", lambda: -pi/2*log(2))
add("B07", "B", "NIntegrate[x^(-0.99), {x, 0, 1}]", lambda: mpf(100))
add("B08", "B", "NIntegrate[Log[x]^2, {x, 0, 1}]", lambda: mpf(2))
add("B09", "B", "NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}]", lambda: pi)
add("B10", "B", "NIntegrate[Sqrt[x] Log[x], {x, 0, 1}]", lambda: -mpf(4)/9)
add("B11", "B", "NIntegrate[Log[1 - x]/x, {x, 0, 1}]", lambda: -pi**2/6)
add("B12", "B", "NIntegrate[1/(Sqrt[x] (1 + x)), {x, 0, 1}]", lambda: pi/2)
add("B13", "B", "NIntegrate[Log[x]/(1 - x), {x, 0, 1}]", lambda: -pi**2/6)
add("B14", "B", "NIntegrate[x^(-1/3) (1 - x)^(-2/3), {x, 0, 1}]", lambda: gamma(mpf(2)/3)*gamma(mpf(1)/3))

# ---------------- C: interior singularities / discontinuities ----------------
add("C01", "C", "NIntegrate[1/Sqrt[Abs[x]], {x, -1, 1}]", lambda: mpf(4))
add("C02", "C", "NIntegrate[1/Sqrt[Abs[x]], {x, -1, 0, 1}]", lambda: mpf(4))
add("C03", "C", "NIntegrate[Abs[x - 1/3], {x, 0, 1}]", lambda: mpf(5)/18)
add("C04", "C", "NIntegrate[UnitStep[x - 0.5], {x, 0, 1}]", lambda: mpf('0.5'))
add("C05", "C", "NIntegrate[Piecewise[{{x^2, x < 1}}, 2 - x], {x, 0, 2}]", lambda: mpf(5)/6)
add("C06", "C", "NIntegrate[Floor[x], {x, 0, 5.5}]", lambda: mpf('12.5'))
add("C07", "C", "NIntegrate[Sign[x - 0.3], {x, 0, 1}]", lambda: mpf('0.4'))
add("C08", "C", "NIntegrate[Min[x, 1 - x], {x, 0, 1}]", lambda: mpf(1)/4)
add("C09", "C", "NIntegrate[Max[Sin[x], Cos[x]], {x, 0, Pi}]", lambda: sqrt(2) + 1)
add("C10", "C", "NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}]", lambda: 2*sqrt(mpf('0.3')) + 2*sqrt(mpf('0.7')))
add("C11", "C", "NIntegrate[Log[Abs[x - 0.3]], {x, 0, 1}]", lambda: sum(t*log(t) - t for t in (mpf('0.3'), mpf('0.7'))))
add("C12", "C", "NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}, Exclusions -> {0.3}]", lambda: 2*sqrt(mpf('0.3')) + 2*sqrt(mpf('0.7')))
add("C13", "C", "NIntegrate[Abs[Sin[x]], {x, 0, 10}]", lambda: 6 + (1 - cos(10 - 3*pi)))
add("C14", "C", "NIntegrate[Floor[x^2], {x, 0, 3}]", lambda: sum(k*(sqrt(k+1) - sqrt(k)) for k in range(9)))
add("C15", "C", "NIntegrate[UnitStep[x^2 - 0.5] Cos[x], {x, -1, 1}]", lambda: 2*(sin(1) - sin(sqrt(mpf('0.5')))))
add("C16", "C", "NIntegrate[HeavisideTheta[x - 1/Pi] Exp[x], {x, 0, 1}]", lambda: e - exp(1/pi))
add("C17", "C", "NIntegrate[Sqrt[Abs[x^2 - 1/4]], {x, 0, 1}]", lambda: q(lambda x: sqrt(abs(x**2 - mpf(1)/4)), [0, mpf(1)/2, 1]))
add("C18", "C", "NIntegrate[If[x < 0.7, 1, x^2], {x, 0, 1}]", lambda: mpf('0.7') + (1 - mpf('0.7')**3)/3)
add("C19", "C", "NIntegrate[1/(x - 0.5)^2, {x, 0, 1}]", None, expect="diverge")
add("C20", "C", "NIntegrate[Log[Abs[x - 1/Sqrt[2]]], {x, 0, 1}, Exclusions -> {x == 1/Sqrt[2]}]",
    lambda: sum(t*log(t) - t for t in (1/sqrt(2), 1 - 1/sqrt(2))))

# ---------------- D: infinite ranges ----------------
add("D01", "D", "NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}]", lambda: sqrt(pi))
add("D02", "D", "NIntegrate[1/(1 + x^2), {x, -Infinity, Infinity}]", lambda: pi)
add("D03", "D", "NIntegrate[x^2 Exp[-x], {x, 0, Infinity}]", lambda: mpf(2))
add("D04", "D", "NIntegrate[1/x^1.1, {x, 1, Infinity}]", lambda: mpf(10))
add("D05", "D", "NIntegrate[Exp[-x] Log[x], {x, 0, Infinity}]", lambda: -euler)
add("D06", "D", "NIntegrate[Exp[x], {x, -Infinity, 0}]", lambda: mpf(1))
add("D07", "D", "NIntegrate[1/(1 + x^4), {x, 0, Infinity}]", lambda: pi/(2*sqrt(2)))
add("D08", "D", "NIntegrate[x^3/(Exp[x] - 1), {x, 0, Infinity}]", lambda: pi**4/15)
add("D09", "D", "NIntegrate[1/x^1.01, {x, 1, Infinity}]", lambda: mpf(100))
add("D10", "D", "NIntegrate[Exp[-x^2] Cos[x], {x, -Infinity, Infinity}]", lambda: sqrt(pi)*exp(-mpf(1)/4))
add("D11", "D", "NIntegrate[1/(Sqrt[x] (1 + x)), {x, 0, Infinity}]", lambda: pi)
add("D12", "D", "NIntegrate[Log[x]/(1 + x^2), {x, 0, Infinity}]", lambda: mpf(0), abs=True)
add("D13", "D", "NIntegrate[Exp[-(x - 100)^2], {x, -Infinity, Infinity}]", lambda: sqrt(pi))
add("D14", "D", "NIntegrate[x^2/(1 + x^2)^2, {x, -Infinity, Infinity}]", lambda: pi/2)
add("D15", "D", "NIntegrate[1/Cosh[x], {x, -Infinity, Infinity}]", lambda: pi)
add("D16", "D", "NIntegrate[Exp[-x^2], {x, 5, Infinity}]", lambda: sqrt(pi)/2*mp.erfc(5))
add("D17", "D", "NIntegrate[x^-2, {x, -Infinity, -1}]", lambda: mpf(1))

# ---------------- E: oscillatory ----------------
add("E01", "E", "NIntegrate[Sin[x]/x, {x, 0, Infinity}]", lambda: pi/2)
add("E02", "E", "NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}]", lambda: pi/(2*e))
add("E03", "E", "NIntegrate[Sin[x^2], {x, 0, Infinity}]", lambda: sqrt(pi/8))
add("E04", "E", "NIntegrate[Sin[1/x], {x, 0, 1}]", lambda: sin(1) - ci(1))
add("E05", "E", "NIntegrate[x Sin[100 x], {x, 0, 2 Pi}]", lambda: -2*pi/100)
add("E06", "E", "NIntegrate[Cos[1000 x] Exp[-x], {x, 0, Infinity}]", lambda: mpf(1)/(1 + 10**6))
add("E07", "E", "NIntegrate[BesselJ[0, x], {x, 0, Infinity}]", lambda: mpf(1))
add("E08", "E", "NIntegrate[BesselJ[1, x]/x, {x, 0, Infinity}]", lambda: mpf(1))
add("E09", "E", "NIntegrate[BesselJ[0, x] BesselJ[1, x], {x, 0, Infinity}]", lambda: mpf(1)/2)
# divergent: the half-period integrals of Sin[x] Log[x] grow like 2 Log[x]
# (-EulerGamma is its Abel value, not an integral); the screen warns
add("E10", "E", "NIntegrate[Sin[x] Log[x], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("E11", "E", "NIntegrate[Cos[10^4 x^2], {x, 0, 1}]",
    lambda: sqrt(pi/(2*mpf(10)**4))*fresnelc(sqrt(2*mpf(10)**4/pi)))
add("E12", "E", "NIntegrate[Sin[x]^2/x^2, {x, 0, Infinity}]", lambda: pi/2)
add("E13", "E", "NIntegrate[Cos[x]/Sqrt[x], {x, 0, Infinity}]", lambda: sqrt(pi/2))
add("E14", "E", "NIntegrate[Exp[-x] Sin[50 x], {x, 0, Infinity}]", lambda: mpf(50)/2501)
add("E15", "E", "NIntegrate[Cos[x^3], {x, 0, Infinity}]", lambda: gamma(mpf(4)/3)*cos(pi/6))
add("E16", "E", "NIntegrate[Sin[x]/x, {x, 0, 1000}]", lambda: si(1000))
add("E17", "E", "NIntegrate[Cos[2 x]/(1 + x^2), {x, -Infinity, Infinity}]", lambda: pi*exp(-2))
add("E18", "E", "NIntegrate[BesselJ[0, x] Cos[x/2], {x, 0, Infinity}]", lambda: 2/sqrt(3))
add("E19", "E", "NIntegrate[Sin[50 x]/(1 + x), {x, 0, 10}]", lambda: q(lambda x: sin(50*x)/(1+x), mp.linspace(0, 10, 200)))
add("E20", "E", "NIntegrate[Sin[x]/x^(3/2), {x, 0, Infinity}]", lambda: sqrt(2*pi))
add("E21", "E", "NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]", lambda: -mp.si(1) + pi/2)  # int_1^inf sin(t)/t
add("E22", "E", "NIntegrate[Cos[x] Exp[-x^2/100], {x, -Infinity, Infinity}]", lambda: sqrt(100*pi)*exp(-mpf(25)))

# ---------------- F: peaky ----------------
add("F01", "F", "NIntegrate[1/(10^-6 + x^2), {x, -1, 1}]", lambda: 2000*atan(1000))
add("F02", "F", "NIntegrate[Exp[-10^4 (x - 0.3)^2], {x, 0, 1}]", lambda: sqrt(pi)/100)
add("F03", "F", "NIntegrate[1/(1 + 10^4 x^2), {x, -1, 1}]", lambda: 2*atan(100)/100)
add("F04", "F", "NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}]", lambda: sqrt(pi)/1000)
add("F05", "F", "NIntegrate[1/((x - 0.5)^2 + 10^-8), {x, 0, 1}]", lambda: 2*mpf(10)**4*atan(mpf('0.5e4')))
add("F06", "F", "NIntegrate[Sech[1000 (x - 0.7)]^2, {x, 0, 1}]", lambda: (tanh(300) + tanh(700))/1000)
add("F07", "F", "NIntegrate[Exp[-10^4 x^2], {x, -Infinity, Infinity}]", lambda: sqrt(pi)/100)
add("F08", "F", "NIntegrate[Exp[-10^4 (x - 7.3)^2], {x, 0, 20}]", lambda: sqrt(pi)/100)

# ---------------- G: complex ----------------
add("G01", "G", "NIntegrate[Exp[I x], {x, 0, Pi}]", lambda: 2*j)
add("G02", "G", "NIntegrate[z^2, {z, 0, I}]", lambda: -j/3)
add("G03", "G", "NIntegrate[1/z, {z, 1, I, -1, -I, 1}]", lambda: 2*pi*j)
add("G04", "G", "NIntegrate[Exp[z], {z, 0, 1 + I}]", lambda: exp(1 + j) - 1)
add("G05", "G", "NIntegrate[1/(x + I), {x, -1, 1}]", lambda: -j*pi/2)
add("G06", "G", "NIntegrate[Sqrt[-x], {x, 0, 1}]", lambda: 2*j/3)
add("G07", "G", "NIntegrate[1/(z^2 + 1), {z, -2, 2, 2 + 2 I, -2 + 2 I, -2}]", lambda: pi)
add("G08", "G", "NIntegrate[Exp[I x^2], {x, 0, Infinity}]", lambda: sqrt(pi/8)*(1 + j))

# ---------------- H: multidimensional ----------------
add("H01", "H", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}]", lambda: mpf(1)/4)
add("H02", "H", "NIntegrate[Exp[-x - y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", lambda: (1 - 1/e)**3)
add("H03", "H", "NIntegrate[x y, {x, 0, 1}, {y, 0, x}]", lambda: mpf(1)/8)
add("H04", "H", "NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]", lambda: pi)
add("H05", "H", "NIntegrate[1/Sqrt[x y], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(4))
add("H06", "H", "NIntegrate[1/Sqrt[x^2 + y^2], {x, 0, 1}, {y, 0, 1}]", lambda: 2*log(1 + sqrt(2)))
add("H07", "H", "NIntegrate[Exp[-a^2 - b^2 - c^2 - d^2], {a, 0, 1}, {b, 0, 1}, {c, 0, 1}, {d, 0, 1}]", lambda: (sqrt(pi)/2*erf(1))**4)
add("H08", "H", "NIntegrate[(a + b + c + d + f + g)^2, {a, 0, 1}, {b, 0, 1}, {c, 0, 1}, {d, 0, 1}, {f, 0, 1}, {g, 0, 1}]", lambda: mpf('9.5'))
add("H09", "H", "NIntegrate[Exp[-Total[{x1,x2,x3,x4,x5,x6,x7,x8,x9,x10}^2]], {x1,-Infinity,Infinity},{x2,-Infinity,Infinity},{x3,-Infinity,Infinity},{x4,-Infinity,Infinity},{x5,-Infinity,Infinity},{x6,-Infinity,Infinity},{x7,-Infinity,Infinity},{x8,-Infinity,Infinity},{x9,-Infinity,Infinity},{x10,-Infinity,Infinity}]", lambda: pi**5, req=3)
add("H09b", "H", "NIntegrate[Exp[-(x1^2+x2^2+x3^2+x4^2+x5^2+x6^2+x7^2+x8^2+x9^2+x10^2)], {x1,0,1},{x2,0,1},{x3,0,1},{x4,0,1},{x5,0,1},{x6,0,1},{x7,0,1},{x8,0,1},{x9,0,1},{x10,0,1}]", lambda: (sqrt(pi)/2*erf(1))**10, req=3)
add("H10", "H", "NIntegrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]", lambda: pi, req=5)
add("H11", "H", "NIntegrate[1, Element[{x, y}, Disk[]]]", lambda: pi)
add("H11u", "H", "NIntegrate[1, {x, y} ∈ Disk[]]", lambda: pi)
add("H12", "H", "NIntegrate[x^2, Element[{x, y}, Disk[]]]", lambda: pi/4)
add("H13", "H", "NIntegrate[1, Element[{x, y, z}, Ball[]]]", lambda: 4*pi/3)
add("H14", "H", "NIntegrate[x, Element[{x, y}, Triangle[{{0, 0}, {1, 0}, {0, 1}}]]]", lambda: mpf(1)/6)
add("H15", "H", "NIntegrate[1, Element[{x, y}, ImplicitRegion[x^2 + y^2 <= 1 && x >= 0, {x, y}]]]", lambda: pi/2)
add("H16", "H", "NIntegrate[x y, Element[{x, y}, Rectangle[{0, 0}, {2, 3}]]]", lambda: mpf(9))
add("H17", "H", "NIntegrate[Exp[-x y], {x, 1, Infinity}, {y, 1, Infinity}]", lambda: mp.e1(1))
add("H18", "H", "NIntegrate[Log[x + y], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(2)*log(2) - mpf(3)/2)
add("H19", "H", "NIntegrate[Sin[x y], {x, 0, Pi}, {y, 0, 1}]", lambda: euler + log(pi) - ci(pi))
add("H20", "H", "NIntegrate[Boole[x^2 + y^2 + z^2 <= 1]/Sqrt[x^2 + y^2 + z^2], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]", lambda: 2*pi, req=4)
add("H21", "H", "NIntegrate[x^2 y, {x, 0, 1}, {y, x^2, Sqrt[x]}]", lambda: mpf(3)/56)
add("H22", "H", "NIntegrate[Exp[-y] Sin[x]^2, {x, 0, Pi}, {y, 0, Infinity}]", lambda: pi/2)
add("H23", "H", "NIntegrate[1, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}]", lambda: mpf(1)/6)
add("H24", "H", "NIntegrate[1, Element[{x, y}, Disk[{0, 0}, 2]]]", lambda: 4*pi)
add("H25", "H", "NIntegrate[x^2 + y^2, Element[{x, y}, Rectangle[]]]", lambda: mpf(2)/3)
add("H26", "H", "NIntegrate[Boole[y < x^2], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(1)/3, req=5)
add("H27", "H", "NIntegrate[1/Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}]", lambda: 2*pi)

# ---------------- I: options & methods ----------------
add("I01", "I", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 30]", lambda: sqrt(pi)/2*erf(1), req=15, wp=30)
add("I02", "I", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 50]", lambda: sqrt(pi)/2*erf(1), req=25, wp=50)
add("I03", "I", "NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}, WorkingPrecision -> 30]", lambda: mpf(-4), req=15, wp=30)
add("I04", "I", "NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: pi/2, req=15, wp=30)
add("I05", "I", "NIntegrate[1/(1 + x^2), {x, 0, Infinity}, WorkingPrecision -> 50]", lambda: pi/2, req=25, wp=50)
add("I06", "I", "NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 4]", lambda: e - 1, req=4)
add("I07", "I", "NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}, PrecisionGoal -> 12]", lambda: mpf(-4), req=12)
add("I08", "I", "NIntegrate[Exp[-x^2], {x, 5, Infinity}, AccuracyGoal -> 20, PrecisionGoal -> 10]", lambda: sqrt(pi)/2*mp.erfc(5), req=9)
add("I09", "I", "NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}, MaxRecursion -> 2]", lambda: 2*sqrt(mpf('0.3')) + 2*sqrt(mpf('0.7')), note="expect ncvb")
add("I10", "I", "NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, MinRecursion -> 5]", lambda: sqrt(pi)/1000)
add("I11", "I", "NIntegrate[x^(-0.9), {x, 0, 1}, MaxPoints -> 50]", lambda: mpf(10), note="expect maxp")
add("I12", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"GlobalAdaptive\"]", lambda: pi/4)
add("I13", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"LocalAdaptive\"]", lambda: pi/4)
add("I14", "I", "NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> \"DoubleExponential\"]", lambda: mpf(2))
add("I15", "I", "NIntegrate[Exp[Cos[x]], {x, 0, 2 Pi}, Method -> \"Trapezoidal\"]", lambda: 2*pi*besseli(0, 1))
add("I16", "I", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\"]", lambda: mpf(1)/4, req=1.5)
add("I17", "I", "NIntegrate[x y z, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, Method -> \"QuasiMonteCarlo\"]", lambda: mpf(1)/8, req=3)
add("I18", "I", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"AdaptiveMonteCarlo\"]", lambda: mpf(1)/4, req=1.5)
add("I19", "I", "NIntegrate[Sin[50 x]/(1 + x), {x, 0, 10}, Method -> \"LevinRule\"]", lambda: q(lambda x: sin(50*x)/(1+x), mp.linspace(0, 10, 200)))
add("I20", "I", "NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> \"ExtrapolatingOscillatory\"]", lambda: pi/2)
add("I21", "I", "NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> \"DoubleExponentialOscillatory\"]", lambda: pi/2)
add("I22", "I", "NIntegrate[1/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\"]", lambda: log(2))
add("I23", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"GaussKronrodRule\"]", lambda: pi/4)
add("I24", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"LobattoKronrodRule\"]", lambda: pi/4)
add("I25", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"ClenshawCurtisRule\"]", lambda: pi/4)
add("I26", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"NewtonCotesRule\"]", lambda: pi/4)
add("I27", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"TrapezoidalRule\"]", lambda: pi/4)
add("I28", "I", "NIntegrate[Exp[Sin[2 Pi x] Sin[2 Pi y]], {x, 0, 1}, {y, 0, 1}, Method -> \"MultiPeriodic\"]",
    lambda: q(lambda x, y: exp(sin(2*pi*x)*sin(2*pi*y)), [0, 0.5, 1], [0, 0.5, 1]), req=3)
add("I29", "I", "NIntegrate[1/Sqrt[x^2 + y^2], {x, 0, 1}, {y, 0, 1}, Method -> \"DuffyCoordinates\"]", lambda: 2*log(1 + sqrt(2)))
add("I30", "I", "NIntegrate[Log[x]/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", Method -> \"GaussKronrodRule\", \"SingularityHandler\" -> \"IMT\"}]", lambda: mpf(-4))
add("I31", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> {\"GaussKronrodRule\", \"Points\" -> 11}]", lambda: pi/4)
add("I32", "I", "Module[{r, c}, {r, c} = Reap[NIntegrate[Exp[x], {x, 0, 1}, EvaluationMonitor :> Sow[x]]]; Print[\"COUNT \", If[c === {}, 0, Length[First[c]]]]; r]", lambda: e - 1)
add("I33", "I", "NIntegrate[Exp[x], {x, 0, 1}, Compiled -> False]", lambda: e - 1)
add("I34", "I", "NIntegrate[Exp[x], {x, 0, 1}, Foo -> 1]", lambda: e - 1, expect="msg")
add("I35", "I", "NIntegrate[Exp[x], {x, 0, 1}, Method -> \"Bogus\"]", lambda: e - 1, expect="msg")
add("I36", "I", "NIntegrate[1/(10^-6 + x^2), {x, -1, 1}, WorkingPrecision -> 30]", lambda: 2000*atan(1000), req=15, wp=30)
add("I37", "I", "NIntegrate[Exp[-x] Log[x], {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: -euler, req=15, wp=30)
add("I38", "I", "NIntegrate[Exp[-x^2 - y^2], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 40]", lambda: (sqrt(pi)/2*erf(1))**2, req=20, wp=40)
add("I39", "I", "NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 14, AccuracyGoal -> Infinity]", lambda: e - 1, req=13)
add("I40", "I", "NIntegrate[Abs[x - 1/3], {x, 0, 1}, Method -> {Automatic, \"SymbolicProcessing\" -> 0}]", lambda: mpf(5)/18)
add("I41", "I", "NIntegrate[1/z, {z, 1, I, -1, -I, 1}, WorkingPrecision -> 30]", lambda: 2*pi*j, req=15, wp=30)
add("I42", "I", "NIntegrate[Sin[x^2], {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: sqrt(pi/8), req=15, wp=30)
add("I43", "I", "NIntegrate[x^(-0.9), {x, 0, 1}, Method -> \"GaussKronrodRule\"]", lambda: mpf(10))
add("I44", "I", "NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}, Method -> \"DoubleExponential\"]", lambda: sqrt(pi))
# a first-order rule cannot reach the default goal: the value to 3 places
# with its message (slwcon) is the intended outcome
add("I45", "I", "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"RiemannRule\"]", lambda: pi/4, req=3,
    kind="value_warn", tags=["slwcon", "maxp"])
add("I46", "I", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 20, PrecisionGoal -> 18]", lambda: sqrt(pi)/2*erf(1), req=18, wp=20)
add("I47", "I", "NIntegrate[BesselJ[0, x], {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: mpf(1), req=15, wp=30)
add("I48", "I", "NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}, WorkingPrecision -> 40]", lambda: pi, req=20, wp=40)
add("I49", "I", "NIntegrate[x^2, {x, 0, 1}, MaxRecursion -> 0]", lambda: mpf(1)/3)
add("I50", "I", "NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> \"LevinRule\"]", lambda: pi/2)

# ---------------- J: misc semantics ----------------
add("J01", "J", "NIntegrate[{Sin[x], Cos[x]}, {x, 0, 1}]", lambda: [1 - cos(1), sin(1)])
add("J02", "J", "NIntegrate[{{x, x^2}, {x^3, 1}}, {x, 0, 1}]", lambda: [[mpf(1)/2, mpf(1)/3], [mpf(1)/4, mpf(1)]])
add("J03", "J", "NIntegrate[ifn[x], {x, 0, 3}]", lambda: 1 - cos(3), setup="ifn = Interpolation[Table[{x, Sin[x]}, {x, 0, 3, 0.1}]];", req=5)
add("J04", "J", "NIntegrate[fnq[x], {x, 0, 1}]", lambda: sqrt(pi)/2*erf(1), setup="fnq[x_?NumericQ] := Exp[-x^2];")
add("J05", "J", "NIntegrate[a x, {x, 0, 1}]", None, expect="uneval")
add("J06", "J", "NIntegrate[x, {x, 0, a}]", None, expect="uneval")
add("J07", "J", "NIntegrate[1/x, {x, 0, 1}]", None, expect="diverge")
add("J08", "J", "NIntegrate[0, {x, 0, 1}]", lambda: mpf(0), abs=True)
add("J09", "J", "NIntegrate[Sin[x]^2 + Cos[x]^2 - 1, {x, 0, 1}]", lambda: mpf(0), abs=True)
add("J10", "J", "N[Integrate[Exp[-x^3] Cos[x], {x, 0, 1}]]", lambda: q(lambda x: exp(-x**3)*cos(x), [0, 1]))
add("J11", "J", "Integrate[Sin[Sin[x]], {x, 0, 1}] // N", lambda: q(lambda x: sin(sin(x)), [0, 1]))
add("J12", "J", "NIntegrate[pw[x], {x, 0, 1}]", lambda: mpf(1)/4, setup="pw[x_] := If[x < 0.5, x, 1 - x];")
add("J13", "J", "NIntegrate[Boole[x > y], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(1)/2, req=6)
add("J14", "J", "NIntegrate[Sqrt[x - 1], {x, 0, 2}]", lambda: mpf(2)/3 + 2*j/3)
add("J15", "J", "NIntegrate[Log[x], {x, -1, 1}]", lambda: -2 + j*pi)
add("J16", "J", "NIntegrate[Exp[-x^2], {x, 0, 1}, {y, 0, 1}]", lambda: sqrt(pi)/2*erf(1))
add("J17", "J", "NIntegrate[1/x^2, {x, 1, Infinity}] + NIntegrate[x, {x, 0, 2}]", lambda: mpf(3))
add("J18", "J", "NIntegrate[Exp[-t^2], {t, 0, 1}] == NIntegrate[Exp[-s^2], {s, 0, 1}]", None, expect="true")
add("J19", "J", "NIntegrate[Sin[x], {x, 0, 1.5`30}]", lambda: 1 - cos(mpf('1.5')), req=9)
add("J20", "J", "NIntegrate[1/Log[x], {x, 0, 1/2}]", lambda: mp.li(mpf(1)/2))
add("J21", "J", "NIntegrate[x^2, {x, 0, 1}, {x, 0, 1}]", None, expect="msg")
add("J22", "J", "NIntegrate[Exp[-x^2], {x, Infinity, -Infinity}]", lambda: -sqrt(pi))
add("J23", "J", "NIntegrate[f2[x], {x, 0, 2}]", lambda: 2 - sin(4)/2,
    setup="f2[x_?NumericQ] := Module[{s = 0.}, Do[s += Cos[x]^2, {k, 1, 1}]; 2 - 2 s];")
add("J24", "J", "NIntegrate[x^2 + y^2 Boole[x < 0], {x, -1, 1}, {y, 0, 1}]", lambda: mpf(2)/3 + mpf(1)/3)

# ---------------- K: principal value ----------------
add("K01", "K", "NIntegrate[1/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\"]", lambda: log(2))
add("K02", "K", "NIntegrate[1/(x - 1), {x, 0, 1, 3}, Method -> \"PrincipalValue\"]", lambda: log(2))
add("K03", "K", "NIntegrate[1/(x - 0.3), {x, 0, 0.3, 1}, Method -> \"PrincipalValue\"]", lambda: log(mpf('0.7')/mpf('0.3')))
add("K04", "K", "NIntegrate[Cos[x]/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\"]", lambda: ci(2) - ci(1))
add("K05", "K", "NIntegrate[1/x, {x, -1, 2}, Method -> \"PrincipalValue\"]", lambda: log(2), note="point not listed")
add("K06", "K", "NIntegrate[1/(x^2 - 1), {x, 0, 1, 2}, Method -> \"PrincipalValue\"]", lambda: -log(3)/2)
add("K07", "K", "NIntegrate[Exp[x]/x, {x, -1, 0, 1}, Method -> \"PrincipalValue\"]", lambda: mp.ei(1) - mp.ei(-1))

# ---------------- X: known open bugs ----------------
def x1():
    a = mpf(7)/4
    return quadosc(lambda x: besselj(mpf(7)/4, a*x)*besselj(mpf(3)/4, a*x), [0, inf], omega=2*a)
add("X01", "X", "NIntegrate[BesselJ[7/4, 7 x/4] BesselJ[3/4, 7 x/4], {x, 0, Infinity}]", x1)
def x2():
    return quadosc(lambda x: besseli(mpf(5)/6, x/5)*besselj(mpf(3)/8, 5*x/8)*besselk(mpf(5)/6, x/5), [0, inf], omega=mpf(5)/8)
add("X02", "X", "NIntegrate[BesselI[5/6, x/5] BesselJ[3/8, 5 x/8] BesselK[5/6, x/5], {x, 0, Infinity}]", x2)

# =====================================================================
# Phase-0 extension (2026-12-05): targets for every phase of the plan in
# docs/design/nintegrate_review.md.  Extra fields read by make_corpus.py:
#   kind  value        -- the value to `req` digits (default)
#         value_or_msg -- the value to `req` digits, OR one of `tags` emitted
#         value_warn   -- the value to `req` digits AND a NIntegrate message
#         uneval       -- unevaluated, with one of `tags`
#         diverge      -- one of `tags` emitted (any value)
#         msg          -- one of `tags` emitted (any outcome)
#         true         -- the expression evaluates to True
#   tags  accepted NIntegrate message tags ([] = any NIntegrate:: tag)
#   tmo   per-case TimeConstrained budget in seconds (default 20)
# References are closed forms or mpmath quadrature only.
# =====================================================================
from mpmath import binomial, factorial

# ---------------- R: region syntax (Phase 4.1) ----------------
add("R01", "R", "NIntegrate[1, {x, y} ∈ Disk[{1, 1}, 1/2]]", lambda: pi/4)
add("R02", "R", "NIntegrate[x^2 + y^2, {x, y} ∈ Disk[]]", lambda: pi/2)
add("R03", "R", "NIntegrate[Exp[-x^2 - y^2], {x, y} ∈ Disk[]]", lambda: pi*(1 - 1/e))
add("R04", "R", "NIntegrate[x^2, {x, y, z} ∈ Ball[]]", lambda: 4*pi/15)
add("R05", "R", "NIntegrate[1, {x, y, z} ∈ Ball[{0, 0, 0}, 2]]", lambda: 32*pi/3)
add("R06", "R", "NIntegrate[x y z, {x, y, z} ∈ Cuboid[{0, 0, 0}, {1, 2, 3}]]", lambda: mpf(9)/2)
add("R07", "R", "NIntegrate[Exp[x + y + z], {x, y, z} ∈ Cuboid[]]", lambda: (e - 1)**3)
add("R08", "R", "NIntegrate[1, {x, y} ∈ Triangle[]]", lambda: mpf(1)/2)
add("R09", "R", "NIntegrate[x y, {x, y} ∈ Triangle[{{0, 0}, {2, 0}, {0, 2}}]]", lambda: mpf(2)/3)
add("R10", "R", "NIntegrate[1, {x, y, z} ∈ Simplex[{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]]", lambda: mpf(1)/6)
add("R11", "R", "NIntegrate[1, {x, y} ∈ Polygon[{{0, 0}, {2, 0}, {2, 1}, {1, 2}, {0, 1}}]]", lambda: mpf(3))  # shoelace area 3 (was 7/2)
add("R12", "R", "NIntegrate[1, {x, y} ∈ ImplicitRegion[x^2/4 + y^2 <= 1, {x, y}]]", lambda: 2*pi)
add("R13", "R", "NIntegrate[1, {x, y} ∈ ImplicitRegion[1 <= x^2 + y^2 <= 4, {x, y}]]", lambda: 3*pi)
add("R14", "R", "NIntegrate[1, {x, y} ∈ Circle[]]", lambda: 2*pi)
add("R15", "R", "NIntegrate[x^2, {x, y} ∈ Circle[{0, 0}, 2]]", lambda: 8*pi)
add("R16", "R", "NIntegrate[1, {x, y, z} ∈ Sphere[]]", lambda: 4*pi)
add("R17", "R", "NIntegrate[z^2, {x, y, z} ∈ Sphere[]]", lambda: 4*pi/3)
add("R18", "R", "NIntegrate[x + y, {x, y} ∈ Line[{{0, 0}, {1, 1}}]]", lambda: sqrt(2))
add("R19", "R", "NIntegrate[1, {x, y} ∈ RegionUnion[Disk[{0, 0}], Disk[{3, 0}]]]", lambda: 2*pi)
add("R20", "R", "NIntegrate[1, {x, y} ∈ RegionIntersection[Disk[{0, 0}], Disk[{1, 0}]]]", lambda: 2*pi/3 - sqrt(3)/2)
add("R21", "R", "NIntegrate[1, {x, y} ∈ ParametricRegion[{r Cos[t], r Sin[t]}, {{r, 0, 1}, {t, 0, 2 Pi}}]]", lambda: pi)
add("R22", "R", "NIntegrate[Exp[x + y], {x, y} ∈ Rectangle[{-1, -1}, {1, 1}]]", lambda: (e - 1/e)**2)
add("R23", "R", "NIntegrate[1, {x, y} ∈ Disk[{0, 0}, 1, {0, Pi}]]", lambda: pi/2)

# ---------------- M: method names (Phase 2.3) ----------------
add("M01", "M", "NIntegrate[Sqrt[x], {x, 0, 1}, Method -> \"LocalAdaptive\"]", lambda: mpf(2)/3)
add("M02", "M", "NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, Method -> \"DoubleExponentialOscillatory\"]", lambda: pi/(2*e))
add("M03", "M", "NIntegrate[BesselJ[0, x], {x, 0, Infinity}, Method -> \"ExtrapolatingOscillatory\"]", lambda: mpf(1))
add("M04", "M", "NIntegrate[Exp[x], {x, 0, 1}, Method -> \"ClenshawCurtisRule\"]", lambda: e - 1)
add("M05", "M", "NIntegrate[Exp[x], {x, 0, 1}, Method -> \"LobattoKronrodRule\"]", lambda: e - 1)
add("M06", "M", "NIntegrate[Exp[-x^2], {x, 0, 3}, Method -> {\"GaussKronrodRule\", \"Points\" -> 5}]", lambda: sqrt(pi)/2*erf(3))
add("M07", "M", "NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"SingularityHandler\" -> \"IMT\"}]", lambda: mpf(2))
add("M08", "M", "NIntegrate[Log[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"SingularityHandler\" -> \"DoubleExponential\"}]", lambda: mpf(-1))
add("M09", "M", "NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"SingularityHandler\" -> \"SidiSin\"}]", lambda: pi)
add("M10", "M", "NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"SingularityHandler\" -> None}]", lambda: e - 1)
add("M11", "M", "NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"MaxErrorIncreases\" -> 100}]", lambda: mpf(2))
add("M12", "M", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"AdaptiveQuasiMonteCarlo\"]", lambda: mpf(1)/4, req=2)
add("M13", "M", "NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}, Method -> \"MultidimensionalRule\"]", lambda: q(lambda x: (exp(x) - 1)/x, [0, 1]))
add("M14", "M", "NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}, Method -> \"CartesianRule\"]", lambda: q(lambda x: (exp(x) - 1)/x, [0, 1]))
add("M15", "M", "NIntegrate[Exp[Cos[2 Pi x] + Cos[2 Pi y] + Cos[2 Pi z]], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, Method -> \"MultiPeriodic\"]", lambda: besseli(0, 1)**3, req=3)
add("M16", "M", "NIntegrate[Exp[-x^2], {x, -1, 1}, Method -> {\"SymbolicPreprocessing\", \"EvenOddSubdivision\" -> True}]", lambda: sqrt(pi)*erf(1))
add("M17", "M", "NIntegrate[Exp[-x^2], {x, 0, Infinity}, Method -> \"UnitCubeRescaling\"]", lambda: sqrt(pi)/2)
add("M18", "M", "NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", Method -> \"ClenshawCurtisRule\"}]", lambda: e - 1)
add("M19", "M", "NIntegrate[Log[x]^2, {x, 0, 1}, Method -> \"DoubleExponential\"]", lambda: mpf(2))
add("M20", "M", "NIntegrate[BesselJ[0, 50 x], {x, 0, 1}, Method -> \"LevinRule\"]", lambda: q(lambda x: besselj(0, 50*x), mp.linspace(0, 1, 40)))
add("M21", "M", "NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"Partitioning\" -> 3}]", lambda: e - 1)
add("M22", "M", "NIntegrate[Exp[-x - y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, Method -> \"AdaptiveMonteCarlo\"]", lambda: (1 - 1/e)**3, req=2)

# ---------------- O: options and messages (Phase 2.1/2.2) ----------------
add("O01", "O", "Module[{c = 0, r}, r = NIntegrate[Exp[x], {x, 0, 1}, EvaluationMonitor :> c++]; If[c > 0, r, \"EvaluationMonitor never called\"]]", lambda: e - 1)
add("O02", "O", "Module[{c = 0, r}, r = NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, EvaluationMonitor :> c++]; If[c > 0, r, \"EvaluationMonitor never called\"]]", lambda: mpf(1)/4)
add("O03", "O", "NIntegrate[Exp[x], {x, 0, 1}, Compiled -> True]", lambda: e - 1)
add("O04", "O", "NIntegrate[Exp[x], {x, 0, 1}, Compiled -> Automatic]", lambda: e - 1)
add("O05", "O", "NIntegrate[Exp[-10^4 (x - 7.3)^2], {x, 0, 20}, MinRecursion -> 3]", lambda: sqrt(pi)/100, kind="value_or_msg", tags=["izero"])
add("O06", "O", "NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, MinRecursion -> 10]", lambda: sqrt(pi)/1000, kind="value_or_msg", tags=["izero"])
add("O07", "O", "NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}, MaxPoints -> 100]", lambda: 2*sqrt(mpf('0.3')) + 2*sqrt(mpf('0.7')), kind="value_or_msg", tags=["maxp"])
add("O08", "O", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Bar -> 2]", None, kind="uneval", tags=["optx"])
add("O09", "O", "NIntegrate[x, {x, a, 1}]", None, kind="uneval", tags=["nlim"])
add("O10", "O", "NIntegrate[x y, {x, 0, 1}, {y, 0, b}]", None, kind="uneval", tags=["nlim"])
add("O11", "O", "NIntegrate[Log[Abs[x - 0.3]], {x, 0, 1}, MaxRecursion -> 1]", lambda: sum(t*log(t) - t for t in (mpf('0.3'), mpf('0.7'))), kind="value_or_msg", tags=["ncvb"])
add("O12", "O", "NIntegrate[Exp[x], {x, 0, 1}, PrecisionGoal -> 20]", lambda: e - 1, req=14, kind="value_warn", tags=[])
add("O13", "O", "NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> Automatic]", lambda: mpf(5)/18)
add("O14", "O", "NIntegrate[Exp[x], {x, 0, 1}, Method -> 123]", None, kind="uneval", tags=["method"])
add("O15", "O", "NIntegrate[Exp[-x], {x, 0, 40}, AccuracyGoal -> 4]", lambda: 1 - exp(-40), req=4)
add("O16", "O", "NIntegrate[Exp[x y], {x, 0, 1}, {y, 0, 1}, MaxPoints -> 50]", lambda: q(lambda x: (exp(x) - 1)/x, [0, 1]), kind="value_or_msg", tags=["maxp"])
add("O17", "O", "NIntegrate[Sin[1/x], {x, 0.001, 1}, PrecisionGoal -> 6]", lambda: q(lambda x: sin(1/x), mp.linspace(mpf('0.001'), 1, 400)), req=6)
add("O18", "O", "NIntegrate[Abs[x - 1/3], {x, 0, 1}, Exclusions -> None]", lambda: mpf(5)/18)
add("O19", "O", "NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"BogusSubOption\" -> 3}]", None, kind="msg", tags=[])
add("O20", "O", "NIntegrate[x, {x, 0, 1}, {y, 0, 1}, {x, 0, 1}]", None, kind="msg", tags=[])

# ---------------- P: Floor-type discontinuities (Phase 4.2) ----------------
add("P01", "P", "NIntegrate[Floor[3 x] Exp[x], {x, 0, 1}]", lambda: sum(k*(exp(mpf(k + 1)/3) - exp(mpf(k)/3)) for k in range(3)))
add("P02", "P", "NIntegrate[Ceiling[x^2], {x, 0, 2}]", lambda: sum(k*(sqrt(k) - sqrt(k - 1)) for k in range(1, 5)))
add("P03", "P", "NIntegrate[Round[x], {x, 0, 3.7}]", lambda: mpf('6.8'))
add("P04", "P", "NIntegrate[Mod[x, 1], {x, 0, 3.5}]", lambda: mpf('1.625'))
add("P05", "P", "NIntegrate[FractionalPart[x^2], {x, 0, 2}]", lambda: mpf(8)/3 - sum(k*(sqrt(k + 1) - sqrt(k)) for k in range(1, 4)))
add("P06", "P", "NIntegrate[IntegerPart[2 x], {x, 0, 1.7}]", lambda: mpf('2.1'))
add("P07", "P", "NIntegrate[Floor[x] Sin[x], {x, 0, 10}]", lambda: sum(k*(cos(k) - cos(k + 1)) for k in range(10)))
add("P08", "P", "NIntegrate[Mod[3 x, 2] Exp[-x], {x, 0, 4}]", lambda: q(lambda x: (3*x - 2*mp.floor(3*x/2))*exp(-x), [mpf(2*k)/3 for k in range(7)]))
add("P09", "P", "NIntegrate[Floor[1/x], {x, 1/100, 1}]", lambda: mp.harmonic(100) - 1)
add("P10", "P", "NIntegrate[UnitStep[Sin[x]], {x, 0, 10}]", lambda: 2*pi)
add("P11", "P", "NIntegrate[Sign[Cos[x]], {x, 0, 5}]", lambda: 5 - 2*pi)
add("P12", "P", "NIntegrate[Clip[x, {0.2, 0.6}], {x, 0, 1}]", lambda: mpf('0.44'))

# ---------------- S: symmetric ranges (Phase 4.2, EvenOddSubdivision) ----------------
add("S01", "S", "NIntegrate[x^3 Exp[-x^2], {x, -3, 3}]", lambda: mpf(0), abs=True)
add("S02", "S", "NIntegrate[Sin[x]^3, {x, -Pi, Pi}]", lambda: mpf(0), abs=True)
add("S03", "S", "NIntegrate[Exp[-x^2] Cos[x], {x, -2, 2}]", lambda: q(lambda x: exp(-x**2)*cos(x), [-2, 0, 2]))
add("S04", "S", "NIntegrate[Sqrt[Abs[x]], {x, -1, 1}]", lambda: mpf(4)/3)
add("S05", "S", "NIntegrate[x^2/(1 + x^4), {x, -Infinity, Infinity}]", lambda: pi/sqrt(2))
add("S06", "S", "NIntegrate[x Sin[x], {x, -10, 10}]", lambda: 2*(sin(10) - 10*cos(10)))
add("S07", "S", "NIntegrate[Cos[x]/Sqrt[Abs[x]], {x, -1, 1}]", lambda: 2*q(lambda x: cos(x)/sqrt(x), [0, 1]))
add("S08", "S", "NIntegrate[x^5/(1 + x^6), {x, -5, 5}]", lambda: mpf(0), abs=True)

# ---------------- W: WorkingPrecision on contours / PV / MC / cubature (Phase 1.4, 4.4) ----------------
add("W01", "W", "NIntegrate[z^2, {z, 0, I}, WorkingPrecision -> 30]", lambda: -j/3, req=15, wp=30)
add("W02", "W", "NIntegrate[1/z, {z, 1, I, -1, -I, 1}, WorkingPrecision -> 50]", lambda: 2*pi*j, req=25, wp=50)
add("W03", "W", "NIntegrate[1/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\", WorkingPrecision -> 30]", lambda: log(2), req=15, wp=30)
add("W04", "W", "NIntegrate[Cos[x]/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\", WorkingPrecision -> 30]", lambda: ci(2) - ci(1), req=15, wp=30)
add("W05", "W", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\", WorkingPrecision -> 30]", lambda: mpf(1)/4, req=15, wp=30, kind="value_or_msg", tags=["precw"])
add("W06", "W", "NIntegrate[Exp[I z], {z, 0, I Infinity}, WorkingPrecision -> 30]", lambda: j, req=15, wp=30)
add("W07", "W", "NIntegrate[Exp[z], {z, 0, 1 + I}, WorkingPrecision -> 30]", lambda: exp(1 + j) - 1, req=15, wp=30)
add("W08", "W", "NIntegrate[1/(x + I), {x, -1, 1}, WorkingPrecision -> 30]", lambda: -j*pi/2, req=15, wp=30)
add("W09", "W", "NIntegrate[Exp[x + y], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", lambda: (e - 1)**2, req=20, wp=30)
add("W10", "W", "NIntegrate[Exp[-x - y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, WorkingPrecision -> 30]", lambda: (1 - 1/e)**3, req=20, wp=30)
add("W11", "W", "NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 100]", lambda: sqrt(pi)/2*erf(1), req=50, wp=100)
add("W12", "W", "NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: pi/(2*e), req=15, wp=30)
add("W13", "W", "NIntegrate[Floor[3 x] Exp[x], {x, 0, 1}, WorkingPrecision -> 30]", lambda: sum(k*(exp(mpf(k + 1)/3) - exp(mpf(k)/3)) for k in range(3)), req=15, wp=30, tmo=60)
add("W14", "W", "NIntegrate[1/Sqrt[Abs[x - 3/10]], {x, 0, 1}, WorkingPrecision -> 30]", lambda: 2*sqrt(mpf(3)/10) + 2*sqrt(mpf(7)/10), req=15, wp=30)
add("W15", "W", "NIntegrate[x y, {x, 0, 1}, {y, 0, x}, WorkingPrecision -> 30]", lambda: mpf(1)/8, req=15, wp=30)

# ---------------- V: variable-bound 2-D / 3-D (Phase 3.2) ----------------
add("V01", "V", "NIntegrate[x y, {x, 0, 1}, {y, 0, 1 - x}]", lambda: mpf(1)/24)
add("V02", "V", "NIntegrate[x, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}]", lambda: mpf(1)/24)
add("V03", "V", "NIntegrate[x^2, {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}]", lambda: pi/4)
add("V04", "V", "NIntegrate[1, {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}, {z, -Sqrt[1 - x^2 - y^2], Sqrt[1 - x^2 - y^2]}]", lambda: 4*pi/3)
add("V05", "V", "NIntegrate[Exp[x + y], {x, 0, 1}, {y, x, 1}]", lambda: (e - 1)**2/2)
add("V06", "V", "NIntegrate[Exp[-y], {x, 0, 1}, {y, x, Infinity}]", lambda: 1 - 1/e)
add("V07", "V", "NIntegrate[Sin[x y], {x, 0, 2}, {y, 0, x^2}]", lambda: q(lambda x: (1 - cos(x**3))/x, [0, 1, 2]))
add("V08", "V", "NIntegrate[1/(1 + x + y), {x, 0, 1}, {y, 0, x}]", lambda: q(lambda x: log((1 + 2*x)/(1 + x)), [0, 1]))
add("V09", "V", "NIntegrate[x y z, {x, 0, 1}, {y, 0, x}, {z, 0, y}]", lambda: mpf(1)/48)
add("V10", "V", "NIntegrate[Sqrt[x^2 + y^2], {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}]", lambda: 2*pi/3)
add("V11", "V", "NIntegrate[1, {x, 0, 1}, {y, x^2, Sqrt[x]}]", lambda: mpf(1)/3)
add("V12", "V", "NIntegrate[Exp[-x^2], {x, 0, Infinity}, {y, 0, x}]", lambda: mpf(1)/2)

# ---------------- N: infinite multi-D (Phase 3.3) ----------------
RR = "{x, -Infinity, Infinity}, {y, -Infinity, Infinity}"
add("N01", "N", "NIntegrate[1/(1 + x^2 + y^2)^2, %s]" % RR, lambda: pi)
add("N02", "N", "NIntegrate[1/(1 + x^2 + y^2)^(3/2), %s]" % RR, lambda: 2*pi)
add("N03", "N", "NIntegrate[1/(1 + x^2 + y^2 + z^2)^2, %s, {z, -Infinity, Infinity}]" % RR, lambda: pi**2, tmo=10)
add("N04", "N", "NIntegrate[1/(1 + x^2 + y^2 + z^2)^3, %s, {z, -Infinity, Infinity}]" % RR, lambda: pi**2/4, tmo=10)
add("N05", "N", "NIntegrate[1/((1 + x^2) (1 + y^2)), %s]" % RR, lambda: pi**2)
add("N06", "N", "NIntegrate[Exp[-x^2 - y^2] (x^2 + y^2), %s]" % RR, lambda: pi)
add("N07", "N", "NIntegrate[Exp[-x - y^2], {x, 0, Infinity}, {y, -Infinity, Infinity}]", lambda: sqrt(pi))
add("N08", "N", "NIntegrate[Exp[-x^2 - y^2 - z^2], %s, {z, -Infinity, Infinity}]" % RR, lambda: pi*sqrt(pi))
add("N09", "N", "NIntegrate[Exp[-y^2]/(1 + x^2)^2, %s]" % RR, lambda: pi/2*sqrt(pi))
add("N10", "N", "NIntegrate[Exp[-(x + y)^2], {x, 0, Infinity}, {y, 0, Infinity}]", lambda: mpf(1)/2)

# ---------------- Q: 6-D .. 12-D smooth boxes (Phase 1.3) ----------------
def _box(d):
    vs = ["x%d" % i for i in range(1, d + 1)]
    return vs, ", ".join("{%s, 0, 1}" % v for v in vs)
def _corner(d):
    # int over [0,1]^d of (1 + s)^-(d+1), s = sum x_i; G is a d-th antiderivative.
    G = lambda s: mpf(-1)**d/(factorial(d)*(1 + mpf(s)))
    return sum(mpf(-1)**(d - k)*binomial(d, k)*G(k) for k in range(d + 1))
_v6, _b6 = _box(6); _v7, _b7 = _box(7); _v8, _b8 = _box(8); _v10, _b10 = _box(10); _v12, _b12 = _box(12)
add("Q01", "Q", "NIntegrate[Exp[-(%s)], %s]" % (" + ".join(_v6), _b6), lambda: (1 - 1/e)**6)
add("Q02", "Q", "NIntegrate[Cos[%s], %s]" % (" + ".join(_v6), _b6), lambda: (((exp(j) - 1)/j)**6).real)
add("Q03", "Q", "NIntegrate[%s, %s]" % (" ".join(_v8), _b8), lambda: mpf(1)/256)
add("Q04", "Q", "NIntegrate[(%s)^2, %s]" % (" + ".join(_v8), _b8), lambda: mpf(8)/3 + mpf(56)/4)
add("Q05", "Q", "NIntegrate[%s, %s]" % (" + ".join(v + "^2" for v in _v10), _b10), lambda: mpf(10)/3)
add("Q06", "Q", "NIntegrate[Exp[-(%s)], %s]" % (" + ".join(v + "^2" for v in _v6), _b6), lambda: (sqrt(pi)/2*erf(1))**6)
add("Q07", "Q", "NIntegrate[1/(1 + %s)^9, %s]" % (" + ".join(_v8), _b8), lambda: _corner(8), req=6)
add("Q08", "Q", "NIntegrate[%s, %s]" % (" ".join("1/(1 + (%s - 1/2)^2)" % v for v in _v6), _b6), lambda: (2*atan(mpf(1)/2))**6)
add("Q09", "Q", "NIntegrate[(%s)^2, %s]" % (" + ".join(_v7), _b7), lambda: mpf(7)/3 + mpf(42)/4)
add("Q10", "Q", "NIntegrate[%s, %s]" % (" + ".join(_v12), _b12), lambda: mpf(6), req=6)

# ---------------- L: Boole / UnitStep over a constant box (Phase 1.2) ----------------
add("L01", "L", "NIntegrate[Boole[x + y <= 1], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(1)/2, req=6)
add("L02", "L", "NIntegrate[Boole[x^2 + y^2 + z^2 <= 1], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]", lambda: 4*pi/3, req=6)
add("L03", "L", "NIntegrate[UnitStep[1 - x^2 - y^2], {x, -1, 1}, {y, -1, 1}]", lambda: pi, req=6)
add("L04", "L", "NIntegrate[Boole[x y > 1/4], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(3)/4 - log(4)/4, req=6)
add("L05", "L", "NIntegrate[Boole[a^2 + b^2 + c^2 + d^2 <= 1], {a, -1, 1}, {b, -1, 1}, {c, -1, 1}, {d, -1, 1}]", lambda: pi**2/2, req=5)
add("L06", "L", "NIntegrate[Exp[x] Boole[y <= x], {x, 0, 1}, {y, 0, 1}]", lambda: mpf(1), req=6)
add("L07", "L", "NIntegrate[(x^2 + y^2) Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]", lambda: pi/2, req=6)

# ---------------- annotations of the original 219 cases ----------------
# ---------------- Y: oscillatory integrals on infinite ranges, convergent and
# divergent (the divergence screen).  A divergent verdict is derived from the
# half-period integrals, which must tend to 0 for the improper integral to
# converge: x^p Sin[x] (p >= 0) and Log[x] Sin[x] do not; under u = x^2,
# x Cos[x^2] = Cos[u]/2 and x^2 Sin[x^2] = Sqrt[u] Sin[u]/2 do not;
# Sqrt[x] Sin[x^2] = u^(-1/4) Sin[u]/2 does. ----------------
add("Y01", "Y", "NIntegrate[Sin[x] Sqrt[x], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y02", "Y", "NIntegrate[Sin[x], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y03", "Y", "NIntegrate[x Sin[x], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y04", "Y", "NIntegrate[Exp[x/10] Cos[x], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y05", "Y", "NIntegrate[x Cos[x^2], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y06", "Y", "NIntegrate[x^2 Sin[x^2], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y07", "Y", "NIntegrate[Sqrt[x] BesselJ[0, x], {x, 0, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y08", "Y", "NIntegrate[Cos[x], {x, -Infinity, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y09", "Y", "NIntegrate[x Sin[x], {x, -Infinity, Infinity}]", None, kind="diverge", tags=["slwcon"])
add("Y10", "Y", "NIntegrate[Sin[x] Sqrt[x], {x, 0, Infinity}, WorkingPrecision -> 30]", None, kind="diverge", tags=["slwcon"], wp=30)
add("Y11", "Y", "NIntegrate[x Cos[x^2], {x, 0, Infinity}, WorkingPrecision -> 30]", None, kind="diverge", tags=["slwcon"], wp=30)
add("Y12", "Y", "NIntegrate[Sin[x] Sqrt[x], {x, 0, Infinity}, Method -> \"LevinRule\"]", None, kind="diverge", tags=["slwcon"])
add("Y13", "Y", "NIntegrate[Sqrt[x] Sin[x^2], {x, 0, Infinity}]", lambda: gamma(mpf(3)/4)*sin(3*pi/8)/2)
add("Y14", "Y", "NIntegrate[Sin[x]/x^(3/10), {x, 0, Infinity}]", lambda: gamma(mpf(7)/10)*sin(7*pi/20))
add("Y15", "Y", "NIntegrate[Sin[x] Log[x]/x, {x, 0, Infinity}]", lambda: -euler*pi/2)
add("Y16", "Y", "NIntegrate[Sin[x]/Log[x + 2], {x, 0, Infinity}]", lambda: quadosc(lambda x: sin(x)/log(x + 2), [0, inf], omega=1))
add("Y17", "Y", "NIntegrate[Cos[x] Exp[x/10], {x, -Infinity, 0}]", lambda: mpf(10)/101)
add("Y18", "Y", "NIntegrate[Cos[x]/(1 + x^2), {x, -Infinity, Infinity}, WorkingPrecision -> 30]", lambda: pi/e, req=25, wp=30)
add("Y19", "Y", "NIntegrate[Sin[x]/x, {x, -Infinity, Infinity}, WorkingPrecision -> 30]", lambda: pi, req=25, wp=30)
add("Y20", "Y", "NIntegrate[Sqrt[x] Sin[x^2], {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: gamma(mpf(3)/4)*sin(3*pi/8)/2, req=25, wp=30)
add("Y21", "Y", "NIntegrate[BesselJ[0, x] BesselJ[1, x], {x, 0, Infinity}, WorkingPrecision -> 30]", lambda: mpf(1)/2, req=25, wp=30)
add("Y22", "Y", "NIntegrate[x^(1/3 + I/5), {x, 0, 1/2}, WorkingPrecision -> 40]", lambda: mpf(1)/2**(mpf(4)/3 + j/5)/(mpf(4)/3 + j/5), req=35, wp=40)
add("Y23", "Y", "NIntegrate[1/Sqrt[x - 1/7], {x, 1/7, 10/37}, WorkingPrecision -> 40]", lambda: 2*sqrt(mpf(33)/259), req=35, wp=40)
add("Y24", "Y", "NIntegrate[1/Sqrt[1 - x], {x, 1/3, 1}, WorkingPrecision -> 40]", lambda: 2*sqrt(mpf(2)/3), req=35, wp=40)
# ---------------- M (cont.): the preprocessors ----------------
add("M23", "M", "NIntegrate[Exp[-x^2], {x, -1, 1}, Method -> {\"SymbolicPreprocessing\", \"EvenOddSubdivision\" -> False, Method -> \"GaussKronrodRule\"}]", lambda: sqrt(pi)*erf(1))
add("M24", "M", "NIntegrate[UnitStep[x - 1/3] Exp[x], {x, 0, 1}, Method -> {\"SymbolicPreprocessing\", \"SymbolicPiecewiseSubdivision\" -> True}]", lambda: e - exp(mpf(1)/3))
add("M25", "M", "NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}, Method -> {\"UnitCubeRescaling\", Method -> \"GaussKronrodRule\"}]", lambda: sqrt(pi))
add("M26", "M", "NIntegrate[1/(1 + x^2), {x, -Infinity, 0}, Method -> \"UnitCubeRescaling\"]", lambda: pi/2)
add("M27", "M", "NIntegrate[x y, {x, 0, 1}, {y, 0, x}, Method -> \"UnitCubeRescaling\"]", lambda: mpf(1)/8)
add("M28", "M", "NIntegrate[x y, {x, 0, 1}, {y, 0, x}, Method -> {\"UnitCubeRescaling\", \"FunctionalRangeChange\" -> False}]", lambda: mpf(1)/8)
add("M29", "M", "NIntegrate[Exp[-x], {x, Infinity, 0}, Method -> \"UnitCubeRescaling\"]", lambda: mpf(-1))
add("M30", "M", "NIntegrate[Exp[-x^2], {x, 0, Infinity}, Method -> \"UnitCubeRescaling\", WorkingPrecision -> 30]", lambda: sqrt(pi)/2, req=25, wp=30)
add("M31", "M", "NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> {\"UnitCubeRescaling\", \"Foo\" -> 1}]", None, kind="uneval", tags=["optx"])
add("M32", "M", "NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> {\"SymbolicPreprocessing\", \"EvenOddSubdivision\" -> 3}]", None, kind="uneval", tags=["badopt"])

ANNOT = {
    # narrow peaks: the right value, or NIntegrate::izero -- never a silent 0.
    "D13": dict(kind="value_or_msg", tags=["izero"]),
    "F04": dict(kind="value_or_msg", tags=["izero"]),
    "F08": dict(kind="value_or_msg", tags=["izero"]),
    "I10": dict(kind="value_or_msg", tags=["izero"]),
    "I09": dict(kind="value_or_msg", tags=["ncvb"]),
    "I11": dict(kind="value_or_msg", tags=["maxp"]),
    "C19": dict(kind="diverge", tags=[]),
    "J07": dict(kind="diverge", tags=[]),
    "J05": dict(kind="uneval", tags=["inumr"]),
    "J06": dict(kind="uneval", tags=["nlim"]),
    "J21": dict(kind="msg", tags=[]),
    "I34": dict(kind="uneval", tags=["optx"]),
    "I35": dict(kind="uneval", tags=["method"]),
    "J18": dict(kind="true", tags=[]),
    "E21": dict(tmo=20),
    "H09": dict(tmo=30),
    # 3-8 s locally: headroom for a loaded or slower runner
    "H19": dict(tmo=60), "J10": dict(tmo=60), "J11": dict(tmo=60),
    "N08": dict(tmo=60), "V04": dict(tmo=60), "W10": dict(tmo=60),
}
for _c in C:
    _c.update(ANNOT.get(_c["id"], {}))
