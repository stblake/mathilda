"""cases.py -- the piecewise / discontinuous-integrand battery of benchmark 275.

Each case: (id, group, expression, exact value).  The expression is the
NIntegrate call as typed (Mathilda and the reference read the same text); the
exact value is an mpmath expression (evaluated by gen_corpus.py at 50 digits),
derived by hand -- the derivation of the less obvious ones is in the comment
beside it.  No system under test is ever the reference.

Groups:
  A  1-D jumps and kinks
  B  2-D indicator regions (linear, quadratic, curved, nested)
  C  2-D kinks and lattice heads (Abs, Max, Min, Sign, Floor, Clip, Ramp)
  D  infinite ranges with indicators, smooth x indicator products
  E  non-polynomial conditions
  F  3-D
  G  4-D
  H  dependent bounds and WorkingPrecision
"""

CASES = [
    # ---- A: 1-D -------------------------------------------------------
    ("A01", "1-D", "NIntegrate[If[x < 1/3, 1, 0], {x, 0, 1}]", "mpf(1)/3"),
    ("A02", "1-D", "NIntegrate[Boole[x^2 < 1/2], {x, 0, 1}]", "1/sqrt(2)"),
    ("A03", "1-D", "NIntegrate[UnitStep[x - 3/10] Exp[x], {x, 0, 1}]", "e - exp(mpf(3)/10)"),
    ("A04", "1-D", "NIntegrate[Piecewise[{{x^2, x < 1/2}, {1 - x, x >= 1/2}}], {x, 0, 1}]", "mpf(1)/6"),
    ("A05", "1-D", "NIntegrate[Abs[x - 1/3], {x, 0, 1}]", "mpf(5)/18"),
    ("A06", "1-D", "NIntegrate[Floor[3 x], {x, 0, 1}]", "mpf(1)"),
    ("A07", "1-D", "NIntegrate[Sign[x - 1/4], {x, 0, 1}]", "mpf(1)/2"),
    ("A08", "1-D", "NIntegrate[Max[x, 1 - x], {x, 0, 1}]", "mpf(3)/4"),
    # ---- B: 2-D regions -------------------------------------------------
    ("B01", "2-D region", "NIntegrate[Boole[x^2 + y^2 < 1], {x, -1, 1}, {y, -1, 1}]", "pi"),
    ("B02", "2-D region", "NIntegrate[Boole[x^2 + y^2 < 1], {x, 0, 1}, {y, 0, 1}]", "pi/4"),
    ("B03", "2-D region", "NIntegrate[If[x^2 + y^2 < 1, 1, 0], {x, -1, 1}, {y, -1, 1}]", "pi"),
    # area of x y < 1/2 in the unit square: 1 - int_{1/2}^1 (1 - 1/(2x)) dx
    ("B04", "2-D region", "NIntegrate[Boole[x y < 1/2], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/2 + log(2)/2"),
    ("B05", "2-D region", "NIntegrate[If[y < x, 1, 0], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/2"),
    ("B06", "2-D region", "NIntegrate[If[x + y < 1, x y, 0], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/24"),
    ("B07", "2-D region", "NIntegrate[UnitStep[x - y] x, {x, 0, 1}, {y, 0, 1}]", "mpf(1)/3"),
    ("B08", "2-D region", "NIntegrate[Piecewise[{{1, x < y^2}}, 0], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/3"),
    ("B09", "2-D region", "NIntegrate[HeavisideTheta[x - y], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/2"),
    ("B10", "2-D region", "NIntegrate[Boole[x^2 + y^2 < 1/4] (x^2 + y^2), {x, -1, 1}, {y, -1, 1}]", "pi/32"),
    ("B11", "2-D region", "NIntegrate[Boole[1/4 < x^2 + y^2 < 1], {x, -1, 1}, {y, -1, 1}]", "3*pi/4"),
    ("B12", "2-D region", "NIntegrate[Boole[Abs[x] + Abs[y] < 1], {x, -1, 1}, {y, -1, 1}]", "mpf(2)"),
    ("B13", "2-D region", "NIntegrate[If[x < 1/2, If[y < 1/2, 1, 2], 3], {x, 0, 1}, {y, 0, 1}]", "mpf(9)/4"),
    # area of x y > 1 in [0, 2]^2: int_{1/2}^2 (2 - 1/x) dx
    ("B14", "2-D region", "NIntegrate[Boole[x y > 1], {x, 0, 2}, {y, 0, 2}]", "3 - 2*log(2)"),
    ("B15", "2-D region", "NIntegrate[Boole[y < x^2], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/3"),
    ("B16", "2-D region", "NIntegrate[UnitStep[1 - x^2 - y^2], {x, 0, 1}, {y, 0, 1}]", "pi/4"),
    ("B17", "2-D region", "NIntegrate[Boole[x^2 + 2 y^2 < 1], {x, -1, 1}, {y, -1, 1}]", "pi/sqrt(2)"),
    ("B18", "2-D region", "NIntegrate[If[(x - 1/2)^2 + (y - 1/2)^2 < 1/9, 1, 0], {x, 0, 1}, {y, 0, 1}]", "pi/9"),
    ("B19", "2-D region", "NIntegrate[Which[x + y < 1/2, 1, x + y < 3/2, 2, True, 3], {x, 0, 1}, {y, 0, 1}]",
     # areas 1/8, 3/4, 1/8
     "mpf(1)/8 + 2*mpf(3)/4 + 3*mpf(1)/8"),
    ("B20", "2-D region", "NIntegrate[If[x > y && x + y < 1, 1, 0], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/4"),
    # ---- C: 2-D kinks and lattice heads ---------------------------------
    ("C01", "2-D kink", "NIntegrate[Abs[x - y], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/3"),
    ("C02", "2-D kink", "NIntegrate[Max[x, y], {x, 0, 1}, {y, 0, 1}]", "mpf(2)/3"),
    ("C03", "2-D kink", "NIntegrate[Min[x, y], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/3"),
    # int_{x>y} x - int_{x<y} x = 1/3 - 1/6
    ("C04", "2-D kink", "NIntegrate[Sign[x - y] x, {x, 0, 1}, {y, 0, 1}]", "mpf(1)/6"),
    ("C05", "2-D kink", "NIntegrate[Floor[x + y], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/2"),
    ("C06", "2-D kink", "NIntegrate[Floor[2 x] Floor[3 y], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/2"),
    # x + y is symmetric about 1 and so is the clip window
    ("C07", "2-D kink", "NIntegrate[Clip[x + y, {1/2, 3/2}], {x, 0, 1}, {y, 0, 1}]", "mpf(1)"),
    ("C08", "2-D kink", "NIntegrate[Ramp[x - y], {x, 0, 1}, {y, 0, 1}]", "mpf(1)/6"),
    ("C09", "2-D kink", "NIntegrate[Abs[x^2 + y^2 - 1], {x, 0, 1}, {y, 0, 1}]",
     # int (1 - r^2) over the quarter disk (pi/8) + int (r^2 - 1) outside it
     # in the square: int_square (x^2+y^2-1) = -1/3, so outside = -1/3 + pi/8
     "pi/8 + (-mpf(1)/3 + pi/8)"),
    ("C10", "2-D kink", "NIntegrate[Floor[4 x y], {x, 0, 1}, {y, 0, 1}]",
     # sum_{k=1}^{3} area(4xy >= k) = sum (1 - k/4 + (k/4) log(k/4))
     "sum([1 - mpf(k)/4 + mpf(k)/4*log(mpf(k)/4) for k in (1, 2, 3)])"),
    # ---- D: infinite ranges / smooth x indicator -------------------------
    ("D01", "infinite", "NIntegrate[Exp[-x] Boole[x < 2], {x, 0, Infinity}]", "1 - exp(-2)"),
    # int_0^1 s e^-s ds
    ("D02", "infinite", "NIntegrate[Exp[-x - y] Boole[x + y < 1], {x, 0, Infinity}, {y, 0, Infinity}]", "1 - 2/e"),
    ("D03", "infinite", "NIntegrate[Exp[-x^2 - y^2] Boole[x^2 + y^2 < 1], {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]",
     "pi*(1 - exp(-1))"),
    ("D04", "infinite", "NIntegrate[Exp[-x^2 - y^2] UnitStep[x - y], {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]",
     "pi/2"),
    ("D05", "infinite", "NIntegrate[Exp[-x - y] If[x + y > 1, 1, 0], {x, 0, Infinity}, {y, 0, Infinity}]", "2/e"),
    # int_0^1 2 pi r/(1+r^2)^2 dr
    ("D06", "infinite", "NIntegrate[Boole[x^2 + y^2 < 1]/(1 + x^2 + y^2)^2, {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]",
     "pi/2"),
    ("D07", "smooth x indicator", "NIntegrate[Exp[-x - y] Boole[x + y < 1], {x, 0, 1}, {y, 0, 1}]", "1 - 2/e"),
    # int_0^{pi/2} int_x^{pi/2} sin(x+y) dy dx = int (cos 2x + sin x) dx
    ("D08", "smooth x indicator", "NIntegrate[Sin[x + y] If[x < y, 1, 0], {x, 0, Pi/2}, {y, 0, Pi/2}]", "mpf(1)"),
    ("D09", "smooth x indicator", "NIntegrate[Exp[x y] Boole[x^2 + y^2 < 1], {x, -1, 1}, {y, -1, 1}]",
     # the inner integral in closed form: int_{-s}^{s} e^{x y} dy = 2 sinh(x s)/x, s = sqrt(1 - x^2)
     "quad(lambda t: 2*sinh(t*sqrt(1 - t*t))/t if t != 0 else mpf(2), [-1, 0, 1])"),
    ("D10", "infinite", "NIntegrate[Exp[-x - y - z] Boole[x + y + z < 1], {x, 0, Infinity}, {y, 0, Infinity}, {z, 0, Infinity}]",
     "1 - 5/(2*e)"),
    # ---- E: non-polynomial conditions ------------------------------------
    ("E01", "non-polynomial", "NIntegrate[Boole[Sin[x] > 1/2], {x, 0, Pi}]", "2*pi/3"),
    ("E02", "non-polynomial", "NIntegrate[Boole[Sin[x] > y], {x, 0, Pi}, {y, 0, 1}]", "mpf(2)"),
    ("E03", "non-polynomial", "NIntegrate[If[y < Exp[-x], 1, 0], {x, 0, 2}, {y, 0, 1}]", "1 - exp(-2)"),
    # S = x + y on [0, 2 pi] with the triangular density: int s sin s + int (2pi - s)(-sin s)
    ("E04", "non-polynomial", "NIntegrate[Abs[Sin[x + y]], {x, 0, Pi}, {y, 0, Pi}]", "2*pi"),
    ("E05", "non-polynomial", "NIntegrate[Exp[-x] Boole[y < Sin[x]], {x, 0, Pi}, {y, 0, 1}]", "(1 + exp(-pi))/2"),
    ("E06", "non-polynomial", "NIntegrate[Boole[Cos[x y] > 1/2], {x, 0, 2}, {y, 0, 2}]",
     # x y < pi/3: area = c (1 + log(4/c)) with c = pi/3 (c < 4)
     "pi/3*(1 + log(4/(pi/3)))"),
    ("E07", "non-polynomial", "NIntegrate[Boole[Log[1 + x] > y], {x, 0, 1}, {y, 0, 1}]",
     # int_0^1 log(1+x) dx
     "2*log(2) - 1"),
    # ---- F: 3-D -----------------------------------------------------------
    ("F01", "3-D", "NIntegrate[If[z < x + y, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(5)/6"),
    ("F02", "3-D", "NIntegrate[Boole[x^2 + y^2 + z^2 < 1], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]", "4*pi/3"),
    ("F03", "3-D", "NIntegrate[Boole[x + y + z < 1], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(1)/6"),
    ("F04", "3-D", "NIntegrate[If[x + y + z < 1, x y z, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(1)/720"),
    ("F05", "3-D", "NIntegrate[Max[x, y, z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(3)/4"),
    ("F06", "3-D", "NIntegrate[Min[x, y, z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(1)/4"),
    # E|T - U|, T = x + y, U = 2 z: E[T^2]/2 = (1/6 + 1)/2
    ("F07", "3-D", "NIntegrate[Abs[x + y - 2 z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(7)/12"),
    # P(xyz < c) = c (1 - log c + log(c)^2/2)
    ("F08", "3-D", "NIntegrate[Boole[x y z < 1/8], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]",
     "mpf(1)/8*(1 - log(mpf(1)/8) + log(mpf(1)/8)**2/2)"),
    ("F09", "3-D", "NIntegrate[UnitStep[x - y] UnitStep[y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(1)/6"),
    # E floor(S), S Irwin-Hall(3): P(S >= 1) + P(S >= 2)
    ("F10", "3-D", "NIntegrate[Floor[x + y + z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(1)"),
    ("F11", "3-D", "NIntegrate[Sign[x + y - z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "mpf(2)/3"),
    ("F12", "3-D", "NIntegrate[Boole[x^2 + y^2 < z^2], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "pi/12"),
    # 1/8 + (1/3 - 1/32) + (1/3 - 1/32)
    ("F13", "3-D", "NIntegrate[Piecewise[{{x, x > y + z}, {y, y > z}}, z], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]",
     "mpf(35)/48"),
    ("F14", "3-D", "NIntegrate[(x^2 + y^2 + z^2) Boole[x^2 + y^2 + z^2 < 1], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]",
     "4*pi/5"),
    # ---- G: 4-D -----------------------------------------------------------
    ("G01", "4-D", "NIntegrate[Boole[x + y + z + w < 1], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]", "mpf(1)/24"),
    ("G02", "4-D", "NIntegrate[Boole[x^2 + y^2 + z^2 + w^2 < 1], {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1}]",
     "pi**2/2"),
    # 1 - int_0^1 w^3/6 dw
    ("G03", "4-D", "NIntegrate[If[w < x + y + z, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]", "mpf(23)/24"),
    ("G04", "4-D", "NIntegrate[Max[x, y, z, w], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]", "mpf(4)/5"),
    ("G05", "4-D", "NIntegrate[Abs[x - y] Abs[z - w], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]", "mpf(1)/9"),
    ("G06", "4-D", "NIntegrate[Boole[x y < z w], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, {w, 0, 1}]", "mpf(1)/2"),
    # ---- H: dependent bounds, WorkingPrecision ------------------------------
    ("H01", "dependent", "NIntegrate[If[y > x^2, 1, 0], {x, 0, 1}, {y, 0, x}]", "mpf(1)/6"),
    ("H02", "dependent", "NIntegrate[Abs[x - 2 y], {x, 0, 1}, {y, 0, x}]",
     # inner: int_0^x |x - 2y| dy = x^2/2
     "mpf(1)/6"),
    ("H03", "WorkingPrecision", "NIntegrate[If[x < y, 1, 0], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 30]", "mpf(1)/2"),
    ("H04", "WorkingPrecision", "NIntegrate[Boole[x^2 + y^2 < 1], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 30]", "pi"),
]
