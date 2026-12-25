"""_exact.py -- exact Gaussian-rational arithmetic and residues, used by the family
files of benchmark 280 to derive reference values of generated rational and
trigonometric integrals by the residue theorem (every value is then checked
numerically by verify.py; this module is a derivation aid, not an oracle).

A polynomial is a list of GQ coefficients, constant term first.
"""
from fractions import Fraction as Fr
from math import comb


class GQ:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = Fr(re)
        self.im = Fr(im)

    def __add__(self, o):
        o = gq(o)
        return GQ(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = gq(o)
        return GQ(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return gq(o) - self

    def __neg__(self):
        return GQ(-self.re, -self.im)

    def __mul__(self, o):
        o = gq(o)
        return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = gq(o)
        d = o.re * o.re + o.im * o.im
        return GQ((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)

    def __rtruediv__(self, o):
        return gq(o) / self

    def __eq__(self, o):
        o = gq(o)
        return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def abs2(self):
        return self.re * self.re + self.im * self.im

    def __repr__(self):
        return f"GQ({self.re}, {self.im})"


def gq(x):
    return x if isinstance(x, GQ) else GQ(x, 0)


I = GQ(0, 1)


def padd(a, b):
    n = max(len(a), len(b))
    return [gq(a[k] if k < len(a) else 0) + gq(b[k] if k < len(b) else 0) for k in range(n)]


def pmul(a, b):
    out = [GQ() for _ in range(len(a) + len(b) - 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = out[i + j] + gq(x) * gq(y)
    return out


def ppow(a, n):
    out = [GQ(1)]
    for _ in range(n):
        out = pmul(out, a)
    return out


def pscale(a, c):
    return [gq(x) * c for x in a]


def shift(p, z0):
    """Coefficients of p(z0 + t) in t."""
    out = [GQ() for _ in p]
    for k, c in enumerate(p):
        zp = GQ(1)
        # c (z0 + t)^k = c sum_j C(k, j) z0^(k-j) t^j
        pw = [GQ(1)]
        for _ in range(k):
            pw.append(pw[-1] * z0)
        for j in range(k + 1):
            out[j] = out[j] + gq(c) * comb(k, j) * pw[k - j]
        del zp
    return out


def series_div(a, b, n):
    """First n coefficients of the power series a/b (b[0] != 0)."""
    a = list(a) + [GQ()] * n
    q = []
    for k in range(n):
        s = gq(a[k])
        for j in range(1, k + 1):
            if j < len(b):
                s = s - gq(b[j]) * q[k - j]
        q.append(s / b[0])
    return q


def residue(num, roots, lead, k):
    """Residue at roots[k] of num(z) / (lead * prod (z - r_j)^m_j); roots = [(r, m)]."""
    r0, m0 = roots[k]
    den = [gq(lead)]
    for j, (r, m) in enumerate(roots):
        if j == k:
            continue
        den = pmul(den, ppow([gq(r) * -1, GQ(1)], m))
    a = shift(num, gq(r0))
    b = shift(den, gq(r0))
    return series_div(a, b, m0)[m0 - 1]


def poly_from_roots(roots, lead=1):
    p = [GQ(lead)]
    for r, m in roots:
        p = pmul(p, ppow([gq(r) * -1, GQ(1)], m))
    return p


def frac_text(q):
    q = Fr(q)
    if q.denominator == 1:
        return str(q.numerator)
    return f"{q.numerator}/{q.denominator}"


def times_text(q, sym):
    """q*sym as surface syntax (q rational)."""
    q = Fr(q)
    if q == 0:
        return "0"
    if q == 1:
        return sym
    if q == -1:
        return f"-{sym}"
    if q.denominator == 1:
        return f"{q.numerator} {sym}"
    return f"({q.numerator} {sym})/{q.denominator}"


def poly_text(coeffs, var="x"):
    """Integer/rational real polynomial (constant first) as surface syntax."""
    terms = []
    for k in range(len(coeffs) - 1, -1, -1):
        c = Fr(coeffs[k].re if isinstance(coeffs[k], GQ) else coeffs[k])
        if c == 0:
            continue
        mon = "" if k == 0 else (var if k == 1 else f"{var}^{k}")
        if mon == "":
            t = frac_text(c)
        elif c == 1:
            t = mon
        elif c == -1:
            t = f"-{mon}"
        else:
            t = f"{frac_text(c)} {mon}" if c.denominator == 1 else f"({frac_text(c)}) {mon}"
        terms.append(t)
    if not terms:
        return "0"
    s = terms[0]
    for t in terms[1:]:
        s += f" - {t[1:]}" if t.startswith("-") else f" + {t}"
    return s
