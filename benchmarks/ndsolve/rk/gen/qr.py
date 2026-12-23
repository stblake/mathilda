"""Exact arithmetic in Q(sqrt r) and Butcher order-condition checks."""
from fractions import Fraction as F
import functools

class QR:
    __slots__ = ("a", "b", "r")
    def __init__(self, a, b=0, r=6):
        self.a = F(a); self.b = F(b); self.r = r
    def _c(self, o):
        return o if isinstance(o, QR) else QR(o, 0, self.r)
    def __add__(self, o): o = self._c(o); return QR(self.a + o.a, self.b + o.b, self.r)
    __radd__ = __add__
    def __sub__(self, o): o = self._c(o); return QR(self.a - o.a, self.b - o.b, self.r)
    def __mul__(self, o):
        o = self._c(o)
        return QR(self.a*o.a + self.r*self.b*o.b, self.a*o.b + self.b*o.a, self.r)
    __rmul__ = __mul__
    def inv(self):
        den = self.a*self.a - self.r*self.b*self.b
        return QR(self.a/den, -self.b/den, self.r)
    def __truediv__(self, o): o = self._c(o); return self * o.inv()
    def __eq__(self, o): o = self._c(o); return self.a == o.a and self.b == o.b
    def iszero(self): return self.a == 0 and self.b == 0
    def __float__(self):
        import mpmath
        mpmath.mp.dps = 50
        return float(mpmath.mpf(self.a.numerator)/self.a.denominator
                     + mpmath.mpf(self.b.numerator)/self.b.denominator*mpmath.sqrt(self.r))
    def mp(self):
        import mpmath
        return (mpmath.mpf(self.a.numerator)/self.a.denominator
                + mpmath.mpf(self.b.numerator)/self.b.denominator*mpmath.sqrt(self.r))

def trees(n):
    """Rooted trees with n nodes, each a sorted tuple of child trees."""
    @functools.lru_cache(None)
    def T(n):
        if n == 1: return [()]
        out = set()
        # children multiset with total n-1 nodes
        def parts(rem, maxt, acc):
            if rem == 0:
                out.add(tuple(sorted(acc))); return
            for k in range(1, rem+1):
                for t in T(k):
                    key = (k, t)
                    if maxt is not None and key > maxt: continue
                    parts(rem-k, key, acc+[t])
        parts(n-1, None, [])
        return sorted(out)
    return T(n)

def size(t): return 1 + sum(size(u) for u in t)
def gamma(t):
    g = size(t)
    for u in t: g *= gamma(u)
    return g

def check(A, b, c, order, zero, one, tol=None):
    """Return the max residual of b.Phi(t) - 1/gamma(t) over trees of order <= order."""
    s = len(b)
    memo = {}
    def phi(t):
        if t in memo: return memo[t]
        v = [one]*s
        for u in t:
            pu = phi(u)
            Au = [sum((A[i][j]*pu[j] for j in range(i)), zero) for i in range(s)]
            v = [v[i]*Au[i] for i in range(s)]
        memo[t] = v
        return v
    bad = []
    for n in range(1, order+1):
        for t in trees(n):
            ph = phi(t)
            val = sum((b[i]*ph[i] for i in range(s)), zero) - one*F(1, gamma(t))
            if tol is None:
                if not val.iszero(): bad.append((n, t)); 
            else:
                if abs(float(val)) > tol: bad.append((n, t, float(val)))
    return bad

def row_sum_ok(A, c, zero):
    return all((sum((A[i][j] for j in range(i)), zero) - c[i]).iszero() if hasattr(c[i], 'iszero')
               else abs(sum(A[i][j] for j in range(i)) - c[i]) < 1e-14 for i in range(len(c)))
