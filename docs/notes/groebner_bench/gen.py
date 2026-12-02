#!/usr/bin/env python3
"""Generate the standard Groebner benchmark families for Mathilda (.m) and
msolve (.ms).  Usage: gen.py OUTDIR.  No dependencies.

Families (the PoSSo / msolve conventions):
  cyclic-n   x1..xn: the cyclic sums of products of k consecutive variables,
             k = 1..n-1, and x1...xn - 1
  katsura-n  x0..xn (n+1 variables): sum_l u_l u_{m-l} - u_m (m = 0..n-1)
             and u_0 + 2 sum_{l>0} u_l - 1, with u_{-l} = u_l, u_l = 0 for |l| > n
  eco-n      x1..xn: (x_k + sum_{i=1}^{n-k-1} x_i x_{i+k}) x_n - k
             (k = 1..n-1) and x_1 + ... + x_{n-1} + 1
  noon-n     x1..xn: 10 x_i sum_{j != i} x_j^2 - 11 x_i + 10
  reimer-n   x1..xn: sum_i (-1)^(i+1) 2 x_i^k - 1, k = 2..n+1

msolve files: line 1 the variables, line 2 the characteristic (0 or the
31-bit prime 2147483629), then the expanded polynomials, comma-separated.
Mathilda files define `vars` and `sys`."""
import os
import sys

PRIME = 2147483629


class P:
    """A polynomial: {exponent tuple: integer coefficient}."""

    def __init__(self, nv, d=None):
        self.nv, self.d = nv, dict(d or {})

    @staticmethod
    def var(nv, i):
        e = [0] * nv
        e[i] = 1
        return P(nv, {tuple(e): 1})

    @staticmethod
    def const(nv, c):
        return P(nv, {tuple([0] * nv): c} if c else {})

    def __add__(self, o):
        if not isinstance(o, P):
            o = P.const(self.nv, o)
        r = dict(self.d)
        for e, c in o.d.items():
            r[e] = r.get(e, 0) + c
            if r[e] == 0:
                del r[e]
        return P(self.nv, r)

    def __sub__(self, o):
        if not isinstance(o, P):
            o = P.const(self.nv, o)
        return self + o * -1

    def __mul__(self, o):
        if not isinstance(o, P):
            return P(self.nv, {e: c * o for e, c in self.d.items() if c * o})
        r = {}
        for e1, c1 in self.d.items():
            for e2, c2 in o.d.items():
                e = tuple(a + b for a, b in zip(e1, e2))
                r[e] = r.get(e, 0) + c1 * c2
                if r[e] == 0:
                    del r[e]
        return P(self.nv, r)

    def __pow__(self, k):
        r = P.const(self.nv, 1)
        for _ in range(k):
            r = r * self
        return r

    def fmt(self, xs, star="*"):
        terms = []
        for e in sorted(self.d, key=lambda e: (-sum(e), [-a for a in e])):
            c = self.d[e]
            f = [xs[i] + ("^%d" % a if a > 1 else "") for i, a in enumerate(e) if a]
            if not f:
                s = str(abs(c))
            elif abs(c) == 1:
                s = star.join(f)
            else:
                s = str(abs(c)) + star + star.join(f)
            terms.append(("-" if c < 0 else "+") + s)
        s = "".join(terms) or "0"
        return s[1:] if s[0] == "+" else s


def cyclic(n):
    x = [P.var(n, i) for i in range(n)]
    out = []
    for k in range(1, n):
        s = P.const(n, 0)
        for i in range(n):
            m = P.const(n, 1)
            for j in range(k):
                m = m * x[(i + j) % n]
            s = s + m
        out.append(s)
    m = P.const(n, 1)
    for v in x:
        m = m * v
    out.append(m - 1)
    return ["x%d" % i for i in range(1, n + 1)], out


def katsura(n):
    nv = n + 1
    x = [P.var(nv, i) for i in range(nv)]

    def u(l):
        l = abs(l)
        return x[l] if l <= n else None
    out = []
    for m in range(n):
        s = P.const(nv, 0)
        for l in range(-n, n + 1):
            a, b = u(l), u(m - l)
            if a is not None and b is not None:
                s = s + a * b
        out.append(s - x[m])
    s = x[0]
    for v in x[1:]:
        s = s + v * 2
    out.append(s - 1)
    return ["x%d" % i for i in range(nv)], out


def eco(n):
    x = [P.var(n, i) for i in range(n)]
    out = []
    for k in range(1, n):
        s = x[k - 1]
        for i in range(1, n - k):
            s = s + x[i - 1] * x[i + k - 1]
        out.append(s * x[n - 1] - k)
    s = P.const(n, 1)
    for v in x[: n - 1]:
        s = s + v
    out.append(s)
    return ["x%d" % i for i in range(1, n + 1)], out


def noon(n):
    x = [P.var(n, i) for i in range(n)]
    out = []
    for i in range(n):
        s = P.const(n, 0)
        for j in range(n):
            if j != i:
                s = s + x[i] * x[j] ** 2 * 10
        out.append(s - x[i] * 11 + 10)
    return ["x%d" % i for i in range(1, n + 1)], out


def reimer(n):
    x = [P.var(n, i) for i in range(n)]
    out = []
    for k in range(2, n + 2):
        s = P.const(n, -1)
        for i in range(n):
            s = s + x[i] ** k * (2 if i % 2 == 0 else -2)
        out.append(s)
    return ["x%d" % i for i in range(1, n + 1)], out


# the larger sizes (cyclic-8, katsura-10/11, eco-11/12, noon-8) are where
# threads matter: the v0.6973 measurements
FAM = {"cyclic": (cyclic, [4, 5, 6, 7, 8]), "katsura": (katsura, [4, 5, 6, 7, 8, 9, 10, 11]),
       "eco": (eco, [6, 7, 8, 9, 10, 11, 12]), "noon": (noon, [3, 4, 5, 6, 7, 8]),
       "reimer": (reimer, [3, 4, 5, 6])}


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for name, (f, sizes) in FAM.items():
        for n in sizes:
            xs, polys = f(n)
            tag = "%s%d" % (name, n)
            with open(os.path.join(out, tag + ".m"), "w") as fh:
                fh.write("vars = {%s};\nsys = {%s};\n"
                         % (", ".join(xs), ", ".join(p.fmt(xs, " ") for p in polys)))
            for ch, suf in ((0, "q"), (PRIME, "p")):
                with open(os.path.join(out, "%s_%s.ms" % (tag, suf)), "w") as fh:
                    fh.write(",".join(xs) + "\n%d\n" % ch
                             + ",\n".join(p.fmt(xs) for p in polys) + "\n")


if __name__ == "__main__":
    main()
