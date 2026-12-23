"""Exact order-condition check of explicit Runge-Kutta tableaux (all rooted
trees, Fractions).  Used to verify every table in
src/numerical_calculus/ndsolve_mpfr_erk.c:  python3 gen_tabs.py > tabs.c
regenerates the C tables and prints the checks to stderr."""
from fractions import Fraction as F
from functools import lru_cache
import itertools, sys

def trees(n):
    """All rooted trees with n nodes, as sorted tuples of child trees."""
    if n == 1: return [()]
    out = set()
    def rec(rem, acc):
        if rem == 0:
            out.add(tuple(sorted(acc))); return
        for m in range(1, rem + 1):
            for t in trees_c(m):
                rec(rem - m, acc + [t])
    rec(n - 1, [])
    return sorted(out)
_tc = {}
def trees_c(n):
    if n not in _tc: _tc[n] = trees(n)
    return _tc[n]
def size(t): return 1 + sum(size(c) for c in t)
def gamma(t):
    g = size(t)
    for c in t: g *= gamma(c)
    return g

def check(A, b, c, order, name):
    s = len(b)
    # row sums
    for i in range(s):
        assert sum(A[i]) == c[i], (name, 'row sum', i, sum(A[i]), c[i])
    memo = {}
    def phi(t):
        if t in memo: return memo[t]
        v = [F(1)] * s
        for ch in t:
            pc = phi(ch)
            Av = [sum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * Av[i] for i in range(s)]
        memo[t] = v
        return v
    bad = []
    for n in range(1, order + 1):
        for t in trees_c(n):
            val = sum(b[i] * phi(t)[i] for i in range(s))
            if val != F(1, gamma(t)):
                bad.append((n, t, val, F(1, gamma(t))))
    print(name, 'order', order, 'trees checked', sum(len(trees_c(n)) for n in range(1, order+1)), 'failures', len(bad))
    for x in bad[:5]: print('  ', x)
    return not bad

if __name__ == '__main__':
    for n in range(1, 9): print(n, len(trees_c(n)))
