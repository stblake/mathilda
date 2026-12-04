#!/usr/bin/env python3.11
"""gen_corpus.py -- builds corpus.jsonl for benchmark 270 (the matrix permanent).

Deterministic: every family has its own seeded random.Random, so re-running this
reproduces corpus.jsonl byte for byte.  No third-party module is needed.

One JSON object per line:

    id      "<sub>-<n>"  (e.g. "int-012", "mod47-020", "tridiag-0300")
    family  one of FAMILIES (the ten corpus families of README.md)
    sub     the sub-family (one ascending size ladder; a runner that times out
            on a sub-family skips its larger sizes)
    n       the dimension
    kind    the arithmetic type every system is asked to use:
              int    exact integers          rat   exact rationals
              real   IEEE doubles            cplx  machine complex (re, im doubles)
              mp     d-digit decimals (prec = d)
              mod    integers mod p (mod = p)
              sym    polynomials in a11..ann and x (integer coefficients)
    prec    digits, kind mp only
    mod     the prime, kind mod only
    subset  true when the explicit-Method Mathilda columns also run this case
            (every other size of each ladder, both ends included)
    expect  the exact answer when it has a closed form (J: n!, J - I: !n,
            tridiagonal: a three-term recurrence), as a decimal string
    rows    n x n entries as strings, or
    sparse  [[i, j, v], ...] (1-based) when the matrix is mostly zero

Entry spelling (each runner renders it into its own system's syntax):
    int/mod "-7"   rat "3/11"   real "0.12345678901234567" (repr, round-trips)
    cplx    "re|im" (two reals)  mp "0.1234...(d significant digits)"
    sym     "a12", "x", "-1", "0"
"""
import json
import math
import os
import random
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corpus.jsonl")

FAMILIES = ["int", "bin01", "real", "cplx", "mod", "mp", "rat", "sym", "sparse", "struct"]
CASES = []


def add(family, sub, n, kind, mat=None, sparse=None, prec=None, mod=None, expect=None, subset=True):
    c = {"id": f"{sub}-{n:03d}", "family": family, "sub": sub, "n": n, "kind": kind, "subset": subset}
    if prec is not None:
        c["prec"] = prec
    if mod is not None:
        c["mod"] = mod
    if expect is not None:
        c["expect"] = str(expect)
    if sparse is not None:
        c["sparse"] = sparse
    else:
        c["rows"] = mat
    CASES.append(c)


def ladder(lo, hi, step=2):
    sizes = list(range(lo, hi + 1, step))
    # subset: every other size, the largest always included
    return [(n, (k % 2 == 0) or n == sizes[-1]) for k, n in enumerate(sizes)]


def dec(x, d):
    """A Fraction rounded to d significant decimal digits, as a plain decimal string."""
    if x == 0:
        return "0." + "0" * d
    neg = x < 0
    x = abs(x)
    e = math.floor(math.log10(x.numerator) - math.log10(x.denominator))
    while Fraction(10) ** e > x:
        e -= 1
    while Fraction(10) ** (e + 1) <= x:
        e += 1
    m = round(x / Fraction(10) ** (e - d + 1))      # d-digit integer mantissa
    if m >= 10 ** d:
        m //= 10
        e += 1
    digits = str(m)
    if e >= 0:
        s = digits[: e + 1] + "." + digits[e + 1:]
    else:
        s = "0." + "0" * (-e - 1) + digits
    return ("-" if neg else "") + s


# 1. dense random integers in [-9, 9]
def fam_int():
    rng = random.Random(2701)
    for n, sub in ladder(6, 24):
        add("int", "int", n, "int", [[str(rng.randint(-9, 9)) for _ in range(n)] for _ in range(n)], subset=sub)


# 2. dense 0/1, p = 1/2
def fam_bin01():
    rng = random.Random(2702)
    for n, sub in ladder(8, 26):
        add("bin01", "bin01", n, "int", [[str(rng.randint(0, 1)) for _ in range(n)] for _ in range(n)], subset=sub)


# 3. machine reals in [0, 1)
def fam_real():
    rng = random.Random(2703)
    for n, sub in ladder(8, 28):
        add("real", "real", n, "real", [[repr(rng.random()) for _ in range(n)] for _ in range(n)], subset=sub)


# 4. machine complex, re and im in [-1, 1)
def fam_cplx():
    rng = random.Random(2704)
    for n, sub in ladder(8, 24):
        add("cplx", "cplx", n, "cplx",
            [[f"{repr(rng.uniform(-1, 1))}|{repr(rng.uniform(-1, 1))}" for _ in range(n)] for _ in range(n)],
            subset=sub)


# 5. modular: p = 47 and p = 2^31 - 1, entries uniform in [0, p)
def fam_mod():
    for p, sub, seed in ((47, "mod47", 2705), (2**31 - 1, "modM31", 2706)):
        rng = random.Random(seed)
        for n, s in ladder(10, 26):
            add("mod", sub, n, "mod", [[str(rng.randrange(p)) for _ in range(n)] for _ in range(n)], mod=p, subset=s)


# 6. 40- and 100-digit reals: N[HilbertMatrix[n], d] and N[random rationals, d]
def fam_mp():
    for d in (40, 100):
        for n, s in ladder(6, 20):
            add("mp", f"mp{d}hilb", n, "mp",
                [[dec(Fraction(1, i + j + 1), d) for j in range(n)] for i in range(n)], prec=d, subset=s)
        rng = random.Random(2707 + d)
        for n, s in ladder(6, 20):
            add("mp", f"mp{d}rand", n, "mp",
                [[dec(Fraction(rng.randint(-99, 99), rng.randint(1, 99)), d) for _ in range(n)] for _ in range(n)],
                prec=d, subset=s)


# 7. exact rationals: HilbertMatrix[n]
def fam_rat():
    for n, s in ladder(6, 20):
        add("rat", "hilbert", n, "rat", [[f"1/{i + j + 1}" for j in range(n)] for i in range(n)], subset=s)


# 8. symbolic: generic matrix of distinct symbols aij; permanental polynomial x I - A(G)
def fam_sym():
    for n, s in ladder(3, 8, 1):
        add("sym", "generic", n, "sym", [[f"a{i + 1}{j + 1}" for j in range(n)] for i in range(n)], subset=s)
    rng = random.Random(2708)
    for n, s in ladder(6, 16):
        A = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < 0.5:
                    A[i][j] = A[j][i] = 1
        add("sym", "permpoly", n, "sym",
            [["x" if i == j else ("-1" if A[i][j] else "0") for j in range(n)] for i in range(n)], subset=s)


# 9. sparse / banded integers
SPARSE_N = [20, 30, 50, 100, 200, 300]


def tridiag_expect(n, d, b, c):
    """perm of the tridiagonal matrix (diag d, super b, sub c): p_k = d p_{k-1} + b c p_{k-2}."""
    p0, p1 = 1, d
    for _ in range(n - 1):
        p0, p1 = p1, d * p1 + b * c * p0
    return p1


def fam_sparse():
    for k, n in enumerate(SPARSE_N):
        s = True        # every size: whether the cascade finds the sparse path is the question here
        add("sparse", "tridiag", n, "int",
            sparse=[[i, j, 2 if i == j else 1] for i in range(1, n + 1) for j in (i - 1, i, i + 1) if 1 <= j <= n],
            expect=tridiag_expect(n, 2, 1, 1), subset=s)
        rng = random.Random(2709 + n)
        add("sparse", "pentadiag", n, "int",
            sparse=[[i, j, rng.randint(1, 9)] for i in range(1, n + 1) for j in range(i - 2, i + 3) if 1 <= j <= n],
            subset=s)
        rng = random.Random(2710 + n)
        ent = []
        for i in range(1, n + 1):
            cols = {i}                       # the diagonal keeps the permanent positive
            while len(cols) < 3:
                cols.add(rng.randint(1, n))
            ent += [[i, j, rng.randint(1, 9)] for j in sorted(cols)]
        add("sparse", "rand3", n, "int", sparse=ent, subset=s)


# 10. structured: J - I (derangements, !n) and J (n!)
def fam_struct():
    for n, s in ladder(8, 24):
        der = round(math.factorial(n) / math.e) if n < 18 else None
        d0, d1 = 1, 0                        # !0, !1
        for k in range(2, n + 1):
            d0, d1 = d1, (k - 1) * (d0 + d1)
        add("struct", "JminusI", n, "int", [["0" if i == j else "1" for j in range(n)] for i in range(n)],
            expect=d1, subset=s)
        assert der is None or der == d1
        add("struct", "J", n, "int", [["1"] * n for _ in range(n)], expect=math.factorial(n), subset=s)


def main():
    for f in (fam_int, fam_bin01, fam_real, fam_cplx, fam_mod, fam_mp, fam_rat, fam_sym, fam_sparse, fam_struct):
        f()
    with open(OUT, "w") as fh:
        for c in CASES:
            fh.write(json.dumps(c, separators=(",", ":")) + "\n")
    subs = {}
    for c in CASES:
        subs.setdefault(c["sub"], []).append(c["n"])
    print(f"{len(CASES)} cases -> {OUT}")
    for s, ns in subs.items():
        print(f"  {s:10s} n = {ns}")


if __name__ == "__main__":
    main()
