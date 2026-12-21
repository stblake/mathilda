#!/usr/bin/env python3
"""278-hypergeometric-vectorised: the Python twin of hypergeometric_vectorised.m.

NumPy arrays through scipy.special (hyp0f1, hyp1f1, hyperu, hyp2f1). SciPy has
no complex-argument hyperu: U.zc runs mpmath.hyperu in a Python loop at 1e4
and is SKIPped at 1e5 / 1e6 (minutes). The packed and nd labels time the same
NumPy call (NumPy has one array representation).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from harness import bench, bench_once, check, require
import numpy as np
import scipy.special as sp
import mpmath

require(["Hypergeometric0F1", "Hypergeometric1F1", "HypergeometricU", "Hypergeometric2F1"])

def grid(lo, hi, n):
    return lo + (hi - lo) * np.arange(n, dtype=float) / (n - 1)

def chk(v):
    c = 1e6 * np.mean(v.real + v.imag) / np.mean(np.abs(v))
    return int(round(c)) if np.isfinite(c) else "nan"   # SciPy answered NaN somewhere

mp_u = np.frompyfunc(lambda z: complex(mpmath.hyperu(0.7, 1.3, z)), 1, 1)

cases = [
    ("0F1.z",  lambda g: sp.hyp0f1(1.5, g),            -50., 50., 0),
    ("0F1.zc", lambda g: sp.hyp0f1(1.5, g),            -50., 50., 0.5),
    ("0F1.p",  lambda g: sp.hyp0f1(g, -7.3),           0.5, 20., 0),
    ("1F1.z",  lambda g: sp.hyp1f1(0.7, 1.5, g),       -30., 30., 0),
    ("1F1.zc", lambda g: sp.hyp1f1(0.7, 1.5, g),       -30., 30., 0.5),
    ("1F1.p",  lambda g: sp.hyp1f1(g, 1.5, 3.2),       -5., 5., 0),
    ("U.z",    lambda g: sp.hyperu(0.7, 1.3, g),       0.01, 50., 0),
    ("U.zc",   lambda g: mp_u(g).astype(complex),      0.01, 50., 0.5),
    ("U.p",    lambda g: sp.hyperu(g, 1.3, 2.4),       0.1, 5., 0),
    ("2F1.z",  lambda g: sp.hyp2f1(0.7, 1.3, 2.5, g),  -5., 0.95, 0),
    ("2F1.zc", lambda g: sp.hyp2f1(0.7, 1.3, 2.5, g),  -5., 0.95, 0.5),
    ("2F1.p",  lambda g: sp.hyp2f1(g, 1.3, 2.5, 0.6),  -3., 3., 0),
]

for n, tag in ((10**4, "1e4"), (10**5, "1e5"), (10**6, "1e6")):
    for lab, f, lo, hi, im in cases:
        g = grid(lo, hi, n)
        if im:
            g = g + im * 1j
        if lab == "U.zc" and n > 10**4:
            for surf in ("packed", "nd"):
                print("SKIP\t%s.%s.%s\tmpmath.hyperu (a Python loop: minutes)" % (lab, surf, tag))
            continue
        res = {}
        def run():
            res["v"] = np.asarray(f(g))
        for surf in ("packed", "nd"):
            if n < 10**6 and lab != "U.zc":
                bench("%s.%s.%s" % (lab, surf, tag), run)
            else:
                bench_once("%s.%s.%s" % (lab, surf, tag), run)
            check("%s.%s.%s" % (lab, surf, tag), chk(res["v"]))
