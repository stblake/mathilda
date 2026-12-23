"""scipy side of the Brusselator method-of-lines benchmark (bruss.m)."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.integrate import solve_ivp
from scipy.sparse import diags
from problems import bruss

def sparsity(N):
    n = 2 * N
    return diags([1] * 5, [-2, -1, 0, 1, 2], shape=(n, n))

for N in (100, 500):
    f, y0 = bruss(N)
    for m in ("Radau", "BDF", "LSODA"):
        best = None
        for _ in range(2):
            t0 = time.perf_counter()
            kw = {} if m == "LSODA" else dict(jac_sparsity=sparsity(N))
            if m == "LSODA":
                kw = dict(lband=2, uband=2)
            r = solve_ivp(f, (0, 10), y0, method=m, rtol=1e-6, atol=1e-6, **kw)
            dt = time.perf_counter() - t0
            best = dt if best is None else min(best, dt)
        print((N, m, len(r.t) - 1, r.nfev, r.njev, r.nlu, round(best, 4), list(r.y[[0, 1, -2, -1], -1])), flush=True)
