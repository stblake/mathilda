"""NDSolve discontinuity processing: the benchmark set, scipy's solve_ivp.

    benchmarks/.venv/bin/python -I benchmarks/ndsolve/discont/discont.py

solve_ivp has no discontinuity processing: the right-hand side is integrated
as given (np.sign, np.heaviside, ...), at rtol = atol = 1e-8 (the goals of
NDSolve's default PrecisionGoal 8).  One line per case and method: |error|
against the closed form, accepted steps (len(t) - 1), f evaluations, the
minimum of 5 wall times in ms (one, for a run over 0.5 s), and the solver status.
"""
import math
import time

import numpy as np
from scipy.integrate import solve_ivp

S2 = math.sqrt(2.0)
CASES = [
    ("sign-slide", lambda t, y: [-np.sign(y[0] - 0.5)], [1.0], (0, 2), 0.5),
    ("unitstep", lambda t, y: [float(t >= 1.0)], [0.0], (0, 2), 1.0),
    ("floor", lambda t, y: [math.floor(t)], [0.0], (0, 3.5), 4.5),
    ("if-slide", lambda t, y: [-1.0 if y[0] > 0 else 1.0], [1.0], (0, 2), 0.0),
    ("abs", lambda t, y: [abs(y[0]) - 0.5], [1.0], (0, 3), 0.5 + math.exp(3) / 2),
    ("max", lambda t, y: [max(y[0], 0.5) - y[0] ** 2], [0.0], (0, 3),
     1 / (1 + math.exp(S2 * math.atanh(1 / S2) - 3))),
    ("coulomb x(20)", lambda t, y: [y[1], -y[0] - 0.1 * np.sign(y[1])], [1.0, 0.0], (0, 20), 0.0),
    ("relay", lambda t, y: [y[1], -np.sign(y[0])], [1.0, 0.0], (0, 10), 80 * S2 - 113),
    ("2d-slide", lambda t, y: [-np.sign(y[0]) + 0.5, y[0] - y[1]], [1.0, 0.0], (0, 4),
     (0.5 - 1.5 * math.exp(-2)) * math.exp(-2)),
    ("sign-sin50", lambda t, y: [np.sign(math.sin(50 * t))], [0.0], (0, 3), 48 * math.pi / 50 - 3),
    ("stiff-step", lambda t, y: [-1000 * (y[0] - float(t >= 1.0))], [0.0], (0, 2), 1.0),
]
COMP = {"2d-slide": 1}
LIMIT = 20.0   # seconds per run: a chattering solve can take hours


class Timeout(Exception):
    pass


def limited(f, deadline):
    """f, raising Timeout(t) once the wall clock passes the deadline."""
    def g(t, y):
        if time.perf_counter() > deadline:
            raise Timeout(t)
        return f(t, y)
    return g

for name, f, y0, span, exact in CASES:
    for m in ("RK45", "DOP853", "Radau", "BDF", "LSODA"):
        if name == "stiff-step" and m in ("RK45", "DOP853"):
            continue
        best = float("inf")
        r = None
        for _ in range(5):
            t0 = time.perf_counter()
            try:
                r = solve_ivp(limited(f, t0 + LIMIT), span, y0, method=m, rtol=1e-8, atol=1e-8)
            except Timeout as exc:
                r = None
                print(f"{name:14s} {m:6s} did not finish in {LIMIT:.0f} s (reached t = {exc.args[0]:.6g})",
                      flush=True)
                break
            best = min(best, time.perf_counter() - t0)
            if best > 0.5:      # a chattering run: once is enough
                break
        if r is None:
            continue
        c = COMP.get(name, 0)
        err = abs(r.y[c, -1] - exact) if r.status == 0 else float("nan")
        print(f"{name:14s} {m:6s} err={err:.2e} steps={len(r.t) - 1} nfev={r.nfev} "
              f"t={1000 * best:.2f}ms status={r.status}", flush=True)
