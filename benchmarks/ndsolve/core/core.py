"""NDSolve core-area benchmark: scipy counterparts (events, dense output, solve_bvp).
Run: benchmarks/.venv/bin/python -I core.py   (prints one line per case)."""
import time, math
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp

def tmin(f, n=3):
    best = 1e9; r = None
    for _ in range(n):
        t0 = time.perf_counter(); r = f(); best = min(best, time.perf_counter() - t0)
    return r, best

def row(label, value, err, extra, t):
    print(f"{label:28s} | {value:>22s} | {err:>9.2e} | {extra:>14s} | {t*1e3:9.2f} ms")

g = 9.81
exact_bounce = [math.sqrt(20 / g)]
v = g * exact_bounce[0]
for _ in range(3):
    v *= 0.9; exact_bounce.append(exact_bounce[-1] + 2 * v / g)

def bounce(rtol=1e-8, atol=1e-8):
    t, y, ts = 0.0, [10.0, 0.0], []
    def ev(t, y): return y[0]
    ev.terminal = True; ev.direction = -1
    while t < 10:
        s = solve_ivp(lambda t, y: [y[1], -g], [t, 10], y, events=ev, rtol=rtol, atol=atol, method='DOP853')
        if s.status == 1:
            t = s.t_events[0][0]; ts.append(t); y = [0.0, -0.9 * s.y_events[0][0][1]]
        else:
            break
    return ts
ts, tt = tmin(bounce)
row("E1 bouncing ball (DOP853)", f"{len(ts)} bounces", max(abs(a - b) for a, b in zip(ts, exact_bounce)), "", tt)

def sin50():
    s = solve_ivp(lambda t, y: [1.0], [0, 1], [0.0], events=lambda t, y: math.sin(50 * y[0]))
    return s.t_events[0]
te, tt = tmin(sin50)
exact = np.arange(1, 16) * math.pi / 50
found = [x for x in te if x > 1e-12]
row("E2 Sin[50 y] zeros (RK45)", f"{len(found)} of 15", 0.0 if not found else min(abs(found[0] - exact[0]), 1), "", tt)

def deriv():
    s = solve_ivp(lambda t, y: [y[1], -y[0]], [0, 4], [1, 0], events=lambda t, y: y[1], rtol=1e-8, atol=1e-8)
    return [x for x in s.t_events[0] if x > 1e-9]
te, tt = tmin(deriv)
row("E3 event on y' (RK45)", f"{te[0]:.15f}", abs(te[0] - math.pi), "", tt)

def rob():
    def f(t, y):
        y1, y2 = y; y3 = 1 - y1 - y2
        return [-0.04 * y1 + 1e4 * y2 * y3, 0.04 * y1 - 1e4 * y2 * y3 - 3e7 * y2 * y2]
    return solve_ivp(f, [0, 4e5], [1, 0], method='Radau', rtol=1e-8, atol=1e-14)
s, tt = tmin(rob)
row("D1 Robertson (Radau, ODE form)", f"{s.y[0,-1]:.12g}", abs(s.y[0, -1] / 0.0049382745209800615 - 1), f"nfev={s.nfev}", tt)

def pend():
    return solve_ivp(lambda t, u: [u[1], -math.sin(u[0])], [0, 10], [math.pi / 2, 0], method='DOP853', rtol=1e-8, atol=1e-8)
s, tt = tmin(pend)
row("D2 pendulum (angle ODE)", f"{math.sin(s.y[0,-1]):.12g}", abs(math.sin(s.y[0, -1]) + 0.811586446191233), "", tt)

# boundary-value problems with solve_bvp (tol 1e-8)
def bvp(fun, bc, a, b, n, x_eval, tol=1e-8):
    x = np.linspace(a, b, 11); y = np.zeros((n, x.size))
    s = solve_bvp(fun, bc, x, y, tol=tol, max_nodes=100000)
    return s, s.sol(x_eval)[0]
(s, val), tt = tmin(lambda: bvp(lambda x, y: np.vstack([y[1], -y[0]]), lambda ya, yb: np.array([ya[0], yb[0] - 1]), 0, math.pi / 2, 2, 1.0))
row("B1 y''=-y (solve_bvp)", f"{val:.15f}", abs(val - math.sin(1)), f"nodes={s.x.size}", tt)
(s, val), tt = tmin(lambda: bvp(lambda x, y: np.vstack([y[1], 400 * y[0]]), lambda ya, yb: np.array([ya[0] - 1, yb[0] - 1]), 0, 10, 2, 9.9))
row("B2 y''=400y (solve_bvp)", f"{val:.15g}", abs(val - math.exp(-2)), f"nodes={s.x.size} st={s.status}", tt)
(s, val), tt = tmin(lambda: bvp(lambda x, y: np.vstack([y[1], -np.exp(y[0])]), lambda ya, yb: np.array([ya[0], yb[0]]), 0, 1, 2, 0.5))
row("B3 Bratu (solve_bvp)", f"{val:.15f}", abs(val - 0.1405392062580666), f"nodes={s.x.size}", tt)
(s, val), tt = tmin(lambda: bvp(lambda x, y: np.vstack([y[1], y[0] + np.sin(2 * x)]), lambda ya, yb: np.array([ya[0] - yb[0], ya[1] - yb[1]]), 0, 2 * math.pi, 2, 1.0))
row("B4 periodic (solve_bvp)", f"{val:.15f}", abs(val + math.sin(2) / 5), f"nodes={s.x.size}", tt)

# dense output evaluation speed
s = solve_ivp(lambda t, y: [y[1], -y[0]], [0, 10], [1, 0], dense_output=True, rtol=1e-8, atol=1e-8)
xs = np.linspace(0, 10, 10**6 + 1)
r, tt = tmin(lambda: s.sol(xs)[0])
row("I1 dense output 1e6 points", f"n_t={s.t.size}", np.max(np.abs(r - np.cos(xs))), "", tt)

# parameter sweep: 20 solves of y' = a y
r, tt = tmin(lambda: [solve_ivp(lambda t, y: [a * y[0]], [0, 1], [1.0], rtol=1e-8, atol=1e-8).y[0, -1] for a in np.linspace(0, 2, 20)])
row("P1 20-value parameter sweep", f"{r[-1]:.10f}", abs(r[-1] - math.e**2), "", tt)
