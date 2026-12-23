"""scipy side of the stiff benchmark: same problems, metric and tolerances as bench.m.
Run: python -I bench_scipy.py [rtol ...]"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.integrate import solve_ivp
from problems import PROBLEMS

REF = {
    "Robertson": ([0.2083340149701255e-07, 0.8333360770334713e-13, 0.9999999791665050], 1e-6),
    "VdP_1e3": ([1.7629587057965876, -0.8359430587964154], 1.0),
    "VdP_1e6": ([1.7061674375432325, -0.8928100165510596], 1.0),
    "HIRES": ([0.7371312573325668e-3, 0.1442485726316185e-3, 0.5888729740967575e-4, 0.1175651343283149e-2,
               0.2386356198831331e-2, 0.6238968252742796e-2, 0.2849998395185769e-2, 0.2850001604814231e-2], 1e-4),
    "Oregonator": ([0.1000814870318523e1, 0.1228178521549917e4, 0.1320554942846706e3], 1.0),
    "E5": ([0.1152903278711829e-290, 0.8867655517642120e-22, 0.8854814626268838e-22, 0.0], 1e-20),
}

def run(name, method, rtol, reps=3):
    f, jac, y0, ts = PROBLEMS[name]
    yref, sc = REF[name]
    best = None
    for _ in range(reps):
        t0 = time.perf_counter()
        kw = dict(jac=jac) if method in ("Radau", "BDF", "LSODA") else {}
        r = solve_ivp(f, ts, y0, method=method, rtol=rtol, atol=rtol * sc, **kw)
        dt = time.perf_counter() - t0
        best = dt if best is None else min(best, dt)
    if not r.success:
        return (name, method, rtol, "FAIL", r.nfev, best)
    y = r.y[:, -1]
    err = np.max(np.abs(y - np.array(yref)) / (sc + np.abs(np.array(yref))))
    return (name, method, rtol, err, len(r.t) - 1, r.nfev, r.njev, r.nlu, best)

if __name__ == "__main__":
    rtols = [float(x) for x in sys.argv[1:]] or [1e-4, 1e-6, 1e-8, 1e-10]
    for name in REF:
        for m in ("Radau", "BDF", "LSODA"):
            for rt in rtols:
                print(run(name, m, rt), flush=True)
