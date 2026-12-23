"""scipy side of the explicit-method work-precision sweep.  Usage:
   python -I bench_scipy.py [problem ...]   -> TSV on stdout
Columns: problem, method, tol, steps, nfev, err (max abs end-point error vs
truth), time (min of 3 runs, seconds)."""
import sys, os, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from problems import PROBLEMS, truth

METHODS = ["RK23", "RK45", "DOP853", "LSODA"]
TOLS = [10.0**-k for k in (int(a) for a in os.environ.get("TOLS", "3 4 5 6 7 8 9 10 11 12").split())]

def main(names):
    print("problem\tmethod\ttol\tsteps\tnfev\terr\ttime")
    for name in names:
        f, span, y0, _ = PROBLEMS[name]()
        yT = truth(name)
        for m in METHODS:
            for tol in TOLS:
                if name == "linear1000" and m == "RK23" and tol < 0.5e-8: continue
                best = None
                for _ in range(3):
                    t0 = time.perf_counter()
                    s = solve_ivp(f, span, y0, method=m, rtol=tol, atol=tol)
                    dt = time.perf_counter() - t0
                    best = dt if best is None else min(best, dt)
                err = float(np.max(np.abs(s.y[:, -1] - yT))) if s.success else float("nan")
                print(f"{name}\t{m}\t{tol:.0e}\t{len(s.t)-1}\t{s.nfev}\t{err:.3e}\t{best:.3e}", flush=True)

if __name__ == "__main__":
    main(sys.argv[1:] or list(PROBLEMS))
