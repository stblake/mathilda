"""mpmath.odefun (a Taylor-series method) on the high-precision problem set.

    benchmarks/.venv/bin/python -I benchmarks/ndsolve/mpfr/mpmath_bench.py [problems] [dps,...]

odefun integrates to the full working precision (tolerance = eps), so the
comparable Mathilda run is WorkingPrecision -> 2 dps with its default goals
(PrecisionGoal = AccuracyGoal = WorkingPrecision/2 = dps).  Prints CSV:
problem, dps, seconds, relative error at T against truth (problems.py).
"""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from problems import PROBLEMS, TRUTH

names = sys.argv[1].split(',') if len(sys.argv) > 1 else list(PROBLEMS)
dpss = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [15, 25, 50]
for nm in names:
    for dps in dpss:
        mp.mp.dps = dps
        F, t0, y0, T = PROBLEMS[nm]()
        t = time.perf_counter()
        f = mp.odefun(F, t0, y0)
        y = f(T)
        el = time.perf_counter() - t
        mp.mp.dps = 130
        ref = [mp.mpf(v) for v in TRUTH[nm]]
        err = max(abs(mp.mpf(a) - b) / max(1, abs(b)) for a, b in zip(y, ref))
        print('%s,%d,%.3f,%s' % (nm, dps, el, mp.nstr(err, 3)), flush=True)
