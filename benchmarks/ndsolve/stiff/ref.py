"""Reference solutions by scipy Radau at rtol=1e-13 (self-consistency checked against 1e-12)."""
import sys, numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, '.')
from problems import PROBLEMS
for name, (f, j, y0, ts) in PROBLEMS.items():
    atol = 1e-30 if name == "E5" else 1e-14
    r1 = solve_ivp(f, ts, y0, method='Radau', jac=j, rtol=1e-13, atol=atol)
    r2 = solve_ivp(f, ts, y0, method='Radau', jac=j, rtol=1e-12, atol=atol*10)
    y1 = r1.y[:, -1]; y2 = r2.y[:, -1]
    print(name, repr(list(y1)), "selfcons", np.max(np.abs(y1-y2)/np.maximum(np.abs(y1), 1e-300)))
