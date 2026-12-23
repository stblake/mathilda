"""Ground truth for the problems without a closed form: mpmath Taylor series
integration (mpmath.odefun) at 40 digits, written to truth.json as strings.
Lorenz to t = 20 amplifies initial errors by ~1e8, so the 40-digit solution
is still exact to ~30 digits."""
import json, os, sys
sys.dont_write_bytecode = True
import mpmath
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HERE = os.path.dirname(os.path.abspath(__file__))
mpmath.mp.dps = 40
out = {}
def solve(F, y0, T):
    sol = mpmath.odefun(F, 0, [mpmath.mpf(v) for v in y0])
    return [mpmath.nstr(v, 35) for v in sol(T)]
out["lotka"] = solve(lambda t, y: [mpmath.mpf(3)/2*y[0] - y[0]*y[1], -3*y[1] + y[0]*y[1]], [10, 5], 15)
out["bruss"] = solve(lambda t, y: [1 + y[0]**2*y[1] - 4*y[0], 3*y[0] - y[0]**2*y[1]], ["1.5", 3], 20)
out["lorenz"] = solve(lambda t, y: [10*(y[1] - y[0]), y[0]*(28 - y[2]) - y[1], y[0]*y[1] - mpmath.mpf(8)/3*y[2]], [1, 1, 1], 20)
def pleiades(t, y):
    x = y[0:7]; yy = y[7:14]
    ax = []; ay = []
    for i in range(7):
        sx = mpmath.mpf(0); sy = mpmath.mpf(0)
        for j in range(7):
            if i == j: continue
            dx = x[j] - x[i]; dy = yy[j] - yy[i]
            r3 = (dx*dx + dy*dy)**mpmath.mpf(1.5)
            sx += (j + 1)*dx/r3; sy += (j + 1)*dy/r3
        ax.append(sx); ay.append(sy)
    return list(y[14:21]) + list(y[21:28]) + ax + ay
x0 = [3, 3, -1, -3, 2, -2, 2]; yy0 = [3, -3, 2, 0, 0, -4, 4]
vx0 = [0, 0, 0, 0, 0, "1.75", "-1.5"]; vy0 = [0, 0, 0, "-1.25", 1, 0, 0]
out["pleiades"] = solve(pleiades, x0 + yy0 + vx0 + vy0, 3)
json.dump(out, open(os.path.join(HERE, "truth.json"), "w"), indent=1)
print("written", list(out))
