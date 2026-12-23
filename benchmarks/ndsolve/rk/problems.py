"""The non-stiff problem set of the NDSolve explicit-method benchmark, with the
ground truth used to score every solver (closed forms where they exist, else an
mpmath Taylor solution at 40 digits, cached in truth.json)."""
import math, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

def arenstorf():
    mu = 0.012277471; mup = 1 - mu
    def f(t, y):
        x, yy, vx, vy = y
        D1 = ((x + mu)**2 + yy**2)**1.5; D2 = ((x - mup)**2 + yy**2)**1.5
        return [vx, vy, x + 2*vy - mup*(x + mu)/D1 - mu*(x - mup)/D2,
                yy - 2*vx - mup*yy/D1 - mu*yy/D2]
    y0 = [0.994, 0.0, 0.0, -2.00158510637908252240537862224]
    T = 17.0652165601579625588917206249
    return f, (0.0, T), y0, y0

def twobody():
    e = 0.9
    def f(t, y):
        q1, q2, p1, p2 = y
        r3 = (q1*q1 + q2*q2)**1.5
        return [p1, p2, -q1/r3, -q2/r3]
    y0 = [1 - e, 0.0, 0.0, math.sqrt((1 + e)/(1 - e))]
    return f, (0.0, 6*math.pi), y0, y0

def scalar():
    f = lambda t, y: [y[0]*math.cos(t)]
    return f, (0.0, 20.0), [1.0], [math.exp(math.sin(20.0))]

def lotka():
    f = lambda t, y: [1.5*y[0] - y[0]*y[1], -3*y[1] + y[0]*y[1]]
    return f, (0.0, 15.0), [10.0, 5.0], None

def bruss():
    f = lambda t, y: [1 + y[0]**2*y[1] - 4*y[0], 3*y[0] - y[0]**2*y[1]]
    return f, (0.0, 20.0), [1.5, 3.0], None

def lorenz():
    f = lambda t, y: [10*(y[1] - y[0]), y[0]*(28 - y[2]) - y[1], y[0]*y[1] - 8/3*y[2]]
    return f, (0.0, 20.0), [1.0, 1.0, 1.0], None

def pleiades():
    m = np.arange(1, 8, dtype=float)
    def f(t, y):
        x = y[0:7]; yy = y[7:14]; vx = y[14:21]; vy = y[21:28]
        dx = x[None, :] - x[:, None]; dy = yy[None, :] - yy[:, None]
        r3 = (dx*dx + dy*dy)**1.5
        np.fill_diagonal(r3, 1.0)
        ax = (m[None, :]*dx/r3).sum(axis=1) - 0.0
        ay = (m[None, :]*dy/r3).sum(axis=1)
        return np.concatenate([vx, vy, ax, ay])
    x0 = [3, 3, -1, -3, 2, -2, 2]; y0 = [3, -3, 2, 0, 0, -4, 4]
    vx0 = [0, 0, 0, 0, 0, 1.75, -1.5]; vy0 = [0, 0, 0, -1.25, 1, 0, 0]
    return f, (0.0, 3.0), [float(v) for v in x0 + y0 + vx0 + vy0], None

N_LIN = 500   # pairs: a 1000-dimensional linear system
def linear1000():
    k = np.arange(1, N_LIN + 1)
    a = 0.1 * k / N_LIN; w = 1.0 + k / N_LIN
    def f(t, y):
        x = y[0::2]; v = y[1::2]
        out = np.empty_like(y)
        out[0::2] = -a*x + w*v; out[1::2] = -w*x - a*v
        return out
    T = 10.0
    y0 = np.zeros(2*N_LIN); y0[0::2] = 1.0
    yT = np.empty(2*N_LIN); yT[0::2] = np.exp(-a*T)*np.cos(w*T); yT[1::2] = -np.exp(-a*T)*np.sin(w*T)
    return f, (0.0, T), list(y0), list(yT)

PROBLEMS = {"scalar": scalar, "lotka": lotka, "arenstorf": arenstorf, "twobody": twobody,
            "bruss": bruss, "lorenz": lorenz, "pleiades": pleiades, "linear1000": linear1000}

def truth(name):
    f, span, y0, yT = PROBLEMS[name]()
    if yT is not None: return np.array(yT, dtype=float)
    cache = os.path.join(HERE, "truth.json")
    data = json.load(open(cache)) if os.path.exists(cache) else {}
    return np.array([float(v) for v in data[name]])
