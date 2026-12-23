"""Method-of-lines baseline: numpy finite differences + scipy solve_ivp(BDF).

The same semidiscretisation as Mathilda's NDSolve MethodOfLines (Fornberg
stencils of the given DifferenceOrder, central in the interior, shifted
one-sided near a boundary, Dirichlet nodes eliminated, Neumann nodes eliminated
through a one-sided first-derivative formula, cyclic stencils when periodic),
integrated by solve_ivp(method='BDF', jac_sparsity=...).  Each case prints one
line: label, N, error, steps, nfev, njev, nlu, time (min of R runs).

Run: benchmarks/.venv/bin/python -I mol_scipy.py [case ...]
"""
import sys, time
import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp

R = 3          # repetitions; the minimum is reported


def fornberg(m, xs, z):
    """Fornberg weights for the m-th derivative at z on nodes xs."""
    n = len(xs)
    c = np.zeros((n, m + 1))
    c1 = 1.0
    c4 = xs[0] - z
    c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, m)
        c2 = 1.0
        c5 = c4
        c4 = xs[i] - z
        for j in range(i):
            c3 = xs[i] - xs[j]
            c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c[:, m]


def stencil(j, nx, deriv, order, h):
    npts = order + 1 if deriv <= 2 else deriv + order
    npts = max(npts, deriv + 1)
    npts = min(npts, nx)
    lo = j - npts // 2
    lo = max(lo, 0)
    if lo + npts > nx:
        lo = nx - npts
    idx = np.arange(lo, lo + npts)
    w = fornberg(deriv, (idx - j).astype(float), 0.0) / h ** deriv
    return idx, w


def diff_matrix(nx, deriv, order, h, bc):
    """Matrix D (on the unknowns) and the boundary map B such that the
    derivative at the unknowns is D @ U + B @ g, g = (left, right) boundary data.

    bc = 'dirichlet': unknowns are nodes 1..nx-2; g holds the boundary values.
    bc = 'neumann'  : unknowns 1..nx-2; g holds u_x at the ends; the boundary
                      value is eliminated through the one-sided u_x stencil.
    bc = 'periodic' : unknowns are nodes 0..nx-2 (node nx-1 = node 0)."""
    if bc == 'periodic':
        M = nx - 1
        p = order + 1 if deriv <= 2 else deriv + order
        p = min(max(p, deriv + 1), M)
        half = p // 2
        offs = np.arange(-half, -half + p)
        w = fornberg(deriv, offs.astype(float), 0.0) / h ** deriv
        D = sp.lil_matrix((M, M))
        for j in range(M):
            for o, ww in zip(offs, w):
                D[j, (j + o) % M] += ww
        return D.tocsr(), None
    nu = nx - 2
    # boundary node value as affine map of the unknowns + data:
    # val_b = cb . U + db * g_b
    rows = []
    for jb in (0, nx - 1):
        cb = np.zeros(nu)
        if bc == 'dirichlet':
            db = 1.0
        else:
            idx, w = stencil(jb, nx, 1, order, h)
            w0 = w[idx == jb][0]
            for k, ww in zip(idx, w):
                if k != jb:
                    cb[k - 1] -= ww / w0
            db = 1.0 / w0
        rows.append((cb, db))
    D = sp.lil_matrix((nu, nu))
    B = np.zeros((nu, 2))
    for j in range(1, nx - 1):
        idx, w = stencil(j, nx, deriv, order, h)
        for k, ww in zip(idx, w):
            if k == 0 or k == nx - 1:
                cb, db = rows[0] if k == 0 else rows[1]
                D[j - 1, :] += ww * cb
                B[j - 1, 0 if k == 0 else 1] += ww * db
            else:
                D[j - 1, k - 1] += ww
    return D.tocsr(), B


def run(fun, y0, tspan, jac=None, sparsity=None, rtol=1e-8, atol=1e-8, method='BDF'):
    best = None
    for _ in range(R):
        t0 = time.perf_counter()
        kw = {}
        if jac is not None:
            kw['jac'] = jac
        elif sparsity is not None:
            kw['jac_sparsity'] = sparsity
        sol = solve_ivp(fun, tspan, y0, method=method, rtol=rtol, atol=atol, **kw)
        dt = time.perf_counter() - t0
        if best is None or dt < best[1]:
            best = (sol, dt)
    return best


def report(label, n, err, sol, dt):
    print(f"{label:28s} N={n:5d} err={err:9.3e} steps={len(sol.t)-1:6d} "
          f"nfev={sol.nfev:6d} njev={sol.njev:4d} nlu={sol.nlu:5d} time={dt*1e3:9.2f} ms",
          flush=True)


# ---------------------------------------------------------------- cases
def heat1d(n, order=4, rtol=1e-8, atol=1e-8):
    h = 1.0 / (n - 1)
    D, B = diff_matrix(n, 2, order, h, 'dirichlet')
    x = np.linspace(0, 1, n)[1:-1]
    y0 = np.sin(np.pi * x)
    sol, dt = run(lambda t, u: D @ u, y0, (0, 0.1), jac=D, rtol=rtol, atol=atol)
    err = np.max(np.abs(sol.y[:, -1] - np.exp(-np.pi**2 * 0.1) * np.sin(np.pi * x)))
    report(f"heat1d o{order} jac", n, err, sol, dt)
    sol, dt = run(lambda t, u: D @ u, y0, (0, 0.1), sparsity=(D != 0), rtol=rtol, atol=atol)
    err = np.max(np.abs(sol.y[:, -1] - np.exp(-np.pi**2 * 0.1) * np.sin(np.pi * x)))
    report(f"heat1d o{order} sparsity", n, err, sol, dt)


def heat2d(n, order=4):
    h = 1.0 / (n - 1)
    D, B = diff_matrix(n, 2, order, h, 'dirichlet')
    I = sp.identity(n - 2, format='csr')
    L = (sp.kron(D, I) + sp.kron(I, D)).tocsr()
    x = np.linspace(0, 1, n)[1:-1]
    X, Y = np.meshgrid(x, x, indexing='ij')
    y0 = (np.sin(np.pi * X) * np.sin(np.pi * Y)).ravel()
    sol, dt = run(lambda t, u: L @ u, y0, (0, 0.1), sparsity=(L != 0))
    err = np.max(np.abs(sol.y[:, -1] - np.exp(-2 * np.pi**2 * 0.1) * y0))
    report(f"heat2d o{order}", n, err, sol, dt)


def wave(n, order=4):
    h = 1.0 / (n - 1)
    D, B = diff_matrix(n, 2, order, h, 'dirichlet')
    m = n - 2
    x = np.linspace(0, 1, n)[1:-1]
    J = sp.bmat([[None, sp.identity(m)], [D, None]]).tocsr()
    y0 = np.concatenate([np.sin(np.pi * x), np.zeros(m)])
    sol, dt = run(lambda t, y: J @ y, y0, (0, 2.0), sparsity=(J != 0), method='BDF')
    err = np.max(np.abs(sol.y[:m, -1] - np.cos(np.pi * 2.0) * np.sin(np.pi * x)))
    report(f"wave o{order} BDF", n, err, sol, dt)
    sol, dt = run(lambda t, y: J @ y, y0, (0, 2.0), method='RK45')
    err = np.max(np.abs(sol.y[:m, -1] - np.cos(np.pi * 2.0) * np.sin(np.pi * x)))
    report(f"wave o{order} RK45", n, err, sol, dt)


def advection_upwind(n):
    # u_t + u_x = 0, periodic on [0,1], donor cell (wind +1)
    M = n - 1
    h = 1.0 / M
    x = np.arange(M) * h
    y0 = np.sin(2 * np.pi * x)
    f = lambda t, u: -(u - np.roll(u, 1)) / h
    sol, dt = run(f, y0, (0, 1.0), method='RK45')
    err = np.max(np.abs(sol.y[:, -1] - np.sin(2 * np.pi * (x - 1.0))))
    report("advection upwind RK45", n, err, sol, dt)


def burgers(n, order=4, nu=0.02, a=1.1, T=1.0):
    # u_t + u u_x = nu u_xx on [0,1], Dirichlet 0; Cole-Hopf exact solution
    h = 1.0 / (n - 1)
    D1, _ = diff_matrix(n, 1, order, h, 'dirichlet')
    D2, _ = diff_matrix(n, 2, order, h, 'dirichlet')
    x = np.linspace(0, 1, n)[1:-1]
    ex = lambda t: 2 * nu * np.pi * np.exp(-nu * np.pi**2 * t) * np.sin(np.pi * x) / (
        a + np.exp(-nu * np.pi**2 * t) * np.cos(np.pi * x))
    f = lambda t, u: -u * (D1 @ u) + nu * (D2 @ u)
    S = ((D1 != 0) + (D2 != 0) + sp.identity(n - 2)) != 0
    sol, dt = run(f, ex(0.0), (0, T), sparsity=S)
    err = np.max(np.abs(sol.y[:, -1] - ex(T)))
    report(f"burgers o{order}", n, err, sol, dt)


def bruss1d_setup(n, order=2, alpha=0.02, A=1.0, Bc=3.0):
    h = 1.0 / (n - 1)
    D, B = diff_matrix(n, 2, order, h, 'dirichlet')
    x = np.linspace(0, 1, n)[1:-1]
    gu = B @ np.array([1.0, 1.0])
    gv = B @ np.array([3.0, 3.0])
    m = n - 2
    def f(t, y):
        u = y[:m]; v = y[m:]
        u2v = u * u * v
        return np.concatenate([A + u2v - (Bc + 1) * u + alpha * (D @ u + gu),
                               Bc * u - u2v + alpha * (D @ v + gv)])
    Dn = (D != 0).astype(int) + sp.identity(m, dtype=int)
    I = sp.identity(m, dtype=int)
    S = sp.bmat([[Dn, I], [I, Dn]]) != 0
    y0 = np.concatenate([1 + np.sin(2 * np.pi * x), 3 * np.ones(m)])
    return f, y0, S, x


def bruss1d(n, order=2, rtol=1e-8, atol=1e-8, ref=None):
    f, y0, S, x = bruss1d_setup(n, order)
    sol, dt = run(f, y0, (0, 10.0), sparsity=S, rtol=rtol, atol=atol)
    m = n - 2
    u = sol.y[:m, -1]
    err = float('nan')
    if ref is not None:
        err = np.max(np.abs(u - np.interp(x, ref[0], ref[1])))
    report(f"bruss1d o{order} tol{rtol:.0e}", n, err, sol, dt)
    return x, u


def bruss2d(n, order=2, alpha=0.002, T=1.0):
    # u_t = 1 + u^2 v - 4.4 u + alpha Lap u, v_t = 3.4 u - u^2 v + alpha Lap v
    # zero Neumann on [0,1]^2; u0 = 0.5 + y, v0 = 1 + 5 x  (HW II, BRUSS-2D)
    h = 1.0 / (n - 1)
    D, B = diff_matrix(n, 2, order, h, 'neumann')
    m = n - 2
    I = sp.identity(m, format='csr')
    L = (sp.kron(D, I) + sp.kron(I, D)).tocsr()
    x = np.linspace(0, 1, n)[1:-1]
    X, Y = np.meshgrid(x, x, indexing='ij')
    M = m * m
    def f(t, y):
        u = y[:M]; v = y[M:]
        u2v = u * u * v
        return np.concatenate([1 + u2v - 4.4 * u + alpha * (L @ u),
                               3.4 * u - u2v + alpha * (L @ v)])
    Ln = (L != 0).astype(int) + sp.identity(M, dtype=int)
    Id = sp.identity(M, dtype=int)
    S = sp.bmat([[Ln, Id], [Id, Ln]]) != 0
    y0 = np.concatenate([(0.5 + Y).ravel(), (1 + 5 * X).ravel()])
    sol, dt = run(f, y0, (0, T), sparsity=S)
    report(f"bruss2d o{order}", n, float('nan'), sol, dt)
    return sol.y[:M, -1].reshape(m, m)


def allen_cahn(n, order=4, eps=0.01, T=70.0):
    # Trefethen p34: u_t = eps u_xx + u - u^3 on [-1,1], u(-1)=-1, u(1)=1
    h = 2.0 / (n - 1)
    D, B = diff_matrix(n, 2, order, h, 'dirichlet')
    xg = np.linspace(-1, 1, n)
    x = xg[1:-1]
    g = B @ np.array([-1.0, 1.0])
    f = lambda t, u: eps * (D @ u + g) + u - u**3
    S = ((D != 0) + sp.identity(n - 2)) != 0
    y0 = 0.53 * x + 0.47 * np.sin(-1.5 * np.pi * x)
    sol, dt = run(f, y0, (0, T), sparsity=S)
    report(f"allen-cahn o{order}", n, float('nan'), sol, dt)
    return x, sol.y[:, -1]


def kdv(n, order=4, c=1.0, L=20.0, T=5.0):
    # u_t + u u_x + u_xxx = 0, periodic [-L, L]; soliton 3c sech^2(sqrt(c)/2 (x - c t))
    M = n - 1
    h = 2 * L / M
    D1, _ = diff_matrix(n, 1, order, h, 'periodic')
    D3, _ = diff_matrix(n, 3, order, h, 'periodic')
    x = -L + np.arange(M) * h
    ex = lambda t: 3 * c / np.cosh(np.sqrt(c) / 2 * (x - c * t))**2
    f = lambda t, u: -u * (D1 @ u) - D3 @ u
    S = ((D1 != 0) + (D3 != 0) + sp.identity(M)) != 0
    sol, dt = run(f, ex(0.0), (0, T), sparsity=S)
    err = np.max(np.abs(sol.y[:, -1] - ex(T)))
    report(f"kdv o{order}", n, err, sol, dt)


def kdv6(n, order=4, method='Radau'):
    # the default-settings KdV of mol_mathilda.m: u_t + 6 u u_x + u_xxx = 0, periodic
    # [-15, 15], u0 = 2 sech^2 x, to t = 1; exact 2 sech^2(x - 4 t).  n = the grid NDSolve
    # chose (Mathilda 1537, the reference 441); the exact sparse Jacobian.
    M = n - 1
    h = 30.0 / M
    D1, _ = diff_matrix(n, 1, order, h, 'periodic')
    D3, _ = diff_matrix(n, 3, order, h, 'periodic')
    x = -15.0 + np.arange(M) * h
    f = lambda t, u: -6 * u * (D1 @ u) - D3 @ u
    jac = lambda t, u: (-6 * (sp.diags(D1 @ u) + sp.diags(u) @ D1) - D3).tocsc()
    sol, dt = run(f, 2 / np.cosh(x)**2, (0, 1), jac=jac, method=method)
    err = np.max(np.abs(sol.y[:, -1] - 2 / np.cosh(x - 4)**2))
    report(f"kdv6 {method}", n, err, sol, dt)


CASES = {
    'heat1d': lambda: [heat1d(n) for n in (101, 501, 2001)],
    'heat1d2': lambda: [heat1d(n, order=2) for n in (101, 501, 2001)],
    'heat2d': lambda: heat2d(51),
    'wave': lambda: [wave(n) for n in (101, 401)],
    'advection': lambda: [advection_upwind(n) for n in (101, 401)],
    'burgers': lambda: [burgers(n) for n in (101, 401, 1001)],
    'bruss1d': None,
    'bruss2d': lambda: bruss2d(52),
    'allencahn': lambda: [allen_cahn(n) for n in (101, 401)],
    'kdv': lambda: [kdv(n) for n in (201, 401)],
    'kdv6': lambda: [kdv6(441, method='Radau'), kdv6(1537, method='Radau'), kdv6(441, method='BDF')],
}


def bruss1d_all():
    xr, ur = bruss1d(4001, order=4, rtol=1e-11, atol=1e-11)
    print(f"# bruss1d reference u(10, 0.5) = {np.interp(0.5, xr, ur):.15g}")
    ref = (xr, ur)
    for n in (101, 501, 1001, 2001):
        bruss1d(n, order=2, ref=ref)
    for tol in (1e-3, 1e-6, 1e-9):
        bruss1d(501, order=4, rtol=tol, atol=tol, ref=ref)


CASES['bruss1d'] = bruss1d_all

if __name__ == '__main__':
    names = sys.argv[1:] or list(CASES)
    for nm in names:
        CASES[nm]()
