#!/usr/bin/env python3
"""Accuracy sweep of the machine regularized incomplete gamma / beta family
(issue #222) against mpmath at 50 digits.

    python3 tools/incgamma_beta_sweep.py [--n N] [--seed S] [--mathilda ./Mathilda]

Random arguments over broad ranges, including extreme parameters and deep
tails, are evaluated by the Mathilda binary (its machine kernels, through the
packed buffer path: the same helper as the scalar, NDArray and Compile[]
surfaces) and compared with mpmath at the EXACT double inputs:

    GammaRegularized[a, x] (Q) and GammaRegularized[a, 0, x] (P)
        a in [1e-3, 1e6] log-uniform, x around a, around a +- k sqrt(a), and
        log-uniform in [1e-4, 3e6]
    InverseGammaRegularized[a, s], InverseGammaRegularized[a, 0, p]
        a in [1e-3, 1e5], targets log-uniform down to 1e-300 and uniform
    BetaRegularized[x, a, b]
        a, b in [1e-3, 1e5] log-uniform, x around the mean, uniform, and in
        both tails
    InverseBetaRegularized[p, a, b]
        a, b in [1e-2, 1e4], targets down to 1e-300 on either side

Reported per function: the error in ulps (of the reference value), and the
error over the problem's condition number |x f'(x)/f(x)| (+1), so tails --
where an ulp of input moves the value by many ulps -- are judged on what any
algorithm at the given input precision can achieve.  Declines (the machine
kernel hands the point to arbitrary precision; the binary then answers in
MPFR) are counted separately.  Exit status 1 if any normalized error exceeds
--max-norm (default 64).
"""
import argparse
import math
import os
import random
import subprocess
import sys
import tempfile

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
mp.mp.dps = 50


def ulps(v, ref):
    ref = float(ref)
    if ref == 0.0:
        return 0.0 if v == 0.0 else float("inf")
    e = math.frexp(abs(ref))[1]
    return abs(v - ref) / math.ldexp(1.0, e - 53)


def gamma_pq(a, x):
    """P, Q at exact double inputs, robust for large a."""
    A, X = mp.mpf(a), mp.mpf(x)
    P = Q = None
    try:
        P = mp.gammainc(A, 0, X, regularized=True)
    except Exception:
        pass
    try:
        Q = mp.gammainc(A, X, mp.inf, regularized=True)
    except Exception:
        pass
    # a complement formed at enough extra digits that the small side keeps 50
    for _ in range(2):
        if P is None and Q is not None:
            with mp.workdps(mp.mp.dps + 40):
                P = 1 - mp.gammainc(A, X, mp.inf, regularized=True)
        if Q is None and P is not None:
            extra = 60
            for _ in range(3):
                with mp.workdps(mp.mp.dps + extra):
                    Q = 1 - mp.gammainc(A, 0, X, regularized=True)
                if Q > 0 and -mp.log10(Q) + 30 <= extra:
                    break
                extra = int(-mp.log10(Q)) + 60 if Q > 0 else 2 * extra
                if extra > 20000:
                    return P, None
    return P, Q


def _bfrac_cf(a, b, x):
    tiny = mp.mpf(10) ** (-2 * mp.mp.dps)
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = mp.mpf(1), 1 - qab * x / qap
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 500000):
        m2 = 2 * m
        for aa in (m * (b - m) * x / ((qam + m2) * (a + m2)),
                   -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))):
            d = 1 + aa * d
            d = d if abs(d) > tiny else tiny
            c = 1 + aa / c
            c = c if abs(c) > tiny else tiny
            d = 1 / d
            h *= d * c
        if abs(d * c - 1) < mp.mpf(10) ** (-mp.mp.dps + 5):
            return h
    raise ValueError("cf")


def beta_ij(x, a, b):
    """I_x(a, b) and 1 - I_x(a, b) at exact double inputs (mpmath's betainc does
    not converge for large parameters; the fraction does, at 60 digits)."""
    with mp.workdps(60):
        x, a, b = mp.mpf(x), mp.mpf(a), mp.mpf(b)
        lb = mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b)
        if x < (a + 1) / (a + b + 2):
            i = mp.exp(a * mp.log(x) + b * mp.log1p(-x) - mp.log(a) - lb) * _bfrac_cf(a, b, x)
            return i, 1 - i
        j = mp.exp(b * mp.log1p(-x) + a * mp.log(x) - mp.log(b) - lb) * _bfrac_cf(b, a, 1 - x)
        return 1 - j, j


def M(x):
    """A double as a Mathilda machine-real literal (round-trip repr, *^ exponent)."""
    r = repr(float(x))
    return r.replace("e", "*^") if "e" in r else (r if "." in r else r + ".")


def run_mathilda(exe, header, calls):
    """Evaluate `calls` (Mathilda expressions) in one -file run, one InputForm
    value per line ("$" for anything that is not a machine Real)."""
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as fh:
        fh.write(header)
        for c in calls:
            fh.write('With[{v = %s}, Print[If[Head[v] === Real, ToString[InputForm[v]], "$"]]];\n' % c)
        path = fh.name
    try:
        out = subprocess.run([exe, "-file", path], capture_output=True, text=True,
                             timeout=3600).stdout.split("\n")
    finally:
        os.unlink(path)
    vals = []
    for line in out[:len(calls)]:
        line = line.strip()
        if line in ("$", ""):
            vals.append(None)
            continue
        v = float(line.replace("*^", "e").split("`")[0])
        # an MPFR answer outside the double range is the arbitrary-precision
        # path's (a decline of the machine kernel), not a machine value
        vals.append(None if (v != 0.0 and (abs(v) < 2.3e-308 or math.isinf(v))) or "`" in line else v)
    return vals


def report(name, rows, declined, max_norm):
    rows.sort(key=lambda r: -r[0])
    hist = [0] * 5
    for r in rows:
        u = r[1]
        hist[0 if u <= 1 else 1 if u <= 4 else 2 if u <= 16 else 3 if u <= 64 else 4] += 1
    med = sorted(r[1] for r in rows)[len(rows) // 2] if rows else 0
    worst = rows[0] if rows else (0, 0, 0, ())
    print(f"{name:<34} n={len(rows):5d}  declined={declined:4d}  median {med:.0f} ulp  "
          f"<=1:{hist[0]} <=4:{hist[1]} <=16:{hist[2]} <=64:{hist[3]} >64:{hist[4]}  "
          f"worst/cond {worst[0]:.1f} ({worst[1]:.0f} ulp, cond {worst[2]:.3g}) at {worst[3]}")
    return worst[0] <= max_norm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--mathilda", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--max-norm", type=float, default=64.0)
    args = ap.parse_args()
    rnd = random.Random(args.seed)
    ok = True

    # ---- GammaRegularized: Q and P ----
    cases = []
    for _ in range(args.n):
        a = 10 ** rnd.uniform(-3, 6)
        r = rnd.random()
        if r < 0.4:
            x = a * 10 ** rnd.uniform(-0.6, 0.6)
        elif r < 0.6:
            x = a + rnd.gauss(0, 1) * math.sqrt(a) * 3
        else:
            x = 10 ** rnd.uniform(-4, 6.5)
        cases.append((a, x if x > 0 else a))
    qv = run_mathilda(args.mathilda, "", ["GammaRegularized[%s, %s]" % (M(a), M(x)) for a, x in cases])
    pv = run_mathilda(args.mathilda, "", ["GammaRegularized[%s, 0, %s]" % (M(a), M(x)) for a, x in cases])
    for name, vals, which in (("GammaRegularized[a, x] (Q)", qv, 1), ("GammaRegularized[a, 0, x] (P)", pv, 0)):
        rows, dec = [], 0
        for (a, x), v in zip(cases, vals):
            P, Q = gamma_pq(a, x)
            if P is None or Q is None:
                continue
            ref = (P, Q)[which]
            if ref < 2.3e-308:
                continue
            if v is None:
                dec += 1
                continue
            A, X = mp.mpf(a), mp.mpf(x)
            cond = float(abs(mp.exp(A * mp.log(X) - X - mp.loggamma(A)) / ref)) + 1.0
            u = ulps(v, ref)
            rows.append((u / cond, u, cond, (a, x)))
        ok &= report(name, rows, dec, args.max_norm)

    # ---- InverseGammaRegularized ----
    cases = []
    for _ in range(args.n // 2):
        a = 10 ** rnd.uniform(-3, 5)
        t = 10 ** rnd.uniform(-300, math.log10(0.5)) if rnd.random() < 0.5 else rnd.uniform(0.001, 0.5)
        lower = rnd.random() < 0.5
        cases.append((a, t, lower))
    calls = ["InverseGammaRegularized[%s, 0, %s]" % (M(a), M(t)) if lower else
             "InverseGammaRegularized[%s, %s]" % (M(a), M(t)) for a, t, lower in cases]
    vals = run_mathilda(args.mathilda, "", calls)
    rows, dec = [], 0
    for (a, t, lower), v in zip(cases, vals):
        if v is None:
            dec += 1
            continue
        A, T, X = mp.mpf(a), mp.mpf(t), mp.mpf(v)
        good = True
        for _ in range(100):
            P, Q = gamma_pq(A, X)
            F = P if lower else Q
            if F is None or F <= 0:
                good = False
                break
            D = mp.exp(A * mp.log(X) - X - mp.loggamma(A))
            step = mp.log(F / T) * F / D * (1 if lower else -1)
            Xn = X * mp.exp(-step)
            if abs(Xn - X) < X * mp.mpf(10) ** -40:
                X = Xn
                break
            X = Xn
        if not good or X < 2.3e-308:
            continue
        cond = float(abs(F / D)) + 1.0
        u = ulps(v, X)
        rows.append((u / cond, u, cond, (a, t, "P" if lower else "Q")))
    ok &= report("InverseGammaRegularized", rows, dec, args.max_norm)

    # ---- BetaRegularized ----
    cases = []
    for _ in range(args.n):
        a, b = 10 ** rnd.uniform(-3, 5), 10 ** rnd.uniform(-3, 5)
        r = rnd.random()
        if r < 0.4:
            m = a / (a + b)
            x = m + rnd.gauss(0, 1) * math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1))) * 3
        elif r < 0.7:
            x = rnd.random()
        else:
            x = 10 ** rnd.uniform(-30, 0) if rnd.random() < 0.5 else 1 - 10 ** rnd.uniform(-16, -0.3)
        cases.append((min(max(x, 1e-300), 1 - 1e-16), a, b))
    vals = run_mathilda(args.mathilda, "", ["BetaRegularized[%s, %s, %s]" % tuple(M(v) for v in c) for c in cases])
    rows, dec = [], 0
    for (x, a, b), v in zip(cases, vals):
        i, _ = beta_ij(x, a, b)
        if i < 2.3e-308:
            continue
        if v is None:
            dec += 1
            continue
        with mp.workdps(40):
            X, A, B = mp.mpf(x), mp.mpf(a), mp.mpf(b)
            dens = mp.exp((A - 1) * mp.log(X) + (B - 1) * mp.log1p(-X) -
                          (mp.loggamma(A) + mp.loggamma(B) - mp.loggamma(A + B)))
            cond = float(X * (1 - X) * dens / i) + 1.0
        u = ulps(v, i)
        rows.append((u / cond, u, cond, (x, a, b)))
    ok &= report("BetaRegularized[x, a, b]", rows, dec, args.max_norm)

    # ---- InverseBetaRegularized ----
    cases = []
    for _ in range(args.n // 2):
        a, b = 10 ** rnd.uniform(-2, 4), 10 ** rnd.uniform(-2, 4)
        t = 10 ** rnd.uniform(-300, math.log10(0.5)) if rnd.random() < 0.4 else rnd.uniform(0.001, 0.5)
        p = t if rnd.random() < 0.5 else 1 - t
        cases.append((p, a, b))
    vals = run_mathilda(args.mathilda, "", ["InverseBetaRegularized[%s, %s, %s]" % tuple(M(v) for v in c) for c in cases])
    rows, dec = [], 0
    for (p, a, b), v in zip(cases, vals):
        if v is None:
            dec += 1
            continue
        if v <= 0.0 or v >= 1.0:
            continue
        q = 1 - p
        lower = p <= q
        t = mp.mpf(min(p, q)) if lower else mp.mpf(q)
        with mp.workdps(40):
            A, B, X = mp.mpf(a), mp.mpf(b), mp.mpf(v)
            lb = mp.loggamma(A) + mp.loggamma(B) - mp.loggamma(A + B)
            good = True
            for _ in range(100):
                if not (0 < X < 1):
                    good = False
                    break
                I, J = beta_ij(X, A, B)
                F = I if lower else J
                if F <= 0:
                    good = False
                    break
                D = mp.exp((A - 1) * mp.log(X) + (B - 1) * mp.log1p(-X) - lb)
                Xn = X - mp.log(F / t) / ((D / F) if lower else (-D / F))
                if Xn <= 0:
                    Xn = X / 2
                if Xn >= 1:
                    Xn = (X + 1) / 2
                if abs(Xn - X) < X * mp.mpf(10) ** -35:
                    X = Xn
                    break
                X = Xn
            if not good or X < 2.3e-308:
                continue
            cond = float(abs(F / (X * D))) + 1.0
        u = ulps(v, X)
        rows.append((u / cond, u, cond, (p, a, b)))
    ok &= report("InverseBetaRegularized", rows, dec, args.max_norm)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
