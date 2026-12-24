#!/usr/bin/env python3
"""signal_oracle.py -- expected values for the signal-processing unit suites.

Run with a Python that has numpy + scipy (python3.11 on the development
machine):

    python3.11 tools/signal_oracle.py <case-group> > /tmp/out.h

and paste the printed C literals into tests/test_signal_<phase>.c. The values
are CHECKED IN: no Python runs at test time, and no other CAS is consulted --
scipy is the numeric ground truth for every routine scipy.signal has.

Each case prints   static const double NAME[] = { ... };   with 17 significant
digits (round-trip exact), and a comment with the scipy call that made it.
"""
import sys

import numpy as np
import scipy.signal as ss


def emit(name, arr, call):
    a = np.asarray(arr)
    if np.iscomplexobj(a):
        flat = np.column_stack([a.real.ravel(), a.imag.ravel()]).ravel()
        kind = "complex, interleaved"
    else:
        flat = a.astype(float).ravel()
        kind = "real"
    body = ", ".join(repr(float(v)) for v in flat)
    print(f"/* {call}  ({kind}, {a.size} values) */")
    print(f"static const double {name}[] = {{ {body} }};")
    print(f"#define {name}_N {a.size}")


def emit_src(name, arr):
    """An input vector as a C string of Mathilda source, for the test to splice."""
    print(f'static const char {name}[] = "{mlist(arr)}";')


def rng_signal(n, seed):
    r = np.random.default_rng(seed)
    return r.standard_normal(n)


def formula_signal(n):
    """A long deterministic test signal both sides can compute:
    Table[Sin[0.37 k] + 0.5 Cos[0.0123 k^2], {k, 0, n - 1}]."""
    k = np.arange(n, dtype=float)
    return np.sin(0.37 * k) + 0.5 * np.cos(0.0123 * k * k)


def mlist(a):
    """A numpy vector as Mathilda list source (exact round-trip reals)."""
    return "{" + ", ".join(repr(float(v)) for v in np.asarray(a).ravel()) + "}"


def group_phase1():
    # lfilter: first order, second order, high order, FIR, complex
    x = rng_signal(64, 1)
    emit_src("X64_SRC", x)
    emit("LF_O1", ss.lfilter([1.0], [1.0, -0.5], x), "lfilter([1], [1, -0.5], x64)")
    emit("LF_O2", ss.lfilter([0.2, 0.4, 0.2], [1.0, -0.6, 0.25], x),
         "lfilter([0.2,0.4,0.2], [1,-0.6,0.25], x64)")
    b, a = ss.butter(6, 0.2)
    emit_src("B6B_SRC", b)
    emit_src("B6A_SRC", a)
    emit("LF_B6", ss.lfilter(b, a, x), "lfilter(*butter(6, 0.2), x64)")
    emit("LF_A0", ss.lfilter([1.0, 2.0], [2.0, -1.0], x), "lfilter([1,2],[2,-1],x64)")
    h = ss.firwin(101, 0.3)
    emit_src("FIR101_SRC", h)
    xl = formula_signal(3000)
    yl = ss.lfilter(h, [1.0], xl)
    emit("LF_FIR_SUM", np.array([yl.sum(), (yl * yl).sum(), yl[1234], yl[-1]]),
         "lfilter(firwin(101, 0.3), [1], x3000): sum, sum of squares, y[1234], y[-1]")
    # RecurrenceFilter's yinit = {y[-1], y[-2]} with a zero input history is
    # lfilter's zi = lfiltic(b, a, y) (past outputs only).
    zi = ss.lfiltic([0.2, 0.4, 0.2], [1.0, -0.6, 0.25], [1.5, -0.5])
    emit("LF_TIC", zi, "lfiltic([0.2,0.4,0.2],[1,-0.6,0.25], y=[1.5,-0.5])")
    y, _ = ss.lfilter([0.2, 0.4, 0.2], [1.0, -0.6, 0.25], x, zi=zi)
    emit("LF_O2_ZI", y, "lfilter(..., x64, zi=LF_TIC)")
    xc = x + 1j * rng_signal(64, 3)
    emit_src("X64I_SRC", rng_signal(64, 3))
    emit("LF_CPLX", ss.lfilter([1.0, 0.5j], [1.0, -0.3 + 0.4j], xc),
         "lfilter([1, 0.5j], [1, -0.3+0.4j], x64 + 1j*x64i)")


def group_phase1b():
    x = rng_signal(64, 1)
    b, a = ss.butter(4, 0.25)
    emit_src("B4B_SRC", b)
    emit_src("B4A_SRC", a)
    emit("FF_ODD", ss.filtfilt(b, a, x), "filtfilt(*butter(4, 0.25), x64)")
    emit("FF_EVEN", ss.filtfilt(b, a, x, padtype="even"), "padtype=even")
    emit("FF_CONST", ss.filtfilt(b, a, x, padtype="constant", padlen=7), "padtype=constant, padlen=7")
    emit("FF_NONE", ss.filtfilt(b, a, x, padtype=None), "padtype=None")
    emit("FF_GUST", ss.filtfilt(b, a, x, method="gust"), "method=gust")
    emit("FF_GUST_IR", ss.filtfilt(b, a, x, method="gust", irlen=20), "method=gust, irlen=20")
    emit("FF_FIR", ss.filtfilt([0.25, 0.5, 0.25], [1.0], x), "filtfilt([.25,.5,.25],[1],x64)")
    xc = x + 1j * rng_signal(64, 3)
    emit("FF_CPLX", ss.filtfilt([1.0, 0.5j], [1.0, -0.3 + 0.4j], xc),
         "filtfilt([1, 0.5j], [1, -0.3+0.4j], x64 + 1j*x64i)")


def group_phase1c():
    x = rng_signal(64, 1)
    x37 = rng_signal(37, 5)
    emit_src("X37_SRC", x37)
    h = np.array([0.25, 0.5, 1.0, 0.5, 0.25, -0.125])
    emit_src("H6_SRC", h)
    emit("UFD_21", ss.upfirdn(h, x37, 2, 1), "upfirdn(h6, x37, 2, 1)")
    emit("UFD_23", ss.upfirdn(h, x37, 2, 3), "upfirdn(h6, x37, 2, 3)")
    emit("UFD_14", ss.upfirdn(h, x37, 1, 4), "upfirdn(h6, x37, 1, 4)")
    emit("UFD_53", ss.upfirdn(h, x37, 5, 3), "upfirdn(h6, x37, 5, 3)")
    emit("RP_32", ss.resample_poly(x37, 3, 2), "resample_poly(x37, 3, 2)")
    emit("RP_14", ss.resample_poly(x, 1, 4), "resample_poly(x64, 1, 4)")
    emit("RP_51", ss.resample_poly(x37, 5, 1), "resample_poly(x37, 5, 1)")
    emit("RP_64", ss.resample_poly(x37, 6, 4), "resample_poly(x37, 6, 4)  (gcd)")
    emit("RS_UP_E", ss.resample(x37, 50), "resample(x37, 50)")
    emit("RS_DN_E", ss.resample(x, 40), "resample(x64, 40)")
    emit("RS_DN_O", ss.resample(x, 33), "resample(x64, 33)")
    emit("RS_UP_O", ss.resample(x37, 81), "resample(x37, 81)")
    xc = x + 1j * rng_signal(64, 3)
    emit("RS_C_DN", ss.resample(xc, 40), "resample(x64 + 1j x64i, 40)")
    emit("RS_C_UP", ss.resample(xc, 90), "resample(x64 + 1j x64i, 90)")
    emit("RS_C_DNO", ss.resample(xc, 33), "resample(x64 + 1j x64i, 33)")


def group_phase1d():
    x = rng_signal(64, 1)
    x37 = rng_signal(37, 5)
    emit("HIL_64", ss.hilbert(x), "hilbert(x64)")
    emit("HIL_37", ss.hilbert(x37), "hilbert(x37)")
    emit("HIL_37_50", ss.hilbert(x37, 50), "hilbert(x37, N=50)")
    ph = np.cumsum(rng_signal(40, 7) * 2.0)
    emit_src("PH40_SRC", ph)
    emit("UNW", np.unwrap(ph), "numpy.unwrap(ph40)")
    emit("UNW_TOL", np.unwrap(ph, discont=4.0), "numpy.unwrap(ph40, discont=4)")
    emit("UNW_P", np.unwrap(ph, period=5.0), "numpy.unwrap(ph40, period=5)")
    emit("CZT_DFT", ss.czt(x37), "czt(x37)")
    emit("CZT_M", ss.czt(x37, 20), "czt(x37, 20)")
    w = np.exp(-0.05j - 0.002)
    a = 0.9 * np.exp(0.3j)
    emit("CZT_WA", ss.czt(x37, 25, w, a), "czt(x37, 25, exp(-0.05j-0.002), 0.9 exp(0.3j))")
    emit("DT_LIN", ss.detrend(x37), "detrend(x37)")
    emit("DT_CON", ss.detrend(x37, type="constant"), "detrend(x37, 'constant')")
    emit("DT_BP", ss.detrend(x37, bp=[10, 25]), "detrend(x37, bp=[10, 25])  (Mathilda: {11, 26})")
    t = np.arange(37.0)
    c = np.polyfit(t, x37, 2)
    emit("DT_Q", x37 - np.polyval(c, t), "x37 - polyval(polyfit(t, x37, 2))")
    q, r = ss.deconvolve([1.0, 5.0, 10.0, 9.0, 3.0, -1.0], [1.0, 2.0, 1.5])
    emit("DC_Q", q, "deconvolve([1,5,10,9,3,-1], [1,2,1.5]) quotient")
    emit("DC_R", r, "... remainder")
    d = x37 - x37.mean()
    acov = np.array([np.dot(d[h:], d[:len(d) - h]) / len(d) for h in range(10)])
    emit("ACOV10", acov, "biased autocovariance of x37, lags 0..9")
    ab = np.array([np.dot(x37[h:], x37[:len(x37) - h]) / len(x37) for h in range(10)])
    emit("AABS10", ab, "(1/n) sum x[t+h] x[t], lags 0..9")
    xl = formula_signal(3000)
    dl = xl - xl.mean()
    acl = np.array([np.dot(dl[h:], dl[:len(dl) - h]) / len(dl) for h in (0, 1, 50, 199)])
    emit("ACOV_LONG", acl / acl[0], "autocorrelation of x3000 at lags 0, 1, 50, 199")


def group_phase1e():
    x37 = rng_signal(37, 5)
    emit("SG_C52", ss.savgol_coeffs(5, 2, use="dot"), "savgol_coeffs(5, 2, use='dot')")
    emit("SG_C731", ss.savgol_coeffs(7, 3, deriv=1, use="dot"), "savgol_coeffs(7, 3, deriv=1, use='dot')")
    emit("SG_C942", ss.savgol_coeffs(9, 4, deriv=2, use="dot"), "savgol_coeffs(9, 4, deriv=2, use='dot')")
    emit("SG_F", ss.savgol_filter(x37, 7, 2), "savgol_filter(x37, 7, 2)")
    emit("SG_FD", ss.savgol_filter(x37, 9, 3, deriv=1, delta=0.5), "savgol_filter(x37, 9, 3, deriv=1, delta=0.5)")
    emit("SG_MIR", ss.savgol_filter(x37, 7, 2, mode="mirror"), "mode=mirror")
    emit("SG_NEA", ss.savgol_filter(x37, 7, 2, mode="nearest"), "mode=nearest")
    emit("SG_WRP", ss.savgol_filter(x37, 7, 2, mode="wrap"), "mode=wrap")
    emit("SG_CON", ss.savgol_filter(x37, 7, 2, mode="constant", cval=0.5), "mode=constant cval=0.5")


GROUPS = {"phase1": group_phase1, "phase1b": group_phase1b, "phase1c": group_phase1c,
          "phase1d": group_phase1d, "phase1e": group_phase1e}

HEADER = """/* GENERATED by tools/signal_oracle.py %s -- do not edit by hand.
 * scipy %s, numpy %s. Values print with repr() (round-trip exact). */
"""

if __name__ == "__main__":
    np.set_printoptions(precision=17)
    import scipy
    groups = sys.argv[1:] or list(GROUPS)
    print(HEADER % (" ".join(groups), scipy.__version__, np.__version__))
    for g in groups:
        GROUPS[g]()
