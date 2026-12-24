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


def group_phase2():
    import scipy.signal.windows as sw
    for nm, spec in [("HANN", "hann"), ("HAMMING", "hamming"), ("BLACKMAN", "blackman"),
                     ("BHARRIS", "blackmanharris"), ("NUTTALL", "nuttall"), ("FLATTOP", "flattop"),
                     ("BARTLETT", "bartlett"), ("TRIANG", "triang"), ("BARTHANN", "barthann"),
                     ("BOHMAN", "bohman"), ("PARZEN", "parzen"), ("COSINE", "cosine"),
                     ("LANCZOS", "lanczos"), ("BOXCAR", "boxcar")]:
        for M in (16, 17):
            emit(f"W_{nm}_{M}", ss.get_window(spec, M, fftbins=False), f"get_window('{spec}', {M}, fftbins=False)")
        emit(f"W_{nm}_P16", ss.get_window(spec, 16), f"get_window('{spec}', 16)  (periodic)")
    emit("W_KAISER", sw.kaiser(15, 8.6), "kaiser(15, 8.6)")
    emit("W_GAUSS", sw.gaussian(20, 3.5), "gaussian(20, 3.5)")
    emit("W_TUKEY", sw.tukey(25, 0.3), "tukey(25, 0.3)")
    emit("W_TUKEY_P", sw.tukey(25, 0.3, sym=False), "tukey(25, 0.3, sym=False)")
    emit("W_EXP", sw.exponential(15, tau=3.0), "exponential(15, tau=3)")
    emit("W_GHAM", sw.general_hamming(12, 0.6), "general_hamming(12, 0.6)")
    emit("W_GCOS", sw.general_cosine(12, [0.5, 0.3, 0.2]), "general_cosine(12, [0.5, 0.3, 0.2])")
    emit("W_CHEB_O", sw.chebwin(31, 60), "chebwin(31, 60)")
    emit("W_CHEB_E", sw.chebwin(30, 50), "chebwin(30, 50)")
    emit("W_TAYLOR", sw.taylor(32), "taylor(32)")
    emit("W_TAYLOR2", sw.taylor(33, nbar=5, sll=40), "taylor(33, nbar=5, sll=40)")
    t = np.linspace(0.0, 2.0, 41)
    emit_src("T41_SRC", t)
    for m in ("linear", "quadratic", "logarithmic", "hyperbolic"):
        emit("CH_" + m[:3].upper(), ss.chirp(t, 1.0, 2.0, 6.0, method=m), f"chirp(t41, 1, 2, 6, '{m}')")
    emit("CH_QNV", ss.chirp(t, 1.0, 2.0, 6.0, method="quadratic", vertex_zero=False), "quadratic, vertex_zero=False")
    emit("CH_PHI", ss.chirp(t, 1.0, 2.0, 6.0, phi=30.0), "linear, phi=30 degrees")
    tg = np.linspace(-0.002, 0.002, 21)
    emit_src("TG21_SRC", tg)
    yi, yq, ye = ss.gausspulse(tg, fc=1000, bw=0.5, retquad=True, retenv=True)
    emit("GP_I", yi, "gausspulse(tg21, 1000, 0.5)")
    emit("GP_Q", yq, "... quadrature")
    emit("GP_E", ye, "... envelope")
    emit("GP_BWR", ss.gausspulse(tg, fc=1000, bw=0.4, bwr=-3), "gausspulse(tg21, 1000, 0.4, bwr=-3)")
    n, beta = ss.kaiserord(60, 0.05)
    emit("KORD", np.array([n, beta]), "kaiserord(60, 0.05)")


def group_phase3():
    x = rng_signal(600, 11)
    emit_src("X600_SRC", x)
    def w(name, *a, **k):
        f, p = ss.welch(*a, **k)
        emit(name, np.concatenate([f, p]), "welch(" + ", ".join([repr(v) for v in k.items()]) + ")  {f, P}")
    w("WE_DEF", x)
    w("WE_FS", x, fs=100.0, nperseg=128)
    w("WE_HAM", x, window="hamming", nperseg=100, noverlap=25)
    w("WE_NFFT", x, nperseg=64, nfft=100)
    w("WE_LIN", x, nperseg=128, detrend="linear")
    w("WE_NODT", x, nperseg=128, detrend=False)
    w("WE_SPEC", x, nperseg=128, scaling="spectrum")
    w("WE_MED", x, nperseg=64, average="median")
    w("WE_TWO", x, nperseg=64, return_onesided=False)
    xc = x + 1j * rng_signal(600, 12)
    emit_src("XI600_SRC", rng_signal(600, 12))
    w("WE_CPLX", xc, nperseg=64)
    f, p = ss.periodogram(x[:101], fs=2.0)
    emit("PG_DEF", np.concatenate([f, p]), "periodogram(x[:101], fs=2)")
    f, p = ss.periodogram(x[:100], window="hann")
    emit("PG_HANN", np.concatenate([f, p]), "periodogram(x[:100], window='hann')")


def group_phase3b():
    k = np.arange(300, dtype=float)
    x = np.sin(0.21 * k) + 0.6 * np.sin(0.057 * k + 1.0) + 0.3 * np.cos(1.3 * k)
    x[100:104] = x[100] + 0.0       # a plateau
    emit_src("PX300_SRC", x)
    def fp(name, **kw):
        pk, _ = ss.find_peaks(x, **kw)
        emit(name, pk + 1.0, "find_peaks(px300, " + ", ".join(f"{a}={b!r}" for a, b in kw.items()) + ") + 1")
    fp("FP_PLAIN")
    fp("FP_H", height=0.5)
    fp("FP_HR", height=(0.2, 1.2))
    fp("FP_T", threshold=0.05)
    fp("FP_D", distance=12)
    fp("FP_P", prominence=0.8)
    fp("FP_PR", prominence=(0.3, 1.5))
    fp("FP_W", width=4)
    fp("FP_WR", width=(3, 10), rel_height=0.75)
    fp("FP_PS", plateau_size=2)
    fp("FP_PW", prominence=0.3, wlen=21)
    pk, _ = ss.find_peaks(x)
    pr, lb, rb = ss.peak_prominences(x, pk)
    emit("PP_P", pr, "peak_prominences(px300, peaks) prominences")
    emit("PP_L", lb + 1.0, "left bases + 1")
    emit("PP_R", rb + 1.0, "right bases + 1")
    pr2, _, _ = ss.peak_prominences(x, pk, wlen=15)
    emit("PP_W", pr2, "peak_prominences(..., wlen=15)")
    w, h, l, r = ss.peak_widths(x, pk)
    emit("PW_W", w, "peak_widths(px300, peaks) widths")
    emit("PW_H", h, "heights")
    emit("PW_L", l + 1.0, "left_ips + 1")
    emit("PW_R", r + 1.0, "right_ips + 1")
    w2, _, _, _ = ss.peak_widths(x, pk, rel_height=1.0)
    emit("PW_W1", w2, "peak_widths(..., rel_height=1)")


def group_phase5():
    W = np.array([0.0, 0.3, 0.9, 1.0, 1.7, 2.0, 3.1, 4.4, 9.0])
    emit_src("W9_SRC", W)
    rp = 10 * np.log10(2.0)
    rs = 20 * np.log10(2 + np.sqrt(2))
    def fz(name, zpk, call):
        _, h = ss.freqs_zpk(*zpk, worN=W)
        emit(name, h, call + " at W9")
    fz("D_BUTTER", ss.butter(4, 2.0, analog=True, output="zpk"), "butter(4, 2, analog)")
    fz("D_CHEB1", ss.cheby1(4, rp, 2.0, analog=True, output="zpk"), "cheby1(4, 10log10 2, 2, analog)")
    ws = 2.0 * np.cosh(np.arccosh(np.sqrt(10 ** (rs / 10) - 1)) / 4)
    fz("D_CHEB2", ss.cheby2(4, rs, ws, analog=True, output="zpk"), "cheby2(4, 20log10(2+sqrt2), ws(-3dB at 2))")
    fz("D_ELLIP", ss.ellip(5, rp, rs, 2.0, analog=True, output="zpk"), "ellip(5, rp, rs, 2, analog)")
    fz("D_BESSEL", ss.bessel(4, 2.0, analog=True, norm="mag", output="zpk"), "bessel(4, 2, norm=mag)")
    fz("D_BUTTER_HP", ss.butter(3, 2.0, "highpass", analog=True, output="zpk"), "butter(3, 2, highpass)")
    fz("D_CHEB1_BP", ss.cheby1(3, rp, [1.0, 3.0], "bandpass", analog=True, output="zpk"), "cheby1(3, rp, [1,3], bandpass)")
    fz("D_ELLIP_BS", ss.ellip(2, rp, rs, [1.0, 3.0], "bandstop", analog=True, output="zpk"), "ellip(2, rp, rs, [1,3], bandstop)")
    o, wn = ss.ellipord(1, 2, 1, 30, analog=True)
    fz("S_ELLIP_LP", ss.ellip(o, 1, 30, wn, analog=True, output="zpk"), "ellipord(1,2,1,30) ellip")
    o, wn = ss.cheb1ord(2, 1, 1, 30, analog=True)
    fz("S_CHEB1_HP", ss.cheby1(o, 1, wn, "highpass", analog=True, output="zpk"), "cheb1ord(2,1,1,30) highpass")
    o, wn = ss.cheb2ord([2, 3], [1, 4], 1, 30, analog=True)
    fz("S_CHEB2_BP", ss.cheby2(o, 30, wn, "bandpass", analog=True, output="zpk"), "cheb2ord([2,3],[1,4],1,30) bandpass")
    o, wn = ss.ellipord([2, 3], [1, 4], 1, 30, analog=True)
    fz("S_ELLIP_BP", ss.ellip(o, 1, 30, wn, "bandpass", analog=True, output="zpk"), "ellipord([2,3],[1,4]) bandpass")
    o, wn = ss.buttord(1, 2, 0.5, 40, analog=True)
    fz("S_BUTTER_LP", ss.butter(o, wn, analog=True, output="zpk"), "buttord(1,2,0.5,40) butter")
    b, a = ss.iirnotch(0.25, 10)
    emit("NOTCH_B", b, "iirnotch(0.25, 10) b"); emit("NOTCH_A", a, "a")
    b, a = ss.iirpeak(0.3, 5)
    emit("PEAK_B", b, "iirpeak(0.3, 5) b"); emit("PEAK_A", a, "a")
    b, a = ss.iircomb(0.4, 3)
    emit("COMB_B", b, "iircomb(0.4, 3) b"); emit("COMB_A", a, "a")
    b, a = ss.iircomb(0.4, 3, ftype="peak")
    emit("COMBP_B", b, "iircomb(0.4, 3, peak) b"); emit("COMBP_A", a, "a")
    sos = ss.butter(6, 0.3, output="sos")
    emit_src("SOS6_SRC", sos)
    x = formula_signal(200)
    emit_src("X200_SRC", x)
    emit("SOSFILT", ss.sosfilt(sos, x), "sosfilt(butter(6, .3, sos), x200)")
    emit("SOSFF", ss.sosfiltfilt(sos, x), "sosfiltfilt(butter(6, .3, sos), x200)")
    emit("SOSFF_EVEN", ss.sosfiltfilt(sos, x, padtype="even", padlen=11), "sosfiltfilt even, padlen 11")
    _, h = ss.sosfreqz(sos, worN=8)
    emit("SOSFREQZ", h, "sosfreqz(butter(6,.3,sos), 8)")
    b, a = ss.ellip(5, 0.5, 40, 0.25)
    emit_src("E5B_SRC", b); emit_src("E5A_SRC", a)
    emit("TF2SOS", ss.tf2sos(b, a), "tf2sos(ellip(5, .5, 40, .25))")
    y = formula_signal(300)
    emit("DEC_IIR", ss.decimate(y, 4), "decimate(x300, 4)")
    emit("DEC_IIR6", ss.decimate(y, 3, n=6), "decimate(x300, 3, n=6)")
    emit("DEC_FIR", ss.decimate(y, 4, ftype="fir"), "decimate(x300, 4, ftype=fir)")


def group_phase6():
    nyq = np.pi  # Mathilda's frequencies are radians per sample
    emit("FW_LP", ss.firwin(31, 1.0 / nyq), "firwin(31, 1/pi)")
    emit("FW_HP", ss.firwin(31, 1.0 / nyq, pass_zero=False), "firwin(31, 1/pi, highpass)")
    emit("FW_BP", ss.firwin(31, [1.0 / nyq, 2.0 / nyq], pass_zero=False), "firwin(31, [1,2]/pi, bandpass)")
    emit("FW_BS", ss.firwin(31, [1.0 / nyq, 2.0 / nyq]), "firwin(31, [1,2]/pi, bandstop)")
    emit("FW_KAI", ss.firwin(30, 0.7 / nyq, window=("kaiser", 6.0)), "firwin(30, .7/pi, kaiser 6)")
    emit("FW2", ss.firwin2(33, [0, 0.5, 0.8, 1.0], [1, 1, 0.3, 0]), "firwin2(33, [0,.5,.8,1], [1,1,.3,0])")
    emit("FW2_STEP", ss.firwin2(21, [0, 0.4, 0.4, 1.0], [1, 1, 0, 0], window=None), "firwin2 step, no window")
    emit("FLS", ss.firls(31, [0, 1.0, 1.4, 2.2, 2.6, np.pi], [1, 1, 0, 0, 0.5, 0.5], weight=[1, 5, 2], fs=2 * np.pi),
         "firls(31, 3 bands, weights)")
    emit("FLS_SLOPE", ss.firls(21, [0, 1.5, 2.0, np.pi], [0, 1, 0, 0], fs=2 * np.pi), "firls ramp")
    emit("RZ_BP", ss.remez(41, [0, 0.6, 1.0, 1.8, 2.2, np.pi], [0, 1, 0], fs=2 * np.pi), "remez(41, bandpass)")
    emit("RZ_W", ss.remez(32, [0, 1.0, 1.3, np.pi], [1, 0], weight=[1, 20], fs=2 * np.pi), "remez(32, weighted, even)")
    h = ss.remez(41, [0, 0.6, 1.0, np.pi], [1, 0], fs=2 * np.pi)
    emit_src("RZ41_SRC", h)
    emit("MP_HOM", ss.minimum_phase(h), "minimum_phase(remez41)")
    # the Hilbert method on an equiripple kernel is ill-conditioned (the bin
    # attaining min H becomes log 1e-10; scipy's own answer moves 3e-4 under a
    # 1-ulp perturbation of h), so it is checked on a windowed design
    h2 = ss.firwin(41, 0.3)
    emit_src("FW41_SRC", h2)
    emit("MP_HIL", ss.minimum_phase(h2, method="hilbert"), "minimum_phase(firwin(41, .3), hilbert)")


def pmtm_ref(x, nw, method="adapt"):
    """MATLAB pmtm, transcribed: unit-energy dpss tapers, Thomson's adaptive
    weights, one-sided density with fs = 1."""
    N = x.size
    K = int(np.floor(2 * nw)) - 1
    E, V = ss.windows.dpss(N, nw, K, return_ratios=True)
    nfft = N
    Sk = np.abs(np.fft.fft(E * x[None, :], nfft, axis=1)) ** 2
    if method == "unity":
        S = Sk.mean(axis=0)
    elif method == "eigen":
        S = (Sk * V[:, None]).sum(axis=0) / V.sum()
    else:
        sig2 = x @ x / N
        S = (Sk[0] + Sk[1]) / 2
        S1 = np.zeros(nfft)
        tol = .0005 * sig2 / nfft
        a = sig2 * (1 - V)
        while np.sum(np.abs(S - S1) / nfft) > tol:
            b = S[:, None] / (S[:, None] * V[None, :] + a[None, :])
            wk = b ** 2 * V[None, :]
            S1 = (wk * Sk.T).sum(axis=1) / wk.sum(axis=1)
            S1, S = S, S1
    nout = nfft // 2 + 1
    P = S[:nout].copy()
    P[1:nout - (1 if nfft % 2 == 0 else 0)] *= 2
    return P


def cceps_ref(x):
    """MATLAB cceps, transcribed."""
    n = x.size
    h = np.fft.fft(x, n)
    y = np.unwrap(np.angle(h))
    nh = (n + 1) // 2
    nd = int(np.round(y[nh] / np.pi))
    y = y - np.pi * nd * np.arange(n) / nh
    return np.real(np.fft.ifft(np.log(np.abs(h)) + 1j * y)), nd


def group_phase7():
    x = formula_signal(600)
    k = np.arange(600, dtype=float)
    y = np.cos(0.37 * k + 0.4) + 0.3 * np.sin(0.05 * k * k / 60.0)
    emit_src("X600_SRC", x)
    emit_src("Y600_SRC", y)
    f, P = ss.csd(x, y, nperseg=128)
    emit("CSD", P, "csd(x600, y600, nperseg=128)")
    f, P = ss.csd(x, y[:500], nperseg=100, window="hamming", scaling="spectrum", average="median")
    emit("CSD_MED", P, "csd(x600, y600[:500], 100, hamming, spectrum, median)")
    f, C = ss.coherence(x, y, nperseg=64)
    emit("COH", C, "coherence(x600, y600, nperseg=64)")
    r = np.random.default_rng(7)
    t = np.sort(r.uniform(0, 30, 80))
    yt = np.sin(1.3 * t) + 0.4 * np.cos(3.1 * t + 0.5) + 0.2
    w = np.linspace(0.2, 5, 25)
    emit_src("LS_T_SRC", t); emit_src("LS_Y_SRC", yt); emit_src("LS_W_SRC", w)
    emit("LS_P", ss.lombscargle(t, yt, w), "lombscargle(t, y, w)")
    emit("LS_N", ss.lombscargle(t, yt, w, normalize=True), "lombscargle normalize")
    emit("LS_FM", ss.lombscargle(t, yt, w, floating_mean=True, normalize=True), "floating_mean, normalize")
    wts = np.linspace(0.5, 2, 80)
    emit_src("LS_WT_SRC", wts)
    emit("LS_WT", ss.lombscargle(t, yt, w, weights=wts), "weights")
    emit("LS_A", ss.lombscargle(t, yt, w, normalize="amplitude"), "amplitude")
    tap, rat = ss.windows.dpss(64, 3.5, 4, return_ratios=True)
    emit("DPSS4", tap, "dpss(64, 3.5, 4) rows")
    emit("DPSS_R", rat, "ratios")
    emit("DPSS_W", ss.windows.dpss(50, 2.5), "dpss(50, 2.5) norm approximate")
    emit("DPSS_WP", ss.windows.dpss(50, 2.5, sym=False), "dpss(50, 2.5, sym=False)")
    xs = x[:256]
    emit("MT_ADAPT", pmtm_ref(xs, 4), "pmtm(x256, 4) adaptive")
    emit("MT_EIGEN", pmtm_ref(xs, 3, "eigen"), "pmtm(x256, 3, eigen)")
    emit("MT_UNITY", pmtm_ref(xs, 3, "unity"), "pmtm(x256, 3, unity)")
    xc = np.array([1.0, 0.6, -0.3, 0.2, 0.05, -0.1, 0.4, 0.3, -0.2, 0.1, 0.0, 0.05])
    emit_src("CC_SRC", xc)
    xh, nd = cceps_ref(xc)
    emit("CCEPS", xh, f"cceps(xc), nd = {nd}")
    print(f"#define CCEPS_ND {nd}")
    xd = np.concatenate([[0, 0, 0], xc])
    xh2, nd2 = cceps_ref(xd)
    emit("CCEPS_D", xh2, f"cceps(delayed xc), nd = {nd2}")
    print(f"#define CCEPS_D_ND {nd2}")


def levinson_ref(r, p):
    a = np.zeros(p + 1); a[0] = 1.0; e = r[0]; k = np.zeros(p)
    for m in range(1, p + 1):
        acc = r[m] + sum(a[j] * r[m - j] for j in range(1, m))
        km = -acc / e
        a[1:m] = a[1:m] + km * a[m - 1:0:-1]
        a[m] = km
        e *= 1 - km * km
        k[m - 1] = km
    return a, e, k


def arburg_ref(x, p):
    N = x.size; ef = x.copy(); eb = x.copy(); a = np.array([1.0]); E = x @ x / N
    for m in range(p):
        efp = ef[1:]; ebp = eb[:-1]
        km = -2 * (ebp @ efp) / (efp @ efp + ebp @ ebp)
        ef = efp + km * ebp; eb = ebp + km * efp
        a = np.concatenate([a, [0.0]]) + km * np.concatenate([[0.0], a[::-1]])
        E *= 1 - km * km
    return a, E


def arcov_ref(x, p):
    N = x.size
    X = np.array([[x[p + i - j] for j in range(p + 1)] for i in range(N - p)]) / np.sqrt(N - p)
    a = np.concatenate([[1.0], -np.linalg.lstsq(X[:, 1:], X[:, 0], rcond=None)[0]])
    return a, abs(X[:, 0] @ (X @ a))


def prony_ref(h, M, N):
    K = h.size - 1
    H = np.array([[h[i - j] if i >= j else 0.0 for j in range(K + 1)] for i in range(K + 1)])
    H1 = H[:M + 1, :N + 1]; h1 = H[M + 1:, 0]; H2 = H[M + 1:, 1:N + 1]
    a = np.concatenate([[1.0], -np.linalg.lstsq(H2, h1, rcond=None)[0]])
    return a @ H1.T, a


def stmcb_ref(h, q, p, niter=5):
    b, a = prony_ref(h, q, p)
    N = h.size; imp = np.zeros(N); imp[0] = 1
    for _ in range(niter):
        u = ss.lfilter([1.0], a, h); v = ss.lfilter([1.0], a, imp)
        C1 = np.array([[u[i - j] if i - j >= 0 else 0 for j in range(p + 1)] for i in range(N)])
        C2 = np.array([[v[i - j] if i - j >= 0 else 0 for j in range(q + 1)] for i in range(N)])
        T = np.hstack([-C1, C2])
        c = np.linalg.lstsq(T[:, 1:], -T[:, 0], rcond=None)[0]
        a = np.concatenate([[1.0], c[:p]]); b = c[p:]
    return b, a


def invfreqz_ref(h, w, nb, na):
    OM = np.exp(-1j * np.outer(np.arange(max(nb, na) + 1), w))
    Dva = OM[1:na + 1, :].T * h[:, None]
    Dvb = -OM[:nb + 1, :].T
    D = np.hstack([Dva, Dvb])
    R = np.real(D.conj().T @ D); Vd = np.real(D.conj().T @ (-h))
    th = np.linalg.solve(R, Vd)
    return th[na:], np.concatenate([[1.0], th[:na]])


def invfreqs_ref(h, w, nb, na):
    s = 1j * w
    OM = np.array([s ** k for k in range(max(nb, na) + 1)]).T
    Dva = OM[:, na - 1::-1] * h[:, None] if na > 0 else np.zeros((w.size, 0))
    Dvb = -OM[:, nb::-1]
    D = np.hstack([Dva, Dvb])
    R = np.real(D.conj().T @ D); Vd = np.real(D.conj().T @ (-h * OM[:, na]))
    th = np.linalg.solve(R, Vd)
    return th[na:], np.concatenate([[1.0], th[:na]])


def group_phase8():
    r, p, k = ss.residue([1.0, 3.0, 2.0, 5.0], [1.0, 6.0, 11.0, 6.0])
    emit("RES_R", r, "residue([1,3,2,5],[1,6,11,6]) r"); emit("RES_P", p, "p"); emit("RES_K", k, "k")
    r, p, k = ss.residue([2.0, 1.0], [1.0, 4.0, 5.0, 2.0])     # (s+1)^2 (s+2): repeated
    emit("RESR_R", r, "residue([2,1],[1,4,5,2]) r (repeated)"); emit("RESR_P", p, "p")
    r, p, k = ss.residue([1.0, 0.0, 2.0], [1.0, 0.5, 1.0])     # complex
    emit("RESC_R", r, "residue([1,0,2],[1,.5,1]) r"); emit("RESC_P", p, "p"); emit("RESC_K", k, "k")
    r, p, k = ss.residuez([1.0, 0.5, 0.25], [1.0, -0.9, 0.2])
    emit("RESZ_R", r, "residuez([1,.5,.25],[1,-.9,.2]) r"); emit("RESZ_P", p, "p"); emit("RESZ_K", k, "k")
    x = formula_signal(400)
    emit_src("X400_SRC", x)
    rr = np.array([np.sum(x[:x.size - l] * x[l:]) / x.size for l in range(9)])
    emit_src("RR_SRC", rr)
    a, e, kk = levinson_ref(rr, 8)
    emit("LEV_A", a, "levinson(r, 8) a"); emit("LEV_E", [e], "e"); emit("LEV_K", kk, "k")
    a, e, _ = levinson_ref(rr, 6)
    emit("LPC_A", a, "lpc(x400, 6)"); emit("LPC_E", [e], "e")
    a, e = arburg_ref(x, 6)
    emit("BURG_A", a, "arburg(x400, 6)"); emit("BURG_E", [e], "e")
    a, e = arcov_ref(x, 6)
    emit("COV_A", a, "arcov(x400, 6)"); emit("COV_E", [e], "e")
    b0, a0 = [0.2, 0.3, 0.1], [1.0, -0.8, 0.5, -0.1]
    imp = np.zeros(40); imp[0] = 1
    hh = ss.lfilter(b0, a0, imp) + 1e-3 * np.sin(np.arange(40))
    emit_src("HH_SRC", hh)
    b, a = prony_ref(hh, 2, 3)
    emit("PR_B", b, "prony(hh, 2, 3) b"); emit("PR_A", a, "a")
    b, a = stmcb_ref(hh, 2, 3)
    emit("ST_B", b, "stmcb(hh, 2, 3) b"); emit("ST_A", a, "a")
    w = np.linspace(0, np.pi, 64)
    _, H = ss.freqz(b0, a0, worN=w)
    H = H * (1 + 0.01 * np.cos(3 * w))
    emit_src("FW_SRC", w)
    emit_src("FHR_SRC", H.real); emit_src("FHI_SRC", H.imag)
    b, a = invfreqz_ref(H, w, 2, 3)
    emit("IFZ_B", b, "invfreqz(H, w, 2, 3) b"); emit("IFZ_A", a, "a")
    ws = np.linspace(0.01, 4, 50)
    _, Hs = ss.freqs([1.0, 0.7], [1.0, 3.0, 2.5, 1.0], worN=ws)   # no common factor
    emit_src("SW_SRC", ws)
    emit_src("SHR_SRC", Hs.real); emit_src("SHI_SRC", Hs.imag)
    b, a = invfreqs_ref(Hs, ws, 1, 3)
    emit("IFS_B", b, "invfreqs(Hs, ws, 1, 3) b"); emit("IFS_A", a, "a")


def group_phase9():
    x = formula_signal(60)
    emit_src("X60_SRC", x)
    emit("CS1", ss.cspline1d(x), "cspline1d(x60)")
    emit("CS1S", ss.cspline1d(x, 0.5), "cspline1d(x60, lamb=0.5)")
    emit("QS1", ss.qspline1d(x), "qspline1d(x60)")
    c = ss.cspline1d(x)
    xn = np.array([-3.2, -0.5, 0.0, 0.3, 7.7, 29.5, 58.9, 59.0, 61.4, 64.0])
    emit_src("XN_SRC", xn)
    emit("CS1E", ss.cspline1d_eval(c, xn), "cspline1d_eval(cspline1d(x60), xn)")
    q = ss.qspline1d(x)
    emit("QS1E", ss.qspline1d_eval(q, xn), "qspline1d_eval(qspline1d(x60), xn)")
    emit("CS1ED", ss.cspline1d_eval(c, xn, dx=0.5, x0=1.0), "cspline1d_eval(..., dx=.5, x0=1)")
    k = np.arange(24, dtype=float)
    img = np.sin(0.3 * k)[:, None] + np.cos(0.2 * k)[None, :] + 0.1 * np.outer(k, k) / 24
    emit_src("IMG_SRC", img)
    emit("CS2", ss.cspline2d(img), "cspline2d(img)")
    emit("CS2L", ss.cspline2d(img, 2.0), "cspline2d(img, 2)")
    emit("QS2", ss.qspline2d(img), "qspline2d(img)")
    emit("SPF", ss.spline_filter(img, 3.0), "spline_filter(img, 3)")
    x2 = formula_signal(200)
    emit_src("X200_SRC", x2)
    emit("SYM1", ss.symiirorder1(x2, 0.6, 0.4), "symiirorder1(x200, .6, .4)")
    emit("SYM2", ss.symiirorder2(x2, 0.7, 0.9), "symiirorder2(x200, .7, .9)")
    xs = np.linspace(-3, 3, 13)
    emit("GS", ss.gauss_spline(xs, 3), "gauss_spline(linspace(-3,3,13), 3)")


GROUPS = {"phase1": group_phase1, "phase1b": group_phase1b, "phase1c": group_phase1c,
          "phase1d": group_phase1d, "phase1e": group_phase1e, "phase2": group_phase2,
          "phase3": group_phase3, "phase3b": group_phase3b, "phase5": group_phase5, "phase6": group_phase6, "phase7": group_phase7, "phase8": group_phase8, "phase9": group_phase9}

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
