#!/usr/bin/env python3
"""Experiment 279 -- signal processing (scipy.signal column).

Same cases, sizes and labels as ``signal_processing.m``: every signal-processing
head that has a scipy.signal (or numpy/scipy composite) twin.  The filters are
butter(6, 0.2) and butter(8, 0.2, output='sos'), as in the .m file.  Every input
is precomputed outside the timed function (frequency grids, peak lists, the
2 pi-scaled argument of a scipy wave, the Nyquist-normalised Wn of a
frequency in rad/sample); every case is the minimum of 7 runs after a warm-up.

A head with no scipy function is timed against the composite a scipy user would
write, and its label says so (dpss+rfft, numpy fft, numpy dot, solve_toeplitz,
firwin+convolve, np.interp, slicing, uniform_filter1d).  The conventions each
mapping needs are commented at the case.  "scale-space peaks vs
find_peaks_cwt" (scale-space FindPeaks against the wavelet peak finder) emits no CHECK:
the two algorithms find different peak sets.  Not timed, for want of a fair
twin: Burg linear prediction, PronyFit, FrequencyResponseFit,
ToContinuousTimeModel; see the .m header.
"""

import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import math

import numpy as np
import scipy.signal as ss
import scipy.linalg as sl
from numpy.lib.stride_tricks import sliding_window_view
from scipy.ndimage import uniform_filter1d
from scipy.signal import windows as W

from harness import bench, check, require

require(["scipy.signal:lfilter", "scipy.signal:sosfilt", "scipy.signal:filtfilt",
         "scipy.signal:sosfiltfilt", "scipy.signal:fftconvolve", "scipy.signal:resample_poly",
         "scipy.signal:decimate", "scipy.signal:welch", "scipy.signal:find_peaks",
         "scipy.signal:medfilt", "scipy.signal:savgol_filter", "scipy.signal:hilbert",
         "scipy.signal:remez", "scipy.signal:lombscargle", "scipy.signal.windows:dpss",
         "scipy.signal.windows:general_hamming", "scipy.signal.windows:kaiser",
         "scipy.signal.windows:hamming", "scipy.signal.windows:hann",
         "scipy.signal.windows:chebwin", "scipy.signal:kaiserord", "scipy.signal:square",
         "scipy.signal:sawtooth", "scipy.signal:chirp", "scipy.signal:gausspulse",
         "scipy.signal:gauss_spline", "scipy.signal:upfirdn", "scipy.signal:resample",
         "numpy:interp", "scipy.signal:detrend", "scipy.signal:wiener", "scipy.signal:czt",
         "numpy:unwrap", "scipy.signal:deconvolve", "scipy.signal:periodogram",
         "scipy.signal:ShortTimeFFT", "scipy.signal:csd", "scipy.signal:coherence",
         "scipy.signal:peak_prominences", "scipy.signal:peak_widths",
         "scipy.signal:find_peaks_cwt", "scipy.signal:butter", "scipy.signal:cheby1",
         "scipy.signal:cheby2", "scipy.signal:ellip", "scipy.signal:bessel",
         "scipy.signal:iirnotch", "scipy.signal:iirpeak", "scipy.signal:iircomb",
         "scipy.signal:tf2zpk", "scipy.signal:tf2ss", "scipy.signal:residuez",
         "scipy.signal:freqz", "scipy.signal:freqz_sos", "scipy.signal:group_delay",
         "scipy.signal:dlsim", "scipy.signal:firwin", "scipy.signal:convolve",
         "scipy.signal:firls", "scipy.signal:firwin2", "scipy.signal:minimum_phase",
         "scipy.linalg:solve_toeplitz", "scipy.signal:cspline1d", "scipy.signal:qspline1d",
         "scipy.signal:cspline2d", "scipy.signal:qspline2d", "scipy.signal:cspline1d_eval",
         "scipy.signal:spline_filter", "scipy.signal:symiirorder1",
         "scipy.signal:symiirorder2", "scipy.signal:savgol_coeffs", "scipy.signal:medfilt2d",
         "scipy.ndimage:uniform_filter1d", "numpy:roots", "scipy.signal:tf2sos",
         "scipy.signal:sos2tf", "scipy.signal:cont2discrete", "scipy.signal:residue",
         "scipy.signal:invresz"])

b6 = np.array([0.0003405376527201276, 0.0020432259163207654, 0.005108064790801914, 0.006810753054402552, 0.005108064790801914, 0.0020432259163207654, 0.0003405376527201276])
a6 = np.array([1.0, -3.5794347983311923, 5.658667165933626, -4.96541522877857, 2.529494905841447, -0.7052741145099006, 0.08375647961867896])
sos8 = np.array([2.3959644103776166e-05, 4.791928820755233e-05, 2.3959644103776166e-05, 1.0, -1.0263514742610553, 0.26864019099379005, 1.0, 2.0, 1.0, 1.0, -1.0868584613628944, 0.343430940165366, 1.0, 2.0, 1.0, 1.0, -1.2197253651240232, 0.5076634651740437, 1.0, 2.0, 1.0, 1.0, -1.4515795942478362, 0.794251053241888]).reshape(-1, 6)
r = np.arange(10**6, dtype=float)
x = np.sin(0.37 * r) + 0.5 * np.cos(0.0123 * (r * r))   # Mathilda squares first
k = np.arange(1, 1002, dtype=float)
h = np.sin(0.01 * k) / k


def r6(v):
    return int(math.floor(float(v) * 1e6 + 0.5))


bench("lfilter order 6 (10^6)", lambda: ss.lfilter(b6, a6, x), 7)
check("lfilter order 6 (10^6)", r6(ss.lfilter(b6, a6, x)[499999]))

bench("sosfilt order 8 (10^6)", lambda: ss.sosfilt(sos8, x), 7)
check("sosfilt order 8 (10^6)", r6(ss.sosfilt(sos8, x)[499999]))

bench("filtfilt order 6 (10^6)", lambda: ss.filtfilt(b6, a6, x), 7)
check("filtfilt order 6 (10^6)", r6(ss.filtfilt(b6, a6, x)[499999]))

bench("sosfiltfilt order 8 (10^6)", lambda: ss.sosfiltfilt(sos8, x), 7)
check("sosfiltfilt order 8 (10^6)", r6(ss.sosfiltfilt(sos8, x)[499999]))

# ListConvolve[h, x] is the VALID region of the convolution.
bench("fftconvolve 10^6 x 1001", lambda: ss.fftconvolve(x, h, mode="valid"), 7)
check("fftconvolve 10^6 x 1001", r6(ss.fftconvolve(x, h, mode="valid")[999]))

bench("resample_poly 3/2 (10^6)", lambda: ss.resample_poly(x, 3, 2), 7)
check("resample_poly 3/2 (10^6)", r6(ss.resample_poly(x, 3, 2)[300000]))

bench("decimate 4 (10^6)", lambda: ss.decimate(x, 4), 7)
check("decimate 4 (10^6)", r6(ss.decimate(x, 4)[100000]))

bench("welch 1024 (10^6)", lambda: ss.welch(x, nperseg=1024), 7)
check("welch 1024 (10^6)", r6(ss.welch(x, nperseg=1024)[1][60]))


def spectrogram():
    # SpectrogramArray[x, 256, 128]: unwindowed frames every 128, full FFT, the
    # last frames padded with the final sample
    n = x.size
    m = -(-n // 128)
    pad = np.concatenate([x, np.full((m - 1) * 128 + 256 - n, x[-1])])
    return np.fft.fft(sliding_window_view(pad, 256)[::128][:m], axis=1)


bench("spectrogram 256/128 (10^6)", spectrogram, 7)
check("spectrogram 256/128 (10^6)", r6(spectrogram()[0, 0].real))

bench("find_peaks (10^6)", lambda: ss.find_peaks(x), 7)
check("find_peaks (10^6)", len(ss.find_peaks(x)[0]))

bench("find_peaks prominence (10^6)", lambda: ss.find_peaks(x, prominence=0.5), 7)
check("find_peaks prominence (10^6)", len(ss.find_peaks(x, prominence=0.5)[0]))

bench("medfilt 11 (10^6)", lambda: ss.medfilt(x, 11), 7)
check("medfilt 11 (10^6)", r6(ss.medfilt(x, 11)[400000]))

bench("savgol 11/3 (10^6)", lambda: ss.savgol_filter(x, 11, 3), 7)
check("savgol 11/3 (10^6)", r6(ss.savgol_filter(x, 11, 3)[400000]))

bench("hilbert (10^6)", lambda: ss.hilbert(x), 7)
check("hilbert (10^6)", r6(ss.hilbert(x)[400000].imag))

bench("remez 101 taps", lambda: ss.remez(101, [0, 0.4, 0.6, np.pi], [1, 0], fs=2 * np.pi), 7)
check("remez 101 taps", r6(ss.remez(101, [0, 0.4, 0.6, np.pi], [1, 0], fs=2 * np.pi)[50]))

t = np.sort(np.mod(37.0 * np.arange(1, 10**4 + 1), 10007.0)) / 10.0
y = np.sin(1.3 * t) + 0.4 * np.cos(3.1 * t)
w = np.arange(1, 1001, dtype=float) / 200
bench("lombscargle 10^4 x 1000", lambda: ss.lombscargle(t, y, w), 7)
check("lombscargle 10^4 x 1000", r6(ss.lombscargle(t, y, w)[259]))

bench("dpss 4096 x 8", lambda: ss.windows.dpss(4096, 4, 8), 7)
check("dpss 4096 x 8", r6(abs(ss.windows.dpss(4096, 4, 8)[0, 2047])))


# ==== the full head inventory, beyond the first 17 kernels ====

# ---- shared inputs of the new cases, all precomputed ----
xs = x[:10**5]
x4 = x[:10**4]
N6 = 10**6
u = r / (N6 - 1) - 0.5
tc = r / N6
sw = r / (16 * np.pi)                     # period 16 pi samples: no sample lands on a jump
sq_arg = 2 * np.pi * sw                  # scipy's waves have period 2 pi
tri_arg = 2 * np.pi * (sw + 0.25)        # TriangleWave starts at 0, rising


def r9(v):
    return int(math.floor(float(v) * 1e9 + 0.5))


# ---- windows, waves, pulses ----
# HammingWindow is the 25/46 Hamming on [-1/2, 1/2]
bench("hamming window eval (10^6)", lambda: W.general_hamming(N6, 25 / 46), 7)
check("hamming window eval (10^6)", r6(W.general_hamming(N6, 25 / 46)[250000]))

bench("kaiser window eval 8.6 (10^6)", lambda: W.kaiser(N6, 8.6), 7)
check("kaiser window eval 8.6 (10^6)", r6(W.kaiser(N6, 8.6)[250000]))

bench("windows.hamming (10^6)", lambda: W.hamming(N6), 7)
check("windows.hamming (10^6)", r6(W.hamming(N6)[250000]))

bench("windows.hann (10^6)", lambda: W.hann(N6), 7)
check("windows.hann (10^6)", r6(W.hann(N6)[250000]))

bench("windows.kaiser 8.6 (10^6)", lambda: W.kaiser(N6, 8.6), 7)
check("windows.kaiser 8.6 (10^6)", r6(W.kaiser(N6, 8.6)[250000]))

bench("windows.chebwin 100 dB (10^5)", lambda: W.chebwin(10**5, 100), 7)
check("windows.chebwin 100 dB (10^5)", r6(W.chebwin(10**5, 100)[25000]))

bench("kaiserord", lambda: ss.kaiserord(65, 0.05), 7)
check("kaiserord", r6(sum(ss.kaiserord(65, 0.05))))

bench("square (10^6)", lambda: ss.square(sq_arg), 7)
check("square (10^6)", int(ss.square(sq_arg).sum()))

bench("sawtooth (10^6)", lambda: ss.sawtooth(sq_arg), 7)
check("sawtooth (10^6)", r6(ss.sawtooth(sq_arg)[400000]))

bench("sawtooth width 0.5 (10^6)", lambda: ss.sawtooth(tri_arg, 0.5), 7)
check("sawtooth width 0.5 (10^6)", r6(ss.sawtooth(tri_arg, 0.5)[400000]))

bench("chirp linear (10^6)", lambda: ss.chirp(tc, 0, 1., 100), 7)
check("chirp linear (10^6)", r6(ss.chirp(tc, 0, 1., 100)[500000]))

bench("gausspulse (10^6)", lambda: ss.gausspulse(u, 5., 0.5), 7)
check("gausspulse (10^6)", r6(ss.gausspulse(u, 5., 0.5)[500100]))

bench("gauss_spline 3 (10^6)", lambda: ss.gauss_spline(u, 3), 7)
check("gauss_spline 3 (10^6)", r6(ss.gauss_spline(u, 3)[500100]))


# ---- correlation (numpy dot loop over lags) ----
def acov(v, L):
    d = v - v.mean()
    n = d.size
    return np.array([d[k:] @ d[:n - k] for k in range(L + 1)]) / n


def acorr(v, L):
    c = acov(v, L)
    return c / c[0]


def rawacorr(v, L):
    n = v.size
    return np.array([v[k:] @ v[:n - k] for k in range(L + 1)]) / n


bench("autocovariance 100 lags (10^6, numpy dot)", lambda: acov(x, 100), 7)
check("autocovariance 100 lags (10^6, numpy dot)", r6(acov(x, 100)[50]))

bench("autocorrelation 100 lags (10^6, numpy dot)", lambda: acorr(x, 100), 7)
check("autocorrelation 100 lags (10^6, numpy dot)", r6(acorr(x, 100)[50]))

bench("raw autocorrelation 100 lags (10^6, numpy dot)", lambda: rawacorr(x, 100), 7)
check("raw autocorrelation 100 lags (10^6, numpy dot)", r6(rawacorr(x, 100)[50]))

# ---- resampling, detrending, filtering ----
h31 = x[:31].copy()
bench("upfirdn 31 taps 3/2 (10^6)", lambda: ss.upfirdn(h31, x, 3, 2), 7)
check("upfirdn 31 taps 3/2 (10^6)", r6(ss.upfirdn(h31, x, 3, 2)[600000]))

bench("resample fourier 10^6 -> 1.5 10^6", lambda: ss.resample(x, 1500000), 7)
check("resample fourier 10^6 -> 1.5 10^6", r6(ss.resample(x, 1500000)[600000]))

xq = np.linspace(0, N6 - 1, 1500000)      # ArrayResample's corner-aligned grid
bench("linear resample 10^6 -> 1.5 10^6 (np.interp)", lambda: np.interp(xq, r, x), 7)
check("linear resample 10^6 -> 1.5 10^6 (np.interp)", r6(np.interp(xq, r, x)[600000]))

bench("detrend linear (10^6)", lambda: ss.detrend(x), 7)
check("detrend linear (10^6)", r6(ss.detrend(x)[500000]))

# noise power given: scipy's default averages zero-padded edge variances,
# WienerFilter replicated ones
bench("wiener 5 (10^6)", lambda: ss.wiener(x, 5, 0.1), 7)
check("wiener 5 (10^6)", r6(ss.wiener(x, 5, 0.1)[500000]))

bench("czt (10^5)", lambda: ss.czt(xs), 7)
check("czt (10^5)", r6(ss.czt(xs)[1000].real))

ph = 10 * x
bench("unwrap (10^6)", lambda: np.unwrap(ph), 7)
check("unwrap (10^6)", r6(np.unwrap(ph)[500000]))

bdec = x[:10**4].copy()
bench("deconvolve 10^4 / 7", lambda: ss.deconvolve(bdec, a6), 7)
check("deconvolve 10^4 / 7", r6(ss.deconvolve(bdec, a6)[0][5000]))


# ---- spectra ----
def periodogram2():
    return ss.periodogram(x, detrend=False, return_onesided=False)


bench("periodogram two-sided (10^6)", periodogram2, 7)
check("periodogram two-sided (10^6)", r6(periodogram2()[1][1000]))


def pceps(v):
    return np.abs(np.fft.ifft(np.log(np.abs(np.fft.fft(v)) ** 2))) ** 2


bench("power cepstrum (10^6, numpy fft)", lambda: pceps(x), 7)
check("power cepstrum (10^6, numpy fft)", r9(pceps(x)[100]))

# ShortTimeFourier: boxcar frames x[128 (k-1) : 128 (k-1) + 256]; ShortTimeFFT's
# slice p covers [128 p - 128, 128 p + 128), so slice p is row p
SFT = ss.ShortTimeFFT(np.ones(256), 128, 1.0, fft_mode="twosided")
bench("stft 256/128 (10^6)", lambda: SFT.stft(x), 7)
check("stft 256/128 (10^6)", r6(abs(SFT.stft(x)[5, 3])))

Sx = SFT.stft(x)
bench("istft 256/128 (10^6)", lambda: SFT.istft(Sx, k1=N6), 7)
check("istft 256/128 (10^6)", r6(SFT.istft(Sx, k1=N6)[500000].real))

y2 = np.cos(0.21 * r) + x
bench("csd 1024 (10^6)", lambda: ss.csd(x, y2, nperseg=1024), 7)
check("csd 1024 (10^6)", r6(ss.csd(x, y2, nperseg=1024)[1][60].real))

bench("coherence 1024 (10^6)", lambda: ss.coherence(x, y2, nperseg=1024), 7)
check("coherence 1024 (10^6)", r6(ss.coherence(x, y2, nperseg=1024)[1][34]))

bench("dpss 10^5 x 7", lambda: W.dpss(10**5, 4, 7), 7)
check("dpss 10^5 x 7", r9(abs(W.dpss(10**5, 4, 7)[0, 49999])))


def multitaper(v):
    # pmtm with unity weights: mean of the tapered periodograms, one-sided
    tp = W.dpss(v.size, 4, 7)
    p = (np.abs(np.fft.rfft(tp * v, axis=1)) ** 2).mean(0)
    p[1:-1] *= 2                  # even length: DC and Nyquist are not doubled
    return np.fft.rfftfreq(v.size), p


bench("multitaper 10^4 (dpss+rfft)", lambda: multitaper(x4), 7)
check("multitaper 10^4 (dpss+rfft)", r6(multitaper(x4)[1][1000]))


def cceps(v):
    # MATLAB cceps: unwrapped phase with the linear phase of nd samples removed
    X = np.fft.fft(v)
    n = v.size
    ah = np.unwrap(np.angle(X))
    nh = (n + 1) // 2
    nd = int(np.round(ah[nh] / np.pi))
    ah = ah - np.pi * nd * np.arange(n) / nh
    return np.real(np.fft.ifft(np.log(np.abs(X)) + 1j * ah)), nd


def icceps(xhat, nd):
    n = xhat.size
    H = np.fft.fft(xhat)
    nh = (n + 1) // 2
    return np.real(np.fft.ifft(np.exp(H.real + 1j * (H.imag + np.pi * nd * np.arange(n) / nh))))


bench("complex cepstrum (10^6, numpy fft+unwrap)", lambda: cceps(x), 7)
check("complex cepstrum (10^6, numpy fft+unwrap)", r6(cceps(x)[0][1000]))

cc = cceps(x)
bench("inverse complex cepstrum (10^6, numpy fft)", lambda: icceps(*cc), 7)
check("inverse complex cepstrum (10^6, numpy fft)", r6(icceps(*cc)[500000]))

# ---- peaks ----
pk = ss.find_peaks(x)[0]
bench("peak_prominences (10^6)", lambda: ss.peak_prominences(x, pk), 7)
check("peak_prominences (10^6)", r6(ss.peak_prominences(x, pk)[0][99999]))

bench("peak_widths (10^6)", lambda: ss.peak_widths(x, pk), 7)
check("peak_widths (10^6)", r6(ss.peak_widths(x, pk)[0][99999]))

bench("find_peaks distance 10 (10^6)", lambda: ss.find_peaks(x, distance=10), 7)
check("find_peaks distance 10 (10^6)", len(ss.find_peaks(x, distance=10)[0]))

bench("find_peaks width 2 (10^6)", lambda: ss.find_peaks(x, width=2), 7)
check("find_peaks width 2 (10^6)", len(ss.find_peaks(x, width=2)[0]))

bench("scale-space peaks vs find_peaks_cwt (10^5)", lambda: ss.find_peaks_cwt(xs, [1, 2]), 7)

# ---- IIR design to second-order sections, in Mathilda's conventions: wc = 0.3
# rad/sample is the -3 dB point, the ripples 10 log10(2) and 20 log10(2 + sqrt 2)
# dB, Bessel norm='mag'.  For Chebyshev II scipy's Wn is the stopband edge, which
# sits at cosh(acosh(1/eps)/n) times the -3 dB frequency of the analog design.
Wn = 0.3 / np.pi
RP = 10 * np.log10(2)
RS = 20 * np.log10(2 + np.sqrt(2))
_eps = 1 / np.sqrt(10 ** (RS / 10) - 1)
Wn2 = 2 / np.pi * np.arctan(np.cosh(np.arccosh(1 / _eps) / 8) * np.tan(0.15))


def sos_total(s):
    return r6(s.sum())


bench("butter 8 -> sos", lambda: ss.butter(8, Wn, output="sos"), 7)
check("butter 8 -> sos", sos_total(ss.butter(8, Wn, output="sos")))

bench("cheby1 8 -> sos", lambda: ss.cheby1(8, RP, Wn, output="sos"), 7)
check("cheby1 8 -> sos", sos_total(ss.cheby1(8, RP, Wn, output="sos")))

bench("cheby2 8 -> sos", lambda: ss.cheby2(8, RS, Wn2, output="sos"), 7)
check("cheby2 8 -> sos", sos_total(ss.cheby2(8, RS, Wn2, output="sos")))

bench("ellip 8 -> sos", lambda: ss.ellip(8, RP, RS, Wn, output="sos"), 7)
check("ellip 8 -> sos", sos_total(ss.ellip(8, RP, RS, Wn, output="sos")))

bench("bessel 8 -> sos", lambda: ss.bessel(8, Wn, norm="mag", output="sos"), 7)
check("bessel 8 -> sos", sos_total(ss.bessel(8, Wn, norm="mag", output="sos")))


def h_at_2(ba):
    b, a = ba                    # powers of z^-1, equal lengths: H(2) = b(2)/a(2)
    return np.polyval(b, 2.0) / np.polyval(a, 2.0)


bench("iirnotch", lambda: ss.iirnotch(Wn, 30), 7)
check("iirnotch", r6(h_at_2(ss.iirnotch(Wn, 30))))

bench("iirpeak", lambda: ss.iirpeak(Wn, 30), 7)
check("iirpeak", r6(h_at_2(ss.iirpeak(Wn, 30))))

bench("iircomb 20", lambda: ss.iircomb(0.1, 30), 7)
check("iircomb 20", r6(h_at_2(ss.iircomb(0.1, 30))))

# ---- LTI models: butter(6, 0.2) ----
bench("tf2zpk order 6", lambda: ss.tf2zpk(b6, a6), 7)
check("tf2zpk order 6", r6(np.abs(ss.tf2zpk(b6, a6)[1]).max()))

bench("tf2ss order 6", lambda: ss.tf2ss(b6, a6), 7)
check("tf2ss order 6", r6(np.trace(ss.tf2ss(b6, a6)[0])))

bench("residuez order 6", lambda: ss.residuez(b6, a6), 7)
check("residuez order 6", r6(np.abs(ss.residuez(b6, a6)[0]).sum()))

w5 = np.arange(10**5, dtype=float) * np.pi / 10**5
w4 = 0.9 * np.arange(1, 10**4 + 1, dtype=float) * np.pi / 10**4
bench("freqz order 6 (10^5 w)", lambda: ss.freqz(b6, a6, w5), 7)
check("freqz order 6 (10^5 w)", r6(abs(ss.freqz(b6, a6, w5)[1][20000])))

bench("freqz_sos order 8 (10^5 w)", lambda: ss.freqz_sos(sos8, w5), 7)
check("freqz_sos order 8 (10^5 w)", r6(abs(ss.freqz_sos(sos8, w5)[1][20000])))

bench("group_delay order 6 (10^4 w)", lambda: ss.group_delay((b6, a6), w4), 7)
check("group_delay order 6 (10^4 w)", r6(ss.group_delay((b6, a6), w4)[1][2000]))

bench("dlsim order 6 (10^6)", lambda: ss.dlsim((b6, a6, 1), x), 7)
check("dlsim order 6 (10^6)", r6(ss.dlsim((b6, a6, 1), x)[1][499999, 0]))


# ---- FIR: the band filters on data = firwin with the 25/46 Hamming (lowpass
# scaled to unit DC, the others unscaled), then a centred convolution ----
WLHAM = ("general_hamming", 25 / 46)


def lowpass41():
    return ss.convolve(x, ss.firwin(41, Wn, window=WLHAM), mode="same")


def highpass41():
    return ss.convolve(x, ss.firwin(41, Wn, window=WLHAM, pass_zero=False, scale=False), mode="same")


def bandpass41():
    return ss.convolve(x, ss.firwin(41, [Wn, 0.6 / np.pi], window=WLHAM, pass_zero=False,
                                    scale=False), mode="same")


bench("lowpass 41 on data (firwin+convolve, 10^6)", lowpass41, 7)
check("lowpass 41 on data (firwin+convolve, 10^6)", r6(lowpass41()[500000]))

bench("highpass 41 on data (firwin+convolve, 10^6)", highpass41, 7)
check("highpass 41 on data (firwin+convolve, 10^6)", r6(highpass41()[500000]))

bench("bandpass 41 on data (firwin+convolve, 10^6)", bandpass41, 7)
check("bandpass 41 on data (firwin+convolve, 10^6)", r6(bandpass41()[500000]))

FB = [0, 0.3, 0.4, np.pi]
bench("firls 201 taps", lambda: ss.firls(201, FB, [1, 1, 0, 0], fs=2 * np.pi), 7)
check("firls 201 taps", r6(ss.firls(201, FB, [1, 1, 0, 0], fs=2 * np.pi)[100]))

bench("firwin 201 taps", lambda: ss.firwin(201, Wn), 7)
check("firwin 201 taps", r6(ss.firwin(201, Wn)[100]))

bench("firwin2 201 taps", lambda: ss.firwin2(201, FB, [1, 1, 0, 0], fs=2 * np.pi), 7)
check("firwin2 201 taps", r6(ss.firwin2(201, FB, [1, 1, 0, 0], fs=2 * np.pi)[100]))

h201 = ss.firwin(201, Wn)
bench("minimum_phase 201 taps", lambda: ss.minimum_phase(h201), 7)
check("minimum_phase 201 taps", r6(ss.minimum_phase(h201)[2]))

# ---- linear prediction ----
rr = acov(x, 1000)
bench("levinson 1000 (solve_toeplitz)", lambda: sl.solve_toeplitz(rr[:1000], -rr[1:1001]), 7)
check("levinson 1000 (solve_toeplitz)", r6(sl.solve_toeplitz(rr[:1000], -rr[1:1001])[0]))


def lpc(v, p):
    c = rawacorr(v, p)
    return sl.solve_toeplitz(c[:p], -c[1:p + 1])


bench("lpc 20 (10^6, numpy dot+solve_toeplitz)", lambda: lpc(x, 20), 7)
check("lpc 20 (10^6, numpy dot+solve_toeplitz)", r6(lpc(x, 20)[0]))

# ---- B-spline filters ----
m2 = x[:512**2].reshape(512, 512).copy()
bench("cspline1d (10^6)", lambda: ss.cspline1d(x), 7)
check("cspline1d (10^6)", r6(ss.cspline1d(x)[500000]))

bench("qspline1d (10^6)", lambda: ss.qspline1d(x), 7)
check("qspline1d (10^6)", r6(ss.qspline1d(x)[500000]))

bench("cspline2d 512^2", lambda: ss.cspline2d(m2), 7)
check("cspline2d 512^2", r6(ss.cspline2d(m2)[255, 255]))

bench("qspline2d 512^2", lambda: ss.qspline2d(m2), 7)
check("qspline2d 512^2", r6(ss.qspline2d(m2)[255, 255]))

cs1 = ss.cspline1d(x)
rh = r + 0.5
bench("cspline1d_eval (10^6)", lambda: ss.cspline1d_eval(cs1, rh), 7)
check("cspline1d_eval (10^6)", r6(ss.cspline1d_eval(cs1, rh)[500000]))

# scipy rounds the [1, 4, 1]/6 smoothing kernel to single precision (1.4e-7),
# so this check keeps 5 digits
bench("spline_filter 512^2", lambda: ss.spline_filter(m2), 7)
check("spline_filter 512^2", int(math.floor(float(ss.spline_filter(m2)[255, 255]) * 1e5 + 0.5)))

bench("symiirorder1 (10^6)", lambda: ss.symiirorder1(x, 1., 0.5), 7)
check("symiirorder1 (10^6)", r6(ss.symiirorder1(x, 1., 0.5)[500000]))

bench("symiirorder2 (10^6)", lambda: ss.symiirorder2(x, 0.5, 0.3), 7)
check("symiirorder2 (10^6)", r6(ss.symiirorder2(x, 0.5, 0.3)[500000]))

# ---- smoothing, 2-D, complex, structural ----
bench("savgol_coeffs 101/4", lambda: ss.savgol_coeffs(101, 4, use="dot"), 7)
check("savgol_coeffs 101/4", r9(ss.savgol_coeffs(101, 4, use="dot")[50]))

xc = x + 1j * np.cos(0.21 * r)
bench("lfilter complex data order 6 (10^6)", lambda: ss.lfilter(b6, a6, xc), 7)
check("lfilter complex data order 6 (10^6)", r6(ss.lfilter(b6, a6, xc)[499999].imag))

g15 = np.exp(-np.arange(-7, 8, dtype=float) ** 2 / 8)
k15 = np.outer(g15, g15 * np.arange(1, 16, dtype=float) / 15)
bench("convolve 2-D valid 512^2 x 15^2", lambda: ss.convolve(m2, k15, mode="valid"), 7)
check("convolve 2-D valid 512^2 x 15^2", r6(ss.convolve(m2, k15, mode="valid")[249, 249]))

bench("medfilt2d 5x5 512^2", lambda: ss.medfilt2d(m2, 5), 7)
check("medfilt2d 5x5 512^2", r6(ss.medfilt2d(m2, 5)[255, 255]))

bench("mean filter 11 (10^6, uniform_filter1d)", lambda: uniform_filter1d(x, 11), 7)
check("mean filter 11 (10^6, uniform_filter1d)", r6(uniform_filter1d(x, 11)[500000]))

bench("downsample 3 (10^6, slicing)", lambda: x[::3].copy(), 7)
check("downsample 3 (10^6, slicing)", r6(x[::3].copy()[100000]))


def upsample3():
    z = np.zeros(3 * x.size)
    z[::3] = x
    return z


bench("upsample 3 (10^6, slicing)", upsample3, 7)
check("upsample 3 (10^6, slicing)", r6(upsample3()[300000]))

bench("tf poles order 6 (np.roots)", lambda: np.roots(a6), 7)
check("tf poles order 6 (np.roots)", r6(np.abs(np.roots(a6)).max()))

bench("tf2sos order 6", lambda: ss.tf2sos(b6, a6), 7)
check("tf2sos order 6", r6(ss.tf2sos(b6, a6)[:, 3:].sum()))


bench("sos2tf order 8", lambda: ss.sos2tf(sos8), 7)
check("sos2tf order 8", r9(h_at_2(ss.sos2tf(sos8))))

bA, aA = ss.butter(8, 0.3, analog=True)    # ButterworthFilterModel[{8, 0.3}]
bench("cont2discrete bilinear order 8", lambda: ss.cont2discrete((bA, aA), 1, method="bilinear"), 7)
check("cont2discrete bilinear order 8", r6(ss.cont2discrete((bA, aA), 1, method="bilinear")[1][1]))

bench("residue analog order 8", lambda: ss.residue(bA, aA), 7)
check("residue analog order 8", r6(np.abs(ss.residue(bA, aA)[0]).sum()))

rz6 = ss.residuez(b6, a6)
bench("invresz order 6", lambda: ss.invresz(*rz6), 7)
check("invresz order 6", r6(h_at_2(ss.invresz(*rz6)).real))
