#!/usr/bin/env python3
"""Experiment 279 -- signal processing (scipy.signal column).

Same cases, sizes and labels as ``signal_processing.m``.  The filters are
butter(6, 0.2) and butter(8, 0.2, output='sos'), as in the .m file.
"""

import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import math

import numpy as np
import scipy.signal as ss
from numpy.lib.stride_tricks import sliding_window_view

from harness import bench, check, require

require(["scipy.signal:lfilter", "scipy.signal:sosfilt", "scipy.signal:filtfilt",
         "scipy.signal:sosfiltfilt", "scipy.signal:fftconvolve", "scipy.signal:resample_poly",
         "scipy.signal:decimate", "scipy.signal:welch", "scipy.signal:find_peaks",
         "scipy.signal:medfilt", "scipy.signal:savgol_filter", "scipy.signal:hilbert",
         "scipy.signal:remez", "scipy.signal:lombscargle", "scipy.signal.windows:dpss"])

b6 = np.array([0.0003405376527201276, 0.0020432259163207654, 0.005108064790801914, 0.006810753054402552, 0.005108064790801914, 0.0020432259163207654, 0.0003405376527201276])
a6 = np.array([1.0, -3.5794347983311923, 5.658667165933626, -4.96541522877857, 2.529494905841447, -0.7052741145099006, 0.08375647961867896])
sos8 = np.array([2.3959644103776166e-05, 4.791928820755233e-05, 2.3959644103776166e-05, 1.0, -1.0263514742610553, 0.26864019099379005, 1.0, 2.0, 1.0, 1.0, -1.0868584613628944, 0.343430940165366, 1.0, 2.0, 1.0, 1.0, -1.2197253651240232, 0.5076634651740437, 1.0, 2.0, 1.0, 1.0, -1.4515795942478362, 0.794251053241888]).reshape(-1, 6)
r = np.arange(10**6, dtype=float)
x = np.sin(0.37 * r) + 0.5 * np.cos(0.0123 * (r * r))   # Mathilda squares first
k = np.arange(1, 1002, dtype=float)
h = np.sin(0.01 * k) / k


def r6(v):
    return int(math.floor(float(v) * 1e6 + 0.5))


bench("lfilter order 6 (10^6)", lambda: ss.lfilter(b6, a6, x))
check("lfilter order 6 (10^6)", r6(ss.lfilter(b6, a6, x)[499999]))

bench("sosfilt order 8 (10^6)", lambda: ss.sosfilt(sos8, x))
check("sosfilt order 8 (10^6)", r6(ss.sosfilt(sos8, x)[499999]))

bench("filtfilt order 6 (10^6)", lambda: ss.filtfilt(b6, a6, x))
check("filtfilt order 6 (10^6)", r6(ss.filtfilt(b6, a6, x)[499999]))

bench("sosfiltfilt order 8 (10^6)", lambda: ss.sosfiltfilt(sos8, x))
check("sosfiltfilt order 8 (10^6)", r6(ss.sosfiltfilt(sos8, x)[499999]))

# Wolfram's ListConvolve[h, x] is the VALID region of the convolution.
bench("fftconvolve 10^6 x 1001", lambda: ss.fftconvolve(x, h, mode="valid"))
check("fftconvolve 10^6 x 1001", r6(ss.fftconvolve(x, h, mode="valid")[999]))

bench("resample_poly 3/2 (10^6)", lambda: ss.resample_poly(x, 3, 2))
check("resample_poly 3/2 (10^6)", r6(ss.resample_poly(x, 3, 2)[300000]))

bench("decimate 4 (10^6)", lambda: ss.decimate(x, 4))
check("decimate 4 (10^6)", r6(ss.decimate(x, 4)[100000]))

bench("welch 1024 (10^6)", lambda: ss.welch(x, nperseg=1024))
check("welch 1024 (10^6)", r6(ss.welch(x, nperseg=1024)[1][60]))


def spectrogram():
    # SpectrogramArray[x, 256, 128]: unwindowed frames every 128, full FFT, the
    # last frames padded with the final sample
    n = x.size
    m = -(-n // 128)
    pad = np.concatenate([x, np.full((m - 1) * 128 + 256 - n, x[-1])])
    return np.fft.fft(sliding_window_view(pad, 256)[::128][:m], axis=1)


bench("spectrogram 256/128 (10^6)", spectrogram)
check("spectrogram 256/128 (10^6)", r6(spectrogram()[0, 0].real))

bench("find_peaks (10^6)", lambda: ss.find_peaks(x))
check("find_peaks (10^6)", len(ss.find_peaks(x)[0]))

bench("find_peaks prominence (10^6)", lambda: ss.find_peaks(x, prominence=0.5))
check("find_peaks prominence (10^6)", len(ss.find_peaks(x, prominence=0.5)[0]))

bench("medfilt 11 (10^6)", lambda: ss.medfilt(x, 11))
check("medfilt 11 (10^6)", r6(ss.medfilt(x, 11)[400000]))

bench("savgol 11/3 (10^6)", lambda: ss.savgol_filter(x, 11, 3))
check("savgol 11/3 (10^6)", r6(ss.savgol_filter(x, 11, 3)[400000]))

bench("hilbert (10^6)", lambda: ss.hilbert(x))
check("hilbert (10^6)", r6(ss.hilbert(x)[400000].imag))

bench("remez 101 taps", lambda: ss.remez(101, [0, 0.4, 0.6, np.pi], [1, 0], fs=2 * np.pi))
check("remez 101 taps", r6(ss.remez(101, [0, 0.4, 0.6, np.pi], [1, 0], fs=2 * np.pi)[50]))

t = np.sort(np.mod(37.0 * np.arange(1, 10**4 + 1), 10007.0)) / 10.0
y = np.sin(1.3 * t) + 0.4 * np.cos(3.1 * t)
w = np.arange(1, 1001, dtype=float) / 200
bench("lombscargle 10^4 x 1000", lambda: ss.lombscargle(t, y, w))
check("lombscargle 10^4 x 1000", r6(ss.lombscargle(t, y, w)[259]))

bench("dpss 4096 x 8", lambda: ss.windows.dpss(4096, 4, 8))
check("dpss 4096 x 8", r6(abs(ss.windows.dpss(4096, 4, 8)[0, 2047])))
