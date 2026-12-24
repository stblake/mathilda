(* bench-timeout: 1200 *)
(* The runner's default 300 s is not enough while SignalPeaks Distance is
   quadratic: 40-70 s a call at 10^6 samples, 8 calls. *)

(* Experiment 279 -- signal processing (src/signal/): every signal-processing
   head that has a scipy.signal (or numpy/scipy composite) twin, timed against
   that twin.  The yardstick of the "every head at least as fast as scipy"
   campaign.

   SIZES.  10^6 samples where the kernel streams; design heads at their natural
   tiny sizes (they measure per-call cost); 2-D cases at 512 x 512; the
   Lomb-Scargle and DPSS cases as sized below.  Every input is computed OUTSIDE
   the timed expression, on both sides: a frequency grid, a peak list, a model,
   the scaled argument a scipy wave takes.  Every case is the minimum of 7 runs
   after a warm-up.

   COEFFICIENTS.  scipy's butter(6, 0.2) and butter(8, 0.2, output='sos'),
   pasted as literals so both columns filter with the same numbers; the LTI
   cases use the same butter(6, 0.2) as a TransferFunctionModel.

   CONVENTIONS.  Frequencies are in radians per sample (scipy's Nyquist-
   normalised Wn is w/Pi); positions are 1-based; Phase is in radians.  Edge
   conventions differ where WL's do (MedianFilter and MeanFilter shrink their
   window at the ends, WienerFilter and the band filters replicate the border,
   scipy zero-pads or reflects), so the checks read interior samples.  Each
   case that maps a convention says how, next to it.

   COMPOSITES.  A head with no scipy function is timed against the composite a
   scipy user would write, and its label says so: multitaper (dpss + rfft),
   the power and complex cepstra (numpy fft + unwrap, MATLAB cceps/icceps),
   the three correlation functions (a numpy dot product per lag), lpc (dot
   products + solve_toeplitz), LevinsonDurbin (solve_toeplitz), the band
   filters on data (firwin + convolve), ArrayResample (np.interp), Downsample /
   Upsample (slicing), MeanFilter (ndimage.uniform_filter1d).

   NO CHECK.  "scale-space peaks vs find_peaks_cwt" times FindPeaks (WL's
   Gaussian scale space) against scipy's wavelet peak finder, the nearest
   scipy function; the two algorithms find different peak sets, so the case
   emits no CHECK.

   NOT TIMED (no fair scipy twin).  LinearPredictionCoefficients Method ->
   "Burg" (scipy has no arburg), PronyFit (no prony/stmcb), FrequencyResponseFit
   (no invfreqz/invfreqs), ToContinuousTimeModel (no inverse bilinear),
   ToDiscreteTimeModel Method -> "ZeroOrderHold" (cont2discrete zoh has a twin,
   but Mathilda's answer is not yet a usable model: it holds an unevaluated
   Together over 10^548-sized coefficients). *)

Get["../harness.m"];
Get["../data.m"];

require[{"RecurrenceFilter", "ZeroPhaseFilter", "ListConvolve", "RationalResample",
         "Decimate", "WelchSpectrum", "SpectrogramArray", "SignalPeaks", "MedianFilter",
         "SavitzkyGolayFilter", "AnalyticSignal", "EquirippleFilterKernel",
         "LombScarglePeriodogram", "SlepianSequences", "SecondOrderSections",
         "HammingWindow", "KaiserWindow", "WindowSequence", "KaiserWindowParameters",
         "SquareWave", "SawtoothWave", "TriangleWave", "ChirpSignal", "GaussianPulse",
         "GaussianSpline", "CovarianceFunction", "CorrelationFunction",
         "AbsoluteCorrelationFunction", "PolyphaseFilter", "FourierResample",
         "ArrayResample", "Detrend", "WienerFilter", "ChirpZTransform", "PhaseUnwrap",
         "PolynomialDeconvolve", "PeriodogramArray", "CepstrumArray", "ShortTimeFourier",
         "InverseShortTimeFourier", "CrossSpectralDensity", "SpectralCoherence",
         "MultitaperSpectrum", "ComplexCepstrum", "InverseComplexCepstrum",
         "PeakProminences", "PeakWidths", "FindPeaks", "ButterworthFilterModel",
         "Chebyshev1FilterModel", "Chebyshev2FilterModel", "EllipticFilterModel",
         "BesselFilterModel", "ToDiscreteTimeModel", "ToSecondOrderSections",
         "NotchFilterModel", "PeakFilterModel", "CombFilterModel", "TransferFunctionModel",
         "ZeroPoleGain", "StateSpaceModel", "TransferFunctionResidues",
         "TransferFunctionPoles", "FrequencyResponse", "GroupDelay", "OutputResponse",
         "LowpassFilter", "HighpassFilter", "BandpassFilter", "LeastSquaresFilterKernel",
         "WindowedFilterKernel", "FrequencySamplingFilterKernel", "MinimumPhaseKernel",
         "LevinsonDurbin", "LinearPredictionCoefficients", "SplineFilterCoefficients",
         "SplineFilterEvaluate", "SplineSmoothingFilter", "SymmetricRecurrenceFilter",
         "SavitzkyGolayMatrix", "MeanFilter", "Downsample", "Upsample"}];
b6 = {0.0003405376527201276, 0.0020432259163207654, 0.005108064790801914, 0.006810753054402552, 0.005108064790801914, 0.0020432259163207654, 0.0003405376527201276};
a6 = {1.0, -3.5794347983311923, 5.658667165933626, -4.96541522877857, 2.529494905841447, -0.7052741145099006, 0.08375647961867896};
sos8 = SecondOrderSections[{{2.3959644103776166e-05, 4.791928820755233e-05, 2.3959644103776166e-05, 1.0, -1.0263514742610553, 0.26864019099379005}, {1.0, 2.0, 1.0, 1.0, -1.0868584613628944, 0.343430940165366}, {1.0, 2.0, 1.0, 1.0, -1.2197253651240232, 0.5076634651740437}, {1.0, 2.0, 1.0, 1.0, -1.4515795942478362, 0.794251053241888}}, SamplingPeriod -> 1];
r = N[Range[0, 10^6 - 1]];
x = Sin[0.37 r] + 0.5 Cos[0.0123 r^2];
h = Sin[0.01 N[Range[1001]]]/N[Range[1001]];
r6[v_] := Round[10^6 v];

bench["lfilter order 6 (10^6)", RecurrenceFilter[{a6, b6}, x];, 7];
check["lfilter order 6 (10^6)", r6[RecurrenceFilter[{a6, b6}, x][[500000]]]];

bench["sosfilt order 8 (10^6)", RecurrenceFilter[sos8, x];, 7];
check["sosfilt order 8 (10^6)", r6[RecurrenceFilter[sos8, x][[500000]]]];

bench["filtfilt order 6 (10^6)", ZeroPhaseFilter[{a6, b6}, x];, 7];
check["filtfilt order 6 (10^6)", r6[ZeroPhaseFilter[{a6, b6}, x][[500000]]]];

bench["sosfiltfilt order 8 (10^6)", ZeroPhaseFilter[sos8, x];, 7];
check["sosfiltfilt order 8 (10^6)", r6[ZeroPhaseFilter[sos8, x][[500000]]]];

bench["fftconvolve 10^6 x 1001", ListConvolve[h, x];, 7];
check["fftconvolve 10^6 x 1001", r6[ListConvolve[h, x][[1000]]]];

bench["resample_poly 3/2 (10^6)", RationalResample[x, {3, 2}];, 7];
check["resample_poly 3/2 (10^6)", r6[RationalResample[x, {3, 2}][[300001]]]];

bench["decimate 4 (10^6)", Decimate[x, 4];, 7];
check["decimate 4 (10^6)", r6[Decimate[x, 4][[100001]]]];

bench["welch 1024 (10^6)", WelchSpectrum[x, SegmentLength -> 1024];, 7];
check["welch 1024 (10^6)", r6[WelchSpectrum[x, SegmentLength -> 1024][[2, 61]]]];

bench["spectrogram 256/128 (10^6)", SpectrogramArray[x, 256, 128];, 7];
check["spectrogram 256/128 (10^6)", r6[Re[SpectrogramArray[x, 256, 128][[1, 1]]]]];

bench["find_peaks (10^6)", SignalPeaks[x];, 7];
check["find_peaks (10^6)", Length[SignalPeaks[x]]];

bench["find_peaks prominence (10^6)", SignalPeaks[x, Prominence -> 0.5];, 7];
check["find_peaks prominence (10^6)", Length[SignalPeaks[x, Prominence -> 0.5]]];

bench["medfilt 11 (10^6)", MedianFilter[x, 5];, 7];
check["medfilt 11 (10^6)", r6[MedianFilter[x, 5][[400001]]]];

bench["savgol 11/3 (10^6)", SavitzkyGolayFilter[x, 5, 3];, 7];
check["savgol 11/3 (10^6)", r6[SavitzkyGolayFilter[x, 5, 3][[400001]]]];

bench["hilbert (10^6)", AnalyticSignal[x];, 7];
check["hilbert (10^6)", r6[Im[AnalyticSignal[x][[400001]]]]];

bench["remez 101 taps", EquirippleFilterKernel[{{{0, 0.4}, {0.6, Pi}}, {1, 0}}, 101];, 7];
check["remez 101 taps", r6[EquirippleFilterKernel[{{{0, 0.4}, {0.6, Pi}}, {1, 0}}, 101][[51]]]];

t = Sort[N[Mod[37 Range[10^4], 10007]]]/10.;
y = Sin[1.3 t] + 0.4 Cos[3.1 t];
w = N[Range[1000]]/200;
bench["lombscargle 10^4 x 1000", LombScarglePeriodogram[t, y, w];, 7];
check["lombscargle 10^4 x 1000", r6[LombScarglePeriodogram[t, y, w][[260]]]];

bench["dpss 4096 x 8", SlepianSequences[4096, 4, 8];, 7];
check["dpss 4096 x 8", r6[Abs[SlepianSequences[4096, 4, 8][[1, 2048]]]]];

(* ==== the full head inventory, beyond the first 17 kernels ==== *)

(* ---- shared inputs of the new cases, all precomputed ---- *)
xs = Take[x, 10^5];
x4 = Take[x, 10^4];
u = r/(10^6 - 1) - 0.5;
tc = r/10^6;
sw = r/(16 N[Pi]);        (* period 16 Pi samples: no sample lands on a jump *)
r9[v_] := Round[10^9 v];

(* ---- windows, waves, pulses.  HammingWindow is WL's 25/46 Hamming on
   [-1/2, 1/2] (scipy general_hamming(n, 25/46)); WindowSequence["Hamming", n]
   is scipy's 0.54/0.46.  scipy's waves have period 2 Pi: square(2 Pi s) is
   SquareWave[s], sawtooth(2 Pi s) is SawtoothWave[{-1, 1}, s], and
   sawtooth(2 Pi (s + 1/4), 0.5) is TriangleWave[s]; the scaled arguments are
   precomputed on the scipy side.  kaiserord's check is n + beta. ---- *)
bench["hamming window eval (10^6)", HammingWindow[u];, 7];
check["hamming window eval (10^6)", r6[HammingWindow[u][[250001]]]];

bench["kaiser window eval 8.6 (10^6)", KaiserWindow[u, 8.6];, 7];
check["kaiser window eval 8.6 (10^6)", r6[KaiserWindow[u, 8.6][[250001]]]];

bench["windows.hamming (10^6)", WindowSequence["Hamming", 10^6];, 7];
check["windows.hamming (10^6)", r6[WindowSequence["Hamming", 10^6][[250001]]]];

bench["windows.hann (10^6)", WindowSequence["Hann", 10^6];, 7];
check["windows.hann (10^6)", r6[WindowSequence["Hann", 10^6][[250001]]]];

bench["windows.kaiser 8.6 (10^6)", WindowSequence[{"Kaiser", 8.6}, 10^6];, 7];
check["windows.kaiser 8.6 (10^6)", r6[WindowSequence[{"Kaiser", 8.6}, 10^6][[250001]]]];

bench["windows.chebwin 100 dB (10^5)", WindowSequence[{"DolphChebyshev", 100}, 10^5];, 7];
check["windows.chebwin 100 dB (10^5)", r6[WindowSequence[{"DolphChebyshev", 100}, 10^5][[25001]]]];

bench["kaiserord", KaiserWindowParameters[65, 0.05];, 7];
check["kaiserord", r6[Total[KaiserWindowParameters[65, 0.05]]]];

bench["square (10^6)", SquareWave[sw];, 7];
check["square (10^6)", Total[SquareWave[sw]]];

bench["sawtooth (10^6)", SawtoothWave[{-1, 1}, sw];, 7];
check["sawtooth (10^6)", r6[SawtoothWave[{-1, 1}, sw][[400001]]]];

bench["sawtooth width 0.5 (10^6)", TriangleWave[sw];, 7];
check["sawtooth width 0.5 (10^6)", r6[TriangleWave[sw][[400001]]]];

bench["chirp linear (10^6)", ChirpSignal[tc, {0, 1., 100}];, 7];
check["chirp linear (10^6)", r6[ChirpSignal[tc, {0, 1., 100}][[500001]]]];

bench["gausspulse (10^6)", GaussianPulse[u, 5., 0.5];, 7];
check["gausspulse (10^6)", r6[GaussianPulse[u, 5., 0.5][[500101]]]];

bench["gauss_spline 3 (10^6)", GaussianSpline[u, 3];, 7];
check["gauss_spline 3 (10^6)", r6[GaussianSpline[u, 3][[500101]]]];

(* ---- correlation (numpy dot loop over lags) ---- *)
bench["autocovariance 100 lags (10^6, numpy dot)", CovarianceFunction[x, {100}];, 7];
check["autocovariance 100 lags (10^6, numpy dot)", r6[CovarianceFunction[x, {100}][[51]]]];

bench["autocorrelation 100 lags (10^6, numpy dot)", CorrelationFunction[x, {100}];, 7];
check["autocorrelation 100 lags (10^6, numpy dot)", r6[CorrelationFunction[x, {100}][[51]]]];

bench["raw autocorrelation 100 lags (10^6, numpy dot)", AbsoluteCorrelationFunction[x, {100}];, 7];
check["raw autocorrelation 100 lags (10^6, numpy dot)", r6[AbsoluteCorrelationFunction[x, {100}][[51]]]];

(* ---- resampling, detrending, filtering.  WienerFilter is given the noise
   power: scipy's default averages zero-padded edge variances, WL's replicated
   ones.  ArrayResample is corner-aligned, np.interp on linspace(0, n-1, m). ---- *)
h31 = Take[x, 31];
bench["upfirdn 31 taps 3/2 (10^6)", PolyphaseFilter[h31, x, {3, 2}];, 7];
check["upfirdn 31 taps 3/2 (10^6)", r6[PolyphaseFilter[h31, x, {3, 2}][[600001]]]];

bench["resample fourier 10^6 -> 1.5 10^6", FourierResample[x, 1500000];, 7];
check["resample fourier 10^6 -> 1.5 10^6", r6[FourierResample[x, 1500000][[600001]]]];

bench["linear resample 10^6 -> 1.5 10^6 (np.interp)", ArrayResample[x, 1500000];, 7];
check["linear resample 10^6 -> 1.5 10^6 (np.interp)", r6[ArrayResample[x, 1500000][[600001]]]];

bench["detrend linear (10^6)", Detrend[x];, 7];
check["detrend linear (10^6)", r6[Detrend[x][[500001]]]];

bench["wiener 5 (10^6)", WienerFilter[x, 2, 0.1];, 7];
check["wiener 5 (10^6)", r6[WienerFilter[x, 2, 0.1][[500001]]]];

bench["czt (10^5)", ChirpZTransform[xs];, 7];
check["czt (10^5)", r6[Re[ChirpZTransform[xs][[1001]]]]];

ph = 10 x;
bench["unwrap (10^6)", PhaseUnwrap[ph];, 7];
check["unwrap (10^6)", r6[PhaseUnwrap[ph][[500001]]]];

bdec = Take[x, 10^4];
bench["deconvolve 10^4 / 7", PolynomialDeconvolve[bdec, a6];, 7];
check["deconvolve 10^4 / 7", r6[PolynomialDeconvolve[bdec, a6][[1, 5001]]]];

(* ---- spectra ---- *)
bench["periodogram two-sided (10^6)", PeriodogramArray[x];, 7];
check["periodogram two-sided (10^6)", r6[PeriodogramArray[x][[1001]]]];

bench["power cepstrum (10^6, numpy fft)", CepstrumArray[x];, 7];
check["power cepstrum (10^6, numpy fft)", r9[CepstrumArray[x][[101]]]];

bench["stft 256/128 (10^6)", ShortTimeFourier[x, 256, 128];, 7];
check["stft 256/128 (10^6)", r6[Abs[ShortTimeFourier[x, 256, 128]["Data"][[3, 6]]]]];

stf = ShortTimeFourier[x, 256, 128];
(* WL overlap-adds without dividing by the summed window, so with a boxcar
   and 50% overlap its interior is twice scipy's (which divides by 2) *)
bench["istft 256/128 (10^6)", InverseShortTimeFourier[stf];, 7];
check["istft 256/128 (10^6)", r6[InverseShortTimeFourier[stf][[500001]]/2]];

y2 = Cos[0.21 r] + x;
bench["csd 1024 (10^6)", CrossSpectralDensity[x, y2, SegmentLength -> 1024];, 7];
check["csd 1024 (10^6)", r6[Re[CrossSpectralDensity[x, y2, SegmentLength -> 1024][[2, 61]]]]];

bench["coherence 1024 (10^6)", SpectralCoherence[x, y2, SegmentLength -> 1024];, 7];
check["coherence 1024 (10^6)", r6[SpectralCoherence[x, y2, SegmentLength -> 1024][[2, 35]]]];

bench["dpss 10^5 x 7", SlepianSequences[10^5, 4, 7];, 7];
check["dpss 10^5 x 7", r9[Abs[SlepianSequences[10^5, 4, 7][[1, 50000]]]]];

bench["multitaper 10^4 (dpss+rfft)", MultitaperSpectrum[x4, 4, Method -> "Unity"];, 7];
check["multitaper 10^4 (dpss+rfft)", r6[MultitaperSpectrum[x4, 4, Method -> "Unity"][[2, 1001]]]];

bench["complex cepstrum (10^6, numpy fft+unwrap)", ComplexCepstrum[x];, 7];
check["complex cepstrum (10^6, numpy fft+unwrap)", r6[ComplexCepstrum[x][[1, 1001]]]];

cc = ComplexCepstrum[x];
bench["inverse complex cepstrum (10^6, numpy fft)", InverseComplexCepstrum[cc[[1]], cc[[2]]];, 7];
check["inverse complex cepstrum (10^6, numpy fft)", r6[InverseComplexCepstrum[cc[[1]], cc[[2]]][[500001]]]];

(* ---- peaks ---- *)
pk = SignalPeaks[x][[All, 1]];
bench["peak_prominences (10^6)", PeakProminences[x, pk];, 7];
check["peak_prominences (10^6)", r6[PeakProminences[x, pk][[1, 100000]]]];

bench["peak_widths (10^6)", PeakWidths[x, pk];, 7];
check["peak_widths (10^6)", r6[PeakWidths[x, pk][[1, 100000]]]];

bench["find_peaks distance 10 (10^6)", SignalPeaks[x, Distance -> 10];, 7];
check["find_peaks distance 10 (10^6)", Length[SignalPeaks[x, Distance -> 10]]];

bench["find_peaks width 2 (10^6)", SignalPeaks[x, Width -> 2];, 7];
check["find_peaks width 2 (10^6)", Length[SignalPeaks[x, Width -> 2]]];

bench["scale-space peaks vs find_peaks_cwt (10^5)", FindPeaks[xs];, 7];

(* ---- IIR design to second-order sections.  WL's conventions (read off its
   answers, see docs/spec): wc is the -3 dB frequency in every family; the
   Chebyshev I and elliptic ripple is 10 Log10[2] dB, the Chebyshev II and
   elliptic stopband 20 Log10[2 + Sqrt[2]] dB, Bessel is magnitude-normalised.
   The bilinear transform prewarps at wc, as scipy's digital designs do.  For
   Chebyshev II scipy's Wn is the stopband edge, mapped on the scipy side.
   The check totals the whole SOS matrix, numerators included. ---- *)
dsos[model_] := ToSecondOrderSections[ToDiscreteTimeModel[model, 1,
   Method -> {"BilinearTransform", "CriticalFrequency" -> 0.3}]];
sosTotal[s_] := r6[Total[Flatten[First[s]]]];

bench["butter 8 -> sos", dsos[ButterworthFilterModel[{8, 0.3}]];, 7];
check["butter 8 -> sos", sosTotal[dsos[ButterworthFilterModel[{8, 0.3}]]]];

bench["cheby1 8 -> sos", dsos[Chebyshev1FilterModel[{8, 0.3}]];, 7];
check["cheby1 8 -> sos", sosTotal[dsos[Chebyshev1FilterModel[{8, 0.3}]]]];

bench["cheby2 8 -> sos", dsos[Chebyshev2FilterModel[{8, 0.3}]];, 7];
check["cheby2 8 -> sos", sosTotal[dsos[Chebyshev2FilterModel[{8, 0.3}]]]];

bench["ellip 8 -> sos", dsos[EllipticFilterModel[{8, 0.3}]];, 7];
check["ellip 8 -> sos", sosTotal[dsos[EllipticFilterModel[{8, 0.3}]]]];

bench["bessel 8 -> sos", dsos[BesselFilterModel[{8, 0.3}]];, 7];
check["bessel 8 -> sos", sosTotal[dsos[BesselFilterModel[{8, 0.3}]]]];

bench["iirnotch", NotchFilterModel[{0.3, 30}];, 7];
check["iirnotch", r6[NotchFilterModel[{0.3, 30}][2.][[1, 1]]]];

bench["iirpeak", PeakFilterModel[{0.3, 30}];, 7];
check["iirpeak", r6[PeakFilterModel[{0.3, 30}][2.][[1, 1]]]];

bench["iircomb 20", CombFilterModel[{2 Pi/20, 30}];, 7];
check["iircomb 20", r6[CombFilterModel[{2 Pi/20, 30}][2.][[1, 1]]]];

(* ---- LTI models: the butter(6, 0.2) coefficients above, as a model ---- *)
tf6 = TransferFunctionModel[{{{b6 . z^Range[6, 0, -1]}}, a6 . z^Range[6, 0, -1]}, z,
   SamplingPeriod -> 1];

bench["tf2zpk order 6", ZeroPoleGain[tf6];, 7];
check["tf2zpk order 6", r6[Max[Abs[ZeroPoleGain[tf6][[2]]]]]];

bench["tf2ss order 6", StateSpaceModel[tf6];, 7];
check["tf2ss order 6", r6[Tr[StateSpaceModel[tf6][[1, 1]]]]];

bench["residuez order 6", TransferFunctionResidues[tf6];, 7];
check["residuez order 6", r6[Total[Abs[TransferFunctionResidues[tf6][[1]]]]]];

w5 = N[Range[0, 10^5 - 1]] N[Pi]/10^5;
w4 = 0.9 N[Range[1, 10^4]] N[Pi]/10^4;
bench["freqz order 6 (10^5 w)", FrequencyResponse[tf6, w5];, 7];
check["freqz order 6 (10^5 w)", r6[Abs[FrequencyResponse[tf6, w5][[20001]]]]];

bench["freqz_sos order 8 (10^5 w)", FrequencyResponse[sos8, w5];, 7];
check["freqz_sos order 8 (10^5 w)", r6[Abs[FrequencyResponse[sos8, w5][[20001]]]]];

bench["group_delay order 6 (10^4 w)", GroupDelay[tf6, w4];, 7];
check["group_delay order 6 (10^4 w)", r6[GroupDelay[tf6, w4][[2001]]]];

bench["dlsim order 6 (10^6)", OutputResponse[tf6, x];, 7];
check["dlsim order 6 (10^6)", r6[OutputResponse[tf6, x][[1, 500000]]]];

(* ---- FIR: WL's band filters on data (firwin with WL's 25/46 Hamming, then a
   convolution; the interior is padding-free) and the kernel designs ---- *)
bench["lowpass 41 on data (firwin+convolve, 10^6)", LowpassFilter[x, 0.3, 41];, 7];
check["lowpass 41 on data (firwin+convolve, 10^6)", r6[LowpassFilter[x, 0.3, 41][[500001]]]];

bench["highpass 41 on data (firwin+convolve, 10^6)", HighpassFilter[x, 0.3, 41];, 7];
check["highpass 41 on data (firwin+convolve, 10^6)", r6[HighpassFilter[x, 0.3, 41][[500001]]]];

bench["bandpass 41 on data (firwin+convolve, 10^6)", BandpassFilter[x, {0.3, 0.6}, 41];, 7];
check["bandpass 41 on data (firwin+convolve, 10^6)", r6[BandpassFilter[x, {0.3, 0.6}, 41][[500001]]]];

bench["firls 201 taps", LeastSquaresFilterKernel[{{{0, 0.3}, {0.4, Pi}}, {1, 0}}, 201];, 7];
check["firls 201 taps", r6[LeastSquaresFilterKernel[{{{0, 0.3}, {0.4, Pi}}, {1, 0}}, 201][[101]]]];

bench["firwin 201 taps", WindowedFilterKernel[{"Lowpass", 0.3}, 201];, 7];
check["firwin 201 taps", r6[WindowedFilterKernel[{"Lowpass", 0.3}, 201][[101]]]];

bench["firwin2 201 taps", FrequencySamplingFilterKernel[{{0, 0.3, 0.4, Pi}, {1, 1, 0, 0}}, 201];, 7];
check["firwin2 201 taps", r6[FrequencySamplingFilterKernel[{{0, 0.3, 0.4, Pi}, {1, 1, 0, 0}}, 201][[101]]]];

h201 = WindowedFilterKernel[{"Lowpass", 0.3}, 201];
bench["minimum_phase 201 taps", MinimumPhaseKernel[h201];, 7];
check["minimum_phase 201 taps", r6[MinimumPhaseKernel[h201][[3]]]];

(* ---- linear prediction (scipy has solve_toeplitz, no levinson) ---- *)
rr = CovarianceFunction[x, {1000}];
bench["levinson 1000 (solve_toeplitz)", LevinsonDurbin[rr, 1000];, 7];
check["levinson 1000 (solve_toeplitz)", r6[LevinsonDurbin[rr, 1000][[1, 2]]]];

bench["lpc 20 (10^6, numpy dot+solve_toeplitz)", LinearPredictionCoefficients[x, 20];, 7];
check["lpc 20 (10^6, numpy dot+solve_toeplitz)", r6[LinearPredictionCoefficients[x, 20][[1, 2]]]];

(* ---- B-spline filters ---- *)
m2 = Partition[Take[x, 512^2], 512];
bench["cspline1d (10^6)", SplineFilterCoefficients[x, "Cubic"];, 7];
check["cspline1d (10^6)", r6[SplineFilterCoefficients[x, "Cubic"][[500001]]]];

bench["qspline1d (10^6)", SplineFilterCoefficients[x, "Quadratic"];, 7];
check["qspline1d (10^6)", r6[SplineFilterCoefficients[x, "Quadratic"][[500001]]]];

bench["cspline2d 512^2", SplineFilterCoefficients[m2, "Cubic"];, 7];
check["cspline2d 512^2", r6[SplineFilterCoefficients[m2, "Cubic"][[256, 256]]]];

bench["qspline2d 512^2", SplineFilterCoefficients[m2, "Quadratic"];, 7];
check["qspline2d 512^2", r6[SplineFilterCoefficients[m2, "Quadratic"][[256, 256]]]];

cs1 = SplineFilterCoefficients[x, "Cubic"];
rh = r + 0.5;
bench["cspline1d_eval (10^6)", SplineFilterEvaluate[cs1, rh, "Cubic"];, 7];
check["cspline1d_eval (10^6)", r6[SplineFilterEvaluate[cs1, rh, "Cubic"][[500001]]]];

bench["spline_filter 512^2", SplineSmoothingFilter[m2];, 7];
check["spline_filter 512^2", Round[10^5 SplineSmoothingFilter[m2][[256, 256]]]];

bench["symiirorder1 (10^6)", SymmetricRecurrenceFilter[x, {"FirstOrder", 1., 0.5}];, 7];
check["symiirorder1 (10^6)", r6[SymmetricRecurrenceFilter[x, {"FirstOrder", 1., 0.5}][[500001]]]];

bench["symiirorder2 (10^6)", SymmetricRecurrenceFilter[x, {"SecondOrder", 0.5, 0.3}];, 7];
check["symiirorder2 (10^6)", r6[SymmetricRecurrenceFilter[x, {"SecondOrder", 0.5, 0.3}][[500001]]]];

(* ---- smoothing, 2-D, complex, structural ---- *)
bench["savgol_coeffs 101/4", SavitzkyGolayMatrix[{50}, 4];, 7];
check["savgol_coeffs 101/4", r9[SavitzkyGolayMatrix[{50}, 4][[51]]]];

xc = x + I Cos[0.21 r];
bench["lfilter complex data order 6 (10^6)", RecurrenceFilter[{a6, b6}, xc];, 7];
check["lfilter complex data order 6 (10^6)", r6[Im[RecurrenceFilter[{a6, b6}, xc][[500000]]]]];

g15 = Exp[-N[Range[-7, 7]]^2/8];
k15 = Outer[Times, g15, g15 Range[15.]/15];
bench["convolve 2-D valid 512^2 x 15^2", ListConvolve[k15, m2];, 7];
check["convolve 2-D valid 512^2 x 15^2", r6[ListConvolve[k15, m2][[250, 250]]]];

bench["medfilt2d 5x5 512^2", MedianFilter[m2, 2];, 7];
check["medfilt2d 5x5 512^2", r6[MedianFilter[m2, 2][[256, 256]]]];

bench["mean filter 11 (10^6, uniform_filter1d)", MeanFilter[x, 5];, 7];
check["mean filter 11 (10^6, uniform_filter1d)", r6[MeanFilter[x, 5][[500001]]]];

bench["downsample 3 (10^6, slicing)", Downsample[x, 3];, 7];
check["downsample 3 (10^6, slicing)", r6[Downsample[x, 3][[100001]]]];

bench["upsample 3 (10^6, slicing)", Upsample[x, 3];, 7];
check["upsample 3 (10^6, slicing)", r6[Upsample[x, 3][[300001]]]];

bench["tf poles order 6 (np.roots)", TransferFunctionPoles[tf6];, 7];
check["tf poles order 6 (np.roots)", r6[Max[Abs[Flatten[TransferFunctionPoles[tf6]]]]]];

(* the zeros of butter(6) are a 6-fold root at -1, ill-conditioned for every
   root finder: the check reads the denominators (columns 4-6) only *)
bench["tf2sos order 6", ToSecondOrderSections[tf6];, 7];
check["tf2sos order 6", r6[Total[Flatten[First[ToSecondOrderSections[tf6]][[All, 4 ;; 6]]]]]];

bench["sos2tf order 8", TransferFunctionModel[sos8];, 7];
check["sos2tf order 8", r9[TransferFunctionModel[sos8][2.][[1, 1]]]];

bwa = ButterworthFilterModel[{8, 0.3}];
bench["cont2discrete bilinear order 8", ToDiscreteTimeModel[bwa, 1];, 7];
check["cont2discrete bilinear order 8", r6[CoefficientList[ToDiscreteTimeModel[bwa, 1][[1, 2]], ToDiscreteTimeModel[bwa, 1][[2]]][[8]]]];

bench["residue analog order 8", TransferFunctionResidues[bwa];, 7];
check["residue analog order 8", r6[Total[Abs[TransferFunctionResidues[bwa][[1]]]]]];

rz6 = TransferFunctionResidues[tf6];
bench["invresz order 6", TransferFunctionModel[{"Residues", rz6[[1]], rz6[[2]], rz6[[3]]}, z, SamplingPeriod -> 1];, 7];
check["invresz order 6", r6[Re[TransferFunctionModel[{"Residues", rz6[[1]], rz6[[2]], rz6[[3]]}, z, SamplingPeriod -> 1][2.][[1, 1]]]]];
