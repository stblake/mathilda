(* Experiment 279 -- signal processing (src/signal/): the scipy.signal kernels
   the subsystem reimplements, at 10^6 samples where the kernel streams.
   MEASURES the machine kernels behind RecurrenceFilter, ZeroPhaseFilter,
   ListConvolve, RationalResample, Decimate, WelchSpectrum, SpectrogramArray,
   SignalPeaks, MedianFilter, SavitzkyGolayFilter, AnalyticSignal,
   EquirippleFilterKernel, LombScarglePeriodogram and SlepianSequences.

   The coefficients are scipy's butter(6, 0.2) and butter(8, 0.2, output='sos'),
   pasted as literals so both columns filter with the same numbers.  Edge
   conventions differ where WL's do (MedianFilter shrinks its window at the
   ends, scipy's medfilt zero-pads): the checks read interior samples. *)

Get["../harness.m"];
Get["../data.m"];

require[{"RecurrenceFilter", "ZeroPhaseFilter", "ListConvolve", "RationalResample",
         "Decimate", "WelchSpectrum", "SpectrogramArray", "SignalPeaks", "MedianFilter",
         "SavitzkyGolayFilter", "AnalyticSignal", "EquirippleFilterKernel",
         "LombScarglePeriodogram", "SlepianSequences", "SecondOrderSections"}];

b6 = {0.0003405376527201276, 0.0020432259163207654, 0.005108064790801914, 0.006810753054402552, 0.005108064790801914, 0.0020432259163207654, 0.0003405376527201276};
a6 = {1.0, -3.5794347983311923, 5.658667165933626, -4.96541522877857, 2.529494905841447, -0.7052741145099006, 0.08375647961867896};
sos8 = SecondOrderSections[{{2.3959644103776166e-05, 4.791928820755233e-05, 2.3959644103776166e-05, 1.0, -1.0263514742610553, 0.26864019099379005}, {1.0, 2.0, 1.0, 1.0, -1.0868584613628944, 0.343430940165366}, {1.0, 2.0, 1.0, 1.0, -1.2197253651240232, 0.5076634651740437}, {1.0, 2.0, 1.0, 1.0, -1.4515795942478362, 0.794251053241888}}, SamplingPeriod -> 1];
r = N[Range[0, 10^6 - 1]];
x = Sin[0.37 r] + 0.5 Cos[0.0123 r^2];
h = Sin[0.01 N[Range[1001]]]/N[Range[1001]];
r6[v_] := Round[10^6 v];

bench["lfilter order 6 (10^6)", RecurrenceFilter[{a6, b6}, x];];
check["lfilter order 6 (10^6)", r6[RecurrenceFilter[{a6, b6}, x][[500000]]]];

bench["sosfilt order 8 (10^6)", RecurrenceFilter[sos8, x];];
check["sosfilt order 8 (10^6)", r6[RecurrenceFilter[sos8, x][[500000]]]];

bench["filtfilt order 6 (10^6)", ZeroPhaseFilter[{a6, b6}, x];];
check["filtfilt order 6 (10^6)", r6[ZeroPhaseFilter[{a6, b6}, x][[500000]]]];

bench["sosfiltfilt order 8 (10^6)", ZeroPhaseFilter[sos8, x];];
check["sosfiltfilt order 8 (10^6)", r6[ZeroPhaseFilter[sos8, x][[500000]]]];

bench["fftconvolve 10^6 x 1001", ListConvolve[h, x];];
check["fftconvolve 10^6 x 1001", r6[ListConvolve[h, x][[1000]]]];

bench["resample_poly 3/2 (10^6)", RationalResample[x, {3, 2}];];
check["resample_poly 3/2 (10^6)", r6[RationalResample[x, {3, 2}][[300001]]]];

bench["decimate 4 (10^6)", Decimate[x, 4];];
check["decimate 4 (10^6)", r6[Decimate[x, 4][[100001]]]];

bench["welch 1024 (10^6)", WelchSpectrum[x, SegmentLength -> 1024];];
check["welch 1024 (10^6)", r6[WelchSpectrum[x, SegmentLength -> 1024][[2, 61]]]];

bench["spectrogram 256/128 (10^6)", SpectrogramArray[x, 256, 128];];
check["spectrogram 256/128 (10^6)", r6[Re[SpectrogramArray[x, 256, 128][[1, 1]]]]];

bench["find_peaks (10^6)", SignalPeaks[x];];
check["find_peaks (10^6)", Length[SignalPeaks[x]]];

bench["find_peaks prominence (10^6)", SignalPeaks[x, Prominence -> 0.5];];
check["find_peaks prominence (10^6)", Length[SignalPeaks[x, Prominence -> 0.5]]];

bench["medfilt 11 (10^6)", MedianFilter[x, 5];];
check["medfilt 11 (10^6)", r6[MedianFilter[x, 5][[400001]]]];

bench["savgol 11/3 (10^6)", SavitzkyGolayFilter[x, 5, 3];];
check["savgol 11/3 (10^6)", r6[SavitzkyGolayFilter[x, 5, 3][[400001]]]];

bench["hilbert (10^6)", AnalyticSignal[x];];
check["hilbert (10^6)", r6[Im[AnalyticSignal[x][[400001]]]]];

bench["remez 101 taps", EquirippleFilterKernel[{{{0, 0.4}, {0.6, Pi}}, {1, 0}}, 101];];
check["remez 101 taps", r6[EquirippleFilterKernel[{{{0, 0.4}, {0.6, Pi}}, {1, 0}}, 101][[51]]]];

t = Sort[N[Mod[37 Range[10^4], 10007]]]/10.;
y = Sin[1.3 t] + 0.4 Cos[3.1 t];
w = N[Range[1000]]/200;
bench["lombscargle 10^4 x 1000", LombScarglePeriodogram[t, y, w];];
check["lombscargle 10^4 x 1000", r6[LombScarglePeriodogram[t, y, w][[260]]]];

bench["dpss 4096 x 8", SlepianSequences[4096, 4, 8];];
check["dpss 4096 x 8", r6[Abs[SlepianSequences[4096, 4, 8][[1, 2048]]]]];
