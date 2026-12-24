/* signal_init.c — registration hub for the signal-processing builtins.
 *
 * Each builtin (or tight family) lives in its own translation unit under
 * src/signal/; this file registers them, their attributes, docstrings and
 * Options[] defaults, mirroring src/stats/stats.c.
 *
 * Every head is registered by a LITERAL symtab_add_builtin("Name", fn) call:
 * the audit tools (check_packed_aware, compile_coverage, nd_fastpath_sweep,
 * numeric_coverage) discover builtins by scanning for exactly that pattern,
 * and a head registered through a wrapper is invisible to all of them -- its
 * gates then pass vacuously. sig_setup only adds the attributes, the
 * docstring and the Options[] defaults. */
#include "sigproc.h"
#include "signal_internal.h"
#include "attr.h"
#include "symtab.h"

void signal_init(void) {
    sig_windows_init();   /* the window heads (windows.c) */
    sig_waveforms_init(); /* Square/Sawtooth/TriangleWave, ChirpSignal, GaussianPulse */
    symtab_add_builtin("RecurrenceFilter", builtin_recurrence_filter);
    sig_setup("RecurrenceFilter", 0,
        "RecurrenceFilter[{alpha, beta}, x] filters x with the linear recurrence "
        "alpha0 y[n] + ... + alphap y[n-p] == beta0 x[n] + ... + betaq x[n-q] "
        "(scipy.signal.lfilter, MATLAB filter). RecurrenceFilter[{alpha, beta}, x, yinit] "
        "starts from the past outputs yinit = {y[-1], y[-2], ...}. Option Padding "
        "(default 0) gives the input history x[-1], x[-2], ...: a number, \"Fixed\", "
        "\"Periodic\", \"Reflected\", \"Reversed\", or None to drop the first q outputs. "
        "An array is filtered along each of its levels. Machine precision.",
        "{Padding -> 0}");
    symtab_add_builtin("ZeroPhaseFilter", builtin_zero_phase_filter);
    sig_setup("ZeroPhaseFilter", 0,
        "ZeroPhaseFilter[{alpha, beta}, x] filters x forward and then backward with the "
        "recurrence filter {alpha, beta}, giving zero phase and the squared magnitude "
        "response (scipy.signal.filtfilt, MATLAB filtfilt). Options: Padding -> \"Odd\" "
        "(default), \"Reflected\", \"Fixed\" or None for the end extension; PaddingSize "
        "-> n (default 3 Max[Length[alpha], Length[beta]]); Method -> \"Gustafsson\" for "
        "Gustafsson's optimal initial conditions, with ImpulseResponseLength -> n. A matrix "
        "is time x channels. Machine precision.",
        "{Padding -> \"Odd\", PaddingSize -> Automatic, Method -> Automatic, "
        "ImpulseResponseLength -> Automatic}");
    symtab_add_builtin("Downsample", builtin_downsample);
    sig_setup("Downsample", 0,
        "Downsample[array, n] keeps every n-th element of array, starting with the first; "
        "Downsample[array, n, k] starts with the k-th. n and k may be lists, one per level; "
        "a single n applies to every level of a rectangular array.", NULL);
    symtab_add_builtin("Upsample", builtin_upsample);
    sig_setup("Upsample", 0,
        "Upsample[array, n] inserts n - 1 zeros after each element of array; "
        "Upsample[array, n, k] puts each element at position k of its block of n. "
        "n and k may be lists, one per level.", NULL);
    symtab_add_builtin("PolyphaseFilter", builtin_polyphase_filter);
    sig_setup("PolyphaseFilter", 0,
        "PolyphaseFilter[h, x, {p, q}] upsamples x by p, filters it with the FIR kernel h "
        "and downsamples by q, in one polyphase pass (scipy.signal.upfirdn, MATLAB "
        "upfirdn). The result has Floor[((Length[x] - 1) p + Length[h] - 1)/q] + 1 samples. "
        "A matrix x is time x channels. Machine precision.", NULL);
    symtab_add_builtin("RationalResample", builtin_rational_resample);
    sig_setup("RationalResample", 0,
        "RationalResample[x, {p, q}] resamples x by the rational factor p/q with a "
        "Kaiser-windowed (beta 5) anti-aliasing FIR, as scipy.signal.resample_poly: the "
        "result has Ceiling[Length[x] p/q] samples. A matrix x is time x channels. "
        "Machine precision.", NULL);
    symtab_add_builtin("FourierResample", builtin_fourier_resample);
    sig_setup("FourierResample", 0,
        "FourierResample[x, n] resamples x to n samples by zero-padding or truncating its "
        "discrete Fourier transform (scipy.signal.resample, MATLAB interpft). The signal "
        "is treated as periodic. A matrix x is time x channels. Machine precision.", NULL);
    symtab_add_builtin("WienerFilter", builtin_wiener_filter);
    sig_setup("WienerFilter", 0,
        "WienerFilter[data, r] applies an adaptive Wiener filter over windows of radius r: "
        "with the local mean mu and variance s2 (border replicated) and the noise power nu "
        "(default: the mean local variance), each value becomes mu + Max[s2 - nu, 0]/s2 (x - mu). "
        "WienerFilter[data, r, nu] gives the noise power. r may be a list, one per level. "
        "Machine precision.", NULL);
    symtab_add_builtin("AnalyticSignal", builtin_analytic_signal);
    sig_setup("AnalyticSignal", 0,
        "AnalyticSignal[x] gives the analytic signal x + I HilbertTransform[x] of the real "
        "signal x, from its one-sided discrete spectrum (scipy.signal.hilbert, MATLAB hilbert). "
        "AnalyticSignal[x, n] uses an n-point transform (zero-padded or truncated). Abs gives "
        "the envelope. A matrix is time x channels. Machine precision.", NULL);
    symtab_add_builtin("PhaseUnwrap", builtin_phase_unwrap);
    sig_setup("PhaseUnwrap", 0,
        "PhaseUnwrap[p] corrects the phases p by multiples of 2 Pi wherever consecutive values "
        "jump by more than Pi (numpy.unwrap, MATLAB unwrap). PhaseUnwrap[p, tol] uses the jump "
        "tolerance tol (at least half the period). Option Period (default 2 Pi). A matrix is "
        "time x channels.", "{Period -> Automatic}");
    symtab_add_builtin("ChirpZTransform", builtin_chirp_z_transform);
    sig_setup("ChirpZTransform", 0,
        "ChirpZTransform[x, m, w, a] gives the m values Sum[x[[n+1]] a^-n w^(n k), {n, 0, Length[x]-1}] "
        "for k = 0 .. m-1, the z-transform of x on the spiral a w^-k, by Bluestein's algorithm "
        "(scipy.signal.czt, MATLAB czt). Defaults m = Length[x], w = Exp[-2 Pi I/m], a = 1, "
        "which give the discrete Fourier transform. A matrix is time x channels.", NULL);
    symtab_add_builtin("Detrend", builtin_detrend);
    sig_setup("Detrend", 0,
        "Detrend[x] removes the least-squares straight line from x; Detrend[x, n] removes the "
        "least-squares polynomial of degree n (0: the mean); Detrend[x, n, {b1, b2, ...}] fits "
        "each segment between the 1-based breakpoints on its own (scipy.signal.detrend, MATLAB "
        "detrend). A matrix is time x channels. Machine precision.", NULL);
    symtab_add_builtin("PolynomialDeconvolve", builtin_polynomial_deconvolve);
    sig_setup("PolynomialDeconvolve", 0,
        "PolynomialDeconvolve[b, a] divides the polynomial b by a, both as coefficient lists in "
        "descending powers: {q, r} with b equal to the product of a and q, plus r "
        "(scipy.signal.deconvolve, MATLAB deconv). r has Length[b] entries. Machine precision.", NULL);
    symtab_add_builtin("CovarianceFunction", builtin_covariance_function);
    sig_setup("CovarianceFunction", 0,
        "CovarianceFunction[data, hspec] gives the sample autocovariance "
        "(1/n) Sum[(x[t+h] - mu) (x[t] - mu)] of data at the lags hspec: h, {hmax}, {hmin, hmax} "
        "or {hmin, hmax, dh}.", NULL);
    symtab_add_builtin("CorrelationFunction", builtin_correlation_function);
    sig_setup("CorrelationFunction", 0,
        "CorrelationFunction[data, hspec] gives the sample autocorrelation of data (its "
        "autocovariance divided by the lag-0 value) at the lags hspec: h, {hmax}, {hmin, hmax} "
        "or {hmin, hmax, dh}.", NULL);
    symtab_add_builtin("AbsoluteCorrelationFunction", builtin_absolute_correlation_function);
    sig_setup("AbsoluteCorrelationFunction", 0,
        "AbsoluteCorrelationFunction[data, hspec] gives (1/n) Sum[x[t+h] x[t]], the "
        "autocorrelation of data without removing its mean, at the lags hspec.", NULL);
    symtab_add_builtin("SavitzkyGolayMatrix", builtin_savitzky_golay_matrix);
    sig_setup("SavitzkyGolayMatrix", 0,
        "SavitzkyGolayMatrix[{r}, n] gives the 2r+1 Savitzky-Golay weights that evaluate the "
        "least-squares polynomial of degree n at the centre of the window; "
        "SavitzkyGolayMatrix[{r}, n, d] the d-th derivative. {r1, r2, ...} gives the separable "
        "multidimensional kernel (the outer product), and a single r means {r, r}. Use with "
        "ListCorrelate.", NULL);
    symtab_add_builtin("SavitzkyGolayFilter", builtin_savitzky_golay_filter);
    sig_setup("SavitzkyGolayFilter", 0,
        "SavitzkyGolayFilter[x, r, n] smooths x with a Savitzky-Golay filter over windows of "
        "2r+1 samples and polynomials of degree n; SavitzkyGolayFilter[x, r, n, d] gives the d-th "
        "derivative (scipy.signal.savgol_filter, MATLAB sgolayfilt). Padding -> Automatic fits "
        "the end windows; \"Reflected\", \"Fixed\", \"Periodic\" or a number extend the "
        "signal. SamplingPeriod -> h scales a derivative by 1/h^d. A matrix is time x channels.",
        "{Padding -> Automatic, SamplingPeriod -> 1}");
    symtab_add_builtin("ArrayResample", builtin_array_resample);
    sig_setup("ArrayResample", 0,
        "ArrayResample[array, n] resamples a vector to n values by interpolation; "
        "ArrayResample[array, {n1, n2, ...}] resamples each level (n or Scaled[s], which gives "
        "Round[(N - 1) s] + 1 values). The first and last samples are kept. Resampling -> "
        "\"Linear\" (default), \"Nearest\", \"Quadratic\" or \"Cubic\" (interpolating "
        "B-splines of the signal extended by Padding, default \"Fixed\"). Machine precision.",
        "{Antialiasing -> False, DataRange -> Automatic, Padding -> \"Fixed\", Resampling -> \"Linear\"}");
    symtab_add_builtin("WindowSequence", builtin_window_sequence);
    sig_setup("WindowSequence", 0,
        "WindowSequence[wspec, n] gives n samples of a window, symmetric (the filter-design "
        "convention); WindowSequence[wspec, n, \"Periodic\"] the periodic samples for DFT "
        "segments. wspec is a window function (HammingWindow, {TukeyWindow, a}, sampled at "
        "x = -1/2 + k/(n-1)) or a scipy/MATLAB window name: \"Hann\", \"Hamming\", "
        "\"Blackman\", \"BlackmanHarris\", \"Nuttall\", \"FlatTop\", \"Bartlett\", "
        "\"Triangular\", \"BartlettHann\", \"Bohman\", \"Parzen\", \"Cosine\", "
        "\"Lanczos\", \"Boxcar\", {\"Kaiser\", beta}, {\"Gaussian\", sigma}, "
        "{\"Tukey\", alpha}, {\"Exponential\", tau}, {\"GeneralHamming\", alpha}, "
        "{\"GeneralCosine\", {a0, a1, ...}}, {\"DolphChebyshev\", dB}, {\"Taylor\", nbar, sll}.",
        NULL);
    symtab_add_builtin("KaiserWindowParameters", builtin_kaiser_window_parameters);
    sig_setup("KaiserWindowParameters", 0,
        "KaiserWindowParameters[a, w] gives {n, beta}: the number of taps and the Kaiser shape "
        "of a windowed FIR filter with a dB of stopband attenuation and a transition width w "
        "(a fraction of the Nyquist frequency), as scipy.signal.kaiserord.", NULL);
    symtab_add_builtin("PeriodogramArray", builtin_periodogram_array);
    sig_setup("PeriodogramArray", 0,
        "PeriodogramArray[list] gives the squared magnitude of the Fourier transform of list. "
        "PeriodogramArray[list, n, d, w] averages it over the partitions of length n with offset d, "
        "each multiplied by the window w (a window function or a list of weights), scaled by "
        "n/Total[w^2]. Option FourierParameters (default {0, 1}). Machine precision.",
        "{FourierParameters -> {0, 1}}");
    symtab_add_builtin("SpectrogramArray", builtin_spectrogram_array);
    sig_setup("SpectrogramArray", 0,
        "SpectrogramArray[list, n, d, w] gives the Fourier transforms of the partitions of length n "
        "starting every d samples (Ceiling[Length[list]/d] of them, the last padded with the final "
        "sample), each multiplied by the window w. Defaults: n = 2^Round[Log2[Length[list]]/2 + 1], "
        "d = Round[n/3], FourierParameters -> {1, -1}. Machine precision.",
        "{FourierParameters -> {1, -1}}");
    symtab_add_builtin("CepstrumArray", builtin_cepstrum_array);
    sig_setup("CepstrumArray", 0,
        "CepstrumArray[list] gives the power cepstrum Abs[InverseFourier[Log[Abs[Fourier[list]]^2]]]^2 "
        "of list, with FourierParameters -> {1, -1}. Machine precision.",
        "{FourierParameters -> {1, -1}}");
    symtab_add_builtin("WelchSpectrum", builtin_welch_spectrum);
    sig_setup("WelchSpectrum", 0,
        "WelchSpectrum[x] gives {frequencies, power} by Welch's method: the average of the "
        "periodograms of overlapping windowed segments (scipy.signal.welch, MATLAB pwelch). Options "
        "SamplingFrequency (1), Window (\"Hann\"; any WindowSequence spec, periodic), "
        "SegmentLength (256 or the signal; All), Overlap (half a segment), FFTLength, Detrend "
        "(\"Constant\", \"Linear\", None), Scaling (\"Density\", \"Spectrum\"), OneSided, "
        "Average (\"Mean\", \"Median\"). SegmentLength -> All, Window -> \"Boxcar\" is "
        "scipy.signal.periodogram.",
        "{SamplingFrequency -> 1, Window -> \"Hann\", SegmentLength -> Automatic, Overlap -> Automatic, "
        "FFTLength -> Automatic, Detrend -> \"Constant\", Scaling -> \"Density\", OneSided -> Automatic, "
        "Average -> \"Mean\"}");
    symtab_add_builtin("FindPeaks", builtin_find_peaks);
    sig_setup("FindPeaks", 0,
        "FindPeaks[list] gives {{position, value}, ...} for the peaks of list that survive Gaussian "
        "blurring (scale space). FindPeaks[list, sigma, s, t] blurs at scale sigma (default 2/3), keeps "
        "peaks of sharpness (minus the second difference) at least s and of value at least t. A plateau "
        "reports its midpoint; the ends count (reflected). For scipy.signal.find_peaks and its selection "
        "options (Height, Threshold, Distance, Prominence, Width, PlateauSize) see SignalPeaks.",
        "{InterpolationOrder -> 1, Padding -> \"Reflected\"}");
    symtab_add_builtin("PeakDetect", builtin_peak_detect);
    sig_setup("PeakDetect", 0,
        "PeakDetect[list, sigma, s, t] gives 1 at the samples of the peaks FindPeaks[list, sigma, s, t] "
        "finds and 0 elsewhere.", "{Padding -> \"Reflected\"}");
    symtab_add_builtin("SignalPeaks", builtin_signal_peaks);
    sig_setup("SignalPeaks", 0,
        "SignalPeaks[x] gives {{position, value}, ...} for the interior local maxima of x, a plateau at "
        "its middle sample (scipy.signal.find_peaks). Options Height, Threshold, Distance, Prominence, "
        "Width, PlateauSize (each a minimum or {min, max}), WindowLength (for prominences) and "
        "RelativeHeight (the level of a width, 0.5). PeakProminences and PeakWidths measure given peaks; "
        "FindPeaks is the scale-space peak finder.",
        "{Height -> None, Threshold -> None, Distance -> None, Prominence -> None, Width -> None, "
        "PlateauSize -> None, WindowLength -> None, RelativeHeight -> 0.5}");
    symtab_add_builtin("PeakProminences", builtin_peak_prominences);
    sig_setup("PeakProminences", 0,
        "PeakProminences[x, peaks] gives {prominences, leftBases, rightBases} of the peaks at the given "
        "positions (scipy.signal.peak_prominences); PeakProminences[x, peaks, wlen] searches a window "
        "of wlen samples.", NULL);
    symtab_add_builtin("PeakWidths", builtin_peak_widths);
    sig_setup("PeakWidths", 0,
        "PeakWidths[x, peaks] gives {widths, heights, leftPositions, rightPositions} of the peaks at the "
        "given positions, measured at half their prominence (scipy.signal.peak_widths); "
        "PeakWidths[x, peaks, rel] at the fraction rel.", NULL);
    symtab_add_builtin("ShortTimeFourier", builtin_short_time_fourier);
    sig_setup("ShortTimeFourier", 0,
        "ShortTimeFourier[list, n, d, w] gives a ShortTimeFourierData object holding the short-time "
        "Fourier transform of list: the Fourier transforms of its windowed partitions of length n with "
        "offset d (SpectrogramArray[list, n, d, w]), with the properties \"Data\", "
        "\"PartitionSize\", \"PartitionOffset\", \"SmoothingWindow\", ... (obj[\"Properties\"]).",
        "{FourierParameters -> {1, -1}}");
    symtab_add_builtin("InverseShortTimeFourier", builtin_inverse_short_time_fourier);
    sig_setup("InverseShortTimeFourier", 0,
        "InverseShortTimeFourier[stfd] reconstructs a signal from a ShortTimeFourierData object by "
        "overlap-adding the inverse Fourier transforms of its partitions.", NULL);
    sig_stft_init();

    /* ---- LTI models (lti.c, src/internal/SignalLTI.m) ---- */
    symtab_add_builtin("TransferFunctionModel", builtin_transfer_function_model);
    sig_setup("TransferFunctionModel", 0,
        "TransferFunctionModel[expr, s] represents the transfer function expr of the complex variable s "
        "(a rational expression or a matrix of them); TransferFunctionModel[{num, den}, s] the matrix num/den; "
        "TransferFunctionModel[{z, p, k}, s, \"ZeroPoleGain\"] zeros, poles and gains; "
        "TransferFunctionModel[ssm] the transfer function of a StateSpaceModel. "
        "SamplingPeriod -> tau makes it a discrete-time model; tfm[x] evaluates it at x.",
        "{SamplingPeriod -> None}");
    symtab_add_builtin("StateSpaceModel", builtin_state_space_model);
    sig_setup("StateSpaceModel", 0,
        "StateSpaceModel[{a, b, c, d}] represents the system x' = a.x + b.u, y = c.x + d.u "
        "(x[k+1] = a.x[k] + b.u[k] with SamplingPeriod -> tau); StateSpaceModel[tfm] is the controllable "
        "realisation of a transfer function.",
        "{SamplingPeriod -> None}");
    symtab_add_builtin("TransferFunctionPoles", builtin_transfer_function_poles);
    sig_setup("TransferFunctionPoles", 0,
        "TransferFunctionPoles[sys] gives the poles of each entry of the transfer-function matrix of sys.", NULL);
    symtab_add_builtin("TransferFunctionZeros", builtin_transfer_function_zeros);
    sig_setup("TransferFunctionZeros", 0,
        "TransferFunctionZeros[sys] gives the zeros of each entry of the transfer-function matrix of sys.", NULL);
    symtab_add_builtin("ZeroPoleGain", builtin_zero_pole_gain);
    sig_setup("ZeroPoleGain", 0,
        "ZeroPoleGain[sys] gives {zeros, poles, gain} of a single-input single-output system, the gain being "
        "the ratio of the leading coefficients.", NULL);
    symtab_add_builtin("ToDiscreteTimeModel", builtin_to_discrete_time_model);
    sig_setup("ToDiscreteTimeModel", 0,
        "ToDiscreteTimeModel[sys, tau, z] gives a discrete-time model with sampling period tau that "
        "approximates the continuous-time model sys. Method -> \"BilinearTransform\" (default; "
        "{\"BilinearTransform\", \"CriticalFrequency\" -> w} prewarps), \"ZeroOrderHold\", "
        "\"FirstOrderHold\", \"ImpulseInvariant\", \"ForwardRectangularRule\", "
        "\"BackwardRectangularRule\" or \"ZeroPoleMapping\".",
        "{Method -> Automatic}");
    symtab_add_builtin("ToContinuousTimeModel", builtin_to_continuous_time_model);
    sig_setup("ToContinuousTimeModel", 0,
        "ToContinuousTimeModel[sys, s] gives the continuous-time model a discrete-time model sys "
        "approximates, by inverting \"BilinearTransform\" (default), \"ForwardRectangularRule\" or "
        "\"BackwardRectangularRule\".",
        "{Method -> Automatic}");
    symtab_add_builtin("FrequencyResponse", builtin_frequency_response);
    sig_setup("FrequencyResponse", 0,
        "FrequencyResponse[sys, {w1, w2, ...}] gives the frequency response of a single-input single-output "
        "system at the angular frequencies wi: H(I w) for a continuous-time model, H(E^(I w tau)) for a "
        "discrete-time one; FrequencyResponse[sys, n] samples n frequencies on [0, Pi/tau) (freqz).", NULL);
    symtab_add_builtin("GroupDelay", builtin_group_delay);
    sig_setup("GroupDelay", 0,
        "GroupDelay[sys, {w1, w2, ...}] gives the group delay -d arg H/dw of a single-input single-output "
        "system at the angular frequencies wi (in units of the sampling period's time unit); "
        "GroupDelay[sys, n] samples n frequencies on [0, Pi/tau).", NULL);
    symtab_add_builtin("OutputResponse", builtin_output_response);
    sig_setup("OutputResponse", 0,
        "OutputResponse[sys, {u1, u2, ...}] gives the output sequences of a discrete-time single-input "
        "system driven by the input sequence ui from rest.", NULL);
    sig_lti_init();

    /* ---- IIR design (iirdesign.c) and second-order sections (sos.c) ---- */
#define DESIGN_DOC(fam, extra) \
        fam "FilterModel[n] designs an analog lowpass " extra " filter of order n with a -3 dB cutoff " \
        "of 1; " fam "FilterModel[{n, wc}] puts the cutoff at wc; {\"Lowpass\" | \"Highpass\", n, wc} and " \
        "{\"Bandpass\" | \"Bandstop\", n, {w1, w2}} give the band types; {\"Lowpass\", {wp, ws}, {ap, as}}, " \
        "{\"Highpass\", {ws, wp}, {as, ap}}, {\"Bandpass\", {ws1, wp1, wp2, ws2}, {as, ap}} and " \
        "{\"Bandstop\", {wp1, ws1, ws2, wp2}, {ap, as}} choose the least order meeting the attenuations " \
        "(dB). A second argument names the variable. The result is a TransferFunctionModel."
    symtab_add_builtin("ButterworthFilterModel", builtin_butterworth_filter_model);
    sig_setup("ButterworthFilterModel", 0, DESIGN_DOC("Butterworth", "Butterworth"), NULL);
    symtab_add_builtin("Chebyshev1FilterModel", builtin_chebyshev1_filter_model);
    sig_setup("Chebyshev1FilterModel", 0, DESIGN_DOC("Chebyshev1", "Chebyshev type I (3.0103 dB ripple)"), NULL);
    symtab_add_builtin("Chebyshev2FilterModel", builtin_chebyshev2_filter_model);
    sig_setup("Chebyshev2FilterModel", 0, DESIGN_DOC("Chebyshev2",
        "Chebyshev type II (stopband gain 1 - 1/Sqrt[2])"), NULL);
    symtab_add_builtin("EllipticFilterModel", builtin_elliptic_filter_model);
    sig_setup("EllipticFilterModel", 0, DESIGN_DOC("Elliptic",
        "elliptic (3.0103 dB ripple, stopband gain 1 - 1/Sqrt[2])"), NULL);
    symtab_add_builtin("BesselFilterModel", builtin_bessel_filter_model);
    sig_setup("BesselFilterModel", 0, DESIGN_DOC("Bessel", "Bessel (maximally flat delay)"), NULL);
#undef DESIGN_DOC
    symtab_add_builtin("NotchFilterModel", builtin_notch_filter_model);
    sig_setup("NotchFilterModel", 0,
        "NotchFilterModel[{w0, Q}] gives the second-order digital notch filter at w0 radians per sample "
        "(0 < w0 < Pi) with quality factor Q (-3 dB bandwidth w0/Q), SamplingPeriod -> 1 (iirnotch).", NULL);
    symtab_add_builtin("PeakFilterModel", builtin_peak_filter_model);
    sig_setup("PeakFilterModel", 0,
        "PeakFilterModel[{w0, Q}] gives the second-order digital peak (resonator) filter at w0 radians per "
        "sample with quality factor Q, SamplingPeriod -> 1 (iirpeak).", NULL);
    symtab_add_builtin("CombFilterModel", builtin_comb_filter_model);
    sig_setup("CombFilterModel", 0,
        "CombFilterModel[{w0, Q}] gives the digital comb filter with notches at the multiples of w0 radians "
        "per sample (2 Pi/w0 an integer); CombFilterModel[{\"Peak\", w0, Q}] the peaking comb, with peaks at the "
        "odd multiples of w0/2 and zeros at the multiples of w0 (iircomb with pass_zero=False).", NULL);
    symtab_add_builtin("SecondOrderSections", NULL);
    sig_setup("SecondOrderSections", 0,
        "SecondOrderSections[m, SamplingPeriod -> tau] represents the cascade of the biquads in the rows "
        "{b0, b1, b2, a0, a1, a2} of m. RecurrenceFilter, ZeroPhaseFilter, FrequencyResponse, GroupDelay "
        "and TransferFunctionModel accept it.", NULL);
    symtab_add_builtin("ToSecondOrderSections", builtin_to_second_order_sections);
    sig_setup("ToSecondOrderSections", 0,
        "ToSecondOrderSections[sys] gives a discrete-time single-input single-output model as "
        "SecondOrderSections, pairing poles and zeros as scipy's zpk2sos.", NULL);
    symtab_add_builtin("Decimate", builtin_decimate);
    sig_setup("Decimate", 0,
        "Decimate[list, q] keeps every q-th sample after zero-phase anti-alias filtering with an order 8 "
        "Chebyshev type I filter (0.05 dB ripple, cutoff 0.8/q of Nyquist); Decimate[list, q, n] sets the "
        "order; Method -> \"FIR\" uses a Hamming-window FIR of order 20 q instead.",
        "{Method -> Automatic}");

    /* ---- FIR design and the band filters (firdesign.c) ---- */
#define BAND_DOC(h, what, fspec) \
        h "[data, " fspec "] applies a " what " filter to data with a windowed-sinc kernel, frequencies in " \
        "radians per sample (divided by SampleRate); " h "[data, " fspec ", n] uses n taps and " \
        h "[data, " fspec ", n, wfun] the window wfun (a window function or n values; default HammingWindow). " \
        "Padding -> \"Fixed\" (default), \"Reflected\", \"Periodic\", a constant or None. An array is " \
        "filtered along every level."
    symtab_add_builtin("LowpassFilter", builtin_lowpass_filter);
    sig_setup("LowpassFilter", 0, BAND_DOC("LowpassFilter", "lowpass", "wc"),
        "{Padding -> Automatic, SampleRate -> Automatic}");
    symtab_add_builtin("HighpassFilter", builtin_highpass_filter);
    sig_setup("HighpassFilter", 0, BAND_DOC("HighpassFilter", "highpass", "wc"),
        "{Padding -> Automatic, SampleRate -> Automatic}");
    symtab_add_builtin("BandpassFilter", builtin_bandpass_filter);
    sig_setup("BandpassFilter", 0, BAND_DOC("BandpassFilter", "bandpass", "{w1, w2}"),
        "{Padding -> Automatic, SampleRate -> Automatic}");
    symtab_add_builtin("BandstopFilter", builtin_bandstop_filter);
    sig_setup("BandstopFilter", 0, BAND_DOC("BandstopFilter", "bandstop", "{w1, w2}"),
        "{Padding -> Automatic, SampleRate -> Automatic}");
#undef BAND_DOC
    symtab_add_builtin("LeastSquaresFilterKernel", builtin_least_squares_filter_kernel);
    sig_setup("LeastSquaresFilterKernel", 0,
        "LeastSquaresFilterKernel[{\"Lowpass\" | \"Highpass\", wc}, n] and "
        "LeastSquaresFilterKernel[{\"Bandpass\" | \"Bandstop\", {w1, w2}}, n] give the length-n FIR kernel "
        "closest in least squares to the ideal response (the truncated ideal impulse response); "
        "LeastSquaresFilterKernel[{{{a1, b1}, ...}, {g1, ...}, {wt1, ...}}, n] the weighted least-squares "
        "multiband design (firls; n odd, a gain may be {start, end}). Frequencies in radians per sample.", NULL);
    symtab_add_builtin("EquirippleFilterKernel", builtin_equiripple_filter_kernel);
    sig_setup("EquirippleFilterKernel", 0,
        "EquirippleFilterKernel[{{{a1, b1}, ...}, {g1, ...}}, n] gives the length-n linear-phase FIR kernel "
        "minimising the maximum weighted error over the bands {ai, bi} (radians per sample) with gains gi "
        "(Parks-McClellan, remez); a third element {wt1, ...} weights the bands.", NULL);
    symtab_add_builtin("WindowedFilterKernel", builtin_windowed_filter_kernel);
    sig_setup("WindowedFilterKernel", 0,
        "WindowedFilterKernel[{\"Lowpass\" | \"Highpass\", wc} | {\"Bandpass\" | \"Bandstop\", {w1, w2}}, n, w] "
        "gives the length-n windowed-sinc FIR kernel scaled to unit gain in its passband (firwin); w is "
        "any WindowSequence specification (default \"Hamming\").", NULL);
    symtab_add_builtin("FrequencySamplingFilterKernel", builtin_frequency_sampling_filter_kernel);
    sig_setup("FrequencySamplingFilterKernel", 0,
        "FrequencySamplingFilterKernel[{{f1, ..., fk}, {g1, ..., gk}}, n, w] gives the length-n FIR kernel whose "
        "response interpolates the gains gi at the frequencies fi (0 = f1 <= ... <= fk = Pi, radians per "
        "sample), windowed by w (default \"Hamming\"; None for no window) (firwin2).", NULL);
    symtab_add_builtin("MinimumPhaseKernel", builtin_minimum_phase_kernel);
    sig_setup("MinimumPhaseKernel", 0,
        "MinimumPhaseKernel[h] converts the linear-phase FIR kernel h to a minimum-phase kernel of length "
        "Ceiling[Length[h]/2] whose magnitude response approximates the square root of h's "
        "(minimum_phase); Method -> \"Homomorphic\" (default) or \"Hilbert\".", "{Method -> Automatic}");

    /* ---- advanced spectral estimation (spectrum.c, spectral2.c) ---- */
    symtab_add_builtin("CrossSpectralDensity", builtin_cross_spectral_density);
    sig_setup("CrossSpectralDensity", 0,
        "CrossSpectralDensity[x, y, opts] gives {f, Pxy}, the frequencies and Welch's estimate of the cross "
        "power spectral density of x and y, Pxy = Mean[Conjugate[X] Y] over the windowed segments (csd, "
        "cpsd). The options of WelchSpectrum.",
        "{SamplingFrequency -> 1, Window -> \"Hann\", SegmentLength -> Automatic, Overlap -> Automatic, "
        "FFTLength -> Automatic, Detrend -> \"Constant\", Scaling -> \"Density\", OneSided -> Automatic, "
        "Average -> \"Mean\"}");
    symtab_add_builtin("SpectralCoherence", builtin_spectral_coherence);
    sig_setup("SpectralCoherence", 0,
        "SpectralCoherence[x, y, opts] gives {f, C}, the magnitude-squared coherence "
        "|Pxy|^2/(Pxx Pyy) of x and y from Welch estimates (coherence, mscohere).",
        "{SamplingFrequency -> 1, Window -> \"Hann\", SegmentLength -> Automatic, Overlap -> Automatic, "
        "FFTLength -> Automatic, Detrend -> \"Constant\"}");
    symtab_add_builtin("LombScarglePeriodogram", builtin_lomb_scargle_periodogram);
    sig_setup("LombScarglePeriodogram", 0,
        "LombScarglePeriodogram[t, y, w] gives the Lomb-Scargle periodogram of the samples y at the times t "
        "at the angular frequencies w (lombscargle, plomb). Normalization -> \"Power\" | \"Normalize\" | "
        "\"Amplitude\"; Weights -> list; FloatingMean -> True fits an offset at every frequency.",
        "{Normalization -> \"Power\", Weights -> Automatic, FloatingMean -> False}");
    symtab_add_builtin("SlepianSequences", builtin_slepian_sequences);
    sig_setup("SlepianSequences", 0,
        "SlepianSequences[n, nw, k] gives the k most concentrated length-n discrete prolate spheroidal "
        "(Slepian) sequences for the time-halfbandwidth product nw, as unit-energy rows (dpss); "
        "SlepianSequences[n, nw, k, \"Ratios\"] gives {tapers, concentration ratios}.", NULL);
    symtab_add_builtin("MultitaperSpectrum", builtin_multitaper_spectrum);
    sig_setup("MultitaperSpectrum", 0,
        "MultitaperSpectrum[x, nw] gives {f, P}, Thomson's multitaper estimate of the power spectral density "
        "of x with 2 nw - 1 Slepian tapers (pmtm). Method -> \"Adaptive\" | \"Eigenvalue\" | \"Unity\"; "
        "Tapers -> k; SamplingFrequency; FFTLength.",
        "{Method -> \"Adaptive\", Tapers -> Automatic, SamplingFrequency -> 1, FFTLength -> Automatic}");
    symtab_add_builtin("ComplexCepstrum", builtin_complex_cepstrum);
    sig_setup("ComplexCepstrum", 0,
        "ComplexCepstrum[x] gives {xhat, nd}: the complex cepstrum of x, computed from the unwrapped phase "
        "with the linear phase of nd samples of delay removed (cceps); ComplexCepstrum[x, n] uses n points.",
        NULL);
    symtab_add_builtin("InverseComplexCepstrum", builtin_inverse_complex_cepstrum);
    sig_setup("InverseComplexCepstrum", 0,
        "InverseComplexCepstrum[xhat, nd] inverts ComplexCepstrum (icceps).", NULL);

    /* ---- system identification (sysid.c) ---- */
    symtab_add_builtin("TransferFunctionResidues", builtin_transfer_function_residues);
    sig_setup("TransferFunctionResidues", 0,
        "TransferFunctionResidues[sys] gives {r, p, k}, the partial-fraction expansion of a single-input "
        "single-output model: residues r, poles p (repeated poles adjacent, in increasing powers) and the "
        "direct polynomial k (residue; residuez for a discrete model, in powers of 1/(1 - p z^-1)). "
        "TransferFunctionModel[{\"Residues\", r, p, k}, s] inverts it.", NULL);
    symtab_add_builtin("LevinsonDurbin", builtin_levinson_durbin);
    sig_setup("LevinsonDurbin", 0,
        "LevinsonDurbin[r, p] solves the order-p Yule-Walker equations of the autocorrelation r by the "
        "Levinson-Durbin recursion, giving {a, e, k}: the predictor {1, a1, ..., ap}, the prediction error "
        "and the reflection coefficients (levinson).", NULL);
    symtab_add_builtin("LinearPredictionCoefficients", builtin_linear_prediction_coefficients);
    sig_setup("LinearPredictionCoefficients", 0,
        "LinearPredictionCoefficients[x, p] gives {a, e}, the order-p linear predictor {1, a1, ..., ap} of x "
        "and its prediction error; Method -> \"Autocorrelation\" (lpc, aryule; default), \"Burg\" "
        "(arburg) or \"Covariance\" (arcov).", "{Method -> Automatic}");
    symtab_add_builtin("PronyFit", builtin_prony_fit);
    sig_setup("PronyFit", 0,
        "PronyFit[h, {nb, na}] gives the discrete-time TransferFunctionModel with numerator order nb and "
        "denominator order na whose impulse response fits h by Prony's method (prony); Method -> "
        "\"SteiglitzMcBride\" refines it by five Steiglitz-McBride iterations (stmcb).",
        "{Method -> Automatic}");
    symtab_add_builtin("FrequencyResponseFit", builtin_frequency_response_fit);
    sig_setup("FrequencyResponseFit", 0,
        "FrequencyResponseFit[{w, h}, {nb, na}] gives the discrete-time TransferFunctionModel whose "
        "frequency response best fits h at the frequencies w (radians per sample) in the equation-error "
        "sense (invfreqz); SamplingPeriod -> None fits a continuous-time model in s (invfreqs).",
        "{SamplingPeriod -> 1}");

    /* ---- B-spline filters (spline.c) ---- */
    symtab_add_builtin("SplineFilterCoefficients", builtin_spline_filter_coefficients);
    sig_setup("SplineFilterCoefficients", 0,
        "SplineFilterCoefficients[data, \"Cubic\" | \"Quadratic\"] gives the B-spline coefficients of a "
        "vector or matrix under mirror-symmetric boundary conditions (cspline1d, qspline1d, cspline2d, "
        "qspline2d); {\"Cubic\", lambda} smooths with the regularisation lambda.", NULL);
    symtab_add_builtin("SplineFilterEvaluate", builtin_spline_filter_evaluate);
    sig_setup("SplineFilterEvaluate", 0,
        "SplineFilterEvaluate[c, xs, \"Cubic\" | \"Quadratic\"] evaluates the spline with B-spline "
        "coefficients c at xs, mirrored outside the knots (cspline1d_eval, qspline1d_eval); "
        "{kind, dx, x0} places the knots at x0 + k dx.", NULL);
    symtab_add_builtin("SplineSmoothingFilter", builtin_spline_smoothing_filter);
    sig_setup("SplineSmoothingFilter", 0,
        "SplineSmoothingFilter[m, lambda] applies the smoothing cubic-spline filter with regularisation "
        "lambda (default 5) to a matrix (spline_filter).", NULL);
    symtab_add_builtin("SymmetricRecurrenceFilter", builtin_symmetric_recurrence_filter);
    sig_setup("SymmetricRecurrenceFilter", 0,
        "SymmetricRecurrenceFilter[x, {\"FirstOrder\", c0, z1}] filters x with the zero-phase cascade "
        "c0/((1 - z1 z^-1)(1 - z1 z)) and SymmetricRecurrenceFilter[x, {\"SecondOrder\", r, w}] with the "
        "second-order one of poles r E^(+-I w), under mirror-symmetric boundary conditions summed to "
        "Tolerance (symiirorder1, symiirorder2); a matrix is filtered along its rows.",
        "{Tolerance -> Automatic}");
    symtab_add_builtin("GaussianSpline", builtin_gaussian_spline);
    sig_setup("GaussianSpline", ATTR_LISTABLE | ATTR_NUMERICFUNCTION,
        "GaussianSpline[x, n] gives the Gaussian approximation Sqrt[6/((n + 1) Pi)] Exp[-6 x^2/(n + 1)] to "
        "the B-spline of order n (gauss_spline).", NULL);
    sig_spline_init();
}
