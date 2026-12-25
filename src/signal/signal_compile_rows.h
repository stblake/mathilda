/* signal_compile_rows.h — the signal heads' rows of the A_NDFNV table.
 *
 * Included INSIDE the ND_FNVS initialiser in src/compile/compile_ndfnv.c (with
 * SIGNAL_NDFNV_ROWS defined), so the signal subsystem owns its Compile[]
 * lowering next to its delegates instead of growing the compiler's own
 * table. One row per call shape; see NdFnVSpec in compile_internal.h for the
 * `sig` letters. Every delegate is declared in signal_internal.h, borrows the
 * rebuilt call, and returns a fresh NDArray of the promised dtype or declines.
 */
#ifdef SIGNAL_NDFNV_ROWS
    /* RecurrenceFilter[{a, b}, x], with initial outputs and/or a Padding rule.
     * Rank 1 or 2 data (a matrix is filtered along both levels); complex when
     * any operand is ('W': an all-integer call widens to Real). A complex
     * Padding constant over real operands makes the interpreter's answer
     * complex, which the VM's dtype check turns into a decline. */
    { "RecurrenceFilter", "Pv",   builtin_recurrence_filter, 'W', 0, 1, 0 },
    { "RecurrenceFilter", "Pva",  builtin_recurrence_filter, 'W', 0, 1, 0 },
    { "RecurrenceFilter", "Pvk",  builtin_recurrence_filter, 'W', 0, 1, 0 },
    { "RecurrenceFilter", "Pvak", builtin_recurrence_filter, 'W', 0, 1, 0 },
    /* ZeroPhaseFilter[{a, b}, x] with up to three option rules. */
    { "ZeroPhaseFilter", "Pv",    builtin_zero_phase_filter, 'W', 0, 1, 0 },
    { "ZeroPhaseFilter", "Pvk",   builtin_zero_phase_filter, 'W', 0, 1, 0 },
    { "ZeroPhaseFilter", "Pvkk",  builtin_zero_phase_filter, 'W', 0, 1, 0 },
    { "ZeroPhaseFilter", "Pvkkk", builtin_zero_phase_filter, 'W', 0, 1, 0 },
    /* Rate changes. Downsample / Upsample keep the element type (an int64
     * array stays exact); the numeric resamplers widen to Real. */
    { "Downsample",       "vi",   builtin_downsample,         'S', 0, 0, 0 },
    { "Downsample",       "vii",  builtin_downsample,         'S', 0, 0, 0 },
    { "Downsample",       "vk",   builtin_downsample,         'S', 0, 0, 0 },
    { "Downsample",       "vkk",  builtin_downsample,         'S', 0, 0, 0 },
    { "Upsample",         "vi",   builtin_upsample,           'S', 0, 0, 0 },
    { "Upsample",         "vii",  builtin_upsample,           'S', 0, 0, 0 },
    { "Upsample",         "vk",   builtin_upsample,           'S', 0, 0, 0 },
    { "Upsample",         "vkk",  builtin_upsample,           'S', 0, 0, 0 },
    { "PolyphaseFilter",  "avk",  builtin_polyphase_filter,   'W', 0, 1, 0 },
    /* A literal kernel the array lowering cannot type, {0.5, 1, 0.5} (a List
     * literal of mixed machine types stays mixed in the interpreter, so it is
     * no compiled vector): handed to the delegate as the interpreter sees it,
     * as RecurrenceFilter's literal coefficient pair ("kv") is. */
    { "PolyphaseFilter",  "kvk",  builtin_polyphase_filter,   'W', 0, 1, 0 },
    { "RationalResample", "vk",   builtin_rational_resample,  'W', 0, 0, 0 },
    { "FourierResample",  "vi",   builtin_fourier_resample,   'W', 0, 0, 0 },
    /* MedianFilter / MeanFilter on data (the shrinking window) */
    { "MedianFilter",     "vi",   sig_median_filter_delegate, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "MedianFilter",     "vk",   sig_median_filter_delegate, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "MeanFilter",       "vi",   sig_mean_filter_delegate,   'W', 0, 0, NDF_INT | NDF_REAL },
    { "MeanFilter",       "vk",   sig_mean_filter_delegate,   'W', 0, 0, NDF_INT | NDF_REAL },
    { "WienerFilter",     "vi",   builtin_wiener_filter,      'W', 0, 0, NDF_INT | NDF_REAL },
    { "WienerFilter",     "vir",  builtin_wiener_filter,      'W', 0, 0, NDF_INT | NDF_REAL },
    /* Spectral utilities and trends. */
    { "AnalyticSignal",   "v",    builtin_analytic_signal,    'C', 0, 0, NDF_INT | NDF_REAL },
    { "AnalyticSignal",   "vi",   builtin_analytic_signal,    'C', 0, 0, NDF_INT | NDF_REAL },
    { "PhaseUnwrap",      "v",    builtin_phase_unwrap,       'W', 0, 0, NDF_INT | NDF_REAL },
    { "PhaseUnwrap",      "vr",   builtin_phase_unwrap,       'W', 0, 0, NDF_INT | NDF_REAL },
    { "ChirpZTransform",  "v",    builtin_chirp_z_transform,  'C', 0, 0, 0 },
    { "ChirpZTransform",  "vi",   builtin_chirp_z_transform,  'C', 0, 0, 0 },
    { "ChirpZTransform",  "vik",  builtin_chirp_z_transform,  'C', 0, 0, 0 },
    { "ChirpZTransform",  "vikk", builtin_chirp_z_transform,  'C', 0, 0, 0 },
    { "Detrend",          "v",    builtin_detrend,            'W', 0, 0, NDF_INT | NDF_REAL },
    { "Detrend",          "vi",   builtin_detrend,            'W', 0, 0, NDF_INT | NDF_REAL },
    { "Detrend",          "vik",  builtin_detrend,            'W', 0, 0, NDF_INT | NDF_REAL },
    /* lag lists only: a single lag answers a scalar, which is a decline here */
    { "CovarianceFunction",          "ak", builtin_covariance_function,           'R', 1, 0, NDF_INT | NDF_REAL },
    { "CorrelationFunction",         "ak", builtin_correlation_function,          'R', 1, 0, NDF_INT | NDF_REAL },
    { "AbsoluteCorrelationFunction", "ak", builtin_absolute_correlation_function, 'R', 1, 0, NDF_INT | NDF_REAL },
    { "SavitzkyGolayFilter", "vii",   builtin_savitzky_golay_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SavitzkyGolayFilter", "viii",  builtin_savitzky_golay_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SavitzkyGolayFilter", "viik",  builtin_savitzky_golay_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SavitzkyGolayFilter", "viiik", builtin_savitzky_golay_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "ArrayResample",    "vi",   builtin_array_resample,     'W', 0, 0, 0 },
    { "ArrayResample",    "vik",  builtin_array_resample,     'W', 0, 0, 0 },
    { "ArrayResample",    "vk",   builtin_array_resample,     'W', 0, 0, 0 },
    { "ArrayResample",    "vkk",  builtin_array_resample,     'W', 0, 0, 0 },
    /* WindowSequence: a producer; its spec and convention are literals. */
    { "WindowSequence",   "ki",   builtin_window_sequence,    'R', 1, -1, 0 },
    { "WindowSequence",   "kik",  builtin_window_sequence,    'R', 1, -1, 0 },
    /* Swept signals over a time vector (the sweep and options are literals). */
    { "ChirpSignal",      "vk",   builtin_chirp_signal,       'R', 0, 0, NDF_INT | NDF_REAL },
    { "ChirpSignal",      "vkk",  builtin_chirp_signal,       'R', 0, 0, NDF_INT | NDF_REAL },
    { "ChirpSignal",      "vkkk", builtin_chirp_signal,       'R', 0, 0, NDF_INT | NDF_REAL },
    { "GaussianPulse",    "vrr",  builtin_gaussian_pulse,     'R', 0, 0, NDF_INT | NDF_REAL },
    { "GaussianPulse",    "vrrk", builtin_gaussian_pulse,     'R', 0, 0, NDF_INT | NDF_REAL },
    { "SquareWave",       "kv",   builtin_square_wave,        'R', 0, 1, NDF_INT | NDF_REAL },
    { "SawtoothWave",     "kv",   builtin_sawtooth_wave,      'R', 0, 1, NDF_INT | NDF_REAL },
    { "TriangleWave",     "kv",   builtin_triangle_wave,      'R', 0, 1, NDF_INT | NDF_REAL },
    /* Spectral estimation. */
    { "PeriodogramArray", "v",    builtin_periodogram_array,  'R', 1, -1, 0 },
    { "PeriodogramArray", "vi",   builtin_periodogram_array,  'R', 1, -1, 0 },
    { "PeriodogramArray", "vii",  builtin_periodogram_array,  'R', 1, -1, 0 },
    { "PeriodogramArray", "viik", builtin_periodogram_array,  'R', 1, -1, 0 },
    { "PeriodogramArray", "viia", builtin_periodogram_array,  'R', 1, -1, 0 },
    { "SpectrogramArray", "v",    builtin_spectrogram_array,  'C', 2, -1, 0 },
    { "SpectrogramArray", "vi",   builtin_spectrogram_array,  'C', 2, -1, 0 },
    { "SpectrogramArray", "vii",  builtin_spectrogram_array,  'C', 2, -1, 0 },
    { "SpectrogramArray", "viik", builtin_spectrogram_array,  'C', 2, -1, 0 },
    { "SpectrogramArray", "viia", builtin_spectrogram_array,  'C', 2, -1, 0 },
    { "CepstrumArray",    "v",    builtin_cepstrum_array,     'R', 1, -1, 0 },
    { "WelchSpectrum",    "v",    builtin_welch_spectrum,     'R', 2, -1, 0 },
    { "WelchSpectrum",    "vk",   builtin_welch_spectrum,     'R', 2, -1, 0 },
    { "WelchSpectrum",    "vkk",  builtin_welch_spectrum,     'R', 2, -1, 0 },
    { "WelchSpectrum",    "vkkk", builtin_welch_spectrum,     'R', 2, -1, 0 },
    /* Peaks: PeakDetect is an int64 indicator; PeakWidths a 4 x m real matrix.
     * FindPeaks / SignalPeaks / PeakProminences answer lists mixing exact
     * positions with values -- no tensor (EXEMPT in compile_coverage.py). */
    { "PeakDetect",       "v",    builtin_peak_detect,        'I', 1, -1, NDF_INT | NDF_REAL },
    { "PeakDetect",       "vr",   builtin_peak_detect,        'I', 1, -1, NDF_INT | NDF_REAL },
    { "PeakDetect",       "vrr",  builtin_peak_detect,        'I', 1, -1, NDF_INT | NDF_REAL },
    { "PeakDetect",       "vrrr", builtin_peak_detect,        'I', 1, -1, NDF_INT | NDF_REAL },
    /* LTI analysis: the model is a compile-time literal. */
    { "FrequencyResponse", "ka",  builtin_frequency_response, 'C', 1, -1, NDF_INT | NDF_REAL },
    { "FrequencyResponse", "ki",  builtin_frequency_response, 'C', 1, -1, 0 },
    { "GroupDelay",        "ka",  builtin_group_delay,        'R', 1, -1, NDF_INT | NDF_REAL },
    { "GroupDelay",        "ki",  builtin_group_delay,        'R', 1, -1, 0 },
    { "OutputResponse",    "ka",  builtin_output_response,    'W', 2, 1, 0 },
    /* FIR design: the band filters (frequency, length, window and
     * options as literals or scalars) and the minimum-phase conversion. */
    { "LowpassFilter",     "vr",   builtin_lowpass_filter,     'W', 0, 0, 0 },
    { "LowpassFilter",     "vri",  builtin_lowpass_filter,     'W', 0, 0, 0 },
    { "LowpassFilter",     "vrk",  builtin_lowpass_filter,     'W', 0, 0, 0 },
    { "LowpassFilter",     "vrik", builtin_lowpass_filter,     'W', 0, 0, 0 },
    { "HighpassFilter",    "vr",   builtin_highpass_filter,    'W', 0, 0, 0 },
    { "HighpassFilter",    "vri",  builtin_highpass_filter,    'W', 0, 0, 0 },
    { "HighpassFilter",    "vrk",  builtin_highpass_filter,    'W', 0, 0, 0 },
    { "HighpassFilter",    "vrik", builtin_highpass_filter,    'W', 0, 0, 0 },
    { "BandpassFilter",    "vk",   builtin_bandpass_filter,    'W', 0, 0, 0 },
    { "BandpassFilter",    "vki",  builtin_bandpass_filter,    'W', 0, 0, 0 },
    { "BandpassFilter",    "vkk",  builtin_bandpass_filter,    'W', 0, 0, 0 },
    { "BandpassFilter",    "vkik", builtin_bandpass_filter,    'W', 0, 0, 0 },
    { "BandstopFilter",    "vk",   builtin_bandstop_filter,    'W', 0, 0, 0 },
    { "BandstopFilter",    "vki",  builtin_bandstop_filter,    'W', 0, 0, 0 },
    { "BandstopFilter",    "vkk",  builtin_bandstop_filter,    'W', 0, 0, 0 },
    { "BandstopFilter",    "vkik", builtin_bandstop_filter,    'W', 0, 0, 0 },
    { "MinimumPhaseKernel", "a",   builtin_minimum_phase_kernel, 'R', 1, -1, NDF_INT | NDF_REAL },
    { "MinimumPhaseKernel", "ak",  builtin_minimum_phase_kernel, 'R', 1, -1, NDF_INT | NDF_REAL },
    /* advanced spectral: {f, C} is 2 x n real; Lomb-Scargle a vector */
    { "SpectralCoherence", "vv",   builtin_spectral_coherence, 'R', 2, -1, NDF_INT | NDF_REAL },
    { "SpectralCoherence", "vvk",  builtin_spectral_coherence, 'R', 2, -1, NDF_INT | NDF_REAL },
    { "SpectralCoherence", "vvkk", builtin_spectral_coherence, 'R', 2, -1, NDF_INT | NDF_REAL },
    { "LombScarglePeriodogram", "aaa",  builtin_lomb_scargle_periodogram, 'R', 1, 2, NDF_INT | NDF_REAL },
    { "LombScarglePeriodogram", "aaak", builtin_lomb_scargle_periodogram, 'R', 1, 2, NDF_INT | NDF_REAL },
    { "MultitaperSpectrum", "vr",  builtin_multitaper_spectrum, 'R', 2, -1, NDF_INT | NDF_REAL },
    { "MultitaperSpectrum", "vrk", builtin_multitaper_spectrum, 'R', 2, -1, NDF_INT | NDF_REAL },
    { "MultitaperSpectrum", "vrkk", builtin_multitaper_spectrum, 'R', 2, -1, NDF_INT | NDF_REAL },
    { "InverseComplexCepstrum", "ai", builtin_inverse_complex_cepstrum, 'R', 1, 0, NDF_INT | NDF_REAL },
    /* spline filters */
    { "SplineFilterCoefficients", "vk",  builtin_spline_filter_coefficients, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SplineFilterEvaluate",  "aak", builtin_spline_filter_evaluate,  'R', 1, 1, NDF_INT | NDF_REAL },
    { "SplineSmoothingFilter", "m",   builtin_spline_smoothing_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SplineSmoothingFilter", "mr",  builtin_spline_smoothing_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SymmetricRecurrenceFilter", "vk",  builtin_symmetric_recurrence_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "SymmetricRecurrenceFilter", "vkk", builtin_symmetric_recurrence_filter, 'W', 0, 0, NDF_INT | NDF_REAL },
    { "Decimate",          "vi",  builtin_decimate,           'W', 0, 0, 0 },
    { "Decimate",          "vii", builtin_decimate,           'W', 0, 0, 0 },
    { "Decimate",          "vik", builtin_decimate,           'W', 0, 0, 0 },
    { "RecurrenceFilter",  "kv",  builtin_recurrence_filter,  'W', 0, 1, 0 },
    { "ZeroPhaseFilter",   "kv",  builtin_zero_phase_filter,  'W', 0, 1, 0 },
    { "PeakWidths",       "aa",   builtin_peak_widths,        'R', 2, -1, NDF_INT | NDF_REAL },
    { "PeakWidths",       "aar",  builtin_peak_widths,        'R', 2, -1, NDF_INT | NDF_REAL },
#endif

/* Scalar rows (SIGNAL_PKERN_ROWS): a call whose data argument is a machine
 * scalar lowers to OP_KERNN over the operand run its planner builds (see
 * signal_internal.h). Fields: head, argument count range, the arguments that
 * may be run-time scalars (a bit mask, bit 0 = the first), planner, kernel.
 * Every other argument must be a compile-time literal. */
#ifdef SIGNAL_PKERN_ROWS
    { "ChirpSignal",   2, 5, 0x1u, sig_chirp_run,      sig_chirp_kernn },
    { "GaussianPulse", 3, 5, 0x7u, sig_gausspulse_run, sig_gausspulse_kernn },
#endif
