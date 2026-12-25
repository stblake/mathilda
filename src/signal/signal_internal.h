/* signal_internal.h — declarations shared inside src/signal/: every builtin's
 * entry point, its Compile[] delegate, and the small adapters every head uses
 * (registration, padding, messages). Not part of the public API. */
#ifndef MATHILDA_SIGNAL_INTERNAL_H
#define MATHILDA_SIGNAL_INTERNAL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "expr.h"

/* True for an arbitrary-precision real leaf. EXPR_MPFR exists only in a
 * USE_MPFR build; without MPFR no such value can arise, so the test is false
 * and the arbitrary-precision branches it guards drop out. */
#ifdef USE_MPFR
#define SIG_IS_MPFR(e) ((e)->type == EXPR_MPFR)
#else
#define SIG_IS_MPFR(e) false
#endif

/* ---- registration (signal_common.c) ---------------------------------- */

/* Give a builtin (already registered by a literal symtab_add_builtin call,
 * which the audit tools scan for) its attributes (ATTR_* bits; Protected is
 * always added), its Information string, and -- when `opts` is non-NULL --
 * its Options[] defaults given as Mathilda source, e.g. "{Padding -> 0}". */
void sig_setup(const char* name, uint32_t attrs, const char* doc, const char* opts);

/* True when `e` holds no symbol (other than True/False/None/Automatic/I and
 * the numeric constants): a CONCRETE argument. A head messages an invalid
 * argument only when it is concrete; a symbolic one leaves the call
 * unevaluated silently, as an unknown value might yet be valid. */
bool sig_is_concrete(const Expr* e);

/* An expression as a freshly malloc'd InputForm string, for messages. */
char* sig_str(const Expr* e);

/* ---- padding (the ArrayPad vocabulary, used for a signal's history) --- */

typedef enum {
    SIG_PAD_CONST,      /* x[-k] = c                                   */
    SIG_PAD_FIXED,      /* x[-k] = x[0]           ("Fixed")            */
    SIG_PAD_PERIODIC,   /* x[-k] = x[L-k]         ("Periodic")         */
    SIG_PAD_REFLECTED,  /* x[-k] = x[k]           ("Reflected")        */
    SIG_PAD_REVERSED,   /* x[-k] = x[k-1]         ("Reversed")         */
    SIG_PAD_NONE        /* no history: outputs that need it are dropped */
} SigPadMode;

typedef struct {
    SigPadMode mode;
    double     cr, ci;  /* the constant, for SIG_PAD_CONST */
} SigPad;

/* Parse a Padding value. False for anything not in the vocabulary. */
bool sig_pad_parse(const Expr* v, SigPad* out);

/* The index into a line of length L that the history sample x[-k] (k >= 1)
 * reads under `mode` (FIXED / PERIODIC / REFLECTED / REVERSED); always in
 * [0, L). */
int64_t sig_pad_index(SigPadMode mode, int64_t k, int64_t L);

/* ---- filter coefficients ---------------------------------------------- */

/* Parse a filter given as RecurrenceFilter's coefficient pair {alpha, beta}
 * (denominator first; either may be a List, a packed List or an NDArray row,
 * and the pair may arrive auto-packed as one 2 x k array) into *f.
 * Returns 1 on success; 0 when the coefficients are symbolic (the caller
 * leaves the call unevaluated, silently); -1 after emitting `head`::coeff for
 * a malformed pair (not two non-empty vectors, or alpha0 == 0). A
 * TransferFunctionModel is not handled here yet (returns 0). */
#include "sig_iir.h"
int sig_parse_filter(const char* head, const Expr* C, SigLFilter* f);

/* ---- builtins ---------------------------------------------------------- */

Expr* builtin_recurrence_filter(Expr* res);
Expr* builtin_zero_phase_filter(Expr* res);
Expr* builtin_downsample(Expr* res);
Expr* builtin_upsample(Expr* res);
Expr* builtin_polyphase_filter(Expr* res);
Expr* builtin_rational_resample(Expr* res);
Expr* builtin_fourier_resample(Expr* res);
Expr* builtin_wiener_filter(Expr* res);
Expr* builtin_analytic_signal(Expr* res);
Expr* builtin_phase_unwrap(Expr* res);
Expr* builtin_chirp_z_transform(Expr* res);
Expr* builtin_detrend(Expr* res);
Expr* builtin_polynomial_deconvolve(Expr* res);
Expr* builtin_covariance_function(Expr* res);
Expr* builtin_correlation_function(Expr* res);
Expr* builtin_absolute_correlation_function(Expr* res);
Expr* builtin_savitzky_golay_matrix(Expr* res);
Expr* builtin_savitzky_golay_filter(Expr* res);
Expr* builtin_array_resample(Expr* res);

/* windows.c: the window heads (registered by sig_windows_init) and the
 * helpers WindowSequence and the spectral heads evaluate them through. */
void sig_windows_init(void);
Expr* builtin_window_sequence(Expr* res);
Expr* builtin_kaiser_window_parameters(Expr* res);
void sig_waveforms_init(void);
Expr* builtin_square_wave(Expr* res);
Expr* builtin_sawtooth_wave(Expr* res);
Expr* builtin_triangle_wave(Expr* res);
Expr* builtin_chirp_signal(Expr* res);
Expr* builtin_gaussian_pulse(Expr* res);

/* Compile[] scalar lowering of ChirpSignal / GaussianPulse (OP_KERNN, see
 * compile_ndfnv.c). A planner reads a call whose arguments are evaluated
 * (a run-time argument holds a placeholder), fills the kernel's operand run
 * and, per slot, the argument that supplies it at run time (-1: a constant);
 * it returns the run length, or -1 where the builtin declines (with its
 * message). The kernels evaluate through the builtin's own value functions. */
int  sig_chirp_run(Expr* call, double* run, signed char* slot_arg);
bool sig_chirp_kernn(const double* re, const double* im, size_t n, double* o, double* oi);
int  sig_gausspulse_run(Expr* call, double* run, signed char* slot_arg);
bool sig_gausspulse_kernn(const double* re, const double* im, size_t n, double* o, double* oi);
Expr* builtin_periodogram_array(Expr* res);
Expr* builtin_spectrogram_array(Expr* res);
Expr* builtin_cepstrum_array(Expr* res);
Expr* builtin_welch_spectrum(Expr* res);
Expr* builtin_find_peaks(Expr* res);
Expr* builtin_peak_detect(Expr* res);
Expr* builtin_signal_peaks(Expr* res);
Expr* builtin_peak_prominences(Expr* res);
Expr* builtin_peak_widths(Expr* res);
Expr* builtin_short_time_fourier(Expr* res);
Expr* builtin_inverse_short_time_fourier(Expr* res);
void sig_stft_init(void);
Expr* builtin_transfer_function_model(Expr* res);
Expr* builtin_state_space_model(Expr* res);
Expr* builtin_transfer_function_poles(Expr* res);
Expr* builtin_transfer_function_zeros(Expr* res);
Expr* builtin_zero_pole_gain(Expr* res);
Expr* builtin_to_discrete_time_model(Expr* res);
Expr* builtin_to_continuous_time_model(Expr* res);
Expr* builtin_frequency_response(Expr* res);
Expr* builtin_group_delay(Expr* res);
Expr* builtin_output_response(Expr* res);
Expr* sig_lti_filter_pair(const Expr* model);
void sig_lti_init(void);
Expr* builtin_butterworth_filter_model(Expr* res);
Expr* builtin_chebyshev1_filter_model(Expr* res);
Expr* builtin_chebyshev2_filter_model(Expr* res);
Expr* builtin_elliptic_filter_model(Expr* res);
Expr* builtin_bessel_filter_model(Expr* res);
Expr* builtin_notch_filter_model(Expr* res);
Expr* builtin_peak_filter_model(Expr* res);
Expr* builtin_comb_filter_model(Expr* res);
Expr* builtin_to_second_order_sections(Expr* res);
Expr* builtin_decimate(Expr* res);
Expr* builtin_lowpass_filter(Expr* res);
Expr* builtin_highpass_filter(Expr* res);
Expr* builtin_bandpass_filter(Expr* res);
Expr* builtin_bandstop_filter(Expr* res);
Expr* builtin_least_squares_filter_kernel(Expr* res);
Expr* builtin_equiripple_filter_kernel(Expr* res);
Expr* builtin_windowed_filter_kernel(Expr* res);
Expr* builtin_frequency_sampling_filter_kernel(Expr* res);
Expr* builtin_minimum_phase_kernel(Expr* res);
Expr* builtin_cross_spectral_density(Expr* res);
Expr* builtin_spectral_coherence(Expr* res);
Expr* builtin_lomb_scargle_periodogram(Expr* res);
Expr* builtin_slepian_sequences(Expr* res);
Expr* builtin_multitaper_spectrum(Expr* res);
Expr* builtin_complex_cepstrum(Expr* res);
Expr* builtin_inverse_complex_cepstrum(Expr* res);
Expr* builtin_transfer_function_residues(Expr* res);
Expr* builtin_levinson_durbin(Expr* res);
Expr* builtin_linear_prediction_coefficients(Expr* res);
Expr* builtin_prony_fit(Expr* res);
Expr* builtin_frequency_response_fit(Expr* res);
Expr* builtin_spline_filter_coefficients(Expr* res);
Expr* builtin_spline_filter_evaluate(Expr* res);
Expr* builtin_spline_smoothing_filter(Expr* res);
Expr* builtin_symmetric_recurrence_filter(Expr* res);
Expr* builtin_gaussian_spline(Expr* res);
void sig_spline_init(void);
Expr* sig_median_filter_delegate(Expr* res);
Expr* sig_mean_filter_delegate(Expr* res);
/* SecondOrderSections[m, opts] handling (sos.c) */
bool  sig_is_sos(const Expr* e);
bool  sig_sos_parse(const Expr* e, double** sos, int64_t* nsec, double* tau);
Expr* sig_sos_to_tf(const Expr* sos);
Expr* sig_sos_recurrence(Expr* res, size_t argc);
Expr* sig_sos_zero_phase(Expr* res, size_t argc, const Expr* padopt, const Expr* sizeopt);
/* scipy sosfiltfilt of one line in place, odd padding of `edge` samples, zi the
 * unit steady state (sig_sosfilt_zi). */
bool  sig_sosfiltfilt_line(const double* sos, int64_t ns, const double* zi, int64_t edge,
                           double* x, int64_t n, ptrdiff_t stride);
/* A SISO model's machine coefficients (descending, real; lti.c) and sampling
 * period (0: continuous). */
bool  sig_lti_coefficients(const Expr* sys, double** b, int64_t* nb, double** a, int64_t* na, double* tau);
bool  sig_lti_num_sos(const Expr* sys, double** sos, int64_t* ns, double* tau);
/* acc[h] = sum_t d[t + h] d[t], h = 0..hmax (unnormalised): blocked BLAS dot
 * products, the autocorrelation behind CorrelationFunction & co and lpc. */
void  sig_autocorr(const double* d, int64_t n, int64_t hmax, double* acc);
bool sig_window_eval(const char* name, bool have_param, double a, double x, double* out);
bool sig_window_known(const char* name, bool* has_param);

#endif /* MATHILDA_SIGNAL_INTERNAL_H */
