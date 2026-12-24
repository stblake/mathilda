/* spectrum.c — spectral estimation.
 *
 *   PeriodogramArray[x(, n(, d(, w)))]   (WL) the mean over the complete
 *       partitions of length n, offset d (Partition[x, n, d]), of the squared
 *       magnitude of the Fourier transform of the windowed partition, scaled
 *       so that a window changes the level by n / Total[w^2]:
 *           Mean_seg |Fourier[w seg, FourierParameters -> {a, b}]|^2 n / Sum w^2
 *       Defaults n = Length[x], d = n, w = 1, FourierParameters -> {0, 1}.
 *       (Read off WL: PeriodogramArray[x, 4, 2, {1., .5, .5, 1.}] is 19.3.)
 *   SpectrogramArray[x(, n(, d(, w)))]   (WL) the Fourier transforms of the
 *       windowed partitions of length n starting every d samples, Ceiling[
 *       Length[x]/d] of them, the last ones padded with the final sample;
 *       FourierParameters -> {1, -1}. Defaults n = 2^Round[Log2[Length[x]]/2
 *       + 1], d = Round[n/3] (both read off WL's own dimensions).
 *   CepstrumArray[x]                     (WL) the power cepstrum
 *       |InverseFourier[Log[|Fourier[x]|^2]]|^2, FourierParameters -> {1, -1}.
 *   WelchSpectrum[x, opts]   (new; scipy.signal.welch, MATLAB pwelch) {f, P}:
 *       the frequencies and the averaged modified periodogram, with scipy's
 *       defaults and scaling. Options SamplingFrequency (1), Window ("Hann",
 *       any WindowSequence spec, periodic), SegmentLength (Automatic: 256, or
 *       the whole signal when shorter; All), Overlap (Automatic: half a
 *       segment), FFTLength (Automatic: the segment length), Detrend
 *       ("Constant", "Linear", None), Scaling ("Density", "Spectrum"),
 *       OneSided (Automatic: True for real data), Average ("Mean", "Median").
 *       scipy.signal.periodogram is WelchSpectrum[x, SegmentLength -> All,
 *       Window -> "Boxcar"].
 *   CrossSpectralDensity[x, y, opts]   (new; scipy csd, MATLAB cpsd) {f, Pxy}
 *       with Pxy = mean conj(X) Y: a real and a complex vector; the shorter
 *       signal is zero-padded, as scipy. The options of WelchSpectrum.
 *   SpectralCoherence[x, y, opts]   (new; scipy coherence, MATLAB mscohere)
 *       {f, |Pxy|^2/(Pxx Pyy)}; the options of WelchSpectrum but Scaling,
 *       OneSided and Average.
 *
 * Machine precision; the batched real-to-complex transforms of sig_fft.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "options.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* FourierParameters -> {a, b}: integers here (b != 0). */
static bool parse_fp(const Expr* v, int64_t* a, int64_t* b) {
    if (!v) return true;
    Expr* own = NULL;
    const Expr* l = sig_list_view(v, &own);
    bool ok = is_list(l) && l->data.function.arg_count == 2
        && l->data.function.args[0]->type == EXPR_INTEGER
        && l->data.function.args[1]->type == EXPR_INTEGER
        && l->data.function.args[1]->data.integer != 0;
    if (ok) { *a = l->data.function.args[0]->data.integer; *b = l->data.function.args[1]->data.integer; }
    expr_free(own);
    return ok;
}

/* Window samples for a length-n partition: a list of n numbers, a WL window
 * head (or {head, a}) sampled at -1/2 + k/(n - 1), or any function applied
 * to those points. NULL w means "no window" (all ones). */
static bool window_weights(const Expr* w, int64_t n, double* out) {
    if (!w) { for (int64_t k = 0; k < n; k++) out[k] = 1.0; return true; }
    if (is_list(w) || w->type == EXPR_NDARRAY) {
        double* v; int64_t nv;
        if (!sig_vector_real(w, &v, &nv)) return false;
        bool ok = nv == n;
        if (ok) memcpy(out, v, (size_t)n * sizeof(double));
        free(v);
        return ok;
    }
    if (w->type == EXPR_SYMBOL) {
        bool hp;
        if (sig_window_known(w->data.symbol.name, &hp)) {
            for (int64_t k = 0; k < n; k++) {
                double x = (n == 1) ? 0.0 : -0.5 + (double)k / (double)(n - 1);
                if (!sig_window_eval(w->data.symbol.name, false, 0.0, x, &out[k])) return false;
            }
            return true;
        }
    }
    /* any other function: f[x] at the sample points */
    for (int64_t k = 0; k < n; k++) {
        double x = (n == 1) ? 0.0 : -0.5 + (double)k / (double)(n - 1);
        Expr* c = expr_new_function(expr_copy((Expr*)w), (Expr*[]){ expr_new_real(x) }, 1);
        Expr* r = eval_and_free(c);
        bool ok = sig_scalar_real(r, &out[k]);
        expr_free(r);
        if (!ok) return false;
    }
    return true;
}

/* Gather the DFT with exponent sign b (an integer) from the standard +1 / -1
 * transform: X_b[s] = X_sign(b)[(|b| s) mod n]. */
static void dft_b(double* buf, double* tmp, int64_t n, int64_t b) {
    int sign = b > 0 ? +1 : -1;
    sig_fft_c2c(buf, n, sign);
    int64_t ab = b > 0 ? b : -b;
    if (ab == 1) return;
    memcpy(tmp, buf, (size_t)n * 2 * sizeof(double));
    for (int64_t s = 0; s < n; s++) {
        int64_t g = (int64_t)(((uint64_t)(ab % n) * (uint64_t)s) % (uint64_t)n);
        buf[2*s] = tmp[2*g]; buf[2*s+1] = tmp[2*g+1];
    }
}

/* ---- PeriodogramArray ------------------------------------------------------ */

Expr* builtin_periodogram_array(Expr* res) {
    const Expr* fpopt = NULL;
    const OptEntry ents[1] = { { "FourierParameters", &fpopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "PeriodogramArray", ents, 1, &argc)) return NULL;
    if (argc < 1 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t fa = 0, fb = 1;
    if (!parse_fp(fpopt, &fa, &fb)) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t L = xb.n, n = L, d;
    if (argc >= 2) {
        if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 1) { sig_buf_free(&xb); return NULL; }
        n = A[1]->data.integer;
    }
    d = n;
    if (argc >= 3) {
        if (A[2]->type != EXPR_INTEGER || A[2]->data.integer < 1) { sig_buf_free(&xb); return NULL; }
        d = A[2]->data.integer;
    }
    double* w = malloc((size_t)n * sizeof(double));
    if (!window_weights(argc == 4 ? A[3] : NULL, n, w)) {
        if (argc == 4 && sig_is_concrete(A[3]))
            mth_message("PeriodogramArray", "win",
                        "The window must be a window function or a list of %lld weights.", (long long)n);
        free(w); sig_buf_free(&xb);
        return NULL;
    }
    int64_t nseg = (L >= n) ? (L - n) / d + 1 : 0;
    if (nseg == 0) {
        mth_message("PeriodogramArray", "part", "The partition length %lld exceeds the data length %lld.",
                    (long long)n, (long long)L);
        free(w); sig_buf_free(&xb);
        return NULL;
    }
    double s2 = 0.0;
    for (int64_t k = 0; k < n; k++) s2 += w[k] * w[k];
    double scale = pow((double)n, (double)(fa - 1)) * (double)n / s2;
    double* acc = calloc((size_t)n, sizeof(double));
    double* buf = sig_fft_alloc((size_t)n * 2);
    double* tmp = malloc((size_t)n * 2 * sizeof(double));
    for (int64_t sgi = 0; sgi < nseg; sgi++) {
        int64_t s0 = sgi * d;
        for (int64_t k = 0; k < n; k++) {
            double re = xb.cplx ? xb.data[2*(s0+k)] : xb.data[s0+k];
            double im = xb.cplx ? xb.data[2*(s0+k)+1] : 0.0;
            buf[2*k] = re * w[k]; buf[2*k+1] = im * w[k];
        }
        dft_b(buf, tmp, n, fb);
        for (int64_t k = 0; k < n; k++) acc[k] += buf[2*k] * buf[2*k] + buf[2*k+1] * buf[2*k+1];
    }
    for (int64_t k = 0; k < n; k++) acc[k] *= scale / (double)nseg;
    free(w); sig_fft_free(buf); free(tmp);
    Expr* r = sig_emit_vec(xb.like, n, acc, false);
    sig_buf_free(&xb);
    return r;
}

/* ---- SpectrogramArray ------------------------------------------------------- */

/* WL's Round: half to even. */
static int64_t round_even(double v) {
    double f = floor(v), r = v - f;
    if (r > 0.5) return (int64_t)f + 1;
    if (r < 0.5) return (int64_t)f;
    return ((int64_t)f % 2 == 0) ? (int64_t)f : (int64_t)f + 1;
}

Expr* builtin_spectrogram_array(Expr* res) {
    const Expr* fpopt = NULL;
    const OptEntry ents[1] = { { "FourierParameters", &fpopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "SpectrogramArray", ents, 1, &argc)) return NULL;
    if (argc < 1 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t fa = 1, fb = -1;
    if (!parse_fp(fpopt, &fa, &fb)) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t L = xb.n;
    int64_t n = (int64_t)1 << round_even(log2((double)L) / 2.0 + 1.0);
    if (argc >= 2) {
        if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 1) { sig_buf_free(&xb); return NULL; }
        n = A[1]->data.integer;
    }
    int64_t d = round_even((double)n / 3.0);
    if (d < 1) d = 1;
    if (argc >= 3) {
        if (A[2]->type != EXPR_INTEGER || A[2]->data.integer < 1) { sig_buf_free(&xb); return NULL; }
        d = A[2]->data.integer;
    }
    double* w = malloc((size_t)n * sizeof(double));
    if (!window_weights(argc == 4 ? A[3] : NULL, n, w)) {
        if (argc == 4 && sig_is_concrete(A[3]))
            mth_message("SpectrogramArray", "win",
                        "The window must be a window function or a list of %lld weights.", (long long)n);
        free(w); sig_buf_free(&xb);
        return NULL;
    }
    int64_t rows = (L + d - 1) / d;
    double scale = pow((double)n, -(1.0 - (double)fa) / 2.0);
    double* out = malloc((size_t)(rows * n) * 2 * sizeof(double));
    double* buf = sig_fft_alloc((size_t)n * 2);
    double* tmp = malloc((size_t)n * 2 * sizeof(double));
    for (int64_t r = 0; r < rows; r++) {
        for (int64_t k = 0; k < n; k++) {
            int64_t i = r * d + k;
            if (i > L - 1) i = L - 1;                /* pad with the final sample */
            double re = xb.cplx ? xb.data[2*i] : xb.data[i];
            double im = xb.cplx ? xb.data[2*i+1] : 0.0;
            buf[2*k] = re * w[k]; buf[2*k+1] = im * w[k];
        }
        dft_b(buf, tmp, n, fb);
        for (int64_t k = 0; k < n; k++) {
            out[2*(r*n + k)] = buf[2*k] * scale;
            out[2*(r*n + k) + 1] = buf[2*k+1] * scale;
        }
    }
    free(w); sig_fft_free(buf); free(tmp);
    int64_t dims[2] = { rows, n };
    Expr* rr = sig_emit(xb.like, 2, dims, out, true);
    sig_buf_free(&xb);
    return rr;
}

/* ---- CepstrumArray ------------------------------------------------------------ */

Expr* builtin_cepstrum_array(Expr* res) {
    const Expr* fpopt = NULL;
    const OptEntry ents[1] = { { "FourierParameters", &fpopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "CepstrumArray", ents, 1, &argc)) return NULL;
    if (argc != 1) return NULL;
    int64_t fa = 1, fb = -1;
    if (!parse_fp(fpopt, &fa, &fb)) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t n = xb.n;
    double* buf = sig_fft_alloc((size_t)n * 2);
    double* tmp = malloc((size_t)n * 2 * sizeof(double));
    for (int64_t k = 0; k < n; k++) {
        buf[2*k] = xb.cplx ? xb.data[2*k] : xb.data[k];
        buf[2*k+1] = xb.cplx ? xb.data[2*k+1] : 0.0;
    }
    dft_b(buf, tmp, n, fb);
    double fs = pow((double)n, -(1.0 - (double)fa) / 2.0);
    bool ok = true;
    for (int64_t k = 0; k < n; k++) {
        double p = (buf[2*k] * buf[2*k] + buf[2*k+1] * buf[2*k+1]) * fs * fs;
        if (!(p > 0.0)) { ok = false; break; }      /* Log of a zero bin */
        buf[2*k] = log(p); buf[2*k+1] = 0.0;
    }
    Expr* r = NULL;
    if (ok) {
        dft_b(buf, tmp, n, -fb);
        double is = pow((double)n, -(1.0 + (double)fa) / 2.0);
        double* out = malloc((size_t)n * sizeof(double));
        for (int64_t k = 0; k < n; k++) {
            double re = buf[2*k] * is, im = buf[2*k+1] * is;
            out[k] = re * re + im * im;
        }
        r = sig_emit_vec(xb.like, n, out, false);
    } else {
        mth_message("CepstrumArray", "zero", "The spectrum has a zero bin; its logarithm is not finite.");
    }
    sig_fft_free(buf); free(tmp);
    sig_buf_free(&xb);
    return r;
}

/* ---- WelchSpectrum -------------------------------------------------------------- */

/* A WindowSequence spec through the WindowSequence head itself (periodic). */
static bool welch_window(const Expr* spec, int64_t n, double* w) {
    Expr* call = expr_new_function(expr_new_symbol("WindowSequence"),
        (Expr*[]){ expr_copy((Expr*)spec), expr_new_integer(n), expr_new_string("Periodic") }, 3);
    Expr* r = eval_and_free(call);
    double* v = NULL; int64_t nv = 0;
    bool ok = sig_vector_real(r, &v, &nv) && nv == n;
    if (ok) memcpy(w, v, (size_t)n * sizeof(double));
    free(v);
    expr_free(r);
    return ok;
}

static int cmp_d(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

/* The Welch engine behind WelchSpectrum (mode 0: |X|^2), CrossSpectralDensity
 * (mode 1: conj(X) Y, scipy csd) and SpectralCoherence (mode 2:
 * |Pxy|^2 / (Pxx Pyy), scipy coherence). */
static Expr* welch_core(Expr* res, const char* head, int mode) {
    const Expr *o_fs = NULL, *o_win = NULL, *o_seg = NULL, *o_ov = NULL, *o_nfft = NULL,
               *o_dt = NULL, *o_sc = NULL, *o_one = NULL, *o_avg = NULL;
    const OptEntry ents[9] = {
        { "SamplingFrequency", &o_fs, NULL }, { "Window", &o_win, NULL },
        { "SegmentLength", &o_seg, NULL }, { "Overlap", &o_ov, NULL }, { "FFTLength", &o_nfft, NULL },
        { "Detrend", &o_dt, NULL }, { "Scaling", &o_sc, NULL }, { "OneSided", &o_one, NULL },
        { "Average", &o_avg, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, head, ents, mode == 2 ? 6 : 9, &argc)) return NULL;
    if (argc != (mode == 0 ? 1u : 2u)) return NULL;
    SigBuf xb, yb;
    memset(&yb, 0, sizeof yb);
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    if (mode > 0 && !sig_buf_ingest(res->data.function.args[1], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &yb)) {
        sig_buf_free(&xb);
        return NULL;
    }
    #define AUTO(o) (!(o) || ((o)->type == EXPR_SYMBOL && (o)->data.symbol.name == SYM_Automatic))
    #define BAD(name) do { mth_message(head, "optx", "Invalid setting for the option %s.", name); \
                           sig_buf_free(&xb); sig_buf_free(&yb); return NULL; } while (0)
    /* scipy pads the shorter of x and y with zeros */
    int64_t L = xb.n;
    if (mode > 0 && yb.n > L) L = yb.n;
    bool cplx = xb.cplx || (mode > 0 && yb.cplx);
    double fs = 1.0;
    if (!AUTO(o_fs) && (!sig_scalar_real(o_fs, &fs) || !(fs > 0.0))) BAD("SamplingFrequency");
    int64_t nps = L < 256 ? L : 256;
    if (!AUTO(o_seg)) {
        if (o_seg->type == EXPR_SYMBOL && o_seg->data.symbol.name == SYM_All) nps = L;
        else if (o_seg->type == EXPR_INTEGER && o_seg->data.integer >= 1) nps = o_seg->data.integer;
        else BAD("SegmentLength");
        if (nps > L) nps = L;
    }
    int64_t nov = nps / 2;
    if (o_seg && !AUTO(o_seg) && o_seg->type == EXPR_SYMBOL) nov = 0;
    if (!AUTO(o_ov)) {
        if (o_ov->type == EXPR_INTEGER && o_ov->data.integer >= 0 && o_ov->data.integer < nps) nov = o_ov->data.integer;
        else BAD("Overlap");
    }
    int64_t nfft = nps;
    if (!AUTO(o_nfft)) {
        if (o_nfft->type == EXPR_INTEGER && o_nfft->data.integer >= nps) nfft = o_nfft->data.integer;
        else BAD("FFTLength");
    }
    int dtk = 1;                                  /* 0 none, 1 constant, 2 linear */
    if (!AUTO(o_dt)) {
        if (o_dt->type == EXPR_SYMBOL && o_dt->data.symbol.name == SYM_None) dtk = 0;
        else if (o_dt->type == EXPR_STRING && strcmp(o_dt->data.string, "Constant") == 0) dtk = 1;
        else if (o_dt->type == EXPR_STRING && strcmp(o_dt->data.string, "Linear") == 0) dtk = 2;
        else BAD("Detrend");
    }
    bool density = true;
    if (mode != 2 && !AUTO(o_sc)) {
        if (o_sc->type == EXPR_STRING && strcmp(o_sc->data.string, "Density") == 0) density = true;
        else if (o_sc->type == EXPR_STRING && strcmp(o_sc->data.string, "Spectrum") == 0) density = false;
        else BAD("Scaling");
    }
    bool onesided = !cplx;
    if (mode != 2 && !AUTO(o_one)) {
        if (o_one->type == EXPR_SYMBOL && o_one->data.symbol.name == SYM_True) onesided = true;
        else if (o_one->type == EXPR_SYMBOL && o_one->data.symbol.name == SYM_False) onesided = false;
        else BAD("OneSided");
        if (onesided && cplx) BAD("OneSided");
    }
    bool median = false;
    if (mode != 2 && !AUTO(o_avg)) {
        if (o_avg->type == EXPR_STRING && strcmp(o_avg->data.string, "Mean") == 0) median = false;
        else if (o_avg->type == EXPR_STRING && strcmp(o_avg->data.string, "Median") == 0) median = true;
        else BAD("Average");
    }
    double* w = malloc((size_t)nps * sizeof(double));
    {
        Expr* dflt = NULL;
        const Expr* spec = o_win;
        if (AUTO(o_win)) { dflt = expr_new_string("Hann"); spec = dflt; }
        bool ok = welch_window(spec, nps, w);
        expr_free(dflt);
        if (!ok) { free(w); BAD("Window"); }
    }
    double sw = 0.0, sw2 = 0.0;
    for (int64_t k = 0; k < nps; k++) { sw += w[k]; sw2 += w[k] * w[k]; }
    double scale = density ? 1.0 / (fs * sw2) : 1.0 / (sw * sw);
    int64_t step = nps - nov;
    int64_t nseg = (L - nov) / step;
    int64_t nout = onesided ? nfft / 2 + 1 : nfft;
    int nsig = mode == 0 ? 1 : 2;
    double* seg[2];
    seg[0] = malloc((size_t)nfft * 2 * sizeof(double));
    seg[1] = malloc((size_t)nfft * 2 * sizeof(double));
    /* per segment: [0] the (cross) spectrum re, im; for coherence also Pxx, Pyy */
    int nacc = mode == 2 ? 4 : 2;
    double* all = calloc((size_t)(nseg * nout * nacc), sizeof(double));
    for (int64_t s = 0; s < nseg; s++) {
        int64_t s0 = s * step;
        for (int q = 0; q < nsig; q++) {
            const SigBuf* b = q == 0 ? &xb : &yb;
            double* g = seg[q];
            #define V(k, part) ((s0 + (k)) < b->n ? (b->cplx ? b->data[2*(s0+(k))+(part)] : ((part) ? 0.0 : b->data[s0+(k)])) : 0.0)
            for (int part = 0; part < 2; part++) {
                double mean = 0.0, slope = 0.0;
                if (dtk == 1) {
                    for (int64_t k = 0; k < nps; k++) mean += V(k, part);
                    mean /= (double)nps;
                } else if (dtk == 2 && nps > 1) {
                    double st = 0, sy = 0, stt = 0, sty = 0;
                    for (int64_t k = 0; k < nps; k++) {
                        double yv = V(k, part), t = (double)k;
                        st += t; sy += yv; stt += t * t; sty += t * yv;
                    }
                    double nn = (double)nps;
                    slope = (nn * sty - st * sy) / (nn * stt - st * st);
                    mean = (sy - slope * st) / nn;
                }
                for (int64_t k = 0; k < nps; k++) g[2*k+part] = (V(k, part) - (mean + slope * (double)k)) * w[k];
            }
            #undef V
            for (int64_t k = nps; k < nfft; k++) { g[2*k] = 0.0; g[2*k+1] = 0.0; }
            sig_fft_c2c(g, nfft, -1);
        }
        const double* X = seg[0];
        const double* Y = nsig == 2 ? seg[1] : seg[0];
        for (int64_t k = 0; k < nout; k++) {
            double m2 = (onesided && k > 0 && !(nfft % 2 == 0 && k == nfft / 2)) ? 2.0 : 1.0;
            double* a = all + (size_t)(s * nout + k) * (size_t)nacc;
            /* conj(X) Y */
            a[0] = (X[2*k] * Y[2*k] + X[2*k+1] * Y[2*k+1]) * scale * m2;
            a[1] = (X[2*k] * Y[2*k+1] - X[2*k+1] * Y[2*k]) * scale * m2;
            if (mode == 2) {
                a[2] = (X[2*k] * X[2*k] + X[2*k+1] * X[2*k+1]) * scale * m2;
                a[3] = (Y[2*k] * Y[2*k] + Y[2*k+1] * Y[2*k+1]) * scale * m2;
            }
        }
    }
    /* average over the segments */
    double* P = malloc((size_t)nout * (size_t)nacc * sizeof(double));
    if (!median) {
        for (int64_t k = 0; k < nout; k++)
            for (int j = 0; j < nacc; j++) {
                double acc = 0.0;
                for (int64_t s = 0; s < nseg; s++) acc += all[(size_t)(s * nout + k) * (size_t)nacc + (size_t)j];
                P[k * nacc + j] = acc / (double)nseg;
            }
    } else {
        /* scipy's _median_bias: 1 + sum_{i=1}^{(n-1)/2} (1/(2i+1) - 1/(2i));
         * complex: the medians of the real and imaginary parts */
        double bias = 1.0;
        for (int64_t i = 1; i <= (nseg - 1) / 2; i++)
            bias += 1.0 / (2.0 * (double)i + 1.0) - 1.0 / (2.0 * (double)i);
        double* col = malloc((size_t)nseg * sizeof(double));
        for (int64_t k = 0; k < nout; k++)
            for (int j = 0; j < nacc; j++) {
                for (int64_t s = 0; s < nseg; s++) col[s] = all[(size_t)(s * nout + k) * (size_t)nacc + (size_t)j];
                qsort(col, (size_t)nseg, sizeof(double), cmp_d);
                double med = (nseg % 2) ? col[nseg / 2] : 0.5 * (col[nseg / 2 - 1] + col[nseg / 2]);
                P[k * nacc + j] = med / bias;
            }
        free(col);
    }
    /* frequencies: rfftfreq (one-sided) or fftfreq order (two-sided) */
    double* f = malloc((size_t)nout * sizeof(double));
    for (int64_t k = 0; k < nout; k++) {
        int64_t kk = (!onesided && k >= (nfft + 1) / 2) ? k - nfft : k;
        f[k] = (double)kk * fs / (double)nfft;
    }
    Expr* r;
    if (mode == 1) {
        /* {f, Pxy}: a real and a complex vector */
        double* pc = malloc((size_t)(2 * nout) * sizeof(double));
        for (int64_t k = 0; k < nout; k++) { pc[2*k] = P[k * nacc]; pc[2*k+1] = P[k * nacc + 1]; }
        Expr* ef = sig_emit_vec(NULL, nout, f, false);
        Expr* ep = sig_emit_vec(NULL, nout, pc, true);
        r = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ ef, ep }, 2);
    } else {
        double* out = malloc((size_t)(2 * nout) * sizeof(double));
        memcpy(out, f, (size_t)nout * sizeof(double));
        for (int64_t k = 0; k < nout; k++) {
            if (mode == 0) out[nout + k] = P[k * nacc];
            else {
                double re = P[k * nacc], im = P[k * nacc + 1];
                out[nout + k] = (re * re + im * im) / (P[k * nacc + 2] * P[k * nacc + 3]);
            }
        }
        free(f);
        int64_t dims[2] = { 2, nout };
        r = sig_emit(xb.like, 2, dims, out, false);
    }
    free(P); free(all); free(seg[0]); free(seg[1]); free(w);
    sig_buf_free(&xb);
    sig_buf_free(&yb);
    return r;
    #undef AUTO
    #undef BAD
}

Expr* builtin_welch_spectrum(Expr* res)          { return welch_core(res, "WelchSpectrum", 0); }
Expr* builtin_cross_spectral_density(Expr* res)  { return welch_core(res, "CrossSpectralDensity", 1); }
Expr* builtin_spectral_coherence(Expr* res)      { return welch_core(res, "SpectralCoherence", 2); }
