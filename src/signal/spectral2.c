/* spectral2.c — advanced spectral estimation.
 *
 *   LombScarglePeriodogram[t, y, w, opts]   (new; scipy lombscargle, MATLAB plomb)
 *       the generalised Lomb-Scargle periodogram of the samples y at the
 *       (irregular) times t, at the angular frequencies w. Normalization ->
 *       "Power" (default; N/4 times the weighted fit power) | "Normalize"
 *       (divided by the weighted variance, in [0, 1]) | "Amplitude" (the
 *       complex amplitude (a + I b) E^(I tau)); Weights -> Automatic | list;
 *       FloatingMean -> False | True (fit an offset at every frequency).
 *   SlepianSequences[n, nw, k]   (new; scipy windows.dpss, MATLAB dpss) the k
 *       most concentrated length-n Slepian tapers (rows, unit energy);
 *       SlepianSequences[n, nw, k, "Ratios"] gives {tapers, concentrations}.
 *   MultitaperSpectrum[x, nw, opts]   (new; MATLAB pmtm) {f, P}: Thomson's
 *       multitaper power spectral density with the K = 2 nw - 1 Slepian
 *       tapers. Method -> "Adaptive" (default; Thomson's iterative weights)
 *       | "Eigenvalue" | "Unity"; "Tapers" -> K; SamplingFrequency -> 1;
 *       FFTLength -> Automatic (the signal length); one-sided for real data.
 *   ComplexCepstrum[x(, n)]   (new; MATLAB cceps) {xhat, nd}: the complex
 *       cepstrum Re InverseFourier[Log|X| + I unwrapped arg X] after the
 *       linear phase nd Pi k/(n/2) is removed (nd is the delay in samples).
 *   InverseComplexCepstrum[xhat, nd]   (new; MATLAB icceps) the signal back.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_dpss.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "options.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define AUTO(o) (!(o) || ((o)->type == EXPR_SYMBOL && (o)->data.symbol.name == SYM_Automatic))

static bool is_true(const Expr* o) { return o && o->type == EXPR_SYMBOL && o->data.symbol.name == SYM_True; }
static bool is_false(const Expr* o) { return o && o->type == EXPR_SYMBOL && o->data.symbol.name == SYM_False; }

/* ---- LombScarglePeriodogram ------------------------------------------------- */

Expr* builtin_lomb_scargle_periodogram(Expr* res) {
    const Expr *o_norm = NULL, *o_w = NULL, *o_fm = NULL;
    const OptEntry ents[3] = { { "Normalization", &o_norm, NULL }, { "Weights", &o_w, NULL },
                               { "FloatingMean", &o_fm, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "LombScarglePeriodogram", ents, 3, &argc)) return NULL;
    if (argc != 3) return NULL;
    int mode = 0;                         /* 0 power, 1 normalize, 2 amplitude */
    if (!AUTO(o_norm)) {
        if (o_norm->type == EXPR_STRING && strcmp(o_norm->data.string, "Power") == 0) mode = 0;
        else if (o_norm->type == EXPR_STRING && strcmp(o_norm->data.string, "Normalize") == 0) mode = 1;
        else if (o_norm->type == EXPR_STRING && strcmp(o_norm->data.string, "Amplitude") == 0) mode = 2;
        else { mth_message("LombScarglePeriodogram", "optx", "Invalid setting for the option Normalization."); return NULL; }
    }
    bool fm = false;
    if (o_fm && !AUTO(o_fm)) {
        if (is_true(o_fm)) fm = true;
        else if (!is_false(o_fm)) { mth_message("LombScarglePeriodogram", "optx", "Invalid setting for the option FloatingMean."); return NULL; }
    }
    SigBuf tb, yb, fb;
    memset(&yb, 0, sizeof yb); memset(&fb, 0, sizeof fb);
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &tb)) return NULL;
    if (!sig_buf_ingest(res->data.function.args[1], SIG_RANK1 | SIG_NONEMPTY, &yb)
        || !sig_buf_ingest(res->data.function.args[2], SIG_RANK1 | SIG_NONEMPTY, &fb) || yb.n != tb.n) {
        sig_buf_free(&tb); sig_buf_free(&yb); sig_buf_free(&fb);
        return NULL;
    }
    int64_t N = tb.n, M = fb.n;
    double* wt = malloc((size_t)N * sizeof(double));
    bool ok = true;
    if (AUTO(o_w)) for (int64_t i = 0; i < N; i++) wt[i] = 1.0;
    else {
        double* v = NULL; int64_t nv = 0;
        ok = sig_vector_real(o_w, &v, &nv) && nv == N;
        if (ok) memcpy(wt, v, (size_t)N * sizeof(double));
        free(v);
    }
    double sw = 0.0;
    for (int64_t i = 0; ok && i < N; i++) { if (wt[i] < 0.0) ok = false; sw += wt[i]; }
    if (!ok || !(sw > 0.0)) {
        mth_message("LombScarglePeriodogram", "wts", "The weights must be N nonnegative numbers with a positive sum.");
        free(wt); sig_buf_free(&tb); sig_buf_free(&yb); sig_buf_free(&fb);
        return NULL;
    }
    for (int64_t i = 0; i < N; i++) wt[i] *= 1.0 / sw;
    const double* t = tb.data;
    const double* y = yb.data;
    double Y = 0.0, YY = 0.0;
    for (int64_t i = 0; i < N; i++) { Y += wt[i] * y[i]; YY += wt[i] * y[i] * y[i]; }
    const double epsneg = 1.1102230246251565e-16;
    double* out = malloc((size_t)M * (mode == 2 ? 2 : 1) * sizeof(double));
    for (int64_t j = 0; j < M; j++) {
        double w = fb.data[j];
        double CC = 0.0, CS = 0.0, C = 0.0, S = 0.0;
        for (int64_t i = 0; i < N; i++) {
            double c = cos(w * t[i]), s = sin(w * t[i]);
            CC += wt[i] * c * c; CS += wt[i] * c * s;
            C += wt[i] * c; S += wt[i] * s;
        }
        double SS = 1.0 - CC;
        if (fm) { CC -= C * C; SS -= S * S; CS -= C * S; }
        double tau = 0.5 * atan2(2.0 * CS, CC - SS);
        double YC = 0.0, YS = 0.0, CC2 = 0.0, C2 = 0.0, S2 = 0.0;
        for (int64_t i = 0; i < N; i++) {
            double a = w * t[i] - tau;
            double c = cos(a), s = sin(a);
            YC += wt[i] * y[i] * c; YS += wt[i] * y[i] * s;
            CC2 += wt[i] * c * c;
            C2 += wt[i] * c; S2 += wt[i] * s;
        }
        double SS2 = 1.0 - CC2;
        if (fm) { YC -= Y * C2; YS -= Y * S2; CC2 -= C2 * C2; SS2 -= S2 * S2; }
        if (CC2 < epsneg) CC2 = epsneg;
        if (SS2 < epsneg) SS2 = epsneg;
        double a = YC / CC2, b = YS / SS2;
        if (mode == 2) {
            out[2*j] = a * cos(tau) - b * sin(tau);
            out[2*j+1] = a * sin(tau) + b * cos(tau);
        } else {
            double p = 2.0 * (a * YC + b * YS);
            if (mode == 0) p *= (double)N / 4.0;
            else p *= 0.5 / (fm ? YY - Y * Y : YY);
            out[j] = p;
        }
    }
    Expr* r = sig_emit_vec(fb.like, M, out, mode == 2);
    free(wt);
    sig_buf_free(&tb); sig_buf_free(&yb); sig_buf_free(&fb);
    return r;
}

/* ---- SlepianSequences ------------------------------------------------------------ */

Expr* builtin_slepian_sequences(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 3 || argc > 4) return NULL;
    int64_t n, k;
    double nw;
    if (!sig_scalar_int(res->data.function.args[0], &n) || !sig_scalar_real(res->data.function.args[1], &nw)
        || !sig_scalar_int(res->data.function.args[2], &k)) return NULL;
    bool ratios = false;
    if (argc == 4) {
        const Expr* o = res->data.function.args[3];
        if (o->type == EXPR_STRING && strcmp(o->data.string, "Ratios") == 0) ratios = true;
        else return NULL;
    }
    if (n < 1 || k < 1 || k > n || !(nw > 0.0) || !(nw < (double)n / 2.0)) {
        mth_message("SlepianSequences", "args",
                    "Expecting a length n, a half-bandwidth 0 < nw < n/2 and 1 <= k <= n tapers.");
        return NULL;
    }
    double* w = malloc((size_t)(n * k) * sizeof(double));
    double* rr = ratios ? malloc((size_t)k * sizeof(double)) : NULL;
    if (!sig_dpss(n, nw, k, true, true, w, rr)) { free(w); free(rr); return NULL; }
    int64_t dims[2] = { k, n };
    Expr* tap = sig_emit(NULL, 2, dims, w, false);
    if (!ratios) return tap;
    Expr* er = sig_emit_vec(NULL, k, rr, false);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ tap, er }, 2);
}

/* ---- MultitaperSpectrum (MATLAB pmtm) ----------------------------------------------- */

Expr* builtin_multitaper_spectrum(Expr* res) {
    const Expr *o_m = NULL, *o_k = NULL, *o_fs = NULL, *o_nfft = NULL;
    const OptEntry ents[4] = { { "Method", &o_m, NULL }, { "Tapers", &o_k, NULL },
                               { "SamplingFrequency", &o_fs, NULL }, { "FFTLength", &o_nfft, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "MultitaperSpectrum", ents, 4, &argc)) return NULL;
    if (argc != 2) return NULL;
    double nw;
    if (!sig_scalar_real(res->data.function.args[1], &nw) || !(nw > 0.0)) return NULL;
    int method = 0;                       /* 0 adaptive, 1 eigen, 2 unity */
    if (!AUTO(o_m)) {
        if (o_m->type == EXPR_STRING && strcmp(o_m->data.string, "Adaptive") == 0) method = 0;
        else if (o_m->type == EXPR_STRING && strcmp(o_m->data.string, "Eigenvalue") == 0) method = 1;
        else if (o_m->type == EXPR_STRING && strcmp(o_m->data.string, "Unity") == 0) method = 2;
        else { mth_message("MultitaperSpectrum", "optx", "Invalid setting for the option Method."); return NULL; }
    }
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int64_t N = xb.n;
    int64_t K = (int64_t)floor(2.0 * nw) - 1;
    double fs = 1.0;
    int64_t nfft = N;
    bool bad = false;
    if (!AUTO(o_k)) { if (!sig_scalar_int(o_k, &K)) bad = true; }
    if (!AUTO(o_fs) && (!sig_scalar_real(o_fs, &fs) || !(fs > 0.0))) bad = true;
    if (!AUTO(o_nfft) && (!sig_scalar_int(o_nfft, &nfft) || nfft < N)) bad = true;
    if (bad || K < 1 || K > N || !(nw < (double)N / 2.0) || (method == 0 && K < 2)) {
        mth_message("MultitaperSpectrum", "args",
                    "Expecting 0 < nw < Length[x]/2, 1 <= Tapers <= Length[x] (2 for the adaptive method), "
                    "SamplingFrequency > 0 and FFTLength >= Length[x].");
        sig_buf_free(&xb);
        return NULL;
    }
    double* E = malloc((size_t)(K * N) * sizeof(double));
    double* V = malloc((size_t)K * sizeof(double));
    if (!sig_dpss(N, nw, K, true, true, E, V)) { free(E); free(V); sig_buf_free(&xb); return NULL; }
    /* Sk[k][f] = |FFT(E_k x, nfft)|^2 */
    double* Sk = malloc((size_t)(K * nfft) * sizeof(double));
    double* buf = sig_fft_alloc((size_t)nfft * 2);
    for (int64_t k = 0; k < K; k++) {
        memset(buf, 0, (size_t)nfft * 2 * sizeof(double));
        for (int64_t i = 0; i < N; i++) {
            double xr = xb.cplx ? xb.data[2*i] : xb.data[i], xi = xb.cplx ? xb.data[2*i+1] : 0.0;
            buf[2*i] = E[k * N + i] * xr;
            buf[2*i+1] = E[k * N + i] * xi;
        }
        sig_fft_c2c(buf, nfft, -1);
        for (int64_t f = 0; f < nfft; f++) Sk[k * nfft + f] = buf[2*f] * buf[2*f] + buf[2*f+1] * buf[2*f+1];
    }
    sig_fft_free(buf);
    double* S = calloc((size_t)nfft, sizeof(double));
    if (method == 2) {
        for (int64_t f = 0; f < nfft; f++) {
            for (int64_t k = 0; k < K; k++) S[f] += Sk[k * nfft + f];
            S[f] /= (double)K;
        }
    } else if (method == 1) {
        double sv = 0.0;
        for (int64_t k = 0; k < K; k++) sv += V[k];
        for (int64_t f = 0; f < nfft; f++) {
            for (int64_t k = 0; k < K; k++) S[f] += Sk[k * nfft + f] * V[k];
            S[f] /= sv;
        }
    } else {
        /* Thomson's adaptive weighting, as MATLAB pmtm */
        double sig2 = 0.0;
        for (int64_t i = 0; i < N; i++) {
            double xr = xb.cplx ? xb.data[2*i] : xb.data[i], xi = xb.cplx ? xb.data[2*i+1] : 0.0;
            sig2 += xr * xr + xi * xi;
        }
        sig2 /= (double)N;
        double* S1 = calloc((size_t)nfft, sizeof(double));
        double* a = malloc((size_t)K * sizeof(double));
        for (int64_t k = 0; k < K; k++) a[k] = sig2 * (1.0 - V[k]);
        for (int64_t f = 0; f < nfft; f++) S[f] = (Sk[f] + Sk[nfft + f]) / 2.0;
        double tol = 0.0005 * sig2 / (double)nfft;
        for (int it = 0; it < 1000; it++) {
            double diff = 0.0;
            for (int64_t f = 0; f < nfft; f++) diff += fabs(S[f] - S1[f]) / (double)nfft;
            if (!(diff > tol)) break;
            for (int64_t f = 0; f < nfft; f++) {
                double num = 0.0, den = 0.0;
                for (int64_t k = 0; k < K; k++) {
                    double b = S[f] / (S[f] * V[k] + a[k]);
                    double wk = b * b * V[k];
                    num += wk * Sk[k * nfft + f];
                    den += wk;
                }
                S1[f] = num / den;
            }
            double* t = S1; S1 = S; S = t;      /* MATLAB: Stemp = S1; S1 = S; S = Stemp */
        }
        free(S1); free(a);
    }
    /* one-sided for real data: doubled except DC and Nyquist; density / fs */
    bool onesided = !xb.cplx;
    int64_t nout = onesided ? nfft / 2 + 1 : nfft;
    double* out = malloc((size_t)(2 * nout) * sizeof(double));
    for (int64_t k = 0; k < nout; k++) {
        int64_t kk = (!onesided && k >= (nfft + 1) / 2) ? k - nfft : k;
        out[k] = (double)kk * fs / (double)nfft;
        double m2 = (onesided && k > 0 && !(nfft % 2 == 0 && k == nfft / 2)) ? 2.0 : 1.0;
        out[nout + k] = S[k] * m2 / fs;
    }
    free(E); free(V); free(Sk); free(S);
    int64_t dims[2] = { 2, nout };
    Expr* r = sig_emit(xb.like, 2, dims, out, false);
    sig_buf_free(&xb);
    return r;
}

/* ---- ComplexCepstrum / InverseComplexCepstrum (MATLAB cceps / icceps) --------- */

Expr* builtin_complex_cepstrum(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t n = xb.n;
    if (argc == 2 && (!sig_scalar_int(res->data.function.args[1], &n) || n < 1)) { sig_buf_free(&xb); return NULL; }
    double* h = sig_fft_alloc((size_t)n * 2);
    memset(h, 0, (size_t)n * 2 * sizeof(double));
    for (int64_t i = 0; i < n && i < xb.n; i++) h[2*i] = xb.data[i];
    sig_buf_free(&xb);
    sig_fft_c2c(h, n, -1);
    /* rcunwrap: numpy/MATLAB unwrap of the angle, then remove the linear phase */
    double* ph = malloc((size_t)n * sizeof(double));
    bool zero = false;
    for (int64_t k = 0; k < n; k++) {
        ph[k] = atan2(h[2*k+1], h[2*k]);
        if (h[2*k] == 0.0 && h[2*k+1] == 0.0) zero = true;
    }
    if (zero) {
        mth_message("ComplexCepstrum", "zero", "The Fourier transform of the signal vanishes at a frequency.");
        free(ph); sig_fft_free(h);
        return NULL;
    }
    {
        double* raw = malloc((size_t)n * sizeof(double));
        memcpy(raw, ph, (size_t)n * sizeof(double));
        double cum = 0.0;
        for (int64_t k = 1; k < n; k++) {
            double dd = raw[k] - raw[k - 1];
            double phc = 0.0;
            if (!(fabs(dd) < M_PI)) {          /* the correction is used only here */
                double ddmod = fmod(dd + M_PI, 2.0 * M_PI);
                if (ddmod < 0) ddmod += 2.0 * M_PI;
                ddmod -= M_PI;
                if (ddmod == -M_PI && dd > 0) ddmod = M_PI;
                phc = ddmod - dd;
            }
            cum += phc;
            ph[k] = raw[k] + cum;
        }
        free(raw);
    }
    int64_t nh = (n + 1) / 2;
    double nd = nearbyint(ph[nh < n ? nh : n - 1] / M_PI);
    for (int64_t k = 0; k < n; k++) ph[k] -= M_PI * nd * (double)k / (double)nh;
    for (int64_t k = 0; k < n; k++) {
        double mag = hypot(h[2*k], h[2*k+1]);
        h[2*k] = log(mag);
        h[2*k+1] = ph[k];
    }
    free(ph);
    sig_fft_c2c(h, n, +1);
    double* xh = malloc((size_t)n * sizeof(double));
    for (int64_t k = 0; k < n; k++) xh[k] = h[2*k] / (double)n;
    sig_fft_free(h);
    Expr* ex = sig_emit_vec(NULL, n, xh, false);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ ex, expr_new_integer((int64_t)nd) }, 2);
}

Expr* builtin_inverse_complex_cepstrum(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    int64_t nd;
    if (!sig_scalar_int(res->data.function.args[1], &nd)) return NULL;
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t n = xb.n;
    double* h = sig_fft_alloc((size_t)n * 2);
    for (int64_t i = 0; i < n; i++) { h[2*i] = xb.data[i]; h[2*i+1] = 0.0; }
    sig_buf_free(&xb);
    sig_fft_c2c(h, n, -1);
    int64_t nh = (n + 1) / 2;
    for (int64_t k = 0; k < n; k++) {
        double re = h[2*k], im = h[2*k+1] + M_PI * (double)nd * (double)k / (double)nh;
        double e = exp(re);
        h[2*k] = e * cos(im);
        h[2*k+1] = e * sin(im);
    }
    sig_fft_c2c(h, n, +1);
    double* x = malloc((size_t)n * sizeof(double));
    for (int64_t k = 0; k < n; k++) x[k] = h[2*k] / (double)n;
    sig_fft_free(h);
    return sig_emit_vec(res->data.function.args[0], n, x, false);
}
