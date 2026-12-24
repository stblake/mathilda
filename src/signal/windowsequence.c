/* windowsequence.c — sampled windows (scipy.signal.get_window / windows.*,
 * MATLAB window()) and the Kaiser design rule.
 *
 *   WindowSequence[wspec, n]                n samples, symmetric (the filter-
 *   WindowSequence[wspec, n, "Symmetric"]   design convention; MATLAB's and
 *                                           scipy's windows.* default)
 *   WindowSequence[wspec, n, "Periodic"]    n + 1 symmetric samples without the
 *                                           last (the spectral convention, for
 *                                           DFT segments; scipy fftbins=True)
 *
 * wspec is either
 *   - a Wolfram Language window head (HammingWindow, ...) or {head, a}: the
 *     head sampled at x = -1/2 + k/(n - 1) (WL's own definitions: WL's
 *     Hamming is 25/46 + 21/46 cos, not 0.54 + 0.46 cos), or
 *   - a scipy/MATLAB window name, with scipy's exact formulas: "Boxcar",
 *     "Triangular", "Bartlett", "Hann", "Hamming", "Blackman",
 *     "BlackmanHarris", "Nuttall", "FlatTop", "BartlettHann", "Bohman",
 *     "Parzen", "Cosine", "Lanczos", {"Kaiser", beta}, {"Gaussian", sigma},
 *     {"Tukey", alpha}, {"Exponential", tau}, {"GeneralHamming", alpha},
 *     {"GeneralCosine", {a0, a1, ...}}, {"DolphChebyshev", attenuation dB},
 *     {"Taylor", nbar, sll} (MATLAB taylorwin / scipy taylor), {"DPSS", NW} (scipy
 *     windows.dpss: the most concentrated Slepian taper, norm "approximate").
 *
 *   KaiserWindowParameters[a, w]   {numtaps, beta} of the Kaiser window that
 *                                  meets an attenuation of a dB with a
 *                                  transition width w (a fraction of the
 *                                  Nyquist frequency): scipy kaiserord.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_design.h"
#include "sig_dpss.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* scipy general_cosine: fac from -Pi to Pi over M points. */
static void gen_cosine(int64_t M, const double* a, int na, double* w) {
    for (int64_t n = 0; n < M; n++) {
        double fac = (M == 1) ? 0.0 : -M_PI + 2.0 * M_PI * (double)n / (double)(M - 1);
        double s = 0.0;
        for (int k = 0; k < na; k++) s += a[k] * cos((double)k * fac);
        w[n] = s;
    }
}

/* scipy chebwin (Dolph-Chebyshev), M points, `at` dB attenuation. */
static void chebwin(int64_t M, double at, double* w) {
    double order = (double)M - 1.0;
    double beta = cosh(1.0 / order * acosh(pow(10.0, fabs(at) / 20.0)));
    double* p = sig_fft_alloc((size_t)M * 2);
    for (int64_t k = 0; k < M; k++) {
        double x = beta * cos(M_PI * (double)k / (double)M), v;
        if (x > 1.0) v = cosh(order * acosh(x));
        else if (x < -1.0) v = (double)(2 * (M % 2) - 1) * cosh(order * acosh(-x));
        else v = cos(order * acos(x));
        if (M % 2) { p[2*k] = v; p[2*k+1] = 0.0; }
        else {
            double ang = M_PI / (double)M * (double)k;
            p[2*k] = v * cos(ang); p[2*k+1] = v * sin(ang);
        }
    }
    sig_fft_c2c(p, M, -1);
    double* r = malloc((size_t)M * sizeof(double));
    if (M % 2) {
        int64_t n = (M + 1) / 2;
        /* w = concatenate(w[n-1:0:-1], w[:n]) */
        int64_t j = 0;
        for (int64_t k = n - 1; k >= 1; k--) r[j++] = p[2*k];
        for (int64_t k = 0; k < n; k++) r[j++] = p[2*k];
    } else {
        int64_t n = M / 2 + 1;
        int64_t j = 0;
        for (int64_t k = n - 1; k >= 1; k--) r[j++] = p[2*k];
        for (int64_t k = 1; k < n; k++) r[j++] = p[2*k];
    }
    double mx = 0.0;
    for (int64_t k = 0; k < M; k++) if (r[k] > mx) mx = r[k];
    for (int64_t k = 0; k < M; k++) w[k] = r[k] / mx;
    free(r);
    sig_fft_free(p);
}

/* scipy taylor (norm=True). */
static void taylorwin(int64_t M, int nbar, double sll, double* w) {
    double B = pow(10.0, sll / 20.0);
    double A = acosh(B) / M_PI;
    double s2 = (double)nbar * (double)nbar / (A * A + ((double)nbar - 0.5) * ((double)nbar - 0.5));
    int nm = nbar - 1;
    double* Fm = malloc((size_t)(nm > 0 ? nm : 1) * sizeof(double));
    for (int mi = 0; mi < nm; mi++) {
        double m = (double)(mi + 1), m2 = m * m;
        double numer = (mi % 2 == 0) ? 1.0 : -1.0;
        for (int j = 0; j < nm; j++) {
            double mj = (double)(j + 1);
            numer *= 1.0 - m2 / s2 / (A * A + (mj - 0.5) * (mj - 0.5));
        }
        double denom = 2.0;
        for (int j = 0; j < nm; j++) {
            if (j == mi) continue;
            double mj = (double)(j + 1);
            denom *= 1.0 - m2 / (mj * mj);
        }
        Fm[mi] = numer / denom;
    }
    double centre = 1.0;
    for (int mi = 0; mi < nm; mi++)
        centre += 2.0 * Fm[mi] * cos(2.0 * M_PI * (double)(mi + 1) * ((double)(M - 1) / 2.0 - (double)M / 2.0 + 0.5) / (double)M);
    for (int64_t n = 0; n < M; n++) {
        double v = 1.0;
        for (int mi = 0; mi < nm; mi++)
            v += 2.0 * Fm[mi] * cos(2.0 * M_PI * (double)(mi + 1) * ((double)n - (double)M / 2.0 + 0.5) / (double)M);
        w[n] = v / centre;
    }
    free(Fm);
}

/* A scipy-named window of M symmetric points into w. False for an unknown
 * name or bad parameters. */
static bool named_window(const char* nm, const double* par, int np, const double* vec, int nv,
                         int64_t M, double* w) {
    #define IS(s) (strcmp(nm, s) == 0)
    if (M == 1) { w[0] = 1.0; return true; }
    if (IS("Boxcar") || IS("Rectangular")) { for (int64_t n = 0; n < M; n++) w[n] = 1.0; return np == 0; }
    if (IS("Hann"))  { double a[2] = { 0.5, 0.5 };   gen_cosine(M, a, 2, w); return np == 0; }
    if (IS("Hamming")) { double a[2] = { 0.54, 0.46 }; gen_cosine(M, a, 2, w); return np == 0; }
    if (IS("GeneralHamming")) {
        if (np != 1) return false;
        double a[2] = { par[0], 1.0 - par[0] };
        gen_cosine(M, a, 2, w); return true;
    }
    if (IS("Blackman")) { double a[3] = { 0.42, 0.50, 0.08 }; gen_cosine(M, a, 3, w); return np == 0; }
    if (IS("BlackmanHarris")) {
        double a[4] = { 0.35875, 0.48829, 0.14128, 0.01168 }; gen_cosine(M, a, 4, w); return np == 0;
    }
    if (IS("Nuttall")) {
        double a[4] = { 0.3635819, 0.4891775, 0.1365995, 0.0106411 }; gen_cosine(M, a, 4, w); return np == 0;
    }
    if (IS("FlatTop")) {
        double a[5] = { 0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368 };
        gen_cosine(M, a, 5, w); return np == 0;
    }
    if (IS("GeneralCosine")) {
        if (nv < 1) return false;
        gen_cosine(M, vec, nv, w); return true;
    }
    if (IS("Bartlett")) {
        for (int64_t n = 0; n < M; n++) {
            double t = 2.0 * (double)n / (double)(M - 1);
            w[n] = ((double)n <= (double)(M - 1) / 2.0) ? t : 2.0 - t;
        }
        return np == 0;
    }
    if (IS("Triangular")) {
        int64_t h = (M + 1) / 2;
        for (int64_t i = 1; i <= h; i++) {
            double v = (M % 2 == 0) ? (2.0 * (double)i - 1.0) / (double)M : 2.0 * (double)i / (double)(M + 1);
            w[i - 1] = v;
            w[M - i] = v;
        }
        return np == 0;
    }
    if (IS("BartlettHann")) {
        for (int64_t n = 0; n < M; n++) {
            double fac = fabs((double)n / (double)(M - 1) - 0.5);
            w[n] = 0.62 - 0.48 * fac + 0.38 * cos(2.0 * M_PI * fac);
        }
        return np == 0;
    }
    if (IS("Bohman")) {
        w[0] = 0.0; w[M - 1] = 0.0;
        for (int64_t n = 1; n < M - 1; n++) {
            double fac = fabs(-1.0 + 2.0 * (double)n / (double)(M - 1));
            w[n] = (1.0 - fac) * cos(M_PI * fac) + sin(M_PI * fac) / M_PI;
        }
        return np == 0;
    }
    if (IS("Parzen")) {
        double half = (double)M / 2.0, q = (double)(M - 1) / 4.0;
        for (int64_t k = 0; k < M; k++) {
            double n = -(double)(M - 1) / 2.0 + (double)k, a = fabs(n) / half;
            w[k] = (fabs(n) <= q) ? 1.0 - 6.0 * a * a + 6.0 * a * a * a : 2.0 * pow(1.0 - a, 3.0);
        }
        return np == 0;
    }
    if (IS("Cosine")) {
        for (int64_t n = 0; n < M; n++) w[n] = sin(M_PI / (double)M * ((double)n + 0.5));
        return np == 0;
    }
    if (IS("Lanczos")) {
        for (int64_t n = 0; n < M; n++) w[n] = sig_sinc(2.0 * (double)n / (double)(M - 1) - 1.0);
        for (int64_t n = 0; n < M / 2; n++) w[n] = w[M - 1 - n];   /* exactly symmetric */
        return np == 0;
    }
    if (IS("Kaiser")) {
        if (np != 1) return false;
        sig_kaiser(M, par[0], true, w); return true;
    }
    if (IS("Gaussian")) {
        if (np != 1 || !(par[0] > 0.0)) return false;
        for (int64_t k = 0; k < M; k++) {
            double n = (double)k - (double)(M - 1) / 2.0;
            w[k] = exp(-n * n / (2.0 * par[0] * par[0]));
        }
        return true;
    }
    if (IS("Exponential")) {
        if (np != 1 || !(par[0] > 0.0)) return false;
        double c = (double)(M - 1) / 2.0;
        for (int64_t n = 0; n < M; n++) w[n] = exp(-fabs((double)n - c) / par[0]);
        return true;
    }
    if (IS("Tukey")) {
        if (np != 1) return false;
        double a = par[0];
        if (a <= 0.0) { for (int64_t n = 0; n < M; n++) w[n] = 1.0; return true; }
        if (a >= 1.0) { double c[2] = { 0.5, 0.5 }; gen_cosine(M, c, 2, w); return true; }
        int64_t width = (int64_t)floor(a * (double)(M - 1) / 2.0);
        for (int64_t n = 0; n < M; n++) {
            if (n <= width)
                w[n] = 0.5 * (1.0 + cos(M_PI * (-1.0 + 2.0 * (double)n / a / (double)(M - 1))));
            else if (n >= M - width - 1)
                w[n] = 0.5 * (1.0 + cos(M_PI * (-2.0 / a + 1.0 + 2.0 * (double)n / a / (double)(M - 1))));
            else
                w[n] = 1.0;
        }
        return true;
    }
    if (IS("DPSS")) {
        /* scipy windows.dpss(M, NW): the most concentrated Slepian taper,
         * norm 'approximate' */
        if (np != 1 || !(par[0] > 0.0) || !(par[0] < (double)M / 2.0)) return false;
        return sig_dpss(M, par[0], 1, true, false, w, NULL);
    }
    if (IS("DolphChebyshev")) {
        if (np != 1) return false;
        chebwin(M, par[0], w); return true;
    }
    if (IS("Taylor")) {
        int nbar = 4; double sll = 30.0;
        if (np >= 1) { if (par[0] < 1.0 || par[0] != floor(par[0])) return false; nbar = (int)par[0]; }
        if (np >= 2) sll = par[1];
        if (np > 2) return false;
        taylorwin(M, nbar, sll, w); return true;
    }
    return false;
    #undef IS
}

Expr* builtin_window_sequence(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 1) {
        if (sig_is_concrete(A[1])) {
            char* s = sig_str(A[1]);
            mth_message("WindowSequence", "len", "%s is not a positive integer.", s);
            free(s);
        }
        return NULL;
    }
    int64_t n = A[1]->data.integer;
    bool periodic = false;
    if (argc == 3) {
        if (A[2]->type == EXPR_STRING && strcmp(A[2]->data.string, "Periodic") == 0) periodic = true;
        else if (A[2]->type == EXPR_STRING && strcmp(A[2]->data.string, "Symmetric") == 0) periodic = false;
        else {
            if (sig_is_concrete(A[2])) {
                char* s = sig_str(A[2]);
                mth_message("WindowSequence", "sym", "%s is not \"Symmetric\" or \"Periodic\".", s);
                free(s);
            }
            return NULL;
        }
    }
    int64_t M = periodic ? n + 1 : n;
    double* w = malloc((size_t)M * sizeof(double));
    bool ok = false;
    /* spec: Head | {Head, a} | "Name" | {"Name", p...} | {"GeneralCosine", {a...}} */
    const Expr* spec = A[0];
    const Expr* head = spec;
    const Expr* rest[4] = { NULL, NULL, NULL, NULL };
    int nrest = 0;
    if (is_list(spec) && spec->data.function.arg_count >= 1 && spec->data.function.arg_count <= 4) {
        head = spec->data.function.args[0];
        nrest = (int)spec->data.function.arg_count - 1;
        for (int i = 0; i < nrest; i++) rest[i] = spec->data.function.args[i + 1];
    }
    if (head->type == EXPR_SYMBOL) {
        bool hp;
        if (sig_window_known(head->data.symbol.name, &hp) && nrest <= 1) {
            double a = 0.0;
            bool have = nrest == 1;
            if (have && !sig_scalar_real(rest[0], &a)) { free(w); return NULL; }
            ok = true;
            for (int64_t k = 0; k < M && ok; k++) {
                double x = (M == 1) ? 0.0 : -0.5 + (double)k / (double)(M - 1);
                ok = sig_window_eval(head->data.symbol.name, have, a, x, &w[k]);
            }
            if (!ok) { free(w); return NULL; }
        }
    } else if (head->type == EXPR_STRING) {
        double par[4]; int np = 0;
        double* vec = NULL; int64_t nv = 0;
        bool parsed = true;
        for (int i = 0; i < nrest && parsed; i++) {
            if (is_list(rest[i]) || rest[i]->type == EXPR_NDARRAY) parsed = sig_vector_real(rest[i], &vec, &nv);
            else parsed = sig_scalar_real(rest[i], &par[np++]);
        }
        if (parsed) ok = named_window(head->data.string, par, np, vec, (int)nv, M, w);
        free(vec);
        if (!ok) {
            if (sig_is_concrete(spec)) {
                char* s = sig_str(spec);
                mth_message("WindowSequence", "wspec", "%s is not a known window specification.", s);
                free(s);
            }
            free(w);
            return NULL;
        }
    }
    if (!ok) { free(w); return NULL; }
    return sig_emit_vec(NULL, n, w, false);     /* the first n of M (periodic drops one) */
}

Expr* builtin_kaiser_window_parameters(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    double a, width;
    if (!sig_scalar_real(res->data.function.args[0], &a)
        || !sig_scalar_real(res->data.function.args[1], &width)) return NULL;
    a = fabs(a);
    if (a < 8.0 || !(width > 0.0)) {
        mth_message("KaiserWindowParameters", "args",
                    "The attenuation must be at least 8 dB and the transition width positive.");
        return NULL;
    }
    double beta = (a > 50.0) ? 0.1102 * (a - 8.7)
                : (a > 21.0) ? 0.5842 * pow(a - 21.0, 0.4) + 0.07886 * (a - 21.0) : 0.0;
    double nt = (a - 7.95) / 2.285 / (M_PI * width) + 1.0;
    return expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_integer((int64_t)ceil(nt)), expr_new_real(beta) }, 2);
}
