/* spectral_util.c — transforms built on the FFT service.
 *
 *   AnalyticSignal[x(, n)]        x + i Hilbert[x], by the one-sided spectrum
 *                                 (scipy.signal.hilbert, MATLAB hilbert);
 *                                 n is the transform length (pad/truncate)
 *   PhaseUnwrap[p(, tol)]         remove 2 Pi jumps larger than tol (default
 *                                 Pi) between consecutive phases
 *                                 (numpy.unwrap, MATLAB unwrap)
 *   ChirpZTransform[x(, m, w, a)] X[k] = Sum[x[n] a^-n w^(n k)], k = 0..m-1,
 *                                 by Bluestein's algorithm (scipy.signal.czt,
 *                                 MATLAB czt); defaults m = Length[x],
 *                                 w = Exp[-2 Pi I/m], a = 1 (the DFT)
 *
 * A matrix is time x channels. Machine precision; the results are complex
 * (AnalyticSignal, ChirpZTransform) or real (PhaseUnwrap of real phases).
 */
#include "signal_internal.h"
#include "sig_buf.h"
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

/* ---- AnalyticSignal ----------------------------------------------------- */

Expr* builtin_analytic_signal(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* const* A = res->data.function.args;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    if (xb.cplx) {
        mth_message("AnalyticSignal", "real", "The signal must be real.");
        sig_buf_free(&xb);
        return NULL;
    }
    int64_t N = xb.n;
    if (argc == 2) {
        if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 1) {
            if (sig_is_concrete(A[1])) {
                char* s = sig_str(A[1]);
                mth_message("AnalyticSignal", "len", "%s is not a positive integer.", s);
                free(s);
            }
            sig_buf_free(&xb);
            return NULL;
        }
        N = A[1]->data.integer;
    }
    int64_t nch = xb.nch, nb = N / 2 + 1;
    double* xl = sig_fft_alloc((size_t)N);
    double* bins = sig_fft_alloc((size_t)nb * 2);
    double* full = sig_fft_alloc((size_t)N * 2);
    double* out = malloc((size_t)(N * nch) * 2 * sizeof(double));
    for (int64_t c = 0; c < nch; c++) {
        for (int64_t i = 0; i < N; i++) xl[i] = i < xb.n ? xb.data[i * nch + c] : 0.0;
        sig_fft_r2c(xl, bins, N);
        /* h: 1 at DC (and at Nyquist for even N), 2 on the positive
         * frequencies, 0 on the negative ones. */
        for (int64_t k = 0; k < N; k++) { full[2*k] = 0.0; full[2*k+1] = 0.0; }
        for (int64_t k = 0; k < nb; k++) {
            double h = (k == 0 || (N % 2 == 0 && k == N / 2)) ? 1.0 : 2.0;
            full[2*k] = bins[2*k] * h; full[2*k+1] = bins[2*k+1] * h;
        }
        sig_fft_c2c(full, N, +1);
        double s = 1.0 / (double)N;
        for (int64_t i = 0; i < N; i++) {
            out[2*(i * nch + c)] = full[2*i] * s;
            out[2*(i * nch + c) + 1] = full[2*i+1] * s;
        }
    }
    sig_fft_free(xl); sig_fft_free(bins); sig_fft_free(full);
    int64_t dims[2] = { N, nch };
    Expr* r = sig_emit(xb.like, xb.rank, dims, out, true);
    sig_buf_free(&xb);
    return r;
}

/* ---- PhaseUnwrap ---------------------------------------------------------- */

/* Python's floor-mod: the result has the sign of b. */
static double pymod(double a, double b) {
    double r = fmod(a, b);
    if (r != 0.0 && ((r < 0.0) != (b < 0.0))) r += b;
    return r;
}

Expr* builtin_phase_unwrap(Expr* res) {
    const Expr* popt = NULL;
    const OptEntry ents[1] = { { "Period", &popt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "PhaseUnwrap", ents, 1, &argc)) return NULL;
    if (argc < 1 || argc > 2) return NULL;
    Expr* const* A = res->data.function.args;
    double period = 2.0 * M_PI;
    if (popt && !(popt->type == EXPR_SYMBOL && popt->data.symbol.name == SYM_Automatic)) {
        if (!sig_scalar_real(popt, &period) || !(period > 0.0)) {
            if (sig_is_concrete(popt)) {
                char* s = sig_str(popt);
                mth_message("PhaseUnwrap", "per", "Period -> %s is not a positive number.", s);
                free(s);
            }
            return NULL;
        }
    }
    double discont = period / 2.0;
    if (argc == 2) {
        if (!sig_scalar_real(A[1], &discont) || discont < 0.0) {
            if (sig_is_concrete(A[1])) {
                char* s = sig_str(A[1]);
                mth_message("PhaseUnwrap", "tol", "%s is not a nonnegative number.", s);
                free(s);
            }
            return NULL;
        }
        if (discont < period / 2.0) discont = period / 2.0;    /* numpy's rule */
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t n = xb.n, nch = xb.nch;
    double* out = malloc((size_t)(n * nch) * sizeof(double));
    double hi = period / 2.0, lo = -period / 2.0;
    for (int64_t c = 0; c < nch; c++) {
        double corr = 0.0;
        out[c] = xb.data[c];
        for (int64_t i = 1; i < n; i++) {
            double dd = xb.data[i * nch + c] - xb.data[(i - 1) * nch + c];
            double ddmod = pymod(dd + hi, period) + lo;
            if (ddmod == lo && dd > 0.0) ddmod = hi;
            double pc = ddmod - dd;
            if (fabs(dd) < discont) pc = 0.0;
            corr += pc;
            out[i * nch + c] = xb.data[i * nch + c] + corr;
        }
    }
    Expr* r = sig_emit(xb.like, xb.rank, xb.dims, out, false);
    sig_buf_free(&xb);
    return r;
}

/* ---- ChirpZTransform ------------------------------------------------------ */

static bool cplx_arg(const Expr* e, double* re, double* im) {
    Expr* w = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy((Expr*)e) }, 1);
    double* v; int64_t n; bool c;
    bool ok = sig_vector_cplx(w, &v, &n, &c) && n == 1;
    expr_free(w);
    if (!ok) return false;
    *re = v[0]; *im = v[1];
    free(v);
    return true;
}

/* z^p for complex z and real p, as numpy's complex power: exp(p log z). */
static void cpow_real(double zr, double zi, double p, double* rr, double* ri) {
    if (zr == 0.0 && zi == 0.0) { *rr = (p == 0.0) ? 1.0 : 0.0; *ri = 0.0; return; }
    double lr = log(hypot(zr, zi)), th = atan2(zi, zr);
    double m = exp(p * lr), a = p * th;
    *rr = m * cos(a); *ri = m * sin(a);
}

Expr* builtin_chirp_z_transform(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY | SIG_FORCE_CPLX, &xb))
        return NULL;
    int64_t n = xb.n, nch = xb.nch, m = n;
    if (argc >= 2) {
        if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 1) {
            if (sig_is_concrete(A[1])) {
                char* s = sig_str(A[1]);
                mth_message("ChirpZTransform", "len", "%s is not a positive integer.", s);
                free(s);
            }
            sig_buf_free(&xb);
            return NULL;
        }
        m = A[1]->data.integer;
    }
    double wr = cos(-2.0 * M_PI / (double)m), wi = sin(-2.0 * M_PI / (double)m);
    double ar = 1.0, ai = 0.0;
    if (argc >= 3 && !cplx_arg(A[2], &wr, &wi)) { sig_buf_free(&xb); return NULL; }
    if (argc >= 4 && !cplx_arg(A[3], &ar, &ai)) { sig_buf_free(&xb); return NULL; }
    if ((wr == 0.0 && wi == 0.0) || (ar == 0.0 && ai == 0.0)) {
        mth_message("ChirpZTransform", "zero", "The ratio w and the start a must be nonzero.");
        sig_buf_free(&xb);
        return NULL;
    }
    /* scipy.signal.CZT: nfft >= n + m - 1; wk2 = w^(k^2/2) for
     * k = -(n-1) .. max(m, n) - 1; awk2 = a^-k wk2[k], k = 0..n-1;
     * Fwk2 = fft(1/wk2[-(n-1) .. m-1]); out = ifft(fft(x awk2) Fwk2)[n-1 .. n+m-2] wk2[0..m-1]. */
    int64_t L = n + m - 1, nfft = sig_fft_good_size(L);
    int64_t kmax = (m > n ? m : n);
    int64_t nk = (n - 1) + kmax;                 /* k from -(n-1) to kmax-1 */
    double* wk2 = malloc((size_t)nk * 2 * sizeof(double));
    bool wdefault = argc < 3;
    for (int64_t j = 0; j < nk; j++) {
        int64_t ki = j - (n - 1);
        if (wdefault) {
            /* w = Exp[-2 Pi I/m]: w^(k^2/2) = Exp[-I Pi (k^2 mod 2m)/m], reduced
             * exactly before the angle is formed (scipy does the same). */
            uint64_t q = ((uint64_t)(ki < 0 ? -ki : ki) * (uint64_t)(ki < 0 ? -ki : ki)) % (uint64_t)(2 * m);
            double ang = -M_PI * (double)q / (double)m;
            wk2[2*j] = cos(ang); wk2[2*j+1] = sin(ang);
        } else {
            double k = (double)ki;
            cpow_real(wr, wi, k * k / 2.0, &wk2[2*j], &wk2[2*j+1]);
        }
    }
    #define WK2(k) (wk2 + 2 * ((k) + (n - 1)))
    double* awk2 = malloc((size_t)n * 2 * sizeof(double));
    for (int64_t k = 0; k < n; k++) {
        double pr, pi;
        cpow_real(ar, ai, -(double)k, &pr, &pi);
        double* w2 = WK2(k);
        awk2[2*k] = pr * w2[0] - pi * w2[1];
        awk2[2*k+1] = pr * w2[1] + pi * w2[0];
    }
    double* F = sig_fft_alloc((size_t)nfft * 2);
    memset(F, 0, (size_t)nfft * 2 * sizeof(double));
    for (int64_t j = 0; j < L; j++) {            /* 1 / wk2[k], k = -(n-1) .. m-1 */
        double* w2 = WK2(j - (n - 1));
        double d = w2[0] * w2[0] + w2[1] * w2[1];
        F[2*j] = w2[0] / d; F[2*j+1] = -w2[1] / d;
    }
    sig_fft_c2c(F, nfft, -1);
    double* buf = sig_fft_alloc((size_t)nfft * 2);
    double* out = malloc((size_t)(m * nch) * 2 * sizeof(double));
    for (int64_t c = 0; c < nch; c++) {
        memset(buf, 0, (size_t)nfft * 2 * sizeof(double));
        for (int64_t k = 0; k < n; k++) {
            double xr = xb.data[2*(k*nch + c)], xi = xb.data[2*(k*nch + c) + 1];
            buf[2*k] = xr * awk2[2*k] - xi * awk2[2*k+1];
            buf[2*k+1] = xr * awk2[2*k+1] + xi * awk2[2*k];
        }
        sig_fft_c2c(buf, nfft, -1);
        for (int64_t k = 0; k < nfft; k++) {
            double br = buf[2*k], bi = buf[2*k+1];
            buf[2*k] = br * F[2*k] - bi * F[2*k+1];
            buf[2*k+1] = br * F[2*k+1] + bi * F[2*k];
        }
        sig_fft_c2c(buf, nfft, +1);
        double s = 1.0 / (double)nfft;
        for (int64_t k = 0; k < m; k++) {
            double yr = buf[2*(k + n - 1)] * s, yi = buf[2*(k + n - 1) + 1] * s;
            double* w2 = WK2(k);
            out[2*(k*nch + c)] = yr * w2[0] - yi * w2[1];
            out[2*(k*nch + c) + 1] = yr * w2[1] + yi * w2[0];
        }
    }
    #undef WK2
    free(wk2); free(awk2); sig_fft_free(F); sig_fft_free(buf);
    int64_t dims[2] = { m, nch };
    Expr* r = sig_emit(xb.like, xb.rank, dims, out, true);
    sig_buf_free(&xb);
    return r;
}
