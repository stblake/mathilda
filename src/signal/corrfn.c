/* corrfn.c — sample autocovariance / autocorrelation of data (WL).
 *
 *   CovarianceFunction[x, hspec]          (1/n) Sum[(x[t+h] - mu)(x[t] - mu)]
 *   CorrelationFunction[x, hspec]         CovarianceFunction / its lag 0
 *   AbsoluteCorrelationFunction[x, hspec] (1/n) Sum[x[t+h] x[t]]
 *
 * hspec: h (a single lag, giving a number), {hmax} (lags 0 .. hmax), {hmin,
 * hmax} or {hmin, hmax, dh}. A negative lag equals its positive twin; a lag
 * of n or more is 0. These are the biased estimators of MATLAB's
 * xcov(x, 'biased') / xcorr(x, 'biased') and statsmodels' acovf/acf.
 * Many lags are computed by one FFT (the Wiener-Khinchin route), few by
 * direct sums. Real data, machine precision.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "sym_names.h"

typedef enum { CF_COV, CF_CORR, CF_ABS } CFKind;

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Lags from an hspec; *scalar when it was a single lag. */
static bool parse_lags(const Expr* h, int64_t** lags, int64_t* nl, bool* scalar) {
    *scalar = false;
    int64_t lo, hi, step = 1;
    if (h->type == EXPR_INTEGER) {
        *scalar = true; lo = hi = h->data.integer;
    } else if (is_list(h) && h->data.function.arg_count >= 1 && h->data.function.arg_count <= 3) {
        for (size_t i = 0; i < h->data.function.arg_count; i++)
            if (h->data.function.args[i]->type != EXPR_INTEGER) return false;
        size_t c = h->data.function.arg_count;
        if (c == 1) { lo = 0; hi = h->data.function.args[0]->data.integer; }
        else { lo = h->data.function.args[0]->data.integer; hi = h->data.function.args[1]->data.integer; }
        if (c == 3) step = h->data.function.args[2]->data.integer;
        if (step <= 0) return false;
    } else {
        return false;
    }
    if (hi < lo) { *nl = 0; *lags = malloc(sizeof(int64_t)); return true; }
    *nl = (hi - lo) / step + 1;
    *lags = malloc((size_t)*nl * sizeof(int64_t));
    for (int64_t i = 0; i < *nl; i++) (*lags)[i] = lo + i * step;
    return true;
}

static Expr* corr_impl(Expr* res, CFKind kind, const char* head) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t* lags = NULL;
    int64_t nl = 0;
    bool scalar;
    if (!parse_lags(A[1], &lags, &nl, &scalar)) {
        if (sig_is_concrete(A[1])) {
            char* s = sig_str(A[1]);
            mth_message(head, "lag", "%s is not a lag h or a lag specification {hmax}, "
                        "{hmin, hmax} or {hmin, hmax, dh}.", s);
            free(s);
        }
        return NULL;
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) { free(lags); return NULL; }
    int64_t n = xb.n;
    double mu = 0.0;
    if (kind != CF_ABS) {
        for (int64_t t = 0; t < n; t++) mu += xb.data[t];
        mu /= (double)n;
    }
    double* d = malloc((size_t)n * sizeof(double));
    for (int64_t t = 0; t < n; t++) d[t] = xb.data[t] - mu;
    int64_t hmax = 0;
    for (int64_t i = 0; i < nl; i++) { int64_t a = llabs(lags[i]); if (a > hmax) hmax = a; }
    if (hmax > n - 1) hmax = n - 1;
    /* acov[h] for h = 0 .. hmax */
    double* acov = calloc((size_t)(hmax + 1), sizeof(double));
    /* Direct lags (one inner product each: BLAS ddot when there is a BLAS)
     * until the FFT's two transforms of ~2n points are cheaper. The FFT was
     * taken at any size before, and at 10^6 samples and 101 lags it cost 70 ms
     * against 18 ms for numpy's dot products. */
    int64_t nfft0 = sig_fft_good_size(2 * n - 1);
    double direct_cost = (double)(hmax + 1) * (double)n;
    double fft_cost = 40.0 * (double)nfft0 * log2((double)nfft0 + 1.0);
    bool fft = hmax >= 32 && direct_cost > fft_cost;
    if (!fft) {
        sig_autocorr(d, n, hmax, acov);
        for (int64_t h = 0; h <= hmax; h++) acov[h] /= (double)n;
    } else {
        int64_t nfft = sig_fft_good_size(2 * n - 1), nb = nfft / 2 + 1;
        double* buf = sig_fft_alloc((size_t)nfft);
        double* spec = sig_fft_alloc((size_t)nb * 2);
        memset(buf, 0, (size_t)nfft * sizeof(double));
        memcpy(buf, d, (size_t)n * sizeof(double));
        sig_fft_r2c(buf, spec, nfft);
        for (int64_t k = 0; k < nb; k++) {
            double p = spec[2*k] * spec[2*k] + spec[2*k+1] * spec[2*k+1];
            spec[2*k] = p; spec[2*k+1] = 0.0;
        }
        sig_fft_c2r(spec, buf, nfft);
        double s = 1.0 / ((double)nfft * (double)n);
        for (int64_t h = 0; h <= hmax; h++) acov[h] = buf[h] * s;
        sig_fft_free(buf); sig_fft_free(spec);
    }
    double c0 = acov[0];
    double* out = malloc((size_t)(nl ? nl : 1) * sizeof(double));
    for (int64_t i = 0; i < nl; i++) {
        int64_t a = llabs(lags[i]);
        double v = (a <= hmax && a < n) ? acov[a] : 0.0;
        if (kind == CF_CORR) v = (c0 != 0.0) ? v / c0 : NAN;
        out[i] = v;
    }
    free(d); free(acov); free(lags);
    Expr* r;
    if (kind == CF_CORR && c0 == 0.0) {
        mth_message(head, "const", "The data is constant: its correlation is undefined.");
        free(out);
        r = NULL;
    } else if (scalar) {
        r = expr_new_real(out[0]);
        free(out);
    } else {
        r = sig_emit_vec(xb.like, nl, out, false);
    }
    sig_buf_free(&xb);
    return r;
}

Expr* builtin_covariance_function(Expr* res)  { return corr_impl(res, CF_COV, "CovarianceFunction"); }
Expr* builtin_correlation_function(Expr* res) { return corr_impl(res, CF_CORR, "CorrelationFunction"); }
Expr* builtin_absolute_correlation_function(Expr* res) {
    return corr_impl(res, CF_ABS, "AbsoluteCorrelationFunction");
}
