/* savgol.c — Savitzky-Golay smoothing and differentiation.
 *
 *   SavitzkyGolayMatrix[{r}, n(, d)]       the 2r+1 weights that give the d-th
 *                                          derivative (default 0) at the centre
 *                                          of the least-squares polynomial of
 *                                          degree n, in correlation order (use
 *                                          with ListCorrelate; scipy
 *                                          savgol_coeffs(..., use='dot'))
 *   SavitzkyGolayMatrix[{r1, r2, ...}, n(, d)]  the separable k-dimensional
 *                                          kernel: the outer product of the
 *                                          1-D kernels (d may be a list, one
 *                                          per level)
 *   SavitzkyGolayMatrix[r, n(, d)]         the same as {r, r}: a matrix (WL)
 *   SavitzkyGolayFilter[x, r, n(, d)]      smooth (or differentiate) x with the
 *                                          window 2r+1 and degree n
 *                                          (scipy.signal.savgol_filter, MATLAB
 *                                          sgolayfilt). Padding -> Automatic
 *                                          fits the end windows (scipy
 *                                          mode='interp'); "Reflected",
 *                                          "Fixed", "Periodic" or a constant
 *                                          extend the signal instead.
 *                                          SamplingPeriod -> h divides a d-th
 *                                          derivative by h^d. A matrix is time
 *                                          x channels.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iir.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "options.h"
#include "sym_names.h"

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* The 1-D kernel: c[j] (j = 0..2r, offset j - r) = d! [pinv(V)]_{d, j} with
 * V[j][k] = (j - r)^k, k = 0..n, evaluated at offset `pos` (0: the centre)
 * -- i.e. c . x is the d-th derivative at `pos` of the least-squares
 * polynomial through the window. One least-squares solve per weight. */
static bool sg_kernel(int64_t r, int64_t n, int64_t d, double pos, double* c) {
    int64_t W = 2 * r + 1, k = n + 1;
    if (k > W) return false;
    double* M = malloc((size_t)(W * k) * sizeof(double));
    double* rhs = malloc((size_t)W * sizeof(double));
    /* The derivative functional at `pos`: L(p) = p^(d)(pos) for the monomials,
     * L(t^m) = m!/(m-d)! pos^(m-d). The weights are V pinv^T applied to it:
     * c = V (V^T V)^-1 L, computed as the least-squares solution y of
     * min |V^T y - L|... equivalently c_j = sum_m [pinv]_{m,j} L_m. We get
     * pinv's columns by solving V a = e_j. */
    double* L = malloc((size_t)k * sizeof(double));
    for (int64_t m = 0; m < k; m++) {
        if (m < d) { L[m] = 0.0; continue; }
        double f = 1.0;
        for (int64_t t = m - d + 1; t <= m; t++) f *= (double)t;
        L[m] = f * pow(pos, (double)(m - d));
    }
    /* c = V (V^T V)^-1 L = Q R^-T L, from ONE Householder QR of V (W x k):
     * solve R^T w = L, then c = Q [w; 0] by applying the reflectors in
     * reverse. (One least-squares solve per weight, W of them, cost W^2 k^2:
     * 4x scipy's savgol_coeffs at W = 101.) */
    bool ok = true;
    for (int64_t i = 0; i < W; i++) {
        double t = (double)(i - r), p = 1.0;
        for (int64_t m = 0; m < k; m++) { M[i * k + m] = p; p *= t; }
    }
    double* beta = malloc((size_t)k * sizeof(double));
    double* w = rhs;                                  /* W doubles */
    for (int64_t j = 0; j < k && ok; j++) {
        /* reflector for column j, rows j..W-1, stored in place below R */
        double nrm = 0.0;
        for (int64_t i = j; i < W; i++) nrm += M[i * k + j] * M[i * k + j];
        nrm = sqrt(nrm);
        if (nrm == 0.0) { ok = false; break; }
        double a0 = M[j * k + j];
        double alpha = a0 > 0 ? -nrm : nrm;
        double v0 = a0 - alpha;
        M[j * k + j] = v0;                            /* v = (v0, M[j+1.., j]) */
        double vv = v0 * v0;
        for (int64_t i = j + 1; i < W; i++) vv += M[i * k + j] * M[i * k + j];
        beta[j] = vv > 0.0 ? 2.0 / vv : 0.0;
        for (int64_t q = j + 1; q < k; q++) {         /* apply to the later columns */
            double sdot = 0.0;
            for (int64_t i = j; i < W; i++) sdot += M[i * k + j] * M[i * k + q];
            sdot *= beta[j];
            for (int64_t i = j; i < W; i++) M[i * k + q] -= sdot * M[i * k + j];
        }
        rhs[j] = alpha;                               /* R[j][j], kept aside */
    }
    double* Rd = NULL;
    if (ok) {
        Rd = malloc((size_t)k * sizeof(double));
        for (int64_t j = 0; j < k; j++) Rd[j] = rhs[j];
        /* R^T w = L: R[j][j] = Rd[j], R[j][q] = M[j][q] (q > j) */
        for (int64_t j = 0; j < k; j++) {
            double sacc = L[j];
            for (int64_t q = 0; q < j; q++) sacc -= M[q * k + j] * w[q];
            w[j] = sacc / Rd[j];
        }
        for (int64_t i = k; i < W; i++) w[i] = 0.0;
        for (int64_t j = k - 1; j >= 0; j--) {        /* c = H_0 ... H_{k-1} [w; 0] */
            double sdot = 0.0;
            for (int64_t i = j; i < W; i++) sdot += M[i * k + j] * w[i];
            sdot *= beta[j];
            for (int64_t i = j; i < W; i++) w[i] -= sdot * M[i * k + j];
        }
        for (int64_t i = 0; i < W; i++) c[i] = w[i];
    }
    free(Rd); free(beta);
    free(M); free(rhs); free(L);
    /* At the centre the kernel is exactly symmetric (even d) or antisymmetric
     * (odd d, with a zero middle weight); enforce it, so the roundoff of the
     * solves does not leave a 1e-17 where the weight is zero. */
    if (ok && pos == 0.0)
        for (int64_t j = 0; j <= r; j++) {
            double a = c[r - j], b = c[r + j];
            if (d % 2 == 0) { double m = 0.5 * (a + b); c[r - j] = m; c[r + j] = m; }
            else            { double m = 0.5 * (b - a); c[r - j] = -m; c[r + j] = m; }
        }
    return ok;
}

/* ---- SavitzkyGolayMatrix ------------------------------------------------ */

Expr* builtin_savitzky_golay_matrix(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t r[SIG_MAX_RANK], d[SIG_MAX_RANK];
    int rank;
    const Expr* rs = A[0];
    if (rs->type == EXPR_INTEGER) {
        rank = 2; r[0] = r[1] = rs->data.integer;
    } else if (is_list(rs) && rs->data.function.arg_count >= 1
               && rs->data.function.arg_count <= SIG_MAX_RANK) {
        rank = (int)rs->data.function.arg_count;
        for (int i = 0; i < rank; i++) {
            if (rs->data.function.args[i]->type != EXPR_INTEGER) rank = -1;
            else r[i] = rs->data.function.args[i]->data.integer;
            if (rank < 0) break;
        }
    } else {
        rank = -1;
    }
    for (int i = 0; i < rank; i++) if (r[i] < 0) rank = -1;
    if (rank < 0 || A[1]->type != EXPR_INTEGER || A[1]->data.integer < 0) {
        if (sig_is_concrete(A[0]) && sig_is_concrete(A[1])) {
            mth_message("SavitzkyGolayMatrix", "args",
                        "The radius must be a nonnegative integer or a list of them, and the "
                        "degree a nonnegative integer.");
        }
        return NULL;
    }
    int64_t n = A[1]->data.integer;
    for (int i = 0; i < rank; i++) d[i] = 0;
    if (argc == 3) {
        if (A[2]->type == EXPR_INTEGER && A[2]->data.integer >= 0) {
            for (int i = 0; i < rank; i++) d[i] = A[2]->data.integer;
        } else if (is_list(A[2]) && (int)A[2]->data.function.arg_count == rank) {
            for (int i = 0; i < rank; i++) {
                const Expr* v = A[2]->data.function.args[i];
                if (v->type != EXPR_INTEGER || v->data.integer < 0) return NULL;
                d[i] = v->data.integer;
            }
        } else {
            return NULL;
        }
    }
    for (int i = 0; i < rank; i++) {
        if (n + 1 > 2 * r[i] + 1 || d[i] > n) {
            mth_message("SavitzkyGolayMatrix", "deg",
                        "The degree %lld needs a window of at least %lld points, and the derivative "
                        "order may not exceed the degree.", (long long)n, (long long)(n + 1));
            return NULL;
        }
    }
    /* 1-D kernels, then their outer product. */
    double* k1[SIG_MAX_RANK];
    int64_t dims[SIG_MAX_RANK];
    size_t tot = 1;
    bool ok = true;
    for (int i = 0; i < rank; i++) {
        dims[i] = 2 * r[i] + 1;
        tot *= (size_t)dims[i];
        k1[i] = malloc((size_t)dims[i] * sizeof(double));
        if (ok) ok = sg_kernel(r[i], n, d[i], 0.0, k1[i]);
    }
    double* out = NULL;
    if (ok) {
        out = malloc(tot * sizeof(double));
        int64_t idx[SIG_MAX_RANK] = { 0 };
        for (size_t o = 0; o < tot; o++) {
            double v = 1.0;
            for (int i = 0; i < rank; i++) v *= k1[i][idx[i]];
            out[o] = v;
            for (int i = rank - 1; i >= 0; i--) { if (++idx[i] < dims[i]) break; idx[i] = 0; }
        }
    }
    for (int i = 0; i < rank; i++) free(k1[i]);
    return out ? sig_emit(NULL, rank, dims, out, false) : NULL;
}

/* ---- SavitzkyGolayFilter -------------------------------------------------- */

Expr* builtin_savitzky_golay_filter(Expr* res) {
    const Expr *padopt = NULL, *hopt = NULL;
    const OptEntry ents[2] = { { "Padding", &padopt, NULL }, { "SamplingPeriod", &hopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "SavitzkyGolayFilter", ents, 2, &argc)) return NULL;
    if (argc < 3 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    if (A[1]->type != EXPR_INTEGER || A[2]->type != EXPR_INTEGER
        || (argc == 4 && A[3]->type != EXPR_INTEGER)) {
        if (sig_is_concrete(A[1]) && sig_is_concrete(A[2]))
            mth_message("SavitzkyGolayFilter", "args",
                        "The radius, degree and derivative order must be nonnegative integers.");
        return NULL;
    }
    int64_t r = A[1]->data.integer, n = A[2]->data.integer, d = argc == 4 ? A[3]->data.integer : 0;
    if (r < 0 || n < 0 || d < 0 || n + 1 > 2 * r + 1 || d > n) {
        mth_message("SavitzkyGolayFilter", "deg",
                    "Need 0 <= derivative order <= degree < 2 r + 1.");
        return NULL;
    }
    double h = 1.0;
    if (hopt && !(hopt->type == EXPR_SYMBOL && hopt->data.symbol.name == SYM_Automatic)) {
        if (!sig_scalar_real(hopt, &h) || !(h > 0.0)) {
            mth_message("SavitzkyGolayFilter", "optx", "Invalid setting for the option SamplingPeriod.");
            return NULL;
        }
    }
    bool interp = true;
    SigPad pad;
    memset(&pad, 0, sizeof pad);
    if (padopt && !(padopt->type == EXPR_SYMBOL && padopt->data.symbol.name == SYM_Automatic)) {
        if (!sig_pad_parse(padopt, &pad) || pad.mode == SIG_PAD_NONE || pad.mode == SIG_PAD_REVERSED
            || pad.ci != 0.0) {
            mth_message("SavitzkyGolayFilter", "optx", "Invalid setting for the option Padding.");
            return NULL;
        }
        interp = false;
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t N = xb.n, nch = xb.nch, W = 2 * r + 1;
    if (interp && N < W) {
        mth_message("SavitzkyGolayFilter", "len",
                    "The signal must have at least 2 r + 1 = %lld samples.", (long long)W);
        sig_buf_free(&xb);
        return NULL;
    }
    double scale = 1.0 / pow(h, (double)d);
    double* c = malloc((size_t)W * sizeof(double));
    bool ok = sg_kernel(r, n, d, 0.0, c);
    /* end weights for mode 'interp': position p of the first window (p < r)
     * and of the last (p > r), each a kernel evaluated off-centre. */
    double* ce = NULL;
    if (ok && interp && r > 0) {
        ce = malloc((size_t)(2 * r * W) * sizeof(double));
        for (int64_t p = 0; p < r && ok; p++) {
            ok = sg_kernel(r, n, d, (double)(p - r), ce + p * W);
            if (ok) ok = sg_kernel(r, n, d, (double)(p + 1), ce + (r + p) * W);
        }
    }
    double* out = malloc((size_t)(N * nch) * sizeof(double));
    for (int64_t ch = 0; ok && ch < nch; ch++) {
        const double* x = xb.data + ch;
        for (int64_t i = 0; i < N; i++) {
            double acc = 0.0;
            if (interp && i < r) {
                const double* w = ce + i * W;            /* first window, position i */
                for (int64_t j = 0; j < W; j++) acc += w[j] * x[j * nch];
            } else if (interp && i >= N - r) {
                const double* w = ce + (r + (i - (N - r))) * W;   /* last window */
                for (int64_t j = 0; j < W; j++) acc += w[j] * x[(N - W + j) * nch];
            } else if (i >= r && i < N - r) {
                /* interior: every tap in range, no bounds checks (same order) */
                const double* xp = x + (i - r) * nch;
                if (nch == 1) for (int64_t j = 0; j < W; j++) acc += c[j] * xp[j];
                else for (int64_t j = 0; j < W; j++) acc += c[j] * xp[j * nch];
            } else {
                for (int64_t j = 0; j < W; j++) {
                    int64_t t = i + j - r;
                    double v;
                    if (t >= 0 && t < N) v = x[t * nch];
                    else if (pad.mode == SIG_PAD_CONST) v = pad.cr;
                    else {
                        int64_t k = t < 0 ? -t : t - (N - 1);
                        int64_t ii = sig_pad_index(pad.mode, k, N);
                        if (t >= N) ii = (pad.mode == SIG_PAD_FIXED) ? N - 1
                                       : (pad.mode == SIG_PAD_PERIODIC) ? (t % N)
                                       : (N - 1 - sig_pad_index(pad.mode, k, N));
                        v = x[ii * nch];
                    }
                    acc += c[j] * v;
                }
            }
            out[i * nch + ch] = acc * scale;
        }
    }
    free(c); free(ce);
    Expr* result = NULL;
    if (ok) result = sig_emit(xb.like, xb.rank, xb.dims, out, false);
    else free(out);
    sig_buf_free(&xb);
    return result;
}
