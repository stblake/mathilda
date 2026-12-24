/* detrend.c — polynomial trend removal and polynomial division.
 *
 *   Detrend[x]                  remove the least-squares straight line
 *   Detrend[x, n]               remove the least-squares polynomial of degree
 *                               n (0: the mean)   (MATLAB detrend(x, n))
 *   Detrend[x, n, {b1, b2, ...}] fit each segment [1, b1), [b1, b2), ... on
 *                               its own (scipy.signal.detrend's bp: the
 *                               breakpoints are 1-based positions)
 *   PolynomialDeconvolve[b, a]  {q, r} with b == ListConvolve-style
 *                               polynomial product a q + r (descending
 *                               coefficients; r has Length[b] entries),
 *                               scipy.signal.deconvolve / MATLAB deconv
 *
 * A matrix x is time x channels. Machine precision.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iir.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "sym_names.h"

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Remove the degree-`deg` least-squares fit from y[0..L) (stride s), in
 * place. The abscissa is scaled to [-1, 1] for conditioning. */
static bool detrend_seg(double* y, int64_t L, ptrdiff_t s, int64_t deg) {
    if (L <= 0) return true;
    int64_t k = deg + 1;
    if (k > L) k = L;                    /* fewer points than coefficients: interpolate */
    double* M = malloc((size_t)(L * k) * sizeof(double));
    double* d = malloc((size_t)L * sizeof(double));
    double* c = malloc((size_t)k * sizeof(double));
    if (!M || !d || !c) { free(M); free(d); free(c); return false; }
    for (int64_t i = 0; i < L; i++) {
        double t = (L == 1) ? 0.0 : 2.0 * (double)i / (double)(L - 1) - 1.0, p = 1.0;
        for (int64_t j = 0; j < k; j++) { M[i * k + j] = p; p *= t; }
        d[i] = y[i * s];
    }
    bool ok = sig_lstsq(L, k, M, d);
    if (ok) {
        memcpy(c, d, (size_t)k * sizeof(double));
        for (int64_t i = 0; i < L; i++) {
            double t = (L == 1) ? 0.0 : 2.0 * (double)i / (double)(L - 1) - 1.0, v = 0.0;
            for (int64_t j = k - 1; j >= 0; j--) v = v * t + c[j];
            y[i * s] -= v;
        }
    }
    free(M); free(d); free(c);
    return ok;
}

Expr* builtin_detrend(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t deg = 1;
    if (argc >= 2) {
        if (A[1]->type != EXPR_INTEGER || A[1]->data.integer < 0) {
            if (sig_is_concrete(A[1])) {
                char* s = sig_str(A[1]);
                mth_message("Detrend", "deg", "%s is not a nonnegative integer.", s);
                free(s);
            }
            return NULL;
        }
        deg = A[1]->data.integer;
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t n = xb.n, nch = xb.nch;
    /* breakpoints: 1-based segment starts, strictly increasing, in (1, n] */
    int64_t* bp = malloc((size_t)(n + 2) * sizeof(int64_t));
    int64_t nbp = 0;
    bp[nbp++] = 0;
    if (argc == 3) {
        double* v = NULL; int64_t nv = 0;
        bool ok = is_list(A[2]) || A[2]->type == EXPR_NDARRAY;
        if (ok) ok = sig_vector_real(A[2], &v, &nv);
        for (int64_t i = 0; ok && i < nv; i++) {
            double b = v[i];
            if (b != floor(b) || b < 1.0 || b > (double)(n + 1)) { ok = false; break; }
            int64_t bi = (int64_t)b - 1;
            if (bi <= bp[nbp - 1] && !(nbp == 1 && bi == 0)) { ok = false; break; }
            if (bi > 0) bp[nbp++] = bi;
        }
        free(v);
        if (!ok) {
            if (sig_is_concrete(A[2])) {
                char* s = sig_str(A[2]);
                mth_message("Detrend", "bp", "%s is not an increasing list of positions in the signal.", s);
                free(s);
            }
            free(bp); sig_buf_free(&xb);
            return NULL;
        }
    }
    bp[nbp++] = n;
    double* out = malloc((size_t)(n * nch) * sizeof(double));
    memcpy(out, xb.data, (size_t)(n * nch) * sizeof(double));
    bool ok = true;
    for (int64_t c = 0; c < nch && ok; c++)
        for (int64_t s = 0; s + 1 < nbp && ok; s++)
            ok = detrend_seg(out + bp[s] * nch + c, bp[s + 1] - bp[s], nch, deg);
    free(bp);
    Expr* r = ok ? sig_emit(xb.like, xb.rank, xb.dims, out, false) : (free(out), (Expr*)NULL);
    sig_buf_free(&xb);
    return r;
}

/* ---- PolynomialDeconvolve -------------------------------------------------- */

Expr* builtin_polynomial_deconvolve(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* const* A = res->data.function.args;
    double *b, *a;
    int64_t nb, na;
    bool bc, ac;
    if (!sig_vector_cplx(A[0], &b, &nb, &bc)) return NULL;
    if (!sig_vector_cplx(A[1], &a, &na, &ac)) { free(b); return NULL; }
    if (na == 0 || (a[0] == 0.0 && a[1] == 0.0) || nb == 0) {
        mth_message("PolynomialDeconvolve", "div",
                    "The divisor must be a non-empty vector with a nonzero first coefficient.");
        free(a); free(b);
        return NULL;
    }
    bool cp = bc || ac;
    int64_t nq = nb - na + 1;
    if (nq < 0) nq = 0;
    size_t w = cp ? 2 : 1;
    double* q = calloc((size_t)(nq ? nq : 1) * w, sizeof(double));
    double* r = malloc((size_t)nb * w * sizeof(double));
    /* quotient: the impulse response of b/a over nq samples (scipy's lfilter
     * construction, so the rounding is scipy's) */
    if (nq > 0 && !cp) {
        /* Real: the long division itself, O(nq na). It IS the lfilter
         * construction's arithmetic: for an impulse input the transposed
         * direct form's state chain unrolls to
         *     q[k] = bn[k] - an[k] q[0] - an[k-1] q[1] - ... - an[1] q[k-1]
         * subtracted from the highest index down (bn = b/a0, an = a/a0; the
         * terms with an[i] = 0 and the 0 * b inputs are exact zeros). But
         * lfilter runs an order-(nb - 1) recurrence to get there: O(nq nb),
         * 1e8 multiply-adds for 10^4 / 7 (2x scipy, which does the same). */
        double a0 = a[0];
        double* an = malloc((size_t)na * sizeof(double));
        for (int64_t i = 0; i < na; i++) an[i] = a[2*i] / a0;
        for (int64_t k = 0; k < nq; k++) {
            double acc = b[2*k] / a0;
            int64_t top = k < na - 1 ? k : na - 1;
            for (int64_t i = top; i >= 1; i--) acc = acc - an[i] * q[k - i];
            q[k] = acc;
        }
        free(an);
    } else if (nq > 0) {
        SigLFilter f;
        double* bb = malloc((size_t)nb * 2 * sizeof(double));
        double* aa = malloc((size_t)na * 2 * sizeof(double));
        for (int64_t k = 0; k < nb; k++) { if (cp) { bb[2*k] = b[2*k]; bb[2*k+1] = b[2*k+1]; } else bb[k] = b[2*k]; }
        for (int64_t k = 0; k < na; k++) { if (cp) { aa[2*k] = a[2*k]; aa[2*k+1] = a[2*k+1]; } else aa[k] = a[2*k]; }
        sig_lfilter_init(&f, bb, nb, aa, na, cp);
        double* z = calloc((size_t)(f.m > 0 ? f.m : 1) * 2, sizeof(double));
        double* imp = calloc((size_t)nq * w, sizeof(double));
        imp[0] = 1.0;
        sig_lfilter_run(&f, imp, q, nq, 1, cp, z);
        sig_lfilter_free(&f);
        free(bb); free(aa); free(z); free(imp);
    }
    /* remainder r = b - a * q (full convolution, length nb) */
    for (int64_t k = 0; k < nb; k++) {
        double sr = b[2*k], si = cp ? b[2*k+1] : 0.0;
        for (int64_t i = 0; i < na; i++) {
            int64_t j = k - i;
            if (j < 0 || j >= nq) continue;
            double ar_ = a[2*i], ai_ = a[2*i+1];
            double qr = cp ? q[2*j] : q[j], qi = cp ? q[2*j+1] : 0.0;
            sr -= ar_ * qr - ai_ * qi;
            si -= ar_ * qi + ai_ * qr;
        }
        if (cp) { r[2*k] = sr; r[2*k+1] = si; } else r[k] = sr;
    }
    free(a); free(b);
    Expr* Q = sig_emit_vec(NULL, nq, q, cp);
    Expr* R = sig_emit_vec(NULL, nb, r, cp);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ Q, R }, 2);
}
