#include "eigen.h"
#include "eigen_internal.h"
#include "linalg.h"
#include "lapack.h"
#include "ndarray.h"
#include "ndlinalg.h"
#include "numarray.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "poly.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "common.h"
#include "numeric.h"
#include "mp_parallel.h"
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#if defined(USE_MPFR) && defined(USE_FLINT)
#include <flint/flint.h>
#include <flint/arb.h>
#endif


/* LAPACK-HOOK: replace with dsytrd when USE_LAPACK is set.
 *
 * Householder tridiagonalisation of a real symmetric n x n matrix `A`
 * (row-major, modified in place).  On return:
 *   diag[i]     = T_ii      for 0 <= i < n
 *   subdiag[i]  = T_{i+1,i} for 0 <= i < n-1
 *   Q (n*n)     = orthogonal accumulated reflectors, when `want_Q`.
 *
 * Algorithm: classic Householder reflectors applied symmetrically
 * via the rank-2 update A <- A - u q^T - q u^T where p = A u, K = u^T p / 2,
 * q = p - K u.  O(2 n^3 / 3) flops.  See Golub & Van Loan, Alg 8.3.1.
 *
 * Scratch buffers `u`, `p`, `q` (size n each) are caller-provided so
 * the inner loops never touch malloc/free.
 */
void direct_tridiag_real_sym(double* A, size_t n,
                                     double* diag, double* subdiag,
                                     double* Q, bool want_Q,
                                     double* u, double* p, double* q) {
    if (want_Q) {
        /* Q starts at identity; reflectors are applied from the right
         * so the columns of Q become the orthogonal eigenvectors of A
         * once symmetric QR finishes. */
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) Q[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (size_t k = 0; k + 2 < n; k++) {
        /* Compute Householder vector u for A[k+1:n, k]. */
        double sigma = 0.0;
        for (size_t i = k + 1; i < n; i++) {
            double v = A[i * n + k];
            sigma += v * v;
        }
        double xk1 = A[(k + 1) * n + k];
        if (sigma == 0.0) {
            subdiag[k] = xk1;
            continue;
        }
        /* sigma already contains xk1*xk1 (the loop runs i = k+1..n-1, and
         * xk1 = A[k+1, k] is the first such entry).  The cancellation-safe
         * form: alpha = -sign(xk1) * ||x||. */
        double norm_x = sqrt(sigma);
        double alpha = (xk1 >= 0.0) ? -norm_x : norm_x;

        /* u[k+1] = xk1 - alpha; u[i>k+1] = A[i, k];  then normalise. */
        u[k + 1] = xk1 - alpha;
        for (size_t i = k + 2; i < n; i++) u[i] = A[i * n + k];
        double unorm2 = u[k + 1] * u[k + 1];
        for (size_t i = k + 2; i < n; i++) unorm2 += u[i] * u[i];
        if (unorm2 == 0.0) {
            subdiag[k] = xk1;
            continue;
        }
        double unorm = sqrt(unorm2);
        for (size_t i = k + 1; i < n; i++) u[i] /= unorm;

        /* p = A_22 u   (only on the trailing sub-block) */
        for (size_t i = k + 1; i < n; i++) {
            double s = 0.0;
            for (size_t j = k + 1; j < n; j++) s += A[i * n + j] * u[j];
            p[i] = 2.0 * s;
        }
        /* K = u^T A u = (u^T p) / 2 (since p = 2 A u). */
        double K = 0.0;
        for (size_t i = k + 1; i < n; i++) K += u[i] * p[i];
        K *= 0.5;
        /* q = p - 2 K u.  The rank-2 update A <- A - u q^T - q u^T then
         * equals H A H for H = I - 2 u u^T (Golub & Van Loan Alg 8.3.1). */
        for (size_t i = k + 1; i < n; i++) q[i] = p[i] - 2.0 * K * u[i];

        /* A_22 -= u q^T + q u^T */
        for (size_t i = k + 1; i < n; i++) {
            for (size_t j = k + 1; j < n; j++) {
                A[i * n + j] -= u[i] * q[j] + q[i] * u[j];
            }
        }

        /* Set the new subdiagonal element and clear the eliminated
         * column / row entries explicitly (drift control). */
        subdiag[k] = alpha;
        A[(k + 1) * n + k] = alpha;
        A[k * n + (k + 1)] = alpha;
        for (size_t i = k + 2; i < n; i++) {
            A[i * n + k] = 0.0;
            A[k * n + i] = 0.0;
        }

        /* Q <- Q * H_k   (right multiplication; column i replaced by
         * Q_i - 2 (Q row . u) u_i).  Apply only to Q[*, k+1..n-1]. */
        if (want_Q) {
            for (size_t i = 0; i < n; i++) {
                double s = 0.0;
                for (size_t j = k + 1; j < n; j++) s += Q[i * n + j] * u[j];
                s *= 2.0;
                for (size_t j = k + 1; j < n; j++) Q[i * n + j] -= s * u[j];
            }
        }
    }

    /* Extract diagonal. */
    for (size_t i = 0; i < n; i++) diag[i] = A[i * n + i];
    /* The n-2 -> n-1 subdiagonal is already in A. */
    if (n >= 2) subdiag[n - 2] = A[(n - 1) * n + (n - 2)];
}

/* Implicit-shift symmetric tridiagonal QR with Wilkinson shift.
 *
 * LAPACK-HOOK: replace with dsteqr (or dstedc) when USE_LAPACK is set.
 *
 *   diag[0..n-1]    : in-place diagonal of the tridiagonal matrix
 *   sub [0..n-2]    : in-place sub/super-diagonal
 *   Q   (n*n)       : in-place orthogonal eigenvector accumulator,
 *                     when `want_Q`.  Caller initialises Q (typically
 *                     to the orthogonal matrix from the tridiag step).
 *
 * Iterates over the active sub-block, deflating when |sub[i]| falls
 * below |diag[i]|+|diag[i+1]| * relative_tol.  Returns 0 on success,
 * -1 if the maximum number of sweeps (30*n) is exceeded.  Stagnation
 * is exceptionally rare for symmetric tridiagonal inputs but we cap
 * to avoid theoretical hangs.
 */
int direct_symtridiag_qr(double* diag, double* sub, size_t n,
                                 double* Q, bool want_Q) {
    if (n == 0) return 0;
    const double rel_tol = 1e-14;   /* much tighter than chop threshold */
    const size_t max_sweeps = 30 * n;
    size_t sweeps = 0;

    size_t end = n;  /* active sub-block is [0..end-1]. */
    while (end > 1) {
        /* Find the largest m such that sub[m..end-2] are all "significant". */
        size_t m = end - 1;
        while (m > 0) {
            double tol = rel_tol * (fabs(diag[m - 1]) + fabs(diag[m]));
            if (fabs(sub[m - 1]) <= tol) { sub[m - 1] = 0.0; break; }
            m--;
        }
        if (m == end - 1) { end--; continue; }  /* deflated bottom */

        if (++sweeps > max_sweeps) return -1;

        /* Wilkinson shift on the trailing 2x2 block. */
        double d = (diag[end - 2] - diag[end - 1]) * 0.5;
        double e = sub[end - 2];
        double t = (d == 0.0) ? fabs(e)
                              : fabs(d) + sqrt(d * d + e * e);
        double sign_d = (d >= 0.0) ? 1.0 : -1.0;
        double mu = diag[end - 1] - sign_d * (e * e) / t;

        /* Implicit QR sweep on [m..end-1] using Givens rotations. */
        double x = diag[m] - mu;
        double z = sub[m];
        for (size_t k = m; k < end - 1; k++) {
            double c, s;
            double r = hypot(x, z);
            if (r == 0.0) { c = 1.0; s = 0.0; }
            else { c = x / r; s = z / r; }

            if (k > m) sub[k - 1] = r;

            double d_k    = diag[k];
            double d_k1   = diag[k + 1];
            double e_k    = sub[k];

            /* Two-sided Givens rotation Q^T A Q with Q = [c -s; s c]
             * (the rotation whose transpose annihilates z in [x; z]):
             *   d_k'   = c^2 d_k + 2 c s e_k + s^2 d_k1
             *   d_k1'  = s^2 d_k - 2 c s e_k + c^2 d_k1
             *   e_k'   = c s (d_k1 - d_k) + (c^2 - s^2) e_k
             */
            diag[k]     = c * c * d_k + 2.0 * c * s * e_k + s * s * d_k1;
            diag[k + 1] = s * s * d_k - 2.0 * c * s * e_k + c * c * d_k1;
            sub[k]      = c * s * (d_k1 - d_k) + (c * c - s * s) * e_k;

            /* Chase the bulge: rotation also affects sub[k+1] for k < end-2. */
            if (k + 1 < end - 1) {
                double t_next = sub[k + 1];
                x = sub[k];
                z = s * t_next;
                sub[k + 1] = c * t_next;
            }

            /* Update Q: post-multiply by the Givens rotation in columns
             * k and k+1.   Q_col_k  <- c Q_col_k + s Q_col_{k+1}
             *               Q_col_k1 <- -s Q_col_k + c Q_col_{k+1}    */
            if (want_Q) {
                for (size_t i = 0; i < n; i++) {
                    double qk  = Q[i * n + k];
                    double qk1 = Q[i * n + (k + 1)];
                    Q[i * n + k]       =  c * qk + s * qk1;
                    Q[i * n + (k + 1)] = -s * qk + c * qk1;
                }
            }
        }
    }
    return 0;
}

/* Sort eigenvalue indices into descending |lambda|, stable on ties.
 * Writes the permutation into `perm[0..n-1]`. */
void direct_sort_perm_desc_abs(const double* vals, size_t n,
                                       size_t* perm) {
    for (size_t i = 0; i < n; i++) perm[i] = i;
    /* Insertion sort: n is small for the matrix sizes we care about
     * and the comparison is cheap. */
    for (size_t i = 1; i < n; i++) {
        size_t cur = perm[i];
        double ac = fabs(vals[cur]);
        size_t j = i;
        while (j > 0) {
            double ap = fabs(vals[perm[j - 1]]);
            if (ap > ac || (ap == ac && perm[j - 1] < cur)) break;
            perm[j] = perm[j - 1];
            j--;
        }
        perm[j] = cur;
    }
}

/* Build the final List[Real,...] of eigenvalues from a sorted permutation. */
Expr* direct_build_real_eigenvalue_list(const double* vals, size_t n,
                                                const size_t* perm) {
    Expr** items = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        items[i] = expr_new_real(vals[perm[i]]);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return out;
}

/* Build the final List[List[Real,...], ...] of eigenvectors from a sorted
 * permutation.  Q is the n x n column-major-of-eigenvectors matrix in
 * row-major storage: Q[i, p] is the i-th component of the p-th
 * eigenvector. */
Expr* direct_build_real_eigenvector_list(const double* Q, size_t n,
                                                 const size_t* perm) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t k = 0; k < n; k++) {
        size_t col = perm[k];
        Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            comps[i] = expr_new_real(Q[i * n + col]);
        }
        rows[k] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
        free(comps);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    free(rows);
    return out;
}

/* Apply k-spec selection to an already-sorted (descending |lambda|)
 * result.  Returns a fresh List with the trimmed entries.  Mirrors
 * eigen_apply_k_spec but for Expr trees we already own. */
Expr* direct_apply_k_spec_list(Expr* full_list, Expr* k_spec) {
    if (!k_spec) return full_list;
    size_t count = full_list->data.function.arg_count;
    size_t result_count = count;
    bool from_end = false;
    if (k_spec->type == EXPR_INTEGER) {
        int64_t k = k_spec->data.integer;
        if (k >= 0) {
            result_count = ((size_t)k < count) ? (size_t)k : count;
        } else {
            int64_t abs_k = -k;
            result_count = ((size_t)abs_k < count) ? (size_t)abs_k : count;
            from_end = true;
        }
    } else if (k_spec->type == EXPR_FUNCTION
        && k_spec->data.function.head->type == EXPR_SYMBOL
        && k_spec->data.function.head->data.symbol.name == SYM_UpTo
        && k_spec->data.function.arg_count == 1
        && k_spec->data.function.args[0]->type == EXPR_INTEGER) {
        int64_t k = k_spec->data.function.args[0]->data.integer;
        result_count = ((size_t)k < count) ? (size_t)k : count;
    }

    Expr** items = result_count
        ? (Expr**)malloc(sizeof(Expr*) * result_count) : NULL;
    if (from_end) {
        size_t start = count - result_count;
        for (size_t i = 0; i < start; i++)
            expr_free(full_list->data.function.args[i]);
        for (size_t i = 0; i < result_count; i++)
            items[i] = full_list->data.function.args[start + i];
    } else {
        for (size_t i = 0; i < result_count; i++)
            items[i] = full_list->data.function.args[i];
        for (size_t i = result_count; i < count; i++)
            expr_free(full_list->data.function.args[i]);
    }
    free(full_list->data.function.args);
    full_list->data.function.args = items;
    full_list->data.function.arg_count = result_count;
    return full_list;
}

/* Finish a WANT_* kernel: the k-spec applied to each part that was computed,
 * and -- for MATEIGEN_WANT_BOTH (Eigensystem) -- the pair {values, vectors},
 * both from the one decomposition, in the same sorted order. */
Expr* direct_finish(Expr* vals, Expr* vecs, Expr* k_spec) {
    if (vals) vals = direct_apply_k_spec_list(vals, k_spec);
    if (vecs) vecs = direct_apply_k_spec_list(vecs, k_spec);
    if (vals && vecs)
        return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ vals, vecs }, 2);
    return vals ? vals : vecs;
}

/* ---------- Real non-symmetric Direct: Hessenberg + Francis QR ------ *
 *                                                                       *
 *  For a general real n x n matrix, eigenvalues are extracted by:       *
 *    1. Householder reduction to upper Hessenberg form.                 *
 *    2. Implicit double-shift QR (Francis) sweeps over the Hessenberg,  *
 *       deflating off-diagonal entries until the matrix is quasi-       *
 *       triangular (Schur form: 1x1 diagonal blocks for real            *
 *       eigenvalues, 2x2 blocks for complex conjugate pairs).           *
 *    3. Read eigenvalues off the Schur form.                            *
 *                                                                       *
 *  Eigenvectors require Q accumulation through both reduction and QR    *
 *  sweeps and arrive in step 2b (this commit covers eigenvalues only).  *
 *                                                                       *
 *  LAPACK-HOOK: dgehrd for step 1, dhseqr for step 2, dtrevc3 +         *
 *  dorghr for the eigenvector back-transform in step 2b.                *
 * --------------------------------------------------------------------- */

/* Householder reduction of an n x n matrix `A` (row-major, modified in
 * place) to upper Hessenberg form.  When `Q` is non-NULL the caller
 * passes a pre-initialised n x n identity matrix that this routine
 * post-multiplies by each Householder reflector, producing the
 * orthogonal back-transformation Q with Q^T A_in Q = A_out + (Schur).
 *
 * Scratch buffer `u` (size n) is caller-provided.
 *
 * LAPACK-HOOK: dgehrd (+ dorghr to materialise Q from the reflectors). */
void direct_hessenberg_real(double* A, size_t n, double* u, double* Q) {
    for (size_t k = 0; k + 2 < n; k++) {
        /* Householder vector for column k below the sub-diagonal. */
        double sigma = 0.0;
        for (size_t i = k + 1; i < n; i++) {
            double v = A[i * n + k];
            sigma += v * v;
        }
        if (sigma == 0.0) continue;
        double xk1 = A[(k + 1) * n + k];
        double norm_x = sqrt(sigma);
        double alpha = (xk1 >= 0.0) ? -norm_x : norm_x;
        u[k + 1] = xk1 - alpha;
        for (size_t i = k + 2; i < n; i++) u[i] = A[i * n + k];
        double unorm2 = u[k + 1] * u[k + 1];
        for (size_t i = k + 2; i < n; i++) unorm2 += u[i] * u[i];
        if (unorm2 == 0.0) continue;
        double unorm = sqrt(unorm2);
        for (size_t i = k + 1; i < n; i++) u[i] /= unorm;

        /* Left multiply: A[k+1..n-1, :] <- H * A[k+1..n-1, :] */
        for (size_t j = 0; j < n; j++) {
            double s = 0.0;
            for (size_t i = k + 1; i < n; i++) s += u[i] * A[i * n + j];
            s *= 2.0;
            for (size_t i = k + 1; i < n; i++) A[i * n + j] -= s * u[i];
        }
        /* Right multiply: A[:, k+1..n-1] <- A[:, k+1..n-1] * H */
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (size_t j = k + 1; j < n; j++) s += A[i * n + j] * u[j];
            s *= 2.0;
            for (size_t j = k + 1; j < n; j++) A[i * n + j] -= s * u[j];
        }

        /* Q <- Q * H_k (right-multiply by reflector on cols k+1..n-1). */
        if (Q) {
            for (size_t i = 0; i < n; i++) {
                double s = 0.0;
                for (size_t j = k + 1; j < n; j++) s += Q[i * n + j] * u[j];
                s *= 2.0;
                for (size_t j = k + 1; j < n; j++) Q[i * n + j] -= s * u[j];
            }
        }

        /* Tidy up: explicit subdiag and zero below it. */
        A[(k + 1) * n + k] = alpha;
        for (size_t i = k + 2; i < n; i++) A[i * n + k] = 0.0;
    }
}

/* One Francis double-shift QR step applied to the active sub-block
 * H[q..p-1, q..p-1] of an upper Hessenberg matrix.  The shift pair is
 * derived from the eigenvalues of the trailing 2x2 block H[p-2:p-1,
 * p-2:p-1] (real or complex; real arithmetic throughout since the
 * shift pair is a conjugate pair when complex).
 *
 * Bulge chasing uses Householder reflectors of size 3 (size 2 at the
 * very end of the chase).  Sub-block size p - q must be >= 3.
 *
 * When `Q` is non-NULL each bulge-chase reflector also right-multiplies
 * Q so the caller can extract eigenvectors from the final Schur form.
 *
 * LAPACK-HOOK: this is the inner loop body of dhseqr / dlahqr. */
static void direct_francis_step(double* H, size_t n, size_t q, size_t p,
                                 double* Q) {
    double h11 = H[(p - 2) * n + (p - 2)];
    double h12 = H[(p - 2) * n + (p - 1)];
    double h21 = H[(p - 1) * n + (p - 2)];
    double h22 = H[(p - 1) * n + (p - 1)];
    double s = h11 + h22;                       /* trace of trailing 2x2 */
    double t = h11 * h22 - h12 * h21;           /* det of trailing 2x2   */

    /* First three entries of M's first column for the active block. */
    double g11 = H[q * n + q];
    double g12 = H[q * n + (q + 1)];
    double g21 = H[(q + 1) * n + q];
    double g22 = H[(q + 1) * n + (q + 1)];
    double g32 = H[(q + 2) * n + (q + 1)];
    double x = g11 * g11 + g12 * g21 - s * g11 + t;
    double y = g21 * (g11 + g22 - s);
    double z = g21 * g32;

    for (size_t k = q; k + 2 < p; k++) {
        /* 3-element Householder for (x, y, z). */
        double sig = x * x + y * y + z * z;
        if (sig == 0.0) {
            /* Skip degenerate step; advance and continue. */
            x = H[(k + 1) * n + k];
            y = H[(k + 2) * n + k];
            z = (k + 3 < p) ? H[(k + 3) * n + k] : 0.0;
            continue;
        }
        double norm_v = sqrt(sig);
        double a = (x >= 0.0) ? -norm_v : norm_v;
        double u1 = x - a;
        double u2 = y;
        double u3 = z;
        double un2 = u1 * u1 + u2 * u2 + u3 * u3;
        double un = sqrt(un2);
        u1 /= un; u2 /= un; u3 /= un;

        /* Apply P from the left to rows (k, k+1, k+2). */
        size_t col_start = (k > q) ? k - 1 : q;
        for (size_t j = col_start; j < n; j++) {
            double s0 = (u1 * H[k * n + j]
                       + u2 * H[(k + 1) * n + j]
                       + u3 * H[(k + 2) * n + j]) * 2.0;
            H[k * n + j]       -= s0 * u1;
            H[(k + 1) * n + j] -= s0 * u2;
            H[(k + 2) * n + j] -= s0 * u3;
        }
        /* P was built to annihilate the bulge H[k+1..k+2, k-1]; store the
         * exact zeros, not the rounding residue (see direct_francis_step_M). */
        if (k > q) {
            H[(k + 1) * n + (k - 1)] = 0.0;
            H[(k + 2) * n + (k - 1)] = 0.0;
        }
        /* Apply P from the right to cols (k, k+1, k+2). */
        size_t row_end = (k + 3 < p) ? (k + 3) : (p - 1);
        for (size_t i = 0; i <= row_end; i++) {
            double s0 = (H[i * n + k]       * u1
                       + H[i * n + (k + 1)] * u2
                       + H[i * n + (k + 2)] * u3) * 2.0;
            H[i * n + k]       -= s0 * u1;
            H[i * n + (k + 1)] -= s0 * u2;
            H[i * n + (k + 2)] -= s0 * u3;
        }
        /* Q <- Q * P (right-multiply by reflector on cols k, k+1, k+2). */
        if (Q) {
            for (size_t i = 0; i < n; i++) {
                double s0 = (Q[i * n + k]       * u1
                           + Q[i * n + (k + 1)] * u2
                           + Q[i * n + (k + 2)] * u3) * 2.0;
                Q[i * n + k]       -= s0 * u1;
                Q[i * n + (k + 1)] -= s0 * u2;
                Q[i * n + (k + 2)] -= s0 * u3;
            }
        }

        x = H[(k + 1) * n + k];
        y = H[(k + 2) * n + k];
        z = (k + 3 < p) ? H[(k + 3) * n + k] : 0.0;
    }

    /* Final 2-element Householder on (x, y) at rows (p-2, p-1). */
    {
        size_t k = p - 2;
        double norm_v = sqrt(x * x + y * y);
        if (norm_v == 0.0) return;
        double a = (x >= 0.0) ? -norm_v : norm_v;
        double u1 = x - a;
        double u2 = y;
        double un2 = u1 * u1 + u2 * u2;
        double un = sqrt(un2);
        u1 /= un; u2 /= un;
        size_t col_start = k - 1;
        for (size_t j = col_start; j < n; j++) {
            double s0 = (u1 * H[k * n + j]
                       + u2 * H[(k + 1) * n + j]) * 2.0;
            H[k * n + j]       -= s0 * u1;
            H[(k + 1) * n + j] -= s0 * u2;
        }
        H[(k + 1) * n + (k - 1)] = 0.0;   /* annihilated by construction */
        for (size_t i = 0; i < p; i++) {
            double s0 = (H[i * n + k] * u1
                       + H[i * n + (k + 1)] * u2) * 2.0;
            H[i * n + k]       -= s0 * u1;
            H[i * n + (k + 1)] -= s0 * u2;
        }
        if (Q) {
            for (size_t i = 0; i < n; i++) {
                double s0 = (Q[i * n + k]       * u1
                           + Q[i * n + (k + 1)] * u2) * 2.0;
                Q[i * n + k]       -= s0 * u1;
                Q[i * n + (k + 1)] -= s0 * u2;
            }
        }
    }
}

/* When a trailing 2x2 block has REAL eigenvalues we need to triangularise
 * it (drive the sub-diagonal to zero) before deflating, otherwise the
 * Schur form is non-triangular and back-substitution returns the wrong
 * eigenvector.  Apply a Givens rotation whose first column is the
 * eigenvector for one of the two real eigenvalues; after the similarity
 * the (i+1, i) entry is zero and the two real eigenvalues sit on the
 * diagonal.  Caller deflates them as two 1x1 blocks on the next QR
 * iteration.
 *
 * The block is at rows / cols (p-2, p-1).  Q is right-multiplied when
 * non-NULL so the caller can recover eigenvectors via back-transform. */
static void direct_split_2x2_real(double* H, size_t n, size_t p, double* Q) {
    size_t i = p - 2;
    double a = H[i * n + i];
    double b = H[i * n + (i + 1)];
    double c = H[(i + 1) * n + i];
    double d = H[(i + 1) * n + (i + 1)];
    double tr = a + d;
    double det = a * d - b * c;
    double disc = tr * tr - 4.0 * det;
    if (disc < 0.0) return;             /* complex; caller handles it */
    double sq = sqrt(disc);
    double lam = (tr + sq) * 0.5;       /* larger eigenvalue */
    double v0 = lam - d;
    double v1 = c;
    double r = sqrt(v0 * v0 + v1 * v1);
    if (r == 0.0) return;
    double cs = v0 / r;
    double sn = v1 / r;
    /* Left-multiply rows (i, i+1) of H by G^T = [[cs, sn], [-sn, cs]]. */
    for (size_t j = 0; j < n; j++) {
        double r0 = H[i * n + j];
        double r1 = H[(i + 1) * n + j];
        H[i * n + j]       =  cs * r0 + sn * r1;
        H[(i + 1) * n + j] = -sn * r0 + cs * r1;
    }
    /* Right-multiply cols (i, i+1) of H by G = [[cs, -sn], [sn, cs]]. */
    for (size_t k = 0; k < n; k++) {
        double c0 = H[k * n + i];
        double c1 = H[k * n + (i + 1)];
        H[k * n + i]       =  cs * c0 + sn * c1;
        H[k * n + (i + 1)] = -sn * c0 + cs * c1;
    }
    if (Q) {
        for (size_t k = 0; k < n; k++) {
            double c0 = Q[k * n + i];
            double c1 = Q[k * n + (i + 1)];
            Q[k * n + i]       =  cs * c0 + sn * c1;
            Q[k * n + (i + 1)] = -sn * c0 + cs * c1;
        }
    }
    H[(i + 1) * n + i] = 0.0;
}

/* Drive Francis QR sweeps on an upper Hessenberg matrix `H` until it
 * reaches quasi-triangular (Schur) form.  Eigenvalues are written into
 * eval_re / eval_im in Schur position order (NOT in sort order -- the
 * caller is responsible for sorting via direct_sort_perm_desc_abs_complex).
 *
 * When `Q` is non-NULL each bulge-chase reflector right-multiplies Q so
 * the caller can extract eigenvectors from the final Schur form via
 * back-substitution + back-transformation.
 *
 * Returns 0 on success, -1 if the maximum number of total Francis
 * sweeps (30 * n) is exceeded without convergence.
 *
 * LAPACK-HOOK: dhseqr. */
int direct_qr_real_general(double* H, size_t n,
                                    double* eval_re, double* eval_im,
                                    double* Q) {
    const double eps = 1e-14;
    const size_t max_iter = 30 * n;
    size_t iter = 0;
    size_t p = n;

    while (p > 0) {
        if (p == 1) {
            eval_re[0] = H[0];
            eval_im[0] = 0.0;
            break;
        }
        if (iter++ > max_iter) return -1;

        /* Find largest q in [1..p-1] such that H[q, q-1] is negligible
         * (deflation point).  q = 0 means the whole [0..p-1] block is
         * unreduced. */
        size_t q = p - 1;
        while (q > 0) {
            double tol = eps * (fabs(H[(q - 1) * n + (q - 1)])
                              + fabs(H[q * n + q]));
            if (fabs(H[q * n + (q - 1)]) <= tol) {
                H[q * n + (q - 1)] = 0.0;
                break;
            }
            q -= 1;
        }

        if (q == p - 1) {
            /* Trailing 1x1 block deflated -- real eigenvalue. */
            eval_re[p - 1] = H[(p - 1) * n + (p - 1)];
            eval_im[p - 1] = 0.0;
            p -= 1;
            iter = 0;
            continue;
        }
        if (q == p - 2) {
            /* Trailing 2x2 block. */
            double a = H[(p - 2) * n + (p - 2)];
            double b = H[(p - 2) * n + (p - 1)];
            double c = H[(p - 1) * n + (p - 2)];
            double d = H[(p - 1) * n + (p - 1)];
            double tr = a + d;
            double det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            if (disc < 0.0) {
                /* Complex conjugate pair: deflate the entire 2x2 block. */
                double sq = sqrt(-disc);
                eval_re[p - 2] = tr * 0.5;
                eval_im[p - 2] =  sq * 0.5;
                eval_re[p - 1] = tr * 0.5;
                eval_im[p - 1] = -sq * 0.5;
                p -= 2;
                iter = 0;
                continue;
            }
            /* Real eigenvalues.  Store the analytic values (more
             * accurate than re-reading after the Givens roundoff),
             * then triangularise the block via a Givens similarity
             * so the Schur form is properly upper triangular and
             * back-substitution can recover eigenvectors. */
            double sq2 = sqrt(disc);
            eval_re[p - 2] = (tr + sq2) * 0.5;
            eval_im[p - 2] = 0.0;
            eval_re[p - 1] = (tr - sq2) * 0.5;
            eval_im[p - 1] = 0.0;
            direct_split_2x2_real(H, n, p, Q);
            /* After the split H[p-2, p-2] = larger eigenvalue and
             * H[p-1, p-1] = smaller, with H[p-1, p-2] = 0.  Overwrite
             * the diagonal entries with the analytic eigenvalues so
             * back-substitution uses values matching eval_re. */
            H[(p - 2) * n + (p - 2)] = eval_re[p - 2];
            H[(p - 1) * n + (p - 1)] = eval_re[p - 1];
            p -= 2;
            iter = 0;
            continue;
        }

        direct_francis_step(H, n, q, p, Q);
    }
    return 0;
}

/* Sort permutation by descending |lambda| (stable) where each lambda
 * is given by its real and imaginary parts. */
void direct_sort_perm_desc_abs_complex(const double* re,
                                                const double* im,
                                                size_t n, size_t* perm) {
    for (size_t i = 0; i < n; i++) perm[i] = i;
    for (size_t i = 1; i < n; i++) {
        size_t cur = perm[i];
        double ac = hypot(re[cur], im[cur]);
        size_t j = i;
        while (j > 0) {
            size_t prev = perm[j - 1];
            double ap = hypot(re[prev], im[prev]);
            if (ap > ac || (ap == ac && prev < cur)) break;
            perm[j] = perm[j - 1];
            j--;
        }
        perm[j] = cur;
    }
}

/* Build a List of eigenvalues from real / imaginary parts in the order
 * given by `perm`.  Real eigenvalues become EXPR_REAL; complex pairs
 * become Complex[re, im]. */
Expr* direct_build_complex_eigenvalue_list(const double* re,
                                                    const double* im,
                                                    size_t n,
                                                    const size_t* perm) {
    Expr** items = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        size_t idx = perm[i];
        if (im[idx] == 0.0) {
            items[i] = expr_new_real(re[idx]);
        } else {
            Expr** comp_args = (Expr**)malloc(sizeof(Expr*) * 2);
            comp_args[0] = expr_new_real(re[idx]);
            comp_args[1] = expr_new_real(im[idx]);
            items[i] = expr_new_function(expr_new_symbol(SYM_Complex),
                                          comp_args, 2);
            free(comp_args);
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return out;
}

/* ---- Eigenvectors from Schur form ----------------------------------- *
 *                                                                       *
 *  After Hessenberg + Francis QR we have H = Q^T A Q in quasi-          *
 *  triangular Schur form (1x1 blocks for real eigenvalues, 2x2 blocks   *
 *  for complex conjugate pairs).  Eigenvectors of A are obtained by:    *
 *    1. Solving (H - lambda I) v_schur = 0 by back-substitution in the  *
 *       Schur basis (real and complex variants below).                  *
 *    2. Back-transforming: v_A = Q v_schur.                             *
 *    3. Normalising to unit 2-norm.                                     *
 *                                                                       *
 *  LAPACK-HOOK: dtrevc3 handles steps 1-2 in one call when USE_LAPACK   *
 *  is wired (dorghr materialises Q from the Hessenberg reflectors).     *
 * --------------------------------------------------------------------- */

/* Back-substitute for the eigenvector of a Schur quasi-triangular matrix
 * H corresponding to a real eigenvalue at Schur position k.  Writes the
 * Schur-basis eigenvector into v (length n; v[i] = 0 for i > k). */
static void schur_eigvec_real(const double* H, size_t n, size_t k,
                                double lambda, double* v) {
    for (size_t i = 0; i < n; i++) v[i] = 0.0;
    v[k] = 1.0;
    if (k == 0) return;

    size_t i = k;
    while (i > 0) {
        i--;
        bool is_2x2 = (i > 0) && (H[i * n + (i - 1)] != 0.0);
        if (is_2x2) {
            /* Solve 2x2 system coupling v[i-1] and v[i] (the rows of the
             * 2x2 block).  Right-hand side = -sum of already-known
             * components weighted by the off-diagonal entries. */
            double rhs1 = 0.0, rhs2 = 0.0;
            for (size_t j = i + 1; j <= k; j++) {
                rhs1 += H[(i - 1) * n + j] * v[j];
                rhs2 += H[i * n + j] * v[j];
            }
            rhs1 = -rhs1; rhs2 = -rhs2;
            double a = H[(i - 1) * n + (i - 1)] - lambda;
            double b = H[(i - 1) * n + i];
            double c = H[i * n + (i - 1)];
            double d = H[i * n + i] - lambda;
            double det = a * d - b * c;
            if (fabs(det) < 1e-300) {
                v[i - 1] = 0.0; v[i] = 0.0;
            } else {
                v[i - 1] = (d * rhs1 - b * rhs2) / det;
                v[i]     = (a * rhs2 - c * rhs1) / det;
            }
            i--;                            /* skip the row we just used */
        } else {
            double rhs = 0.0;
            for (size_t j = i + 1; j <= k; j++) rhs += H[i * n + j] * v[j];
            double diag = H[i * n + i] - lambda;
            if (fabs(diag) < 1e-300) {
                v[i] = 0.0;                 /* defective: leave zero */
            } else {
                v[i] = -rhs / diag;
            }
        }
    }
}

/* Back-substitute for the complex eigenvector of a Schur quasi-triangular
 * H corresponding to the complex eigenvalue lambda = a + i b (b > 0) at
 * Schur positions (k, k+1).  Writes real / imaginary parts of the Schur-
 * basis eigenvector into v_re / v_im (length n; both 0 above k+1). */
static void schur_eigvec_complex(const double* H, size_t n, size_t k,
                                   double a, double b,
                                   double* v_re, double* v_im) {
    for (size_t i = 0; i < n; i++) { v_re[i] = 0.0; v_im[i] = 0.0; }
    /* Initial values from the 2x2 block at (k, k+1):
     *   2x2 = [[alpha, beta], [gamma, delta]], eigenvalues lambda, conj(lambda)
     *   eigenvector for lambda: x_1 = 1, x_0 = (lambda - delta) / gamma.
     *   lambda - delta = (a - delta) + i b. */
    double delta = H[(k + 1) * n + (k + 1)];
    double gamma = H[(k + 1) * n + k];
    if (gamma == 0.0) {
        /* Shouldn't happen for an unreduced 2x2 block; bail. */
        v_re[k] = 1.0;
        v_re[k + 1] = 0.0;
        return;
    }
    v_re[k]     = (a - delta) / gamma;
    v_im[k]     = b / gamma;
    v_re[k + 1] = 1.0;
    v_im[k + 1] = 0.0;

    if (k == 0) return;
    size_t i = k;
    while (i > 0) {
        i--;
        bool is_2x2 = (i > 0) && (H[i * n + (i - 1)] != 0.0);
        if (is_2x2) {
            /* Two complex equations -> 2x2 complex system in
             *   (v[i-1], v[i]).  Solve via complex 2x2 inverse. */
            double rhs_u_top = 0.0, rhs_v_top = 0.0;
            double rhs_u_bot = 0.0, rhs_v_bot = 0.0;
            for (size_t j = i + 1; j <= k + 1; j++) {
                rhs_u_top += H[(i - 1) * n + j] * v_re[j];
                rhs_v_top += H[(i - 1) * n + j] * v_im[j];
                rhs_u_bot += H[i * n + j] * v_re[j];
                rhs_v_bot += H[i * n + j] * v_im[j];
            }
            /* Coeff matrix (complex):
             *   [(a11 - lambda)  a12 ]
             *   [   a21         (a22 - lambda)]
             * = [[A_re + i A_im, B_re + i B_im],
             *    [C_re + i C_im, D_re + i D_im]] */
            double A_re = H[(i - 1) * n + (i - 1)] - a, A_im = -b;
            double B_re = H[(i - 1) * n + i],            B_im = 0.0;
            double C_re = H[i * n + (i - 1)],            C_im = 0.0;
            double D_re = H[i * n + i] - a,              D_im = -b;
            /* det = A D - B C  (complex) */
            double det_re = (A_re * D_re - A_im * D_im)
                          - (B_re * C_re - B_im * C_im);
            double det_im = (A_re * D_im + A_im * D_re)
                          - (B_re * C_im + B_im * C_re);
            double det_mag2 = det_re * det_re + det_im * det_im;
            if (det_mag2 < 1e-300) {
                v_re[i - 1] = 0.0; v_im[i - 1] = 0.0;
                v_re[i] = 0.0; v_im[i] = 0.0;
            } else {
                /* RHS (negated). */
                double r1_re = -rhs_u_top, r1_im = -rhs_v_top;
                double r2_re = -rhs_u_bot, r2_im = -rhs_v_bot;
                /* v[i-1] = (D r1 - B r2) / det */
                double num1_re = (D_re * r1_re - D_im * r1_im)
                               - (B_re * r2_re - B_im * r2_im);
                double num1_im = (D_re * r1_im + D_im * r1_re)
                               - (B_re * r2_im + B_im * r2_re);
                /* v[i]   = (A r2 - C r1) / det */
                double num2_re = (A_re * r2_re - A_im * r2_im)
                               - (C_re * r1_re - C_im * r1_im);
                double num2_im = (A_re * r2_im + A_im * r2_re)
                               - (C_re * r1_im + C_im * r1_re);
                /* (p + iq) / (det_re + i det_im) = (p det_re + q det_im
                 *   + i (q det_re - p det_im)) / det_mag2 */
                v_re[i - 1] = (num1_re * det_re + num1_im * det_im) / det_mag2;
                v_im[i - 1] = (num1_im * det_re - num1_re * det_im) / det_mag2;
                v_re[i]     = (num2_re * det_re + num2_im * det_im) / det_mag2;
                v_im[i]     = (num2_im * det_re - num2_re * det_im) / det_mag2;
            }
            i--;
        } else {
            /* Single complex equation: (H[i,i] - lambda) v[i] = -rhs. */
            double rhs_u = 0.0, rhs_v = 0.0;
            for (size_t j = i + 1; j <= k + 1; j++) {
                rhs_u += H[i * n + j] * v_re[j];
                rhs_v += H[i * n + j] * v_im[j];
            }
            double diag_re = H[i * n + i] - a;
            double diag_im = -b;
            double denom = diag_re * diag_re + diag_im * diag_im;
            if (denom < 1e-300) {
                v_re[i] = 0.0; v_im[i] = 0.0;
            } else {
                double num_re = -rhs_u, num_im = -rhs_v;
                v_re[i] = (num_re * diag_re + num_im * diag_im) / denom;
                v_im[i] = (num_im * diag_re - num_re * diag_im) / denom;
            }
        }
    }
}

/* Compute eigenvectors of A from the Schur form H and back-transformation
 * Q, in sorted (descending |lambda|) order.  V_re / V_im are n x n
 * row-major arrays where row k = sorted-k-th eigenvector. */
void schur_compute_eigvecs(const double* H, const double* Q,
                                    size_t n,
                                    const double* eval_re, const double* eval_im,
                                    const size_t* perm,
                                    double* V_re, double* V_im) {
    double* v_schur_re = (double*)malloc(sizeof(double) * n);
    double* v_schur_im = (double*)malloc(sizeof(double) * n);
    double* w_re       = (double*)malloc(sizeof(double) * n);
    double* w_im       = (double*)malloc(sizeof(double) * n);

    size_t* inv_perm = (size_t*)malloc(sizeof(size_t) * n);
    for (size_t i = 0; i < n; i++) inv_perm[perm[i]] = i;

    size_t k = 0;
    while (k < n) {
        if (eval_im[k] == 0.0) {
            /* Real eigenvalue at Schur position k. */
            schur_eigvec_real(H, n, k, eval_re[k], v_schur_re);
            /* w = Q . v_schur. */
            for (size_t i = 0; i < n; i++) {
                double s = 0.0;
                for (size_t j = 0; j <= k; j++) s += Q[i * n + j] * v_schur_re[j];
                w_re[i] = s;
            }
            double norm2 = 0.0;
            for (size_t i = 0; i < n; i++) norm2 += w_re[i] * w_re[i];
            double inv = (norm2 > 0.0) ? 1.0 / sqrt(norm2) : 1.0;
            size_t sp = inv_perm[k];
            for (size_t i = 0; i < n; i++) {
                V_re[sp * n + i] = w_re[i] * inv;
                V_im[sp * n + i] = 0.0;
            }
            k++;
        } else {
            /* Complex pair at Schur positions k, k+1.  eval_im[k] is the
             * "+imag" root (the QR loop writes them in this order). */
            double a = eval_re[k];
            double b = fabs(eval_im[k]);
            schur_eigvec_complex(H, n, k, a, b, v_schur_re, v_schur_im);
            for (size_t i = 0; i < n; i++) {
                double s_re = 0.0, s_im = 0.0;
                for (size_t j = 0; j <= k + 1; j++) {
                    s_re += Q[i * n + j] * v_schur_re[j];
                    s_im += Q[i * n + j] * v_schur_im[j];
                }
                w_re[i] = s_re;
                w_im[i] = s_im;
            }
            double norm2 = 0.0;
            for (size_t i = 0; i < n; i++) {
                norm2 += w_re[i] * w_re[i] + w_im[i] * w_im[i];
            }
            double inv = (norm2 > 0.0) ? 1.0 / sqrt(norm2) : 1.0;
            size_t sp1 = inv_perm[k];       /* +imag eigenvalue */
            size_t sp2 = inv_perm[k + 1];   /* -imag eigenvalue */
            for (size_t i = 0; i < n; i++) {
                double r = w_re[i] * inv;
                double m = w_im[i] * inv;
                V_re[sp1 * n + i] = r;  V_im[sp1 * n + i] =  m;
                V_re[sp2 * n + i] = r;  V_im[sp2 * n + i] = -m;
            }
            k += 2;
        }
    }

    free(v_schur_re); free(v_schur_im);
    free(w_re); free(w_im);
    free(inv_perm);
}

/* Emit a List of List of (Real or Complex[re, im]) for the eigenvector
 * matrix V (rows = eigenvectors).  Entries with V_im[i,j] == 0 become
 * Real; others become Complex[re, im]. */
static Expr* direct_build_complex_eigenvector_list(const double* V_re,
                                                     const double* V_im,
                                                     size_t n) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t k = 0; k < n; k++) {
        Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            double r = V_re[k * n + i];
            double m = V_im[k * n + i];
            if (m == 0.0) {
                comps[i] = expr_new_real(r);
            } else {
                Expr** args = (Expr**)malloc(sizeof(Expr*) * 2);
                args[0] = expr_new_real(r);
                args[1] = expr_new_real(m);
                comps[i] = expr_new_function(expr_new_symbol(SYM_Complex), args, 2);
                free(args);
            }
        }
        rows[k] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
        free(comps);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    free(rows);
    return out;
}

/* Top-level "Direct" kernel for real non-symmetric machine-precision
 * input.  When WANT_VALUES, returns a List of eigenvalues sorted by
 * descending |lambda| (Real or Complex[re, im]).  When WANT_VECTORS,
 * returns a List of List of eigenvector components in the same sorted
 * order.  Returns NULL on convergence failure -- caller falls back to
 * the symbolic path. */
static Expr* direct_real_general_machine(const MatD* A, MateigenWant want,
                                          Expr* k_spec) {
    size_t n = A->n;
    if (n == 0) return NULL;

    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

#ifdef USE_LAPACK
    /* LAPACK dgeev for the general real machine eigenproblem: blocked
     * Hessenberg + Francis QR, faster than the in-file version. Eigenvalues
     * (and, for want_Q, VR's conjugate-pair-packed eigenvectors) feed the SAME
     * sort/build helpers, so order and unit-2-norm normalisation match the
     * fallback. dgeev works column-major, so the row-major A is loaded
     * transposed -- eigenvalues are transpose-invariant and VR then holds the
     * RIGHT eigenvectors of A. On any failure the hand-rolled kernel runs. */
    if (mathilda_lapack_probe()) {
        double* Ac = (double*)malloc(sizeof(double) * n * n);
        double* wr = (double*)malloc(sizeof(double) * n);
        double* wi = (double*)malloc(sizeof(double) * n);
        double* VR = want_Q ? (double*)malloc(sizeof(double) * n * n) : NULL;
        if (Ac && wr && wi && (!want_Q || VR)) {
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++)
                    Ac[i + j * n] = A->re[i * n + j];  /* row-major -> col-major */
            int info = want_Q
                ? mat_lapack_dgeev((int)n, Ac, (int)n, wr, wi, VR, (int)n)
                : mat_lapack_dgeev_values((int)n, Ac, (int)n, wr, wi);
            if (info == 0) {
                size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
                direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
                Expr* out = NULL;
                Expr* out_vecs = NULL;
                if (want_Q) {
                    double* Vr = (double*)malloc(sizeof(double) * n * n);
                    double* Vi = (double*)malloc(sizeof(double) * n * n);
                    for (size_t s = 0; s < n; s++) {
                        size_t jj = perm[s];
                        double norm2 = 0.0;
                        for (size_t i = 0; i < n; i++) {
                            double re, im;  /* dgeev packs pairs, wi>0 first */
                            if (wi[jj] == 0.0)      { re = VR[i + jj * n];       im = 0.0; }
                            else if (wi[jj] > 0.0)  { re = VR[i + jj * n];       im = VR[i + (jj + 1) * n]; }
                            else                    { re = VR[i + (jj - 1) * n]; im = -VR[i + jj * n]; }
                            Vr[s * n + i] = re; Vi[s * n + i] = im;
                            norm2 += re * re + im * im;
                        }
                        double inv = (norm2 > 0.0) ? 1.0 / sqrt(norm2) : 1.0;
                        for (size_t i = 0; i < n; i++) { Vr[s * n + i] *= inv; Vi[s * n + i] *= inv; }
                    }
                    out_vecs = direct_build_complex_eigenvector_list(Vr, Vi, n);
                    free(Vr); free(Vi);
                }
                if (want & MATEIGEN_WANT_VALUES) {
                    out = direct_build_complex_eigenvalue_list(wr, wi, n, perm);
                }
                free(perm); free(Ac); free(wr); free(wi); if (VR) free(VR);
                return direct_finish(out, out_vecs, k_spec);
            }
        }
        free(Ac); free(wr); free(wi); if (VR) free(VR);
    }
#endif

    double* H = (double*)malloc(sizeof(double) * n * n);
    memcpy(H, A->re, sizeof(double) * n * n);
    double* Q = NULL;
    if (want_Q) {
        Q = (double*)malloc(sizeof(double) * n * n);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) Q[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    double* u_buf = (double*)malloc(sizeof(double) * n);
    direct_hessenberg_real(H, n, u_buf, Q);
    free(u_buf);

    double* eval_re = (double*)calloc(n, sizeof(double));
    double* eval_im = (double*)calloc(n, sizeof(double));
    int qr_status = direct_qr_real_general(H, n, eval_re, eval_im, Q);

    if (qr_status != 0) {
        free(H); free(eval_re); free(eval_im);
        if (Q) free(Q);
        return NULL;
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_complex(eval_re, eval_im, n, perm);

    Expr* out = NULL;
    Expr* out_vecs = NULL;
    if (want_Q) {
        double* V_re = (double*)malloc(sizeof(double) * n * n);
        double* V_im = (double*)malloc(sizeof(double) * n * n);
        schur_compute_eigvecs(H, Q, n, eval_re, eval_im, perm, V_re, V_im);
        out_vecs = direct_build_complex_eigenvector_list(V_re, V_im, n);
        free(V_re); free(V_im);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        out = direct_build_complex_eigenvalue_list(eval_re, eval_im, n, perm);
    }

    free(H); free(eval_re); free(eval_im); free(perm);
    if (Q) free(Q);

    return direct_finish(out, out_vecs, k_spec);
}

/* Top-level "Direct" kernel for real symmetric machine-precision input.
 * Returns a freshly-allocated List[Real,...] (eigenvalues) or
 * List[List[Real,...],...] (eigenvectors), or NULL when the input is
 * outside this kernel's supported domain so the dispatcher can fall
 * back to a different kernel / the symbolic path.  Caller owns the
 * result. */
static Expr* direct_real_sym_machine(const MatD* A, MateigenWant want,
                                       Expr* k_spec) {
    size_t n = A->n;
    if (n == 0) return NULL;

    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

#ifdef USE_LAPACK
    /* LAPACK dsyev: blocked, vectorised symmetric tridiagonalisation + QR,
     * several times faster than the in-file Householder/QR below. Eigenvalues
     * and eigenvectors are then sorted by descending |lambda| and emitted
     * through the SAME builders as the fallback, so the output convention
     * (order, unit-2-norm columns) is identical. On any LAPACK failure the
     * hand-rolled kernel below still runs. */
    if (mathilda_lapack_probe()) {
        double* Ac = (double*)malloc(sizeof(double) * n * n);
        double* w  = (double*)malloc(sizeof(double) * n);
        if (Ac && w) {
            memcpy(Ac, A->re, sizeof(double) * n * n);  /* symmetric: layout-agnostic */
            int info = want_Q
                ? mat_lapack_dsyev_auto((int)n, Ac, w, 1)   /* jobz='V' (dsbevd when banded) */
                : mat_lapack_dsyev_auto((int)n, Ac, w, 0);  /* jobz='N' */
            if (info == 0) {
                /* dsyev returns eigenvalues ASCENDING, and the stable |lambda|
                 * sort keeps that order on a tie, so +/-v comes out
                 * negative-first: {{0., 1.}, {1., 0.}} -> {-1., 1.}, the same
                 * order the packed-matrix path always gave. */
                double* wd = (double*)malloc(sizeof(double) * n);
                memcpy(wd, w, sizeof(double) * n);
                size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
                direct_sort_perm_desc_abs(wd, n, perm);
                Expr* out = NULL;
                Expr* out_vecs = NULL;
                if (want_Q) {
                    double* Q = (double*)malloc(sizeof(double) * n * n);
                    for (size_t i = 0; i < n; i++)
                        for (size_t j = 0; j < n; j++)   /* col j = dsyev col j */
                            Q[i * n + j] = Ac[i + j * n];
                    out_vecs = direct_build_real_eigenvector_list(Q, n, perm);
                    free(Q);
                }
                if (want & MATEIGEN_WANT_VALUES) {
                    out = direct_build_real_eigenvalue_list(wd, n, perm);
                }
                free(perm); free(wd); free(Ac); free(w);
                return direct_finish(out, out_vecs, k_spec);
            }
        }
        free(Ac); free(w);
    }
#endif

    /* Working copy of A (tridiag step modifies in place). */
    double* W = (double*)malloc(sizeof(double) * n * n);
    memcpy(W, A->re, sizeof(double) * n * n);

    double* diag    = (double*)malloc(sizeof(double) * n);
    double* sub     = (double*)calloc(n, sizeof(double));  /* length n-1, +1 slack */
    double* u       = (double*)malloc(sizeof(double) * n);
    double* p_buf   = (double*)malloc(sizeof(double) * n);
    double* q_buf   = (double*)malloc(sizeof(double) * n);
    double* Q       = want_Q ? (double*)malloc(sizeof(double) * n * n) : NULL;

    direct_tridiag_real_sym(W, n, diag, sub, Q, want_Q, u, p_buf, q_buf);

    int qr_status = direct_symtridiag_qr(diag, sub, n, Q, want_Q);

    free(u); free(p_buf); free(q_buf); free(W);

    if (qr_status != 0) {
        free(diag); free(sub);
        if (Q) free(Q);
        return NULL;
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs(diag, n, perm);

    Expr* out_vecs = want_Q ? direct_build_real_eigenvector_list(Q, n, perm) : NULL;
    Expr* out = (want & MATEIGEN_WANT_VALUES)
        ? direct_build_real_eigenvalue_list(diag, n, perm) : NULL;

    free(diag); free(sub); free(perm);
    if (Q) free(Q);

    return direct_finish(out, out_vecs, k_spec);
}

/* ---------- Complex Hermitian Direct: Householder + phase + sym QR -- *
 *                                                                       *
 *  For a complex Hermitian n x n matrix A all eigenvalues are real and  *
 *  the eigenvectors form a complex unitary basis.  We reduce as:        *
 *                                                                       *
 *    1. Complex Householder reflectors zero the sub-column below the    *
 *       sub-diagonal at each step.  The result is a Hermitian tri-      *
 *       diagonal T with real diagonal but generally COMPLEX             *
 *       sub-diagonal.  Q (n x n complex) accumulates the reflectors.    *
 *    2. Diagonal phase correction D = diag(d_0, ..., d_{n-1}), |d_k|=1, *
 *       chosen so D^H T D has real-positive sub-diagonal.  T becomes a  *
 *       real symmetric tridiagonal.  Q is updated to Q D.               *
 *    3. The existing real symmetric tridiag QR (direct_symtridiag_qr)   *
 *       finds eigenvalues and the real orthogonal accumulator Z so that *
 *       Z^T T_real Z = Lambda.                                          *
 *    4. Final eigenvectors V = Q Z (complex Q times real Z).            *
 *                                                                       *
 *  This avoids needing a separate complex tridiagonal QR while costing  *
 *  only an O(n^2) diagonal-phase application step.  See Wilkinson 1965, *
 *  "The Algebraic Eigenvalue Problem", section 5.45.                    *
 *                                                                       *
 *  LAPACK-HOOK: this whole block maps to zhetrd (step 1) + the implicit *
 *  phase reduction (handled internally by LAPACK's zhetrd via the tau   *
 *  scalar) + dstedc/dsteqr (step 3), or simply zheevd as a one-call     *
 *  wrapper when USE_LAPACK is wired.                                    *
 * --------------------------------------------------------------------- */

/* Hermitian Householder tridiagonalisation.
 *
 * Input:  A (row-major n*n; A_re holds real parts, A_im holds imag parts).
 * Output: diag[i]     = real diagonal of T  (0 <= i < n)
 *         sub_re[k], sub_im[k] = complex sub-diagonal T_{k+1,k}, 0 <= k < n-1
 *         Q (complex, n*n via Q_re/Q_im) when want_Q: unitary accumulator
 *
 * Scratch buffers u, v, q (each length n complex via paired arrays) are
 * caller-provided so the inner loops never touch malloc/free. */
void direct_tridiag_complex_hermitian(double* A_re, double* A_im,
                                              size_t n,
                                              double* diag,
                                              double* sub_re, double* sub_im,
                                              double* Q_re, double* Q_im,
                                              bool want_Q,
                                              double* u_re, double* u_im,
                                              double* v_re, double* v_im,
                                              double* q_re, double* q_im) {
    if (want_Q) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                Q_re[i * n + j] = (i == j) ? 1.0 : 0.0;
                Q_im[i * n + j] = 0.0;
            }
        }
    }

    for (size_t k = 0; k + 2 < n; k++) {
        /* Norm of column-k tail x = A[k+1:n, k] (complex). */
        double sigma = 0.0;
        for (size_t i = k + 1; i < n; i++) {
            double r = A_re[i * n + k];
            double m = A_im[i * n + k];
            sigma += r * r + m * m;
        }
        double xk1_re = A_re[(k + 1) * n + k];
        double xk1_im = A_im[(k + 1) * n + k];
        double xk1_abs = hypot(xk1_re, xk1_im);

        if (sigma == 0.0) {
            sub_re[k] = xk1_re;
            sub_im[k] = xk1_im;
            continue;
        }
        double norm_x = sqrt(sigma);

        /* alpha = -phase(x_{k+1}) * norm_x.  Phase = x/|x| (or 1 if x=0).
         * Choosing alpha "opposite" the leading entry maximises |u_0|^2 so
         * the reflector is numerically well-conditioned. */
        double alpha_re, alpha_im;
        if (xk1_abs == 0.0) {
            alpha_re = -norm_x;
            alpha_im = 0.0;
        } else {
            alpha_re = -xk1_re / xk1_abs * norm_x;
            alpha_im = -xk1_im / xk1_abs * norm_x;
        }

        /* u = x with u_{k+1} -= alpha.  Householder reflector
         * H = I - 2 u u^H / ||u||^2; we normalise u so that tau = 2. */
        u_re[k + 1] = xk1_re - alpha_re;
        u_im[k + 1] = xk1_im - alpha_im;
        for (size_t i = k + 2; i < n; i++) {
            u_re[i] = A_re[i * n + k];
            u_im[i] = A_im[i * n + k];
        }
        double unorm2 = 0.0;
        for (size_t i = k + 1; i < n; i++) {
            unorm2 += u_re[i] * u_re[i] + u_im[i] * u_im[i];
        }
        if (unorm2 == 0.0) {
            sub_re[k] = xk1_re;
            sub_im[k] = xk1_im;
            continue;
        }
        double inv_unorm = 1.0 / sqrt(unorm2);
        for (size_t i = k + 1; i < n; i++) {
            u_re[i] *= inv_unorm;
            u_im[i] *= inv_unorm;
        }

        /* v = A u   on the trailing sub-block (A is Hermitian; we read
         * the full sub-block to be agnostic to whether the upper triangle
         * has been kept in sync). */
        for (size_t i = k + 1; i < n; i++) {
            double s_re = 0.0, s_im = 0.0;
            for (size_t j = k + 1; j < n; j++) {
                double ar = A_re[i * n + j];
                double ai = A_im[i * n + j];
                double ur = u_re[j];
                double ui = u_im[j];
                /* s += A_ij * u_j */
                s_re += ar * ur - ai * ui;
                s_im += ar * ui + ai * ur;
            }
            v_re[i] = s_re;
            v_im[i] = s_im;
        }

        /* alpha_v = u^H v = sum conj(u_i) v_i.  Real for Hermitian A. */
        double alpha_v = 0.0;
        for (size_t i = k + 1; i < n; i++) {
            alpha_v += u_re[i] * v_re[i] + u_im[i] * v_im[i];
        }

        /* q = 2 v - 2 alpha_v u   so that  A <- A - u q^H - q u^H = H A H. */
        for (size_t i = k + 1; i < n; i++) {
            q_re[i] = 2.0 * v_re[i] - 2.0 * alpha_v * u_re[i];
            q_im[i] = 2.0 * v_im[i] - 2.0 * alpha_v * u_im[i];
        }

        /* Rank-2 update: A_ij -= u_i conj(q_j) + q_i conj(u_j). */
        for (size_t i = k + 1; i < n; i++) {
            for (size_t j = k + 1; j < n; j++) {
                double ur = u_re[i], ui = u_im[i];
                double qr = q_re[i], qi = q_im[i];
                double uj_r = u_re[j], uj_i = u_im[j];
                double qj_r = q_re[j], qj_i = q_im[j];
                /* u_i * conj(q_j) = (ur + i ui)(qj_r - i qj_i) */
                double t1_re = ur * qj_r + ui * qj_i;
                double t1_im = ui * qj_r - ur * qj_i;
                /* q_i * conj(u_j) = (qr + i qi)(uj_r - i uj_i) */
                double t2_re = qr * uj_r + qi * uj_i;
                double t2_im = qi * uj_r - qr * uj_i;
                A_re[i * n + j] -= t1_re + t2_re;
                A_im[i * n + j] -= t1_im + t2_im;
            }
        }

        /* Force the new sub-column / sub-row to their analytic values
         * to suppress drift.  Sub-column has only one non-zero entry
         * after H is applied: A[k+1, k] = alpha (complex).  All A[i, k]
         * for i > k+1 are exactly zero; conjugate row equally. */
        sub_re[k] = alpha_re;
        sub_im[k] = alpha_im;
        A_re[(k + 1) * n + k] = alpha_re;
        A_im[(k + 1) * n + k] = alpha_im;
        A_re[k * n + (k + 1)] = alpha_re;   /* T_{k,k+1} = conj(T_{k+1,k}) */
        A_im[k * n + (k + 1)] = -alpha_im;
        for (size_t i = k + 2; i < n; i++) {
            A_re[i * n + k] = 0.0;
            A_im[i * n + k] = 0.0;
            A_re[k * n + i] = 0.0;
            A_im[k * n + i] = 0.0;
        }

        /* Q <- Q H (right-multiply).  Column j -> col j - 2 (Q row * u) u_j.
         * In complex: Q_ij -= 2 (Q row . u)_i * conj(u_j) -- wait, this
         * isn't right.  H = I - 2 u u^H, so Q H = Q - 2 (Q u) u^H, which
         * in scalar form is Q_ij <- Q_ij - 2 (Q u)_i conj(u_j). */
        if (want_Q) {
            for (size_t i = 0; i < n; i++) {
                /* (Q u)_i = sum_j Q_ij u_j, restricted to j >= k+1. */
                double s_re = 0.0, s_im = 0.0;
                for (size_t j = k + 1; j < n; j++) {
                    double qr2 = Q_re[i * n + j];
                    double qi2 = Q_im[i * n + j];
                    double ur2 = u_re[j];
                    double ui2 = u_im[j];
                    s_re += qr2 * ur2 - qi2 * ui2;
                    s_im += qr2 * ui2 + qi2 * ur2;
                }
                s_re *= 2.0;
                s_im *= 2.0;
                /* Q_ij -= s * conj(u_j) = s * (u_re[j] - i u_im[j]) */
                for (size_t j = k + 1; j < n; j++) {
                    double ur2 = u_re[j];
                    double ui2 = u_im[j];
                    /* (s_re + i s_im)(ur2 - i ui2) */
                    double pr = s_re * ur2 + s_im * ui2;
                    double pi = s_im * ur2 - s_re * ui2;
                    Q_re[i * n + j] -= pr;
                    Q_im[i * n + j] -= pi;
                }
            }
        }
    }

    /* Extract diagonal (real for Hermitian, but defensively take the
     * real part). */
    for (size_t i = 0; i < n; i++) diag[i] = A_re[i * n + i];
    /* The (n-2 -> n-1) sub-diagonal entry hasn't been overwritten yet. */
    if (n >= 2) {
        sub_re[n - 2] = A_re[(n - 1) * n + (n - 2)];
        sub_im[n - 2] = A_im[(n - 1) * n + (n - 2)];
    }
}

/* Diagonal phase correction.  Multiplies the complex Hermitian tri-
 * diagonal T by a diagonal unitary D = diag(d_0, ..., d_{n-1}), |d_k|=1,
 * chosen so D^H T D has real-positive sub-diagonal.  Updates Q (the
 * Householder accumulator) by post-multiplication: Q <- Q D. */
void direct_phase_correct_tridiag(double* sub_re, double* sub_im,
                                           size_t n,
                                           double* Q_re, double* Q_im,
                                           bool want_Q) {
    /* d_0 = 1; d_{k+1} = d_k * sub[k] / |sub[k]|. */
    double d_re = 1.0, d_im = 0.0;
    /* k = 0 -> column 1 of Q gets multiplied by d_1, column 0 stays. */
    for (size_t k = 0; k + 1 < n; k++) {
        double sr = sub_re[k], si = sub_im[k];
        double mag = hypot(sr, si);
        double phase_re, phase_im;
        if (mag == 0.0) { phase_re = 1.0; phase_im = 0.0; }
        else            { phase_re = sr / mag; phase_im = si / mag; }
        /* d_{k+1} = d_k * phase */
        double new_d_re = d_re * phase_re - d_im * phase_im;
        double new_d_im = d_re * phase_im + d_im * phase_re;
        d_re = new_d_re;
        d_im = new_d_im;
        sub_re[k] = mag;
        sub_im[k] = 0.0;
        if (want_Q) {
            for (size_t i = 0; i < n; i++) {
                double qr = Q_re[i * n + (k + 1)];
                double qi = Q_im[i * n + (k + 1)];
                Q_re[i * n + (k + 1)] = qr * d_re - qi * d_im;
                Q_im[i * n + (k + 1)] = qr * d_im + qi * d_re;
            }
        }
    }
}

/* Compose complex Q (n*n) with real Z (n*n) into complex V (n*n) via
 * V = Q Z.  V_re/V_im are caller-allocated. */
void direct_compose_complex_Q_real_Z(const double* Q_re,
                                              const double* Q_im,
                                              const double* Z, size_t n,
                                              double* V_re, double* V_im) {
    for (size_t i = 0; i < n; i++) {
        for (size_t k = 0; k < n; k++) {
            double sr = 0.0, si = 0.0;
            for (size_t j = 0; j < n; j++) {
                double z = Z[j * n + k];
                sr += Q_re[i * n + j] * z;
                si += Q_im[i * n + j] * z;
            }
            V_re[i * n + k] = sr;
            V_im[i * n + k] = si;
        }
    }
}

/* Build a List of List of (Real or Complex[re, im]) from a complex
 * eigenvector matrix V (n*n; V[i,k] is the i-th component of the k-th
 * eigenvector) in the order given by `perm` (perm[r] -> column of V). */
Expr* direct_build_complex_hermitian_eigvec_list(const double* V_re,
                                                          const double* V_im,
                                                          size_t n,
                                                          const size_t* perm) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t r = 0; r < n; r++) {
        size_t col = perm[r];
        Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            double rv = V_re[i * n + col];
            double iv = V_im[i * n + col];
            if (iv == 0.0) {
                comps[i] = expr_new_real(rv);
            } else {
                Expr** args = (Expr**)malloc(sizeof(Expr*) * 2);
                args[0] = expr_new_real(rv);
                args[1] = expr_new_real(iv);
                comps[i] = expr_new_function(expr_new_symbol(SYM_Complex), args, 2);
                free(args);
            }
        }
        rows[r] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
        free(comps);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    free(rows);
    return out;
}

/* Top-level "Direct" kernel for complex Hermitian machine-precision
 * input.  Eigenvalues are real (sorted by descending |lambda|);
 * eigenvectors are complex unitary.  Returns NULL on convergence
 * failure so the caller falls back to the symbolic path. */
static Expr* direct_complex_hermitian_machine(const MatD* A, MateigenWant want,
                                                Expr* k_spec) {
    size_t n = A->n;
    if (n == 0) return NULL;

#ifdef USE_LAPACK
    /* LAPACK zheevd (blocked zhetrd + divide and conquer), as dsyev serves the
     * real symmetric kernel above: the hand-rolled Householder + scalar QR
     * below was ~30x slower than the real path at n = 250.  Same builders, so
     * the output convention (descending |lambda|, stable on ties) is
     * unchanged.  zheevd's answer is self-checked (mat_lapack_zheevd); on any
     * failure the in-file kernel still runs. */
    if (mathilda_lapack_probe()) {
        bool want_V = (want & MATEIGEN_WANT_VECTORS) != 0;
        double* Ac = (double*)malloc(sizeof(double) * 2 * n * n);
        double* w  = (double*)malloc(sizeof(double) * n);
        if (Ac && w) {
            for (size_t i = 0; i < n; i++)          /* row-major -> column-major */
                for (size_t j = 0; j < n; j++) {
                    Ac[2 * (i + j * n)]     = A->re[i * n + j];
                    Ac[2 * (i + j * n) + 1] = A->im[i * n + j];
                }
            if (mat_lapack_zheevd((int)n, Ac, (int)n, w, want_V ? 1 : 0) == 0) {
                size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
                double* wd = (double*)malloc(sizeof(double) * n);
                memcpy(wd, w, sizeof(double) * n);
                direct_sort_perm_desc_abs(wd, n, perm);
                Expr* vals = NULL;
                Expr* vecs = NULL;
                if (want_V) {
                    double* V_re = (double*)malloc(sizeof(double) * n * n);
                    double* V_im = (double*)malloc(sizeof(double) * n * n);
                    for (size_t i = 0; i < n; i++)
                        for (size_t j = 0; j < n; j++) {
                            V_re[i * n + j] = Ac[2 * (i + j * n)];
                            V_im[i * n + j] = Ac[2 * (i + j * n) + 1];
                        }
                    vecs = direct_build_complex_hermitian_eigvec_list(V_re, V_im, n, perm);
                    free(V_re); free(V_im);
                }
                if (want & MATEIGEN_WANT_VALUES)
                    vals = direct_build_real_eigenvalue_list(wd, n, perm);
                free(perm); free(wd); free(Ac); free(w);
                return direct_finish(vals, vecs, k_spec);
            }
        }
        free(Ac); free(w);
    }
#endif

    /* Working complex copy of A (tridiag step modifies in place). */
    double* W_re = (double*)malloc(sizeof(double) * n * n);
    double* W_im = (double*)malloc(sizeof(double) * n * n);
    memcpy(W_re, A->re, sizeof(double) * n * n);
    memcpy(W_im, A->im, sizeof(double) * n * n);

    double* diag   = (double*)malloc(sizeof(double) * n);
    double* sub_re = (double*)calloc(n, sizeof(double));   /* len n-1 + slack */
    double* sub_im = (double*)calloc(n, sizeof(double));

    double* u_re = (double*)malloc(sizeof(double) * n);
    double* u_im = (double*)malloc(sizeof(double) * n);
    double* v_re = (double*)malloc(sizeof(double) * n);
    double* v_im = (double*)malloc(sizeof(double) * n);
    double* q_re = (double*)malloc(sizeof(double) * n);
    double* q_im = (double*)malloc(sizeof(double) * n);

    bool want_Q   = (want & MATEIGEN_WANT_VECTORS) != 0;
    double* Q_re  = want_Q ? (double*)malloc(sizeof(double) * n * n) : NULL;
    double* Q_im  = want_Q ? (double*)malloc(sizeof(double) * n * n) : NULL;

    direct_tridiag_complex_hermitian(W_re, W_im, n,
                                      diag, sub_re, sub_im,
                                      Q_re, Q_im, want_Q,
                                      u_re, u_im, v_re, v_im, q_re, q_im);

    free(W_re); free(W_im);
    free(u_re); free(u_im); free(v_re); free(v_im); free(q_re); free(q_im);

    /* Phase-correct so sub-diagonal becomes real positive. */
    direct_phase_correct_tridiag(sub_re, sub_im, n, Q_re, Q_im, want_Q);

    /* Real symmetric tridiagonal QR.  We accumulate the real orthogonal
     * Z separately when eigenvectors are wanted -- it composes with the
     * complex Q from the Hermitian Householder step. */
    double* Z = want_Q ? (double*)malloc(sizeof(double) * n * n) : NULL;
    if (want_Q) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) Z[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    int qr_status = direct_symtridiag_qr(diag, sub_re, n, Z, want_Q);

    free(sub_re); free(sub_im);

    if (qr_status != 0) {
        free(diag);
        if (Q_re) { free(Q_re); free(Q_im); }
        if (Z) free(Z);
        return NULL;
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs(diag, n, perm);

    Expr* out = NULL;
    Expr* out_vecs = NULL;
    if (want_Q) {
        /* V = Q Z (complex). */
        double* V_re = (double*)malloc(sizeof(double) * n * n);
        double* V_im = (double*)malloc(sizeof(double) * n * n);
        direct_compose_complex_Q_real_Z(Q_re, Q_im, Z, n, V_re, V_im);
        out_vecs = direct_build_complex_hermitian_eigvec_list(V_re, V_im, n, perm);
        free(V_re); free(V_im);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        out = direct_build_real_eigenvalue_list(diag, n, perm);
    }

    free(diag); free(perm);
    if (Q_re) { free(Q_re); free(Q_im); }
    if (Z) free(Z);

    return direct_finish(out, out_vecs, k_spec);
}

/* ---------- Complex general Direct: real block-embedding ------------- *
 *                                                                       *
 *  A complex n x n matrix A = R + i S is reduced to a real 2n x 2n      *
 *  block matrix                                                         *
 *                                                                       *
 *      M = [[ R, -S ],                                                  *
 *           [ S,  R ]]                                                  *
 *                                                                       *
 *  whose spectrum is spec(A) ∪ conj(spec(A)) as a multiset, with each   *
 *  pair (λ, conj λ) sharing a 2-dim real invariant subspace of M.       *
 *                                                                       *
 *  We dispatch M through the existing real Hessenberg + Francis QR      *
 *  pipeline (direct_hessenberg_real + direct_qr_real_general +          *
 *  schur_compute_eigvecs) and then unpair:                              *
 *                                                                       *
 *    - For each complex M-eigenvalue with positive imaginary part:      *
 *      find its conjugate partner among the M-eigenvalues, mark both    *
 *      as used, and emit the positive-imag one as A's eigenvalue.       *
 *    - For each real M-eigenvalue: pair it with the closest unused      *
 *      real M-eigenvalue, mark both as used, emit one copy.             *
 *                                                                       *
 *  The complex A-eigenvector is recovered from M's complex eigenvector  *
 *  w = w_re + i w_im (length 2n) via                                    *
 *                                                                       *
 *      x = (a - d) + i (b + c)                                          *
 *                                                                       *
 *  where a, b, c, d are the n-vector top/bottom splits of w_re / w_im   *
 *  respectively.  For real M-eigenvalues w_im = 0 and the formula       *
 *  collapses to x = top(w_re) + i * bot(w_re).  See test                *
 *  test_direct_general_complex_machine_2x2_diagonal_imag for a worked   *
 *  example.                                                             *
 *                                                                       *
 *  Cost: O((2n)^3) = 8 O(n^3) -- nominally 8x more flops than a native  *
 *  complex Hessenberg + complex QR at the same n.  In return the entire *
 *  numerical machinery is reused (real LAPACK-mappable kernels) and     *
 *  there are no separate complex tridiagonal / Givens implementations   *
 *  to maintain.  When USE_LAPACK is wired, the obvious replacement is   *
 *  a native zgehrd + zhseqr + ztrevc3 path that won't pay the 8x.       *
 *                                                                       *
 *  LAPACK-HOOK: zgehrd + zhseqr + ztrevc3 (or zgeev as a one-call       *
 *  wrapper) can replace this whole block when USE_LAPACK is set.        *
 * --------------------------------------------------------------------- */

static Expr* direct_complex_general_machine(const MatD* A, MateigenWant want,
                                              Expr* k_spec) {
    size_t n = A->n;
    if (n == 0) return NULL;
    size_t N = 2 * n;

    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

#ifdef USE_LAPACK
    /* LAPACK zgeev: the native complex Hessenberg + QR. The 2n real
     * embedding below has to decide which member of each (mu, conj mu) pair
     * of M belongs to A from M's eigenvectors, and for clustered spectra
     * (two eigenvalues of A within the extraction tolerance of each other's
     * conjugates) it can pick conj(lambda): Eigensystem of a 71 x 71 complex
     * matrix gave 1162.53 + 0.0893 I for 1162.53 - 0.0893 I, and vectors
     * with residuals 5e-2. zgeev has no such step. Same sort / builders,
     * so order and unit-2-norm normalisation are the fallback's. */
    if (mathilda_lapack_probe()) {
        double* Ac = (double*)malloc(sizeof(double) * 2 * n * n);
        double* w = (double*)malloc(sizeof(double) * 2 * n);
        double* VR = want_Q ? (double*)malloc(sizeof(double) * 2 * n * n) : NULL;
        if (Ac && w && (!want_Q || VR)) {
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++) {        /* row-major -> col-major */
                    Ac[2 * (i + j * n)] = A->re[i * n + j];
                    Ac[2 * (i + j * n) + 1] = A->im[i * n + j];
                }
            int info = want_Q ? mat_lapack_zgeev((int)n, Ac, (int)n, w, VR, (int)n)
                              : mat_lapack_zgeev_values((int)n, Ac, (int)n, w);
            if (info == 0) {
                double* wr = (double*)malloc(sizeof(double) * n);
                double* wi = (double*)malloc(sizeof(double) * n);
                size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
                for (size_t j = 0; j < n; j++) { wr[j] = w[2 * j]; wi[j] = w[2 * j + 1]; }
                direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
                Expr* result = NULL;
                Expr* result_vecs = NULL;
                if (want_Q) {
                    double* V_re = (double*)malloc(sizeof(double) * n * n);
                    double* V_im = (double*)malloc(sizeof(double) * n * n);
                    for (size_t k = 0; k < n; k++) {
                        size_t src = perm[k];
                        for (size_t l = 0; l < n; l++) {
                            V_re[k * n + l] = VR[2 * (l + src * n)];
                            V_im[k * n + l] = VR[2 * (l + src * n) + 1];
                        }
                    }
                    result_vecs = direct_build_complex_eigenvector_list(V_re, V_im, n);
                    free(V_re); free(V_im);
                }
                if (want & MATEIGEN_WANT_VALUES)
                    result = direct_build_complex_eigenvalue_list(wr, wi, n, perm);
                free(wr); free(wi); free(perm);
                free(Ac); free(w); free(VR);
                return direct_finish(result, result_vecs, k_spec);
            }
        }
        free(Ac); free(w); free(VR);
    }
#endif

    /* Build real 2n x 2n block embedding. */
    double* H = (double*)malloc(sizeof(double) * N * N);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double r = A->re[i * n + j];
            double s = A->im[i * n + j];
            H[i * N + j]                   =  r;
            H[i * N + (j + n)]             = -s;
            H[(i + n) * N + j]             =  s;
            H[(i + n) * N + (j + n)]       =  r;
        }
    }

    /* Hessenberg reduction.  We ALWAYS accumulate Q -- M's eigenvectors
     * are needed for the values-only path too, to disambiguate which of
     * the conjugate pair (mu, conj mu) is in spec(A) vs spec(conj A). */
    double* Q = (double*)malloc(sizeof(double) * N * N);
    for (size_t i = 0; i < N; i++)
        for (size_t j = 0; j < N; j++) Q[i * N + j] = (i == j) ? 1.0 : 0.0;
    double* u_buf = (double*)malloc(sizeof(double) * N);
    direct_hessenberg_real(H, N, u_buf, Q);
    free(u_buf);

    /* Francis QR -> Schur form + complex-conjugate eigenvalue pairs. */
    double* M_eval_re = (double*)calloc(N, sizeof(double));
    double* M_eval_im = (double*)calloc(N, sizeof(double));
    int qr_status = direct_qr_real_general(H, N, M_eval_re, M_eval_im, Q);
    if (qr_status != 0) {
        free(H); free(Q); free(M_eval_re); free(M_eval_im);
        return NULL;
    }

    /* Eigenvectors of M (in the original basis), one row per eigenvalue. */
    double* M_evec_re = (double*)malloc(sizeof(double) * N * N);
    double* M_evec_im = (double*)malloc(sizeof(double) * N * N);
    /* calloc (not malloc) so GCC -O3 cross-procedural -Wmaybe-uninitialized
     * doesn't fire after schur_compute_eigvecs is inlined into the dispatcher. */
    size_t* identity_perm = (size_t*)calloc(N, sizeof(size_t));
    for (size_t i = 0; i < N; i++) identity_perm[i] = i;
    schur_compute_eigvecs(H, Q, N, M_eval_re, M_eval_im, identity_perm,
                            M_evec_re, M_evec_im);
    free(identity_perm);
    free(H); free(Q);

    /* Recover A's eigenvalues from M's spectrum:
     *
     * For each M-eigenvector w of eigenvalue mu, the vector
     *
     *     x = (a - d) + i (b + c)
     *
     * with w_re = [a; b] and w_im = [c; d] satisfies A x = mu x.  When mu
     * is in spec(A) the candidate x is non-zero; when mu is only in
     * spec(conj A) (i.e., conj mu in spec(A) but mu itself is not)
     * the candidate x is zero.  This disambiguates the conjugate-pair
     * doubling of spec(M) = spec(A) U conj(spec(A)).
     *
     * Grouped Gram-Schmidt handles algebraic multiplicity:
     *   1. Walk M-eigenvalues; group adjacent (after stable Schur order)
     *      values that fall within `group_tol`.
     *   2. Within each group, project each candidate x against the
     *      already-emitted vectors of the group and emit it iff the
     *      remaining norm stays above `extract_threshold`.
     *
     * This produces m_A(mu) ortho-normal eigenvectors per distinct mu --
     * the rank of the +J subspace in M's mu-eigenspace -- which sums to
     * exactly n. */
    double spec_norm = 0.0;
    for (size_t i = 0; i < N; i++) {
        double a = hypot(M_eval_re[i], M_eval_im[i]);
        if (a > spec_norm) spec_norm = a;
    }
    double group_tol = 1e-8 * (spec_norm == 0.0 ? 1.0 : spec_norm) * (double)N;
    /* Norm threshold: a "valid" candidate (in +J subspace) has |x| in
     * the range [eps, sqrt(2)]; a "wrong" candidate (in -J subspace) has
     * |x| ~ machine_eps.  1e-8 is safely between these. */
    double extract_threshold = sqrt((double)n) * 1e-9;

    int* used = (int*)calloc(N, sizeof(int));
    double* A_eval_re = (double*)malloc(sizeof(double) * n);
    double* A_eval_im = (double*)malloc(sizeof(double) * n);
    double* A_evec_re = (double*)calloc(n * n, sizeof(double));
    double* A_evec_im = (double*)calloc(n * n, sizeof(double));
    double* cand_re = (double*)malloc(sizeof(double) * n);
    double* cand_im = (double*)malloc(sizeof(double) * n);
    size_t out = 0;

    for (size_t i = 0; i < N && out < n; i++) {
        if (used[i]) continue;
        used[i] = 1;
        size_t group_start = out;

        /* Process group member j; iteration includes i itself. */
        for (size_t j = i; j < N && out < n; j++) {
            if (j != i) {
                if (used[j]) continue;
                double dr = M_eval_re[j] - M_eval_re[i];
                double di = M_eval_im[j] - M_eval_im[i];
                if (hypot(dr, di) > group_tol) continue;
                used[j] = 1;
            }
            /* Candidate x = (a - d) + i (b + c). */
            for (size_t l = 0; l < n; l++) {
                double a = M_evec_re[j * N + l];
                double b = M_evec_re[j * N + (l + n)];
                double c = M_evec_im[j * N + l];
                double d_im = M_evec_im[j * N + (l + n)];
                cand_re[l] = a - d_im;
                cand_im[l] = b + c;
            }
            /* Orthogonalise against already-emitted vectors in this
             * group (complex modified Gram-Schmidt).  Twice for numerical
             * stability per the "twice is enough" rule. */
            for (int pass = 0; pass < 2; pass++) {
                for (size_t f = group_start; f < out; f++) {
                    double pr = 0.0, pi = 0.0;
                    for (size_t l = 0; l < n; l++) {
                        double vr = A_evec_re[f * n + l];
                        double vi = A_evec_im[f * n + l];
                        /* conj(V_f) . cand = (vr - i vi)(cand_re + i cand_im) */
                        pr += vr * cand_re[l] + vi * cand_im[l];
                        pi += vr * cand_im[l] - vi * cand_re[l];
                    }
                    for (size_t l = 0; l < n; l++) {
                        double vr = A_evec_re[f * n + l];
                        double vi = A_evec_im[f * n + l];
                        /* (pr + i pi)(vr + i vi) */
                        double pvr = pr * vr - pi * vi;
                        double pvi = pr * vi + pi * vr;
                        cand_re[l] -= pvr;
                        cand_im[l] -= pvi;
                    }
                }
            }
            double norm2 = 0.0;
            for (size_t l = 0; l < n; l++) {
                norm2 += cand_re[l] * cand_re[l] + cand_im[l] * cand_im[l];
            }
            if (norm2 < extract_threshold * extract_threshold) continue;
            double inv = 1.0 / sqrt(norm2);
            for (size_t l = 0; l < n; l++) {
                A_evec_re[out * n + l] = cand_re[l] * inv;
                A_evec_im[out * n + l] = cand_im[l] * inv;
            }
            A_eval_re[out] = M_eval_re[i];
            A_eval_im[out] = M_eval_im[i];
            out++;
        }
    }
    free(used); free(M_eval_re); free(M_eval_im);
    free(M_evec_re); free(M_evec_im);
    free(cand_re); free(cand_im);

    if (out != n) {
        /* Extraction under-produced -- bail out so the symbolic path
         * can take over.  Most commonly hit when extract_threshold is
         * too tight or the matrix is wildly ill-conditioned. */
        free(A_eval_re); free(A_eval_im);
        free(A_evec_re); free(A_evec_im);
        return NULL;
    }

    /* Sort by descending |lambda| and emit. */
    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_complex(A_eval_re, A_eval_im, n, perm);

    Expr* result = NULL;
    Expr* result_vecs = NULL;
    if (want_Q) {
        /* Permute eigenvector rows into sort order. */
        double* V_re = (double*)malloc(sizeof(double) * n * n);
        double* V_im = (double*)malloc(sizeof(double) * n * n);
        for (size_t k = 0; k < n; k++) {
            size_t src = perm[k];
            for (size_t l = 0; l < n; l++) {
                V_re[k * n + l] = A_evec_re[src * n + l];
                V_im[k * n + l] = A_evec_im[src * n + l];
            }
        }
        result_vecs = direct_build_complex_eigenvector_list(V_re, V_im, n);
        free(V_re); free(V_im);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        result = direct_build_complex_eigenvalue_list(A_eval_re, A_eval_im,
                                                        n, perm);
    }

    free(A_eval_re); free(A_eval_im); free(perm);
    free(A_evec_re); free(A_evec_im);

    return direct_finish(result, result_vecs, k_spec);
}
#ifdef USE_MPFR

/* The O(n^2)-per-step parts of the MPFR tridiagonalisation, one row of the
 * trailing block per index, split over threads by mp_parallel_for (each a
 * long run of independent MPFR multiply-adds; nothing here touches an Expr).
 * At 800 digits a 256 x 256 reduction is ~2 x 10^7 multiply-adds. */
typedef struct {
    mpfr_t* A;          /* n x n */
    mpfr_t* Q;
    const mpfr_t* u;
    const mpfr_t* q;
    mpfr_t* p;
    size_t n, k;        /* trailing block: rows / columns k+1 .. n-1 */
    mpfr_prec_t bits;
} TriPar;

/* Only the LOWER triangle (j <= i) of the trailing block is kept current:
 * the matrix stays symmetric under the reduction, so updating the upper half
 * too doubled the cost of the dominant rank-2 step for nothing.  A(i, j) for
 * j > i is read as A[j, i]. */

/* p[i] = 2 sum_j A(i, j) u[j] */
static void tri_par_matvec(void* c0, int64_t lo, int64_t hi, int chunk)
{
    (void)chunk;
    TriPar* c = (TriPar*)c0;
    mpfr_t s, t;
    mpfr_init2(s, c->bits);
    mpfr_init2(t, c->bits);
    for (size_t i = c->k + 1 + (size_t)lo; i < c->k + 1 + (size_t)hi; i++) {
        mpfr_set_zero(s, 1);
        for (size_t j = c->k + 1; j <= i; j++) {
            mpfr_mul(t, c->A[i * c->n + j], c->u[j], MPFR_RNDN);
            mpfr_add(s, s, t, MPFR_RNDN);
        }
        for (size_t j = i + 1; j < c->n; j++) {
            mpfr_mul(t, c->A[j * c->n + i], c->u[j], MPFR_RNDN);
            mpfr_add(s, s, t, MPFR_RNDN);
        }
        mpfr_mul_2si(c->p[i], s, 1, MPFR_RNDN);
    }
    mpfr_clear(s);
    mpfr_clear(t);
}

/* A_22 -= u q^T + q u^T on the lower triangle.  Row r's work is r - k, so
 * the range index t is interleaved over the rows (k+1, n-1, k+2, n-2, ...)
 * to give every contiguous chunk mp_parallel_for hands a thread an equal
 * share. */
static void tri_par_rank2(void* c0, int64_t lo, int64_t hi, int chunk)
{
    (void)chunk;
    TriPar* c = (TriPar*)c0;
    mpfr_t t;
    mpfr_init2(t, c->bits);
    for (int64_t ti = lo; ti < hi; ti++) {
        size_t i = (ti % 2 == 0) ? c->k + 1 + (size_t)(ti / 2)
                                 : c->n - 1 - (size_t)(ti / 2);
        for (size_t j = c->k + 1; j <= i; j++) {
            mpfr_ptr a = c->A[i * c->n + j];
            mpfr_mul(t, c->u[i], c->q[j], MPFR_RNDN);
            mpfr_sub(a, a, t, MPFR_RNDN);
            mpfr_mul(t, c->q[i], c->u[j], MPFR_RNDN);
            mpfr_sub(a, a, t, MPFR_RNDN);
        }
    }
    mpfr_clear(t);
}

/* Q[i, :] -= 2 (Q[i, :] . u) u^T for rows i in [lo, hi) */
static void tri_par_q(void* c0, int64_t lo, int64_t hi, int chunk)
{
    (void)chunk;
    TriPar* c = (TriPar*)c0;
    mpfr_t s, t;
    mpfr_init2(s, c->bits);
    mpfr_init2(t, c->bits);
    for (size_t i = (size_t)lo; i < (size_t)hi; i++) {
        mpfr_set_zero(s, 1);
        for (size_t j = c->k + 1; j < c->n; j++) {
            mpfr_mul(t, c->Q[i * c->n + j], c->u[j], MPFR_RNDN);
            mpfr_add(s, s, t, MPFR_RNDN);
        }
        mpfr_mul_2si(s, s, 1, MPFR_RNDN);
        for (size_t j = c->k + 1; j < c->n; j++) {
            mpfr_mul(t, s, c->u[j], MPFR_RNDN);
            mpfr_sub(c->Q[i * c->n + j], c->Q[i * c->n + j], t, MPFR_RNDN);
        }
    }
    mpfr_clear(s);
    mpfr_clear(t);
}

/* MPFR variant of `direct_tridiag_real_sym` -- see that routine for
 * the algorithm.  Workspace mpfr_t* arrays are caller-supplied and
 * pre-initialised; `tmp` holds 8 scratch cells used in the inner
 * loops. */
void direct_tridiag_real_sym_M(mpfr_t* A, size_t n, mpfr_prec_t bits,
                                       mpfr_t* diag, mpfr_t* sub,
                                       mpfr_t* Q, bool want_Q,
                                       mpfr_t* u, mpfr_t* p, mpfr_t* q,
                                       mpfr_t* tmp /* >= 8 cells */) {
    (void)bits;
    mpfr_t* sigma   = &tmp[0];
    mpfr_t* xk1     = &tmp[1];
    mpfr_t* norm_x  = &tmp[2];
    mpfr_t* alpha   = &tmp[3];
    mpfr_t* unorm2  = &tmp[4];
    mpfr_t* unorm   = &tmp[5];
    mpfr_t* K       = &tmp[6];
    mpfr_t* s_acc   = &tmp[7];

    if (want_Q) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                mpfr_set_si(Q[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);
    }

    for (size_t k = 0; k + 2 < n; k++) {
        /* sigma = sum_{i=k+1..n-1} A[i,k]^2 */
        mpfr_set_zero(*sigma, 1);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(*s_acc, A[i * n + k], A[i * n + k], MPFR_RNDN);
            mpfr_add(*sigma, *sigma, *s_acc, MPFR_RNDN);
        }
        mpfr_set(*xk1, A[(k + 1) * n + k], MPFR_RNDN);
        if (mpfr_zero_p(*sigma)) {
            mpfr_set(sub[k], *xk1, MPFR_RNDN);
            continue;
        }
        mpfr_sqrt(*norm_x, *sigma, MPFR_RNDN);
        /* alpha = -sign(xk1) * ||x||  (cancellation-safe) */
        if (mpfr_sgn(*xk1) >= 0) mpfr_neg(*alpha, *norm_x, MPFR_RNDN);
        else                     mpfr_set(*alpha, *norm_x, MPFR_RNDN);

        /* u[k+1] = xk1 - alpha;  u[i>k+1] = A[i,k] */
        mpfr_sub(u[k + 1], *xk1, *alpha, MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) mpfr_set(u[i], A[i * n + k], MPFR_RNDN);

        /* unorm2 = sum u^2 */
        mpfr_mul(*unorm2, u[k + 1], u[k + 1], MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) {
            mpfr_mul(*s_acc, u[i], u[i], MPFR_RNDN);
            mpfr_add(*unorm2, *unorm2, *s_acc, MPFR_RNDN);
        }
        if (mpfr_zero_p(*unorm2)) {
            mpfr_set(sub[k], *xk1, MPFR_RNDN);
            continue;
        }
        mpfr_sqrt(*unorm, *unorm2, MPFR_RNDN);
        for (size_t i = k + 1; i < n; i++)
            mpfr_div(u[i], u[i], *unorm, MPFR_RNDN);

        /* p[i] = 2 * sum_j A[i,j] u[j]   on the trailing block */
        TriPar tp = { A, Q, (const mpfr_t*)u, (const mpfr_t*)q, p, n, k,
                      mpfr_get_prec(*s_acc) };
        int64_t m = (int64_t)(n - k - 1);
        double limbs = (double)tp.bits / 64.0;
        double work = (double)m * (double)m * limbs * limbs;
        mp_parallel_for(tri_par_matvec, &tp, m, work);
        /* K = (u^T p) / 2 */
        mpfr_set_zero(*K, 1);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(*s_acc, u[i], p[i], MPFR_RNDN);
            mpfr_add(*K, *K, *s_acc, MPFR_RNDN);
        }
        mpfr_div_2si(*K, *K, 1, MPFR_RNDN);
        /* q[i] = p[i] - 2 K u[i] */
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(*s_acc, *K, u[i], MPFR_RNDN);
            mpfr_mul_2si(*s_acc, *s_acc, 1, MPFR_RNDN);
            mpfr_sub(q[i], p[i], *s_acc, MPFR_RNDN);
        }
        /* A_22 -= u q^T + q u^T (lower triangle) */
        mp_parallel_for(tri_par_rank2, &tp, m, work);
        /* Set subdiag + clear eliminated entries (drift control). */
        mpfr_set(sub[k], *alpha, MPFR_RNDN);
        mpfr_set(A[(k + 1) * n + k], *alpha, MPFR_RNDN);
        mpfr_set(A[k * n + (k + 1)], *alpha, MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) {
            mpfr_set_zero(A[i * n + k], 1);
            mpfr_set_zero(A[k * n + i], 1);
        }

        if (want_Q)   /* Q <- Q H: rows independent */
            mp_parallel_for(tri_par_q, &tp, (int64_t)n,
                            2.0 * (double)n * (double)m * limbs * limbs);
    }

    for (size_t i = 0; i < n; i++) mpfr_set(diag[i], A[i * n + i], MPFR_RNDN);
    if (n >= 2) mpfr_set(sub[n - 2], A[(n - 1) * n + (n - 2)], MPFR_RNDN);
}

/* MPFR variant of `direct_symtridiag_qr`.  `tmp` provides 12+ scratch
 * cells.  rel_tol scales as 2^{-bits+3}: a few ULPs at the working
 * precision, mirroring the 1e-14 ~= 2^-46 (for bits=53) used in the
 * machine version. */
int direct_symtridiag_qr_M(mpfr_t* diag, mpfr_t* sub, size_t n,
                                    mpfr_prec_t bits,
                                    mpfr_t* Q, bool want_Q,
                                    mpfr_t* tmp /* >= 12 cells */) {
    if (n == 0) return 0;
    const size_t max_sweeps = 30 * n;
    size_t sweeps = 0;

    mpfr_t* tol     = &tmp[0];
    mpfr_t* d       = &tmp[1];
    mpfr_t* e       = &tmp[2];
    mpfr_t* t       = &tmp[3];
    mpfr_t* mu      = &tmp[4];
    mpfr_t* x       = &tmp[5];
    mpfr_t* z       = &tmp[6];
    mpfr_t* c       = &tmp[7];
    mpfr_t* s       = &tmp[8];
    mpfr_t* r       = &tmp[9];
    mpfr_t* scratch1= &tmp[10];
    mpfr_t* scratch2= &tmp[11];

    /* Relative tolerance: ~ 8 * 2^-bits == a few ULPs. */
    mpfr_t rel_tol;
    mpfr_init2(rel_tol, bits);
    mpfr_set_ui(rel_tol, 1, MPFR_RNDN);
    mpfr_div_2si(rel_tol, rel_tol, (long)bits - 3, MPFR_RNDN);
    /* per-rotation cells, allocated once rather than per rotation */
    mpfr_t d_k, d_k1, e_k, t_next, cc, ss, cs, cse;
    mpfr_inits2(bits, d_k, d_k1, e_k, t_next, cc, ss, cs, cse, (mpfr_ptr)0);

    size_t end = n;
    while (end > 1) {
        /* Find largest m s.t. sub[m..end-2] are all significant. */
        size_t m = end - 1;
        while (m > 0) {
            mpfr_abs(*scratch1, diag[m - 1], MPFR_RNDN);
            mpfr_abs(*scratch2, diag[m], MPFR_RNDN);
            mpfr_add(*scratch1, *scratch1, *scratch2, MPFR_RNDN);
            mpfr_mul(*tol, rel_tol, *scratch1, MPFR_RNDN);
            mpfr_abs(*scratch1, sub[m - 1], MPFR_RNDN);
            if (mpfr_cmp(*scratch1, *tol) <= 0) {
                mpfr_set_zero(sub[m - 1], 1);
                break;
            }
            m--;
        }
        if (m == end - 1) { end--; continue; }

        if (++sweeps > max_sweeps) {
            mpfr_clear(rel_tol);
            mpfr_clears(d_k, d_k1, e_k, t_next, cc, ss, cs, cse, (mpfr_ptr)0);
            return -1;
        }

        /* Wilkinson shift on trailing 2x2 block. */
        mpfr_sub(*d, diag[end - 2], diag[end - 1], MPFR_RNDN);
        mpfr_div_2si(*d, *d, 1, MPFR_RNDN);                   /* d = (d_{e-2} - d_{e-1}) / 2 */
        mpfr_set(*e, sub[end - 2], MPFR_RNDN);
        if (mpfr_zero_p(*d)) {
            mpfr_abs(*t, *e, MPFR_RNDN);
        } else {
            mpfr_hypot(*scratch1, *d, *e, MPFR_RNDN);
            mpfr_abs(*scratch2, *d, MPFR_RNDN);
            mpfr_add(*t, *scratch2, *scratch1, MPFR_RNDN);
        }
        /* mu = d_{e-1} - sign(d) * e^2 / t */
        mpfr_mul(*scratch1, *e, *e, MPFR_RNDN);
        if (mpfr_zero_p(*t)) {
            mpfr_set_zero(*scratch1, 1);
        } else {
            mpfr_div(*scratch1, *scratch1, *t, MPFR_RNDN);
        }
        if (mpfr_sgn(*d) < 0) mpfr_neg(*scratch1, *scratch1, MPFR_RNDN);
        mpfr_sub(*mu, diag[end - 1], *scratch1, MPFR_RNDN);

        /* Implicit QR sweep using Givens rotations on [m..end-1]. */
        mpfr_sub(*x, diag[m], *mu, MPFR_RNDN);
        mpfr_set(*z, sub[m], MPFR_RNDN);
        for (size_t k = m; k < end - 1; k++) {
            mpfr_hypot(*r, *x, *z, MPFR_RNDN);
            if (mpfr_zero_p(*r)) {
                mpfr_set_ui(*c, 1, MPFR_RNDN);
                mpfr_set_zero(*s, 1);
            } else {
                mpfr_div(*c, *x, *r, MPFR_RNDN);
                mpfr_div(*s, *z, *r, MPFR_RNDN);
            }

            if (k > m) mpfr_set(sub[k - 1], *r, MPFR_RNDN);

            /* Snapshot d_k, d_k+1, e_k (cells hoisted out of the sweep). */
            mpfr_set(d_k,  diag[k],     MPFR_RNDN);
            mpfr_set(d_k1, diag[k + 1], MPFR_RNDN);
            mpfr_set(e_k,  sub[k],      MPFR_RNDN);
            mpfr_sqr(cc, *c, MPFR_RNDN);
            mpfr_sqr(ss, *s, MPFR_RNDN);
            mpfr_mul(cs, *c, *s, MPFR_RNDN);
            mpfr_mul(cse, cs, e_k, MPFR_RNDN);
            mpfr_mul_2si(cse, cse, 1, MPFR_RNDN);          /* 2 c s e_k */

            /* diag[k]   = c^2 d_k + 2 c s e_k + s^2 d_k1 */
            mpfr_mul(*scratch1, cc, d_k, MPFR_RNDN);
            mpfr_mul(*scratch2, ss, d_k1, MPFR_RNDN);
            mpfr_add(diag[k], *scratch1, cse, MPFR_RNDN);
            mpfr_add(diag[k], diag[k], *scratch2, MPFR_RNDN);

            /* diag[k+1] = s^2 d_k - 2 c s e_k + c^2 d_k1 */
            mpfr_mul(*scratch1, ss, d_k, MPFR_RNDN);
            mpfr_mul(*scratch2, cc, d_k1, MPFR_RNDN);
            mpfr_sub(diag[k + 1], *scratch1, cse, MPFR_RNDN);
            mpfr_add(diag[k + 1], diag[k + 1], *scratch2, MPFR_RNDN);

            /* sub[k] = c s (d_k1 - d_k) + (c^2 - s^2) e_k */
            mpfr_sub(*scratch1, d_k1, d_k, MPFR_RNDN);
            mpfr_mul(*scratch1, *scratch1, cs, MPFR_RNDN);
            mpfr_sub(*scratch2, cc, ss, MPFR_RNDN);
            mpfr_mul(*scratch2, *scratch2, e_k, MPFR_RNDN);
            mpfr_add(sub[k], *scratch1, *scratch2, MPFR_RNDN);

            /* Bulge chase: next x, z. */
            if (k + 1 < end - 1) {
                mpfr_set(t_next, sub[k + 1], MPFR_RNDN);
                mpfr_set(*x, sub[k], MPFR_RNDN);
                mpfr_mul(*z, *s, t_next, MPFR_RNDN);
                mpfr_mul(sub[k + 1], *c, t_next, MPFR_RNDN);
            }

            /* Q <- Q * Givens (post-multiply cols k, k+1). */
            if (want_Q) {
                /* d_k / d_k1 are free again: they hold the two Q entries */
                for (size_t i = 0; i < n; i++) {
                    mpfr_set(d_k,  Q[i * n + k],     MPFR_RNDN);
                    mpfr_set(d_k1, Q[i * n + (k + 1)], MPFR_RNDN);
                    mpfr_mul(*scratch1, *c, d_k,  MPFR_RNDN);
                    mpfr_mul(*scratch2, *s, d_k1, MPFR_RNDN);
                    mpfr_add(Q[i * n + k], *scratch1, *scratch2, MPFR_RNDN);
                    mpfr_mul(*scratch1, *s, d_k,  MPFR_RNDN);
                    mpfr_mul(*scratch2, *c, d_k1, MPFR_RNDN);
                    mpfr_sub(Q[i * n + (k + 1)], *scratch2, *scratch1, MPFR_RNDN);
                }
            }
        }
    }
    mpfr_clear(rel_tol);
    mpfr_clears(d_k, d_k1, e_k, t_next, cc, ss, cs, cse, (mpfr_ptr)0);
    return 0;
}

/* Sort permutation by descending |vals[i]|, stable. */
void direct_sort_perm_desc_abs_M(const mpfr_t* vals, size_t n,
                                         size_t* perm) {
    for (size_t i = 0; i < n; i++) perm[i] = i;
    for (size_t i = 1; i < n; i++) {
        size_t cur = perm[i];
        mpfr_t ac;
        mpfr_init2(ac, mpfr_get_prec(vals[0]));
        mpfr_abs(ac, vals[cur], MPFR_RNDN);
        size_t j = i;
        while (j > 0) {
            mpfr_t ap;
            mpfr_init2(ap, mpfr_get_prec(vals[0]));
            mpfr_abs(ap, vals[perm[j - 1]], MPFR_RNDN);
            int cmp = mpfr_cmp(ap, ac);
            mpfr_clear(ap);
            if (cmp > 0 || (cmp == 0 && perm[j - 1] < cur)) break;
            perm[j] = perm[j - 1];
            j--;
        }
        perm[j] = cur;
        mpfr_clear(ac);
    }
}

/* Build a List[MPFR, ...] of eigenvalues from a sorted permutation. */
Expr* direct_build_real_eigenvalue_list_M(const mpfr_t* vals, size_t n,
                                                  const size_t* perm) {
    Expr** items = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        items[i] = expr_new_mpfr_copy(vals[perm[i]]);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return out;
}

/* Build the eigenvector list (rows of MPFR n-vectors). */
Expr* direct_build_real_eigenvector_list_M(const mpfr_t* Q, size_t n,
                                                   const size_t* perm) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t k = 0; k < n; k++) {
        size_t col = perm[k];
        Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            comps[i] = expr_new_mpfr_copy(Q[i * n + col]);
        }
        rows[k] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
        free(comps);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    free(rows);
    return out;
}

/* Real symmetric MPFR entry point.
 *
 * chol_L, when non-NULL, is the row-major lower Cholesky factor L of a
 * positive-definite B, and A is the reduced matrix L^-1 A0 L^-T of the
 * symmetric-definite pencil A0 x = lambda B x (direct_generalized_mpfr).
 * The eigenvalues are the pencil's; each eigenvector y of A maps back to
 * the pencil eigenvector x = L^-T y, renormalised to unit 2-norm (the
 * convention every other kernel uses). */
static Expr* direct_real_sym_mpfr(const MatM* A, MateigenWant want,
                                    Expr* k_spec, const mpfr_t* chol_L) {
    size_t n = A->n;
    mpfr_prec_t bits = A->bits;
    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

    if (n == 0) {
        Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        return direct_apply_k_spec_list(empty, k_spec);
    }

    /* Workspace: copy of A (gets destroyed), tridiag arrays, optional Q,
     * Householder vectors u/p/q, and scratch tmp[12]. */
    mpfr_t* Awork = mpfr_array_alloc(n * n, bits);
    for (size_t i = 0; i < n * n; i++) mpfr_set(Awork[i], A->re[i], MPFR_RNDN);

    mpfr_t* diag = mpfr_array_alloc(n, bits);
    mpfr_t* sub  = mpfr_array_alloc(n > 0 ? n - 1 + 1 : 0, bits);
    /* (allocate n cells so we can address sub[n-2] cleanly even for n==1) */
    mpfr_t* Q    = want_Q ? mpfr_array_alloc(n * n, bits) : NULL;
    mpfr_t* u    = mpfr_array_alloc(n, bits);
    mpfr_t* p    = mpfr_array_alloc(n, bits);
    mpfr_t* q    = mpfr_array_alloc(n, bits);
    mpfr_t* tmp  = mpfr_array_alloc(12, bits);

    /* Special case n == 1: trivial.  Skip tridiag. */
    if (n == 1) {
        mpfr_set(diag[0], Awork[0], MPFR_RNDN);
        if (want_Q) mpfr_set_ui(Q[0], 1, MPFR_RNDN);
    } else {
        direct_tridiag_real_sym_M(Awork, n, bits, diag, sub, Q, want_Q,
                                   u, p, q, tmp);
        direct_symtridiag_qr_M(diag, sub, n, bits, Q, want_Q, tmp);
    }

    if (want_Q && chol_L) {
        /* Back-transform each column: solve L^T x = q (L^T is upper
         * triangular), then scale x to unit 2-norm. */
        mpfr_t* x = mpfr_array_alloc(n, bits);
        mpfr_t acc, t;
        mpfr_init2(acc, bits); mpfr_init2(t, bits);
        for (size_t j = 0; j < n; j++) {
            for (size_t ii = n; ii-- > 0; ) {
                mpfr_set(acc, Q[ii * n + j], MPFR_RNDN);
                for (size_t k = ii + 1; k < n; k++) {
                    mpfr_mul(t, chol_L[k * n + ii], x[k], MPFR_RNDN);
                    mpfr_sub(acc, acc, t, MPFR_RNDN);
                }
                mpfr_div(x[ii], acc, chol_L[ii * n + ii], MPFR_RNDN);
            }
            mpfr_set_zero(acc, 1);
            for (size_t ii = 0; ii < n; ii++) {
                mpfr_sqr(t, x[ii], MPFR_RNDN);
                mpfr_add(acc, acc, t, MPFR_RNDN);
            }
            mpfr_sqrt(acc, acc, MPFR_RNDN);
            for (size_t ii = 0; ii < n; ii++)
                mpfr_div(Q[ii * n + j], x[ii], acc, MPFR_RNDN);
        }
        mpfr_clear(acc); mpfr_clear(t);
        mpfr_array_free(x, n);
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_M(diag, n, perm);

    Expr* result = NULL;
    Expr* result_vecs = NULL;
    if (want_Q) {
        result_vecs = direct_build_real_eigenvector_list_M(Q, n, perm);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        result = direct_build_real_eigenvalue_list_M(diag, n, perm);
    }
    free(perm);

    mpfr_array_free(Awork, n * n);
    mpfr_array_free(diag, n);
    mpfr_array_free(sub, n > 0 ? n - 1 + 1 : 0);
    if (Q) mpfr_array_free(Q, n * n);
    mpfr_array_free(u, n);
    mpfr_array_free(p, n);
    mpfr_array_free(q, n);
    mpfr_array_free(tmp, 12);

    return direct_finish(result, result_vecs, k_spec);
}

/* ===================================================================
 * 2d-B: Real general (non-symmetric) MPFR Direct kernel
 *
 * MPFR translation of direct_hessenberg_real / direct_francis_step /
 * direct_split_2x2_real / direct_qr_real_general / schur_eigvec_real /
 * schur_eigvec_complex / schur_compute_eigvecs.  See those routines for
 * algorithmic commentary -- this block is a one-to-one transcription,
 * with each double operation replaced by the corresponding mpfr_*
 * call rounded MPFR_RNDN, and inner-loop scratch lifted to caller-
 * supplied workspace cells where possible.
 * =================================================================== */

/* Householder reduction of A to upper Hessenberg form at MPFR precision.
 *
 * Workspace: `u` (length n), optional `Q` (n*n) for back-transformation,
 * `tmp` provides >= 8 scratch cells re-used inside the function. */
#ifdef USE_FLINT
/* The same reduction with every inner product fused.
 *
 * Step k, with u the unit Householder vector on indices k+1..n-1 and
 * P = I - 2 u u^T:
 *     v = A u (every row),   w = A^T u (columns k+1..),   c = u . v,
 *     P A P = A - u y^T - x u^T,   x = 2 (v - c u),  y = 2 (w - c u),
 * so each entry of the trailing columns is ONE two-term fused update (one
 * term on rows 0..k, where u is zero) and v, w are length n-k-1 fused dot
 * products: arb_approx_dot accumulates in fixed point and rounds once,
 * ~15 ns a term at 20-40 digits against ~60-100 ns for an mpfr_mul + mpfr_add
 * pair (each paying MPFR's thread-local flag traffic).  The pairwise version
 * cost 8 MPFR operations per entry per step.  Rows are split over threads
 * when a step is large enough (mp_parallel_for).
 *
 * Same reflectors as the pairwise version (alpha = -sign(x_k+1) ||x||);
 * every entry is rounded once per step instead of after each partial sum. */
typedef struct {
    arb_ptr A, Q;          /* n x n row-major midpoints */
    arb_srcptr u;          /* length n; read on k+1..n-1 */
    arb_ptr v, w;          /* A u per row, A^T u per column */
    arb_ptr PU, PJ;        /* per-row (u_i, x_i), per-column (y_j, u_j) */
    size_t n, k;
    slong prec;
} HessArb;

/* v_i = A[i, k+1..] . u[k+1..] */
static void hess_arb_rowdot(void* p, int64_t lo, int64_t hi, int chunk)
{
    HessArb* h = (HessArb*)p;
    (void)chunk;
    size_t n = h->n, k = h->k;
    for (int64_t i = lo; i < hi; i++)
        arb_approx_dot(h->v + i, NULL, 0, h->A + (size_t)i * n + k + 1, 1,
                       h->u + k + 1, 1, (slong)(n - k - 1), h->prec);
}

/* w_j = u[k+1..] . A[k+1.., j], for j = k+1 + [lo, hi) */
static void hess_arb_coldot(void* p, int64_t lo, int64_t hi, int chunk)
{
    HessArb* h = (HessArb*)p;
    (void)chunk;
    size_t n = h->n, k = h->k;
    for (int64_t t = lo; t < hi; t++) {
        size_t j = k + 1 + (size_t)t;
        arb_approx_dot(h->w + j, NULL, 0, h->u + k + 1, 1,
                       h->A + (k + 1) * n + j, (slong)n, (slong)(n - k - 1), h->prec);
    }
}

/* A[i, k+1..] -= u_i y_j + x_i u_j */
static void hess_arb_update(void* p, int64_t lo, int64_t hi, int chunk)
{
    HessArb* h = (HessArb*)p;
    (void)chunk;
    size_t n = h->n, k = h->k;
    for (int64_t i = lo; i < hi; i++) {
        arb_ptr row = h->A + (size_t)i * n;
        if ((size_t)i <= k) {
            for (size_t j = k + 1; j < n; j++)
                arb_approx_dot(row + j, row + j, 1, h->PU + 2 * i + 1, 1,
                               h->PJ + 2 * j + 1, 1, 1, h->prec);
        } else {
            for (size_t j = k + 1; j < n; j++)
                arb_approx_dot(row + j, row + j, 1, h->PU + 2 * i, 1,
                               h->PJ + 2 * j, 1, 2, h->prec);
        }
    }
}

/* Q[i, k+1..] -= 2 (Q[i, k+1..] . u) u_j */
static void hess_arb_q(void* p, int64_t lo, int64_t hi, int chunk)
{
    HessArb* h = (HessArb*)p;
    (void)chunk;
    size_t n = h->n, k = h->k;
    arb_t s;
    arb_init(s);
    for (int64_t i = lo; i < hi; i++) {
        arb_ptr row = h->Q + (size_t)i * n;
        arb_approx_dot(s, NULL, 0, row + k + 1, 1, h->u + k + 1, 1,
                       (slong)(n - k - 1), h->prec);
        arf_mul_2exp_si(arb_midref(s), arb_midref(s), 1);
        for (size_t j = k + 1; j < n; j++)
            arb_approx_dot(row + j, row + j, 1, s, 1, h->u + j, 1, 1, h->prec);
    }
    arb_clear(s);
}

static void direct_hessenberg_real_arb(mpfr_t* Am, size_t n, mpfr_prec_t bits,
                                       mpfr_t* Qm)
{
    slong prec = (slong)bits;
    arb_ptr A = _arb_vec_init((slong)(n * n));
    arb_ptr Q = Qm ? _arb_vec_init((slong)(n * n)) : NULL;
    arb_ptr u = _arb_vec_init((slong)n);
    arb_ptr v = _arb_vec_init((slong)n);
    arb_ptr w = _arb_vec_init((slong)n);
    arb_ptr PU = _arb_vec_init((slong)(2 * n));
    arb_ptr PJ = _arb_vec_init((slong)(2 * n));
    for (size_t i = 0; i < n * n; i++) arf_set_mpfr(arb_midref(A + i), Am[i]);
    if (Q) for (size_t i = 0; i < n * n; i++) arf_set_mpfr(arb_midref(Q + i), Qm[i]);
    arb_t sigma, c;
    arf_t nrm, alpha, t;
    arb_init(sigma); arb_init(c);
    arf_init(nrm); arf_init(alpha); arf_init(t);
    HessArb h;
    h.A = A; h.Q = Q; h.u = u; h.v = v; h.w = w; h.PU = PU; h.PJ = PJ;
    h.n = n; h.prec = prec;
    double limbs = (double)bits / 64.0;

    for (size_t k = 0; k + 2 < n; k++) {
        size_t m = n - k - 1;
        arb_srcptr col = A + (k + 1) * n + k;
        arb_approx_dot(sigma, NULL, 0, col, (slong)n, col, (slong)n, (slong)m, prec);
        if (arf_is_zero(arb_midref(sigma))) continue;
        arf_srcptr xk1 = arb_midref(A + (k + 1) * n + k);
        arf_sqrt(nrm, arb_midref(sigma), prec, ARF_RND_NEAR);
        if (arf_sgn(xk1) >= 0) arf_neg(alpha, nrm); else arf_set(alpha, nrm);
        arf_sub(arb_midref(u + k + 1), xk1, alpha, prec, ARF_RND_NEAR);
        for (size_t i = k + 2; i < n; i++)
            arf_set(arb_midref(u + i), arb_midref(A + i * n + k));
        arb_approx_dot(c, NULL, 0, u + k + 1, 1, u + k + 1, 1, (slong)m, prec);
        if (arf_is_zero(arb_midref(c))) continue;
        arf_sqrt(t, arb_midref(c), prec, ARF_RND_NEAR);
        for (size_t i = k + 1; i < n; i++)
            arf_div(arb_midref(u + i), arb_midref(u + i), t, prec, ARF_RND_NEAR);

        h.k = k;
        double work = (double)n * (double)m * limbs * limbs;
        mp_parallel_for(hess_arb_rowdot, &h, (int64_t)n, work);
        mp_parallel_for(hess_arb_coldot, &h, (int64_t)m, work);
        arb_approx_dot(c, NULL, 0, u + k + 1, 1, v + k + 1, 1, (slong)m, prec);
        for (size_t i = 0; i < n; i++) {
            /* x_i = 2 (v_i - c u_i), with u_i = 0 for i <= k */
            if (i > k) {
                arb_approx_dot(PU + 2 * i + 1, v + i, 1, c, 1, u + i, 1, 1, prec);
                arf_mul_2exp_si(arb_midref(PU + 2 * i + 1), arb_midref(PU + 2 * i + 1), 1);
                arf_set(arb_midref(PU + 2 * i), arb_midref(u + i));
                /* y_j = 2 (w_j - c u_j) */
                arb_approx_dot(PJ + 2 * i, w + i, 1, c, 1, u + i, 1, 1, prec);
                arf_mul_2exp_si(arb_midref(PJ + 2 * i), arb_midref(PJ + 2 * i), 1);
                arf_set(arb_midref(PJ + 2 * i + 1), arb_midref(u + i));
            } else {
                arf_mul_2exp_si(arb_midref(PU + 2 * i + 1), arb_midref(v + i), 1);
            }
        }
        mp_parallel_for(hess_arb_update, &h, (int64_t)n, 2.0 * work);
        if (Q) mp_parallel_for(hess_arb_q, &h, (int64_t)n, 2.0 * work);

        arf_set(arb_midref(A + (k + 1) * n + k), alpha);
        for (size_t i = k + 2; i < n; i++) arf_zero(arb_midref(A + i * n + k));
    }

    for (size_t i = 0; i < n * n; i++) arf_get_mpfr(Am[i], arb_midref(A + i), MPFR_RNDN);
    if (Q) for (size_t i = 0; i < n * n; i++) arf_get_mpfr(Qm[i], arb_midref(Q + i), MPFR_RNDN);
    arb_clear(sigma); arb_clear(c);
    arf_clear(nrm); arf_clear(alpha); arf_clear(t);
    _arb_vec_clear(A, (slong)(n * n));
    if (Q) _arb_vec_clear(Q, (slong)(n * n));
    _arb_vec_clear(u, (slong)n);
    _arb_vec_clear(v, (slong)n);
    _arb_vec_clear(w, (slong)n);
    _arb_vec_clear(PU, (slong)(2 * n));
    _arb_vec_clear(PJ, (slong)(2 * n));
}
#endif /* USE_FLINT */

void direct_hessenberg_real_M(mpfr_t* A, size_t n, mpfr_prec_t bits,
                                       mpfr_t* u, mpfr_t* Q,
                                       mpfr_t* tmp /* >= 8 cells */) {
#ifdef USE_FLINT
    /* every entry the same bit size (the callers allocate at `bits`) */
    (void)u; (void)tmp;
    direct_hessenberg_real_arb(A, n, bits, Q);
    return;
#endif
    (void)bits;
    mpfr_t* sigma  = &tmp[0];
    mpfr_t* xk1    = &tmp[1];
    mpfr_t* norm_x = &tmp[2];
    mpfr_t* alpha  = &tmp[3];
    mpfr_t* unorm2 = &tmp[4];
    mpfr_t* unorm  = &tmp[5];
    mpfr_t* s      = &tmp[6];
    mpfr_t* prod   = &tmp[7];

    for (size_t k = 0; k + 2 < n; k++) {
        /* sigma = sum_{i=k+1..n-1} A[i,k]^2 */
        mpfr_set_zero(*sigma, 1);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(*prod, A[i * n + k], A[i * n + k], MPFR_RNDN);
            mpfr_add(*sigma, *sigma, *prod, MPFR_RNDN);
        }
        if (mpfr_zero_p(*sigma)) continue;
        mpfr_set(*xk1, A[(k + 1) * n + k], MPFR_RNDN);
        mpfr_sqrt(*norm_x, *sigma, MPFR_RNDN);
        /* alpha = -sign(xk1) * ||x|| */
        if (mpfr_sgn(*xk1) >= 0) mpfr_neg(*alpha, *norm_x, MPFR_RNDN);
        else                     mpfr_set(*alpha, *norm_x, MPFR_RNDN);

        mpfr_sub(u[k + 1], *xk1, *alpha, MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) mpfr_set(u[i], A[i * n + k], MPFR_RNDN);
        mpfr_mul(*unorm2, u[k + 1], u[k + 1], MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) {
            mpfr_mul(*prod, u[i], u[i], MPFR_RNDN);
            mpfr_add(*unorm2, *unorm2, *prod, MPFR_RNDN);
        }
        if (mpfr_zero_p(*unorm2)) continue;
        mpfr_sqrt(*unorm, *unorm2, MPFR_RNDN);
        for (size_t i = k + 1; i < n; i++)
            mpfr_div(u[i], u[i], *unorm, MPFR_RNDN);

        /* Left: A[k+1..n-1, :] <- H * A[k+1..n-1, :] */
        for (size_t j = 0; j < n; j++) {
            mpfr_set_zero(*s, 1);
            for (size_t i = k + 1; i < n; i++) {
                mpfr_mul(*prod, u[i], A[i * n + j], MPFR_RNDN);
                mpfr_add(*s, *s, *prod, MPFR_RNDN);
            }
            mpfr_mul_2si(*s, *s, 1, MPFR_RNDN);
            for (size_t i = k + 1; i < n; i++) {
                mpfr_mul(*prod, *s, u[i], MPFR_RNDN);
                mpfr_sub(A[i * n + j], A[i * n + j], *prod, MPFR_RNDN);
            }
        }
        /* Right: A[:, k+1..n-1] <- A[:, k+1..n-1] * H */
        for (size_t i = 0; i < n; i++) {
            mpfr_set_zero(*s, 1);
            for (size_t j = k + 1; j < n; j++) {
                mpfr_mul(*prod, A[i * n + j], u[j], MPFR_RNDN);
                mpfr_add(*s, *s, *prod, MPFR_RNDN);
            }
            mpfr_mul_2si(*s, *s, 1, MPFR_RNDN);
            for (size_t j = k + 1; j < n; j++) {
                mpfr_mul(*prod, *s, u[j], MPFR_RNDN);
                mpfr_sub(A[i * n + j], A[i * n + j], *prod, MPFR_RNDN);
            }
        }
        /* Q <- Q * H_k */
        if (Q) {
            for (size_t i = 0; i < n; i++) {
                mpfr_set_zero(*s, 1);
                for (size_t j = k + 1; j < n; j++) {
                    mpfr_mul(*prod, Q[i * n + j], u[j], MPFR_RNDN);
                    mpfr_add(*s, *s, *prod, MPFR_RNDN);
                }
                mpfr_mul_2si(*s, *s, 1, MPFR_RNDN);
                for (size_t j = k + 1; j < n; j++) {
                    mpfr_mul(*prod, *s, u[j], MPFR_RNDN);
                    mpfr_sub(Q[i * n + j], Q[i * n + j], *prod, MPFR_RNDN);
                }
            }
        }

        mpfr_set(A[(k + 1) * n + k], *alpha, MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) mpfr_set_zero(A[i * n + k], 1);
    }
}

/* One Francis double-shift QR step on the active block H[q..p-1].
 * MPFR translation of direct_francis_step; `tmp` provides >= 14 cells.
 *
 * `exceptional`: when true, override the trailing-2x2 shift with an ad-
 * hoc shift derived from subdiagonal magnitudes.  This breaks QR
 * stalling cycles that arise at high precision when the standard shift
 * leaves the same active block unchanged after a sweep.  (See Stewart
 * "Matrix Algorithms II" 2.5.1; LAPACK dlahqr uses the same trick.) */
static void direct_francis_step_M(mpfr_t* H, size_t n, mpfr_prec_t bits,
                                    size_t q, size_t p, mpfr_t* Q,
                                    bool exceptional,
                                    mpfr_t* tmp /* >= 14 cells */) {
    /* With no Q the caller wants eigenvalues only: the reflectors then need
     * reach no further than the active block H[q..p-1, q..p-1] (rows above q
     * and columns from p on hold the couplings to blocks already split off,
     * which carry no eigenvalue information), as LAPACK's dlahqr with
     * WANTT = false.  With Q the whole Schur form T is maintained. */
    size_t col_end   = Q ? n : p;
    size_t row_start = Q ? 0 : q;
    mpfr_t* s_tr   = &tmp[0];   /* trace of trailing 2x2 */
    mpfr_t* t_det  = &tmp[1];   /* det of trailing 2x2   */
    mpfr_t* x      = &tmp[2];
    mpfr_t* y      = &tmp[3];
    mpfr_t* z      = &tmp[4];
    mpfr_t* sig    = &tmp[5];
    mpfr_t* nv     = &tmp[6];   /* norm_v */
    mpfr_t* u1     = &tmp[7];
    mpfr_t* u2     = &tmp[8];
    mpfr_t* u3     = &tmp[9];
    mpfr_t* un2    = &tmp[10];
    mpfr_t* un     = &tmp[11];
    mpfr_t* s0     = &tmp[12];
    mpfr_t* prod   = &tmp[13];

    /* Shift derived from trailing 2x2 block (or ad-hoc for exceptional). */
    if (!exceptional) {
        mpfr_t h11, h12, h21, h22;
        mpfr_init2(h11, bits); mpfr_set(h11, H[(p - 2) * n + (p - 2)], MPFR_RNDN);
        mpfr_init2(h12, bits); mpfr_set(h12, H[(p - 2) * n + (p - 1)], MPFR_RNDN);
        mpfr_init2(h21, bits); mpfr_set(h21, H[(p - 1) * n + (p - 2)], MPFR_RNDN);
        mpfr_init2(h22, bits); mpfr_set(h22, H[(p - 1) * n + (p - 1)], MPFR_RNDN);
        mpfr_add(*s_tr, h11, h22, MPFR_RNDN);
        mpfr_mul(*t_det, h11, h22, MPFR_RNDN);
        mpfr_mul(*prod,  h12, h21, MPFR_RNDN);
        mpfr_sub(*t_det, *t_det, *prod, MPFR_RNDN);
        mpfr_clear(h11); mpfr_clear(h12); mpfr_clear(h21); mpfr_clear(h22);
    } else {
        /* Exceptional shift: s_tr = 1.5 * (|H[p-1, p-2]| + |H[p-2, p-3]|),
         * t_det = s_tr^2 / 4 (so disc = 0, a real double shift centred
         * at s_tr/2).  Matches LAPACK dlahqr's "exceptional shift" path. */
        mpfr_t a1, a2;
        mpfr_init2(a1, bits); mpfr_init2(a2, bits);
        mpfr_abs(a1, H[(p - 1) * n + (p - 2)], MPFR_RNDN);
        if (p >= 3) mpfr_abs(a2, H[(p - 2) * n + (p - 3)], MPFR_RNDN);
        else        mpfr_set_zero(a2, 1);
        mpfr_add(*s_tr, a1, a2, MPFR_RNDN);
        mpfr_mul_d(*s_tr, *s_tr, 1.5, MPFR_RNDN);
        mpfr_mul(*t_det, *s_tr, *s_tr, MPFR_RNDN);
        mpfr_div_2si(*t_det, *t_det, 2, MPFR_RNDN);
        mpfr_clear(a1); mpfr_clear(a2);
    }

    /* First three entries of M's first column for the active block. */
    {
        mpfr_t g11, g12, g21, g22, g32;
        mpfr_init2(g11, bits); mpfr_set(g11, H[q * n + q],             MPFR_RNDN);
        mpfr_init2(g12, bits); mpfr_set(g12, H[q * n + (q + 1)],       MPFR_RNDN);
        mpfr_init2(g21, bits); mpfr_set(g21, H[(q + 1) * n + q],       MPFR_RNDN);
        mpfr_init2(g22, bits); mpfr_set(g22, H[(q + 1) * n + (q + 1)], MPFR_RNDN);
        mpfr_init2(g32, bits); mpfr_set(g32, H[(q + 2) * n + (q + 1)], MPFR_RNDN);

        /* x = g11^2 + g12 g21 - s_tr g11 + t_det */
        mpfr_mul(*x, g11, g11, MPFR_RNDN);
        mpfr_mul(*prod, g12, g21, MPFR_RNDN);
        mpfr_add(*x, *x, *prod, MPFR_RNDN);
        mpfr_mul(*prod, *s_tr, g11, MPFR_RNDN);
        mpfr_sub(*x, *x, *prod, MPFR_RNDN);
        mpfr_add(*x, *x, *t_det, MPFR_RNDN);
        /* y = g21 (g11 + g22 - s_tr) */
        mpfr_add(*prod, g11, g22, MPFR_RNDN);
        mpfr_sub(*prod, *prod, *s_tr, MPFR_RNDN);
        mpfr_mul(*y, g21, *prod, MPFR_RNDN);
        /* z = g21 g32 */
        mpfr_mul(*z, g21, g32, MPFR_RNDN);

        mpfr_clear(g11); mpfr_clear(g12); mpfr_clear(g21);
        mpfr_clear(g22); mpfr_clear(g32);
    }

    for (size_t k = q; k + 2 < p; k++) {
        /* sig = x^2 + y^2 + z^2 */
        mpfr_mul(*sig, *x, *x, MPFR_RNDN);
        mpfr_mul(*prod, *y, *y, MPFR_RNDN);
        mpfr_add(*sig, *sig, *prod, MPFR_RNDN);
        mpfr_mul(*prod, *z, *z, MPFR_RNDN);
        mpfr_add(*sig, *sig, *prod, MPFR_RNDN);
        if (mpfr_zero_p(*sig)) {
            mpfr_set(*x, H[(k + 1) * n + k], MPFR_RNDN);
            mpfr_set(*y, H[(k + 2) * n + k], MPFR_RNDN);
            if (k + 3 < p) mpfr_set(*z, H[(k + 3) * n + k], MPFR_RNDN);
            else mpfr_set_zero(*z, 1);
            continue;
        }
        mpfr_sqrt(*nv, *sig, MPFR_RNDN);
        /* a = -sign(x) * nv */
        mpfr_t a;
        mpfr_init2(a, bits);
        if (mpfr_sgn(*x) >= 0) mpfr_neg(a, *nv, MPFR_RNDN);
        else                   mpfr_set(a, *nv, MPFR_RNDN);
        mpfr_sub(*u1, *x, a, MPFR_RNDN);
        mpfr_set(*u2, *y, MPFR_RNDN);
        mpfr_set(*u3, *z, MPFR_RNDN);
        mpfr_clear(a);

        mpfr_mul(*un2, *u1, *u1, MPFR_RNDN);
        mpfr_mul(*prod, *u2, *u2, MPFR_RNDN);
        mpfr_add(*un2, *un2, *prod, MPFR_RNDN);
        mpfr_mul(*prod, *u3, *u3, MPFR_RNDN);
        mpfr_add(*un2, *un2, *prod, MPFR_RNDN);
        mpfr_sqrt(*un, *un2, MPFR_RNDN);
        mpfr_div(*u1, *u1, *un, MPFR_RNDN);
        mpfr_div(*u2, *u2, *un, MPFR_RNDN);
        mpfr_div(*u3, *u3, *un, MPFR_RNDN);

        /* Left: rows (k, k+1, k+2). */
        size_t col_start = (k > q) ? k - 1 : q;
        for (size_t j = col_start; j < col_end; j++) {
            mpfr_mul(*s0, *u1, H[k * n + j], MPFR_RNDN);
            mpfr_mul(*prod, *u2, H[(k + 1) * n + j], MPFR_RNDN);
            mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
            mpfr_mul(*prod, *u3, H[(k + 2) * n + j], MPFR_RNDN);
            mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
            mpfr_mul_2si(*s0, *s0, 1, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u1, MPFR_RNDN);
            mpfr_sub(H[k * n + j], H[k * n + j], *prod, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u2, MPFR_RNDN);
            mpfr_sub(H[(k + 1) * n + j], H[(k + 1) * n + j], *prod, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u3, MPFR_RNDN);
            mpfr_sub(H[(k + 2) * n + j], H[(k + 2) * n + j], *prod, MPFR_RNDN);
        }
        /* For k > q the reflector was built from (x, y, z) = H[k..k+2, k-1]
         * to annihilate the bulge H[k+1..k+2, k-1]: store those exact zeros
         * (as LAPACK's dlahqr does), not the rounding residue of applying
         * it.  Left in place the residue sits below the subdiagonal, a later
         * 2x2 split rotation mixes it INTO a subdiagonal of the final Schur
         * form, and the eigenvector back-substitution, which reads a nonzero
         * subdiagonal as a 2x2 block, then pairs the wrong rows (a 12 x 12
         * at 30 digits returned eigenvectors with residual 0.1). */
        if (k > q) {
            mpfr_set_zero(H[(k + 1) * n + (k - 1)], 1);
            mpfr_set_zero(H[(k + 2) * n + (k - 1)], 1);
        }
        /* Right: cols (k, k+1, k+2). */
        size_t row_end = (k + 3 < p) ? (k + 3) : (p - 1);
        for (size_t i = row_start; i <= row_end; i++) {
            mpfr_mul(*s0, H[i * n + k], *u1, MPFR_RNDN);
            mpfr_mul(*prod, H[i * n + (k + 1)], *u2, MPFR_RNDN);
            mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
            mpfr_mul(*prod, H[i * n + (k + 2)], *u3, MPFR_RNDN);
            mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
            mpfr_mul_2si(*s0, *s0, 1, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u1, MPFR_RNDN);
            mpfr_sub(H[i * n + k], H[i * n + k], *prod, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u2, MPFR_RNDN);
            mpfr_sub(H[i * n + (k + 1)], H[i * n + (k + 1)], *prod, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u3, MPFR_RNDN);
            mpfr_sub(H[i * n + (k + 2)], H[i * n + (k + 2)], *prod, MPFR_RNDN);
        }
        if (Q) {
            for (size_t i = 0; i < n; i++) {
                mpfr_mul(*s0, Q[i * n + k], *u1, MPFR_RNDN);
                mpfr_mul(*prod, Q[i * n + (k + 1)], *u2, MPFR_RNDN);
                mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
                mpfr_mul(*prod, Q[i * n + (k + 2)], *u3, MPFR_RNDN);
                mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
                mpfr_mul_2si(*s0, *s0, 1, MPFR_RNDN);
                mpfr_mul(*prod, *s0, *u1, MPFR_RNDN);
                mpfr_sub(Q[i * n + k], Q[i * n + k], *prod, MPFR_RNDN);
                mpfr_mul(*prod, *s0, *u2, MPFR_RNDN);
                mpfr_sub(Q[i * n + (k + 1)], Q[i * n + (k + 1)], *prod, MPFR_RNDN);
                mpfr_mul(*prod, *s0, *u3, MPFR_RNDN);
                mpfr_sub(Q[i * n + (k + 2)], Q[i * n + (k + 2)], *prod, MPFR_RNDN);
            }
        }

        mpfr_set(*x, H[(k + 1) * n + k], MPFR_RNDN);
        mpfr_set(*y, H[(k + 2) * n + k], MPFR_RNDN);
        if (k + 3 < p) mpfr_set(*z, H[(k + 3) * n + k], MPFR_RNDN);
        else mpfr_set_zero(*z, 1);
    }

    /* Final 2-element Householder on (x, y) at rows (p-2, p-1). */
    {
        size_t k = p - 2;
        mpfr_mul(*sig, *x, *x, MPFR_RNDN);
        mpfr_mul(*prod, *y, *y, MPFR_RNDN);
        mpfr_add(*sig, *sig, *prod, MPFR_RNDN);
        if (mpfr_zero_p(*sig)) return;
        mpfr_sqrt(*nv, *sig, MPFR_RNDN);
        mpfr_t a;
        mpfr_init2(a, bits);
        if (mpfr_sgn(*x) >= 0) mpfr_neg(a, *nv, MPFR_RNDN);
        else                   mpfr_set(a, *nv, MPFR_RNDN);
        mpfr_sub(*u1, *x, a, MPFR_RNDN);
        mpfr_set(*u2, *y, MPFR_RNDN);
        mpfr_clear(a);
        mpfr_mul(*un2, *u1, *u1, MPFR_RNDN);
        mpfr_mul(*prod, *u2, *u2, MPFR_RNDN);
        mpfr_add(*un2, *un2, *prod, MPFR_RNDN);
        mpfr_sqrt(*un, *un2, MPFR_RNDN);
        mpfr_div(*u1, *u1, *un, MPFR_RNDN);
        mpfr_div(*u2, *u2, *un, MPFR_RNDN);

        size_t col_start = k - 1;
        for (size_t j = col_start; j < col_end; j++) {
            mpfr_mul(*s0, *u1, H[k * n + j], MPFR_RNDN);
            mpfr_mul(*prod, *u2, H[(k + 1) * n + j], MPFR_RNDN);
            mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
            mpfr_mul_2si(*s0, *s0, 1, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u1, MPFR_RNDN);
            mpfr_sub(H[k * n + j], H[k * n + j], *prod, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u2, MPFR_RNDN);
            mpfr_sub(H[(k + 1) * n + j], H[(k + 1) * n + j], *prod, MPFR_RNDN);
        }
        mpfr_set_zero(H[(k + 1) * n + (k - 1)], 1);   /* annihilated, as above */
        for (size_t i = row_start; i < p; i++) {
            mpfr_mul(*s0, H[i * n + k], *u1, MPFR_RNDN);
            mpfr_mul(*prod, H[i * n + (k + 1)], *u2, MPFR_RNDN);
            mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
            mpfr_mul_2si(*s0, *s0, 1, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u1, MPFR_RNDN);
            mpfr_sub(H[i * n + k], H[i * n + k], *prod, MPFR_RNDN);
            mpfr_mul(*prod, *s0, *u2, MPFR_RNDN);
            mpfr_sub(H[i * n + (k + 1)], H[i * n + (k + 1)], *prod, MPFR_RNDN);
        }
        if (Q) {
            for (size_t i = 0; i < n; i++) {
                mpfr_mul(*s0, Q[i * n + k], *u1, MPFR_RNDN);
                mpfr_mul(*prod, Q[i * n + (k + 1)], *u2, MPFR_RNDN);
                mpfr_add(*s0, *s0, *prod, MPFR_RNDN);
                mpfr_mul_2si(*s0, *s0, 1, MPFR_RNDN);
                mpfr_mul(*prod, *s0, *u1, MPFR_RNDN);
                mpfr_sub(Q[i * n + k], Q[i * n + k], *prod, MPFR_RNDN);
                mpfr_mul(*prod, *s0, *u2, MPFR_RNDN);
                mpfr_sub(Q[i * n + (k + 1)], Q[i * n + (k + 1)], *prod, MPFR_RNDN);
            }
        }
    }
}

/* MPFR variant of direct_split_2x2_real.  `tmp` provides >= 10 cells. */
static void direct_split_2x2_real_M(mpfr_t* H, size_t n, mpfr_prec_t bits,
                                      size_t p, mpfr_t* Q,
                                      mpfr_t* tmp /* >= 10 cells */) {
    (void)bits;
    mpfr_t* a    = &tmp[0];
    mpfr_t* b    = &tmp[1];
    mpfr_t* c    = &tmp[2];
    mpfr_t* d    = &tmp[3];
    mpfr_t* tr   = &tmp[4];
    mpfr_t* det  = &tmp[5];
    mpfr_t* disc = &tmp[6];
    mpfr_t* cs   = &tmp[7];
    mpfr_t* sn   = &tmp[8];
    mpfr_t* prod = &tmp[9];

    size_t i = p - 2;
    mpfr_set(*a, H[i * n + i],           MPFR_RNDN);
    mpfr_set(*b, H[i * n + (i + 1)],     MPFR_RNDN);
    mpfr_set(*c, H[(i + 1) * n + i],     MPFR_RNDN);
    mpfr_set(*d, H[(i + 1) * n + (i + 1)], MPFR_RNDN);
    /* disc = tr^2 - 4 det = (a - d)^2 + 4 b c, in the second form: the
     * first subtracts two nearly equal numbers when the eigenvalues are close
     * (the zero cluster of a rank-deficient matrix), and its rounding then
     * costs half the digits of the rotation -- a 30-digit Schur residual of
     * 8e-16. The eigenvector component v0 = lam - d = (a - d)/2 + sq/2 takes
     * sq with the sign of (a - d), so it never cancels either (as LAPACK's
     * dlanv2 chooses its root). */
    mpfr_add(*tr,  *a, *d, MPFR_RNDN);
    mpfr_sub(*det, *a, *d, MPFR_RNDN);          /* a - d */
    mpfr_mul(*disc, *det, *det, MPFR_RNDN);
    mpfr_mul(*prod, *b, *c, MPFR_RNDN);
    mpfr_mul_2si(*prod, *prod, 2, MPFR_RNDN);   /* 4 b c */
    mpfr_add(*disc, *disc, *prod, MPFR_RNDN);
    if (mpfr_sgn(*disc) < 0) return;

    mpfr_t sq, lam, v0, v1, r;
    mpfr_init2(sq,  bits);
    mpfr_init2(lam, bits);
    mpfr_init2(v0,  bits);
    mpfr_init2(v1,  bits);
    mpfr_init2(r,   bits);

    mpfr_sqrt(sq, *disc, MPFR_RNDN);
    if (mpfr_sgn(*det) < 0) mpfr_neg(sq, sq, MPFR_RNDN);
    mpfr_add(v0, *det, sq, MPFR_RNDN);
    mpfr_div_2si(v0, v0, 1, MPFR_RNDN);         /* lam - d */
    mpfr_add(lam, v0, *d, MPFR_RNDN);
    mpfr_set(v1, *c, MPFR_RNDN);
    mpfr_hypot(r, v0, v1, MPFR_RNDN);
    if (mpfr_zero_p(r)) {
        mpfr_clear(sq); mpfr_clear(lam); mpfr_clear(v0); mpfr_clear(v1); mpfr_clear(r);
        return;
    }
    mpfr_div(*cs, v0, r, MPFR_RNDN);
    mpfr_div(*sn, v1, r, MPFR_RNDN);
    mpfr_clear(sq); mpfr_clear(lam); mpfr_clear(v0); mpfr_clear(v1); mpfr_clear(r);

    /* Left: rows (i, i+1) <- G^T * rows. */
    for (size_t j = 0; j < n; j++) {
        mpfr_t r0, r1;
        mpfr_init2(r0, bits); mpfr_set(r0, H[i * n + j],       MPFR_RNDN);
        mpfr_init2(r1, bits); mpfr_set(r1, H[(i + 1) * n + j], MPFR_RNDN);
        mpfr_mul(*prod, *cs, r0, MPFR_RNDN);
        mpfr_mul(*a, *sn, r1, MPFR_RNDN);
        mpfr_add(H[i * n + j], *prod, *a, MPFR_RNDN);
        mpfr_mul(*prod, *sn, r0, MPFR_RNDN);
        mpfr_mul(*a, *cs, r1, MPFR_RNDN);
        mpfr_sub(H[(i + 1) * n + j], *a, *prod, MPFR_RNDN);
        mpfr_clear(r0); mpfr_clear(r1);
    }
    /* Right: cols (i, i+1) <- cols * G. */
    for (size_t k = 0; k < n; k++) {
        mpfr_t c0, c1;
        mpfr_init2(c0, bits); mpfr_set(c0, H[k * n + i],       MPFR_RNDN);
        mpfr_init2(c1, bits); mpfr_set(c1, H[k * n + (i + 1)], MPFR_RNDN);
        mpfr_mul(*prod, *cs, c0, MPFR_RNDN);
        mpfr_mul(*a, *sn, c1, MPFR_RNDN);
        mpfr_add(H[k * n + i], *prod, *a, MPFR_RNDN);
        mpfr_mul(*prod, *sn, c0, MPFR_RNDN);
        mpfr_mul(*a, *cs, c1, MPFR_RNDN);
        mpfr_sub(H[k * n + (i + 1)], *a, *prod, MPFR_RNDN);
        mpfr_clear(c0); mpfr_clear(c1);
    }
    if (Q) {
        for (size_t k = 0; k < n; k++) {
            mpfr_t c0, c1;
            mpfr_init2(c0, bits); mpfr_set(c0, Q[k * n + i],       MPFR_RNDN);
            mpfr_init2(c1, bits); mpfr_set(c1, Q[k * n + (i + 1)], MPFR_RNDN);
            mpfr_mul(*prod, *cs, c0, MPFR_RNDN);
            mpfr_mul(*a, *sn, c1, MPFR_RNDN);
            mpfr_add(Q[k * n + i], *prod, *a, MPFR_RNDN);
            mpfr_mul(*prod, *sn, c0, MPFR_RNDN);
            mpfr_mul(*a, *cs, c1, MPFR_RNDN);
            mpfr_sub(Q[k * n + (i + 1)], *a, *prod, MPFR_RNDN);
            mpfr_clear(c0); mpfr_clear(c1);
        }
    }
    mpfr_set_zero(H[(i + 1) * n + i], 1);
}

/* MPFR Francis QR sweep driver -- analogous to direct_qr_real_general.
 * Returns 0 on success, -1 if max sweeps exceeded.
 * Caller-supplied `tmp` workspace must have >= 14 cells (Francis step). */
/* `abs_floor` (may be NULL): also deflate at a subdiagonal no larger than
 * this absolute bound.  See direct_real_general_mpfr. */
static int direct_qr_real_general_floor_M(mpfr_t* H, size_t n, mpfr_prec_t bits,
                                          mpfr_t* eval_re, mpfr_t* eval_im,
                                          mpfr_t* Q, mpfr_t* tmp,
                                          mpfr_srcptr abs_floor);

int direct_qr_real_general_M(mpfr_t* H, size_t n, mpfr_prec_t bits,
                                      mpfr_t* eval_re, mpfr_t* eval_im,
                                      mpfr_t* Q, mpfr_t* tmp /* >= 14 cells */) {
    return direct_qr_real_general_floor_M(H, n, bits, eval_re, eval_im, Q, tmp, NULL);
}

static int direct_qr_real_general_floor_M(mpfr_t* H, size_t n, mpfr_prec_t bits,
                                          mpfr_t* eval_re, mpfr_t* eval_im,
                                          mpfr_t* Q, mpfr_t* tmp /* >= 14 cells */,
                                          mpfr_srcptr abs_floor) {
    const size_t max_iter = 60 * n + 30;
    size_t iter = 0;
    size_t p = n;

    /* Relative tolerance: ~ 2^{-bits+10} == 1024 ULPs.  Non-symmetric
     * implicit-shift QR accumulates more per-sweep roundoff than the
     * symmetric tridiagonal QR (factor ~ n^2 from bulge chase + back-
     * transformation), so we deflate at a more conservative threshold
     * than the 2^{-bits+3} used in `direct_symtridiag_qr_M`. */
    mpfr_t rel_tol, tol_val, abs_a, abs_b;
    mpfr_init2(rel_tol, bits);
    mpfr_init2(tol_val, bits);
    mpfr_init2(abs_a,   bits);
    mpfr_init2(abs_b,   bits);
    mpfr_set_ui(rel_tol, 1, MPFR_RNDN);
    mpfr_div_2si(rel_tol, rel_tol, (long)bits - 10, MPFR_RNDN);

    while (p > 0) {
        if (p == 1) {
            mpfr_set(eval_re[0], H[0], MPFR_RNDN);
            mpfr_set_zero(eval_im[0], 1);
            break;
        }
        if (iter++ > max_iter) {
            mpfr_clear(rel_tol); mpfr_clear(tol_val);
            mpfr_clear(abs_a); mpfr_clear(abs_b);
            return -1;
        }

        size_t q = p - 1;
        while (q > 0) {
            mpfr_abs(abs_a, H[(q - 1) * n + (q - 1)], MPFR_RNDN);
            mpfr_abs(abs_b, H[q * n + q], MPFR_RNDN);
            mpfr_add(tol_val, abs_a, abs_b, MPFR_RNDN);
            mpfr_mul(tol_val, tol_val, rel_tol, MPFR_RNDN);
            mpfr_abs(abs_a, H[q * n + (q - 1)], MPFR_RNDN);
            if (mpfr_cmp(abs_a, tol_val) <= 0 ||
                (abs_floor && mpfr_cmp(abs_a, abs_floor) <= 0)) {
                mpfr_set_zero(H[q * n + (q - 1)], 1);
                break;
            }
            q -= 1;
        }

        if (q == p - 1) {
            mpfr_set(eval_re[p - 1], H[(p - 1) * n + (p - 1)], MPFR_RNDN);
            mpfr_set_zero(eval_im[p - 1], 1);
            p -= 1;
            iter = 0;
            continue;
        }
        if (q == p - 2) {
            mpfr_t a, b, c, d, tr, det, disc, sq, half_tr;
            mpfr_init2(a, bits); mpfr_set(a, H[(p - 2) * n + (p - 2)], MPFR_RNDN);
            mpfr_init2(b, bits); mpfr_set(b, H[(p - 2) * n + (p - 1)], MPFR_RNDN);
            mpfr_init2(c, bits); mpfr_set(c, H[(p - 1) * n + (p - 2)], MPFR_RNDN);
            mpfr_init2(d, bits); mpfr_set(d, H[(p - 1) * n + (p - 1)], MPFR_RNDN);
            mpfr_init2(tr, bits);  mpfr_add(tr, a, d, MPFR_RNDN);
            mpfr_init2(det, bits); mpfr_mul(det, a, d, MPFR_RNDN);
            mpfr_t tmp1; mpfr_init2(tmp1, bits);
            mpfr_mul(tmp1, b, c, MPFR_RNDN);
            mpfr_sub(det, det, tmp1, MPFR_RNDN);
            mpfr_init2(disc, bits);
            /* disc = (a - d)^2 + 4 b c (= tr^2 - 4 det without the
             * cancellation for close eigenvalues; the same form as
             * direct_split_2x2_real_M, so the two agree on real vs complex) */
            mpfr_sub(disc, a, d, MPFR_RNDN);
            mpfr_mul(disc, disc, disc, MPFR_RNDN);
            mpfr_mul(tmp1, b, c, MPFR_RNDN);
            mpfr_mul_2si(tmp1, tmp1, 2, MPFR_RNDN);
            mpfr_add(disc, disc, tmp1, MPFR_RNDN);
            mpfr_init2(half_tr, bits);
            mpfr_div_2si(half_tr, tr, 1, MPFR_RNDN);
            mpfr_init2(sq, bits);
            if (mpfr_sgn(disc) < 0) {
                mpfr_neg(tmp1, disc, MPFR_RNDN);
                mpfr_sqrt(sq, tmp1, MPFR_RNDN);
                mpfr_div_2si(sq, sq, 1, MPFR_RNDN);
                mpfr_set(eval_re[p - 2], half_tr, MPFR_RNDN);
                mpfr_set(eval_im[p - 2], sq, MPFR_RNDN);
                mpfr_set(eval_re[p - 1], half_tr, MPFR_RNDN);
                mpfr_neg(eval_im[p - 1], sq, MPFR_RNDN);
                p -= 2;
                iter = 0;
            } else {
                mpfr_sqrt(sq, disc, MPFR_RNDN);
                mpfr_div_2si(sq, sq, 1, MPFR_RNDN);
                mpfr_add(eval_re[p - 2], half_tr, sq, MPFR_RNDN);
                mpfr_set_zero(eval_im[p - 2], 1);
                mpfr_sub(eval_re[p - 1], half_tr, sq, MPFR_RNDN);
                mpfr_set_zero(eval_im[p - 1], 1);
                direct_split_2x2_real_M(H, n, bits, p, Q, tmp);
                /* the eigenvalues are the split block's diagonal: writing the
                 * discriminant-formula values over it (as before) broke the
                 * similarity by their rounding (~sqrt(ulp) for a near-double
                 * eigenvalue; a 30-digit Schur residual of 8e-16) */
                if (mpfr_zero_p(H[(p - 1) * n + (p - 2)])) {
                    mpfr_set(eval_re[p - 2], H[(p - 2) * n + (p - 2)], MPFR_RNDN);
                    mpfr_set(eval_re[p - 1], H[(p - 1) * n + (p - 1)], MPFR_RNDN);
                }
                p -= 2;
                iter = 0;
            }
            mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); mpfr_clear(d);
            mpfr_clear(tr); mpfr_clear(det); mpfr_clear(disc); mpfr_clear(sq);
            mpfr_clear(half_tr); mpfr_clear(tmp1);
            continue;
        }
        /* Inject an exceptional shift every 10th iter to break stalls. */
        bool exceptional = (iter > 0 && iter % 10 == 0);
        direct_francis_step_M(H, n, bits, q, p, Q, exceptional, tmp);
    }

    mpfr_clear(rel_tol); mpfr_clear(tol_val);
    mpfr_clear(abs_a); mpfr_clear(abs_b);
    return 0;
}

/* Sort permutation by descending |re + i*im| at MPFR precision. */
void direct_sort_perm_desc_abs_complex_M(const mpfr_t* re,
                                                  const mpfr_t* im,
                                                  size_t n, size_t* perm) {
    if (n == 0) return;
    mpfr_prec_t bits = mpfr_get_prec(re[0]);
    for (size_t i = 0; i < n; i++) perm[i] = i;
    for (size_t i = 1; i < n; i++) {
        size_t cur = perm[i];
        mpfr_t ac;
        mpfr_init2(ac, bits);
        mpfr_hypot(ac, re[cur], im[cur], MPFR_RNDN);
        size_t j = i;
        while (j > 0) {
            mpfr_t ap;
            mpfr_init2(ap, bits);
            mpfr_hypot(ap, re[perm[j - 1]], im[perm[j - 1]], MPFR_RNDN);
            int cmp = mpfr_cmp(ap, ac);
            mpfr_clear(ap);
            if (cmp > 0 || (cmp == 0 && perm[j - 1] < cur)) break;
            perm[j] = perm[j - 1];
            j--;
        }
        perm[j] = cur;
        mpfr_clear(ac);
    }
}

/* Build the eigenvalue list at MPFR precision, mixing MPFR reals and
 * Complex[mpfr, mpfr] entries. */
Expr* direct_build_complex_eigenvalue_list_M(const mpfr_t* re,
                                                      const mpfr_t* im,
                                                      size_t n,
                                                      const size_t* perm) {
    Expr** items = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        size_t idx = perm[i];
        if (mpfr_zero_p(im[idx])) {
            items[i] = expr_new_mpfr_copy(re[idx]);
        } else {
            Expr** comp_args = (Expr**)malloc(sizeof(Expr*) * 2);
            comp_args[0] = expr_new_mpfr_copy(re[idx]);
            comp_args[1] = expr_new_mpfr_copy(im[idx]);
            items[i] = expr_new_function(expr_new_symbol(SYM_Complex),
                                          comp_args, 2);
            free(comp_args);
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return out;
}

/* MPFR back-substitution for a real eigenvector of the Schur form. */
static void schur_eigvec_real_M(const mpfr_t* H, size_t n, mpfr_prec_t bits,
                                  size_t k, const mpfr_t lambda, mpfr_t* v) {
    for (size_t i = 0; i < n; i++) mpfr_set_zero(v[i], 1);
    mpfr_set_ui(v[k], 1, MPFR_RNDN);
    if (k == 0) return;

    mpfr_t rhs, rhs1, rhs2, a, b, c, d, det, prod, abs_det, tiny;
    mpfr_init2(rhs,  bits); mpfr_init2(rhs1, bits); mpfr_init2(rhs2, bits);
    mpfr_init2(a, bits); mpfr_init2(b, bits); mpfr_init2(c, bits); mpfr_init2(d, bits);
    mpfr_init2(det, bits); mpfr_init2(prod, bits);
    mpfr_init2(abs_det, bits); mpfr_init2(tiny, bits);
    /* tiny = 2^{-bits-32} -- treat smaller dets as defective. */
    mpfr_set_ui(tiny, 1, MPFR_RNDN);
    mpfr_div_2si(tiny, tiny, (long)bits + 32, MPFR_RNDN);

    size_t i = k;
    while (i > 0) {
        i--;
        bool is_2x2 = (i > 0) && !mpfr_zero_p(H[i * n + (i - 1)]);
        if (is_2x2) {
            mpfr_set_zero(rhs1, 1); mpfr_set_zero(rhs2, 1);
            for (size_t j = i + 1; j <= k; j++) {
                mpfr_mul(prod, H[(i - 1) * n + j], v[j], MPFR_RNDN);
                mpfr_add(rhs1, rhs1, prod, MPFR_RNDN);
                mpfr_mul(prod, H[i * n + j], v[j], MPFR_RNDN);
                mpfr_add(rhs2, rhs2, prod, MPFR_RNDN);
            }
            mpfr_neg(rhs1, rhs1, MPFR_RNDN);
            mpfr_neg(rhs2, rhs2, MPFR_RNDN);
            mpfr_sub(a, H[(i - 1) * n + (i - 1)], lambda, MPFR_RNDN);
            mpfr_set(b, H[(i - 1) * n + i], MPFR_RNDN);
            mpfr_set(c, H[i * n + (i - 1)], MPFR_RNDN);
            mpfr_sub(d, H[i * n + i], lambda, MPFR_RNDN);
            mpfr_mul(det, a, d, MPFR_RNDN);
            mpfr_mul(prod, b, c, MPFR_RNDN);
            mpfr_sub(det, det, prod, MPFR_RNDN);
            mpfr_abs(abs_det, det, MPFR_RNDN);
            if (mpfr_cmp(abs_det, tiny) < 0) {
                mpfr_set_zero(v[i - 1], 1); mpfr_set_zero(v[i], 1);
            } else {
                mpfr_mul(prod, d, rhs1, MPFR_RNDN);
                mpfr_mul(abs_det, b, rhs2, MPFR_RNDN);
                mpfr_sub(prod, prod, abs_det, MPFR_RNDN);
                mpfr_div(v[i - 1], prod, det, MPFR_RNDN);
                mpfr_mul(prod, a, rhs2, MPFR_RNDN);
                mpfr_mul(abs_det, c, rhs1, MPFR_RNDN);
                mpfr_sub(prod, prod, abs_det, MPFR_RNDN);
                mpfr_div(v[i], prod, det, MPFR_RNDN);
            }
            i--;
        } else {
            mpfr_set_zero(rhs, 1);
            for (size_t j = i + 1; j <= k; j++) {
                mpfr_mul(prod, H[i * n + j], v[j], MPFR_RNDN);
                mpfr_add(rhs, rhs, prod, MPFR_RNDN);
            }
            mpfr_sub(a, H[i * n + i], lambda, MPFR_RNDN);
            mpfr_abs(abs_det, a, MPFR_RNDN);
            if (mpfr_cmp(abs_det, tiny) < 0) {
                mpfr_set_zero(v[i], 1);
            } else {
                mpfr_neg(rhs, rhs, MPFR_RNDN);
                mpfr_div(v[i], rhs, a, MPFR_RNDN);
            }
        }
    }

    mpfr_clear(rhs); mpfr_clear(rhs1); mpfr_clear(rhs2);
    mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); mpfr_clear(d);
    mpfr_clear(det); mpfr_clear(prod);
    mpfr_clear(abs_det); mpfr_clear(tiny);
}

/* MPFR back-substitution for a complex eigenvector of the Schur form.
 * lambda = aval + i bval, bval > 0; writes v_re / v_im. */
static void schur_eigvec_complex_M(const mpfr_t* H, size_t n, mpfr_prec_t bits,
                                     size_t k,
                                     const mpfr_t aval, const mpfr_t bval,
                                     mpfr_t* v_re, mpfr_t* v_im) {
    for (size_t i = 0; i < n; i++) {
        mpfr_set_zero(v_re[i], 1);
        mpfr_set_zero(v_im[i], 1);
    }

    mpfr_t delta, gamma, tmp1, tmp2;
    mpfr_init2(delta, bits); mpfr_init2(gamma, bits);
    mpfr_init2(tmp1,  bits); mpfr_init2(tmp2,  bits);
    mpfr_set(delta, H[(k + 1) * n + (k + 1)], MPFR_RNDN);
    mpfr_set(gamma, H[(k + 1) * n + k],       MPFR_RNDN);
    if (mpfr_zero_p(gamma)) {
        mpfr_set_ui(v_re[k], 1, MPFR_RNDN);
        mpfr_clear(delta); mpfr_clear(gamma); mpfr_clear(tmp1); mpfr_clear(tmp2);
        return;
    }
    mpfr_sub(tmp1, aval, delta, MPFR_RNDN);
    mpfr_div(v_re[k], tmp1, gamma, MPFR_RNDN);
    mpfr_div(v_im[k], bval, gamma, MPFR_RNDN);
    mpfr_set_ui(v_re[k + 1], 1, MPFR_RNDN);
    mpfr_set_zero(v_im[k + 1], 1);
    if (k == 0) {
        mpfr_clear(delta); mpfr_clear(gamma); mpfr_clear(tmp1); mpfr_clear(tmp2);
        return;
    }

    mpfr_t rhs_u_top, rhs_v_top, rhs_u_bot, rhs_v_bot;
    mpfr_init2(rhs_u_top, bits); mpfr_init2(rhs_v_top, bits);
    mpfr_init2(rhs_u_bot, bits); mpfr_init2(rhs_v_bot, bits);
    mpfr_t A_re, A_im, B_re, B_im, C_re, C_im, D_re, D_im;
    mpfr_init2(A_re, bits); mpfr_init2(A_im, bits);
    mpfr_init2(B_re, bits); mpfr_init2(B_im, bits);
    mpfr_init2(C_re, bits); mpfr_init2(C_im, bits);
    mpfr_init2(D_re, bits); mpfr_init2(D_im, bits);
    mpfr_t det_re, det_im, det_mag2, num_re, num_im, r1_re, r1_im, r2_re, r2_im;
    mpfr_init2(det_re, bits); mpfr_init2(det_im, bits); mpfr_init2(det_mag2, bits);
    mpfr_init2(num_re, bits); mpfr_init2(num_im, bits);
    mpfr_init2(r1_re, bits); mpfr_init2(r1_im, bits);
    mpfr_init2(r2_re, bits); mpfr_init2(r2_im, bits);
    mpfr_t tiny;
    mpfr_init2(tiny, bits);
    mpfr_set_ui(tiny, 1, MPFR_RNDN);
    mpfr_div_2si(tiny, tiny, (long)bits + 32, MPFR_RNDN);

    size_t i = k;
    while (i > 0) {
        i--;
        bool is_2x2 = (i > 0) && !mpfr_zero_p(H[i * n + (i - 1)]);
        if (is_2x2) {
            mpfr_set_zero(rhs_u_top, 1); mpfr_set_zero(rhs_v_top, 1);
            mpfr_set_zero(rhs_u_bot, 1); mpfr_set_zero(rhs_v_bot, 1);
            for (size_t j = i + 1; j <= k + 1; j++) {
                mpfr_mul(tmp1, H[(i - 1) * n + j], v_re[j], MPFR_RNDN);
                mpfr_add(rhs_u_top, rhs_u_top, tmp1, MPFR_RNDN);
                mpfr_mul(tmp1, H[(i - 1) * n + j], v_im[j], MPFR_RNDN);
                mpfr_add(rhs_v_top, rhs_v_top, tmp1, MPFR_RNDN);
                mpfr_mul(tmp1, H[i * n + j], v_re[j], MPFR_RNDN);
                mpfr_add(rhs_u_bot, rhs_u_bot, tmp1, MPFR_RNDN);
                mpfr_mul(tmp1, H[i * n + j], v_im[j], MPFR_RNDN);
                mpfr_add(rhs_v_bot, rhs_v_bot, tmp1, MPFR_RNDN);
            }
            mpfr_sub(A_re, H[(i - 1) * n + (i - 1)], aval, MPFR_RNDN);
            mpfr_neg(A_im, bval, MPFR_RNDN);
            mpfr_set(B_re, H[(i - 1) * n + i], MPFR_RNDN);
            mpfr_set_zero(B_im, 1);
            mpfr_set(C_re, H[i * n + (i - 1)], MPFR_RNDN);
            mpfr_set_zero(C_im, 1);
            mpfr_sub(D_re, H[i * n + i], aval, MPFR_RNDN);
            mpfr_neg(D_im, bval, MPFR_RNDN);

            /* det = A D - B C  (complex) */
            mpfr_mul(tmp1, A_re, D_re, MPFR_RNDN);
            mpfr_mul(tmp2, A_im, D_im, MPFR_RNDN);
            mpfr_sub(det_re, tmp1, tmp2, MPFR_RNDN);
            mpfr_mul(tmp1, B_re, C_re, MPFR_RNDN);
            mpfr_mul(tmp2, B_im, C_im, MPFR_RNDN);
            mpfr_sub(tmp1, tmp1, tmp2, MPFR_RNDN);
            mpfr_sub(det_re, det_re, tmp1, MPFR_RNDN);
            mpfr_mul(tmp1, A_re, D_im, MPFR_RNDN);
            mpfr_mul(tmp2, A_im, D_re, MPFR_RNDN);
            mpfr_add(det_im, tmp1, tmp2, MPFR_RNDN);
            mpfr_mul(tmp1, B_re, C_im, MPFR_RNDN);
            mpfr_mul(tmp2, B_im, C_re, MPFR_RNDN);
            mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
            mpfr_sub(det_im, det_im, tmp1, MPFR_RNDN);
            mpfr_mul(det_mag2, det_re, det_re, MPFR_RNDN);
            mpfr_mul(tmp1, det_im, det_im, MPFR_RNDN);
            mpfr_add(det_mag2, det_mag2, tmp1, MPFR_RNDN);

            if (mpfr_cmp(det_mag2, tiny) < 0) {
                mpfr_set_zero(v_re[i - 1], 1); mpfr_set_zero(v_im[i - 1], 1);
                mpfr_set_zero(v_re[i], 1);     mpfr_set_zero(v_im[i], 1);
            } else {
                mpfr_neg(r1_re, rhs_u_top, MPFR_RNDN);
                mpfr_neg(r1_im, rhs_v_top, MPFR_RNDN);
                mpfr_neg(r2_re, rhs_u_bot, MPFR_RNDN);
                mpfr_neg(r2_im, rhs_v_bot, MPFR_RNDN);
                /* num1 = D r1 - B r2 (complex) */
                mpfr_mul(tmp1, D_re, r1_re, MPFR_RNDN);
                mpfr_mul(tmp2, D_im, r1_im, MPFR_RNDN);
                mpfr_sub(num_re, tmp1, tmp2, MPFR_RNDN);
                mpfr_mul(tmp1, B_re, r2_re, MPFR_RNDN);
                mpfr_mul(tmp2, B_im, r2_im, MPFR_RNDN);
                mpfr_sub(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_sub(num_re, num_re, tmp1, MPFR_RNDN);
                mpfr_mul(tmp1, D_re, r1_im, MPFR_RNDN);
                mpfr_mul(tmp2, D_im, r1_re, MPFR_RNDN);
                mpfr_add(num_im, tmp1, tmp2, MPFR_RNDN);
                mpfr_mul(tmp1, B_re, r2_im, MPFR_RNDN);
                mpfr_mul(tmp2, B_im, r2_re, MPFR_RNDN);
                mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_sub(num_im, num_im, tmp1, MPFR_RNDN);
                /* v[i-1] = num1 / det */
                mpfr_mul(tmp1, num_re, det_re, MPFR_RNDN);
                mpfr_mul(tmp2, num_im, det_im, MPFR_RNDN);
                mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_div(v_re[i - 1], tmp1, det_mag2, MPFR_RNDN);
                mpfr_mul(tmp1, num_im, det_re, MPFR_RNDN);
                mpfr_mul(tmp2, num_re, det_im, MPFR_RNDN);
                mpfr_sub(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_div(v_im[i - 1], tmp1, det_mag2, MPFR_RNDN);

                /* num2 = A r2 - C r1 (complex) */
                mpfr_mul(tmp1, A_re, r2_re, MPFR_RNDN);
                mpfr_mul(tmp2, A_im, r2_im, MPFR_RNDN);
                mpfr_sub(num_re, tmp1, tmp2, MPFR_RNDN);
                mpfr_mul(tmp1, C_re, r1_re, MPFR_RNDN);
                mpfr_mul(tmp2, C_im, r1_im, MPFR_RNDN);
                mpfr_sub(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_sub(num_re, num_re, tmp1, MPFR_RNDN);
                mpfr_mul(tmp1, A_re, r2_im, MPFR_RNDN);
                mpfr_mul(tmp2, A_im, r2_re, MPFR_RNDN);
                mpfr_add(num_im, tmp1, tmp2, MPFR_RNDN);
                mpfr_mul(tmp1, C_re, r1_im, MPFR_RNDN);
                mpfr_mul(tmp2, C_im, r1_re, MPFR_RNDN);
                mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_sub(num_im, num_im, tmp1, MPFR_RNDN);
                /* v[i] = num2 / det */
                mpfr_mul(tmp1, num_re, det_re, MPFR_RNDN);
                mpfr_mul(tmp2, num_im, det_im, MPFR_RNDN);
                mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_div(v_re[i], tmp1, det_mag2, MPFR_RNDN);
                mpfr_mul(tmp1, num_im, det_re, MPFR_RNDN);
                mpfr_mul(tmp2, num_re, det_im, MPFR_RNDN);
                mpfr_sub(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_div(v_im[i], tmp1, det_mag2, MPFR_RNDN);
            }
            i--;
        } else {
            mpfr_t rhs_u, rhs_v, diag_re, diag_im, denom;
            mpfr_init2(rhs_u, bits); mpfr_init2(rhs_v, bits);
            mpfr_init2(diag_re, bits); mpfr_init2(diag_im, bits);
            mpfr_init2(denom, bits);
            mpfr_set_zero(rhs_u, 1); mpfr_set_zero(rhs_v, 1);
            for (size_t j = i + 1; j <= k + 1; j++) {
                mpfr_mul(tmp1, H[i * n + j], v_re[j], MPFR_RNDN);
                mpfr_add(rhs_u, rhs_u, tmp1, MPFR_RNDN);
                mpfr_mul(tmp1, H[i * n + j], v_im[j], MPFR_RNDN);
                mpfr_add(rhs_v, rhs_v, tmp1, MPFR_RNDN);
            }
            mpfr_sub(diag_re, H[i * n + i], aval, MPFR_RNDN);
            mpfr_neg(diag_im, bval, MPFR_RNDN);
            mpfr_mul(denom, diag_re, diag_re, MPFR_RNDN);
            mpfr_mul(tmp1, diag_im, diag_im, MPFR_RNDN);
            mpfr_add(denom, denom, tmp1, MPFR_RNDN);
            if (mpfr_cmp(denom, tiny) < 0) {
                mpfr_set_zero(v_re[i], 1); mpfr_set_zero(v_im[i], 1);
            } else {
                mpfr_neg(num_re, rhs_u, MPFR_RNDN);
                mpfr_neg(num_im, rhs_v, MPFR_RNDN);
                mpfr_mul(tmp1, num_re, diag_re, MPFR_RNDN);
                mpfr_mul(tmp2, num_im, diag_im, MPFR_RNDN);
                mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_div(v_re[i], tmp1, denom, MPFR_RNDN);
                mpfr_mul(tmp1, num_im, diag_re, MPFR_RNDN);
                mpfr_mul(tmp2, num_re, diag_im, MPFR_RNDN);
                mpfr_sub(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_div(v_im[i], tmp1, denom, MPFR_RNDN);
            }
            mpfr_clear(rhs_u); mpfr_clear(rhs_v);
            mpfr_clear(diag_re); mpfr_clear(diag_im); mpfr_clear(denom);
        }
    }

    mpfr_clear(delta); mpfr_clear(gamma); mpfr_clear(tmp1); mpfr_clear(tmp2);
    mpfr_clear(rhs_u_top); mpfr_clear(rhs_v_top);
    mpfr_clear(rhs_u_bot); mpfr_clear(rhs_v_bot);
    mpfr_clear(A_re); mpfr_clear(A_im);
    mpfr_clear(B_re); mpfr_clear(B_im);
    mpfr_clear(C_re); mpfr_clear(C_im);
    mpfr_clear(D_re); mpfr_clear(D_im);
    mpfr_clear(det_re); mpfr_clear(det_im); mpfr_clear(det_mag2);
    mpfr_clear(num_re); mpfr_clear(num_im);
    mpfr_clear(r1_re); mpfr_clear(r1_im);
    mpfr_clear(r2_re); mpfr_clear(r2_im);
    mpfr_clear(tiny);
}

/* Build eigenvector matrix V from Schur form H and back-transformation Q
 * at MPFR precision.  Result is row-major n*n in V_re, V_im (rows indexed
 * by sorted permutation). */
void schur_compute_eigvecs_M(const mpfr_t* H, const mpfr_t* Q, size_t n,
                                      mpfr_prec_t bits,
                                      const mpfr_t* eval_re, const mpfr_t* eval_im,
                                      const size_t* perm,
                                      mpfr_t* V_re, mpfr_t* V_im) {
    mpfr_t* v_schur_re = mpfr_array_alloc(n, bits);
    mpfr_t* v_schur_im = mpfr_array_alloc(n, bits);
    mpfr_t* w_re       = mpfr_array_alloc(n, bits);
    mpfr_t* w_im       = mpfr_array_alloc(n, bits);

    size_t* inv_perm = (size_t*)malloc(sizeof(size_t) * n);
    for (size_t i = 0; i < n; i++) inv_perm[perm[i]] = i;

    mpfr_t norm2, inv, s_re, s_im, prod, abs_b;
    mpfr_init2(norm2, bits); mpfr_init2(inv,   bits);
    mpfr_init2(s_re,  bits); mpfr_init2(s_im,  bits);
    mpfr_init2(prod,  bits); mpfr_init2(abs_b, bits);

    /* Residual floor for the Schur-space check below: 2^(-bits/2) max|H|. */
    mpfr_t hmax, res_tol, r;
    mpfr_init2(hmax, bits); mpfr_init2(res_tol, bits); mpfr_init2(r, bits);
    mpfr_set_zero(hmax, 1);
    for (size_t i = 0; i < n * n; i++) {
        mpfr_abs(r, H[i], MPFR_RNDN);
        if (mpfr_cmp(r, hmax) > 0) mpfr_set(hmax, r, MPFR_RNDN);
    }
    mpfr_div_2si(res_tol, hmax, (long)(bits / 2), MPFR_RNDN);
    char* defective = (char*)calloc(n, 1);

    size_t k = 0;
    while (k < n) {
        if (mpfr_zero_p(eval_im[k])) {
            schur_eigvec_real_M(H, n, bits, k, eval_re[k], v_schur_re);
            /* A defective eigenvalue (a Jordan block) has no eigenvector with
             * y_k = 1: the back substitution meets a zero pivot with a
             * nonzero right side and its y solves nothing.  Check
             * H y = lambda y (|y| >= 1, y_k = 1) and emit a zero vector, as
             * the exact path pads; before, N[{{1,1},{0,1}},20] returned the
             * identity basis, {0, 1} not an eigenvector (audit Eigensystem#1). */
            mpfr_set_ui(s_im, 1, MPFR_RNDN);             /* max(1, max|y|) */
            for (size_t i = 0; i <= k; i++) {
                mpfr_abs(r, v_schur_re[i], MPFR_RNDN);
                if (mpfr_cmp(r, s_im) > 0) mpfr_set(s_im, r, MPFR_RNDN);
            }
            mpfr_mul(s_im, s_im, res_tol, MPFR_RNDN);
            for (size_t i = 0; i <= k && !defective[k]; i++) {
                mpfr_mul(r, eval_re[k], v_schur_re[i], MPFR_RNDN);
                mpfr_neg(r, r, MPFR_RNDN);
                for (size_t j = (i > 0 ? i - 1 : 0); j <= k; j++) {
                    mpfr_mul(prod, H[i * n + j], v_schur_re[j], MPFR_RNDN);
                    mpfr_add(r, r, prod, MPFR_RNDN);
                }
                mpfr_abs(r, r, MPFR_RNDN);
                if (mpfr_cmp(r, s_im) > 0) defective[k] = 1;
            }
            if (defective[k])
                for (size_t i = 0; i < n; i++) mpfr_set_zero(v_schur_re[i], 1);
            for (size_t i = 0; i < n; i++) {
                mpfr_set_zero(s_re, 1);
                for (size_t j = 0; j <= k; j++) {
                    mpfr_mul(prod, Q[i * n + j], v_schur_re[j], MPFR_RNDN);
                    mpfr_add(s_re, s_re, prod, MPFR_RNDN);
                }
                mpfr_set(w_re[i], s_re, MPFR_RNDN);
            }
            mpfr_set_zero(norm2, 1);
            for (size_t i = 0; i < n; i++) {
                mpfr_mul(prod, w_re[i], w_re[i], MPFR_RNDN);
                mpfr_add(norm2, norm2, prod, MPFR_RNDN);
            }
            if (mpfr_zero_p(norm2)) {
                mpfr_set_ui(inv, 1, MPFR_RNDN);
            } else {
                mpfr_sqrt(inv, norm2, MPFR_RNDN);
                mpfr_ui_div(inv, 1, inv, MPFR_RNDN);
            }
            size_t sp = inv_perm[k];
            for (size_t i = 0; i < n; i++) {
                mpfr_mul(V_re[sp * n + i], w_re[i], inv, MPFR_RNDN);
                mpfr_set_zero(V_im[sp * n + i], 1);
            }
            k++;
        } else {
            mpfr_abs(abs_b, eval_im[k], MPFR_RNDN);
            schur_eigvec_complex_M(H, n, bits, k, eval_re[k], abs_b,
                                     v_schur_re, v_schur_im);
            for (size_t i = 0; i < n; i++) {
                mpfr_set_zero(s_re, 1);
                mpfr_set_zero(s_im, 1);
                for (size_t j = 0; j <= k + 1; j++) {
                    mpfr_mul(prod, Q[i * n + j], v_schur_re[j], MPFR_RNDN);
                    mpfr_add(s_re, s_re, prod, MPFR_RNDN);
                    mpfr_mul(prod, Q[i * n + j], v_schur_im[j], MPFR_RNDN);
                    mpfr_add(s_im, s_im, prod, MPFR_RNDN);
                }
                mpfr_set(w_re[i], s_re, MPFR_RNDN);
                mpfr_set(w_im[i], s_im, MPFR_RNDN);
            }
            mpfr_set_zero(norm2, 1);
            for (size_t i = 0; i < n; i++) {
                mpfr_mul(prod, w_re[i], w_re[i], MPFR_RNDN);
                mpfr_add(norm2, norm2, prod, MPFR_RNDN);
                mpfr_mul(prod, w_im[i], w_im[i], MPFR_RNDN);
                mpfr_add(norm2, norm2, prod, MPFR_RNDN);
            }
            if (mpfr_zero_p(norm2)) {
                mpfr_set_ui(inv, 1, MPFR_RNDN);
            } else {
                mpfr_sqrt(inv, norm2, MPFR_RNDN);
                mpfr_ui_div(inv, 1, inv, MPFR_RNDN);
            }
            size_t sp1 = inv_perm[k];
            size_t sp2 = inv_perm[k + 1];
            for (size_t i = 0; i < n; i++) {
                mpfr_t rr, mm;
                mpfr_init2(rr, bits); mpfr_init2(mm, bits);
                mpfr_mul(rr, w_re[i], inv, MPFR_RNDN);
                mpfr_mul(mm, w_im[i], inv, MPFR_RNDN);
                mpfr_set(V_re[sp1 * n + i], rr, MPFR_RNDN);
                mpfr_set(V_im[sp1 * n + i], mm, MPFR_RNDN);
                mpfr_set(V_re[sp2 * n + i], rr, MPFR_RNDN);
                mpfr_neg(V_im[sp2 * n + i], mm, MPFR_RNDN);
                mpfr_clear(rr); mpfr_clear(mm);
            }
            k += 2;
        }
    }

    /* A zero (defective) vector goes after the true eigenvectors of the same
     * eigenvalue, as the exact path orders them: bubble it past each later
     * sorted neighbour whose eigenvalue matches within the residual floor. */
    for (bool moved = true; moved; ) {
        moved = false;
        for (size_t p = 0; p + 1 < n; p++) {
            size_t a = perm[p], b = perm[p + 1];
            if (!defective[a] || defective[b] || !mpfr_zero_p(eval_im[b])) continue;
            mpfr_sub(r, eval_re[a], eval_re[b], MPFR_RNDN);
            mpfr_abs(r, r, MPFR_RNDN);
            if (mpfr_cmp(r, res_tol) > 0 || !mpfr_zero_p(eval_im[a])) continue;
            for (size_t i = 0; i < n; i++) {
                mpfr_swap(V_re[p * n + i], V_re[(p + 1) * n + i]);
                mpfr_swap(V_im[p * n + i], V_im[(p + 1) * n + i]);
            }
            defective[a] = 0; defective[b] = 1;   /* the flag follows the zero row */
            moved = true;
        }
    }
    free(defective);
    mpfr_clear(hmax); mpfr_clear(res_tol); mpfr_clear(r);

    mpfr_array_free(v_schur_re, n); mpfr_array_free(v_schur_im, n);
    mpfr_array_free(w_re, n);       mpfr_array_free(w_im, n);
    free(inv_perm);
    mpfr_clear(norm2); mpfr_clear(inv);
    mpfr_clear(s_re); mpfr_clear(s_im);
    mpfr_clear(prod); mpfr_clear(abs_b);
}

/* Emit the eigenvector matrix V_re + i V_im as a List of List of MPFR
 * (or Complex[mpfr, mpfr]). */
static Expr* direct_build_complex_eigenvector_list_M(const mpfr_t* V_re,
                                                       const mpfr_t* V_im,
                                                       size_t n) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t k = 0; k < n; k++) {
        Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            if (mpfr_zero_p(V_im[k * n + i])) {
                comps[i] = expr_new_mpfr_copy(V_re[k * n + i]);
            } else {
                Expr** args = (Expr**)malloc(sizeof(Expr*) * 2);
                args[0] = expr_new_mpfr_copy(V_re[k * n + i]);
                args[1] = expr_new_mpfr_copy(V_im[k * n + i]);
                comps[i] = expr_new_function(expr_new_symbol(SYM_Complex),
                                              args, 2);
                free(args);
            }
        }
        rows[k] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
        free(comps);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    free(rows);
    return out;
}

/* Top-level Direct kernel for real non-symmetric MPFR input. */
static Expr* direct_real_general_mpfr(const MatM* A, MateigenWant want,
                                        Expr* k_spec) {
    size_t n = A->n;
    mpfr_prec_t bits = A->bits;
    if (n == 0) return NULL;

    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

    mpfr_t* H = mpfr_array_alloc(n * n, bits);
    for (size_t i = 0; i < n * n; i++) mpfr_set(H[i], A->re[i], MPFR_RNDN);
    mpfr_t* Q = NULL;
    if (want_Q) {
        Q = mpfr_array_alloc(n * n, bits);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                mpfr_set_si(Q[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);
    }

    mpfr_t* u   = mpfr_array_alloc(n, bits);
    mpfr_t* tmp = mpfr_array_alloc(14, bits);

    /* Deflation floor u ||A||_F, u = 2^-bits the unit roundoff.  A
     * subdiagonal below it is smaller than the rounding error of storing
     * the matrix itself (||fl(A) - A||_F <= u ||A||_F), so zeroing it is a
     * perturbation no larger than the input's own uncertainty, and well
     * inside the O(n u ||A||) backward error the Householder reduction has
     * already committed (orthogonal similarity keeps ||H||_F = ||A||_F).
     * Without it the relative test alone (|h_k,k-1| against the
     * neighbouring diagonal) waits for convergence of the eigenvalues at
     * the rounding level: a numerically low-rank matrix (a smooth kernel's
     * Nystrom matrix, 64 x 64 at 20 digits) has a trailing block of
     * ~50 noise eigenvalues of size u ||A||, and the QR iteration spent
     * 70 of its 83 sweeps converging them to noise.  13 sweeps with the
     * floor; the eigenvalues above the noise are unchanged. */
    mpfr_t floor_v;
    mpfr_init2(floor_v, bits);
    {
        mpfr_t t;
        mpfr_init2(t, bits);
        mpfr_set_zero(floor_v, 1);
        for (size_t i = 0; i < n * n; i++) {
            mpfr_sqr(t, H[i], MPFR_RNDN);
            mpfr_add(floor_v, floor_v, t, MPFR_RNDN);
        }
        mpfr_sqrt(floor_v, floor_v, MPFR_RNDN);
        mpfr_div_2si(floor_v, floor_v, (long)bits, MPFR_RNDN);
        mpfr_clear(t);
    }

    if (n >= 3) direct_hessenberg_real_M(H, n, bits, u, Q, tmp);

    mpfr_t* eval_re = mpfr_array_alloc(n, bits);
    mpfr_t* eval_im = mpfr_array_alloc(n, bits);
    for (size_t i = 0; i < n; i++) {
        mpfr_set_zero(eval_re[i], 1);
        mpfr_set_zero(eval_im[i], 1);
    }
    int qr_status = direct_qr_real_general_floor_M(H, n, bits, eval_re, eval_im, Q, tmp,
                                                   floor_v);
    mpfr_clear(floor_v);

    if (qr_status != 0) {
        mpfr_array_free(H, n * n);
        if (Q) mpfr_array_free(Q, n * n);
        mpfr_array_free(u, n);
        mpfr_array_free(tmp, 14);
        mpfr_array_free(eval_re, n);
        mpfr_array_free(eval_im, n);
        return NULL;
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_complex_M(eval_re, eval_im, n, perm);

    Expr* out = NULL;
    Expr* out_vecs = NULL;
    if (want_Q) {
        mpfr_t* V_re = mpfr_array_alloc(n * n, bits);
        mpfr_t* V_im = mpfr_array_alloc(n * n, bits);
        schur_compute_eigvecs_M(H, Q, n, bits, eval_re, eval_im, perm, V_re, V_im);
        out_vecs = direct_build_complex_eigenvector_list_M(V_re, V_im, n);
        mpfr_array_free(V_re, n * n);
        mpfr_array_free(V_im, n * n);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        out = direct_build_complex_eigenvalue_list_M(eval_re, eval_im, n, perm);
    }

    free(perm);
    mpfr_array_free(H, n * n);
    if (Q) mpfr_array_free(Q, n * n);
    mpfr_array_free(u, n);
    mpfr_array_free(tmp, 14);
    mpfr_array_free(eval_re, n);
    mpfr_array_free(eval_im, n);

    return direct_finish(out, out_vecs, k_spec);
}

/* ===================================================================
 * 2d-C: Complex Hermitian MPFR Direct kernel
 *
 * MPFR translation of direct_tridiag_complex_hermitian /
 * direct_phase_correct_tridiag / direct_compose_complex_Q_real_Z /
 * direct_build_complex_hermitian_eigvec_list / direct_complex_hermitian_machine.
 * The post-tridiag eigenvalue extraction reuses direct_symtridiag_qr_M
 * from 2d-A.
 * =================================================================== */

/* Hermitian Householder tridiagonalisation at MPFR precision.  Workspace
 * arrays (u, v, q) are paired re/im, length n.  Optional Q is paired
 * re/im, length n*n. */
void direct_tridiag_complex_hermitian_M(mpfr_t* A_re, mpfr_t* A_im,
                                                 size_t n, mpfr_prec_t bits,
                                                 mpfr_t* diag,
                                                 mpfr_t* sub_re, mpfr_t* sub_im,
                                                 mpfr_t* Q_re, mpfr_t* Q_im,
                                                 bool want_Q,
                                                 mpfr_t* u_re, mpfr_t* u_im,
                                                 mpfr_t* v_re, mpfr_t* v_im,
                                                 mpfr_t* q_re, mpfr_t* q_im) {
    if (want_Q) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                mpfr_set_si(Q_re[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);
                mpfr_set_zero(Q_im[i * n + j], 1);
            }
        }
    }

    mpfr_t sigma, xk1_re, xk1_im, xk1_abs, norm_x, alpha_re, alpha_im;
    mpfr_t unorm2, inv_unorm, alpha_v;
    mpfr_t s_re, s_im, prod, t_re, t_im;
    mpfr_init2(sigma,    bits); mpfr_init2(xk1_re,   bits);
    mpfr_init2(xk1_im,   bits); mpfr_init2(xk1_abs,  bits);
    mpfr_init2(norm_x,   bits); mpfr_init2(alpha_re, bits);
    mpfr_init2(alpha_im, bits); mpfr_init2(unorm2,   bits);
    mpfr_init2(inv_unorm, bits); mpfr_init2(alpha_v, bits);
    mpfr_init2(s_re, bits); mpfr_init2(s_im, bits);
    mpfr_init2(prod, bits); mpfr_init2(t_re, bits); mpfr_init2(t_im, bits);

    for (size_t k = 0; k + 2 < n; k++) {
        /* sigma = sum_{i=k+1..n-1} |A[i, k]|^2 */
        mpfr_set_zero(sigma, 1);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(prod, A_re[i * n + k], A_re[i * n + k], MPFR_RNDN);
            mpfr_add(sigma, sigma, prod, MPFR_RNDN);
            mpfr_mul(prod, A_im[i * n + k], A_im[i * n + k], MPFR_RNDN);
            mpfr_add(sigma, sigma, prod, MPFR_RNDN);
        }
        mpfr_set(xk1_re, A_re[(k + 1) * n + k], MPFR_RNDN);
        mpfr_set(xk1_im, A_im[(k + 1) * n + k], MPFR_RNDN);
        mpfr_hypot(xk1_abs, xk1_re, xk1_im, MPFR_RNDN);
        if (mpfr_zero_p(sigma)) {
            mpfr_set(sub_re[k], xk1_re, MPFR_RNDN);
            mpfr_set(sub_im[k], xk1_im, MPFR_RNDN);
            continue;
        }
        mpfr_sqrt(norm_x, sigma, MPFR_RNDN);
        /* alpha = -phase(x_{k+1}) * norm_x. */
        if (mpfr_zero_p(xk1_abs)) {
            mpfr_neg(alpha_re, norm_x, MPFR_RNDN);
            mpfr_set_zero(alpha_im, 1);
        } else {
            mpfr_div(prod, xk1_re, xk1_abs, MPFR_RNDN);
            mpfr_mul(alpha_re, prod, norm_x, MPFR_RNDN);
            mpfr_neg(alpha_re, alpha_re, MPFR_RNDN);
            mpfr_div(prod, xk1_im, xk1_abs, MPFR_RNDN);
            mpfr_mul(alpha_im, prod, norm_x, MPFR_RNDN);
            mpfr_neg(alpha_im, alpha_im, MPFR_RNDN);
        }
        /* u = x with u_{k+1} -= alpha. */
        mpfr_sub(u_re[k + 1], xk1_re, alpha_re, MPFR_RNDN);
        mpfr_sub(u_im[k + 1], xk1_im, alpha_im, MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) {
            mpfr_set(u_re[i], A_re[i * n + k], MPFR_RNDN);
            mpfr_set(u_im[i], A_im[i * n + k], MPFR_RNDN);
        }
        mpfr_set_zero(unorm2, 1);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(prod, u_re[i], u_re[i], MPFR_RNDN);
            mpfr_add(unorm2, unorm2, prod, MPFR_RNDN);
            mpfr_mul(prod, u_im[i], u_im[i], MPFR_RNDN);
            mpfr_add(unorm2, unorm2, prod, MPFR_RNDN);
        }
        if (mpfr_zero_p(unorm2)) {
            mpfr_set(sub_re[k], xk1_re, MPFR_RNDN);
            mpfr_set(sub_im[k], xk1_im, MPFR_RNDN);
            continue;
        }
        mpfr_sqrt(inv_unorm, unorm2, MPFR_RNDN);
        mpfr_ui_div(inv_unorm, 1, inv_unorm, MPFR_RNDN);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(u_re[i], u_re[i], inv_unorm, MPFR_RNDN);
            mpfr_mul(u_im[i], u_im[i], inv_unorm, MPFR_RNDN);
        }
        /* v = A u  (complex; A Hermitian). */
        for (size_t i = k + 1; i < n; i++) {
            mpfr_set_zero(s_re, 1); mpfr_set_zero(s_im, 1);
            for (size_t j = k + 1; j < n; j++) {
                /* s += A_ij * u_j */
                mpfr_mul(prod, A_re[i * n + j], u_re[j], MPFR_RNDN);
                mpfr_add(s_re, s_re, prod, MPFR_RNDN);
                mpfr_mul(prod, A_im[i * n + j], u_im[j], MPFR_RNDN);
                mpfr_sub(s_re, s_re, prod, MPFR_RNDN);
                mpfr_mul(prod, A_re[i * n + j], u_im[j], MPFR_RNDN);
                mpfr_add(s_im, s_im, prod, MPFR_RNDN);
                mpfr_mul(prod, A_im[i * n + j], u_re[j], MPFR_RNDN);
                mpfr_add(s_im, s_im, prod, MPFR_RNDN);
            }
            mpfr_set(v_re[i], s_re, MPFR_RNDN);
            mpfr_set(v_im[i], s_im, MPFR_RNDN);
        }
        /* alpha_v = u^H v  (real). */
        mpfr_set_zero(alpha_v, 1);
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul(prod, u_re[i], v_re[i], MPFR_RNDN);
            mpfr_add(alpha_v, alpha_v, prod, MPFR_RNDN);
            mpfr_mul(prod, u_im[i], v_im[i], MPFR_RNDN);
            mpfr_add(alpha_v, alpha_v, prod, MPFR_RNDN);
        }
        /* q = 2 v - 2 alpha_v u. */
        for (size_t i = k + 1; i < n; i++) {
            mpfr_mul_2si(prod, v_re[i], 1, MPFR_RNDN);
            mpfr_mul(s_re, alpha_v, u_re[i], MPFR_RNDN);
            mpfr_mul_2si(s_re, s_re, 1, MPFR_RNDN);
            mpfr_sub(q_re[i], prod, s_re, MPFR_RNDN);
            mpfr_mul_2si(prod, v_im[i], 1, MPFR_RNDN);
            mpfr_mul(s_im, alpha_v, u_im[i], MPFR_RNDN);
            mpfr_mul_2si(s_im, s_im, 1, MPFR_RNDN);
            mpfr_sub(q_im[i], prod, s_im, MPFR_RNDN);
        }
        /* A_ij -= u_i conj(q_j) + q_i conj(u_j). */
        for (size_t i = k + 1; i < n; i++) {
            for (size_t j = k + 1; j < n; j++) {
                /* u_i * conj(q_j) = (u_re + i u_im)(q_re - i q_im) */
                mpfr_mul(t_re, u_re[i], q_re[j], MPFR_RNDN);
                mpfr_mul(prod, u_im[i], q_im[j], MPFR_RNDN);
                mpfr_add(t_re, t_re, prod, MPFR_RNDN);
                mpfr_mul(t_im, u_im[i], q_re[j], MPFR_RNDN);
                mpfr_mul(prod, u_re[i], q_im[j], MPFR_RNDN);
                mpfr_sub(t_im, t_im, prod, MPFR_RNDN);
                /* q_i * conj(u_j) = (q_re + i q_im)(u_re - i u_im) */
                mpfr_mul(s_re, q_re[i], u_re[j], MPFR_RNDN);
                mpfr_mul(prod, q_im[i], u_im[j], MPFR_RNDN);
                mpfr_add(s_re, s_re, prod, MPFR_RNDN);
                mpfr_mul(s_im, q_im[i], u_re[j], MPFR_RNDN);
                mpfr_mul(prod, q_re[i], u_im[j], MPFR_RNDN);
                mpfr_sub(s_im, s_im, prod, MPFR_RNDN);
                mpfr_add(prod, t_re, s_re, MPFR_RNDN);
                mpfr_sub(A_re[i * n + j], A_re[i * n + j], prod, MPFR_RNDN);
                mpfr_add(prod, t_im, s_im, MPFR_RNDN);
                mpfr_sub(A_im[i * n + j], A_im[i * n + j], prod, MPFR_RNDN);
            }
        }
        /* Force analytic sub-column / sub-row. */
        mpfr_set(sub_re[k], alpha_re, MPFR_RNDN);
        mpfr_set(sub_im[k], alpha_im, MPFR_RNDN);
        mpfr_set(A_re[(k + 1) * n + k], alpha_re, MPFR_RNDN);
        mpfr_set(A_im[(k + 1) * n + k], alpha_im, MPFR_RNDN);
        mpfr_set(A_re[k * n + (k + 1)], alpha_re, MPFR_RNDN);
        mpfr_neg(A_im[k * n + (k + 1)], alpha_im, MPFR_RNDN);
        for (size_t i = k + 2; i < n; i++) {
            mpfr_set_zero(A_re[i * n + k], 1);
            mpfr_set_zero(A_im[i * n + k], 1);
            mpfr_set_zero(A_re[k * n + i], 1);
            mpfr_set_zero(A_im[k * n + i], 1);
        }
        /* Q <- Q H. */
        if (want_Q) {
            for (size_t i = 0; i < n; i++) {
                /* (Q u)_i restricted to j >= k+1. */
                mpfr_set_zero(s_re, 1); mpfr_set_zero(s_im, 1);
                for (size_t j = k + 1; j < n; j++) {
                    mpfr_mul(prod, Q_re[i * n + j], u_re[j], MPFR_RNDN);
                    mpfr_add(s_re, s_re, prod, MPFR_RNDN);
                    mpfr_mul(prod, Q_im[i * n + j], u_im[j], MPFR_RNDN);
                    mpfr_sub(s_re, s_re, prod, MPFR_RNDN);
                    mpfr_mul(prod, Q_re[i * n + j], u_im[j], MPFR_RNDN);
                    mpfr_add(s_im, s_im, prod, MPFR_RNDN);
                    mpfr_mul(prod, Q_im[i * n + j], u_re[j], MPFR_RNDN);
                    mpfr_add(s_im, s_im, prod, MPFR_RNDN);
                }
                mpfr_mul_2si(s_re, s_re, 1, MPFR_RNDN);
                mpfr_mul_2si(s_im, s_im, 1, MPFR_RNDN);
                /* Q_ij -= s * conj(u_j) = (s_re + i s_im)(u_re - i u_im) */
                for (size_t j = k + 1; j < n; j++) {
                    mpfr_mul(prod, s_re, u_re[j], MPFR_RNDN);
                    mpfr_mul(t_re, s_im, u_im[j], MPFR_RNDN);
                    mpfr_add(prod, prod, t_re, MPFR_RNDN);
                    mpfr_sub(Q_re[i * n + j], Q_re[i * n + j], prod, MPFR_RNDN);
                    mpfr_mul(prod, s_im, u_re[j], MPFR_RNDN);
                    mpfr_mul(t_re, s_re, u_im[j], MPFR_RNDN);
                    mpfr_sub(prod, prod, t_re, MPFR_RNDN);
                    mpfr_sub(Q_im[i * n + j], Q_im[i * n + j], prod, MPFR_RNDN);
                }
            }
        }
    }
    /* Diagonal -- real part. */
    for (size_t i = 0; i < n; i++) mpfr_set(diag[i], A_re[i * n + i], MPFR_RNDN);
    if (n >= 2) {
        mpfr_set(sub_re[n - 2], A_re[(n - 1) * n + (n - 2)], MPFR_RNDN);
        mpfr_set(sub_im[n - 2], A_im[(n - 1) * n + (n - 2)], MPFR_RNDN);
    }

    mpfr_clear(sigma); mpfr_clear(xk1_re); mpfr_clear(xk1_im);
    mpfr_clear(xk1_abs); mpfr_clear(norm_x);
    mpfr_clear(alpha_re); mpfr_clear(alpha_im);
    mpfr_clear(unorm2); mpfr_clear(inv_unorm); mpfr_clear(alpha_v);
    mpfr_clear(s_re); mpfr_clear(s_im);
    mpfr_clear(prod); mpfr_clear(t_re); mpfr_clear(t_im);
}

/* Phase correction: rotate D = diag(d_k) onto the tridiagonal so the
 * subdiagonal becomes real-positive.  Updates Q by post-multiplying. */
void direct_phase_correct_tridiag_M(mpfr_t* sub_re, mpfr_t* sub_im,
                                             size_t n, mpfr_prec_t bits,
                                             mpfr_t* Q_re, mpfr_t* Q_im,
                                             bool want_Q) {
    mpfr_t d_re, d_im, sr, si, mag, phase_re, phase_im;
    mpfr_t new_d_re, new_d_im, qr, qi, prod;
    mpfr_init2(d_re, bits); mpfr_init2(d_im, bits);
    mpfr_init2(sr,   bits); mpfr_init2(si,   bits);
    mpfr_init2(mag,  bits);
    mpfr_init2(phase_re, bits); mpfr_init2(phase_im, bits);
    mpfr_init2(new_d_re, bits); mpfr_init2(new_d_im, bits);
    mpfr_init2(qr, bits); mpfr_init2(qi, bits); mpfr_init2(prod, bits);

    mpfr_set_ui(d_re, 1, MPFR_RNDN);
    mpfr_set_zero(d_im, 1);

    for (size_t k = 0; k + 1 < n; k++) {
        mpfr_set(sr, sub_re[k], MPFR_RNDN);
        mpfr_set(si, sub_im[k], MPFR_RNDN);
        mpfr_hypot(mag, sr, si, MPFR_RNDN);
        if (mpfr_zero_p(mag)) {
            mpfr_set_ui(phase_re, 1, MPFR_RNDN);
            mpfr_set_zero(phase_im, 1);
        } else {
            mpfr_div(phase_re, sr, mag, MPFR_RNDN);
            mpfr_div(phase_im, si, mag, MPFR_RNDN);
        }
        /* d_{k+1} = d_k * phase. */
        mpfr_mul(new_d_re, d_re, phase_re, MPFR_RNDN);
        mpfr_mul(prod, d_im, phase_im, MPFR_RNDN);
        mpfr_sub(new_d_re, new_d_re, prod, MPFR_RNDN);
        mpfr_mul(new_d_im, d_re, phase_im, MPFR_RNDN);
        mpfr_mul(prod, d_im, phase_re, MPFR_RNDN);
        mpfr_add(new_d_im, new_d_im, prod, MPFR_RNDN);
        mpfr_set(d_re, new_d_re, MPFR_RNDN);
        mpfr_set(d_im, new_d_im, MPFR_RNDN);
        mpfr_set(sub_re[k], mag, MPFR_RNDN);
        mpfr_set_zero(sub_im[k], 1);
        if (want_Q) {
            for (size_t i = 0; i < n; i++) {
                mpfr_set(qr, Q_re[i * n + (k + 1)], MPFR_RNDN);
                mpfr_set(qi, Q_im[i * n + (k + 1)], MPFR_RNDN);
                mpfr_mul(prod, qr, d_re, MPFR_RNDN);
                mpfr_mul(new_d_re, qi, d_im, MPFR_RNDN);
                mpfr_sub(Q_re[i * n + (k + 1)], prod, new_d_re, MPFR_RNDN);
                mpfr_mul(prod, qr, d_im, MPFR_RNDN);
                mpfr_mul(new_d_re, qi, d_re, MPFR_RNDN);
                mpfr_add(Q_im[i * n + (k + 1)], prod, new_d_re, MPFR_RNDN);
            }
        }
    }
    mpfr_clear(d_re); mpfr_clear(d_im);
    mpfr_clear(sr);   mpfr_clear(si);
    mpfr_clear(mag);  mpfr_clear(phase_re); mpfr_clear(phase_im);
    mpfr_clear(new_d_re); mpfr_clear(new_d_im);
    mpfr_clear(qr);   mpfr_clear(qi);  mpfr_clear(prod);
}

/* V = Q Z, where Q is complex n*n and Z is real n*n. */
void direct_compose_complex_Q_real_Z_M(const mpfr_t* Q_re,
                                                const mpfr_t* Q_im,
                                                const mpfr_t* Z, size_t n,
                                                mpfr_prec_t bits,
                                                mpfr_t* V_re, mpfr_t* V_im) {
    mpfr_t s_re, s_im, prod;
    mpfr_init2(s_re, bits); mpfr_init2(s_im, bits); mpfr_init2(prod, bits);
    for (size_t i = 0; i < n; i++) {
        for (size_t k = 0; k < n; k++) {
            mpfr_set_zero(s_re, 1); mpfr_set_zero(s_im, 1);
            for (size_t j = 0; j < n; j++) {
                mpfr_mul(prod, Q_re[i * n + j], Z[j * n + k], MPFR_RNDN);
                mpfr_add(s_re, s_re, prod, MPFR_RNDN);
                mpfr_mul(prod, Q_im[i * n + j], Z[j * n + k], MPFR_RNDN);
                mpfr_add(s_im, s_im, prod, MPFR_RNDN);
            }
            mpfr_set(V_re[i * n + k], s_re, MPFR_RNDN);
            mpfr_set(V_im[i * n + k], s_im, MPFR_RNDN);
        }
    }
    mpfr_clear(s_re); mpfr_clear(s_im); mpfr_clear(prod);
}

/* Build a List[List[...]] of Hermitian eigenvectors at MPFR precision. */
Expr* direct_build_complex_hermitian_eigvec_list_M(const mpfr_t* V_re,
                                                            const mpfr_t* V_im,
                                                            size_t n,
                                                            const size_t* perm) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * n);
    for (size_t r = 0; r < n; r++) {
        size_t col = perm[r];
        Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            if (mpfr_zero_p(V_im[i * n + col])) {
                comps[i] = expr_new_mpfr_copy(V_re[i * n + col]);
            } else {
                Expr** args = (Expr**)malloc(sizeof(Expr*) * 2);
                args[0] = expr_new_mpfr_copy(V_re[i * n + col]);
                args[1] = expr_new_mpfr_copy(V_im[i * n + col]);
                comps[i] = expr_new_function(expr_new_symbol(SYM_Complex),
                                              args, 2);
                free(args);
            }
        }
        rows[r] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
        free(comps);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    free(rows);
    return out;
}

/* Top-level Direct kernel for complex Hermitian MPFR input. */
static Expr* direct_complex_hermitian_mpfr(const MatM* A, MateigenWant want,
                                             Expr* k_spec) {
    size_t n = A->n;
    mpfr_prec_t bits = A->bits;
    if (n == 0) return NULL;

    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

    /* Working copy of A. */
    mpfr_t* W_re = mpfr_array_alloc(n * n, bits);
    mpfr_t* W_im = mpfr_array_alloc(n * n, bits);
    for (size_t i = 0; i < n * n; i++) {
        mpfr_set(W_re[i], A->re[i], MPFR_RNDN);
        mpfr_set(W_im[i], A->im[i], MPFR_RNDN);
    }

    mpfr_t* diag   = mpfr_array_alloc(n, bits);
    mpfr_t* sub_re = mpfr_array_alloc(n, bits);
    mpfr_t* sub_im = mpfr_array_alloc(n, bits);
    mpfr_t* u_re   = mpfr_array_alloc(n, bits);
    mpfr_t* u_im   = mpfr_array_alloc(n, bits);
    mpfr_t* v_re   = mpfr_array_alloc(n, bits);
    mpfr_t* v_im   = mpfr_array_alloc(n, bits);
    mpfr_t* q_re   = mpfr_array_alloc(n, bits);
    mpfr_t* q_im   = mpfr_array_alloc(n, bits);
    mpfr_t* Q_re   = want_Q ? mpfr_array_alloc(n * n, bits) : NULL;
    mpfr_t* Q_im   = want_Q ? mpfr_array_alloc(n * n, bits) : NULL;

    if (n == 1) {
        mpfr_set(diag[0], W_re[0], MPFR_RNDN);
        if (want_Q) {
            mpfr_set_ui(Q_re[0], 1, MPFR_RNDN);
            mpfr_set_zero(Q_im[0], 1);
        }
    } else {
        direct_tridiag_complex_hermitian_M(W_re, W_im, n, bits,
                                            diag, sub_re, sub_im,
                                            Q_re, Q_im, want_Q,
                                            u_re, u_im, v_re, v_im, q_re, q_im);
        direct_phase_correct_tridiag_M(sub_re, sub_im, n, bits,
                                          Q_re, Q_im, want_Q);
    }

    mpfr_array_free(W_re, n * n);
    mpfr_array_free(W_im, n * n);
    mpfr_array_free(u_re, n); mpfr_array_free(u_im, n);
    mpfr_array_free(v_re, n); mpfr_array_free(v_im, n);
    mpfr_array_free(q_re, n); mpfr_array_free(q_im, n);

    /* Real symmetric tridiagonal QR (sub is now real-positive). */
    mpfr_t* Z   = want_Q ? mpfr_array_alloc(n * n, bits) : NULL;
    if (want_Q) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                mpfr_set_si(Z[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);
    }
    mpfr_t* tmp = mpfr_array_alloc(12, bits);
    int qr_status = (n >= 2)
        ? direct_symtridiag_qr_M(diag, sub_re, n, bits, Z, want_Q, tmp)
        : 0;
    mpfr_array_free(tmp, 12);
    mpfr_array_free(sub_re, n);
    mpfr_array_free(sub_im, n);

    if (qr_status != 0) {
        mpfr_array_free(diag, n);
        if (Q_re) { mpfr_array_free(Q_re, n * n); mpfr_array_free(Q_im, n * n); }
        if (Z)    mpfr_array_free(Z, n * n);
        return NULL;
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_M(diag, n, perm);

    Expr* result = NULL;
    Expr* result_vecs = NULL;
    if (want_Q) {
        mpfr_t* V_re = mpfr_array_alloc(n * n, bits);
        mpfr_t* V_im = mpfr_array_alloc(n * n, bits);
        direct_compose_complex_Q_real_Z_M(Q_re, Q_im, Z, n, bits, V_re, V_im);
        result_vecs = direct_build_complex_hermitian_eigvec_list_M(V_re, V_im, n, perm);
        mpfr_array_free(V_re, n * n);
        mpfr_array_free(V_im, n * n);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        result = direct_build_real_eigenvalue_list_M(diag, n, perm);
    }

    mpfr_array_free(diag, n);
    if (Q_re) { mpfr_array_free(Q_re, n * n); mpfr_array_free(Q_im, n * n); }
    if (Z)    mpfr_array_free(Z, n * n);
    free(perm);

    return direct_finish(result, result_vecs, k_spec);
}

/* ===================================================================
 * 2d-D: Complex general (non-Hermitian) MPFR Direct kernel
 *
 * Reuses the 2d-B real-general MPFR pipeline via the same 2n x 2n
 * real block embedding M = [[R, -S], [S, R]] used by the machine
 * direct_complex_general_machine.  Grouped Gram-Schmidt at MPFR
 * precision extracts the n distinct A-eigenvectors from the doubled
 * M-eigenvectors.  See the comment above direct_complex_general_machine
 * for the algorithmic motivation.
 * =================================================================== */

static Expr* direct_complex_general_mpfr(const MatM* A, MateigenWant want,
                                           Expr* k_spec) {
    size_t n = A->n;
    mpfr_prec_t bits = A->bits;
    if (n == 0) return NULL;
    size_t N = 2 * n;

    bool want_Q = (want & MATEIGEN_WANT_VECTORS) != 0;

    /* Build the real 2n x 2n block matrix. */
    mpfr_t* H = mpfr_array_alloc(N * N, bits);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            mpfr_set(H[i * N + j],                 A->re[i * n + j], MPFR_RNDN);
            mpfr_neg(H[i * N + (j + n)],           A->im[i * n + j], MPFR_RNDN);
            mpfr_set(H[(i + n) * N + j],           A->im[i * n + j], MPFR_RNDN);
            mpfr_set(H[(i + n) * N + (j + n)],     A->re[i * n + j], MPFR_RNDN);
        }
    }

    /* Always accumulate Q -- values-only path still needs eigenvectors
     * to disambiguate the doubled spectrum. */
    mpfr_t* Q = mpfr_array_alloc(N * N, bits);
    for (size_t i = 0; i < N; i++)
        for (size_t j = 0; j < N; j++)
            mpfr_set_si(Q[i * N + j], (i == j) ? 1 : 0, MPFR_RNDN);

    mpfr_t* u   = mpfr_array_alloc(N, bits);
    mpfr_t* tmp = mpfr_array_alloc(14, bits);
    if (N >= 3) direct_hessenberg_real_M(H, N, bits, u, Q, tmp);

    mpfr_t* M_eval_re = mpfr_array_alloc(N, bits);
    mpfr_t* M_eval_im = mpfr_array_alloc(N, bits);
    for (size_t i = 0; i < N; i++) {
        mpfr_set_zero(M_eval_re[i], 1);
        mpfr_set_zero(M_eval_im[i], 1);
    }
    int qr_status = direct_qr_real_general_M(H, N, bits, M_eval_re, M_eval_im,
                                               Q, tmp);
    if (qr_status != 0) {
        mpfr_array_free(H, N * N);
        mpfr_array_free(Q, N * N);
        mpfr_array_free(u, N);
        mpfr_array_free(tmp, 14);
        mpfr_array_free(M_eval_re, N);
        mpfr_array_free(M_eval_im, N);
        return NULL;
    }

    /* Eigenvectors of M (in the original basis). */
    mpfr_t* M_evec_re = mpfr_array_alloc(N * N, bits);
    mpfr_t* M_evec_im = mpfr_array_alloc(N * N, bits);
    /* calloc (not malloc) so GCC -O3 cross-procedural -Wmaybe-uninitialized
     * doesn't fire after schur_compute_eigvecs_M is inlined into the dispatcher. */
    size_t* identity_perm = (size_t*)calloc(N, sizeof(size_t));
    for (size_t i = 0; i < N; i++) identity_perm[i] = i;
    schur_compute_eigvecs_M(H, Q, N, bits, M_eval_re, M_eval_im,
                              identity_perm, M_evec_re, M_evec_im);
    free(identity_perm);
    mpfr_array_free(H, N * N);
    mpfr_array_free(Q, N * N);
    mpfr_array_free(u, N);
    mpfr_array_free(tmp, 14);

    /* Tolerances scaled to ~|spec|. */
    mpfr_t spec_norm, group_tol, extract_threshold, mag, dr, di;
    mpfr_init2(spec_norm, bits); mpfr_set_zero(spec_norm, 1);
    mpfr_init2(group_tol, bits);
    mpfr_init2(extract_threshold, bits);
    mpfr_init2(mag, bits);
    mpfr_init2(dr, bits); mpfr_init2(di, bits);
    for (size_t i = 0; i < N; i++) {
        mpfr_hypot(mag, M_eval_re[i], M_eval_im[i], MPFR_RNDN);
        if (mpfr_cmp(mag, spec_norm) > 0) mpfr_set(spec_norm, mag, MPFR_RNDN);
    }
    if (mpfr_zero_p(spec_norm)) mpfr_set_ui(spec_norm, 1, MPFR_RNDN);
    /* group_tol = 2^{-bits/2 + 6} * spec_norm * N -- generous so that
     * any pair (lambda, conj lambda) groups together; tighter would be
     * brittle under non-symmetric QR roundoff. */
    mpfr_set_ui(group_tol, 1, MPFR_RNDN);
    mpfr_div_2si(group_tol, group_tol, (long)bits / 2 - 6, MPFR_RNDN);
    mpfr_mul(group_tol, group_tol, spec_norm, MPFR_RNDN);
    mpfr_mul_ui(group_tol, group_tol, (unsigned long)N, MPFR_RNDN);
    /* extract_threshold = sqrt(n) * 2^{-bits/2 + 6} -- midway between
     * the +J subspace norm ~ sqrt(2) and the -J subspace norm ~ 2^-bits. */
    mpfr_set_ui(extract_threshold, 1, MPFR_RNDN);
    mpfr_div_2si(extract_threshold, extract_threshold, (long)bits / 2 - 6,
                   MPFR_RNDN);
    mpfr_sqrt_ui(mag, (unsigned long)n, MPFR_RNDN);
    mpfr_mul(extract_threshold, extract_threshold, mag, MPFR_RNDN);
    mpfr_t threshold_sq;
    mpfr_init2(threshold_sq, bits);
    mpfr_mul(threshold_sq, extract_threshold, extract_threshold, MPFR_RNDN);

    int* used = (int*)calloc(N, sizeof(int));
    mpfr_t* A_eval_re = mpfr_array_alloc(n, bits);
    mpfr_t* A_eval_im = mpfr_array_alloc(n, bits);
    mpfr_t* A_evec_re = mpfr_array_alloc(n * n, bits);
    mpfr_t* A_evec_im = mpfr_array_alloc(n * n, bits);
    for (size_t i = 0; i < n; i++) {
        mpfr_set_zero(A_eval_re[i], 1); mpfr_set_zero(A_eval_im[i], 1);
    }
    for (size_t i = 0; i < n * n; i++) {
        mpfr_set_zero(A_evec_re[i], 1); mpfr_set_zero(A_evec_im[i], 1);
    }
    mpfr_t* cand_re = mpfr_array_alloc(n, bits);
    mpfr_t* cand_im = mpfr_array_alloc(n, bits);
    mpfr_t pr, pi, vr, vi, pvr, pvi, norm2, inv, prod;
    mpfr_init2(pr, bits); mpfr_init2(pi, bits);
    mpfr_init2(vr, bits); mpfr_init2(vi, bits);
    mpfr_init2(pvr, bits); mpfr_init2(pvi, bits);
    mpfr_init2(norm2, bits); mpfr_init2(inv, bits);
    mpfr_init2(prod, bits);

    size_t out = 0;
    for (size_t i = 0; i < N && out < n; i++) {
        if (used[i]) continue;
        used[i] = 1;
        size_t group_start = out;
        for (size_t j = i; j < N && out < n; j++) {
            if (j != i) {
                if (used[j]) continue;
                mpfr_sub(dr, M_eval_re[j], M_eval_re[i], MPFR_RNDN);
                mpfr_sub(di, M_eval_im[j], M_eval_im[i], MPFR_RNDN);
                mpfr_hypot(mag, dr, di, MPFR_RNDN);
                if (mpfr_cmp(mag, group_tol) > 0) continue;
                used[j] = 1;
            }
            /* Candidate x = (a - d) + i (b + c). */
            for (size_t l = 0; l < n; l++) {
                mpfr_sub(cand_re[l], M_evec_re[j * N + l],
                                       M_evec_im[j * N + (l + n)], MPFR_RNDN);
                mpfr_add(cand_im[l], M_evec_re[j * N + (l + n)],
                                       M_evec_im[j * N + l],       MPFR_RNDN);
            }
            /* Complex Gram-Schmidt (twice). */
            for (int pass = 0; pass < 2; pass++) {
                for (size_t f = group_start; f < out; f++) {
                    mpfr_set_zero(pr, 1); mpfr_set_zero(pi, 1);
                    for (size_t l = 0; l < n; l++) {
                        mpfr_set(vr, A_evec_re[f * n + l], MPFR_RNDN);
                        mpfr_set(vi, A_evec_im[f * n + l], MPFR_RNDN);
                        /* conj(V_f) . cand = (vr - i vi)(cand_re + i cand_im) */
                        mpfr_mul(prod, vr, cand_re[l], MPFR_RNDN);
                        mpfr_add(pr, pr, prod, MPFR_RNDN);
                        mpfr_mul(prod, vi, cand_im[l], MPFR_RNDN);
                        mpfr_add(pr, pr, prod, MPFR_RNDN);
                        mpfr_mul(prod, vr, cand_im[l], MPFR_RNDN);
                        mpfr_add(pi, pi, prod, MPFR_RNDN);
                        mpfr_mul(prod, vi, cand_re[l], MPFR_RNDN);
                        mpfr_sub(pi, pi, prod, MPFR_RNDN);
                    }
                    for (size_t l = 0; l < n; l++) {
                        mpfr_set(vr, A_evec_re[f * n + l], MPFR_RNDN);
                        mpfr_set(vi, A_evec_im[f * n + l], MPFR_RNDN);
                        /* (pr + i pi)(vr + i vi) */
                        mpfr_mul(pvr, pr, vr, MPFR_RNDN);
                        mpfr_mul(prod, pi, vi, MPFR_RNDN);
                        mpfr_sub(pvr, pvr, prod, MPFR_RNDN);
                        mpfr_mul(pvi, pr, vi, MPFR_RNDN);
                        mpfr_mul(prod, pi, vr, MPFR_RNDN);
                        mpfr_add(pvi, pvi, prod, MPFR_RNDN);
                        mpfr_sub(cand_re[l], cand_re[l], pvr, MPFR_RNDN);
                        mpfr_sub(cand_im[l], cand_im[l], pvi, MPFR_RNDN);
                    }
                }
            }
            mpfr_set_zero(norm2, 1);
            for (size_t l = 0; l < n; l++) {
                mpfr_mul(prod, cand_re[l], cand_re[l], MPFR_RNDN);
                mpfr_add(norm2, norm2, prod, MPFR_RNDN);
                mpfr_mul(prod, cand_im[l], cand_im[l], MPFR_RNDN);
                mpfr_add(norm2, norm2, prod, MPFR_RNDN);
            }
            if (mpfr_cmp(norm2, threshold_sq) < 0) continue;
            mpfr_sqrt(inv, norm2, MPFR_RNDN);
            mpfr_ui_div(inv, 1, inv, MPFR_RNDN);
            for (size_t l = 0; l < n; l++) {
                mpfr_mul(A_evec_re[out * n + l], cand_re[l], inv, MPFR_RNDN);
                mpfr_mul(A_evec_im[out * n + l], cand_im[l], inv, MPFR_RNDN);
            }
            mpfr_set(A_eval_re[out], M_eval_re[i], MPFR_RNDN);
            mpfr_set(A_eval_im[out], M_eval_im[i], MPFR_RNDN);
            out++;
        }
    }

    free(used);
    mpfr_array_free(M_eval_re, N); mpfr_array_free(M_eval_im, N);
    mpfr_array_free(M_evec_re, N * N); mpfr_array_free(M_evec_im, N * N);
    mpfr_array_free(cand_re, n); mpfr_array_free(cand_im, n);
    mpfr_clear(spec_norm); mpfr_clear(group_tol);
    mpfr_clear(extract_threshold); mpfr_clear(threshold_sq);
    mpfr_clear(mag); mpfr_clear(dr); mpfr_clear(di);
    mpfr_clear(pr); mpfr_clear(pi);
    mpfr_clear(vr); mpfr_clear(vi);
    mpfr_clear(pvr); mpfr_clear(pvi);
    mpfr_clear(norm2); mpfr_clear(inv); mpfr_clear(prod);

    if (out != n) {
        mpfr_array_free(A_eval_re, n); mpfr_array_free(A_eval_im, n);
        mpfr_array_free(A_evec_re, n * n); mpfr_array_free(A_evec_im, n * n);
        return NULL;
    }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_complex_M(A_eval_re, A_eval_im, n, perm);

    Expr* result = NULL;
    Expr* result_vecs = NULL;
    if (want_Q) {
        mpfr_t* V_re = mpfr_array_alloc(n * n, bits);
        mpfr_t* V_im = mpfr_array_alloc(n * n, bits);
        for (size_t k = 0; k < n; k++) {
            size_t src = perm[k];
            for (size_t l = 0; l < n; l++) {
                mpfr_set(V_re[k * n + l], A_evec_re[src * n + l], MPFR_RNDN);
                mpfr_set(V_im[k * n + l], A_evec_im[src * n + l], MPFR_RNDN);
            }
        }
        result_vecs = direct_build_complex_eigenvector_list_M(V_re, V_im, n);
        mpfr_array_free(V_re, n * n);
        mpfr_array_free(V_im, n * n);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        result = direct_build_complex_eigenvalue_list_M(A_eval_re, A_eval_im,
                                                          n, perm);
    }

    mpfr_array_free(A_eval_re, n); mpfr_array_free(A_eval_im, n);
    mpfr_array_free(A_evec_re, n * n); mpfr_array_free(A_evec_im, n * n);
    free(perm);

    return direct_finish(result, result_vecs, k_spec);
}

/* Symmetry tolerance n * 2^{-bits+4} * ||M||_inf for a real MatM. */
static void gen_mpfr_sym_tol(const MatM* M, mpfr_t tol) {
    mpfr_prec_t bits = M->bits;
    matM_norm_inf_real(M->re, M->n, bits, tol);
    if (mpfr_zero_p(tol)) mpfr_set_ui(tol, 1, MPFR_RNDN);
    mpfr_div_2si(tol, tol, (long)bits - 4, MPFR_RNDN);
    mpfr_mul_ui(tol, tol, (unsigned long)M->n, MPFR_RNDN);
}

/* The two triangular solves of the symmetric-definite reduction
 * C = L^-1 A L^-T (direct_generalized_mpfr), split over threads. */
typedef struct {
    const mpfr_t* L;    /* n x n lower Cholesky factor of B */
    const mpfr_t* A;    /* n x n symmetric */
    mpfr_t* W;          /* L^-1 A */
    mpfr_t* C;          /* lower triangle of W L^-T */
    size_t n;
    mpfr_prec_t bits;
} GenRed;

/* W[:, j] = L^-1 A[:, j] for the columns j in [lo, hi).  Forward
 * substitution keeps the rows above a column's first nonzero zero, so the
 * sums start there: a diagonal or banded A costs a third of a dense one. */
static void gen_red_w(void* c0, int64_t lo, int64_t hi, int chunk)
{
    (void)chunk;
    GenRed* g = (GenRed*)c0;
    size_t n = g->n;
    mpfr_t acc, t;
    mpfr_init2(acc, g->bits);
    mpfr_init2(t, g->bits);
    for (size_t j = (size_t)lo; j < (size_t)hi; j++) {
        size_t f = 0;
        while (f < n && mpfr_zero_p(g->A[f * n + j])) f++;
        for (size_t i = 0; i < f; i++) mpfr_set_zero(g->W[i * n + j], 1);
        for (size_t i = f; i < n; i++) {
            mpfr_set(acc, g->A[i * n + j], MPFR_RNDN);
            for (size_t k = f; k < i; k++) {
                mpfr_mul(t, g->L[i * n + k], g->W[k * n + j], MPFR_RNDN);
                mpfr_sub(acc, acc, t, MPFR_RNDN);
            }
            mpfr_div(g->W[i * n + j], acc, g->L[i * n + i], MPFR_RNDN);
        }
    }
    mpfr_clear(acc);
    mpfr_clear(t);
}

/* Lower triangle of row i of C = W L^-T, solving C[i, :] L^T = W[i, :]:
 * C[i, j] = (W[i, j] - sum_{k<j} C[i, k] L[j, k]) / L[j, j] for j <= i.
 * Row i costs ~i^2/2, so the range index is interleaved over the rows
 * (0, n-1, 1, n-2, ...) to balance the chunks. */
static void gen_red_c(void* c0, int64_t lo, int64_t hi, int chunk)
{
    (void)chunk;
    GenRed* g = (GenRed*)c0;
    size_t n = g->n;
    mpfr_t acc, t;
    mpfr_init2(acc, g->bits);
    mpfr_init2(t, g->bits);
    for (int64_t ti = lo; ti < hi; ti++) {
        size_t i = (ti % 2 == 0) ? (size_t)(ti / 2) : n - 1 - (size_t)(ti / 2);
        for (size_t j = 0; j <= i; j++) {
            mpfr_set(acc, g->W[i * n + j], MPFR_RNDN);
            for (size_t k = 0; k < j; k++) {
                mpfr_mul(t, g->C[i * n + k], g->L[j * n + k], MPFR_RNDN);
                mpfr_sub(acc, acc, t, MPFR_RNDN);
            }
            mpfr_div(g->C[i * n + j], acc, g->L[j * n + j], MPFR_RNDN);
        }
    }
    mpfr_clear(acc);
    mpfr_clear(t);
}

/* Generalized MPFR eigenproblem  A x = lambda B x  for a real pencil.
 *
 * The arbitrary-precision twin of direct_generalized_machine.  Without it
 * a pencil whose cells carry more than machine precision was coerced to
 * doubles and solved by LAPACK, so Eigenvalues[{a, b}] at 40 digits
 * answered with machine accuracy (a 200-mode sine Galerkin pencil was
 * wrong in its 11th digit) while labelling nothing as machine.
 *
 *   - A and B symmetric, B positive definite: Cholesky B = L L^T and the
 *     symmetric standard problem C = L^-1 A L^-T, whose spectrum is the
 *     pencil's and real by construction (direct_real_sym_mpfr maps the
 *     eigenvectors back through L^-T).
 *   - otherwise: B = P L U with partial pivoting and the standard problem
 *     B^-1 A (same eigenvalues and eigenvectors) through the real general
 *     kernel.
 *
 * Returns NULL (the caller falls back) for a complex pencil or a
 * numerically singular B -- an infinite eigenvalue, which the machine
 * dggev / symbolic paths report. */
static Expr* direct_generalized_mpfr(const MatM* A, const MatM* B,
                                     MateigenWant want, Expr* k_spec) {
    size_t n = A->n;
    mpfr_prec_t bits = A->bits;
    if (n == 0 || B->n != n || A->is_complex || B->is_complex) return NULL;

    mpfr_t tolA, tolB, acc, t;
    mpfr_inits2(bits, tolA, tolB, acc, t, (mpfr_ptr)0);
    gen_mpfr_sym_tol(A, tolA);
    gen_mpfr_sym_tol(B, tolB);
    bool symdef = matM_is_real_symmetric(A, tolA) && matM_is_real_symmetric(B, tolB);

    Expr* out = NULL;
    bool done = false;
    if (symdef) {
        /* Cholesky B = L L^T (row-major lower L; upper part stays 0). */
        mpfr_t* L = mpfr_array_alloc(n * n, bits);
        for (size_t i = 0; i < n * n; i++) mpfr_set_zero(L[i], 1);
        bool pd = true;
        for (size_t j = 0; j < n && pd; j++) {
            mpfr_set(acc, B->re[j * n + j], MPFR_RNDN);
            for (size_t k = 0; k < j; k++) {
                mpfr_sqr(t, L[j * n + k], MPFR_RNDN);
                mpfr_sub(acc, acc, t, MPFR_RNDN);
            }
            if (mpfr_sgn(acc) <= 0) { pd = false; break; }
            mpfr_sqrt(L[j * n + j], acc, MPFR_RNDN);
            for (size_t i = j + 1; i < n; i++) {
                mpfr_set(acc, B->re[i * n + j], MPFR_RNDN);
                for (size_t k = 0; k < j; k++) {
                    mpfr_mul(t, L[i * n + k], L[j * n + k], MPFR_RNDN);
                    mpfr_sub(acc, acc, t, MPFR_RNDN);
                }
                mpfr_div(L[i * n + j], acc, L[j * n + j], MPFR_RNDN);
            }
        }
        if (pd) {
            /* C = L^-1 A L^-T in two triangular solves: W = L^-1 A
             * (columns independent), then C = W L^-T row by row, only
             * its lower triangle (C is symmetric; rows independent). */
            mpfr_t* W = mpfr_array_alloc(n * n, bits);
            mpfr_t* C = mpfr_array_alloc(n * n, bits);
            GenRed gr = { (const mpfr_t*)L, (const mpfr_t*)A->re, W, C, n, bits };
            double limbs = (double)bits / 64.0;
            double nn = (double)n;
            mp_parallel_for(gen_red_w, &gr, (int64_t)n, nn * nn * nn / 2.0 * limbs * limbs);
            mp_parallel_for(gen_red_c, &gr, (int64_t)n, nn * nn * nn / 6.0 * limbs * limbs);
            for (size_t i = 0; i < n; i++)
                for (size_t j = i + 1; j < n; j++)
                    mpfr_set(C[i * n + j], C[j * n + i], MPFR_RNDN);
            mpfr_array_free(W, n * n);
            MatM Cm = { n, 0, bits, C, NULL };
            out = direct_real_sym_mpfr(&Cm, want, k_spec, (const mpfr_t*)L);
            mpfr_array_free(C, n * n);
            done = true;
        }
        mpfr_array_free(L, n * n);
    }

    if (!done) {
        /* Gaussian elimination with partial pivoting on [B | A]:
         * M = B^-1 A.  A pivot at or below n 2^-bits ||B|| is singular. */
        mpfr_t* U = mpfr_array_alloc(n * n, bits);
        mpfr_t* M = mpfr_array_alloc(n * n, bits);
        for (size_t i = 0; i < n * n; i++) {
            mpfr_set(U[i], B->re[i], MPFR_RNDN);
            mpfr_set(M[i], A->re[i], MPFR_RNDN);
        }
        mpfr_t floor_v;
        mpfr_init2(floor_v, bits);
        matM_norm_inf_real(B->re, n, bits, floor_v);
        mpfr_div_2si(floor_v, floor_v, (long)bits, MPFR_RNDN);
        mpfr_mul_ui(floor_v, floor_v, (unsigned long)n, MPFR_RNDN);
        bool singular = false;
        for (size_t k = 0; k < n; k++) {
            size_t p = k;
            for (size_t i = k + 1; i < n; i++)
                if (mpfr_cmpabs(U[i * n + k], U[p * n + k]) > 0) p = i;
            if (mpfr_cmpabs(U[p * n + k], floor_v) <= 0) { singular = true; break; }
            if (p != k)
                for (size_t j = 0; j < n; j++) {
                    mpfr_swap(U[p * n + j], U[k * n + j]);
                    mpfr_swap(M[p * n + j], M[k * n + j]);
                }
            for (size_t i = k + 1; i < n; i++) {
                if (mpfr_zero_p(U[i * n + k])) continue;
                mpfr_div(acc, U[i * n + k], U[k * n + k], MPFR_RNDN);
                for (size_t j = k + 1; j < n; j++) {
                    mpfr_mul(t, acc, U[k * n + j], MPFR_RNDN);
                    mpfr_sub(U[i * n + j], U[i * n + j], t, MPFR_RNDN);
                }
                for (size_t j = 0; j < n; j++) {
                    mpfr_mul(t, acc, M[k * n + j], MPFR_RNDN);
                    mpfr_sub(M[i * n + j], M[i * n + j], t, MPFR_RNDN);
                }
                mpfr_set_zero(U[i * n + k], 1);
            }
        }
        if (!singular) {
            for (size_t ii = n; ii-- > 0; )        /* back substitution */
                for (size_t j = 0; j < n; j++) {
                    mpfr_set(acc, M[ii * n + j], MPFR_RNDN);
                    for (size_t k = ii + 1; k < n; k++) {
                        mpfr_mul(t, U[ii * n + k], M[k * n + j], MPFR_RNDN);
                        mpfr_sub(acc, acc, t, MPFR_RNDN);
                    }
                    mpfr_div(M[ii * n + j], acc, U[ii * n + ii], MPFR_RNDN);
                }
            MatM Mm = { n, 0, bits, M, NULL };
            out = direct_real_general_mpfr(&Mm, want, k_spec);
        }
        mpfr_clear(floor_v);
        mpfr_array_free(U, n * n);
        mpfr_array_free(M, n * n);
    }

    mpfr_clears(tolA, tolB, acc, t, (mpfr_ptr)0);
    return out;
}

/* Dispatcher: route an MPFR-precision matrix through the appropriate
 * Direct kernel.  All four shapes (real symmetric, real general,
 * complex Hermitian, complex general) have MPFR implementations, and a
 * real pencil {m, a} goes through direct_generalized_mpfr. */
static Expr* direct_dispatch_mpfr(Expr* m, Expr* a, int64_t n,
                                    mpfr_prec_t bits,
                                    MateigenWant want, Expr* k_spec) {
    if (n <= 0)    return NULL;
    if (a != NULL) {
        MatM A, B;
        if (!matM_load(m, (size_t)n, bits, &A)) return NULL;
        if (!matM_load(a, (size_t)n, bits, &B)) { matM_free(&A); return NULL; }
        Expr* out = direct_generalized_mpfr(&A, &B, want, k_spec);
        matM_free(&A); matM_free(&B);
        return out;
    }

    MatM A;
    if (!matM_load(m, (size_t)n, bits, &A)) return NULL;

    Expr* out = NULL;
    /* Tolerance for Hermitian / symmetry detection: n * 2^{-bits+4} * ||A||_inf. */
    mpfr_t norm, tol, factor;
    mpfr_init2(norm,   bits);
    mpfr_init2(tol,    bits);
    mpfr_init2(factor, bits);
    if (A.is_complex) matM_norm_inf_complex(&A, norm);
    else              matM_norm_inf_real(A.re, A.n, bits, norm);
    if (mpfr_zero_p(norm)) mpfr_set_ui(norm, 1, MPFR_RNDN);
    mpfr_set_ui(factor, 1, MPFR_RNDN);
    mpfr_div_2si(factor, factor, (long)bits - 4, MPFR_RNDN);
    mpfr_mul_ui(factor, factor, (unsigned long)A.n, MPFR_RNDN);
    mpfr_mul(tol, norm, factor, MPFR_RNDN);

    if (A.is_complex) {
        if (matM_is_hermitian(&A, tol))
            out = direct_complex_hermitian_mpfr(&A, want, k_spec);
        else
            out = direct_complex_general_mpfr(&A, want, k_spec);
    } else {
        if (matM_is_real_symmetric(&A, tol))
            out = direct_real_sym_mpfr(&A, want, k_spec, NULL);
        else
            out = direct_real_general_mpfr(&A, want, k_spec);
    }

    mpfr_clear(norm); mpfr_clear(tol); mpfr_clear(factor);
    matM_free(&A);
    return out;
}
#endif /* USE_MPFR */


/* Fill a column-major real buffer cm[i + j*n] from a row-major real MatD. */
static void gen_cm_real(const MatD* M, double* cm) {
    size_t n = M->n;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            cm[i + j * n] = M->re[i * n + j];
}

/* Fill a column-major interleaved-complex buffer cm[2*(i + j*n)] from a
 * MatD (imag part 0 when the source is real). */
static void gen_cm_complex(const MatD* M, double* cm) {
    size_t n = M->n;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) {
            size_t o = 2 * (i + j * n);
            cm[o]     = M->re[i * n + j];
            cm[o + 1] = M->is_complex ? M->im[i * n + j] : 0.0;
        }
}

/* Generalized machine eigenproblem  A x = lambda B x  via LAPACK.
 *
 * Real symmetric-definite pencils go through dsygv (guaranteed-real
 * spectrum, matching scipy.linalg.eigh); Hermitian-definite through
 * zhegv; every other real / complex pencil through dggev / zggev.
 * Eigenvalues are sorted by descending |lambda| and eigenvectors are
 * normalized to unit 2-norm, exactly like the standard machine kernels
 * above, so Eigenvalues / Eigenvectors / Eigensystem of a numeric pencil
 * share one output convention.
 *
 * Returns NULL -- fall back to the exact symbolic path -- when there is
 * no LAPACK (the mat_lapack_* stubs report failure), when B is singular
 * (an infinite generalized eigenvalue, beta ~ 0, which the symbolic path
 * renders as Infinity), or when a LAPACK routine reports a numerical
 * failure.  This replaces the O(n!) Laplace determinant + symbolic
 * root-find that previously ran for EVERY numeric pencil and hung for
 * n >= 8. */
static Expr* direct_generalized_machine(const MatD* A, const MatD* B,
                                        MateigenWant want, Expr* k_spec) {
    size_t n = A->n;
    if (n == 0 || B->n != n) return NULL;
    bool want_vec = (want & MATEIGEN_WANT_VECTORS) != 0;
    int in = (int)n;
    bool is_complex = A->is_complex || B->is_complex;

    double* eval_re = (double*)calloc(n, sizeof(double));
    double* eval_im = (double*)calloc(n, sizeof(double));
    /* Raw eigenvectors in LAPACK order, row-major Vraw[j*n + i]. */
    double* Vr = want_vec ? (double*)calloc(n * n, sizeof(double)) : NULL;
    double* Vi = want_vec ? (double*)calloc(n * n, sizeof(double)) : NULL;
    if (!eval_re || !eval_im || (want_vec && (!Vr || !Vi))) {
        free(eval_re); free(eval_im); free(Vr); free(Vi); return NULL;
    }

    bool ok = false;
    bool infinite_ev = false;
    /* A singular pencil direction (alpha ~ 0 and beta ~ 0: a shared null
     * vector of A and B) has no eigenvalue -- it is Indeterminate, not the
     * rounding-noise quotient alpha / beta ({m, m} gave {1., 1.}). */
    unsigned char* indet = (unsigned char*)calloc(n, 1);
    if (!indet) { free(eval_re); free(eval_im); free(Vr); free(Vi); return NULL; }

    if (!is_complex) {
        double na = matD_norm_inf_real(A->re, n);
        double nb = matD_norm_inf_real(B->re, n);
        double tolA = 1e-12 * (na == 0.0 ? 1.0 : na) * (double)n;
        double tolB = 1e-12 * (nb == 0.0 ? 1.0 : nb) * (double)n;
        bool symdef = matD_is_real_symmetric(A, tolA) &&
                      matD_is_real_symmetric(B, tolB);

        if (symdef) {
            double* Ac = (double*)malloc(n * n * sizeof(double));
            double* Bc = (double*)malloc(n * n * sizeof(double));
            double* w  = (double*)malloc(n * sizeof(double));
            if (Ac && Bc && w) {
                gen_cm_real(A, Ac); gen_cm_real(B, Bc);
                int info = mat_lapack_dsygv(in, Ac, in, Bc, in, w);
                if (info == 0) {
                    for (size_t j = 0; j < n; j++) { eval_re[j] = w[j]; eval_im[j] = 0.0; }
                    if (want_vec)
                        for (size_t j = 0; j < n; j++)
                            for (size_t i = 0; i < n; i++)
                                Vr[j * n + i] = Ac[i + j * n];  /* col j -> eigvec j */
                    ok = true;
                }
                /* info != 0 (incl. B not positive definite) -> try dggev. */
            }
            free(Ac); free(Bc); free(w);
        }

        if (!ok) {
            double* Ac = (double*)malloc(n * n * sizeof(double));
            double* Bc = (double*)malloc(n * n * sizeof(double));
            double* ar = (double*)malloc(n * sizeof(double));
            double* ai = (double*)malloc(n * sizeof(double));
            double* be = (double*)malloc(n * sizeof(double));
            /* dggev is called with jobvr='V', so VR must be a valid buffer
             * even when the caller only wants eigenvalues. */
            double* VR = (double*)malloc(n * n * sizeof(double));
            if (Ac && Bc && ar && ai && be && VR) {
                gen_cm_real(A, Ac); gen_cm_real(B, Bc);
                int info = mat_lapack_dggev(in, Ac, in, Bc, in, ar, ai, be, VR, in);
                if (info == 0) {
                    for (size_t j = 0; j < n; j++) {
                        if (fabs(ar[j]) + fabs(ai[j]) <= tolA && fabs(be[j]) <= tolB) {
                            indet[j] = 1; eval_re[j] = 0.0; eval_im[j] = 0.0;
                            continue;
                        }
                        if (be[j] == 0.0) { infinite_ev = true; break; }
                        eval_re[j] = ar[j] / be[j];
                        eval_im[j] = ai[j] / be[j];
                    }
                    if (!infinite_ev) {
                        if (want_vec) {
                            /* Conjugate-pair VR unpacking, dgeev convention:
                             * dggev guarantees beta >= 0, so sign(imag) = sign(ai). */
                            for (size_t j = 0; j < n; j++)
                                for (size_t i = 0; i < n; i++) {
                                    double re, im;
                                    if (ai[j] == 0.0)      { re = VR[i + j * n];       im = 0.0; }
                                    else if (ai[j] > 0.0)  { re = VR[i + j * n];       im = VR[i + (j + 1) * n]; }
                                    else                   { re = VR[i + (j - 1) * n]; im = -VR[i + j * n]; }
                                    Vr[j * n + i] = re; Vi[j * n + i] = im;
                                }
                        }
                        ok = true;
                    }
                }
            }
            free(Ac); free(Bc); free(ar); free(ai); free(be); free(VR);
        }
    } else {
        double na = matD_norm_inf_complex(A);
        double nb = matD_norm_inf_complex(B);
        double tolA = 1e-12 * (na == 0.0 ? 1.0 : na) * (double)n;
        double tolB = 1e-12 * (nb == 0.0 ? 1.0 : nb) * (double)n;
        bool hermdef = matD_is_hermitian(A, tolA) && matD_is_hermitian(B, tolB);

        if (hermdef) {
            double* Ac = (double*)malloc(2 * n * n * sizeof(double));
            double* Bc = (double*)malloc(2 * n * n * sizeof(double));
            double* w  = (double*)malloc(n * sizeof(double));
            if (Ac && Bc && w) {
                gen_cm_complex(A, Ac); gen_cm_complex(B, Bc);
                int info = mat_lapack_zhegv(in, Ac, in, Bc, in, w);
                if (info == 0) {
                    for (size_t j = 0; j < n; j++) { eval_re[j] = w[j]; eval_im[j] = 0.0; }
                    if (want_vec)
                        for (size_t j = 0; j < n; j++)
                            for (size_t i = 0; i < n; i++) {
                                size_t o = 2 * (i + j * n);
                                Vr[j * n + i] = Ac[o]; Vi[j * n + i] = Ac[o + 1];
                            }
                    ok = true;
                }
            }
            free(Ac); free(Bc); free(w);
        }

        if (!ok) {
            double* Ac = (double*)malloc(2 * n * n * sizeof(double));
            double* Bc = (double*)malloc(2 * n * n * sizeof(double));
            double* al = (double*)malloc(2 * n * sizeof(double));
            double* be = (double*)malloc(2 * n * sizeof(double));
            /* zggev is called with jobvr='V', so VR must be a valid buffer
             * even when the caller only wants eigenvalues. */
            double* VR = (double*)malloc(2 * n * n * sizeof(double));
            if (Ac && Bc && al && be && VR) {
                gen_cm_complex(A, Ac); gen_cm_complex(B, Bc);
                int info = mat_lapack_zggev(in, Ac, in, Bc, in, al, be, VR, in);
                if (info == 0) {
                    for (size_t j = 0; j < n; j++) {
                        double br = be[2 * j], bi = be[2 * j + 1];
                        double b2 = br * br + bi * bi;
                        if (b2 == 0.0) { infinite_ev = true; break; }
                        double are = al[2 * j], aim = al[2 * j + 1];
                        eval_re[j] = (are * br + aim * bi) / b2;   /* alpha / beta */
                        eval_im[j] = (aim * br - are * bi) / b2;
                    }
                    if (!infinite_ev) {
                        if (want_vec)
                            for (size_t j = 0; j < n; j++)
                                for (size_t i = 0; i < n; i++) {
                                    size_t o = 2 * (i + j * n);
                                    Vr[j * n + i] = VR[o]; Vi[j * n + i] = VR[o + 1];
                                }
                        ok = true;
                    }
                }
            }
            free(Ac); free(Bc); free(al); free(be); free(VR);
        }
    }

    if (!ok) { free(eval_re); free(eval_im); free(Vr); free(Vi); free(indet); return NULL; }

    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_complex(eval_re, eval_im, n, perm);

    Expr* out = NULL;
    Expr* out_vecs = NULL;
    if (want_vec) {
        double* Vs_re = (double*)malloc(sizeof(double) * n * n);
        double* Vs_im = (double*)malloc(sizeof(double) * n * n);
        for (size_t s = 0; s < n; s++) {
            size_t j = perm[s];
            double norm2 = 0.0;
            for (size_t i = 0; i < n; i++)
                norm2 += Vr[j * n + i] * Vr[j * n + i] + Vi[j * n + i] * Vi[j * n + i];
            double inv = (norm2 > 0.0) ? 1.0 / sqrt(norm2) : 1.0;
            for (size_t i = 0; i < n; i++) {
                Vs_re[s * n + i] = Vr[j * n + i] * inv;
                Vs_im[s * n + i] = Vi[j * n + i] * inv;
            }
        }
        out_vecs = direct_build_complex_eigenvector_list(Vs_re, Vs_im, n);
        free(Vs_re); free(Vs_im);
    }
    if (want & MATEIGEN_WANT_VALUES) {
        out = direct_build_complex_eigenvalue_list(eval_re, eval_im, n, perm);
        for (size_t s = 0; out && s < n; s++)
            if (indet[perm[s]]) {
                expr_free(out->data.function.args[s]);
                out->data.function.args[s] = expr_new_symbol(SYM_Indeterminate);
            }
    }

    free(eval_re); free(eval_im); free(Vr); free(Vi); free(perm); free(indet);
    return direct_finish(out, out_vecs, k_spec);
}

/* Dispatcher entry point: route a numeric matrix through the
 * appropriate "Direct" kernel.  Returns NULL when the matrix shape
 * isn't yet supported by a numerical kernel so the caller can fall
 * back to the symbolic path.  A generalised pencil ({m, a}) first tries
 * the LAPACK dsygv/dggev machine path and only falls back to symbolic
 * for a singular B or non-numeric content.
 *
 * Implemented kernels:
 *   - Real symmetric (machine precision):           values + vectors.
 *   - Real non-symmetric (machine precision):       values + vectors.
 *   - Complex Hermitian (machine precision):        values + vectors.
 *   - Complex non-Hermitian (machine precision):    values + vectors.
 *   - Real symmetric MPFR (step 2d-A):              values + vectors.
 *   - Real non-symmetric MPFR (step 2d-B):          values + vectors.
 *   - Complex Hermitian MPFR (step 2d-C):           values + vectors.
 *   - Complex non-Hermitian MPFR (step 2d-D):       values + vectors.
 *
 * Generalised pencils ({m, a}) still flow through the symbolic path.
 */
static Expr* direct_dispatch_machine(Expr* m, Expr* a, int64_t n,
                                       MateigenWant want, Expr* k_spec) {
    if (n <= 0)    return NULL;

    MatD A;
    if (!matD_load(m, (size_t)n, &A)) return NULL;

    if (a != NULL) {                     /* generalised pencil A x = lambda B x */
        MatD B;
        if (!matD_load(a, (size_t)n, &B)) { matD_free(&A); return NULL; }
        Expr* gout = direct_generalized_machine(&A, &B, want, k_spec);
        matD_free(&A); matD_free(&B);
        return gout;                     /* NULL -> symbolic fallback */
    }

    Expr* out = NULL;
    if (A.is_complex) {
        double norm = matD_norm_inf_complex(&A);
        double herm_tol = 1e-12 * (norm == 0.0 ? 1.0 : norm) * (double)A.n;
        if (matD_is_hermitian(&A, herm_tol)) {
            out = direct_complex_hermitian_machine(&A, want, k_spec);
        } else {
            out = direct_complex_general_machine(&A, want, k_spec);
        }
    } else {
        double norm = matD_norm_inf_real(A.re, A.n);
        double sym_tol = 1e-12 * (norm == 0.0 ? 1.0 : norm) * (double)A.n;
        if (matD_is_real_symmetric(&A, sym_tol)) {
            out = direct_real_sym_machine(&A, want, k_spec);
        } else {
            out = direct_real_general_machine(&A, want, k_spec);
        }
    }
    matD_free(&A);
    return out;
}

/* Top-level "Direct" dispatcher.  Picks the MPFR kernel when any
 * input leaf carries MPFR precision (per common_scan_inexact); falls
 * back to the machine-precision kernel otherwise, or when the MPFR
 * kernel for the matrix shape isn't yet wired. */
Expr* direct_dispatch(Expr* m, Expr* a, int64_t n,
                               MateigenWant want, Expr* k_spec) {
    CommonInexactInfo info = common_scan_inexact(m);
    if (a) {
        CommonInexactInfo ia = common_scan_inexact(a);
        if (ia.has_inexact && (!info.has_inexact || ia.min_bits < info.min_bits))
            info = ia;
    }
#ifdef USE_MPFR
    if (info.has_inexact && info.min_bits > 53) {
        Expr* out = direct_dispatch_mpfr(m, a, n, (mpfr_prec_t)info.min_bits,
                                          want, k_spec);
        if (out) return out;
        /* MPFR kernel not yet wired for this matrix shape -- fall
         * through to the machine kernel.  The machine kernel will
         * coerce the MPFR cells to doubles via eigen_leaf_to_double,
         * which is the closest behaviour-preserving fallback. */
    }
#else
    (void)info;
#endif
    return direct_dispatch_machine(m, a, n, want, k_spec);
}

#ifdef USE_MPFR
/* Public wrapper exposed in eigen.h.  Allocates workspace, runs
 * Hessenberg + Francis QR on a copy of the input, returns eigenvalues
 * as parallel (re, im) MPFR arrays.  Used by root_numeric.c as its
 * companion-matrix all-roots backend. */
int eigen_all_eigenvalues_real_mpfr(mpfr_t* A, size_t n, mpfr_prec_t bits,
                                     mpfr_t* eval_re, mpfr_t* eval_im) {
    if (n == 0) return 0;
    if (n == 1) {
        mpfr_set(eval_re[0], A[0], MPFR_RNDN);
        mpfr_set_zero(eval_im[0], 1);
        return 0;
    }

    mpfr_t* Q   = mpfr_array_alloc(n * n, bits);
    mpfr_t* u   = mpfr_array_alloc(n, bits);
    mpfr_t* tmp = mpfr_array_alloc(14, bits);

    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            mpfr_set_si(Q[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);

    if (n >= 3) direct_hessenberg_real_M(A, n, bits, u, Q, tmp);

    for (size_t i = 0; i < n; i++) {
        mpfr_set_zero(eval_re[i], 1);
        mpfr_set_zero(eval_im[i], 1);
    }
    int status = direct_qr_real_general_M(A, n, bits,
                                          eval_re, eval_im, Q, tmp);

    mpfr_array_free(Q,   n * n);
    mpfr_array_free(u,   n);
    mpfr_array_free(tmp, 14);
    return status;
}

/* Public wrapper exposed in eigen.h.  Real Schur decomposition at MPFR
 * precision, for SchurDecomposition[m] on an arbitrary-precision real matrix.
 *
 * Runs the same Hessenberg + Francis QR pipeline as the eigenvalue wrapper
 * above, but keeps the orthogonal back-transformation Q instead of discarding
 * it.  On return:
 *   - A (row-major, n*n, mutated in place) holds the real Schur form T --
 *     block upper-triangular, 1x1 diagonal blocks for real eigenvalues and
 *     2x2 blocks for complex-conjugate pairs, and
 *   - Q (row-major, n*n, caller-allocated at `bits`) holds the Schur vectors,
 * with A_in = Q * T * Q^T (Q orthogonal).  Q is initialised to the identity
 * here, so the caller need not pre-fill it.  Returns 0 on success, non-zero on
 * QR non-convergence (the caller then falls back to the machine kernel). */
int eigen_schur_real_mpfr(mpfr_t* A, size_t n, mpfr_prec_t bits, mpfr_t* Q) {
    if (n == 0) return 0;

    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            mpfr_set_si(Q[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);

    if (n == 1) return 0;  /* A already holds the 1x1 Schur form. */

    mpfr_t* u       = mpfr_array_alloc(n, bits);
    mpfr_t* tmp     = mpfr_array_alloc(14, bits);
    mpfr_t* eval_re = mpfr_array_alloc(n, bits);
    mpfr_t* eval_im = mpfr_array_alloc(n, bits);

    if (n >= 3) direct_hessenberg_real_M(A, n, bits, u, Q, tmp);

    for (size_t i = 0; i < n; i++) {
        mpfr_set_zero(eval_re[i], 1);
        mpfr_set_zero(eval_im[i], 1);
    }
    int status = direct_qr_real_general_M(A, n, bits, eval_re, eval_im, Q, tmp);

    mpfr_array_free(u,       n);
    mpfr_array_free(tmp,     14);
    mpfr_array_free(eval_re, n);
    mpfr_array_free(eval_im, n);
    return status;
}

/* Public wrapper exposed in eigen.h.  Eigenvalues + right eigenvectors of
 * a real matrix at MPFR precision: Hessenberg + Francis QR leaves the real
 * Schur form in A and the Schur vectors in Q, then schur_compute_eigvecs_M
 * back-substitutes the eigenvectors.  Pairs are returned in descending
 * |lambda| order (eigenvector row k <-> eigenvalue k).  Used by the NSolve
 * polynomial-system solver's multiplication-matrix coordinate recovery. */
int eigen_all_eigenvectors_real_mpfr(mpfr_t* A, size_t n, mpfr_prec_t bits,
                                      mpfr_t* eval_re, mpfr_t* eval_im,
                                      mpfr_t* evec_re, mpfr_t* evec_im) {
    if (n == 0) return 0;
    if (n == 1) {
        mpfr_set(eval_re[0], A[0], MPFR_RNDN);
        mpfr_set_zero(eval_im[0], 1);
        mpfr_set_ui(evec_re[0], 1, MPFR_RNDN);
        mpfr_set_zero(evec_im[0], 1);
        return 0;
    }

    mpfr_t* Q   = mpfr_array_alloc(n * n, bits);
    mpfr_t* u   = mpfr_array_alloc(n, bits);
    mpfr_t* tmp = mpfr_array_alloc(14, bits);

    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            mpfr_set_si(Q[i * n + j], (i == j) ? 1 : 0, MPFR_RNDN);

    if (n >= 3) direct_hessenberg_real_M(A, n, bits, u, Q, tmp);

    for (size_t i = 0; i < n; i++) {
        mpfr_set_zero(eval_re[i], 1);
        mpfr_set_zero(eval_im[i], 1);
    }
    int status = direct_qr_real_general_M(A, n, bits, eval_re, eval_im, Q, tmp);
    if (status != 0) {
        mpfr_array_free(Q,   n * n);
        mpfr_array_free(u,   n);
        mpfr_array_free(tmp, 14);
        return status;
    }

    /* A now holds the real Schur form H; Q the Schur vectors. */
    size_t* perm = (size_t*)malloc(sizeof(size_t) * n);
    direct_sort_perm_desc_abs_complex_M(eval_re, eval_im, n, perm);

    schur_compute_eigvecs_M(A, Q, n, bits, eval_re, eval_im, perm,
                            evec_re, evec_im);

    /* schur_compute_eigvecs_M stores eigenvector row k for the sorted slot;
     * reorder the eigenvalues into that same descending-|lambda| order so
     * row k pairs with eval[k]. */
    mpfr_t* sr = mpfr_array_alloc(n, bits);
    mpfr_t* si = mpfr_array_alloc(n, bits);
    for (size_t k = 0; k < n; k++) {
        mpfr_set(sr[k], eval_re[perm[k]], MPFR_RNDN);
        mpfr_set(si[k], eval_im[perm[k]], MPFR_RNDN);
    }
    for (size_t k = 0; k < n; k++) {
        mpfr_set(eval_re[k], sr[k], MPFR_RNDN);
        mpfr_set(eval_im[k], si[k], MPFR_RNDN);
    }
    mpfr_array_free(sr, n);
    mpfr_array_free(si, n);

    free(perm);
    mpfr_array_free(Q,   n * n);
    mpfr_array_free(u,   n);
    mpfr_array_free(tmp, 14);
    return 0;
}
#endif

/* ======================================================================
 * Packed / NDArray fast paths for Eigenvalues / Eigenvectors.
 *
 * Read the float64 buffer straight off the NDArray (no delist to boxed
 * Exprs), run LAPACK dgeev once, and return a PACKED result inheriting the
 * input's presentation when the spectrum is real (na_build_vector /
 * na_build_matrix); a complex spectrum keeps the boxed Complex[...] list the
 * boxed path produces.  Options, the generalized {m, a} form, non-square /
 * complex / boxed-List input, or no LAPACK all fall back to the boxed
 * dispatcher via linalg_delist_and_reeval.
 * ==================================================================== */

MATHILDA_MAYBE_UNUSED static bool ndla_eigen_arg_ok(Expr* res, Expr** arg_out, int* n_out) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return false;
    Expr* arg = res->data.function.args[0];
    if (!is_ndarray(arg) || arg->data.ndarray.rank != 2
        || arg->data.ndarray.dims[0] == 0
        || arg->data.ndarray.dims[0] != arg->data.ndarray.dims[1]
        || (arg->data.ndarray.dtype != NDT_FLOAT64
            && arg->data.ndarray.dtype != NDT_COMPLEX64))
        return false;
    *arg_out = arg;
    *n_out = (int)arg->data.ndarray.dims[0];
    return true;
}

#ifdef USE_LAPACK
/* Complex NDArray Eigenvalues via zgeev: a complex matrix has a (generally)
 * complex spectrum, packed as a complex64 vector in descending |lambda| order.
 * Returns NULL to fall back to the delist path. */
static Expr* ndla_eigenvalues_complex(Expr* arg, int n) {
    int rr, cc; double* A = NULL;   /* interleaved complex, column-major */
    if (!na_load_matrix(arg, /*want_complex=*/true, /*colmajor=*/true, &rr, &cc, &A)) {
        free(A);
        return NULL;
    }
    double* w = (double*)malloc(2 * (size_t)n * sizeof(double));   /* interleaved */
    Expr* out = NULL;
    if (w && mat_lapack_zgeev_values(n, A, n, w) == 0) {
        /* calloc (not malloc): the loop below fills wr/wi from the interleaved
         * w, but GCC -O3 cannot track that through the external direct_sort call
         * and false-warns -Wmaybe-uninitialized; zero-init settles it. */
        double* wr = (double*)calloc((size_t)n, sizeof(double));
        double* wi = (double*)calloc((size_t)n, sizeof(double));
        size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
        double* ev = (double*)malloc(2 * (size_t)n * sizeof(double));
        if (wr && wi && perm && ev) {
            for (int i = 0; i < n; i++) { wr[i] = w[2 * i]; wi[i] = w[2 * i + 1]; }
            direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
            for (int i = 0; i < n; i++) {
                ev[2 * i]     = wr[perm[i]];
                ev[2 * i + 1] = wi[perm[i]];
            }
            out = na_build_vector_as(ev, n, true, na_result_presentation(arg));
        }
        free(wr); free(wi); free(perm); free(ev);
    }
    free(w); free(A);
    return out;
}

#ifdef USE_LAPACK
/* Largest |entry| of `cnt` doubles (cplx: cnt interleaved complex numbers). */
static double ndla_defect_scale(const double* A, size_t cnt, bool cplx) {
    double m = 0.0;
    for (size_t k = 0; k < cnt; k++) {
        double a = cplx ? hypot(A[2 * k], A[2 * k + 1]) : fabs(A[k]);
        if (a > m) m = a;
    }
    return m;
}

/* Row-major n x n matrix of |A_ij| from a column-major (optionally
 * interleaved complex) buffer; taken before the LAPACK call overwrites A.
 * NULL on allocation failure (the defect test then uses a scalar scale). */
static double* ndla_defect_abs(const double* A, int n, bool cplx) {
    double* r = (double*)malloc(sizeof(double) * (size_t)n * (size_t)n);
    if (!r) return NULL;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            size_t k = (size_t)i + (size_t)j * (size_t)n;
            r[(size_t)i * (size_t)n + (size_t)j] = cplx ? hypot(A[2 * k], A[2 * k + 1]) : fabs(A[k]);
        }
    return r;
}

/* Zero the dependent vectors of repeated eigenvalues (eigen_defect.c) in an
 * interleaved complex row-major eigenvector buffer vb (n x n complex); the
 * sorted eigenvalues are (wr[perm[i]], wi[perm[i]]). */
static void ndla_defect_fix_interleaved(size_t n, const double* wr, const double* wi,
                                        const size_t* perm, double* vb,
                                        const double* absA, double scale) {
    double* lr = (double*)malloc(sizeof(double) * n);
    double* li = (double*)malloc(sizeof(double) * n);
    double* vr = (double*)malloc(sizeof(double) * n * n);
    double* vi = (double*)malloc(sizeof(double) * n * n);
    if (lr && li && vr && vi) {
        for (size_t i = 0; i < n; i++) { lr[i] = wr[perm[i]]; li[i] = wi[perm[i]]; }
        for (size_t q = 0; q < n * n; q++) { vr[q] = vb[2 * q]; vi[q] = vb[2 * q + 1]; }
        if (eigen_defect_zero_rows(n, lr, li, vr, vi, absA, scale) > 0)
            for (size_t q = 0; q < n * n; q++) { vb[2 * q] = vr[q]; vb[2 * q + 1] = vi[q]; }
    }
    free(lr); free(li); free(vr); free(vi);
}
#endif

/* Complex NDArray Eigenvectors via zgeev (jobvr='V'): rows are the unit-norm
 * eigenvectors in descending |lambda| order, packed as a complex64 matrix. */
static Expr* ndla_eigenvectors_complex(Expr* arg, int n) {
    int rr, cc; double* A = NULL;
    if (!na_load_matrix(arg, /*want_complex=*/true, /*colmajor=*/true, &rr, &cc, &A)) {
        free(A);
        return NULL;
    }
    double* w  = (double*)malloc(2 * (size_t)n * sizeof(double));
    double* VR = (double*)malloc(2 * (size_t)n * (size_t)n * sizeof(double));
    Expr* out = NULL;
    double a_scale = ndla_defect_scale(A, (size_t)n * (size_t)n, true);
    double* a_abs = ndla_defect_abs(A, n, true);
    if (w && VR && mat_lapack_zgeev(n, A, n, w, VR, n) == 0) {
        /* calloc (not malloc): the loop below fills wr/wi from the interleaved
         * w, but GCC -O3 cannot track that through the external direct_sort call
         * and false-warns -Wmaybe-uninitialized; zero-init settles it. */
        double* wr = (double*)calloc((size_t)n, sizeof(double));
        double* wi = (double*)calloc((size_t)n, sizeof(double));
        size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
        double* vb = (double*)malloc(2 * (size_t)n * (size_t)n * sizeof(double));
        if (wr && wi && perm && vb) {
            for (int i = 0; i < n; i++) { wr[i] = w[2 * i]; wi[i] = w[2 * i + 1]; }
            direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
            /* Row i = column perm[i] of VR (VR column-major interleaved). */
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    size_t src = 2 * ((size_t)j + perm[i] * (size_t)n);
                    size_t dst = 2 * ((size_t)i * (size_t)n + (size_t)j);
                    vb[dst]     = VR[src];
                    vb[dst + 1] = VR[src + 1];
                }
            ndla_defect_fix_interleaved((size_t)n, wr, wi, perm, vb, a_abs, a_scale);
            out = na_build_matrix_as(vb, n, n, true, /*colmajor=*/false,
                                     na_result_presentation(arg));
        }
        free(wr); free(wi); free(perm); free(vb);
    }
    free(w); free(VR); free(A); free(a_abs);
    return out;
}
#endif /* USE_LAPACK */

/* True iff the column-major buffer A (n x n) is numerically symmetric. */
MATHILDA_MAYBE_UNUSED static bool ndla_eigen_symmetric(const double* A, int n) {
    double maxa = 0.0;
    for (int k = 0; k < n * n; k++) { double v = fabs(A[k]); if (v > maxa) maxa = v; }
    double tol = 1e-12 * (maxa > 0.0 ? maxa : 1.0);
    for (int j = 0; j < n; j++)
        for (int i = j + 1; i < n; i++)
            if (fabs(A[i + j*n] - A[j + i*n]) > tol) return false;
    return true;
}

#ifdef USE_LAPACK
/* True iff the interleaved complex column-major buffer A (n x n) is
 * numerically Hermitian (same relative tolerance as ndla_eigen_symmetric). */
static bool ndla_eigen_hermitian(const double* A, int n) {
    double maxa = 0.0;
    size_t nn = (size_t)n * (size_t)n;
    for (size_t k = 0; k < 2 * nn; k++) { double v = fabs(A[k]); if (v > maxa) maxa = v; }
    double tol = 1e-12 * (maxa > 0.0 ? maxa : 1.0);
    for (int j = 0; j < n; j++) {
        if (fabs(A[2 * ((size_t)j + (size_t)j * n) + 1]) > tol) return false;
        for (int i = j + 1; i < n; i++) {
            const double* a = A + 2 * ((size_t)i + (size_t)j * n);
            const double* b = A + 2 * ((size_t)j + (size_t)i * n);
            if (fabs(a[0] - b[0]) > tol || fabs(a[1] + b[1]) > tol) return false;
        }
    }
    return true;
}

/* A complex Hermitian NDArray through zheevd: REAL eigenvalues (as the boxed
 * Hermitian kernel and the reference give them -- zgeev left roundoff
 * imaginary parts) in descending |lambda| order, eigenvectors as the rows of
 * a packed complex matrix.  Returns false (nothing built) when the matrix is
 * not Hermitian or LAPACK fails, so the caller takes the zgeev path. */
static bool ndla_eigen_hermitian_solve(Expr* arg, int n, bool want_vals, bool want_vecs,
                                       Expr** vals, Expr** vecs) {
    int rr, cc; double* A = NULL;
    *vals = NULL; *vecs = NULL;
    if (!na_load_matrix(arg, true, /*colmajor=*/true, &rr, &cc, &A)) { free(A); return false; }
    if (!ndla_eigen_hermitian(A, n)) { free(A); return false; }
    NDPresentation pres = na_result_presentation(arg);
    size_t nn = (size_t)n * (size_t)n;
    double* w = (double*)malloc((size_t)n * sizeof(double));
    size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
    bool ok = false;
    if (w && perm && mat_lapack_zheevd(n, A, n, w, want_vecs ? 1 : 0) == 0) {
        direct_sort_perm_desc_abs(w, n, perm);
        if (want_vals) {
            double* ev = (double*)malloc((size_t)n * sizeof(double));
            if (ev) {
                for (int i = 0; i < n; i++) ev[i] = w[perm[i]];
                *vals = na_build_vector_as(ev, n, false, pres);
            }
            free(ev);
        }
        if (want_vecs) {
            double* vb = (double*)malloc(2 * nn * sizeof(double));
            if (vb) {
                for (int s = 0; s < n; s++)
                    for (int i = 0; i < n; i++) {
                        size_t src = 2 * ((size_t)i + perm[s] * (size_t)n);
                        size_t dst = 2 * ((size_t)s * (size_t)n + (size_t)i);
                        vb[dst] = A[src]; vb[dst + 1] = A[src + 1];
                    }
                *vecs = na_build_matrix_as(vb, n, n, true, /*colmajor=*/false, pres);
            }
            free(vb);
        }
        ok = (!want_vals || *vals) && (!want_vecs || *vecs);
        if (!ok) { expr_free(*vals); expr_free(*vecs); *vals = NULL; *vecs = NULL; }
    }
    free(w); free(perm); free(A);
    return ok;
}
#endif

Expr* ndla_eigenvalues(Expr* res) {
#ifdef USE_LAPACK
    Expr* arg; int n;
    if (ndla_eigen_arg_ok(res, &arg, &n) && mathilda_lapack_probe()) {
        if (arg->data.ndarray.dtype == NDT_COMPLEX64) {
            Expr *hv, *hx;
            if (ndla_eigen_hermitian_solve(arg, n, true, false, &hv, &hx)) return hv;
            Expr* out = ndla_eigenvalues_complex(arg, n);
            if (out) return out;
            return linalg_delist_and_reeval(res);
        }
        int rr, cc; double* A = NULL;
        if (na_load_matrix(arg, false, /*colmajor=*/true, &rr, &cc, &A)) {
            Expr* out = NULL;
            NDPresentation pres = arg->data.ndarray.present_as;
            if (ndla_eigen_symmetric(A, n)) {
                /* Symmetric: dsyev (real spectrum) -- as the boxed path does. */
                double* w = (double*)malloc((size_t)n * sizeof(double));
                size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                if (w && perm && mat_lapack_dsyev_auto(n, A, w, 0) == 0) {
                    direct_sort_perm_desc_abs(w, n, perm);
                    double* ev = (double*)malloc((size_t)n * sizeof(double));
                    for (int i = 0; i < n; i++) ev[i] = w[perm[i]];
                    out = na_build_vector(ev, n, false);
                    if (out && is_ndarray(out)) out->data.ndarray.present_as = pres;
                    free(ev);
                }
                free(w); free(perm);
            } else {
                double* wr = (double*)malloc((size_t)n * sizeof(double));
                double* wi = (double*)malloc((size_t)n * sizeof(double));
                size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                if (wr && wi && perm && mat_lapack_dgeev_values(n, A, n, wr, wi) == 0) {
                    direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
                    bool allreal = true;
                    for (int i = 0; i < n; i++) if (wi[perm[i]] != 0.0) { allreal = false; break; }
                    if (allreal) {
                        double* ev = (double*)malloc((size_t)n * sizeof(double));
                        for (int i = 0; i < n; i++) ev[i] = wr[perm[i]];
                        out = na_build_vector(ev, n, false);
                        if (out && is_ndarray(out)) out->data.ndarray.present_as = pres;
                        free(ev);
                    } else {
                        out = direct_build_complex_eigenvalue_list(wr, wi, n, perm);
                    }
                }
                free(wr); free(wi); free(perm);
            }
            free(A);
            if (out) return out;
        } else {
            free(A);
        }
    }
#endif
    return linalg_delist_and_reeval(res);
}

Expr* ndla_eigenvectors(Expr* res) {
#ifdef USE_LAPACK
    Expr* arg; int n;
    if (ndla_eigen_arg_ok(res, &arg, &n) && mathilda_lapack_probe()) {
        if (arg->data.ndarray.dtype == NDT_COMPLEX64) {
            Expr *hv, *hx;
            if (ndla_eigen_hermitian_solve(arg, n, false, true, &hv, &hx)) return hx;
            Expr* out = ndla_eigenvectors_complex(arg, n);
            if (out) return out;
            return linalg_delist_and_reeval(res);
        }
        int rr, cc; double* A = NULL;
        if (na_load_matrix(arg, false, /*colmajor=*/true, &rr, &cc, &A)) {
            Expr* out = NULL;
            NDPresentation pres = arg->data.ndarray.present_as;
            if (ndla_eigen_symmetric(A, n)) {
                /* Symmetric: dsyev writes orthonormal eigenvectors into A's
                 * columns (ascending eigenvalues); emit rows in desc-|lambda|. */
                double* w = (double*)malloc((size_t)n * sizeof(double));
                size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                double* vb = (double*)malloc((size_t)n * (size_t)n * sizeof(double));
                if (w && perm && vb && mat_lapack_dsyev_auto(n, A, w, 1) == 0) {
                    direct_sort_perm_desc_abs(w, n, perm);
                    for (int s = 0; s < n; s++)
                        for (int i = 0; i < n; i++)
                            vb[(size_t)s*n + i] = A[i + (size_t)perm[s]*n];
                    out = na_build_matrix(vb, n, n, false, /*colmajor=*/false);
                    if (out && is_ndarray(out)) out->data.ndarray.present_as = pres;
                }
                free(w); free(perm); free(vb);
            } else {
                double* wr = (double*)malloc((size_t)n * sizeof(double));
                double* wi = (double*)malloc((size_t)n * sizeof(double));
                double* VR = (double*)malloc((size_t)n * (size_t)n * sizeof(double));
                size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                double a_scale = ndla_defect_scale(A, (size_t)n * (size_t)n, false);
                double* a_abs = ndla_defect_abs(A, n, false);
                if (wr && wi && VR && perm && mat_lapack_dgeev(n, A, n, wr, wi, VR, n) == 0) {
                    direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
                    double* Vr = (double*)malloc((size_t)n * (size_t)n * sizeof(double));
                    double* Vi = (double*)malloc((size_t)n * (size_t)n * sizeof(double));
                    bool allreal = true;
                    if (Vr && Vi) {
                        for (int s = 0; s < n; s++) {
                            size_t jj = perm[s];
                            double norm2 = 0.0;
                            for (int i = 0; i < n; i++) {
                                double re, im;
                                if (wi[jj] == 0.0)     { re = VR[i + jj*n];       im = 0.0; }
                                else if (wi[jj] > 0.0) { re = VR[i + jj*n];       im = VR[i + (jj+1)*n]; }
                                else                   { re = VR[i + (jj-1)*n];   im = -VR[i + jj*n]; }
                                Vr[s*n + i] = re; Vi[s*n + i] = im;
                                norm2 += re*re + im*im;
                                if (im != 0.0) allreal = false;
                            }
                            double inv = (norm2 > 0.0) ? 1.0/sqrt(norm2) : 1.0;
                            for (int i = 0; i < n; i++) { Vr[s*n+i] *= inv; Vi[s*n+i] *= inv; }
                        }
                        {   /* defective: zero the dependent vectors (eigen_defect.c) */
                            double* lr = (double*)malloc((size_t)n * sizeof(double));
                            double* li = (double*)malloc((size_t)n * sizeof(double));
                            if (lr && li) {
                                for (int s = 0; s < n; s++) { lr[s] = wr[perm[s]]; li[s] = wi[perm[s]]; }
                                if (eigen_defect_zero_rows((size_t)n, lr, li, Vr, Vi, a_abs, a_scale) > 0) {
                                    allreal = true;
                                    for (size_t q = 0; q < (size_t)n * (size_t)n; q++)
                                        if (Vi[q] != 0.0) { allreal = false; break; }
                                }
                            }
                            free(lr); free(li);
                        }
                        if (allreal) {
                            out = na_build_matrix(Vr, n, n, false, /*colmajor=*/false);
                            if (out && is_ndarray(out)) out->data.ndarray.present_as = pres;
                        } else {
                            out = direct_build_complex_eigenvector_list(Vr, Vi, n);
                        }
                    }
                    free(Vr); free(Vi);
                }
                free(wr); free(wi); free(VR); free(perm); free(a_abs);
            }
            free(A);
            if (out) return out;
        } else {
            free(A);
        }
    }
#endif
    return linalg_delist_and_reeval(res);
}

/* Eigensystem[nd] on a machine NDArray: ONE LAPACK call (dsyev / dgeev /
 * zgeev with vectors) gives both parts, sorted with the one permutation and
 * built with the same helpers as ndla_eigenvalues / ndla_eigenvectors, so the
 * pairing and the order match them.  Anything else (options, k, a pencil, no
 * LAPACK) delists to the boxed Eigensystem. */
Expr* ndla_eigensystem(Expr* res) {
#ifdef USE_LAPACK
    Expr* arg; int n;
    if (ndla_eigen_arg_ok(res, &arg, &n) && mathilda_lapack_probe()) {
        NDPresentation pres = arg->data.ndarray.present_as;
        bool cplx = arg->data.ndarray.dtype == NDT_COMPLEX64;
        int rr, cc; double* A = NULL;
        Expr *vals = NULL, *vecs = NULL;
        if (cplx && ndla_eigen_hermitian_solve(arg, n, true, true, &vals, &vecs))
            return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ vals, vecs }, 2);
        if (na_load_matrix(arg, cplx, /*colmajor=*/true, &rr, &cc, &A)) {
            size_t nn = (size_t)n * (size_t)n;
            if (cplx) {
                double* w  = (double*)malloc(2 * (size_t)n * sizeof(double));
                double* VR = (double*)malloc(2 * nn * sizeof(double));
                double a_scale = ndla_defect_scale(A, nn, true);
                double* a_abs = ndla_defect_abs(A, n, true);
                if (w && VR && mat_lapack_zgeev(n, A, n, w, VR, n) == 0) {
                    double* wr = (double*)calloc((size_t)n, sizeof(double));
                    double* wi = (double*)calloc((size_t)n, sizeof(double));
                    size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                    double* ev = (double*)malloc(2 * (size_t)n * sizeof(double));
                    double* vb = (double*)malloc(2 * nn * sizeof(double));
                    for (int i = 0; i < n; i++) { wr[i] = w[2 * i]; wi[i] = w[2 * i + 1]; }
                    direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
                    for (int i = 0; i < n; i++) {
                        ev[2 * i] = wr[perm[i]]; ev[2 * i + 1] = wi[perm[i]];
                        for (int j = 0; j < n; j++) {
                            size_t src = 2 * ((size_t)j + perm[i] * (size_t)n);
                            size_t dst = 2 * ((size_t)i * (size_t)n + (size_t)j);
                            vb[dst] = VR[src]; vb[dst + 1] = VR[src + 1];
                        }
                    }
                    ndla_defect_fix_interleaved((size_t)n, wr, wi, perm, vb, a_abs, a_scale);
                    vals = na_build_vector_as(ev, n, true, pres);
                    vecs = na_build_matrix_as(vb, n, n, true, false, pres);
                    free(wr); free(wi); free(perm); free(ev); free(vb);
                }
                free(w); free(VR); free(a_abs);
            } else if (ndla_eigen_symmetric(A, n)) {
                double* w = (double*)malloc((size_t)n * sizeof(double));
                size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                if (w && perm && mat_lapack_dsyev_auto(n, A, w, 1) == 0) {
                    direct_sort_perm_desc_abs(w, n, perm);
                    double* ev = (double*)malloc((size_t)n * sizeof(double));
                    double* vb = (double*)malloc(nn * sizeof(double));
                    for (int s = 0; s < n; s++) {
                        ev[s] = w[perm[s]];
                        for (int i = 0; i < n; i++) vb[(size_t)s * n + i] = A[i + (size_t)perm[s] * n];
                    }
                    vals = na_build_vector_as(ev, n, false, pres);
                    vecs = na_build_matrix_as(vb, n, n, false, false, pres);
                    free(ev); free(vb);
                }
                free(w); free(perm);
            } else {
                double* wr = (double*)malloc((size_t)n * sizeof(double));
                double* wi = (double*)malloc((size_t)n * sizeof(double));
                double* VR = (double*)malloc(nn * sizeof(double));
                size_t* perm = (size_t*)malloc((size_t)n * sizeof(size_t));
                double a_scale = ndla_defect_scale(A, (size_t)n * (size_t)n, false);
                double* a_abs = ndla_defect_abs(A, n, false);
                if (wr && wi && VR && perm && mat_lapack_dgeev(n, A, n, wr, wi, VR, n) == 0) {
                    direct_sort_perm_desc_abs_complex(wr, wi, n, perm);
                    double* Vr = (double*)malloc(nn * sizeof(double));
                    double* Vi = (double*)malloc(nn * sizeof(double));
                    bool allreal = true;
                    for (int s = 0; s < n; s++) {
                        size_t jj = perm[s];
                        double norm2 = 0.0;
                        for (int i = 0; i < n; i++) {
                            double re, im;
                            if (wi[jj] == 0.0)     { re = VR[i + jj*n];     im = 0.0; }
                            else if (wi[jj] > 0.0) { re = VR[i + jj*n];     im = VR[i + (jj+1)*n]; }
                            else                   { re = VR[i + (jj-1)*n]; im = -VR[i + jj*n]; }
                            Vr[s*n + i] = re; Vi[s*n + i] = im;
                            norm2 += re*re + im*im;
                            if (im != 0.0) allreal = false;
                        }
                        double inv = (norm2 > 0.0) ? 1.0/sqrt(norm2) : 1.0;
                        for (int i = 0; i < n; i++) { Vr[s*n+i] *= inv; Vi[s*n+i] *= inv; }
                    }
                    bool vals_real = true;
                    for (int i = 0; i < n; i++) if (wi[perm[i]] != 0.0) { vals_real = false; break; }
                    if (vals_real) {
                        double* ev = (double*)malloc((size_t)n * sizeof(double));
                        for (int i = 0; i < n; i++) ev[i] = wr[perm[i]];
                        vals = na_build_vector_as(ev, n, false, pres);
                        free(ev);
                    } else {
                        vals = direct_build_complex_eigenvalue_list(wr, wi, n, perm);
                    }
                    {
                        double* lr = (double*)malloc((size_t)n * sizeof(double));
                        double* li = (double*)malloc((size_t)n * sizeof(double));
                        if (lr && li) {
                            for (int s2 = 0; s2 < n; s2++) { lr[s2] = wr[perm[s2]]; li[s2] = wi[perm[s2]]; }
                            if (eigen_defect_zero_rows((size_t)n, lr, li, Vr, Vi, a_abs, a_scale) > 0) {
                                allreal = true;
                                for (size_t q = 0; q < nn; q++)
                                    if (Vi[q] != 0.0) { allreal = false; break; }
                            }
                        }
                        free(lr); free(li);
                    }
                    if (allreal) vecs = na_build_matrix_as(Vr, n, n, false, false, pres);
                    else         vecs = direct_build_complex_eigenvector_list(Vr, Vi, n);
                    free(Vr); free(Vi);
                }
                free(wr); free(wi); free(VR); free(perm); free(a_abs);
            }
        }
        free(A);
        if (vals && vecs)
            return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ vals, vecs }, 2);
        if (vals) expr_free(vals);
        if (vecs) expr_free(vecs);
    }
#endif
    return linalg_delist_and_reeval(res);
}
