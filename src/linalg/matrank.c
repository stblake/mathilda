/* matrank.c
 *
 * MatrixRank[m]                       -- rank of m (exact path through
 *                                       RowReduce when m has no Real /
 *                                       MPFR / Complex-of-Real entries).
 * MatrixRank[m, Method  -> "<name>"]  -- explicit RREF method dispatch
 *                                       (exact path only).
 * MatrixRank[m, Tolerance -> t]       -- treat |entry| <= t as zero
 *                                       during pivot selection.
 * MatrixRank[m, Method->..., Tolerance->...]
 *                                     -- both options simultaneously.
 *
 * Algorithm dispatch:
 *
 *   - Numerical path (matrix has any Real / MPFR leaf, or every leaf
 *     converts to a complex double, OR the user supplies Tolerance):
 *     run a partial-pivot Gaussian forward-elimination over
 *     `double _Complex` (here modelled as a {re, im} struct so we stay
 *     portable to compilers without _Complex).  A column is skipped
 *     when its largest sub-pivot |entry| is <= tolerance; the rank is
 *     the number of accepted pivots.
 *
 *   - Exact path (every leaf is exact AND no Tolerance supplied):
 *     route through `RowReduce[m, Method->...]` and count the number
 *     of RREF rows whose entries are not all structurally zero.  This
 *     gives the rank with no precision concerns.
 *
 * Default tolerance (when Tolerance -> Automatic, the default):
 *   - If every inexact leaf is MPFR (precision p bits > 53): partial-
 *     pivot elimination at p bits (rref_numeric_rank), a pivot counting
 *     as zero at 64 max(rows, cols) 2^(1-p) max(|entries|).
 *   - If the matrix contains a machine Real leaf:
 *       tol = max(rows, cols) * DBL_EPSILON * max(|entries|)
 *     (the standard "rank-by-SVD" surrogate; we substitute max(|entries|)
 *     for the largest singular value, which is exact in the row /
 *     column-scaled cases and at most a small constant factor off in
 *     general).
 *   - Otherwise tol = 0, so the numerical path agrees with the exact
 *     path on integer / rational matrices.
 *
 * Memory ownership: standard builtin contract.  This file does NOT
 * free `res` on success or failure -- the evaluator owns it (see
 * MEMORY.md / SPEC.md §4.1).
 */

#include "matrank.h"
#include "pack.h"
#include "linalg.h"
#include "ndlinalg.h"
#include "linsolve.h"
#include "rref_numeric.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "print.h"
#include "poly.h"
#include "sym_names.h"
#include "flint_mat_bridge.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "linalg_mod.h"  /* Modulus -> p */
#include "numeric.h"
#include "lapack.h"     /* gesdd: singular values for the machine rank */

#include <float.h>
#include <gmp.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* ------------------------------------------------------------------ *
 *  Lightweight complex-double type and arithmetic.                    *
 * ------------------------------------------------------------------ */
typedef struct { double re, im; } cplx_t;

static cplx_t c_make(double re, double im) { cplx_t z = { re, im }; return z; }
static cplx_t c_sub(cplx_t a, cplx_t b)    { return c_make(a.re - b.re, a.im - b.im); }
static cplx_t c_mul(cplx_t a, cplx_t b)    {
    return c_make(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
/* Smith's scaled division.  The textbook a conj(b) / |b|^2 squares |b|, which
 * overflows above ~1e154 and underflows below ~1e-162: every elimination
 * factor became inf/NaN and MatrixRank of 1e160 {{1,2},{3,4}} or of
 * diag(1e-170, 1e-170) was 1 (audit MatrixRank#1).  A real divisor (the
 * common case) is a plain division. */
static cplx_t c_div(cplx_t a, cplx_t b) {
    if (b.im == 0.0) return c_make(a.re / b.re, a.im / b.re);
    if (fabs(b.re) >= fabs(b.im)) {
        double r = b.im / b.re, d = b.re + b.im * r;
        return c_make((a.re + a.im * r) / d, (a.im - a.re * r) / d);
    }
    double r = b.re / b.im, d = b.re * r + b.im;
    return c_make((a.re * r + a.im) / d, (a.im * r - a.re) / d);
}
static double c_abs(cplx_t a) { return hypot(a.re, a.im); }

/* ------------------------------------------------------------------ *
 *  Option parsing.  We accept any mixture of                          *
 *      Method    -> "<name>" | Automatic                              *
 *      Tolerance -> Automatic | <non-negative number>                 *
 *  in any order, but at most one of each.  Unrecognised options leave *
 *  the call unevaluated (return false here).                          *
 * ------------------------------------------------------------------ */
typedef struct {
    MatsolMethod method;
    bool         tol_is_automatic;
    double       tolerance;
    int64_t      modp;      /* Modulus -> p (0: the ordinary field)      */
    Expr*        zt;        /* ZeroTest -> f, borrowed (NULL: none)      */
} MatrankOpts;

static bool parse_tolerance_value(Expr* rhs, bool* is_auto_out, double* tol_out) {
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) {
        *is_auto_out = true;
        *tol_out = 0.0;
        return true;
    }
    if (rhs->type == EXPR_INTEGER) {
        if (rhs->data.integer < 0) return false;
        *is_auto_out = false;
        *tol_out = (double)rhs->data.integer;
        return true;
    }
    if (rhs->type == EXPR_REAL) {
        if (rhs->data.real < 0.0) return false;
        *is_auto_out = false;
        *tol_out = rhs->data.real;
        return true;
    }
    if (rhs->type == EXPR_FUNCTION
        && rhs->data.function.head->type == EXPR_SYMBOL
        && rhs->data.function.head->data.symbol.name == SYM_Rational
        && rhs->data.function.arg_count == 2) {
        Expr* n = rhs->data.function.args[0];
        Expr* d = rhs->data.function.args[1];
        if (n->type != EXPR_INTEGER || d->type != EXPR_INTEGER) return false;
        if (n->data.integer < 0 || d->data.integer <= 0) return false;
        *is_auto_out = false;
        *tol_out = (double)n->data.integer / (double)d->data.integer;
        return true;
    }
    /* Power[10, k] / Power[2, k] for small k -- common in the spec
     * examples (Tolerance -> 10^-8).  Fall back to evaluating N[rhs]
     * to a real. */
    Expr* n = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_N),
        (Expr*[]){ expr_copy(rhs) }, 1));
    bool ok = false;
    double v = 0.0;
    if (n->type == EXPR_REAL)            { v = n->data.real;                ok = (v >= 0.0); }
    else if (n->type == EXPR_INTEGER)    { v = (double)n->data.integer;     ok = (v >= 0.0); }
    else if (n->type == EXPR_BIGINT)     { v = mpz_get_d(n->data.bigint);   ok = (v >= 0.0); }
#ifdef USE_MPFR
    else if (n->type == EXPR_MPFR)       { v = mpfr_get_d(n->data.mpfr, MPFR_RNDN); ok = (v >= 0.0); }
#endif
    expr_free(n);
    if (!ok) return false;
    *is_auto_out = false;
    *tol_out = v;
    return true;
}

static bool parse_options(Expr* res, MatrankOpts* opts) {
    opts->method            = MATSOL_AUTOMATIC;
    opts->tol_is_automatic  = true;
    opts->tolerance         = 0.0;
    opts->modp              = 0;
    opts->zt                = NULL;

    size_t argc = res->data.function.arg_count;
    for (size_t i = 1; i < argc; i++) {
        Expr* opt = res->data.function.args[i];
        /* Modulus -> p and ZeroTest -> f, parsed as RowReduce parses them */
        Expr* zf = matsol_parse_zerotest_option(opt);
        if (zf) { opts->zt = zf; continue; }
        int mr = linalg_mod_parse_option(opt, &opts->modp);
        if (mr < 0) return false;
        if (mr > 0) continue;
        if (opt->type != EXPR_FUNCTION
            || opt->data.function.head->type != EXPR_SYMBOL
            || opt->data.function.arg_count != 2) return false;
        const char* hd = opt->data.function.head->data.symbol.name;
        if (hd != SYM_Rule && hd != SYM_RuleDelayed) return false;
        Expr* lhs = opt->data.function.args[0];
        Expr* rhs = opt->data.function.args[1];
        if (lhs->type != EXPR_SYMBOL) return false;

        if (lhs->data.symbol.name == SYM_Method) {
            MatsolMethod m = matsol_parse_method_option(opt);
            if (m == MATSOL_INVALID) return false;
            opts->method = m;
        } else if (lhs->data.symbol.name == SYM_Tolerance) {
            bool is_auto;
            double tol;
            if (!parse_tolerance_value(rhs, &is_auto, &tol)) return false;
            opts->tol_is_automatic = is_auto;
            opts->tolerance        = tol;
        } else {
            return false;
        }
    }
    return true;
}

/* ------------------------------------------------------------------ *
 *  Inexact-leaf detection and entry-to-cplx conversion.               *
 * ------------------------------------------------------------------ */
static bool has_inexact_leaf(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    if (has_inexact_leaf(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_inexact_leaf(e->data.function.args[i])) return true;
    }
    return false;
}

/* Convert an Expr leaf to a cplx_t.  Returns false on any symbolic
 * (non-numeric) input.  Accepts:
 *   - EXPR_INTEGER, EXPR_BIGINT, EXPR_REAL, EXPR_MPFR
 *   - Rational[p, q] with integer or bigint p, q
 *   - Complex[re, im] where re, im recursively convert
 *   - the symbol I -> (0, 1)
 *   - Times[a, b, ...] / Plus[a, b, ...] of the above (evaluated to a
 *     concrete number by Mathilda before MatrixRank is called)
 */
static bool entry_to_cplx(Expr* e, cplx_t* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = c_make((double)e->data.integer, 0); return true; }
    if (e->type == EXPR_REAL)    { *out = c_make(e->data.real, 0);            return true; }
    if (e->type == EXPR_BIGINT)  { *out = c_make(numeric_mpz_to_double(e->data.bigint), 0); return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *out = c_make(mpfr_get_d(e->data.mpfr, MPFR_RNDN), 0); return true; }
#endif
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_I) {
        *out = c_make(0.0, 1.0);
        return true;
    }
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL) {
        const char* hd = e->data.function.head->data.symbol.name;
        if (hd == SYM_Rational && e->data.function.arg_count == 2) {
            cplx_t p, q;
            if (!entry_to_cplx(e->data.function.args[0], &p)) return false;
            if (!entry_to_cplx(e->data.function.args[1], &q)) return false;
            if (q.im != 0.0 || q.re == 0.0) return false;
            *out = c_make(p.re / q.re, p.im / q.re);
            return true;
        }
        if (hd == SYM_Complex && e->data.function.arg_count == 2) {
            cplx_t a, b;
            if (!entry_to_cplx(e->data.function.args[0], &a)) return false;
            if (!entry_to_cplx(e->data.function.args[1], &b)) return false;
            /* Complex[a, b] = a + b * I.  In a well-formed Complex
             * literal a and b are both real, but be defensive. */
            *out = c_make(a.re - b.im, a.im + b.re);
            return true;
        }
    }
    /* Fall back to N[expr] for symbolic-but-evaluates-to-number cases
     * such as Pi, E, Sqrt[2], etc.  N returns a Real or Complex literal
     * which we then re-feed through this function. */
    Expr* n = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_N),
        (Expr*[]){ expr_copy(e) }, 1));
    bool ok = false;
    /* Prevent infinite recursion: only recurse when N produced
     * something simpler than `e`. */
    if (n->type == EXPR_REAL
        || n->type == EXPR_INTEGER
        || n->type == EXPR_BIGINT
#ifdef USE_MPFR
        || n->type == EXPR_MPFR
#endif
        || (n->type == EXPR_FUNCTION
            && n->data.function.head->type == EXPR_SYMBOL
            && n->data.function.head->data.symbol.name == SYM_Complex)) {
        ok = entry_to_cplx(n, out);
    }
    expr_free(n);
    return ok;
}

/* Try to convert every entry of a flattened matrix to cplx_t.  On
 * success returns a freshly-malloced array of length rows*cols (caller
 * frees).  On any non-numeric entry returns NULL. */
static cplx_t* matrix_to_cplx(Expr** flat, int rows, int cols) {
    cplx_t* M = malloc(sizeof(cplx_t) * (size_t)rows * (size_t)cols);
    if (!M) return NULL;
    for (int i = 0; i < rows * cols; i++) {
        if (!entry_to_cplx(flat[i], &M[i])) {
            free(M);
            return NULL;
        }
    }
    return M;
}

/* Collect (borrowed, deduplicated by interned name) the free symbols in
 * argument positions of `e`: symbols that are not numeric constants (Pi, E,
 * Degree, I, ... are NumericQ). */
static void collect_free_symbols(Expr* e, const char*** syms, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < *n; i++) if ((*syms)[i] == e->data.symbol.name) return;
        Expr* q = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
                                                  (Expr*[]){ expr_copy(e) }, 1));
        bool numeric = q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
        expr_free(q);
        if (numeric) return;
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 8;
            *syms = realloc((void*)*syms, sizeof(const char*) * *cap);
        }
        (*syms)[(*n)++] = e->data.symbol.name;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_free_symbols(e->data.function.args[i], syms, n, cap);
}

/* The GENERIC numerical rank of an inexact matrix with free symbols: replace
 * each symbol by a fixed, irrational-looking complex value and convert. A
 * proper subvariety of parameter values drops the rank, and these values miss
 * it with probability 1 -- the exact path (RowReduce over a mix of machine
 * reals, symbols and big integers) instead swelled for tens of seconds on a
 * 5 x 5. NULL when an entry still does not convert. */
static cplx_t* matrix_to_cplx_generic(Expr** flat, int rows, int cols) {
    const char** syms = NULL;
    size_t ns = 0, cap = 0;
    for (int i = 0; i < rows * cols; i++) collect_free_symbols(flat[i], &syms, &ns, &cap);
    if (ns == 0) { free((void*)syms); return NULL; }
    Expr** rules = malloc(sizeof(Expr*) * ns);
    for (size_t k = 0; k < ns; k++) {
        double re = 0.6180339887498949 + 0.7071067811865476 * (double)k;
        double im = 0.3183098861837907 + 0.5772156649015329 * (double)k;
        Expr* val = expr_new_function(expr_new_symbol(SYM_Complex),
                                      (Expr*[]){ expr_new_real(re), expr_new_real(im) }, 2);
        rules[k] = expr_new_function(expr_new_symbol(SYM_Rule),
                                     (Expr*[]){ expr_new_symbol(syms[k]), val }, 2);
    }
    Expr* rule_list = expr_new_function(expr_new_symbol(SYM_List), rules, ns);
    free(rules);
    free((void*)syms);
    cplx_t* M = malloc(sizeof(cplx_t) * (size_t)rows * (size_t)cols);
    bool ok = M != NULL;
    for (int i = 0; ok && i < rows * cols; i++) {
        Expr* sub = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                (Expr*[]){ expr_copy(flat[i]), expr_copy(rule_list) }, 2) }, 1));
        ok = entry_to_cplx(sub, &M[i]);
        expr_free(sub);
    }
    expr_free(rule_list);
    if (!ok) { free(M); return NULL; }
    /* Equilibrate rows, then columns, to unit max-modulus: a generic rank is
     * scale-invariant, and a 25-digit exact entry beside machine-sized ones
     * must not swamp them under the caller's max-scaled tolerance. */
    for (int i = 0; i < rows; i++) {
        double mx = 0.0;
        for (int j = 0; j < cols; j++) { double v = c_abs(M[i * cols + j]); if (v > mx) mx = v; }
        if (mx > 0.0) for (int j = 0; j < cols; j++) { M[i * cols + j].re /= mx; M[i * cols + j].im /= mx; }
    }
    for (int j = 0; j < cols; j++) {
        double mx = 0.0;
        for (int i = 0; i < rows; i++) { double v = c_abs(M[i * cols + j]); if (v > mx) mx = v; }
        if (mx > 0.0) for (int i = 0; i < rows; i++) { M[i * cols + j].re /= mx; M[i * cols + j].im /= mx; }
    }
    return M;
}

/* ------------------------------------------------------------------ *
 *  Numerical rank via partial-pivot Gaussian forward elimination.     *
 * ------------------------------------------------------------------ */
static int gauss_rank_cplx(cplx_t* M, int rows, int cols, double tol) {
    int r = 0;
    for (int c = 0; c < cols && r < rows; c++) {
        int pivot_row = -1;
        double max_abs = tol;
        for (int i = r; i < rows; i++) {
            double v = c_abs(M[i * cols + c]);
            if (v > max_abs) {
                max_abs = v;
                pivot_row = i;
            }
        }
        if (pivot_row < 0) continue;

        if (pivot_row != r) {
            for (int j = c; j < cols; j++) {
                cplx_t tmp = M[r * cols + j];
                M[r * cols + j]         = M[pivot_row * cols + j];
                M[pivot_row * cols + j] = tmp;
            }
        }
        cplx_t pivot = M[r * cols + c];
        for (int i = r + 1; i < rows; i++) {
            cplx_t factor = c_div(M[i * cols + c], pivot);
            M[i * cols + c] = c_make(0.0, 0.0);
            for (int j = c + 1; j < cols; j++) {
                M[i * cols + j] = c_sub(M[i * cols + j],
                                        c_mul(factor, M[r * cols + j]));
            }
        }
        r++;
    }
    return r;
}

/* ------------------------------------------------------------------ *
 *  Machine rank: singular values above the tolerance (issue #247).     *
 * ------------------------------------------------------------------ *
 *
 * The rank of a machine matrix is the number of its singular values s_i
 * with s_i > 0 and s_i >= tol * s_1 -- the values SingularValueList keeps,
 * so the two agree on every matrix.  tol is MATRANK_MACHINE_TOL (100 eps)
 * by default, else the Tolerance option, relative to s_1 as in the
 * reference.  A bare pivot count from Gaussian elimination is not that
 * number: rounding leaves pivots of a few eps where the matrix has a zero
 * singular value, and MatrixRank[{{1., 1.}, {1., 1. + 1.*^-15}}] was 2.
 *
 * An SVD costs several times an elimination, so an elimination still runs
 * first, and its answer is taken when it comes with a PROOF that it is the
 * singular-value count (matrank_kernel.h: complete pivoting, a bound on the
 * Schur complement from above, on the pivot block from below).  That
 * settles full-rank matrices and well-separated rank-deficient ones; the
 * singular values (LAPACK gesdd, values only) are computed only for the
 * rest.  Real matrices are eliminated in real arithmetic, which is what
 * keeps the proof no slower than the complex elimination it replaces.
 * Without LAPACK, or with a non-finite entry, the elimination's pivot count
 * with the absolute tolerance `fb_tol` is the answer, as before.
 */

/* gamma_n = n eps / (1 - n eps), the rounding constant of an n-step
 * elimination or triangular solve. */
static double mr_gamma(int n) {
    double t = (double)n * DBL_EPSILON;
    return t < 0.5 ? t / (1.0 - t) : INFINITY;
}

/* Count of s[0..k) (descending) with s_i > 0 and s_i >= tol * s_0. */
static int mr_count_sv(const double* S, int k, double tol_rel) {
    if (k == 0 || !(S[0] > 0.0)) return 0;
    double thr = tol_rel * S[0];
    int n = 0;
    while (n < k && S[n] > 0.0 && S[n] >= thr) n++;
    return n;
}

static double c_abs2(cplx_t a) { return a.re * a.re + a.im * a.im; }

/* the real instance: mr_certified_rank_d */
#define MK_T double
#define MK_SFX d
#define MK_ABS(x) fabs(x)
#define MK_ABS2(x) ((x) * (x))
#define MK_DIV(a, b) ((a) / (b))
#define MK_MUL(a, b) ((a) * (b))
#define MK_SUB(a, b) ((a) - (b))
#define MK_NEG(x) (-(x))
#define MK_ONE 1.0
#define MK_ISZERO(x) ((x) == 0.0)
#include "matrank_kernel.h"
#undef MK_T
#undef MK_SFX
#undef MK_ABS
#undef MK_ABS2
#undef MK_DIV
#undef MK_MUL
#undef MK_SUB
#undef MK_NEG
#undef MK_ONE
#undef MK_ISZERO

/* the complex instance: mr_certified_rank_c */
#define MK_T cplx_t
#define MK_SFX c
#define MK_ABS(x) c_abs(x)
#define MK_ABS2(x) c_abs2(x)
#define MK_DIV(a, b) c_div((a), (b))
#define MK_MUL(a, b) c_mul((a), (b))
#define MK_SUB(a, b) c_sub((a), (b))
#define MK_NEG(x) c_make(-(x).re, -(x).im)
#define MK_ONE c_make(1.0, 0.0)
#define MK_ISZERO(x) ((x).re == 0.0 && (x).im == 0.0)
#include "matrank_kernel.h"
#undef MK_T
#undef MK_SFX
#undef MK_ABS
#undef MK_ABS2
#undef MK_DIV
#undef MK_MUL
#undef MK_SUB
#undef MK_NEG
#undef MK_ONE
#undef MK_ISZERO

/* From MR_BLAS_MIN rows and columns up, the full-rank proof runs on LAPACK's
 * blocked LU and triangular solves (BLAS-3) instead of the scalar loops of
 * matrank_kernel.h: the same bounds, a fraction of the time. */
#define MR_BLAS_MIN 128

/* ||T^-1||_2 bound for the n x n upper triangle held column-major in T
 * (ld n), from X = T \ I by trtrs (cplx: interleaved).  INFINITY when it
 * does not apply.  T is borrowed; X: n*n (x2 for cplx) scratch. */
static double mr_blas_inv_bound(const double* T, int n, bool cplx, double* X) {
    size_t nn = (size_t)n * (size_t)n, w = cplx ? 2 : 1;
    memset(X, 0, sizeof(double) * nn * w);
    for (int i = 0; i < n; i++) X[((size_t)i * n + i) * w] = 1.0;
    int info = cplx ? mat_lapack_ztrtrs(n, n, T, n, X, n)
                    : mat_lapack_dtrtrs(n, n, T, n, X, n);
    if (info != 0) return INFINITY;
    double fx = 0.0, ft = 0.0;
    for (size_t q = 0; q < nn * w; q++) { fx += X[q] * X[q]; ft += T[q] * T[q]; }
    if (!isfinite(fx)) return INFINITY;
    /* a blocked solve's rounding: twice the unblocked gamma, to be safe */
    double nx = sqrt(fx), corr = mr_gamma(2 * n) * sqrt(ft) * nx;
    return corr < 0.5 ? nx / (1.0 - corr) : INFINITY;
}

/* The full-rank proof of matrank_kernel.h on the column-major r x c matrix
 * F (interleaved when cplx; consumed): min(r, c) when proved, -1 when not,
 * -4 when LAPACK is unavailable, -3 on allocation failure. */
static int mr_blas_certify(double* F, int r, int c, bool cplx, double frob,
                           double mx, double tol) {
    int ns = r < c ? r : c;
    size_t w = cplx ? 2 : 1;
    int* ipiv = malloc(sizeof(int) * (size_t)ns);
    if (!ipiv) return -3;
    int info = cplx ? mat_lapack_zgetrf(r, c, F, r, ipiv) : mat_lapack_dgetrf(r, c, F, r, ipiv);
    free(ipiv);
    if (info < 0) return -4;
    if (info > 0) return -1;                      /* an exactly zero pivot */
    double s1_lo = frob / sqrt((double)ns);
    if (mx > s1_lo) s1_lo = mx;
    (void)s1_lo;
    double s1_hi = frob * (1.0 + 4.0 * (double)(r + c) * DBL_EPSILON);
    /* ||L||_F, ||U||_F; L11^T and U11 as upper triangles, column-major */
    size_t nn = (size_t)ns * (size_t)ns;
    double* Lt = calloc(nn * w, sizeof(double));
    double* U = calloc(nn * w, sizeof(double));
    double* X = malloc(sizeof(double) * nn * w);
    if (!Lt || !U || !X) { free(Lt); free(U); free(X); return -3; }
    double fl = (double)ns, fu = 0.0;
    for (int j = 0; j < c; j++)
        for (int i = 0; i < r; i++) {
            const double* e = F + ((size_t)j * r + i) * w;
            double a2 = e[0] * e[0] + (cplx ? e[1] * e[1] : 0.0);
            if (i > j) {                          /* L (strict lower) */
                fl += a2;
                if (j < ns && i < ns) {           /* L11^T(j, i) */
                    double* t = Lt + ((size_t)i * ns + j) * w;
                    t[0] = e[0]; if (cplx) t[1] = e[1];
                }
            } else {                              /* U */
                fu += a2;
                if (j < ns) {
                    double* t = U + ((size_t)j * ns + i) * w;
                    t[0] = e[0]; if (cplx) t[1] = e[1];
                }
            }
        }
    for (int i = 0; i < ns; i++) Lt[((size_t)i * ns + i) * w] = 1.0;
    double E = mr_gamma(2 * ns) * sqrt(fl) * sqrt(fu);
    double bL = mr_blas_inv_bound(Lt, ns, cplx, X);
    double bU = isfinite(bL) ? mr_blas_inv_bound(U, ns, cplx, X) : INFINITY;
    free(Lt); free(U); free(X);
    double lb = 1.0 / (bL * bU) - E;
    return (lb > 0.0 && lb >= tol * s1_hi * (1.0 + 1e-10)) ? ns : -1;
}

/* The rank of a real row-major r x c machine matrix (borrowed). */
int matrank_machine_real(const double* A, int r, int c, double tol_rel, double fb_tol) {
    size_t rc = (size_t)r * (size_t)c;
    int ns = r < c ? r : c;
    int k = -5;                                   /* -5: not tried yet */
    if (ns >= MR_BLAS_MIN) {
        double mx = 0.0, ss = 0.0;
        for (size_t i = 0; i < rc; i++) { double a = fabs(A[i]); if (a > mx) mx = a; }
        if (isfinite(mx) && mx > 1e-140 && mx < 1e140) {
            for (size_t i = 0; i < rc; i++) ss += A[i] * A[i];
            double* F = malloc(sizeof(double) * rc);           /* column-major */
            if (!F) return -1;
            for (int i = 0; i < r; i++)
                for (int j = 0; j < c; j++) F[(size_t)j * r + i] = A[(size_t)i * c + j];
            k = mr_blas_certify(F, r, c, false, sqrt(ss), mx, tol_rel);
            free(F);
            if (k == -3) return -1;
            if (k == -4) k = -5;                  /* no LAPACK: the scalar proof */
        }
    }
    if (k == -5) k = mr_certified_rank_d(A, r, c, tol_rel);
    if (k >= 0) return k;
    if (k == -3) return -1;
    if (k == -1) {
        /* gesdd wants column-major r x c */
        double* T = malloc(sizeof(double) * rc);
        double* S = malloc(sizeof(double) * (size_t)ns);
        int info = -1;
        if (T && S) {
            for (int i = 0; i < r; i++)
                for (int j = 0; j < c; j++) T[(size_t)j * r + i] = A[(size_t)i * c + j];
            double dummy[2] = { 0.0, 0.0 };
            info = mat_lapack_dgesdd('N', r, c, T, r, S, dummy, 1, dummy, 1);
        }
        free(T);
        if (info == 0) { k = mr_count_sv(S, ns, tol_rel); free(S); return k; }
        free(S);
    }
    /* no LAPACK / non-finite entries: the elimination's pivot count */
    cplx_t* M = malloc(sizeof(cplx_t) * (rc ? rc : 1));
    if (!M) return -1;
    for (size_t i = 0; i < rc; i++) M[i] = c_make(A[i], 0.0);
    k = gauss_rank_cplx(M, r, c, fb_tol);
    free(M);
    return k;
}

/* The rank of a complex row-major r x c machine matrix (borrowed). */
static int matrank_machine_cplx(const cplx_t* A, int r, int c, double tol_rel, double fb_tol) {
    size_t rc = (size_t)r * (size_t)c;
    int ns = r < c ? r : c;
    int k = -5;
    if (ns >= MR_BLAS_MIN) {
        double mx = 0.0, ss = 0.0;
        for (size_t i = 0; i < rc; i++) { double a = c_abs(A[i]); if (a > mx) mx = a; }
        if (isfinite(mx) && mx > 1e-140 && mx < 1e140) {
            for (size_t i = 0; i < rc; i++) ss += c_abs2(A[i]);
            double* F = malloc(sizeof(double) * 2 * rc);       /* column-major, (re, im) */
            if (!F) return -1;
            for (int i = 0; i < r; i++)
                for (int j = 0; j < c; j++) {
                    size_t o = 2 * ((size_t)j * r + i);
                    F[o] = A[(size_t)i * c + j].re; F[o + 1] = A[(size_t)i * c + j].im;
                }
            k = mr_blas_certify(F, r, c, true, sqrt(ss), mx, tol_rel);
            free(F);
            if (k == -3) return -1;
            if (k == -4) k = -5;
        }
    }
    if (k == -5) k = mr_certified_rank_c(A, r, c, tol_rel);
    if (k >= 0) return k;
    if (k == -3) return -1;
    if (k == -1) {
        double* Z = malloc(sizeof(double) * 2 * rc);       /* column-major, (re, im) */
        double* S = malloc(sizeof(double) * (size_t)ns);
        int info = -1;
        if (Z && S) {
            for (int i = 0; i < r; i++)
                for (int j = 0; j < c; j++) {
                    size_t o = 2 * ((size_t)j * r + i);
                    Z[o] = A[(size_t)i * c + j].re; Z[o + 1] = A[(size_t)i * c + j].im;
                }
            double dummy[4] = { 0.0, 0.0, 0.0, 0.0 };
            info = mat_lapack_zgesdd('N', r, c, Z, r, S, dummy, 1, dummy, 1);
        }
        free(Z);
        if (info == 0) { k = mr_count_sv(S, ns, tol_rel); free(S); return k; }
        free(S);
    }
    cplx_t* M = malloc(sizeof(cplx_t) * (rc ? rc : 1));
    if (!M) return -1;
    memcpy(M, A, sizeof(cplx_t) * rc);
    k = gauss_rank_cplx(M, r, c, fb_tol);
    free(M);
    return k;
}

/* ------------------------------------------------------------------ *
 *  Exact path: RowReduce -> count non-zero rows.                      *
 * ------------------------------------------------------------------ */
static Expr* call_rowreduce(Expr* m, MatsolMethod method) {
    if (method == MATSOL_AUTOMATIC) {
        Expr** args = malloc(sizeof(Expr*) * 1);
        args[0] = expr_copy(m);
        Expr* call = expr_new_function(expr_new_symbol(SYM_RowReduce), args, 1);
        free(args);
        /* pack_eval_plain: RowReduce answers with a BUFFER for a uniform
         * machine matrix and count_nonzero_rows walks the result. See pack.h. */
        Expr* out = pack_eval_plain(call);
        expr_free(call);
        return out;
    }
    const char* name = NULL;
    switch (method) {
        case MATSOL_DIVFREE:  name = "DivisionFreeRowReduction"; break;
        case MATSOL_ONESTEP:  name = "OneStepRowReduction";      break;
        case MATSOL_COFACTOR: name = "CofactorExpansion";        break;
        default:              name = "Automatic";                break;
    }
    Expr** rule_args = malloc(sizeof(Expr*) * 2);
    rule_args[0] = expr_new_symbol(SYM_Method);
    rule_args[1] = expr_new_string(name);
    Expr* opt = expr_new_function(expr_new_symbol(SYM_Rule), rule_args, 2);
    free(rule_args);

    Expr** args = malloc(sizeof(Expr*) * 2);
    args[0] = expr_copy(m);
    args[1] = opt;
    Expr* call = expr_new_function(expr_new_symbol(SYM_RowReduce), args, 2);
    free(args);
    Expr* out = pack_eval_plain(call);   /* see the note above */
    expr_free(call);
    return out;
}

static int count_nonzero_rows(Expr* rref, int rows, int cols) {
    int r = 0;
    for (int i = 0; i < rows; i++) {
        Expr* row = rref->data.function.args[i];
        bool nonzero = false;
        for (int j = 0; j < cols; j++) {
            if (!is_zero_poly(row->data.function.args[j])) {
                nonzero = true;
                break;
            }
        }
        if (nonzero) r++;
    }
    return r;
}

/* ------------------------------------------------------------------ *
 *  Public entry.                                                      *
 * ------------------------------------------------------------------ */
Expr* builtin_matrixrank(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (linalg_call_has_ndarray(res)) return ndla_matrixrank(res);
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;

    Expr* m = res->data.function.args[0];

    MatrankOpts opts;
    if (!parse_options(res, &opts)) {
        /* Either an unknown Method value or an unknown option key.
         * Mirror NullSpace's behaviour: emit a one-shot diagnostic for
         * Method, and leave the call unevaluated either way. */
        static uint64_t last_warned = 0;
        matsol_warn_once(&last_warned, res,
            "MatrixRank::opt: Option is not one of Method -> "
            "{\"Automatic\", \"DivisionFreeRowReduction\", "
            "\"OneStepRowReduction\", \"CofactorExpansion\"} or "
            "Tolerance -> Automatic | non-negative number, Modulus -> p, "
            "ZeroTest -> f.\n");
        return NULL;
    }

    int64_t dims[64];
    int rank2 = get_tensor_dims(m, dims);
    if (rank2 != 2 || dims[0] == 0 || dims[1] == 0) {
        char* s = expr_to_string(m);
        mth_message("MatrixRank", "matrix", "Argument %s at position 1 is not a non-empty rectangular matrix.", s);
        free(s);
        return NULL;
    }

    int rows = (int)dims[0];
    int cols = (int)dims[1];

    /* Modulus -> p / ZeroTest -> f: the rank is the pivot count of the
     * reduced row echelon form RowReduce gives under the same option. */
    if (opts.modp > 0 || opts.zt) {
        Expr* rr = NULL;
        if (opts.modp > 0) {
            rr = linalg_mod_rowreduce(m, opts.modp, "MatrixRank");
            if (!rr) return NULL;
        } else {
            Expr** flat = malloc(sizeof(Expr*) * (size_t)rows * (size_t)cols);
            if (!flat) return NULL;
            size_t idx = 0;
            flatten_tensor(m, flat, &idx);
            matsol_rref_with_zerotest(flat, rows, cols, opts.zt);
            int64_t rank = 0;
            for (int i = 0; i < rows; i++) {
                bool nz = false;
                for (int j = 0; j < cols && !nz; j++)
                    nz = !matsol_zt_is_zero(flat[i * cols + j], opts.zt);
                if (nz) rank++;
            }
            for (size_t k = 0; k < idx; k++) expr_free(flat[k]);
            free(flat);
            return expr_new_integer(rank);
        }
        int64_t rank = 0;
        for (size_t i = 0; i < rr->data.function.arg_count; i++) {
            Expr* row = rr->data.function.args[i];
            bool nz = false;
            for (size_t j = 0; row->type == EXPR_FUNCTION && j < row->data.function.arg_count && !nz; j++) {
                Expr* x = row->data.function.args[j];
                nz = !(x->type == EXPR_INTEGER && x->data.integer == 0);
            }
            if (nz) rank++;
        }
        expr_free(rr);
        return expr_new_integer(rank);
    }

    /* Numerical when the matrix has an inexact leaf.  An exact matrix gets
     * its exact rank whatever the Tolerance, as in the reference
     * (MatrixRank[{{1, 0}, {0, 10^-20}}, Tolerance -> 10^-10] is 2). */
    bool inexact = has_inexact_leaf(m);
    bool numerical_path = inexact;

    Expr** flat = malloc(sizeof(Expr*) * (size_t)rows * (size_t)cols);
    {
        size_t idx = 0;
        flatten_tensor(m, flat, &idx);
    }

    int rank_value = -1;

    /* Arbitrary precision, default tolerance: eliminate at the matrix's own
     * precision.  The double path below would round every entry to 53 bits
     * (and underflow entries below 1e-308), then judge pivots against machine
     * epsilon -- MatrixRank[N[HilbertMatrix[40], 100]] was 21, not 40. */
    if (inexact && opts.tol_is_automatic) {
        long bits = rref_numeric_bits(m, NULL);
        if (bits > 53) rank_value = rref_numeric_rank(m, bits);
        if (rank_value >= 0) numerical_path = false;
    }

    if (numerical_path) {
        cplx_t* M = matrix_to_cplx(flat, rows, cols);
        if (!M) M = matrix_to_cplx_generic(flat, rows, cols);
        if (M) {
            /* the singular values at or above tol * s_1 (matrank_machine_*);
             * the pivot tolerance of the elimination fallback (no LAPACK) is
             * the former max(m, n) eps max|entry|, or the relative Tolerance
             * scaled by max|entry| */
            double tol_rel = opts.tol_is_automatic ? MATRANK_MACHINE_TOL : opts.tolerance;
            double max_abs = 0.0;
            bool real = true;
            size_t rc = (size_t)rows * (size_t)cols;
            for (size_t i = 0; i < rc; i++) {
                double v = c_abs(M[i]);
                if (v > max_abs) max_abs = v;
                if (M[i].im != 0.0) real = false;
            }
            int dim = rows > cols ? rows : cols;
            double fb_tol = opts.tol_is_automatic ? (double)dim * DBL_EPSILON * max_abs
                                                  : opts.tolerance * max_abs;
            if (real) {
                double* R = malloc(sizeof(double) * (rc ? rc : 1));
                if (R) {
                    for (size_t i = 0; i < rc; i++) R[i] = M[i].re;
                    rank_value = matrank_machine_real(R, rows, cols, tol_rel, fb_tol);
                    free(R);
                }
            } else {
                rank_value = matrank_machine_cplx(M, rows, cols, tol_rel, fb_tol);
            }
            free(M);
        }
        /* If conversion failed, the matrix has symbolic entries.
         * Fall through to the exact path. */
    }

    if (rank_value < 0) {
        /* Exact path.  An all-rational matrix gets its rank directly from
         * FLINT (fmpq_mat_rref) without materialising the full RREF Expr;
         * rank is basis-independent so the value matches the classical count.
         * Non-rational (symbolic) matrices return -1 and use RowReduce. */
        int frank = flint_mat_rank(flat, rows, cols);
        if (frank >= 0) rank_value = frank;
    }

    if (rank_value < 0) {
        Expr* rref = call_rowreduce(m, opts.method);
        if (rref) {
            int64_t rref_dims[64];
            int rref_rank = get_tensor_dims(rref, rref_dims);
            if (rref_rank == 2 && rref_dims[0] == rows && rref_dims[1] == cols) {
                rank_value = count_nonzero_rows(rref, rows, cols);
            }
            expr_free(rref);
        }
    }

    for (int i = 0; i < rows * cols; i++) expr_free(flat[i]);
    free(flat);

    if (rank_value < 0) return NULL;
    return expr_new_integer((int64_t)rank_value);
}

void matrank_init(void) {
    symtab_add_builtin("MatrixRank", builtin_matrixrank);
    symtab_get_def("MatrixRank")->attributes |= ATTR_PROTECTED;
}
