/*
 * nroots.c — NRoots[lhs == rhs, var, opts]   (see nroots.h)
 *
 * Numerically finds every root of a univariate polynomial equation and returns
 * a disjunction of equations  var==r1 || var==r2 || ...  (a bare equation when
 * there is a single root), repeating identical equations for roots of
 * multiplicity > 1.
 *
 * Pipeline:
 *   1. parse  Equal[lhs, rhs]  and the variable; form poly = lhs - rhs.
 *   2. Expand, validate polynomial-in-var, extract coefficients.
 *   3. numericalise each coefficient to a complex MPFR value (working prec).
 *   4. strip a trailing x^m factor (exact zero roots), then dispatch the
 *      reduced polynomial to the selected engine (Aberth / CompanionMatrix /
 *      JenkinsTraub), which returns all roots with multiplicity.
 *   5. chop noise, sort canonically, cluster multiple roots to identical
 *      values, round to the target precision, assemble the disjunction.
 *
 * All numeric work is MPFR; without USE_MPFR, NRoots returns unevaluated.
 *
 * Memory contract: never frees `res`; returns a fresh Expr* or NULL.
 */

#include "nroots.h"
#include "nroots_internal.h"

#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>

#include "expr.h"
#include "eval.h"
#include "numeric.h"
#include "nc_accuracy.h"    /* shared AccuracyGoal/PrecisionGoal handling */
#include "sym_names.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"     /* is_complex, make_complex, is_rational */
#include "expand.h"         /* expr_expand */
#include "poly/poly.h"      /* is_polynomial, get_degree_poly, get_all_coeffs_expanded */
#include "poly/zupoly.h"    /* exact integer polynomials for squarefree decomposition */
#include "linalg/eigen.h"   /* eigen_all_eigenvalues_real_mpfr */
#include "linalg/lapack.h"  /* mat_lapack_zgeev — machine companion fast path */
#include "core.h"           /* tc_deadline_passed, tc_note_deadline */
#include "funcprog.h"       /* abort_protect_push / pop */

#ifdef USE_MPFR
#include <mpfr.h>
#endif
#ifdef USE_FLINT
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/nmod_poly.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpq_poly.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#endif

/* ------------------------------------------------------------------ *
 *  Diagnostics                                                        *
 * ------------------------------------------------------------------ */
static void nr_warn(const char* tag, const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(g_arith_warnings_muted, "NRoots", tag, fmt, ap);
    va_end(ap);
}

/* Method selector. */
typedef enum { NR_AUTO = 0, NR_ABERTH, NR_COMPANION, NR_JT } NrMethod;

#ifdef USE_MPFR

/* ================================================================== *
 *  Shared NrPoly utilities (declared in nroots_internal.h)
 * ================================================================== */

void nr_poly_eval(const NrPoly* p, const ncpx* z, ncpx* val, ncpx* der,
                  mpfr_prec_t wp) {
    int n = p->deg;
    ncpx b, d;
    ncpx_init(&b, wp);
    ncpx_init(&d, wp);
    ncpx_set(&b, &p->c[n]);
    ncpx_set_ui(&d, 0);
    for (int i = n - 1; i >= 0; i--) {
        /* d = d*z + b ; b = b*z + c[i]   (Horner fused with derivative). */
        ncpx_mul(&d, &d, z, wp);
        ncpx_add(&d, &d, &b);
        ncpx_mul(&b, &b, z, wp);
        ncpx_add(&b, &b, &p->c[i]);
    }
    ncpx_set(val, &b);
    if (der) ncpx_set(der, &d);
    ncpx_clear(&b);
    ncpx_clear(&d);
}

void nr_newton_polish(const NrPoly* p, ncpx* z, mpfr_prec_t wp, int max_iter) {
    ncpx val, der, step;
    mpfr_t an, az, bound, tol, mag;
    ncpx_init(&val, wp); ncpx_init(&der, wp); ncpx_init(&step, wp);
    mpfr_init2(an, wp); mpfr_init2(az, wp); mpfr_init2(bound, wp);
    mpfr_init2(tol, wp); mpfr_init2(mag, wp);

    /* tol = 2^-(wp-6) relative step floor. */
    mpfr_set_ui(tol, 1, MPFR_RNDN);
    mpfr_div_2si(tol, tol, (long)wp - 6, MPFR_RNDN);

    for (int it = 0; it < max_iter; it++) {
        nr_poly_eval(p, z, &val, &der, wp);
        ncpx_abs(mag, &der);
        if (mpfr_zero_p(mag)) break;
        ncpx_div(&step, &val, &der, wp);
        ncpx_sub(z, z, &step);

        ncpx_abs(an, &step);
        ncpx_abs(az, z);
        mpfr_set(bound, az, MPFR_RNDN);         /* relative, at every scale */
        if (mpfr_zero_p(bound)) mpfr_set_ui(bound, 1, MPFR_RNDN);
        mpfr_mul(bound, bound, tol, MPFR_RNDN);
        if (mpfr_cmp(an, bound) <= 0) break;
    }

    ncpx_clear(&val); ncpx_clear(&der); ncpx_clear(&step);
    mpfr_clear(an); mpfr_clear(az); mpfr_clear(bound);
    mpfr_clear(tol); mpfr_clear(mag);
}

/* ------------------------------------------------------------------ *
 *  TimeConstrained / MemoryConstrained polling (see nroots_internal.h).
 *  Work is counted in ~double-flop units; the deadline is read every 2^18
 *  units (~0.1-0.3 ms of engine time), so the overhead is one clock read
 *  per ~10^5 flops.
 * ------------------------------------------------------------------ */
static double g_nr_work = 0.0;
static int g_nr_stopped = 0;

bool nr_poll(double work) {
    if (g_nr_stopped) return true;
    g_nr_work += work;
    if (g_nr_work < 262144.0) return false;
    g_nr_work = 0.0;
    if (tc_deadline_passed()) { g_nr_stopped = 1; return true; }
    return false;
}
bool nr_poll_stopped(void) { return g_nr_stopped != 0; }
void nr_poll_reset(void) { g_nr_stopped = 0; g_nr_work = 0.0; }

/* ------------------------------------------------------------------ *
 *  Numeric leaf -> ncpx
 * ------------------------------------------------------------------ */
static bool nr_real_to_mpfr(Expr* e, mpfr_t out) {
    if (!e) return false;
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, MPFR_RNDN); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,    MPFR_RNDN); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,  MPFR_RNDN); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,    MPFR_RNDN); return true;
        case EXPR_FUNCTION:
            if (is_rational(e, &n, &d) && d != 0) {
                mth_mpfr_set_i64(out, n, MPFR_RNDN);
                mpfr_t dd; mpfr_init2(dd, mpfr_get_prec(out));
                mth_mpfr_set_i64(dd, d, MPFR_RNDN);
                mpfr_div(out, out, dd, MPFR_RNDN);
                mpfr_clear(dd);
                return true;
            }
            return false;
        default: return false;
    }
}

/* Convert an (already numericalised) Expr to a complex MPFR value. */
static bool nr_expr_to_ncpx(Expr* e, ncpx* out) {
    mpfr_set_zero(out->re, 1);
    mpfr_set_zero(out->im, 1);
    if (nr_real_to_mpfr(e, out->re)) return true;
    Expr *re, *im;
    if (is_complex(e, &re, &im)) {
        if (nr_real_to_mpfr(re, out->re) && nr_real_to_mpfr(im, out->im))
            return true;
    }
    return false;
}

/* A real coefficient -> numerator / denominator, exactly: integers and
 * rationals as they are, and a machine or MPFR real as the dyadic rational it
 * is (a binary float is m 2^e exactly).  Taking a real coefficient at its
 * exact value lets the adaptive engine find the roots of the polynomial as
 * given, to the requested precision; at a fixed working precision a
 * cancelling expansion (N[LaguerreL[200, x]]) never converged.  false for a
 * non-real or non-numeric coefficient (and a non-finite real). */
static bool nr_exact_rational(Expr* e, mpz_t num, mpz_t den) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) {
        expr_set_mpz(e, num); mpz_set_ui(den, 1); return true;
    }
    if (e->type == EXPR_REAL) {
        if (!isfinite(e->data.real)) return false;
        mpq_t q; mpq_init(q);
        mpq_set_d(q, e->data.real);
        mpz_set(num, mpq_numref(q)); mpz_set(den, mpq_denref(q));
        mpq_clear(q);
        return true;
    }
    if (e->type == EXPR_MPFR) {
        if (!mpfr_number_p(e->data.mpfr)) return false;
        if (mpfr_zero_p(e->data.mpfr)) { mpz_set_ui(num, 0); mpz_set_ui(den, 1); return true; }
        mpfr_exp_t ex = mpfr_get_z_2exp(num, e->data.mpfr);   /* value = num 2^ex */
        mpz_set_ui(den, 1);
        if (ex >= 0) mpz_mul_2exp(num, num, (mp_bitcnt_t)ex);
        else         mpz_mul_2exp(den, den, (mp_bitcnt_t)(-ex));
        return true;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2) {
        Expr* a = e->data.function.args[0];
        Expr* b = e->data.function.args[1];
        if (!expr_is_integer_like(a) || !expr_is_integer_like(b)) return false;
        expr_set_mpz(a, num); expr_set_mpz(b, den);   /* den: one mpz for every coefficient */
        return mpz_sgn(den) != 0;
    }
    return false;
}

/* The polynomial sum c_k x^k with exact rational (or exactly converted real)
 * coefficients, scaled by the lcm of the denominators to an integer
 * polynomial with the same roots; NULL when a coefficient is not real. */
static ZUPoly* nr_coeffs_to_zupoly(Expr** coeffs, int d) {
    mpz_t* num = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)(d + 1));
    mpz_t den, L;
    mpz_init(den); mpz_init_set_ui(L, 1);
    int k = 0;
    bool ok = true;
    for (; k <= d; k++) {
        mpz_init(num[k]);
        if (!nr_exact_rational(coeffs[k], num[k], den)) { ok = false; k++; break; }
        /* Invariant: num[j] = c_j * L for every j < k, L = the lcm of the
         * denominators seen so far. */
        if (mpz_cmp_ui(den, 1) != 0) {
            mpz_t g; mpz_init(g);
            mpz_lcm(g, L, den);
            if (mpz_cmp(g, L) != 0) {
                /* Rescale the earlier numerators by g/L. */
                mpz_t f; mpz_init(f);
                mpz_divexact(f, g, L);
                for (int j = 0; j < k; j++) mpz_mul(num[j], num[j], f);
                mpz_clear(f);
                mpz_set(L, g);
            }
            mpz_divexact(g, L, den);
            mpz_mul(num[k], num[k], g);
            mpz_clear(g);
        } else {
            mpz_mul(num[k], num[k], L);
        }
    }
    ZUPoly* z = NULL;
    if (ok) {
        z = zupoly_new(d + 1);
        for (int j = 0; j <= d; j++) zupoly_setcoef(z, j, num[j]);
        zupoly_normalize(z);
    }
    for (int j = 0; j < k; j++) mpz_clear(num[j]);
    free(num);
    mpz_clear(den); mpz_clear(L);
    return z;
}

/* A complex polynomial with exactly convertible coefficients as Gaussian
 * integers: (re[k] + i im[k]) = L c_k, L the lcm of every denominator (same
 * roots).  Machine and MPFR parts are taken at their exact dyadic value, as
 * for real coefficients. */
typedef struct { int d; mpz_t* re; mpz_t* im; } NrGauss;

static void nr_gauss_free(NrGauss* g) {
    if (!g) return;
    for (int k = 0; k <= g->d; k++) { mpz_clear(g->re[k]); mpz_clear(g->im[k]); }
    free(g->re); free(g->im); free(g);
}

static NrGauss* nr_coeffs_to_gauss(Expr** coeffs, int d) {
    int m = 2 * (d + 1);
    mpz_t* num = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)m);
    mpz_t* den = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)m);
    for (int j = 0; j < m; j++) { mpz_init(num[j]); mpz_init_set_ui(den[j], 1); }
    bool ok = true;
    for (int k = 0; k <= d && ok; k++) {
        Expr *a = coeffs[k], *b = NULL;
        Expr *re, *im;
        if (is_complex(coeffs[k], &re, &im)) { a = re; b = im; }
        if (!nr_exact_rational(a, num[2 * k], den[2 * k])) ok = false;
        if (ok && b && !nr_exact_rational(b, num[2 * k + 1], den[2 * k + 1])) ok = false;
    }
    NrGauss* g = NULL;
    if (ok) {
        mpz_t L, f; mpz_init_set_ui(L, 1); mpz_init(f);
        for (int j = 0; j < m; j++) mpz_lcm(L, L, den[j]);
        g = (NrGauss*)malloc(sizeof(NrGauss));
        g->d = d;
        g->re = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)(d + 1));
        g->im = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)(d + 1));
        for (int k = 0; k <= d; k++) {
            mpz_divexact(f, L, den[2 * k]);
            mpz_init(g->re[k]); mpz_mul(g->re[k], num[2 * k], f);
            mpz_divexact(f, L, den[2 * k + 1]);
            mpz_init(g->im[k]); mpz_mul(g->im[k], num[2 * k + 1], f);
        }
        mpz_clear(L); mpz_clear(f);
    }
    for (int j = 0; j < m; j++) { mpz_clear(num[j]); mpz_clear(den[j]); }
    free(num); free(den);
    return g;
}

/* ------------------------------------------------------------------ *
 *  Coefficient extraction:  equation + var -> NrPoly at working prec
 *
 *  Returns the polynomial on success.  On a constant polynomial sets
 *  *constant_zero (true if the constant is numerically zero) and returns NULL
 *  with *was_constant = true.  On any error returns NULL with *was_constant
 *  = false (a diagnostic has been emitted).
 * ------------------------------------------------------------------ */
static NrPoly* nr_build_poly(Expr* equation, Expr* var, mpfr_prec_t wp,
                             bool* was_constant, bool* constant_zero,
                             ZUPoly** out_zpoly, NrGauss** out_gauss) {
    *was_constant = false;
    *constant_zero = false;
    if (out_zpoly) *out_zpoly = NULL;
    if (out_gauss) *out_gauss = NULL;

    /* The equation is evaluated before NRoots sees it, so a numeric (in)equality
     * may already have collapsed:  1 == 0 -> False,  1 == 1 -> True. */
    if (equation && equation->type == EXPR_SYMBOL) {
        if (equation->data.symbol.name == SYM_False) { *was_constant = true; *constant_zero = false; return NULL; }
        if (equation->data.symbol.name == SYM_True)  { *was_constant = true; *constant_zero = true;  return NULL; }
    }

    if (!equation || equation->type != EXPR_FUNCTION
        || equation->data.function.head->type != EXPR_SYMBOL
        || equation->data.function.head->data.symbol.name != SYM_Equal
        || equation->data.function.arg_count != 2) {
        nr_warn("neqn", "first argument is not an equation lhs == rhs.");
        return NULL;
    }

    Expr* lhs = equation->data.function.args[0];
    Expr* rhs = equation->data.function.args[1];

    /* poly = lhs - rhs = Plus[lhs, Times[-1, rhs]]. */
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(rhs) }, 2);
    Expr* sub = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(lhs), neg }, 2);
    Expr* poly = eval_and_free(sub);
    Expr* expanded = expr_expand(poly);
    expr_free(poly);

    if (!is_polynomial(expanded, &var, 1)) {
        nr_warn("npoly", "the equation is not polynomial in the given variable.");
        expr_free(expanded);
        return NULL;
    }

    int d = get_degree_poly(expanded, var);
    NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = (long)wp;

    if (d < 1) {
        /* Constant: decide zero vs non-zero numerically. */
        Expr* c0 = get_coeff_expanded(expanded, var, 0);
        Expr* num = eval_and_free(numericalize(c0, spec));
        expr_free(c0);
        ncpx v; ncpx_init(&v, wp);
        bool ok = nr_expr_to_ncpx(num, &v);
        expr_free(num);
        if (!ok) {
            /* NRoots#2: a constant that does not numericalize (y^2 - 1 in
             * NRoots[y^2 == 1, x]) is not vacuous -- False would claim the
             * equation unsatisfiable.  Leave the call unevaluated. */
            ncpx_clear(&v);
            expr_free(expanded);
            nr_warn("nnum", "the equation does not involve the variable and is not numeric.");
            return NULL;
        }
        mpfr_t mag; mpfr_init2(mag, wp); ncpx_abs(mag, &v);
        *was_constant = true;
        *constant_zero = mpfr_zero_p(mag) != 0;
        mpfr_clear(mag); ncpx_clear(&v);
        expr_free(expanded);
        return NULL;
    }

    Expr** coeffs = NULL;
    if (!get_all_coeffs_expanded(expanded, var, d, &coeffs)) {
        nr_warn("npoly", "could not extract coefficients (variable not atomic).");
        expr_free(expanded);
        return NULL;
    }

    NrPoly* p = (NrPoly*)malloc(sizeof(NrPoly));
    p->deg = d;
    p->prec = wp;
    p->is_real = 1;
    p->c = (ncpx*)malloc(sizeof(ncpx) * (size_t)(d + 1));

    bool fail = false;
    int built = 0;
    for (int k = 0; k <= d; k++) {
        ncpx_init(&p->c[k], wp);
        built = k + 1;
        Expr* num = eval_and_free(numericalize(coeffs[k], spec));
        bool ok = nr_expr_to_ncpx(num, &p->c[k]);
        expr_free(num);
        if (!ok) { fail = true; k = d; /* stop loop */ }
        else if (!mpfr_zero_p(p->c[k].im)) p->is_real = 0;
    }
    /* Exact integer polynomial (if any) for the squarefree multiplicity path
     * and the adaptive-precision engine: rational coefficients are cleared
     * of denominators (same roots). */
    if (out_zpoly && !fail) *out_zpoly = nr_coeffs_to_zupoly(coeffs, d);
    /* Non-real exact (or exactly convertible) coefficients: Gaussian
     * integers for the adaptive engine. */
    if (out_gauss && !fail && !(out_zpoly && *out_zpoly)) *out_gauss = nr_coeffs_to_gauss(coeffs, d);
    for (int k = 0; k <= d; k++) expr_free(coeffs[k]);
    free(coeffs);
    expr_free(expanded);

    if (fail) {
        nr_warn("nnum", "polynomial has a non-numeric coefficient.");
        for (int k = 0; k < built; k++) ncpx_clear(&p->c[k]);
        free(p->c); free(p);
        return NULL;
    }
    return p;
}

static void nr_poly_free(NrPoly* p) {
    if (!p) return;
    for (int k = 0; k <= p->deg; k++) ncpx_clear(&p->c[k]);
    free(p->c);
    free(p);
}

/* ------------------------------------------------------------------ *
 *  Machine-precision companion path: build the Frobenius companion in
 *  double-complex and get its eigenvalues from LAPACK zgeev in one call
 *  — exactly numpy.roots.  Used as the Automatic default for a machine
 *  request (WorkingPrecision at/below machine), where it is orders of
 *  magnitude faster than the MPFR Aberth-Ehrlich sweeps (which run in
 *  ~101-bit complex arithmetic even for a double answer) and matches the
 *  companion-eigenvalue algorithm every other CAS uses at this precision.
 *
 *  Returns 0 on success (roots written at wp), -1 to fall back to the
 *  MPFR engine (no LAPACK, degenerate leading coefficient, or a
 *  coefficient too large for a double).
 *
 *  The double companion eigenvalues are then refined by a few Newton
 *  steps against the working-precision polynomial (nr_newton_polish, as
 *  the MPFR nr_companion does).  The LAPACK seed is already near a root,
 *  so a handful of iterations reach the WorkingPrecision goal — this
 *  costs a small fraction of the coefficient-extraction overhead and
 *  avoids a spurious `accgl` warning on spread-root polynomials
 *  (e.g. (x-1)...(x-5)), where the raw double eigenvalues sit at ~1e-13
 *  instead of the machine tolerance.  It does not move a well-conditioned
 *  root at the rounding scale of the order-invariant benchmark checks. */
static int nr_companion_machine(const NrPoly* p, ncpx* roots, mpfr_prec_t wp) {
    int n = p->deg;
    if (n < 1) return -1;

    /* Leading coefficient c_n as a double complex; bail if ~0 or non-finite. */
    double cn_re = mpfr_get_d(p->c[n].re, MPFR_RNDN);
    double cn_im = mpfr_get_d(p->c[n].im, MPFR_RNDN);
    double cn2 = cn_re * cn_re + cn_im * cn_im;
    if (!(cn2 > 0.0) || !isfinite(cn2)) return -1;

    if (n == 1) {
        /* root = -c0 / c1. */
        double c0_re = mpfr_get_d(p->c[0].re, MPFR_RNDN);
        double c0_im = mpfr_get_d(p->c[0].im, MPFR_RNDN);
        double r_re = -(c0_re * cn_re + c0_im * cn_im) / cn2;
        double r_im = -(c0_im * cn_re - c0_re * cn_im) / cn2;
        mpfr_set_d(roots[0].re, r_re, MPFR_RNDN);
        mpfr_set_d(roots[0].im, r_im, MPFR_RNDN);
        return 0;
    }

    /* Frobenius "last column" companion: entry (i, i-1) = 1 (subdiagonal),
     * entry (i, n-1) = -c_i / c_n (last column). Eigenvalues are the roots.
     * A REAL polynomial uses a real companion + dgeev (numpy.roots exactly) --
     * ~4x cheaper than complex arithmetic; both forms request eigenvalues ONLY
     * (no discarded eigenvectors). */
    if (p->is_real) {
        double* A  = (double*)calloc((size_t)n * (size_t)n, sizeof(double));
        double* wr = (double*)malloc((size_t)n * sizeof(double));
        double* wi = (double*)malloc((size_t)n * sizeof(double));
        if (!A || !wr || !wi) { free(A); free(wr); free(wi); return -1; }
        for (int i = 1; i < n; i++) A[(size_t)i + (size_t)(i - 1) * n] = 1.0;
        for (int i = 0; i < n; i++) {
            double ci = mpfr_get_d(p->c[i].re, MPFR_RNDN);
            if (!isfinite(ci)) { free(A); free(wr); free(wi); return -1; }
            A[(size_t)i + (size_t)(n - 1) * n] = -ci / cn_re;  /* c_n real, != 0 */
        }
        int info = mat_lapack_dgeev_values(n, A, n, wr, wi);
        free(A);
        if (info != 0) { free(wr); free(wi); return -1; }
        for (int i = 0; i < n; i++) {
            mpfr_set_d(roots[i].re, wr[i], MPFR_RNDN);
            mpfr_set_d(roots[i].im, wi[i], MPFR_RNDN);
            nr_newton_polish(p, &roots[i], wp, 8);
        }
        free(wr); free(wi);
        return 0;
    }

    double* A = (double*)calloc((size_t)2 * n * n, sizeof(double));
    double* w = (double*)malloc((size_t)2 * n * sizeof(double));
    if (!A || !w) { free(A); free(w); return -1; }
    for (int i = 1; i < n; i++) {                 /* subdiagonal ones */
        size_t o = 2 * ((size_t)i + (size_t)(i - 1) * n);
        A[o] = 1.0;
    }
    for (int i = 0; i < n; i++) {                 /* last column: -c_i / c_n */
        double ci_re = mpfr_get_d(p->c[i].re, MPFR_RNDN);
        double ci_im = mpfr_get_d(p->c[i].im, MPFR_RNDN);
        if (!isfinite(ci_re) || !isfinite(ci_im)) { free(A); free(w); return -1; }
        size_t o = 2 * ((size_t)i + (size_t)(n - 1) * n);
        A[o]     = -(ci_re * cn_re + ci_im * cn_im) / cn2;
        A[o + 1] = -(ci_im * cn_re - ci_re * cn_im) / cn2;
    }

    int info = mat_lapack_zgeev_values(n, A, n, w);
    free(A);
    if (info != 0) { free(w); return -1; }

    for (int i = 0; i < n; i++) {
        mpfr_set_d(roots[i].re, w[2 * i],     MPFR_RNDN);
        mpfr_set_d(roots[i].im, w[2 * i + 1], MPFR_RNDN);
        nr_newton_polish(p, &roots[i], wp, 8);   /* refine LAPACK seed */
    }
    free(w);
    return 0;
}

/* The m roots of the binomial  a x^m + b  (a, b != 0) in closed form:
 * x_k = R exp(i (phi + 2 pi k) / m),  R = |b/a|^(1/m),  phi = arg(-b/a),
 * k = 0..m-1, each formed at wp + 32 bits from MPFR's correctly rounded
 * root and sin/cos -- relative error a few 2^-(wp+32), so certified to any
 * target below wp.  For real a, b the angle is pi t / m with an integer t
 * (t = 2k, or 2k + 1 when -b/a < 0), and a root on an axis (t = 0 or m:
 * real; 2t = m or 3m: imaginary) is set exactly there.  O(m) where an
 * iterative solver is O(m^2) a sweep (x^2000 - 3). */
static void nr_binomial_roots(const ncpx* a, const ncpx* b, int m, ncpx* out,
                              mpfr_prec_t wp) {
    mpfr_prec_t hp = wp + 32;
    ncpx q; ncpx_init(&q, hp);
    ncpx_div(&q, b, a, hp);
    ncpx_neg(&q, &q);                                   /* -b/a */
    mpfr_t R, phi, ang, sn, cs, pi;
    mpfr_inits2(hp, R, phi, ang, sn, cs, pi, (mpfr_ptr)0);
    ncpx_abs(R, &q);
    mpfr_rootn_ui(R, R, (unsigned long)m, MPFR_RNDN);
    mpfr_const_pi(pi, MPFR_RNDN);
    bool real_q = mpfr_zero_p(q.im) != 0;
    bool neg_q = real_q && mpfr_sgn(q.re) < 0;
    if (!real_q) ncpx_arg(phi, &q);
    for (int k = 0; k < m; k++) {
        if (real_q) {
            long t = 2L * k + (neg_q ? 1 : 0);          /* angle = pi t / m */
            if (t % m == 0) {                           /* on the real axis */
                mpfr_set(out[k].re, R, MPFR_RNDN);
                if ((t / m) % 2) mpfr_neg(out[k].re, out[k].re, MPFR_RNDN);
                mpfr_set_zero(out[k].im, 1);
                continue;
            }
            if ((2 * t) % m == 0) {                     /* imaginary axis */
                mpfr_set_zero(out[k].re, 1);
                mpfr_set(out[k].im, R, MPFR_RNDN);
                if (((2 * t) / m) % 4 == 3) mpfr_neg(out[k].im, out[k].im, MPFR_RNDN);
                continue;
            }
            mpfr_mul_si(ang, pi, t, MPFR_RNDN);
            mpfr_div_ui(ang, ang, (unsigned long)m, MPFR_RNDN);
        } else {
            mpfr_mul_si(ang, pi, 2L * k, MPFR_RNDN);
            mpfr_add(ang, ang, phi, MPFR_RNDN);
            mpfr_div_ui(ang, ang, (unsigned long)m, MPFR_RNDN);
        }
        mpfr_sin_cos(sn, cs, ang, MPFR_RNDN);
        mpfr_mul(out[k].re, R, cs, MPFR_RNDN);
        mpfr_mul(out[k].im, R, sn, MPFR_RNDN);
    }
    mpfr_clears(R, phi, ang, sn, cs, pi, (mpfr_ptr)0);
    ncpx_clear(&q);
}

/* Is p (deg >= 1) a binomial c_n x^n + c_lo x^lo?  Sets *lo. */
static bool nr_is_binomial(const NrPoly* p, int* lo) {
    int n = p->deg, l = -1;
    for (int k = 0; k < n; k++) {
        if (mpfr_zero_p(p->c[k].re) && mpfr_zero_p(p->c[k].im)) continue;
        if (l >= 0) return false;
        l = k;
    }
    if (l < 0) return false;
    *lo = l;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Engine dispatch with trailing-zero (x^m) deflation.
 *  `roots` is caller-owned, length p->deg, every cell ncpx_init'd at wp.
 *  `want_machine` selects the LAPACK companion fast path for an
 *  Automatic machine-precision request.
 * ------------------------------------------------------------------ */
static int nr_solve(const NrPoly* p, NrMethod method, int max_iter,
                    mpfr_prec_t wp, ncpx* roots, bool want_machine) {
    int d = p->deg;

    /* m = number of leading zero coefficients = multiplicity of the root 0. */
    int m = 0;
    {
        mpfr_t mag; mpfr_init2(mag, wp);
        for (; m < d; m++) {
            ncpx_abs(mag, &p->c[m]);
            if (!mpfr_zero_p(mag)) break;
        }
        mpfr_clear(mag);
    }

    /* Reduced polynomial shares the contiguous coefficient tail (no copy). */
    NrPoly r = *p;
    r.c = p->c + m;
    r.deg = d - m;

    int rc = 0;
    if (r.deg >= 1) {
        /* Automatic machine-precision request: LAPACK companion first
         * (numpy.roots), falling back to the MPFR engine on any refusal. */
        int done = 0, lo = 0;
        if (r.deg >= 2 && (method == NR_AUTO || method == NR_ABERTH)
            && nr_is_binomial(&r, &lo) && lo == 0) {
            nr_binomial_roots(&r.c[r.deg], &r.c[0], r.deg, roots, wp);
            done = 1;
        }
        if (!done && want_machine && (method == NR_AUTO || method == NR_COMPANION)) {
            if (nr_companion_machine(&r, roots, wp) == 0) done = 1;
        }
        if (!done) {
            switch (method) {
                case NR_AUTO:
                case NR_ABERTH:
                    rc = nr_aberth(&r, roots, max_iter, wp);
                    break;
                case NR_COMPANION:
                    rc = nr_companion(&r, roots, wp);
                    break;
                case NR_JT:
                    rc = nr_jenkinstraub(&r, roots, max_iter, wp);
                    break;
            }
        }
    }
    if (rc != 0) return rc;

    /* Append m exact-zero roots. */
    for (int i = r.deg; i < d; i++) ncpx_set_ui(&roots[i], 0);
    return 0;
}

/* ------------------------------------------------------------------ *
 *  Exact (integer-coefficient) path: squarefree decomposition so that
 *  multiple roots are solved as well-conditioned squarefree factors with
 *  known multiplicity, instead of as a catastrophically ill-conditioned
 *  high-degree polynomial (e.g. (x^2-2)^30).
 * ------------------------------------------------------------------ */

/* p'(x) as a ZUPoly (zupoly_derivative is not public). */
static ZUPoly* nr_zupoly_derivative(const ZUPoly* p) {
    if (p->deg <= 0) return zupoly_new(1);
    ZUPoly* q = zupoly_new(p->deg);
    mpz_t c; mpz_init(c);
    for (int i = 1; i <= p->deg; i++) {
        mpz_mul_ui(c, *zupoly_getcoef(p, i), (unsigned long)i);
        zupoly_setcoef(q, i - 1, c);
    }
    mpz_clear(c);
    return q;
}

/* Yun squarefree decomposition: p = prod fac[k]^mult[k] with each fac[k]
 * squarefree and pairwise coprime.  Returns 0 and fills the facs, mults and nf
 * outputs on success (caller frees each fac with zupoly_free, then the arrays);
 * returns -1 on any inexact division (caller falls back to the numeric path). */
static int nr_yun(const ZUPoly* p, ZUPoly*** facs_out, int** mults_out, int* nf_out) {
#ifdef USE_FLINT
    /* FLINT's squarefree factorisation (modular gcds): the subresultant PRS
     * below is quadratic in the degree on coefficients that grow to
     * O(n * bits) — minutes at degree 1000 with 8000-bit coefficients. */
    {
        fmpz_poly_t f; fmpz_poly_init(f);
        fmpz_t t; fmpz_init(t);
        for (int i = 0; i <= p->deg; i++) {
            fmpz_set_mpz(t, *zupoly_getcoef(p, i));
            fmpz_poly_set_coeff_fmpz(f, i, t);
        }
        fmpz_poly_factor_t fac; fmpz_poly_factor_init(fac);
        fmpz_poly_factor_squarefree(fac, f);
        int nf = (int)fac->num;
        ZUPoly** facs = (ZUPoly**)malloc(sizeof(ZUPoly*) * (size_t)(nf ? nf : 1));
        int* mults = (int*)malloc(sizeof(int) * (size_t)(nf ? nf : 1));
        mpz_t m; mpz_init(m);
        for (int k = 0; k < nf; k++) {
            const fmpz_poly_struct* g = fac->p + k;
            int dg = (int)fmpz_poly_degree(g);
            facs[k] = zupoly_new(dg + 1);
            for (int i = 0; i <= dg; i++) {
                fmpz_poly_get_coeff_fmpz(t, g, i);
                fmpz_get_mpz(m, t);
                zupoly_setcoef(facs[k], i, m);
            }
            zupoly_normalize(facs[k]);
            mults[k] = (int)fac->exp[k];
        }
        mpz_clear(m);
        fmpz_poly_factor_clear(fac);
        fmpz_clear(t);
        fmpz_poly_clear(f);
        *facs_out = facs; *mults_out = mults; *nf_out = nf;
        return 0;
    }
#endif
    ZUPoly* fp = nr_zupoly_derivative(p);
    ZUPoly* g  = zupoly_gcd(p, fp);
    zupoly_free(fp);
    ZUPoly* w = zupoly_divexact(p, g);
    if (!w) { zupoly_free(g); return -1; }
    ZUPoly* y = g;   /* ownership moves to y */

    int cap = 8, nf = 0;
    ZUPoly** facs = (ZUPoly**)malloc(sizeof(ZUPoly*) * (size_t)cap);
    int* mults = (int*)malloc(sizeof(int) * (size_t)cap);
    int rc = 0, i = 1;
    while (w->deg > 0) {
        ZUPoly* z  = zupoly_gcd(w, y);
        ZUPoly* fi = zupoly_divexact(w, z);
        ZUPoly* ny = zupoly_divexact(y, z);
        if (!fi || !ny) { zupoly_free(z); zupoly_free(fi); zupoly_free(ny); rc = -1; break; }
        if (fi->deg > 0) {
            if (nf == cap) { cap *= 2; facs = realloc(facs, sizeof(ZUPoly*) * (size_t)cap); mults = realloc(mults, sizeof(int) * (size_t)cap); }
            facs[nf] = zupoly_copy(fi); mults[nf] = i; nf++;
        }
        zupoly_free(fi);
        zupoly_free(w); w = z;
        zupoly_free(y); y = ny;
        i++;
        if (i > p->deg + 2) break;   /* safety */
    }
    zupoly_free(w); zupoly_free(y);
    if (rc != 0) { for (int k = 0; k < nf; k++) zupoly_free(facs[k]); free(facs); free(mults); return -1; }
    *facs_out = facs; *mults_out = mults; *nf_out = nf;
    return 0;
}

/* Convert an integer ZUPoly to a (real) NrPoly at working precision. */
static NrPoly* nr_zupoly_to_nrpoly(const ZUPoly* z, mpfr_prec_t wp) {
    NrPoly* p = (NrPoly*)malloc(sizeof(NrPoly));
    p->deg = z->deg; p->prec = wp; p->is_real = 1;
    p->c = (ncpx*)malloc(sizeof(ncpx) * (size_t)(z->deg + 1));
    for (int i = 0; i <= z->deg; i++) {
        ncpx_init(&p->c[i], wp);
        mpfr_set_z(p->c[i].re, *zupoly_getcoef(z, i), MPFR_RNDN);
        mpfr_set_zero(p->c[i].im, 1);
    }
    return p;
}

/* Solve an exact polynomial via squarefree decomposition.  Fills roots[0..d-1]
 * (d = zp->deg) with each squarefree factor's roots repeated by multiplicity.
 *
 * With Method Automatic / "Aberth" each squarefree factor goes to the
 * adaptive-precision engine (nroots_adaptive.c), which certifies every root to
 * target_bits against the exact coefficients however badly the monomial
 * expansion cancels; *uncertified receives the number of roots it could not
 * certify (best values are still returned) and *certified is false when any
 * factor fell back to a fixed-precision engine (other methods, or a decline).
 * Returns 0 on success, -1 to request the numeric fallback. */
/* The roots of an exact integer quadratic a x^2 + b x + c (c != 0), in closed
 * form. The discriminant D = b^2 - 4 a c is exact (mpz); its square root is
 * taken at wp + 64 bits and the roots formed without cancellation -- q =
 * -(b + sgn(b) Sqrt[D])/2, x1 = q/a, x2 = c/q for D > 0; -b/(2a) +- i
 * Sqrt[-D]/(2a) for D < 0; the double root -b/(2a) for D = 0 -- so each has a
 * relative error of a few 2^-(wp+64) before its rounding to wp bits: certified
 * to target_bits (< wp) by construction. This is the common case of a
 * machine-coefficient quadratic (a circle-line intersection per photon
 * bounce), whose exact path otherwise ran FLINT's squarefree factorisation and
 * the adaptive Aberth engine for two roots. */
static void nr_quadratic_exact(const ZUPoly* zp, mpfr_prec_t wp, ncpx* roots) {
    const mpz_t* c = (const mpz_t*)zp->c;
    mpfr_prec_t hp = wp + 64;
    mpz_t D;
    mpz_init(D);
    mpz_mul(D, c[1], c[1]);
    mpz_submul(D, c[2], c[0]);
    mpz_submul(D, c[2], c[0]);
    mpz_submul(D, c[2], c[0]);
    mpz_submul(D, c[2], c[0]);                  /* D = b^2 - 4 a c, exact */
    mpfr_t s, t, u;
    mpfr_inits2(hp, s, t, u, (mpfr_ptr)0);
    int sg = mpz_sgn(D);
    if (sg >= 0) {
        mpfr_set_z(s, D, MPFR_RNDN);
        mpfr_sqrt(s, s, MPFR_RNDN);
        /* q = -(b + sgn(b) s) / 2 */
        mpfr_set_z(t, c[1], MPFR_RNDN);
        if (mpz_sgn(c[1]) < 0) mpfr_sub(t, t, s, MPFR_RNDN);
        else                   mpfr_add(t, t, s, MPFR_RNDN);
        mpfr_div_si(t, t, -2, MPFR_RNDN);       /* t = q (nonzero: c != 0) */
        mpfr_set_z(u, c[2], MPFR_RNDN);
        mpfr_div(u, t, u, MPFR_RNDN);           /* q / a */
        mpfr_set(roots[0].re, u, MPFR_RNDN);
        mpfr_set_zero(roots[0].im, 1);
        if (sg == 0) {
            mpfr_set(roots[1].re, u, MPFR_RNDN); /* the double root -b/(2a) */
        } else {
            mpfr_set_z(u, c[0], MPFR_RNDN);
            mpfr_div(u, u, t, MPFR_RNDN);       /* c / q */
            mpfr_set(roots[1].re, u, MPFR_RNDN);
        }
        mpfr_set_zero(roots[1].im, 1);
    } else {
        mpz_neg(D, D);
        mpfr_set_z(s, D, MPFR_RNDN);
        mpfr_sqrt(s, s, MPFR_RNDN);
        mpfr_set_z(u, c[2], MPFR_RNDN);
        mpfr_mul_2ui(u, u, 1, MPFR_RNDN);       /* 2a, exact */
        mpfr_div(s, s, u, MPFR_RNDN);           /* Sqrt[-D] / (2a) */
        mpfr_set_z(t, c[1], MPFR_RNDN);
        mpfr_div(t, t, u, MPFR_RNDN);
        mpfr_neg(t, t, MPFR_RNDN);              /* -b / (2a) */
        mpfr_set(roots[0].re, t, MPFR_RNDN);
        mpfr_set(roots[0].im, s, MPFR_RNDN);
        mpfr_set(roots[1].re, t, MPFR_RNDN);
        mpfr_neg(roots[1].im, s, MPFR_RNDN);
    }
    mpfr_clears(s, t, u, (mpfr_ptr)0);
    mpz_clear(D);
}

static int nr_solve_exact(const ZUPoly* zp, NrMethod method, int max_iter,
                          mpfr_prec_t wp, long target_bits, ncpx* roots,
                          bool want_machine, int* uncertified, bool* certified) {
    int d = zp->deg;
    if (d == 2 && (method == NR_AUTO || method == NR_ABERTH) && mpz_sgn(zp->c[0]) != 0) {
        *uncertified = 0;
        *certified = true;
        nr_quadratic_exact(zp, wp, roots);
        return 0;
    }
    ZUPoly** facs = NULL; int* mults = NULL; int nf = 0;
    *uncertified = 0;
    *certified = true;
    if (nr_yun(zp, &facs, &mults, &nf) != 0) return -1;

    int fill = 0, rc = 0;
    for (int k = 0; k < nf && rc == 0; k++) {
        int di = facs[k]->deg;
        if (di <= 0) continue;
        ncpx* fr = (ncpx*)malloc(sizeof(ncpx) * (size_t)di);
        for (int j = 0; j < di; j++) ncpx_init(&fr[j], wp);
        int frc = -1;
        if (method == NR_AUTO || method == NR_ABERTH) {
            /* Exact zero roots (a squarefree factor has at most one). */
            int z0 = 0;
            while (z0 < di && mpz_sgn(facs[k]->c[z0]) == 0) z0++;
            int unc = 0;
            int nz = 0;     /* nonzero coefficients above c_z0 */
            for (int j = z0 + 1; j <= di && nz < 2; j++)
                if (mpz_sgn(facs[k]->c[j]) != 0) nz++;
            if (di - z0 >= 2 && nz == 1) {
                /* a x^m + b: closed form (squarefree, so z0 <= 1). */
                ncpx a, b;
                ncpx_init(&a, wp); ncpx_init(&b, wp);
                mpfr_set_z(a.re, facs[k]->c[di], MPFR_RNDN);
                mpfr_set_z(b.re, facs[k]->c[z0], MPFR_RNDN);
                mpfr_set_zero(a.im, 1); mpfr_set_zero(b.im, 1);
                nr_binomial_roots(&a, &b, di - z0, fr, wp);
                ncpx_clear(&a); ncpx_clear(&b);
                frc = 0;
            } else
            frc = (di - z0 >= 1)
                ? nr_aberth_exact((const mpz_t*)(facs[k]->c + z0), NULL, di - z0,
                                  target_bits, fr, wp, &unc)
                : 0;
            if (frc == 0) {
                for (int j = di - z0; j < di; j++) ncpx_set_ui(&fr[j], 0);
                *uncertified += unc;
            }
        }
        if (frc != 0 && nr_poll_stopped()) frc = -1;      /* timed out: no fallback */
        else if (frc != 0) {
            *certified = false;
            NrPoly* fp = nr_zupoly_to_nrpoly(facs[k], wp);
            frc = nr_solve(fp, method, max_iter, wp, fr, want_machine);
            nr_poly_free(fp);
        }
        if (frc == 0) {
            for (int j = 0; j < di; j++)
                for (int m = 0; m < mults[k]; m++)
                    if (fill < d) ncpx_set(&roots[fill++], &fr[j]);
        } else rc = -1;
        for (int j = 0; j < di; j++) ncpx_clear(&fr[j]);
        free(fr);
    }
    for (int k = 0; k < nf; k++) zupoly_free(facs[k]);
    free(facs); free(mults);
    if (rc == 0 && fill != d) rc = -1;
    return rc;
}

/* ------------------------------------------------------------------ *
 *  Complex (Gaussian-integer) coefficients
 *
 *  The adaptive engine runs on c_k = re_k + i im_k directly (complex
 *  double / double-double / MPFR evaluation, the same certification).  Its
 *  certificates assume simple roots, so the polynomial is first shown
 *  squarefree modulo a prime P = 1 (mod 4), where i maps to a square root of
 *  -1: reduction Z[i] -> F_P is a ring map that keeps the degree, so a
 *  squarefree image means a nonzero discriminant over Q(i).  A polynomial
 *  that fails the test at three primes is decomposed over Q(i) (FLINT's
 *  generic squarefree factorisation over the number field Q(i)); without
 *  FLINT it goes to the fixed-precision engines.
 * ------------------------------------------------------------------ */

static uint64_t nr_powmod(uint64_t b, uint64_t e, uint64_t P) {
    uint64_t r = 1;
    b %= P;
    while (e) {
        if (e & 1) r = r * b % P;      /* operands < 2^31: no overflow */
        b = b * b % P;
        e >>= 1;
    }
    return r;
}

/* A square root of -1 modulo the prime P = 1 (mod 4): c^((P-1)/4) for the
 * first quadratic non-residue c. */
static uint64_t nr_sqrtm1(uint64_t P) {
    for (uint64_t c = 2;; c++)
        if (nr_powmod(c, (P - 1) / 2, P) == P - 1) return nr_powmod(c, (P - 1) / 4, P);
}

#ifndef USE_FLINT
/* Degree of gcd(a, b) over F_P (a, b reduced, destroyed). */
static int nr_gcd_degree_modp(uint64_t* a, int da, uint64_t* b, int db, uint64_t P) {
    while (da >= 0 && a[da] == 0) da--;
    while (db >= 0 && b[db] == 0) db--;
    while (db >= 0) {
        /* a <- a mod b */
        uint64_t inv = nr_powmod(b[db], P - 2, P);
        if (nr_poll(4.0 * (double)da * (double)(db + 1))) return 1;   /* timed out */
        while (da >= db) {
            uint64_t q = a[da] * inv % P;
            for (int j = 0; j <= db; j++)
                a[da - db + j] = (a[da - db + j] + (P - q) * b[j]) % P;
            while (da >= 0 && a[da] == 0) da--;
        }
        uint64_t* t = a; a = b; b = t;
        int td = da; da = db; db = td;
    }
    return da;
}
#endif

/* Is sum (re_k + i im_k) x^k (degree n >= 1) squarefree over Q(i)?  1 if
 * shown so modulo one of three primes; 0 otherwise (not squarefree, or three
 * unlucky primes -- either way the caller decomposes). */
static int nr_gauss_squarefree(const mpz_t* re, const mpz_t* im, int n) {
    static const uint64_t primes[3] = { UINT64_C(2147483629), UINT64_C(2147483549),
                                        UINT64_C(2147483497) };
    int result = 0;
    uint64_t* f = (uint64_t*)malloc(sizeof(uint64_t) * (size_t)(n + 1));
    uint64_t* g = (uint64_t*)malloc(sizeof(uint64_t) * (size_t)(n + 1));
    for (int pi = 0; pi < 3 && !result; pi++) {
        uint64_t P = primes[pi], sq = nr_sqrtm1(P);   /* i mod P */
        for (int k = 0; k <= n; k++) {
            uint64_t a = mpz_fdiv_ui(re[k], (unsigned long)P);
            uint64_t b = mpz_fdiv_ui(im[k], (unsigned long)P);
            f[k] = (a + b * sq % P) % P;
        }
        if (f[n] == 0) continue;
        for (int k = 0; k < n; k++) g[k] = (uint64_t)(k + 1) % P * f[k + 1] % P;
#ifdef USE_FLINT
        nmod_poly_t A, B, G;
        nmod_poly_init(A, (mp_limb_t)P); nmod_poly_init(B, (mp_limb_t)P); nmod_poly_init(G, (mp_limb_t)P);
        for (int k = 0; k <= n; k++) nmod_poly_set_coeff_ui(A, k, (ulong)f[k]);
        for (int k = 0; k < n; k++) nmod_poly_set_coeff_ui(B, k, (ulong)g[k]);
        nmod_poly_gcd(G, A, B);
        if (nmod_poly_degree(G) == 0) result = 1;
        nmod_poly_clear(A); nmod_poly_clear(B); nmod_poly_clear(G);
#else
        if (nr_gcd_degree_modp(f, n, g, n - 1, P) == 0) result = 1;
#endif
    }
    free(f); free(g);
    return result;
}

/* Roots of a squarefree Gaussian-integer polynomial (degree n >= 1, leading
 * coefficient nonzero): zero roots, a binomial in closed form, otherwise the
 * adaptive engine.  0 or -1 (engine decline). */
static int nr_gauss_solve_sqfree(const mpz_t* re, const mpz_t* im, int n, long target_bits,
                                 mpfr_prec_t wp, ncpx* roots, int* unc) {
    int z0 = 0;
    while (z0 < n && mpz_sgn(re[z0]) == 0 && mpz_sgn(im[z0]) == 0) z0++;
    for (int i = n - z0; i < n; i++) ncpx_set_ui(&roots[i], 0);
    int m = n - z0, nz = 0;
    if (m == 0) return 0;
    for (int k = z0 + 1; k < n; k++) if (mpz_sgn(re[k]) || mpz_sgn(im[k])) nz++;
    if (nz == 0) {
        ncpx a, b;
        ncpx_init(&a, wp); ncpx_init(&b, wp);
        mpfr_set_z(a.re, re[n], MPFR_RNDN); mpfr_set_z(a.im, im[n], MPFR_RNDN);
        mpfr_set_z(b.re, re[z0], MPFR_RNDN); mpfr_set_z(b.im, im[z0], MPFR_RNDN);
        nr_binomial_roots(&a, &b, m, roots, wp);
        ncpx_clear(&a); ncpx_clear(&b);
        return 0;
    }
    int u = 0;
    int rc = nr_aberth_exact((const mpz_t*)(re + z0), (const mpz_t*)(im + z0), m,
                             target_bits, roots, wp, &u);
    *unc += u;
    return rc;
}

#ifdef USE_FLINT
/* Squarefree decomposition over Q(i): fills the factors (Gaussian integers,
 * denominators cleared) and multiplicities.  -1 when FLINT declines. */
static int nr_gauss_sqfree_decompose(const mpz_t* re, const mpz_t* im, int n,
                                     NrGauss*** facs_out, int** mults_out, int* nf_out) {
    fmpq_poly_t mod, q;
    fmpq_poly_init(mod); fmpq_poly_init(q);
    fmpq_poly_set_coeff_si(mod, 2, 1); fmpq_poly_set_coeff_si(mod, 0, 1);   /* X^2 + 1 */
    /* The context owns its number field (gr_ctx_clear frees it); its data
     * slot is the nf_struct pointer. */
    gr_ctx_t ctx; gr_ctx_init_nf(ctx, mod);
    nf_struct* nf = (nf_struct*)gr_ctx_data_as_ptr(ctx);
    gr_poly_t F; gr_poly_init(F, ctx);
    nf_elem_t e; nf_elem_init(e, nf);
    fmpz_t fz; fmpz_init(fz);
    fmpq_t fq; fmpq_init(fq);
    int status = GR_SUCCESS;
    for (int k = 0; k <= n; k++) {
        fmpq_poly_zero(q);
        fmpz_set_mpz(fz, re[k]); fmpq_poly_set_coeff_fmpz(q, 0, fz);
        fmpz_set_mpz(fz, im[k]); fmpq_poly_set_coeff_fmpz(q, 1, fz);
        nf_elem_set_fmpq_poly(e, q, nf);
        status |= gr_poly_set_coeff_scalar(F, k, e, ctx);
    }
    /* Yun's algorithm from gcd / derivative / division alone.  The vector
     * types of gr_poly_factor_squarefree changed between FLINT 3 releases
     * (gr_vec_t before 3.5, gr_poly_vec_t / fmpz_vec_t after; the Linux CI
     * ships 3.0.1 and 3.4.0), while these primitives have one signature in
     * every 3.x -- the same remedy as ac_nf_factor (issue #144).  With f
     * monic: b = gcd(f, f'), c = f/b, d = f'/b; repeatedly d <- d - c',
     * a = gcd(c, d) is the factor of multiplicity i, c <- c/a, d <- d/a. */
    int cap = n > 0 ? n : 1, nyun = 0;
    gr_poly_struct* yfac = (gr_poly_struct*)malloc(sizeof(gr_poly_struct) * (size_t)cap);
    int* ymult = (int*)malloc(sizeof(int) * (size_t)cap);
    {
        gr_poly_t f, df, b, c, d, a, t, dc;
        gr_poly_init(f, ctx); gr_poly_init(df, ctx); gr_poly_init(b, ctx); gr_poly_init(c, ctx);
        gr_poly_init(d, ctx); gr_poly_init(a, ctx); gr_poly_init(t, ctx); gr_poly_init(dc, ctx);
        status |= gr_poly_make_monic(f, F, ctx);
        status |= gr_poly_derivative(df, f, ctx);
        status |= gr_poly_gcd(b, f, df, ctx);
        status |= gr_poly_make_monic(b, b, ctx);
        status |= gr_poly_div(c, f, b, ctx);
        status |= gr_poly_div(d, df, b, ctx);
        for (int i = 1; status == GR_SUCCESS && gr_poly_length(c, ctx) > 1 && i <= n; i++) {
            status |= gr_poly_derivative(dc, c, ctx);
            status |= gr_poly_sub(d, d, dc, ctx);
            status |= gr_poly_gcd(a, c, d, ctx);
            status |= gr_poly_make_monic(a, a, ctx);
            if (status != GR_SUCCESS) break;
            if (gr_poly_length(a, ctx) > 1 && nyun < cap) {
                gr_poly_init(yfac + nyun, ctx);
                status |= gr_poly_set(yfac + nyun, a, ctx);
                ymult[nyun++] = i;
            }
            status |= gr_poly_div(t, c, a, ctx);
            gr_poly_swap(c, t, ctx);
            status |= gr_poly_div(t, d, a, ctx);
            gr_poly_swap(d, t, ctx);
        }
        gr_poly_clear(f, ctx); gr_poly_clear(df, ctx); gr_poly_clear(b, ctx); gr_poly_clear(c, ctx);
        gr_poly_clear(d, ctx); gr_poly_clear(a, ctx); gr_poly_clear(t, ctx); gr_poly_clear(dc, ctx);
    }
    int rc = -1;
    if (status == GR_SUCCESS) {
        int nfac = nyun;
        NrGauss** facs = (NrGauss**)malloc(sizeof(NrGauss*) * (size_t)(nfac ? nfac : 1));
        int* mults = (int*)malloc(sizeof(int) * (size_t)(nfac ? nfac : 1));
        mpz_t L, num, den, f;
        mpz_init(L); mpz_init(num); mpz_init(den); mpz_init(f);
        for (int i = 0; i < nfac; i++) {
            gr_poly_struct* P = yfac + i;
            int dg = (int)gr_poly_length(P, ctx) - 1;
            NrGauss* G = (NrGauss*)malloc(sizeof(NrGauss));
            G->d = dg;
            G->re = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)(dg + 1));
            G->im = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)(dg + 1));
            /* two passes: the lcm of the denominators, then the numerators */
            mpz_set_ui(L, 1);
            for (int pass = 0; pass < 2; pass++)
                for (int k = 0; k <= dg; k++) {
                    status |= gr_poly_get_coeff_scalar(e, P, k, ctx);
                    nf_elem_get_fmpq_poly(q, e, nf);
                    for (int part = 0; part < 2; part++) {
                        fmpq_poly_get_coeff_fmpq(fq, q, part);
                        fmpz_get_mpz(num, fmpq_numref(fq));
                        fmpz_get_mpz(den, fmpq_denref(fq));
                        if (pass == 0) { mpz_lcm(L, L, den); continue; }
                        mpz_divexact(f, L, den);
                        mpz_t* dst = part ? &G->im[k] : &G->re[k];
                        mpz_init(*dst);
                        mpz_mul(*dst, num, f);
                    }
                }
            facs[i] = G;
            mults[i] = ymult[i];
        }
        mpz_clear(L); mpz_clear(num); mpz_clear(den); mpz_clear(f);
        *facs_out = facs; *mults_out = mults; *nf_out = nfac;
        rc = 0;
    }
    for (int i = 0; i < nyun; i++) gr_poly_clear(yfac + i, ctx);
    free(yfac); free(ymult);
    fmpq_clear(fq); fmpz_clear(fz);
    nf_elem_clear(e, nf);
    gr_poly_clear(F, ctx);
    gr_ctx_clear(ctx);
    fmpq_poly_clear(mod); fmpq_poly_clear(q);
    return rc;
}
#endif

/* Exact complex coefficients.  A polynomial that is real up to a unit
 * (c_k conj(c_m) real for every k, c_m the first nonzero coefficient:
 * purely imaginary coefficients, (1 + 2 I) times a real polynomial) is
 * solved as the real polynomial sum Re(c_k conj c_m) x^k -- the same roots,
 * by the real path, conjugate pairs exact (*is_real = 1).  Otherwise the
 * squarefree factors go to the complex adaptive engine.  Returns 0, or -1
 * for the fixed-precision fallback. */
static int nr_solve_gauss(const NrGauss* g, NrMethod method, int max_iter, mpfr_prec_t wp,
                          long target_bits, ncpx* roots, bool want_machine,
                          int* uncertified, bool* certified, int* is_real) {
    int d = g->d;
    *uncertified = 0; *certified = true; *is_real = 0;
    if (!(method == NR_AUTO || method == NR_ABERTH) || d < 1) return -1;
    int m0 = 0;
    while (m0 <= d && mpz_sgn(g->re[m0]) == 0 && mpz_sgn(g->im[m0]) == 0) m0++;
    if (m0 > d || (mpz_sgn(g->re[d]) == 0 && mpz_sgn(g->im[d]) == 0)) return -1;
    bool prop = true;
    mpz_t a, b;
    mpz_init(a); mpz_init(b);
    for (int k = m0; k <= d && prop; k++) {
        mpz_mul(a, g->im[k], g->re[m0]);
        mpz_mul(b, g->re[k], g->im[m0]);
        if (mpz_cmp(a, b) != 0) prop = false;     /* Im(c_k conj c_m) != 0 */
    }
    if (prop) {
        ZUPoly* z = zupoly_new(d + 1);
        for (int k = 0; k <= d; k++) {
            mpz_mul(a, g->re[k], g->re[m0]);
            mpz_addmul(a, g->im[k], g->im[m0]);
            zupoly_setcoef(z, k, a);
        }
        zupoly_normalize(z);
        mpz_clear(a); mpz_clear(b);
        int rc = (d >= 2) ? nr_solve_exact(z, method, max_iter, wp, target_bits, roots,
                                           want_machine, uncertified, certified)
                          : -1;
        if (d == 1) {
            /* -c_0/c_1, real */
            mpfr_t t; mpfr_init2(t, wp + 64);
            mpfr_set_z(roots[0].re, *zupoly_getcoef(z, 0), MPFR_RNDN);
            mpfr_set_z(t, *zupoly_getcoef(z, 1), MPFR_RNDN);
            mpfr_div(roots[0].re, roots[0].re, t, MPFR_RNDN);
            mpfr_neg(roots[0].re, roots[0].re, MPFR_RNDN);
            mpfr_set_zero(roots[0].im, 1);
            mpfr_clear(t);
            rc = 0;
        }
        zupoly_free(z);
        if (rc == 0) *is_real = 1;
        return rc;
    }
    mpz_clear(a); mpz_clear(b);
    if (nr_gauss_squarefree(g->re, g->im, d) && !nr_poll_stopped())
        return nr_gauss_solve_sqfree((const mpz_t*)g->re, (const mpz_t*)g->im, d,
                                     target_bits, wp, roots, uncertified);
    if (nr_poll_stopped()) return -1;
#ifdef USE_FLINT
    NrGauss** facs = NULL; int* mults = NULL; int nf = 0;
    if (nr_gauss_sqfree_decompose((const mpz_t*)g->re, (const mpz_t*)g->im, d,
                                  &facs, &mults, &nf) != 0)
        return -1;
    int fill = 0, rc = 0;
    for (int k = 0; k < nf && rc == 0; k++) {
        int di = facs[k]->d;
        if (di <= 0) continue;
        ncpx* fr = (ncpx*)malloc(sizeof(ncpx) * (size_t)di);
        for (int j = 0; j < di; j++) ncpx_init(&fr[j], wp);
        rc = nr_gauss_solve_sqfree((const mpz_t*)facs[k]->re, (const mpz_t*)facs[k]->im, di,
                                   target_bits, wp, fr, uncertified);
        if (rc == 0)
            for (int j = 0; j < di; j++)
                for (int r = 0; r < mults[k]; r++)
                    if (fill < d) ncpx_set(&roots[fill++], &fr[j]);
        for (int j = 0; j < di; j++) ncpx_clear(&fr[j]);
        free(fr);
    }
    for (int k = 0; k < nf; k++) nr_gauss_free(facs[k]);
    free(facs); free(mults);
    if (rc == 0 && fill != d) rc = -1;
    return rc;
#else
    return -1;
#endif
}

/* ------------------------------------------------------------------ *
 *  Post-processing: chop, canonical sort, multiplicity clustering
 * ------------------------------------------------------------------ */

/* Canonical ordering, mirroring root_numeric.c (nr_sort_cmp below):
 *  reals (ascending), then complex by Re ascending, |Im| ascending,
 *  more-negative Im first. */

/* |a - b| <= tol * max(floor, |a|) ?  `floor` is the polynomial's root scale
 * (nr_root_floor); NULL means 1, the scale-free floor. */
static bool nr_close_scaled(const ncpx* a, const ncpx* b, const mpfr_t tol,
                            mpfr_srcptr floor, mpfr_prec_t wp) {
    ncpx diff; ncpx_init(&diff, wp);
    mpfr_t dm, am, bound;
    mpfr_init2(dm, wp); mpfr_init2(am, wp); mpfr_init2(bound, wp);
    ncpx_sub(&diff, a, b);
    ncpx_abs(dm, &diff);
    ncpx_abs(am, a);
    if (floor) mpfr_set(bound, floor, MPFR_RNDN);
    else mpfr_set_ui(bound, 1, MPFR_RNDN);
    if (mpfr_cmp(am, bound) > 0) mpfr_set(bound, am, MPFR_RNDN);
    mpfr_mul(bound, bound, tol, MPFR_RNDN);
    bool ok = mpfr_cmp(dm, bound) <= 0;
    ncpx_clear(&diff);
    mpfr_clear(dm); mpfr_clear(am); mpfr_clear(bound);
    return ok;
}

static bool nr_close(const ncpx* a, const ncpx* b, const mpfr_t tol,
                     mpfr_prec_t wp) {
    return nr_close_scaled(a, b, tol, NULL, wp);
}

/* NRoots#1: the root scale below which a "relative" window turns absolute.
 * Cauchy's lower bound: every nonzero root z of  sum c_k x^k  satisfies
 *     |z| >= |c_lo| / (|c_lo| + max_{k > lo} |c_k|),
 * c_lo the lowest nonzero coefficient.  A fixed floor of 1 made the chopping,
 * clustering and conjugate-pairing windows absolute for |z| < 1, so the
 * distinct roots +-1e-10 of 10^20 x^2 - 1 merged into 0.  The bound is <= 1,
 * so it only ever tightens those windows; a monomial keeps 1. */
static void nr_root_floor(mpfr_t out, const NrPoly* p, mpfr_prec_t wp) {
    mpfr_t a, m, clo;
    mpfr_init2(a, wp); mpfr_init2(m, wp); mpfr_init2(clo, wp);
    mpfr_set_ui(out, 1, MPFR_RNDN);
    int lo = -1;
    for (int k = 0; k <= p->deg; k++) {
        ncpx_abs(a, &p->c[k]);
        if (!mpfr_zero_p(a)) { lo = k; mpfr_set(clo, a, MPFR_RNDN); break; }
    }
    if (lo >= 0 && lo < p->deg) {
        mpfr_set_zero(m, 1);
        for (int k = lo + 1; k <= p->deg; k++) {
            ncpx_abs(a, &p->c[k]);
            if (mpfr_cmp(a, m) > 0) mpfr_set(m, a, MPFR_RNDN);
        }
        mpfr_add(m, m, clo, MPFR_RNDN);
        if (!mpfr_zero_p(m)) mpfr_div(out, clo, m, MPFR_RNDD);
        if (mpfr_cmp_ui(out, 1) > 0) mpfr_set_ui(out, 1, MPFR_RNDN);
    }
    mpfr_clear(a); mpfr_clear(m); mpfr_clear(clo);
}

/* The narrowest precision (bits) of an approximate number in `e`: 53 for a
 * machine real, the MPFR precision otherwise; 0 when `e` is exact. */
static long nr_input_bits(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return 53;
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
    if (e->type != EXPR_FUNCTION) return 0;
    long b = 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        long bi = nr_input_bits(e->data.function.args[i]);
        if (bi > 0 && (b == 0 || bi < b)) b = bi;
    }
    return b;
}

/* ------------------------------------------------------------------ *
 *  Pseudo-multiple roots of an inexact polynomial
 *
 *  A polynomial with approximate coefficients only determines its roots up
 *  to its backward error.  Taken at its exact (dyadic) value, the expansion
 *  of (x - 1.1)^5 has five distinct roots spread over a disc of radius
 *  ~eps^(1/5); within the coefficient uncertainty it IS (x - 1.1)^5, and the
 *  answer is the 5-fold root 1.1 -- the cluster mean, which unlike the
 *  individual roots is well conditioned (the sum of a cluster's roots is
 *  analytic in the coefficients).
 *
 *  A group of m roots is merged when (a) it is isolated -- every other root is
 *  more than 3 times the group's radius away -- and (b) the polynomial has an
 *  m-fold root at the group mean c within its backward error:
 *      |p^(k)(c)/k!| <= K eps  sum_j binom(j,k) |a_j| |c|^(j-k),  k < m,
 *  i.e. a coefficient perturbation of relative size K eps moves the first m
 *  Taylor coefficients at c to zero.  eps = 2^-b for the narrowest input
 *  precision b, and K = 2(n + 1) -- the backward error of evaluating a degree-n
 *  polynomial in that precision (gamma_2n), which also covers the few ulps an
 *  inexact Expand leaves in each coefficient.  Only ill-conditioned roots can
 *  be cluster members (a root of an m-cluster has relative condition at least
 *  ~(K eps)^(-1/2)), so groups are searched among those alone.
 * ------------------------------------------------------------------ */

/* log2 relative condition  A(|z|) / (|p'(z)| |z|),  A(r) = sum |a_k| r^k, of
 * every root, in double: the coefficients are normalised to max |a_k| = 1 and
 * p is evaluated forward for |z| <= 1, reversed (in 1/z) for |z| > 1, so no
 * term exceeds 1 and A stays above the smallest coefficient.  Returns false
 * (cond untouched) when the coefficient magnitudes span more than the double
 * exponent range. */
static bool nr_root_conds(const NrPoly* p, const ncpx* roots, int nr, double* cond) {
    int n = p->deg;
    long emax = LONG_MIN, emin = LONG_MAX;
    for (int k = 0; k <= n; k++) {
        if (!mpfr_zero_p(p->c[k].re)) {
            long e = (long)mpfr_get_exp(p->c[k].re);
            if (e > emax) emax = e;
            if (e < emin) emin = e;
        }
        if (!mpfr_zero_p(p->c[k].im)) {
            long e = (long)mpfr_get_exp(p->c[k].im);
            if (e > emax) emax = e;
            if (e < emin) emin = e;
        }
    }
    if (emax == LONG_MIN || emax - emin > 1000) return false;
    double* cr = (double*)malloc(sizeof(double) * (size_t)(n + 1));
    double* ci = (double*)malloc(sizeof(double) * (size_t)(n + 1));
    double* ca = (double*)malloc(sizeof(double) * (size_t)(n + 1));
    mpfr_t t; mpfr_init2(t, 53);
    for (int k = 0; k <= n; k++) {
        mpfr_mul_2si(t, p->c[k].re, -emax, MPFR_RNDN); cr[k] = mpfr_get_d(t, MPFR_RNDN);
        mpfr_mul_2si(t, p->c[k].im, -emax, MPFR_RNDN); ci[k] = mpfr_get_d(t, MPFR_RNDN);
        ca[k] = hypot(cr[k], ci[k]);
    }
    mpfr_clear(t);
    /* Lacunary polynomial: the estimate over the t nonzero terms only, each
     * term k c_k z^k as 2^(log2|k c_k| + k log2 r) e^(i (arg c_k + k theta)),
     * scaled by the largest term (an O(n^2) dense pass was most of NRoots'
     * time for a machine-coefficient x^10000 + 1.5 x^37 - 2).  A condition
     * estimate needs only a few correct digits; the angle k theta carries an
     * absolute error ~k 2^-53, far below that. */
    int nzc = 0;
    for (int k = 0; k <= n; k++) if (ca[k] != 0.0) nzc++;
    if (16 * nzc < n) {
        int* kk = (int*)malloc(sizeof(int) * (size_t)nzc);
        double* lc = (double*)malloc(sizeof(double) * (size_t)nzc);
        double* ac = (double*)malloc(sizeof(double) * (size_t)nzc);
        int m = 0;
        for (int k = 0; k <= n; k++)
            if (ca[k] != 0.0) { kk[m] = k; lc[m] = log2(ca[k]); ac[m] = atan2(ci[k], cr[k]); m++; }
        for (int i = 0; i < nr; i++) {
            if (nr_poll(40.0 * m)) { cond[i] = INFINITY; continue; }
            double zr = mpfr_get_d(roots[i].re, MPFR_RNDN);
            double zi = mpfr_get_d(roots[i].im, MPFR_RNDN);
            double r = hypot(zr, zi);
            if (r == 0.0 || !isfinite(r)) { cond[i] = INFINITY; continue; }
            double lr = log2(r), th = atan2(zi, zr), mx = -INFINITY;
            for (int q = 0; q < m; q++) {
                double v = lc[q] + (double)kk[q] * lr;
                if (v > mx) mx = v;
            }
            double A = 0.0, sr = 0.0, si = 0.0;
            for (int q = 0; q < m; q++) {
                double mag = exp2(lc[q] + (double)kk[q] * lr - mx);
                double ang = ac[q] + (double)kk[q] * th;
                A += mag;
                sr += (double)kk[q] * mag * cos(ang);
                si += (double)kk[q] * mag * sin(ang);
            }
            double num = hypot(sr, si);
            cond[i] = (num > 0.0) ? log2(A) - log2(num) : INFINITY;
        }
        free(kk); free(lc); free(ac);
        free(cr); free(ci); free(ca);
        return true;
    }
    for (int i = 0; i < nr; i++) {
        if (nr_poll(10.0 * n)) { cond[i] = INFINITY; continue; }
        double zr = mpfr_get_d(roots[i].re, MPFR_RNDN);
        double zi = mpfr_get_d(roots[i].im, MPFR_RNDN);
        double r = hypot(zr, zi);
        if (r == 0.0 || !isfinite(r)) { cond[i] = INFINITY; continue; }
        double sr, si, dr = 0.0, di = 0.0, A, num;
        if (r <= 1.0) {
            sr = cr[n]; si = ci[n]; A = ca[n];
            for (int k = n - 1; k >= 0; k--) {
                double tr = dr * zr - di * zi + sr, ti = dr * zi + di * zr + si;
                dr = tr; di = ti;
                tr = sr * zr - si * zi + cr[k]; ti = sr * zi + si * zr + ci[k];
                sr = tr; si = ti;
                A = A * r + ca[k];
            }
            num = hypot(dr, di) * r;
        } else {
            double wr = zr / (r * r), wi = -zi / (r * r), rw = 1.0 / r;
            sr = cr[0]; si = ci[0]; A = ca[0];
            for (int k = 1; k <= n; k++) {
                double tr = dr * wr - di * wi + sr, ti = dr * wi + di * wr + si;
                dr = tr; di = ti;
                tr = sr * wr - si * wi + cr[k]; ti = sr * wi + si * wr + ci[k];
                sr = tr; si = ti;
                A = A * rw + ca[k];
            }
            /* |p'(z)| |z| / A(|z|) = |n q - w q'| / A_rev(1/|z|). */
            double ur = (double)n * sr - (wr * dr - wi * di);
            double ui = (double)n * si - (wr * di + wi * dr);
            num = hypot(ur, ui);
        }
        cond[i] = (num > 0.0) ? log2(A) - log2(num) : INFINITY;
    }
    free(cr); free(ci); free(ca);
    return true;
}

/* Does p have an m-fold root at c within the relative coefficient
 * perturbation `keps`?  The first m Taylor coefficients at c, by m passes of
 * the in-place Taylor shift, against the same shift of |a_j| at |c|. */
static bool nr_pseudo_multiple(const NrPoly* p, const ncpx* c, int m, double keps,
                               mpfr_prec_t wp) {
    int n = p->deg;
    ncpx* b = (ncpx*)malloc(sizeof(ncpx) * (size_t)(n + 1));
    mpfr_t* ab = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(n + 1));
    for (int j = 0; j <= n; j++) {
        ncpx_init(&b[j], wp); ncpx_set(&b[j], &p->c[j]);
        mpfr_init2(ab[j], 64); ncpx_abs(ab[j], &p->c[j]);
    }
    ncpx t; ncpx_init(&t, wp);
    mpfr_t ca, mag, lim;
    mpfr_init2(ca, 64); mpfr_init2(mag, 64); mpfr_init2(lim, 64);
    ncpx_abs(ca, c);
    /* Rounding of the shift itself at wp, on top of the backward error. */
    double thr = keps + (double)(4 * (n + 1)) * ldexp(1.0, -(int)wp);
    bool ok = true;
    for (int k = 0; k < m && ok; k++) {
        for (int j = n - 1; j >= k; j--) {
            ncpx_mul(&t, c, &b[j + 1], wp);
            ncpx_add(&b[j], &b[j], &t);
            mpfr_fma(ab[j], ca, ab[j + 1], ab[j], MPFR_RNDU);
        }
        ncpx_abs(mag, &b[k]);
        mpfr_mul_d(lim, ab[k], thr, MPFR_RNDU);
        if (mpfr_cmp(mag, lim) > 0) ok = false;
    }
    for (int j = 0; j <= n; j++) { ncpx_clear(&b[j]); mpfr_clear(ab[j]); }
    free(b); free(ab);
    ncpx_clear(&t);
    mpfr_clear(ca); mpfr_clear(mag); mpfr_clear(lim);
    return ok;
}

typedef struct { double d; int j; } NrDist;
static int nr_dist_cmp(const void* a, const void* b) {
    double x = ((const NrDist*)a)->d, y = ((const NrDist*)b)->d;
    return (x > y) - (x < y);
}

/* Merge the pseudo-multiple root groups of an inexact polynomial (see the
 * block comment above): each group's members are set to its mean. */
static void nr_pseudo_cluster(const NrPoly* p, ncpx* roots, int* realf, int n,
                              int poly_is_real, long eps_bits, mpfr_srcptr rfloor,
                              mpfr_prec_t wp, long target_bits, double* gerr,
                              const double* cond, long* cbits) {
    if (n < 2 || eps_bits <= 0 || !cond) return;
    double keps = 2.0 * (double)(p->deg + 1) * ldexp(1.0, -(int)eps_bits);
    /* A member of an m-cluster (m >= 2) has condition >= ~(K eps)^(-1/2);
     * 4 bits of slack for the estimate. */
    double cthr = 0.5 * -log2(keps) - 4.0;
    int ncand = 0;
    for (int i = 0; i < n; i++) if (cond[i] >= cthr) ncand++;
    if (ncand < 2) return;

    double* dre = (double*)malloc(sizeof(double) * (size_t)n);
    double* dim = (double*)malloc(sizeof(double) * (size_t)n);
    for (int i = 0; i < n; i++) {
        dre[i] = mpfr_get_d(roots[i].re, MPFR_RNDN);
        dim[i] = mpfr_get_d(roots[i].im, MPFR_RNDN);
    }
    int* grouped = (int*)calloc((size_t)n, sizeof(int));
    NrDist* ds = (NrDist*)malloc(sizeof(NrDist) * (size_t)n);
    ncpx cen; ncpx_init(&cen, wp);
    mpfr_t chop, bound, are;
    mpfr_init2(chop, wp); mpfr_init2(bound, wp); mpfr_init2(are, wp);
    mpfr_set_ui(chop, 1, MPFR_RNDN);
    mpfr_div_2si(chop, chop, target_bits / 2, MPFR_RNDN);

    for (int i = 0; i < n; i++) {
        if (grouped[i] || cond[i] < cthr) continue;
        int nd = 0;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            ds[nd].d = hypot(dre[j] - dre[i], dim[j] - dim[i]);
            ds[nd].j = j; nd++;
        }
        qsort(ds, (size_t)nd, sizeof(NrDist), nr_dist_cmp);
        /* Group = i and its m-1 nearest neighbours, every one an ungrouped
         * candidate, isolated from the rest by a factor 3. */
        for (int m = 2; m <= n; m++) {
            int jl = ds[m - 2].j;
            if (grouped[jl] || cond[jl] < cthr) break;
            double rho = ds[m - 2].d;
            if (m - 1 < nd && !(ds[m - 1].d > 3.0 * rho)) continue;
            ncpx_set(&cen, &roots[i]);
            for (int q = 0; q < m - 1; q++) ncpx_add(&cen, &cen, &roots[ds[q].j]);
            mpfr_div_ui(cen.re, cen.re, (unsigned long)m, MPFR_RNDN);
            mpfr_div_ui(cen.im, cen.im, (unsigned long)m, MPFR_RNDN);
            if (!nr_pseudo_multiple(p, &cen, m, keps, wp)) continue;
            /* A real polynomial's cluster about a real point is conjugate
             * symmetric: its mean is real up to rounding. */
            int creal = 0;
            if (poly_is_real) {
                mpfr_abs(are, cen.re, MPFR_RNDN);
                mpfr_set(bound, rfloor, MPFR_RNDN);
                if (mpfr_cmp(are, bound) > 0) mpfr_set(bound, are, MPFR_RNDN);
                mpfr_mul(bound, bound, chop, MPFR_RNDN);
                mpfr_abs(are, cen.im, MPFR_RNDN);
                if (mpfr_cmp(are, bound) <= 0) { mpfr_set_zero(cen.im, 1); creal = 1; }
            }
            if (mpfr_zero_p(cen.im)) creal = 1;
            ncpx_set(&roots[i], &cen); realf[i] = creal; grouped[i] = 1;
            if (gerr) gerr[i] = 0.0;
            cbits[i] = target_bits / 2;
            for (int q = 0; q < m - 1; q++) {
                int j = ds[q].j;
                ncpx_set(&roots[j], &cen); realf[j] = creal; grouped[j] = 1;
                if (gerr) gerr[j] = 0.0;
                cbits[j] = target_bits / 2;
            }
            break;
        }
    }
    ncpx_clear(&cen);
    mpfr_clear(chop); mpfr_clear(bound); mpfr_clear(are);
    free(ds); free(grouped); free(dre); free(dim);
}

/* Canonical-order comparator for qsort over root references. */
typedef struct { ncpx z; int real; double ge, gt; } NrSortRec;
static int nr_sort_cmp(const void* a, const void* b) {
    const NrSortRec* x = (const NrSortRec*)a;
    const NrSortRec* y = (const NrSortRec*)b;
    if (x->real && !y->real) return -1;
    if (!x->real && y->real) return  1;
    int c = mpfr_cmp(x->z.re, y->z.re);
    if (c != 0) return c < 0 ? -1 : 1;
    if (x->real && y->real) return 0;
    c = mpfr_cmpabs(x->z.im, y->z.im);
    if (c != 0) return c < 0 ? -1 : 1;
    int sa = mpfr_sgn(x->z.im), sb = mpfr_sgn(y->z.im);
    return (sa > sb) - (sa < sb);
}

/* Window clustering modes for nr_postprocess. */
typedef enum {
    NR_CLUSTER_NONE = 0,  /* certified exact roots: multiplicities are exact  */
    NR_CLUSTER_WINDOW,    /* exact input, fixed-precision engine: sqrt(eps)   */
    NR_CLUSTER_PSEUDO     /* inexact input: pseudo-multiple groups            */
} NrClusterMode;

typedef struct { double re; int i; } NrReKey;
static int nr_rekey_cmp(const void* a, const void* b) {
    double x = ((const NrReKey*)a)->re, y = ((const NrReKey*)b)->re;
    if (x != y) return (x > y) - (x < y);
    return ((const NrReKey*)a)->i - ((const NrReKey*)b)->i;
}

static void nr_postprocess(ncpx* roots, int* realf, int n, int poly_is_real,
                           mpfr_srcptr rfloor, mpfr_prec_t wp, long target_bits,
                           NrClusterMode cmode, const NrPoly* p, long eps_bits,
                           double* gerr, double* gtol) {
    double rfloor_d = mpfr_get_d(rfloor, MPFR_RNDD);
    /* 1. Chop a component that is pure numerical noise relative to the other
     *    (for all polynomials): a near-real root prints as  a, a near-imaginary
     *    root as  b I, instead of carrying a 1e-30 partner.  realf records the
     *    real/complex split after chopping. */
    mpfr_t chop, scale, aim, are, bound;
    mpfr_init2(chop, wp); mpfr_init2(scale, wp);
    mpfr_init2(aim, wp); mpfr_init2(are, wp); mpfr_init2(bound, wp);
    mpfr_set_ui(chop, 1, MPFR_RNDN);
    /* Certified exact roots are accurate to target_bits: only a part below
     * that is noise (1.7*10^-9 - 51.74 I keeps its real part).  Otherwise
     * a part below 2^-(target/2) of the other is treated as noise. */
    long chop_bits = (cmode == NR_CLUSTER_NONE) ? target_bits - 2 : target_bits / 2;
    mpfr_div_2si(chop, chop, chop_bits, MPFR_RNDN);
    /* Inexact input: a root's noise level is its forward error, K eps times
     * its condition (nr_root_conds), so a well-conditioned root keeps a small
     * genuine part (-9.5*10^-6 - 1.7*10^6 I) that 2^-(target/2) chopped.
     * cbits[i] is the per-root chop exponent, never coarser than before. */
    long* cbits = (long*)malloc(sizeof(long) * (size_t)(n ? n : 1));
    double* cond = NULL;
    for (int i = 0; i < n; i++) cbits[i] = chop_bits;
    if (cmode == NR_CLUSTER_PSEUDO && p && eps_bits > 0) {
        cond = (double*)malloc(sizeof(double) * (size_t)(n ? n : 1));
        if (!nr_root_conds(p, roots, n, cond))
            for (int i = 0; i < n; i++) cond[i] = INFINITY;
        double lk = eps_bits - log2(2.0 * (double)(p->deg + 1));
        for (int i = 0; i < n; i++) {
            double cb = floor(lk - cond[i]) - 2.0;
            if (cb > (double)(target_bits - 2)) cb = (double)(target_bits - 2);
            if (cb > (double)chop_bits) cbits[i] = (long)cb;
        }
    }

    for (int i = 0; i < n; i++) {
        mpfr_abs(aim, roots[i].im, MPFR_RNDN);
        mpfr_abs(are, roots[i].re, MPFR_RNDN);
        /* chop Im if negligible vs Re. */
        mpfr_set(bound, rfloor, MPFR_RNDN);
        if (mpfr_cmp(are, bound) > 0) mpfr_set(bound, are, MPFR_RNDN);
        mpfr_mul_2si(bound, bound, -cbits[i], MPFR_RNDN);
        if (mpfr_cmp(aim, bound) <= 0) mpfr_set_zero(roots[i].im, 1);
        /* else chop Re if negligible vs Im. */
        else {
            mpfr_set(bound, rfloor, MPFR_RNDN);
            if (mpfr_cmp(aim, bound) > 0) mpfr_set(bound, aim, MPFR_RNDN);
            mpfr_mul_2si(bound, bound, -cbits[i], MPFR_RNDN);
            if (mpfr_cmp(are, bound) <= 0) mpfr_set_zero(roots[i].re, 1);
        }
        realf[i] = mpfr_zero_p(roots[i].im) ? 1 : 0;
    }

    /* 2. General pairwise clustering: group all roots within a relative
     *    tolerance (regardless of position) and snap each group to its
     *    centroid, so roots of multiplicity > 1 become numerically identical
     *    and print as identical equations.  Single-linkage anchored at each
     *    group's first member.  A double-precision distance test rules out
     *    almost every pair before the MPFR comparison (O(n^2) MPFR work was
     *    seconds at degree 1000). */
    mpfr_t tolc, sre, sim;
    mpfr_init2(tolc, wp); mpfr_init2(sre, wp); mpfr_init2(sim, wp);
    double tolc_d;
    {
        double td = numeric_bits_to_digits(target_bits);
        tolc_d = pow(10.0, -0.5 * td);
        mpfr_set_d(tolc, tolc_d, MPFR_RNDN);
    }
    double* dre = (double*)malloc(sizeof(double) * (size_t)n);
    double* dim = (double*)malloc(sizeof(double) * (size_t)n);
    for (int i = 0; i < n; i++) {
        dre[i] = mpfr_get_d(roots[i].re, MPFR_RNDN);
        dim[i] = mpfr_get_d(roots[i].im, MPFR_RNDN);
    }
    if (cmode == NR_CLUSTER_WINDOW) {
    int* grp = (int*)malloc(sizeof(int) * (size_t)n);
    for (int i = 0; i < n; i++) grp[i] = -1;
    int ng = 0;
    for (int i = 0; i < n; i++) {
        if (grp[i] >= 0) continue;
        grp[i] = ng;
        double ai = fabs(dre[i]) + fabs(dim[i]);
        for (int j = i + 1; j < n; j++) {
            if (grp[j] >= 0) continue;
            double aj = fabs(dre[j]) + fabs(dim[j]);
            double sc = ai > aj ? ai : aj;
            if (sc < rfloor_d) sc = rfloor_d;
            /* |a - b| > tol max(1,|a|) + rounding of the doubles: not close. */
            if (fabs(dre[j] - dre[i]) + fabs(dim[j] - dim[i])
                > 2.0 * tolc_d * sc + 0x1p-48 * sc) continue;
            if (nr_close_scaled(&roots[j], &roots[i], tolc, rfloor, wp)) grp[j] = ng;
        }
        ng++;
    }
    for (int g = 0; g < ng; g++) {
        int cnt = 0, allreal = 1;
        mpfr_set_zero(sre, 1); mpfr_set_zero(sim, 1);
        for (int i = 0; i < n; i++) if (grp[i] == g) {
            mpfr_add(sre, sre, roots[i].re, MPFR_RNDN);
            mpfr_add(sim, sim, roots[i].im, MPFR_RNDN);
            if (!realf[i]) allreal = 0;
            cnt++;
        }
        if (cnt <= 1) continue;
        mpfr_div_ui(sre, sre, (unsigned long)cnt, MPFR_RNDN);
        mpfr_div_ui(sim, sim, (unsigned long)cnt, MPFR_RNDN);
        if (allreal) mpfr_set_zero(sim, 1);
        for (int i = 0; i < n; i++) if (grp[i] == g) {
            mpfr_set(roots[i].re, sre, MPFR_RNDN);
            mpfr_set(roots[i].im, sim, MPFR_RNDN);
            if (allreal) realf[i] = 1;
        }
    }
    free(grp);
    }
    free(dre); free(dim);
    if (cmode == NR_CLUSTER_PSEUDO && p)
        nr_pseudo_cluster(p, roots, realf, n, poly_is_real, eps_bits, rfloor, wp,
                          target_bits, gerr, cond, cbits);
    free(cond);

    /* 3. Conjugate-pair symmetrization (real-coefficient polynomials only):
     *     complex roots come in exact conjugate pairs.  Average each pair's Re
     *     and |Im| so the two share an identical real part and ±Im, which both
     *     improves accuracy and makes ordering deterministic (the negative-Im
     *     root then sorts first, matching the Wolfram Language). */
    if (poly_is_real) {
        mpfr_t t1, t2, scl, tolp;
        mpfr_init2(t1, wp); mpfr_init2(t2, wp); mpfr_init2(scl, wp);
        mpfr_init2(tolp, wp);
        mpfr_set_ui(tolp, 1, MPFR_RNDN);
        mpfr_div_2si(tolp, tolp, chop_bits, MPFR_RNDN);
        int* paired = (int*)calloc((size_t)n, sizeof(int));
        /* Double copies, and the complex roots sorted by real part: the
         * partner of a is searched only among the roots whose real part is
         * within the window (an O(n^2) scan of mpfr_get_d was most of the
         * time at degree 10^4).  The chosen partner is still the first b > a
         * that passes, as in a plain scan. */
        double* pre = (double*)malloc(sizeof(double) * (size_t)(n ? n : 1));
        double* pim = (double*)malloc(sizeof(double) * (size_t)(n ? n : 1));
        NrReKey* srt = (NrReKey*)malloc(sizeof(NrReKey) * (size_t)(n ? n : 1));
        int ns = 0;
        for (int i = 0; i < n; i++) {
            pre[i] = mpfr_get_d(roots[i].re, MPFR_RNDN);
            pim[i] = mpfr_get_d(roots[i].im, MPFR_RNDN);
            if (!realf[i]) { srt[ns].re = pre[i]; srt[ns].i = i; ns++; }
        }
        qsort(srt, (size_t)ns, sizeof(NrReKey), nr_rekey_cmp);
        for (int a = 0; a < n; a++) {
            if (realf[a] || paired[a]) continue;
            int best = -1;
            double ar_d = pre[a];
            double ai_d = pim[a];
            double sc_d = fabs(ar_d) > fabs(ai_d) ? fabs(ar_d) : fabs(ai_d);
            if (sc_d < rfloor_d) sc_d = rfloor_d;
            double tolp_d = ldexp(1.0, -(int)chop_bits);
            double win = 2.0 * tolp_d * sc_d + 0x1p-48 * sc_d;
            int lo = 0, hi = ns;                  /* first srt[].re >= ar - win */
            while (lo < hi) {
                int mid = lo + (hi - lo) / 2;
                if (srt[mid].re < ar_d - win) lo = mid + 1; else hi = mid;
            }
            for (int q = lo; q < ns && srt[q].re <= ar_d + win; q++) {
                int b = srt[q].i;
                if (b <= a || paired[b]) continue;
                if (best >= 0 && b > best) continue;
                if (fabs(pim[b] + ai_d) > win) continue;
                mpfr_sub(t1, roots[a].re, roots[b].re, MPFR_RNDN); mpfr_abs(t1, t1, MPFR_RNDN);
                mpfr_add(t2, roots[a].im, roots[b].im, MPFR_RNDN); mpfr_abs(t2, t2, MPFR_RNDN);
                mpfr_abs(scl, roots[a].re, MPFR_RNDN);
                mpfr_abs(are, roots[a].im, MPFR_RNDN);
                if (mpfr_cmp(are, scl) > 0) mpfr_set(scl, are, MPFR_RNDN);
                mpfr_set(bound, rfloor, MPFR_RNDN);
                if (mpfr_cmp(scl, bound) > 0) mpfr_set(bound, scl, MPFR_RNDN);
                mpfr_mul(bound, bound, tolp, MPFR_RNDN);
                if (mpfr_cmp(t1, bound) <= 0 && mpfr_cmp(t2, bound) <= 0) best = b;
            }
            if (best >= 0) {
                int b = best;
                mpfr_add(t1, roots[a].re, roots[b].re, MPFR_RNDN); mpfr_div_ui(t1, t1, 2, MPFR_RNDN);
                mpfr_abs(t2, roots[a].im, MPFR_RNDN);
                mpfr_abs(scl, roots[b].im, MPFR_RNDN);
                mpfr_add(t2, t2, scl, MPFR_RNDN); mpfr_div_ui(t2, t2, 2, MPFR_RNDN);
                mpfr_set(roots[a].re, t1, MPFR_RNDN); mpfr_neg(roots[a].im, t2, MPFR_RNDN);
                mpfr_set(roots[b].re, t1, MPFR_RNDN); mpfr_set(roots[b].im, t2, MPFR_RNDN);
                paired[a] = paired[b] = 1;
            }
        }
        free(paired); free(pre); free(pim); free(srt);
        mpfr_clear(t1); mpfr_clear(t2); mpfr_clear(scl); mpfr_clear(tolp);
    }

    /* 3b. Chop a noise real part on complex roots of real polynomials
     *     (a pure-imaginary root prints as  b I, not  1e-16 + b I). */
    if (poly_is_real) {
        for (int i = 0; i < n; i++) {
            if (realf[i]) continue;
            mpfr_abs(are, roots[i].re, MPFR_RNDN);
            mpfr_abs(aim, roots[i].im, MPFR_RNDN);
            mpfr_set(bound, rfloor, MPFR_RNDN);
            if (mpfr_cmp(aim, bound) > 0) mpfr_set(bound, aim, MPFR_RNDN);
            mpfr_mul_2si(bound, bound, -cbits[i], MPFR_RNDN);
            if (mpfr_cmp(are, bound) <= 0) mpfr_set_zero(roots[i].re, 1);
        }
    }
    free(cbits);

    /* 4. Canonical sort (shallow moves of the mpfr handles). */
    {
        NrSortRec* rec = (NrSortRec*)malloc(sizeof(NrSortRec) * (size_t)(n ? n : 1));
        for (int i = 0; i < n; i++) {
            rec[i].z = roots[i]; rec[i].real = realf[i];
            rec[i].ge = gerr ? gerr[i] : 0.0; rec[i].gt = gtol ? gtol[i] : 1.0;
        }
        qsort(rec, (size_t)n, sizeof(NrSortRec), nr_sort_cmp);
        for (int i = 0; i < n; i++) {
            roots[i] = rec[i].z; realf[i] = rec[i].real;
            if (gerr) gerr[i] = rec[i].ge;
            if (gtol) gtol[i] = rec[i].gt;
        }
        free(rec);
    }

    mpfr_clear(chop); mpfr_clear(scale);
    mpfr_clear(aim); mpfr_clear(are); mpfr_clear(bound);
    mpfr_clear(tolc); mpfr_clear(sre); mpfr_clear(sim);
}

/* Build a numeric Expr from one root at the target precision. */
/* Is the MPFR value a machine number when rounded to a double (zero, or a
 * normal double)?  Outside [DBL_MIN, DBL_MAX] the machine-precision value is
 * a 53-bit MPFR, per the numeric tower's machine boundary. */
static bool nr_fits_machine(mpfr_srcptr v) {
    if (mpfr_zero_p(v)) return true;
    double d = mpfr_get_d(v, MPFR_RNDN);
    return isfinite(d) && fabs(d) >= DBL_MIN;
}

static Expr* nr_root_to_expr(const ncpx* z, int isreal, long target_bits,
                             bool want_machine) {
    if (want_machine && !(nr_fits_machine(z->re) && (isreal || nr_fits_machine(z->im)))) {
        /* 1/10^400: 1.*^-400, not 0.  A zero part stays the machine 0. */
        mpfr_t r, im; mpfr_init2(r, 53); mpfr_init2(im, 53);
        mpfr_set(r, z->re, MPFR_RNDN);
        mpfr_set(im, z->im, MPFR_RNDN);
        Expr* re_e = mpfr_zero_p(r) ? expr_new_real(0.0) : expr_new_mpfr_copy(r);
        Expr* out = isreal ? re_e
                  : make_complex(re_e, mpfr_zero_p(im) ? expr_new_real(0.0)
                                                       : expr_new_mpfr_copy(im));
        mpfr_clear(r); mpfr_clear(im);
        return out;
    }
    if (isreal) {
        if (want_machine) return expr_new_real(mpfr_get_d(z->re, MPFR_RNDN));
        mpfr_t r; mpfr_init2(r, target_bits);
        mpfr_set(r, z->re, MPFR_RNDN);
        Expr* e = expr_new_mpfr_copy(r);
        mpfr_clear(r);
        return e;
    }
    if (want_machine) {
        return make_complex(expr_new_real(mpfr_get_d(z->re, MPFR_RNDN)),
                            expr_new_real(mpfr_get_d(z->im, MPFR_RNDN)));
    }
    mpfr_t r, im; mpfr_init2(r, target_bits); mpfr_init2(im, target_bits);
    mpfr_set(r, z->re, MPFR_RNDN);
    mpfr_set(im, z->im, MPFR_RNDN);
    Expr* e = make_complex(expr_new_mpfr_copy(r), expr_new_mpfr_copy(im));
    mpfr_clear(r); mpfr_clear(im);
    return e;
}

/* ------------------------------------------------------------------ *
 *  AccuracyGoal / PrecisionGoal acceptance check
 * ------------------------------------------------------------------ */

/* Estimate each root's error as the Newton correction |p(z)/p'(z)| and compare
 * it to the combined tolerance  10^-a + |z| 10^-p  (nc_combined_tol).  The
 * engines already polish to the working precision that PrecisionGoal drives, so
 * this is a post-solve acceptance gate rather than a change to the polisher's
 * own stopping tolerance: it decides only whether the goal was met.
 *
 * Roots sitting at a stationary point (|p'(z)| ~ 0 — a multiple or clustered
 * root, which the exact squarefree path already solves as a well-conditioned
 * factor) are accurate by construction, so they are skipped; this keeps a
 * well-conditioned polynomial from ever raising a spurious warning.
 *
 * Fills gerr[i] / gtol[i] for every root (gerr[i] = 0 for a skipped root); the
 * caller compares them after post-processing, which permutes the arrays with
 * the roots and clears the entries of roots merged into a pseudo-multiple
 * group (whose mean, not the member, is the answer). */
static void nr_goal_errors(const NrPoly* p, const ncpx* roots, int n,
                           double acc_goal, double prec_goal, double wp_digits,
                           mpfr_prec_t wp, double* gerr, double* gtol) {
    ncpx val, der;
    ncpx_init(&val, wp); ncpx_init(&der, wp);
    mpfr_t maxc, negl, dm, vm, zm, t;
    mpfr_init2(maxc, wp); mpfr_init2(negl, wp); mpfr_init2(dm, wp);
    mpfr_init2(vm, wp); mpfr_init2(zm, wp); mpfr_init2(t, wp);

    mpfr_t* ac = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(p->deg + 1));
    for (int i = 0; i <= p->deg; i++) { mpfr_init2(ac[i], 64); ncpx_abs(ac[i], &p->c[i]); }

    for (int i = 0; i < n; i++) {
        gerr[i] = 0.0; gtol[i] = 1.0;
        if (nr_poll(8.0 * (double)(p->deg + 1) * (double)(wp / 32 + 1))) continue;
        nr_poly_eval(p, &roots[i], &val, &der, wp);
        ncpx_abs(dm, &der);
        /* |p'(z)| |z| below A(|z|) 2^-(wp/2), A(r) = sum |c_k| r^k, signals a
         * multiple / clustered root: skip.  (Relative to the polynomial's
         * size AT z -- against max |c_k| every root of modulus 10^-600
         * looked multiple and went unchecked.) */
        ncpx_abs(zm, &roots[i]);
        mpfr_set(maxc, ac[p->deg], MPFR_RNDN);
        for (int k = p->deg - 1; k >= 0; k--) {
            mpfr_mul(maxc, maxc, zm, MPFR_RNDN);
            mpfr_add(maxc, maxc, ac[k], MPFR_RNDN);
        }
        mpfr_div_2si(negl, maxc, (long)wp / 2, MPFR_RNDN);
        mpfr_mul(t, dm, zm, MPFR_RNDN);
        if (mpfr_cmp(t, negl) <= 0) continue;          /* multiple/clustered: skip */
        ncpx_abs(vm, &val);
        mpfr_div(t, vm, dm, MPFR_RNDN);                /* |p/p'| ~ error in the root */
        gerr[i] = mpfr_get_d(t, MPFR_RNDN);
        gtol[i] = nc_combined_tol(acc_goal, prec_goal,
                                  mpfr_get_d(zm, MPFR_RNDN), wp_digits);
    }
    for (int i = 0; i <= p->deg; i++) mpfr_clear(ac[i]);
    free(ac);

    ncpx_clear(&val); ncpx_clear(&der);
    mpfr_clear(maxc); mpfr_clear(negl); mpfr_clear(dm);
    mpfr_clear(vm); mpfr_clear(zm); mpfr_clear(t);
}

#endif /* USE_MPFR */

/* ================================================================== *
 *  Option parsing
 * ================================================================== */
typedef struct {
    NrMethod   method;
    const char* method_name;  /* requested name, for diagnostics; NULL = auto */
    double     prec_goal;     /* digits; -1 => Automatic. Drives working prec.  */
    int        max_iter;      /* -1 => Automatic                               */
    double     acc_goal;      /* AccuracyGoal digits (nc_accuracy.h sentinels);
                                 default MachinePrecision. Feeds the per-root
                                 goal tolerance, not the working precision.     */
} NrOpts;

static bool nr_is_known_option(const char* s) {
    return s == SYM_Method || s == SYM_MaxIterations
        || s == SYM_PrecisionGoal || s == SYM_AccuracyGoal
        || s == SYM_StepMonitor;
}

static bool nr_is_option_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* lhs = e->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && nr_is_known_option(lhs->data.symbol.name);
}

static NrMethod nr_method_from_name(const char* s) {
    if (!strcmp(s, "Aberth")) return NR_ABERTH;
    if (!strcmp(s, "CompanionMatrix")) return NR_COMPANION;
    if (!strcmp(s, "JenkinsTraub")) return NR_JT;
    return NR_AUTO;  /* unknown handled by caller via method_name */
}

static bool nr_to_double_real(Expr* e, double* out) {
    int64_t n, d;
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer; return true;
        case EXPR_REAL:    *out = e->data.real;            return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
        case EXPR_FUNCTION:
            if (is_rational(e, &n, &d) && d != 0) { *out = (double)n/(double)d; return true; }
            return false;
        default: return false;
    }
}

/* Returns false (with a diagnostic) on an invalid option value. */
static bool nr_apply_option(Expr* rule, NrOpts* o) {
    Expr* lhs = rule->data.function.args[0];
    Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;

    if (name == SYM_Method) {
        Expr* m = rhs;
        if (m->type == EXPR_FUNCTION && m->data.function.head->type == EXPR_SYMBOL
            && m->data.function.head->data.symbol.name == SYM_List
            && m->data.function.arg_count >= 1)
            m = m->data.function.args[0];
        if (m->type == EXPR_SYMBOL && m->data.symbol.name == SYM_Automatic) {
            o->method = NR_AUTO; o->method_name = NULL; return true;
        }
        if (m->type == EXPR_STRING) {
            o->method_name = m->data.string;
            o->method = nr_method_from_name(m->data.string);
            if (o->method == NR_AUTO) { nr_warn("bdmtd", "unknown Method \"%s\".", m->data.string); return false; }
            return true;
        }
        if (m->type == EXPR_SYMBOL) {
            o->method_name = m->data.symbol.name;
            o->method = nr_method_from_name(m->data.symbol.name);
            if (o->method == NR_AUTO) { nr_warn("bdmtd", "unknown Method %s.", m->data.symbol.name); return false; }
            return true;
        }
        nr_warn("bdmtd", "invalid Method value."); return false;
    }
    if (name == SYM_PrecisionGoal) {
        if (rhs->type == EXPR_SYMBOL
            && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_Infinity)) {
            o->prec_goal = -1.0; return true;
        }
        double v;
        if (nr_to_double_real(rhs, &v) && v > 0.0) { o->prec_goal = v; return true; }
        nr_warn("badopt", "invalid PrecisionGoal value."); return false;
    }
    if (name == SYM_AccuracyGoal) {
        if (!nc_parse_goal(rhs, &o->acc_goal)) {
            nr_warn("badopt", "AccuracyGoal must be a positive number, "
                              "Automatic, Infinity or MachinePrecision.");
            return false;
        }
        return true;
    }
    if (name == SYM_MaxIterations) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) { o->max_iter = -1; return true; }
        if (rhs->type == EXPR_INTEGER && rhs->data.integer > 0) { o->max_iter = (int)rhs->data.integer; return true; }
        nr_warn("badopt", "MaxIterations must be a positive integer or Automatic."); return false;
    }
    if (name == SYM_StepMonitor) return true;   /* accepted; best-effort */
    return false;
}

/* ================================================================== *
 *  Builtin entry
 * ================================================================== */
Expr* builtin_nroots(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    /* Peel trailing options; exactly two positional args must remain. */
    size_t pos_end = argc;
    while (pos_end > 0 && nr_is_option_arg(res->data.function.args[pos_end - 1]))
        pos_end--;
    for (size_t i = pos_end; i < argc; i++) {
        if (!nr_is_option_arg(res->data.function.args[i])) {
            nr_warn("nopt", "argument %zu is not a valid option.", i + 1);
            return NULL;
        }
    }
    if (pos_end != 2) return NULL;

    Expr* equation = res->data.function.args[0];
    Expr* var      = res->data.function.args[1];
    if (!var || var->type != EXPR_SYMBOL) {
        nr_warn("ivar", "second argument is not a variable.");
        return NULL;
    }

    NrOpts opts = { NR_AUTO, NULL, -1.0, -1, NUMERIC_MACHINE_PRECISION_DIGITS };
    for (size_t i = pos_end; i < argc; i++) {
        if (!nr_apply_option(res->data.function.args[i], &opts)) return NULL;
    }

#ifndef USE_MPFR
    (void)equation;
    nr_warn("nompfr", "NRoots requires the MPFR backend.");
    return NULL;
#else
    /* Target / working precision (driven by PrecisionGoal; Automatic = machine). */
    long target_bits;
    bool want_machine;
    if (opts.prec_goal < 0.0) {
        target_bits = 53; want_machine = true;
    } else {
        target_bits = numeric_digits_to_bits(opts.prec_goal);
        if (target_bits <= 53) { target_bits = 53; want_machine = true; }
        else want_machine = false;
    }
    /* Inexact input is solved to (at least) its own precision: the mean of a
     * pseudo-multiple group (nr_pseudo_cluster) is only as good as its
     * members, and the group test resolves the polynomial at that
     * precision.  The answer is still rounded to target_bits. */
    long eps_bits = nr_input_bits(equation);
    long solve_bits = (eps_bits > target_bits) ? eps_bits : target_bits;
    long guard = solve_bits / 2;
    if (guard < 48) guard = 48;
    mpfr_prec_t wp = (mpfr_prec_t)(solve_bits + guard);

    bool was_constant = false, constant_zero = false;
    ZUPoly* zp = NULL;
    NrGauss* gz = NULL;
    NrPoly* p = nr_build_poly(equation, var, wp, &was_constant, &constant_zero, &zp, &gz);
    if (!p) {
        if (zp) zupoly_free(zp);
        nr_gauss_free(gz);
        if (was_constant)
            return expr_new_symbol(constant_zero ? SYM_True : SYM_False);
        return NULL;  /* diagnostic already emitted */
    }

    int d = p->deg;
    int max_iter = (opts.max_iter > 0) ? opts.max_iter : (100 + 20 * d);

    ncpx* roots = (ncpx*)malloc(sizeof(ncpx) * (size_t)d);
    for (int i = 0; i < d; i++) ncpx_init(&roots[i], wp);

    /* Exact integer polynomials of degree >= 2 take the squarefree path so that
     * multiple roots stay well-conditioned; everything else (and any Yun
     * failure) uses the direct numeric engine. */
    int rc;
    int poly_is_real;
    int n_uncert = 0;
    bool exact_certified = false;
    int greal = 0;
    /* The engines run no evaluator code: inside an abort-protected region
     * TimeConstrained's asynchronous backstop never unwinds through (and
     * leaks) their frames; they poll nr_poll and return, and the timeout is
     * recorded below. */
    nr_poll_reset();
    abort_protect_push();
    if (zp && zp->deg == d && d >= 2
        && nr_solve_exact(zp, opts.method, max_iter, wp, solve_bits, roots,
                          want_machine, &n_uncert, &exact_certified) == 0) {
        rc = 0; poly_is_real = 1;
    } else if (gz && gz->d == d && d >= 2
               && nr_solve_gauss(gz, opts.method, max_iter, wp, solve_bits, roots,
                                 want_machine, &n_uncert, &exact_certified, &greal) == 0) {
        /* Complex coefficients through the adaptive engine (zgeev, the
         * companion path below, only on a decline). */
        rc = 0; poly_is_real = greal;
    } else if (nr_poll_stopped()) {
        rc = -1; poly_is_real = p->is_real;
    } else {
        exact_certified = false;
        rc = nr_solve(p, opts.method, max_iter, wp, roots, want_machine);
        poly_is_real = p->is_real;
    }

    /* Goal acceptance: each raw root's error estimate against the
     * AccuracyGoal/PrecisionGoal tolerance while p is still alive (compared
     * after post-processing, see nr_goal_errors).  On a shortfall we still
     * return the best roots (accuracy is never a reason to leave NRoots
     * unevaluated). */
    bool goal_short = false;
    double goal_err = 0.0, goal_tol = 0.0;
    double* gerr = NULL;
    double* gtol = NULL;
    if (rc == 0 && exact_certified) {
        /* The adaptive engine judged every root against the exact coefficients
         * with an evaluation error bound; re-checking at wp would only measure
         * the rounding noise of a cancelling expansion. */
        goal_short = n_uncert > 0;
        goal_err = 1.0; goal_tol = pow(2.0, -(double)target_bits);
    } else if (rc == 0) {
        gerr = (double*)malloc(sizeof(double) * (size_t)d);
        gtol = (double*)malloc(sizeof(double) * (size_t)d);
        nr_goal_errors(p, roots, d, opts.acc_goal, opts.prec_goal,
                       numeric_bits_to_digits(target_bits), wp, gerr, gtol);
    }

    mpfr_t rfloor;
    mpfr_init2(rfloor, wp);
    /* The root scale below which the chopping and pairing windows turn
     * absolute (Cauchy's lower root bound).  It is the polynomial's own
     * scale, exact or not: a floor of 1 for inexact input merged the roots
     * +-1.*^-200 of 1.*^200 x^2 - 1.*^-200 into 0. */
    nr_root_floor(rfloor, p, wp);

    /* How multiple roots are recognised.  Certified exact roots carry exact
     * multiplicities from the squarefree decomposition (identical copies), so
     * nothing is merged: (x-1)^2 - 10^-20 keeps 1 +- 10^-10.  Inexact input is
     * merged by its backward error (nr_pseudo_cluster); exact input through a
     * fixed-precision engine by the sqrt(eps) window. */
    NrClusterMode cmode = (eps_bits > 0) ? NR_CLUSTER_PSEUDO
                        : exact_certified ? NR_CLUSTER_NONE : NR_CLUSTER_WINDOW;

    if (zp) zupoly_free(zp);
    nr_gauss_free(gz);

    if (rc != 0 || nr_poll_stopped()) {
        abort_protect_pop();
        if (nr_poll_stopped()) tc_note_deadline();      /* the evaluator aborts */
        else nr_warn("conv", "root-finding did not converge.");
        for (int i = 0; i < d; i++) ncpx_clear(&roots[i]);
        free(roots);
        mpfr_clear(rfloor);
        nr_poly_free(p);
        free(gerr); free(gtol);
        return NULL;
    }

    int* realf = (int*)malloc(sizeof(int) * (size_t)d);
    nr_postprocess(roots, realf, d, poly_is_real, rfloor, wp, target_bits,
                   cmode, p, eps_bits, gerr, gtol);
    abort_protect_pop();
    mpfr_clear(rfloor);
    nr_poly_free(p);
    if (nr_poll_stopped()) {
        tc_note_deadline();
        for (int i = 0; i < d; i++) ncpx_clear(&roots[i]);
        free(roots); free(realf); free(gerr); free(gtol);
        return NULL;
    }

    if (gerr) {
        for (int i = 0; i < d; i++)
            if (gerr[i] > gtol[i] && (gerr[i] - gtol[i]) > (goal_err - goal_tol)) {
                goal_err = gerr[i]; goal_tol = gtol[i]; goal_short = true;
            }
        free(gerr); free(gtol);
    }
    if (goal_short && !g_arith_warnings_muted)
        nc_warn_goal("NRoots", goal_err, goal_tol);

    /* Assemble  var==r1 || ... || var==rd  (bare equation for d == 1). */
    Expr* out;
    if (d == 1) {
        Expr* val = nr_root_to_expr(&roots[0], realf[0], target_bits, want_machine);
        out = expr_new_function(expr_new_symbol(SYM_Equal),
                  (Expr*[]){ expr_copy(var), val }, 2);
    } else {
        Expr** eqs = (Expr**)malloc(sizeof(Expr*) * (size_t)d);
        for (int i = 0; i < d; i++) {
            Expr* val = nr_root_to_expr(&roots[i], realf[i], target_bits, want_machine);
            eqs[i] = expr_new_function(expr_new_symbol(SYM_Equal),
                         (Expr*[]){ expr_copy(var), val }, 2);
        }
        out = expr_new_function(expr_new_symbol(SYM_Or), eqs, (size_t)d);
        free(eqs);
    }

    for (int i = 0; i < d; i++) ncpx_clear(&roots[i]);
    free(roots);
    free(realf);
    return out;
#endif /* USE_MPFR */
}

#ifdef USE_MPFR
/* ================================================================== *
 *  CompanionMatrix engine
 *
 *  Real coefficients: the n*n Frobenius companion matrix is real, so its
 *  eigenvalues come straight from the existing real MPFR QR kernel.
 *
 *  Complex coefficients: the companion matrix is complex; we use the standard
 *  C^{n*n} -> R^{2n*2n} isomorphism  M = [[Re, -Im], [Im, Re]],  whose spectrum
 *  is {lambda_j} U {conj lambda_j}.  We run the real QR on the 2n matrix,
 *  classify which eigenvalues are genuine roots of p by their residual |p(z)|,
 *  Newton-polish those, deduplicate, and read each root's multiplicity directly
 *  from p by repeated synthetic division (Taylor coefficients at the root).
 *  This reuses the proven real kernel and is exact except for the measure-zero
 *  case of a complex-coefficient polynomial having a conjugate pair of roots
 *  with *unequal* multiplicities, which the embedding cannot distinguish.
 * ================================================================== */

/* Multiplicity of root r in p via successive synthetic division: the k-th
 * remainder is the Taylor coefficient a_k = p^(k)(r)/k!; m is the index of the
 * first a_k that is non-negligible. */
static int nr_multiplicity(const NrPoly* p, const ncpx* r, mpfr_prec_t wp) {
    int d = p->deg;
    ncpx* w = (ncpx*)malloc(sizeof(ncpx) * (size_t)(d + 1));
    ncpx* q = (ncpx*)malloc(sizeof(ncpx) * (size_t)(d + 1));
    for (int i = 0; i <= d; i++) { ncpx_init(&w[i], wp); ncpx_init(&q[i], wp); ncpx_set(&w[i], &p->c[i]); }

    mpfr_t maxc, ak, tol, t;
    mpfr_init2(maxc, wp); mpfr_init2(ak, wp); mpfr_init2(tol, wp); mpfr_init2(t, wp);
    mpfr_set_zero(maxc, 1);
    for (int i = 0; i <= d; i++) { ncpx_abs(t, &p->c[i]); if (mpfr_cmp(t, maxc) > 0) mpfr_set(maxc, t, MPFR_RNDN); }
    /* tol = maxc * 2^-(wp/3): comfortably above the O(eps^(1/m)) residual a
     * genuine multiple root leaves, below an O(maxc) non-root coefficient. */
    mpfr_set(tol, maxc, MPFR_RNDN);
    mpfr_div_2si(tol, tol, (long)wp / 3, MPFR_RNDN);

    int m = 0, curdeg = d;
    for (int k = 0; k <= d; k++) {
        /* remainder of w (degree curdeg) divided by (x - r); quotient -> q. */
        ncpx rem;
        ncpx_init(&rem, wp);
        if (curdeg == 0) {
            ncpx_set(&rem, &w[0]);
        } else {
            ncpx_set(&q[curdeg - 1], &w[curdeg]);
            for (int i = curdeg - 1; i >= 1; i--) {
                ncpx_mul(&q[i - 1], &q[i], r, wp);
                ncpx_add(&q[i - 1], &q[i - 1], &w[i]);
            }
            ncpx_mul(&rem, &q[0], r, wp);
            ncpx_add(&rem, &rem, &w[0]);
        }
        ncpx_abs(ak, &rem);
        ncpx_clear(&rem);
        if (mpfr_cmp(ak, tol) > 0) break;   /* a_k != 0  ->  multiplicity is k */
        m = k + 1;
        if (curdeg == 0) break;
        for (int i = 0; i < curdeg; i++) ncpx_set(&w[i], &q[i]);
        curdeg--;
    }

    for (int i = 0; i <= d; i++) { ncpx_clear(&w[i]); ncpx_clear(&q[i]); }
    free(w); free(q);
    mpfr_clear(maxc); mpfr_clear(ak); mpfr_clear(tol); mpfr_clear(t);
    return m;
}

int nr_companion(const NrPoly* p, ncpx* roots, mpfr_prec_t wp) {
    int n = p->deg;
    if (n == 1) {
        ncpx_div(&roots[0], &p->c[0], &p->c[1], wp);
        mpfr_neg(roots[0].re, roots[0].re, MPFR_RNDN);
        mpfr_neg(roots[0].im, roots[0].im, MPFR_RNDN);
        return 0;
    }

    /* Normalized last column  -c_i/c_n  (complex). */
    ncpx* lastcol = (ncpx*)malloc(sizeof(ncpx) * (size_t)n);
    for (int i = 0; i < n; i++) {
        ncpx_init(&lastcol[i], wp);
        ncpx_div(&lastcol[i], &p->c[i], &p->c[n], wp);
        mpfr_neg(lastcol[i].re, lastcol[i].re, MPFR_RNDN);
        mpfr_neg(lastcol[i].im, lastcol[i].im, MPFR_RNDN);
    }

    int rc = 0;
    if (p->is_real) {
        /* ---- Real n*n Frobenius companion ---- */
        mpfr_t* M = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(n * n));
        for (int i = 0; i < n * n; i++) { mpfr_init2(M[i], wp); mpfr_set_zero(M[i], 1); }
        for (int i = 0; i + 1 < n; i++) mpfr_set_ui(M[(i + 1) * n + i], 1, MPFR_RNDN);
        for (int i = 0; i < n; i++) mpfr_set(M[i * n + (n - 1)], lastcol[i].re, MPFR_RNDN);

        mpfr_t* er = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)n);
        mpfr_t* ei = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)n);
        for (int i = 0; i < n; i++) { mpfr_init2(er[i], wp); mpfr_init2(ei[i], wp); }

        rc = eigen_all_eigenvalues_real_mpfr(M, (size_t)n, wp, er, ei);
        if (rc == 0) {
            for (int i = 0; i < n; i++) {
                mpfr_set(roots[i].re, er[i], MPFR_RNDN);
                mpfr_set(roots[i].im, ei[i], MPFR_RNDN);
                nr_newton_polish(p, &roots[i], wp, 12);
            }
        }
        for (int i = 0; i < n * n; i++) mpfr_clear(M[i]);
        for (int i = 0; i < n; i++) { mpfr_clear(er[i]); mpfr_clear(ei[i]); }
        free(M); free(er); free(ei);
    } else {
        /* ---- Complex companion via 2n real embedding ---- */
        int N = 2 * n;
        mpfr_t* M = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(N * N));
        for (int i = 0; i < N * N; i++) { mpfr_init2(M[i], wp); mpfr_set_zero(M[i], 1); }
        /* Companion real/imag parts cre, cim (n*n). Sub-diagonal ones are real;
         * the last column carries lastcol's re/im. */
        for (int rr = 0; rr < n; rr++) {
            for (int cc = 0; cc < n; cc++) {
                /* sub-diagonal: companion entry (rr, cc) == 1 when rr == cc + 1. */
                int sub = (rr == cc + 1) ? 1 : 0;
                int last = (cc == n - 1) ? 1 : 0;
                /* Re part. */
                if (sub) mpfr_set_ui(M[rr * N + cc], 1, MPFR_RNDN);
                if (last) mpfr_add(M[rr * N + cc], M[rr * N + cc], lastcol[rr].re, MPFR_RNDN);
                /* top-right block = -cim. */
                if (last) mpfr_neg(M[rr * N + (cc + n)], lastcol[rr].im, MPFR_RNDN);
                /* bottom-left block = cim. */
                if (last) mpfr_set(M[(rr + n) * N + cc], lastcol[rr].im, MPFR_RNDN);
                /* bottom-right block = cre. */
                if (sub) mpfr_set_ui(M[(rr + n) * N + (cc + n)], 1, MPFR_RNDN);
                if (last) mpfr_add(M[(rr + n) * N + (cc + n)], M[(rr + n) * N + (cc + n)], lastcol[rr].re, MPFR_RNDN);
            }
        }

        mpfr_t* er = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)N);
        mpfr_t* ei = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)N);
        for (int i = 0; i < N; i++) { mpfr_init2(er[i], wp); mpfr_init2(ei[i], wp); }
        rc = eigen_all_eigenvalues_real_mpfr(M, (size_t)N, wp, er, ei);

        if (rc == 0) {
            /* Classify genuine roots by raw residual |p(eig)|; collect them. */
            ncpx cand; ncpx_init(&cand, wp);
            ncpx val; ncpx_init(&val, wp);
            mpfr_t resid, maxc, rtol, t;
            mpfr_init2(resid, wp); mpfr_init2(maxc, wp); mpfr_init2(rtol, wp); mpfr_init2(t, wp);
            mpfr_set_zero(maxc, 1);
            for (int i = 0; i <= n; i++) { ncpx_abs(t, &p->c[i]); if (mpfr_cmp(t, maxc) > 0) mpfr_set(maxc, t, MPFR_RNDN); }
            mpfr_set(rtol, maxc, MPFR_RNDN);
            mpfr_div_2si(rtol, rtol, (long)wp / 4, MPFR_RNDN);   /* root residual gate */

            ncpx* kept = (ncpx*)malloc(sizeof(ncpx) * (size_t)N);
            int nk = 0;
            for (int i = 0; i < N; i++) {
                mpfr_set(cand.re, er[i], MPFR_RNDN);
                mpfr_set(cand.im, ei[i], MPFR_RNDN);
                nr_poly_eval(p, &cand, &val, NULL, wp);
                ncpx_abs(resid, &val);
                if (mpfr_cmp(resid, rtol) <= 0) {
                    ncpx_init(&kept[nk], wp);
                    nr_newton_polish(p, &cand, wp, 12);
                    ncpx_set(&kept[nk], &cand);
                    nk++;
                }
            }

            /* Deduplicate kept roots; multiplicity read from p. */
            mpfr_t ctol; mpfr_init2(ctol, wp);
            mpfr_set(ctol, maxc, MPFR_RNDN);
            mpfr_div_2si(ctol, ctol, (long)wp / 3, MPFR_RNDN);
            int* used = (int*)calloc((size_t)nk, sizeof(int));
            int out = 0;
            for (int i = 0; i < nk && rc == 0; i++) {
                if (used[i]) continue;
                used[i] = 1;
                for (int j = i + 1; j < nk; j++) {
                    if (used[j]) continue;
                    if (nr_close(&kept[j], &kept[i], ctol, wp)) used[j] = 1;
                }
                int m = nr_multiplicity(p, &kept[i], wp);
                if (m < 1) m = 1;
                for (int t2 = 0; t2 < m; t2++) {
                    if (out >= n) { rc = -1; break; }
                    ncpx_set(&roots[out], &kept[i]);
                    out++;
                }
            }
            if (rc == 0 && out != n) rc = -1;   /* multiplicity bookkeeping failed */

            free(used);
            mpfr_clear(ctol);
            for (int i = 0; i < nk; i++) ncpx_clear(&kept[i]);
            free(kept);
            ncpx_clear(&cand); ncpx_clear(&val);
            mpfr_clear(resid); mpfr_clear(maxc); mpfr_clear(rtol); mpfr_clear(t);
        }

        for (int i = 0; i < N * N; i++) mpfr_clear(M[i]);
        for (int i = 0; i < N; i++) { mpfr_clear(er[i]); mpfr_clear(ei[i]); }
        free(M); free(er); free(ei);
    }

    for (int i = 0; i < n; i++) ncpx_clear(&lastcol[i]);
    free(lastcol);
    return rc;
}

/* ================================================================== *
 *  N[Root[f, k]] for non-real coefficients (nroots_root_complex)
 * ================================================================== */

/* Order for Root[f, k] with non-real f: Re ascending; among roots whose Re
 * agree to `tol` (relative), non-real roots first by Im ascending, then the
 * real one.  This is the reference's numbering: (x - 1 - I)(x - 1 + 2 I)(x - 1)
 * gives 1 - 2 I, 1 + I, 1, and (x - I)(x + 2)(x - 3 I) gives -2, I, 3 I. */
typedef struct { ncpx* z; int isreal; } NrRootRef;

static int nr_cmp_reim(const NrRootRef* a, const NrRootRef* b, mpfr_prec_t wp,
                       long tolbits) {
    mpfr_t d, s;
    mpfr_init2(d, wp); mpfr_init2(s, wp);
    mpfr_sub(d, a->z->re, b->z->re, MPFR_RNDN);
    mpfr_abs(d, d, MPFR_RNDN);
    mpfr_abs(s, a->z->re, MPFR_RNDN);
    if (mpfr_cmp_ui(s, 1) < 0) mpfr_set_ui(s, 1, MPFR_RNDN);
    mpfr_div_2si(s, s, tolbits, MPFR_RNDN);
    int same_re = mpfr_cmp(d, s) <= 0;
    int c = 0;
    if (!same_re) c = mpfr_cmp(a->z->re, b->z->re) < 0 ? -1 : 1;
    else if (a->isreal != b->isreal) c = a->isreal ? 1 : -1;
    else if (!a->isreal) c = mpfr_cmp(a->z->im, b->z->im);
    mpfr_clear(d); mpfr_clear(s);
    return c < 0 ? -1 : (c > 0 ? 1 : 0);
}

Expr* nroots_root_complex(Expr* poly, Expr* var, int64_t k, long target_bits,
                          bool want_machine) {
    if (!poly || !var || target_bits < 53) return NULL;
    mpfr_prec_t wp = (mpfr_prec_t)(2 * target_bits + 64);
    Expr* expanded = expr_expand(poly);
    if (!is_polynomial(expanded, &var, 1)) { expr_free(expanded); return NULL; }
    int d = get_degree_poly(expanded, var);
    if (d < 1 || k < 1 || k > d) { expr_free(expanded); return NULL; }
    Expr** coeffs = NULL;
    if (!get_all_coeffs_expanded(expanded, var, d, &coeffs)) { expr_free(expanded); return NULL; }
    expr_free(expanded);

    /* Quiet coefficient extraction (nr_build_poly would raise NRoots::nnum). */
    NrPoly p;
    p.deg = d; p.prec = wp; p.is_real = 1;
    p.c = (ncpx*)malloc(sizeof(ncpx) * (size_t)(d + 1));
    NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = (long)wp;
    bool ok = true;
    for (int i = 0; i <= d; i++) {
        ncpx_init(&p.c[i], wp);
        if (ok) {
            Expr* num = eval_and_free(numericalize(coeffs[i], spec));
            ok = num && nr_expr_to_ncpx(num, &p.c[i]);
            if (num) expr_free(num);
            if (ok && !mpfr_zero_p(p.c[i].im)) p.is_real = 0;
        }
        expr_free(coeffs[i]);
    }
    free(coeffs);
    if (ok) { mpfr_t m; mpfr_init2(m, wp); ncpx_abs(m, &p.c[d]); ok = !mpfr_zero_p(m); mpfr_clear(m); }

    Expr* out = NULL;
    if (ok) {
        ncpx* roots = (ncpx*)malloc(sizeof(ncpx) * (size_t)d);
        for (int i = 0; i < d; i++) ncpx_init(&roots[i], wp);
        int rc = nr_solve(&p, NR_AUTO, 1000, wp, roots, /*want_machine=*/false);
        if (rc != 0) rc = nr_companion(&p, roots, wp);
        if (rc == 0) {
            for (int i = 0; i < d; i++) nr_newton_polish(&p, &roots[i], wp, 80);
            /* Chop a component that is solver noise against the other: the
             * polished roots carry ~wp bits (a double root ~wp/2), so a part
             * below 2^-(target + 16) of max(1, |other|) is noise, while a
             * genuine small part (1e-10 + I) is far above it.  An Im chopped
             * this way makes the root real (for the numbering). */
            NrRootRef* refs = (NrRootRef*)malloc(sizeof(NrRootRef) * (size_t)d);
            mpfr_t aim, are, bound;
            mpfr_init2(aim, wp); mpfr_init2(are, wp); mpfr_init2(bound, wp);
            long chop_bits = target_bits + 16;
            for (int i = 0; i < d; i++) {
                mpfr_abs(aim, roots[i].im, MPFR_RNDN);
                mpfr_abs(are, roots[i].re, MPFR_RNDN);
                mpfr_set(bound, are, MPFR_RNDN);
                if (mpfr_cmp_ui(bound, 1) < 0) mpfr_set_ui(bound, 1, MPFR_RNDN);
                mpfr_div_2si(bound, bound, chop_bits, MPFR_RNDN);
                refs[i].z = &roots[i];
                refs[i].isreal = mpfr_cmp(aim, bound) <= 0;
                if (refs[i].isreal) {
                    mpfr_set_zero(roots[i].im, 1);
                } else {
                    mpfr_set(bound, aim, MPFR_RNDN);
                    if (mpfr_cmp_ui(bound, 1) < 0) mpfr_set_ui(bound, 1, MPFR_RNDN);
                    mpfr_div_2si(bound, bound, chop_bits, MPFR_RNDN);
                    if (mpfr_cmp(are, bound) <= 0) mpfr_set_zero(roots[i].re, 1);
                }
            }
            mpfr_clear(aim); mpfr_clear(are); mpfr_clear(bound);
            /* insertion sort: d is small, and the comparator needs wp */
            for (int i = 1; i < d; i++) {
                NrRootRef key = refs[i];
                int j = i - 1;
                while (j >= 0 && nr_cmp_reim(&refs[j], &key, wp, target_bits / 2) > 0) {
                    refs[j + 1] = refs[j];
                    j--;
                }
                refs[j + 1] = key;
            }
            out = nr_root_to_expr(refs[k - 1].z, refs[k - 1].isreal, target_bits, want_machine);
            free(refs);
        }
        for (int i = 0; i < d; i++) ncpx_clear(&roots[i]);
        free(roots);
    }
    for (int i = 0; i <= d; i++) ncpx_clear(&p.c[i]);
    free(p.c);
    return out;
}

/* JenkinsTraub engine lives in nroots_jt.c. */
#endif

/* ================================================================== *
 *  Registration
 * ================================================================== */
#ifdef USE_MPFR
/* Internal`NRootsEngineStats[] -- the adaptive engine's counters. */
static Expr* builtin_nroots_stats(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    int64_t v[5];
    nr_adaptive_stats(v);
    static const char* names[5] = { "DenseSolves", "SparseSolves", "SparseNewtonCertified",
                                    "SparseAberthRoots", "ExponentGCDReductions" };
    Expr* r[5];
    for (int k = 0; k < 5; k++)
        r[k] = expr_new_function(expr_new_symbol(SYM_Rule),
                   (Expr*[]){ expr_new_string(names[k]), expr_new_integer(v[k]) }, 2);
    return expr_new_function(expr_new_symbol(SYM_List), r, 5);
}

/* Internal`SetNRootsEvaluationPath["Sparse" | "Dense" | Automatic]. */
static Expr* builtin_nroots_set_path(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    Expr* a = res->data.function.args[0];
    int mode;
    if (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_Automatic) mode = 0;
    else if (a->type == EXPR_STRING && strcmp(a->data.string, "Sparse") == 0) mode = 1;
    else if (a->type == EXPR_STRING && strcmp(a->data.string, "Dense") == 0) mode = -1;
    else return NULL;
    nr_adaptive_force_mode(mode);
    return expr_new_symbol(SYM_Null);
}
#endif

void nroots_init(void) {
#ifdef USE_MPFR
    symtab_add_builtin("Internal`NRootsEngineStats", builtin_nroots_stats);
    symtab_get_def("Internal`NRootsEngineStats")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`NRootsEngineStats",
        "Internal`NRootsEngineStats[] gives counters of the exact-coefficient NRoots "
        "engine since startup: dense and sparse (lacunary) solves, sparse roots "
        "certified by per-root Newton and left to Aberth, and exponent-gcd "
        "reductions p(x) = q(x^g).");
    symtab_add_builtin("Internal`SetNRootsEvaluationPath", builtin_nroots_set_path);
    symtab_get_def("Internal`SetNRootsEvaluationPath")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`SetNRootsEvaluationPath",
        "Internal`SetNRootsEvaluationPath[\"Sparse\" | \"Dense\" | Automatic] forces "
        "the NRoots evaluation path (Automatic: the cost model in the number of "
        "terms and the degree); a test and benchmark hook.");
#endif
    symtab_add_builtin("NRoots", builtin_nroots);
    /* Protected only.  The equation is evaluated normally (constants fold, the
     * variable stays symbolic); coefficients are numericalised after symbolic
     * extraction, so no argument holding is required.  Not Listable. */
    symtab_get_def("NRoots")->attributes |= ATTR_PROTECTED;
}

#ifndef USE_MPFR
Expr* nroots_root_complex(Expr* poly, Expr* var, int64_t k, long target_bits,
                          bool want_machine) {
    (void)poly; (void)var; (void)k; (void)target_bits; (void)want_machine;
    return NULL;
}
#endif
