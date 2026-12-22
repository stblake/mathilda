/* Mathilda -- GammaRegularized: the regularized incomplete gamma function.
 *
 *   GammaRegularized[a, z]       Q(a, z) = Gamma(a, z)/Gamma(a)
 *   GammaRegularized[a, z0, z1]  Q(a, z0) - Q(a, z1)  (= P(a, z1) - P(a, z0);
 *                                GammaRegularized[a, 0, z] is the lower P(a, z))
 *
 * Exact and symbolic values (the reference system's):
 *   Q(a, Infinity) = 0;  Q(a, z) = 0 for a a non-positive integer (1/Gamma(a) = 0);
 *   Q(1, z) = E^-z;  Q(n, z) = E^-z sum_{k<n} z^k/k! for a positive integer n and a
 *   rational z (Q(2, 3/2) = 5/(2 E^(3/2))); Q(a, 0) = 1 for a numeric a with
 *   Re a > 0 (ComplexInfinity for Re a < 0, Indeterminate on Re a = 0);
 *   [a, z, z] = 0;  [a, z0, Infinity] = Q(a, z0);  [1, z0, z1] = E^-z0 - E^-z1.
 *   Anything else exact stays unevaluated (Q(1/2, 1), Q(2, Pi), [3, 1, 2]).
 *
 * Numerics, by surface -- one helper each, shared by the scalar builtin, the
 * packed / NDArray element kernels (ndkernels.c) and Compile[]:
 *   machine real a > 0, z >= 0:   sf_igamma_pq / sf_igamma_diff
 *                                 (sf_machine_incgamma.c: Temme's uniform
 *                                 expansion, the series, Legendre's fraction);
 *   machine complex:              sf_igamma_q_complex (Legendre's fraction or the
 *                                 series of P in (re, im) arithmetic), then
 *                                 sfx_gamma_regularized_c (sf_extra.c: Gamma(a, z)/
 *                                 Gamma(a), arb at 53 bits) where it declines and
 *                                 for real a < 0 or z < 0;
 *   arbitrary precision:          flint_num_gammareg (arb's regularized P/Q,
 *                                 acb's for complex arguments, on the
 *                                 precision ladder).
 * The machine helper declines (to the arbitrary-precision path, at 53 bits)
 * where the answer is not a normal double.
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "gammaregularized.h"
#include "sf_machine_incgamma.h"
#include "sf_extra.h"
#include "sf_scalar.h"

#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

#include "attr.h"
#include "common.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "numeric.h"
#include "ndarray.h"
#include "flint_num_bridge.h"
#include "symtab.h"
#include "../sym_names.h"

/* ---- machine helpers (also the element kernels) -------------------------- */

static bool gr_nonpos_int(double r, double i) { return i == 0.0 && r <= 0.0 && r == floor(r); }

/* Q(a, z) for machine (re, im) arguments. */
bool sf_machine_gammareg(double ar, double ai, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(zr) || !isfinite(zi)) return false;
    if (gr_nonpos_int(ar, ai)) { *rr = 0.0; *ri = 0.0; return true; }   /* 1/Gamma(a) = 0 */
    if (ai == 0.0 && zi == 0.0 && ar > 0.0 && zr >= 0.0) {
        double q;
        if (!sf_igamma_pq(ar, zr, NULL, &q)) return false;
        *rr = q; *ri = 0.0;
        return true;
    }
    /* genuinely complex arguments: the complex machine kernel first (Legendre's
     * fraction / the series of P, ~1 us), arb at 53 bits where it declines */
    if ((ai != 0.0 || zi != 0.0) && sf_igamma_q_complex(ar, ai, zr, zi, rr, ri)) return true;
    return sfx_gamma_regularized_c(ar, ai, zr, zi, rr, ri);
}

/* Q(a, z0) - Q(a, z1). */
bool sf_machine_gammareg3(double ar, double ai, double z0r, double z0i, double z1r, double z1i,
                          double* rr, double* ri) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(z0r) || !isfinite(z0i) ||
        !isfinite(z1r) || !isfinite(z1i)) return false;
    if (gr_nonpos_int(ar, ai)) { *rr = 0.0; *ri = 0.0; return true; }
    if (z0r == z1r && z0i == z1i) { *rr = 0.0; *ri = 0.0; return true; }
    if (ai == 0.0 && z0i == 0.0 && z1i == 0.0 && ar > 0.0 && z0r >= 0.0 && z1r >= 0.0) {
        double v;
        if (!sf_igamma_diff(ar, z0r, z1r, &v)) return false;
        *rr = v; *ri = 0.0;
        return true;
    }
    double ur, ui, vr, vi;
    if (!sf_machine_gammareg(ar, ai, z0r, z0i, &ur, &ui) ||
        !sf_machine_gammareg(ar, ai, z1r, z1i, &vr, &vi)) return false;
    *rr = ur - vr; *ri = ui - vi;
    if (ai == 0.0 && z0i == 0.0 && z1i == 0.0 && fabs(*ri) <= 1e-14 * fabs(*rr)) *ri = 0.0;
    return isfinite(*rr) && isfinite(*ri);
}

static bool k_gammareg_c(double ar, double ai, double zr, double zi, double* rr, double* ri) {
    return sf_machine_gammareg(ar, ai, zr, zi, rr, ri);
}
static const NDBinaryKernel NDKB_GammaRegularized = { .cplx = k_gammareg_c, .real_closed = true };

static bool k_gammareg3_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_gammareg3(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static const NDNaryKernel NDKN_GammaRegularized = { k_gammareg3_n, 3, false, 0, 0 };

/* ---- builtin ---------------------------------------------------------------- */

static bool gr_is_inf(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

/* An exact or inexact real number that is a non-positive integer. */
static bool gr_expr_nonpos_int(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer <= 0;
    if (e->type == EXPR_BIGINT) return mpz_sgn(e->data.bigint) < 0;
    if (e->type == EXPR_REAL) return e->data.real <= 0.0 && e->data.real == floor(e->data.real);
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_sgn(e->data.mpfr) <= 0 && mpfr_integer_p(e->data.mpfr);
#endif
    return false;
}

static bool gr_is_int_val(const Expr* e, int64_t v) {
    return e->type == EXPR_INTEGER && e->data.integer == v;
}

/* An exact rational number (Integer, BigInt, Rational). */
static bool gr_exact_rational(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Rational;
}

static bool gr_zero(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_REAL) return e->data.real == 0.0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_zero_p(e->data.mpfr);
#endif
    return false;
}

/* Does the expression carry an inexact number anywhere? */
static bool gr_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (gr_inexact(e->data.function.args[i])) return true;
    return false;
}

/* f[args...] for the pure function `tmpl`, evaluated. */
static Expr* gr_tmpl(const char* tmpl, Expr* const* args, size_t n) {
    Expr* f = parse_expression(tmpl);
    if (!f) return NULL;
    Expr* a[3];
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    return eval_and_free(expr_new_function(f, a, n));
}

static Expr* gr_neg(Expr* v) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                           (Expr*[]){ expr_new_integer(-1), v }, 2));
}

/* The arbitrary-precision route: every argument numeric and one inexact. */
static Expr* gr_mp(Expr* a, Expr* z0, Expr* z1) {
    long bits = 0;
    Expr* av[3] = { a, z0, z1 };
    for (int i = 0; i < 3 && av[i]; i++) {
        if (!expr_is_numeric_quantity(av[i])) return NULL;
        long b = numeric_min_inexact_bits(av[i]);
        if (b > 0 && (bits == 0 || b < bits)) bits = b;
    }
    if (bits == 0) return NULL;
    Expr* r = flint_num_gammareg(a, z0, z1);
    if (r && bits <= 53) r = numeric_lower_mpfr_to_machine(r);
    return r;
}

static Expr* builtin_gammaregularized(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n != 2 && n != 3) return builtin_arg_error("GammaRegularized", n, 2, 3);
    Expr** A = res->data.function.args;

    if (n == 3) {
        /* [a, z, z] = 0 -- except at z = 0 for a symbolic a, where the
         * reference leaves it (Q(a, 0) itself is undefined for Re a <= 0) */
        if (expr_eq(A[1], A[2]) && !(gr_zero(A[1]) && !expr_is_numeric_quantity(A[0])))
            return expr_new_integer(0);
        if (gr_is_inf(A[2]))                  /* [a, z0, Infinity] = Q(a, z0) */
            return eval_and_free(expr_new_function(expr_new_symbol("GammaRegularized"),
                                 (Expr*[]){ expr_copy(A[0]), expr_copy(A[1]) }, 2));
        if (gr_expr_nonpos_int(A[0])) return expr_new_integer(0);
        if (gr_is_int_val(A[0], 1))
            return gr_tmpl("Function[{z0, z1}, Exp[-z0] - Exp[-z1]]", A + 1, 2);
        SFMachineArgs ma;
        if (sf_machine_scalar_args(res, &ma)) {
            double rr, ri;
            if (sf_machine_gammareg3(ma.re[0], ma.im[0], ma.re[1], ma.im[1], ma.re[2], ma.im[2],
                                     &rr, &ri))
                return ma.any_complex ? sf_machine_complex_result(rr, ri) : expr_new_real(rr);
        }
        if (gr_is_inf(A[1])) {                /* [a, Infinity, z1] = -Q(a, z1) */
            if (!gr_inexact(A[0]) && !gr_inexact(A[2])) return NULL;
            Expr* r = NULL;
            double ar, z1r, q;
            bool ia = false, iz = false;
            if (sf_machine_leaf(A[0], &ar, &ia) && sf_machine_leaf(A[2], &z1r, &iz) && (ia || iz) &&
                ar > 0.0 && z1r >= 0.0 && sf_igamma_pq(ar, z1r, NULL, &q))
                return expr_new_real(-q);
            r = gr_mp(A[0], A[2], NULL);
            return r ? gr_neg(r) : NULL;
        }
        return gr_mp(A[0], A[1], A[2]);
    }

    /* two arguments */
    Expr *a = A[0], *z = A[1];
    if (gr_is_inf(z)) return expr_new_integer(0);
    if (gr_expr_nonpos_int(a))     /* 0, exact -- but 0. at an inexact z = 0. (the reference's) */
        return (z->type == EXPR_REAL && z->data.real == 0.0) ? expr_new_real(0.0) : expr_new_integer(0);
    if (gr_is_int_val(a, 1)) return gr_tmpl("Function[{z}, Exp[-z]]", &z, 1);
    if (gr_zero(z)) {
        /* Q(a, 0) = 1 for Re a > 0; Gamma(a, 0) has a pole for Re a < 0 */
        if (!expr_is_numeric_quantity(a)) return NULL;
        Expr* r = gr_tmpl("Function[{a}, Which[TrueQ[Re[a] > 0], 1, TrueQ[Re[a] < 0], ComplexInfinity, "
                          "TrueQ[Re[a] == 0], Indeterminate, True, $Failed]]", &a, 1);
        if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) { expr_free(r); return NULL; }
        return r;
    }
    SFMachineArgs ma;
    if (sf_machine_scalar_args(res, &ma)) {
        double rr, ri;
        if (sf_machine_gammareg(ma.re[0], ma.im[0], ma.re[1], ma.im[1], &rr, &ri))
            return ma.any_complex ? sf_machine_complex_result(rr, ri) : expr_new_real(rr);
    }
    if (gr_inexact(a) || gr_inexact(z)) return gr_mp(a, z, NULL);
    /* exact: a positive integer and a rational z close, E^-z sum_{k<n} z^k/k! */
    if (a->type == EXPR_INTEGER && a->data.integer >= 2 && a->data.integer <= 1000 &&
        gr_exact_rational(z))
        return gr_tmpl("Function[{n, z}, Exp[-z] Sum[z^k/k!, {k, 0, n - 1}]]", (Expr*[]){ a, z }, 2);
    return NULL;
}

void gammaregularized_init(void) {
    symtab_add_builtin("GammaRegularized", builtin_gammaregularized);
    symtab_set_docstring("GammaRegularized",
        "GammaRegularized[a, z]\n"
        "\tgives the regularized incomplete gamma function Q(a, z) = Gamma[a, z]/Gamma[a].\n"
        "GammaRegularized[a, z0, z1]\n"
        "\tgives Q(a, z0) - Q(a, z1); GammaRegularized[a, 0, z] is the lower function P(a, z).\n"
        "Numeric at machine and arbitrary precision, real and complex; threads over packed\n"
        "arrays and compiles. Q(a, 0) = 1 (Re a > 0), Q(a, Infinity) = 0, Q(1, z) = E^-z,\n"
        "Q(a, z) = 0 for a non-positive integer a.");
    symtab_get_def("GammaRegularized")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_ndarray_binary_kernel("GammaRegularized", &NDKB_GammaRegularized);
    symtab_set_ndarray_nary_kernel("GammaRegularized", &NDKN_GammaRegularized);
}
