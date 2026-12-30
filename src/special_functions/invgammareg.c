/* Mathilda -- InverseGammaRegularized, the inverse of GammaRegularized in its
 * (last) argument.
 *
 *   InverseGammaRegularized[a, s]      the x >= 0 with GammaRegularized[a, x] == s,
 *                                      i.e. Q(a, x) = s (the upper function);
 *   InverseGammaRegularized[a, z0, s]  the x with GammaRegularized[a, z0, x] == s,
 *                                      i.e. Q(a, x) = Q(a, z0) - s.  z0 = 0 inverts
 *                                      the lower function P(a, x) = s (the quantile
 *                                      of a gamma distribution).
 *
 * Exact and symbolic values (the reference system's):
 *   [a, Infinity, s] = InverseGammaRegularized[a, -s] for every s;
 *   [a, 0] = Infinity and [a, 1] = 0 for a numeric a > 0, and likewise
 *   [a, 0, 1] = Infinity, [a, 0, 0] = 0;  [1, s] = -Log[s] for an exact numeric s.
 *   Anything else exact stays unevaluated (InverseGammaRegularized[2, 1/3]); so
 *   does a real a <= 0, and a real target outside [0, 1].
 *
 * Complex arguments (an extension; the reference leaves them unevaluated): the x
 * with Q(a, x) = T (T = s, or Q(a, z0) - s) on the principal branch that is the
 * analytic continuation of the real inverse along the straight path from a real
 * base point -- see sf_igamma_inv_complex.  It stays unevaluated where the path
 * leaves the principal sheet.
 *
 * Numerics -- one helper per surface, shared by the scalar builtin, the packed /
 * NDArray kernels and Compile[]:
 *   machine:              sf_igamma_inv / sf_igamma_inv3 (sf_machine_incgamma.c:
 *                         DiDonato-Morris initial approximation, Halley's method
 *                         on ln(F/t), safeguarded by a bracket);
 *   machine complex:      sf_igamma_inv_complex / sf_igamma_inv3_complex (the
 *                         continuation, Newton in ln x on the smaller side);
 *   arbitrary precision:  flint_num_inverse_gammareg (Newton in ln x on arb's
 *                         regularized functions -- acb for complex arguments --
 *                         the precision doubled at each step from the machine
 *                         solution).
 * A machine answer that leaves the normal double range declines to the
 * arbitrary-precision path at 53 bits.
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "invgammareg.h"
#include "sf_machine_incgamma.h"
#include "sf_scalar.h"
#include "ndarray.h"

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "attr.h"
#include "common.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "numeric.h"
#include "flint_num_bridge.h"
#include "symtab.h"
#include "../sym_names.h"

/* ---- machine helpers --------------------------------------------------------- */

/* The x with Q(a, x) = s: real a > 0, 0 <= s <= 1.  s = 0 gives +inf (the
 * scalar builtin answers Infinity; a buffer declines). */
bool sf_machine_invgammareg(double a, double s, double* x) {
    return sf_igamma_inv_upper(a, s, x);
}

/* The x with Q(a, z0) - Q(a, x) = s. */
bool sf_machine_invgammareg3(double a, double z0, double s, double* x) {
    return sf_igamma_inv3(a, z0, s, x);
}

/* Complex arguments (either one with a nonzero imaginary part): the
 * continuation of the real inverse, sf_igamma_inv_complex. */
bool sf_machine_invgammareg_c(double ar, double ai, double sr, double si, double* xr, double* xi) {
    return sf_igamma_inv_complex(ar, ai, sr, si, xr, xi);
}
bool sf_machine_invgammareg3_c(double ar, double ai, double z0r, double z0i,
                               double sr, double si, double* xr, double* xi) {
    return sf_igamma_inv3_complex(ar, ai, z0r, z0i, sr, si, xr, xi);
}

static bool k_igr2(double ar, double ai, double sr, double si, double* rr, double* ri) {
    if (ai != 0.0 || si != 0.0) return sf_machine_invgammareg_c(ar, ai, sr, si, rr, ri);
    double x;
    if (!sf_machine_invgammareg(ar, sr, &x) || !isfinite(x)) return false;
    *rr = x; *ri = 0.0;
    return true;
}
/* An expensive kernel (a root solve: ~0.15 us real, ~5 us complex, an element):
 * the map threads once each worker has IGR_GRAIN elements, not at the
 * cheap-map threshold of 10^5. */
#define IGR_GRAIN 1024
static const NDBinaryKernel NDKB_InverseGammaRegularized =
    { .cplx = k_igr2, .real_closed = true, .grain = IGR_GRAIN };

static bool k_igr3(const double* re, const double* im, size_t n, double* rr, double* ri) {
    if (n != 3) return false;
    if (im[0] != 0.0 || im[1] != 0.0 || im[2] != 0.0)
        return sf_machine_invgammareg3_c(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
    double x;
    if (!sf_machine_invgammareg3(re[0], re[1], re[2], &x) || !isfinite(x)) return false;
    *rr = x; *ri = 0.0;
    return true;
}
static const NDNaryKernel NDKN_InverseGammaRegularized = { k_igr3, 3, true, 0, IGR_GRAIN };

/* ---- builtin -------------------------------------------------------------------- */

static bool igr_is_inf(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}
static bool igr_int(const Expr* e, int64_t v) { return e->type == EXPR_INTEGER && e->data.integer == v; }

/* An exact (Integer / BigInt / Rational) or numeric-constant expression? */
static bool igr_exact_numeric(const Expr* e) {
    if (e->type == EXPR_REAL) return false;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return false;
#endif
    return expr_is_numeric_quantity(e) && numeric_min_inexact_bits(e) == 0;
}

/* a provably positive real number (exact, inexact or a numeric constant) */
static bool igr_positive(const Expr* a) {
    if (a->type == EXPR_INTEGER) return a->data.integer > 0;
    if (a->type == EXPR_REAL) return a->data.real > 0.0;
#ifdef USE_MPFR
    if (a->type == EXPR_MPFR) return mpfr_sgn(a->data.mpfr) > 0;
#endif
    if (!expr_is_numeric_quantity(a)) return false;
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Positive),
                                              (Expr*[]){ expr_copy((Expr*)a) }, 1));
    bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return t;
}

static Expr* igr_real_or_inf(double x) {
    if (isinf(x)) return expr_new_symbol(SYM_Infinity);
    return expr_new_real(x);
}

/* The arbitrary-precision route: numeric arguments (real or complex), one
 * inexact; an exact complex argument stays, like an exact real one. */
static Expr* igr_mp(Expr* a, Expr* z0, Expr* s) {
    long bits = 0;
    Expr* av[3] = { a, s, z0 };
    for (int i = 0; i < 3 && av[i]; i++) {
        if (!expr_is_numeric_quantity(av[i])) return NULL;
        long b = numeric_min_inexact_bits(av[i]);
        if (b > 0 && (bits == 0 || b < bits)) bits = b;
    }
    if (bits == 0) return NULL;
    Expr* r = flint_num_inverse_gammareg(a, z0, s);
    if (r && bits <= 53) r = numeric_lower_mpfr_to_machine(r);
    return r;
}

static Expr* builtin_inversegammaregularized(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n != 2 && n != 3) return builtin_arg_error("InverseGammaRegularized", n, 2, 3);
    Expr** A = res->data.function.args;

    if (n == 3) {
        Expr *a = A[0], *z0 = A[1], *s = A[2];
        if (igr_is_inf(z0)) {                 /* Q(a, x) = -s */
            Expr* ns = expr_new_function(expr_new_symbol(SYM_Times),
                                         (Expr*[]){ expr_new_integer(-1), expr_copy(s) }, 2);
            return eval_and_free(expr_new_function(expr_new_symbol("InverseGammaRegularized"),
                                 (Expr*[]){ expr_copy(a), ns }, 2));
        }
        if (igr_int(z0, 0) && (igr_int(s, 0) || igr_int(s, 1)) && igr_positive(a))
            return igr_int(s, 0) ? expr_new_integer(0) : expr_new_symbol(SYM_Infinity);
        SFMachineArgs ma;
        if (sf_machine_scalar_args(res, &ma)) {
            double x, xi;
            if (ma.any_complex) {
                if (sf_machine_invgammareg3_c(ma.re[0], ma.im[0], ma.re[1], ma.im[1],
                                              ma.re[2], ma.im[2], &x, &xi))
                    return sf_machine_complex_result(x, xi);
            } else if (sf_machine_invgammareg3(ma.re[0], ma.re[1], ma.re[2], &x)) {
                return igr_real_or_inf(x);
            }
        }
        return igr_mp(a, z0, s);
    }

    Expr *a = A[0], *s = A[1];
    if ((igr_int(s, 0) || igr_int(s, 1)) && igr_positive(a)) {
        if (igr_int(s, 0)) return expr_new_symbol(SYM_Infinity);
        /* x = 0, inexact when a is (InverseGammaRegularized[2., 1] = 0.) */
        if (a->type == EXPR_REAL) return expr_new_real(0.0);
#ifdef USE_MPFR
        if (a->type == EXPR_MPFR) return expr_new_mpfr_from_si(0, mpfr_get_prec(a->data.mpfr));
#endif
        return expr_new_integer(0);
    }
    if (igr_int(a, 1) && igr_exact_numeric(s)) {          /* Q(1, x) = E^-x */
        Expr* l = expr_new_function(expr_new_symbol(SYM_Log), (Expr*[]){ expr_copy(s) }, 1);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ expr_new_integer(-1), l }, 2));
    }
    SFMachineArgs ma;
    if (sf_machine_scalar_args(res, &ma)) {
        double x, xi;
        if (ma.any_complex) {
            if (sf_machine_invgammareg_c(ma.re[0], ma.im[0], ma.re[1], ma.im[1], &x, &xi))
                return sf_machine_complex_result(x, xi);
        } else if (sf_machine_invgammareg(ma.re[0], ma.re[1], &x)) {
            return igr_real_or_inf(x);
        }
    }
    return igr_mp(a, NULL, s);
}

void invgammareg_init(void) {
    symtab_add_builtin("InverseGammaRegularized", builtin_inversegammaregularized);
    symtab_set_docstring("InverseGammaRegularized",
        "InverseGammaRegularized[a, s]\n"
        "\tgives the x with GammaRegularized[a, x] == s (the inverse of the upper\n"
        "\tregularized incomplete gamma function Q(a, x) in x), for a > 0, 0 <= s <= 1.\n"
        "InverseGammaRegularized[a, z0, s]\n"
        "\tgives the x with GammaRegularized[a, z0, x] == s; InverseGammaRegularized[a, 0, p]\n"
        "\tinverts the lower function P(a, x) = p (the gamma-distribution quantile).\n"
        "[a, 0] = Infinity, [a, 1] = 0, [1, s] = -Log[s], [a, Infinity, s] = [a, -s].\n"
        "Complex a, z0 or s: the principal-branch x that continues the real inverse from\n"
        "the real segment (unevaluated where that leaves the principal sheet).\n"
        "Numeric at machine and arbitrary precision; threads over packed arrays and compiles.");
    symtab_get_def("InverseGammaRegularized")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_ndarray_binary_kernel("InverseGammaRegularized", &NDKB_InverseGammaRegularized);
    symtab_set_ndarray_nary_kernel("InverseGammaRegularized", &NDKN_InverseGammaRegularized);
}
