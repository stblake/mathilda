/* Mathilda -- InverseBetaRegularized, the inverse of BetaRegularized in its
 * (first, resp. second) argument.
 *
 *   InverseBetaRegularized[s, a, b]      the x in [0, 1] with BetaRegularized[x, a, b] == s
 *                                        (the quantile of a beta distribution);
 *   InverseBetaRegularized[z0, s, a, b]  the x with BetaRegularized[z0, x, a, b] == s,
 *                                        i.e. I_x(a, b) = I_z0(a, b) + s.
 *
 * Exact values (the reference system's), for exact rational targets in (0, 1):
 *   a = b = 1/2              Sin[Pi s/2]^2  (InverseBetaRegularized[1/3, 1/2, 1/2] = 1/4);
 *   positive integers a, b <= 50
 *                            the root in (0, 1) of the polynomial
 *                            den(s) I_x(a, b) - num(s), as a Root object (which
 *                            reduces itself to radicals or a rational where it
 *                            can: InverseBetaRegularized[1/3, 1, 2] = (3 - Sqrt[6])/3);
 *   a = 1/2, b = n <= 50     (1 - 2 y)^2, y = InverseBetaRegularized[(1 - s)/2, n, n];
 *   a = n, b = 1/2           4 y (1 - y), y = InverseBetaRegularized[s/2, n, n];
 *   s = 0, 1                 0, 1 (numeric a, b > 0);
 *   [z0, s, a, b]            InverseBetaRegularized[I_z0(a, b) + s, a, b] where that
 *                            target is an exact rational in [0, 1] and closes.
 * Anything else exact stays unevaluated, as do complex arguments, parameters
 * <= 0, and targets outside [0, 1].
 *
 * Numerics -- one helper per surface, shared by the scalar builtin, the packed /
 * NDArray kernels and Compile[]:
 *   machine:              sf_ibeta_inv / sf_ibeta_inv4 (sf_machine_incbeta.c);
 *   arbitrary precision:  flint_num_inverse_betareg (Newton in ln x on arb's
 *                         regularized incomplete beta, the precision doubled at
 *                         each step from the machine solution).
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "invbetareg.h"
#include "sf_machine_incbeta.h"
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
#include "arithmetic.h"
#include "flint_num_bridge.h"
#include "symtab.h"
#include "sym_intern.h"
#include "../sym_names.h"

/* ---- machine helpers --------------------------------------------------------- */

bool sf_machine_invbetareg(double s, double a, double b, double* x) {
    if (!(s >= 0.0) || !(s <= 1.0)) return false;
    return sf_ibeta_inv(a, b, s, 1.0 - s, x);
}

bool sf_machine_invbetareg4(double z0, double s, double a, double b, double* x) {
    return sf_ibeta_inv4(z0, s, a, b, x);
}

/* One kernel, both arities (as BetaRegularized's): real only. */
static bool k_ibr_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    for (size_t i = 0; i < n; i++) if (im[i] != 0.0) return false;
    double x;
    bool ok = n == 3 ? sf_machine_invbetareg(re[0], re[1], re[2], &x)
            : n == 4 ? sf_machine_invbetareg4(re[0], re[1], re[2], re[3], &x) : false;
    if (!ok || !isfinite(x)) return false;
    *rr = x; *ri = 0.0;
    return true;
}
static const NDNaryKernel NDKN_InverseBetaRegularized = { k_ibr_n, 3, true, 4, 0 };

/* ---- builtin -------------------------------------------------------------------- */

static bool ibr_int(const Expr* e, int64_t v) { return e->type == EXPR_INTEGER && e->data.integer == v; }

static bool ibr_exact_rational(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Rational;
}

static bool ibr_half(const Expr* e) {
    int64_t p, q;
    return is_rational((Expr*)e, &p, &q) && p == 1 && q == 2;
}

/* a positive integer <= 50 (the reference's bound for the exact forms) */
static bool ibr_small_int(const Expr* e, int64_t* v) {
    if (e->type != EXPR_INTEGER || e->data.integer < 1 || e->data.integer > 50) return false;
    *v = e->data.integer;
    return true;
}

static bool ibr_positive(const Expr* a) {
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

/* 0 < s < 1 for an exact rational s */
static bool ibr_in_open_unit(const Expr* s) {
    int64_t p, q;
    if (s->type == EXPR_INTEGER) return false;
    if (!is_rational((Expr*)s, &p, &q)) {
        /* a BigInt-part rational: ask the evaluator */
        Expr* t = parse_expression("Function[{s}, 0 < s < 1]");
        Expr* r = eval_and_free(expr_new_function(t, (Expr*[]){ expr_copy((Expr*)s) }, 1));
        bool ok = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
        if (r) expr_free(r);
        return ok;
    }
    return q > 0 && p > 0 && p < q;
}

static Expr* ibr_tmpl(const char* tmpl, Expr* const* args, size_t n) {
    Expr* f = parse_expression(tmpl);
    if (!f) return NULL;
    Expr* a[4];
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    return eval_and_free(expr_new_function(f, a, n));
}

static bool ibr_head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

/* The exact forms of InverseBetaRegularized[s, a, b], 0 < s < 1 rational. */
static Expr* ibr_exact(Expr* s, Expr* a, Expr* b) {
    int64_t na, nb;
    if (ibr_half(a) && ibr_half(b))
        return ibr_tmpl("Function[{s}, Sin[Pi s/2]^2]", &s, 1);
    if (ibr_small_int(a, &na) && ibr_small_int(b, &nb))
        return ibr_tmpl(
            "Function[{s, a, b}, Module[{x, p}, "
            "p = Expand[Denominator[s] Sum[Binomial[a + b - 1, j] x^j (1 - x)^(a + b - 1 - j), "
            "{j, a, a + b - 1}] - Numerator[s]]; "
            "Root[Function @@ {x, p}, CountRoots[p, {x, -Infinity, 0}] + 1]]]",
            (Expr*[]){ s, a, b }, 3);
    if (ibr_half(a) && ibr_small_int(b, &nb))
        return ibr_tmpl("Function[{s, n}, (1 - 2 InverseBetaRegularized[(1 - s)/2, n, n])^2]",
                        (Expr*[]){ s, b }, 2);
    if (ibr_small_int(a, &na) && ibr_half(b))
        return ibr_tmpl("Function[{s, n}, With[{y = InverseBetaRegularized[s/2, n, n]}, 4 y (1 - y)]]",
                        (Expr*[]){ s, a }, 2);
    return NULL;
}

static Expr* ibr_mp(Expr* z0, Expr* s, Expr* a, Expr* b) {
    long bits = 0;
    Expr* av[4] = { s, a, b, z0 };
    for (int i = 0; i < 4 && av[i]; i++) {
        if (!expr_is_numeric_quantity(av[i])) return NULL;
        long bb = numeric_min_inexact_bits(av[i]);
        if (bb > 0 && (bits == 0 || bb < bits)) bits = bb;
    }
    if (bits == 0) return NULL;
    Expr* r = flint_num_inverse_betareg(z0, s, a, b);
    if (r && bits <= 53) r = numeric_lower_mpfr_to_machine(r);
    return r;
}

static Expr* builtin_inversebetaregularized(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n != 3 && n != 4) return builtin_arg_error("InverseBetaRegularized", n, 3, 4);
    Expr** A = res->data.function.args;
    SFMachineArgs ma;
    if (sf_machine_scalar_args(res, &ma)) {
        if (ma.any_complex) return NULL;
        double x;
        bool ok = n == 3 ? sf_machine_invbetareg(ma.re[0], ma.re[1], ma.re[2], &x)
                         : sf_machine_invbetareg4(ma.re[0], ma.re[1], ma.re[2], ma.re[3], &x);
        if (ok) return expr_new_real(x);
    }
    if (n == 3) {
        Expr *s = A[0], *a = A[1], *b = A[2];
        if ((ibr_int(s, 0) || ibr_int(s, 1)) && ibr_positive(a) && ibr_positive(b))
            return expr_new_integer(s->data.integer);
        if (ibr_exact_rational(s) && ibr_in_open_unit(s) && ibr_exact_rational(a) &&
            ibr_exact_rational(b))
            return ibr_exact(s, a, b);
        return ibr_mp(NULL, s, a, b);
    }
    Expr *z0 = A[0], *s = A[1], *a = A[2], *b = A[3];
    if (ibr_exact_rational(z0) && ibr_exact_rational(s) && ibr_exact_rational(a) &&
        ibr_exact_rational(b)) {
        if (ibr_int(s, 0) && ibr_positive(a) && ibr_positive(b)) return expr_copy(z0);
        /* the target I_z0(a, b) + s, when it is an exact rational in [0, 1] */
        Expr* t = ibr_tmpl("Function[{z0, s, a, b}, BetaRegularized[z0, a, b] + s]",
                           (Expr*[]){ z0, s, a, b }, 4);
        Expr* out = NULL;
        if (t && ibr_exact_rational(t) &&
            (ibr_int(t, 0) || ibr_int(t, 1) || ibr_in_open_unit(t))) {
            Expr* r = eval_and_free(expr_new_function(expr_new_symbol("InverseBetaRegularized"),
                                    (Expr*[]){ expr_copy(t), expr_copy(a), expr_copy(b) }, 3));
            if (r && !ibr_head_is(r, intern_symbol("InverseBetaRegularized"))) out = r;
            else if (r) expr_free(r);
        }
        if (t) expr_free(t);
        return out;
    }
    return ibr_mp(z0, s, a, b);
}

void invbetareg_init(void) {
    symtab_add_builtin("InverseBetaRegularized", builtin_inversebetaregularized);
    symtab_set_docstring("InverseBetaRegularized",
        "InverseBetaRegularized[s, a, b]\n"
        "\tgives the x in [0, 1] with BetaRegularized[x, a, b] == s (the inverse of the\n"
        "\tregularized incomplete beta function in x; the beta-distribution quantile), a, b > 0.\n"
        "InverseBetaRegularized[z0, s, a, b]\n"
        "\tgives the x with BetaRegularized[z0, x, a, b] == s.\n"
        "Exact for rational s with integer a, b <= 50 (a Root object), a = b = 1/2\n"
        "(Sin[Pi s/2]^2), and one of a, b = 1/2 with the other an integer. Numeric at\n"
        "machine and arbitrary precision; threads over packed arrays and compiles.");
    symtab_get_def("InverseBetaRegularized")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_ndarray_nary_kernel("InverseBetaRegularized", &NDKN_InverseBetaRegularized);
}
