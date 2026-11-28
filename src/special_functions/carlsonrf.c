/* Mathilda -- CarlsonRF[x, y, z], Carlson's elliptic integral of the first kind
 *
 *     R_F(x, y, z) = 1/2 Int_0^Infinity dt / Sqrt[(t + x)(t + y)(t + z)],
 *
 * symmetric in its three arguments; R_F(0, 1 - m, 1) = EllipticK[m].
 *
 * Exact values: R_F(x, x, x) = 1/Sqrt[x] for a number x != 0.  Everything else
 * exact stays symbolic.
 *
 * Numerics.  One machine helper, sf_machine_carlson_rf, serves the scalar
 * builtin, the packed / NDArray n-ary kernel and Compile[] (src/ndkernels.c),
 * so the surfaces agree bit for bit: for real x, y, z >= 0 (at most one zero)
 * the duplication algorithm the Legendre forms already use
 * (elliptic_machine_carlson_rf, src/special_functions/elliptic.c); for a
 * negative or complex argument arb's acb_elliptic_rf at 53 bits, which takes
 * Carlson's principal branch.  Arbitrary precision: the same arb function on the
 * precision ladder.
 *
 * Attributes: Listable, NumericFunction, Orderless (R_F is symmetric), Protected.
 */
#include "carlsonrf.h"

#include <math.h>
#include <stdbool.h>

#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "numeric.h"
#include "symtab.h"
#include "flint_num_bridge.h"
#include "sf_scalar.h"
#include "elliptic.h"
#include "../sym_names.h"

/* (re, im) pairs in ascending order of re, then im */
static void rf_sort(double* r, double* i) {
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 2 - a; b++)
            if (r[b] > r[b + 1] || (r[b] == r[b + 1] && i[b] > i[b + 1])) {
                double t = r[b]; r[b] = r[b + 1]; r[b + 1] = t;
                t = i[b]; i[b] = i[b + 1]; i[b + 1] = t;
            }
}

/* The arguments are put in one canonical order first: R_F is symmetric, but
 * the duplication algorithm's rounding is not, and the head is Orderless -- the
 * scalar call sees its arguments sorted while a buffer or Compile[] sees them
 * as written.  Sorting here makes every surface compute the same thing. */
bool sf_machine_carlson_rf(double xr, double xi, double yr, double yi, double zr, double zi,
                           double* rr, double* ri) {
    if (!isfinite(xr) || !isfinite(xi) || !isfinite(yr) || !isfinite(yi) ||
        !isfinite(zr) || !isfinite(zi)) return false;
    double R[3] = { xr, yr, zr }, I[3] = { xi, yi, zi };
    rf_sort(R, I);
    xr = R[0]; yr = R[1]; zr = R[2]; xi = I[0]; yi = I[1]; zi = I[2];
    bool real = xi == 0.0 && yi == 0.0 && zi == 0.0;
    double v;
    if (real && elliptic_machine_carlson_rf(xr, yr, zr, &v)) {
        *rr = v; *ri = 0.0;
        return true;
    }
    double vr, vi;
    if (!flint_carlson_rf_d(xr, xi, yr, yi, zr, zi, &vr, &vi)) return false;
    /* all real and >= 0: the integrand is real (a double zero is a pole) */
    if (real && xr >= 0.0 && yr >= 0.0 && zr >= 0.0) vi = 0.0;
    *rr = vr; *ri = vi;
    return true;
}

Expr* builtin_carlsonrf(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    Expr** a = res->data.function.args;
    SFMachineArgs ma;
    if (sf_machine_scalar_args(res, &ma)) {
        double vr, vi;
        if (sf_machine_carlson_rf(ma.re[0], ma.im[0], ma.re[1], ma.im[1], ma.re[2], ma.im[2],
                                  &vr, &vi))
            return (!ma.any_complex && vi == 0.0) ? expr_new_real(vr)
                                                  : sf_machine_complex_result(vr, vi);
    }
    /* R_F(x, x, x) = x^(-1/2) */
    if (expr_eq(a[0], a[1]) && expr_eq(a[1], a[2]) && expr_is_numeric_quantity(a[0]) &&
        !(a[0]->type == EXPR_INTEGER && a[0]->data.integer == 0)) {
        Expr* pa[2] = { expr_copy(a[0]), expr_new_function(expr_new_symbol(SYM_Rational),
                            (Expr*[]){ expr_new_integer(-1), expr_new_integer(2) }, 2) };
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), pa, 2));
    }
    if (flint_num_call_inexact(res))
        return flint_num_for_call(flint_num_carlson_rf(a[0], a[1], a[2]), res);
    return NULL;
}

void carlsonrf_init(void) {
    symtab_add_builtin("CarlsonRF", builtin_carlsonrf);
    symtab_get_def("CarlsonRF")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_ORDERLESS | ATTR_PROTECTED);
    symtab_set_docstring("CarlsonRF",
        "CarlsonRF[x, y, z]\n\tCarlson's elliptic integral of the first kind,\n"
        "\tR_F(x, y, z) = 1/2 Integrate[1/Sqrt[(t + x)(t + y)(t + z)], {t, 0, Infinity}].\n"
        "\tSymmetric in x, y, z; CarlsonRF[0, 1 - m, 1] = EllipticK[m].");
}
