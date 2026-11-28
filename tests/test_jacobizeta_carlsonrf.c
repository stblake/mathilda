/* JacobiZeta[phi, m] and CarlsonRF[x, y, z]: the builtins (they were not
 * defined at all), their attributes, exact values, accuracy against 30 digits,
 * and the five machine surfaces bit for bit. */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include "test_nd_surfaces.h"

#include <stdio.h>

static void test_jz_rf_basics(void) {
    assert_eval_eq("Attributes[JacobiZeta]", "{Listable, NumericFunction, Protected}", 0);
    assert_eval_eq("Attributes[CarlsonRF]", "{Listable, NumericFunction, Orderless, Protected}", 0);
    assert_eval_eq("{JacobiZeta[0, m], JacobiZeta[x, 0], JacobiZeta[x, m]}", "{0, 0, JacobiZeta[x, m]}", 0);
    assert_eval_eq("{CarlsonRF[4, 4, 4], CarlsonRF[x, x, x]}", "{1/2, CarlsonRF[x, x, x]}", 0);
    assert_eval_eq("Length[JacobiZeta[{0.3, 0.7}, 0.5]] == 2 && NumberQ[CarlsonRF[{1., 2.}, 2., 3.][[1]]]", "True", 0);
    assert_eval_eq("Abs[JacobiZeta[0.3, 0.5] - N[JacobiZeta[3/10, 1/2], 30]] < 3*10^-17", "True", 0);
    assert_eval_eq("Abs[CarlsonRF[1., 2., 3.] - N[CarlsonRF[1, 2, 3], 30]] < 2*10^-16", "True", 0);
    assert_eval_eq("Abs[CarlsonRF[0., 0.7, 1.] - EllipticK[0.3]] < 10^-15", "True", 0);
    /* small m: the nome series, not the cancelling difference */
    assert_eval_eq("Abs[JacobiZeta[0.3, 1.*^-6] / N[JacobiZeta[3/10, SetPrecision[1.*^-6, Infinity]], 30] - 1]"
                   " < 10^-15", "True", 0);
    assert_eval_eq("Head[CarlsonRF[-1., 2., 3.]]", "Complex", 0);
    assert_eval_eq("Abs[CarlsonRF[-1., 2., 3.] - N[CarlsonRF[-1, 2, 3], 30]] < 10^-15", "True", 0);
    assert_eval_eq("Abs[JacobiZeta[0.3, 1.5] - N[JacobiZeta[3/10, 3/2], 30]] < 10^-15", "True", 0);
    assert_eval_eq("Precision[N[JacobiZeta[1/3, 1/4], 30]] >= 29", "True", 0);
}

static void test_jz_rf_surfaces(void) {
    nd_surfaces_install();
    assert_nd_surfaces("JacobiZeta[#, 0.5] &", "{0.3, 1.7, -2.5, 4.25, 0.}");
    assert_nd_surfaces("JacobiZeta[0.7, #] &", "{0.3, 0.95, -1.5, 0., 0.001}");
    assert_nd_surfaces("CarlsonRF[#, 2., 3.] &", "{0.3, 1.7, 2.5, 4.25, 0.}");
    assert_nd_surfaces("CarlsonRF[1., #, 3.] &", "{0.3, 1.7, 2.5, 4.25, 0.}");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_jz_rf_basics);
    TEST(test_jz_rf_surfaces);
    printf("All JacobiZeta / CarlsonRF tests passed.\\n");
    return 0;
}
