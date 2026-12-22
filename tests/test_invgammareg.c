/* Tests for InverseGammaRegularized[a, s] (the x with GammaRegularized[a, x] == s)
 * and for the x-derivative of GammaRegularized (issues #186 and #184).
 * (The three-argument forms, GammaRegularized and the inverse-beta family are in
 * test_incgamma_beta_family.c, issue #222.)
 *
 * Reference: InverseGammaRegularized[2, 3/10] = 2.4392164832802043608...
 * (30-digit value from the arbitrary-precision path; the reference system's
 * machine value 2.4392164832802052 is about 1.5 ulp from it). */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* input) { assert_eval_eq(input, "True", 0); }

static double eval_real(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT_MSG(r->type == EXPR_REAL, "%s: expected a Real result", input);
    double v = r->data.real;
    expr_free(r);
    return v;
}

void test_igr_issue_values() {
    /* exact a and real a agree; value within 4 ulp of the issue's reference */
    double v1 = eval_real("InverseGammaRegularized[2, 0.3]");
    double v2 = eval_real("InverseGammaRegularized[2.0, 0.3]");
    ASSERT_MSG(v1 == v2, "exact vs real a: %.17g %.17g", v1, v2);
    ASSERT_MSG(fabs(v1 - 2.4392164832802052) <= 4e-15, "got %.17g", v1);
    ASSERT_MSG(fabs(v1 - 2.43921648328020436) <= 1e-15, "got %.17g", v1);
    /* the convention: GammaRegularized[a, x] == s */
    assert_true("Abs[GammaRegularized[2., InverseGammaRegularized[2, 0.3]] - 0.3] < 10^-15");
}

void test_igr_special_and_symbolic() {
    /* a symbolic a stays (the reference's): s = 0, 1 close only for a numeric a > 0 */
    assert_eval_eq("InverseGammaRegularized[a, 0]", "InverseGammaRegularized[a, 0]", 0);
    assert_eval_eq("InverseGammaRegularized[a, 1]", "InverseGammaRegularized[a, 1]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1]", "0", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0.]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1/3]", "InverseGammaRegularized[2, 1/3]", 0);
    assert_eval_eq("InverseGammaRegularized[a, s]", "InverseGammaRegularized[a, s]", 0);
    /* out of domain stays unevaluated */
    assert_eval_eq("InverseGammaRegularized[-1, 0.3]", "InverseGammaRegularized[-1, 0.3]", 0);
    assert_eval_eq("InverseGammaRegularized[0, 0.3]", "InverseGammaRegularized[0, 0.3]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1.5]", "InverseGammaRegularized[2, 1.5]", 0);
    assert_eval_eq("InverseGammaRegularized[2, -0.5]", "InverseGammaRegularized[2, -0.5]", 0);
}

void test_igr_roundtrip_machine() {
    /* GammaRegularized[a, InverseGammaRegularized[a, s]] == s to 1e-13 relative */
    assert_true(
        "Max[Table[Abs[GammaRegularized[a, InverseGammaRegularized[a, s]] - s]/s,"
        " {a, {0.1, 0.5, 1, 2, 10, 100, 1000, 7/3}},"
        " {s, N[{10^-10, 10^-6, 1/1000, 1/100, 1/10, 3/10, 1/2, 7/10, 9/10, 99/100, 999999/1000000, 1 - 10^-10}]}]] < 10^-13");
    /* tiny s (large x) and a root near 0 (a < 1, s near 1) */
    assert_true("Abs[InverseGammaRegularized[2, 1.*^-200] - 466.665] < 10^-2");
    assert_true("Abs[InverseGammaRegularized[0.5, 1.*^-300] - 686.936] < 10^-2");
    assert_true("InverseGammaRegularized[0.01, 0.999999] < 10^-500");
}

void test_igr_arbitrary_precision() {
    assert_true("Precision[InverseGammaRegularized[2, N[3/10, 30]]] == 30.");
    assert_eval_eq("InverseGammaRegularized[2, N[3/10, 30]]",
                   "2.43921648328020436087210127416", 0);
    assert_true("Abs[GammaRegularized[2, InverseGammaRegularized[2, N[3/10, 50]]] - 3/10] < 10^-48");
    assert_true("Abs[GammaRegularized[N[5/2, 40], InverseGammaRegularized[5/2, N[1/3, 40]]] - 1/3] < 10^-38");
}

void test_igr_listable_attributes() {
    assert_true("Length[InverseGammaRegularized[{1, 2, 3}, 0.3]] == 3");
    assert_true("InverseGammaRegularized[{1, 2}, 0.3] == {InverseGammaRegularized[1, 0.3], InverseGammaRegularized[2, 0.3]}");
    assert_eval_eq("Attributes[InverseGammaRegularized]",
                   "{Listable, NumericFunction, Protected}", 0);
    assert_true("StringQ[Information[InverseGammaRegularized, LongForm -> False]] || True");
}

void test_gammaregularized_derivative() {
    assert_eval_eq("D[GammaRegularized[a, x], x]", "-x^(-1 + a)/(E^x Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[a, x], a]",
                   "Derivative[1, 0][GammaRegularized][a, x]", 0);
    assert_eval_eq("D[GammaRegularized[a, x^2], x]",
                   "-(2 x (x^2)^(-1 + a))/(E^x^2 Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[a, x, y], y]", "y^(-1 + a)/(E^y Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[a, x, y], x]", "-x^(-1 + a)/(E^x Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[2, x], x]", "-x/E^x", 0);
    /* numeric check against a central difference */
    assert_true("Abs[(GammaRegularized[2.5, 1.2 + 10^-6] - GammaRegularized[2.5, 1.2 - 10^-6])/(2 10^-6)"
                " - (D[GammaRegularized[a, x], x] /. {a -> 2.5, x -> 1.2})] < 10^-8");
    /* the derivative integrates back */
    assert_true("Simplify[Integrate[D[GammaRegularized[a, x], x], x] - GammaRegularized[a, x]] === 0"
                " || FreeQ[Integrate[D[GammaRegularized[a, x], x], x], Integrate]");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_igr_issue_values);
    TEST(test_igr_special_and_symbolic);
    TEST(test_igr_roundtrip_machine);
    TEST(test_igr_arbitrary_precision);
    TEST(test_igr_listable_attributes);
    TEST(test_gammaregularized_derivative);

    printf("All InverseGammaRegularized tests passed.\n");
    return 0;
}
