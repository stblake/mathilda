/* test_trager_adversarial_r3.c
 *
 * Regression tests for the third adversarial review of Integrate's
 * Method -> "Trager" (docs/notes/TRAGER_ADVERSARIAL_R3.md, findings D01-D12).
 * One group per finding, each its own ctest (argv[1] = the group name), so a
 * slow group does not hide a fast one.
 *
 * Values are compared exactly or to many digits at exact points (never
 * against a timing), so the suite is load-independent.
 */
#include "trager_test_utils.h"

/* E1 of SI2_EXAMPLES: the pinned-cut answer, integrated once per process */
static void define_helpers(void) {
    char* r = tr_eval(
        "r3f1 = x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4); "
        "r3F1 := r3F1 = Integrate[r3f1, x, Method -> \"Trager\"]; "
        /* |a - b| < 10^-15 at 30 digits */
        "r3Close[a_, b_] := With[{d = N[a - b, 30]}, NumberQ[d] && Abs[d] < 10^-15]; "
        "True");
    free(r);
}

/* D01: the value of a pinned-cut antiderivative at its own pin point.  The
 * second argument of the pinned ArcTan is zero there only as an unsimplified
 * radical expression, and the two-argument ArcTan took the quadrant from the
 * sign of its machine value (rounding noise): -Pi where it is Pi, so F(2) was
 * off by 2 Pi c.  The quadrant of exact arguments is now proved
 * (flint_cert_real_sign). */
static void test_d01(void) {
    /* the evaluator: an unsimplified zero whose machine value is noise */
    TR_EQ("ArcTan[-1, 5 + 2 Sqrt[6] - (Sqrt[2] + Sqrt[3])^2]", "Pi");
    TR_EQ("ArcTan[-1, (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]]", "Pi");
    TR_EQ("ArcTan[1, (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]]", "0");
    TR_EQ("ArcTan[-Sqrt[2], -Sqrt[2]]", "-3/4 Pi");
    /* E1: the answer is continuous at its pin points 2 and -7, at the point too */
    TR_TRUE("Sort[Cases[r3F1, UnitStep[a_] :> (x /. Solve[a == 0, x][[1]]), Infinity]] === {-7, 2}");
    TR_TRUE("r3Close[r3F1 /. x -> 2, r3F1 /. x -> 2 - 10^-20] && r3Close[r3F1 /. x -> 2, r3F1 /. x -> 2 + 10^-20]");
    TR_TRUE("r3Close[r3F1 /. x -> -7, r3F1 /. x -> -7 - 10^-20] && r3Close[r3F1 /. x -> -7, r3F1 /. x -> -7 + 10^-20]");
    /* F(3) - F(2) is the integral over [2, 3] */
    TR_TRUE("Abs[N[(r3F1 /. x -> 3) - (r3F1 /. x -> 2), 20] - NIntegrate[r3f1, {x, 2, 3}, WorkingPrecision -> 25]] < 10^-15");
}

/* D02: the one-sided limits at a pin point.  Limit's branch-cut layer read
 * the side of the cut off the machine value of v(q), an unsimplified zero, so
 * it did not see that the ArcTan sits on its cut, substituted, and took the
 * principal value from the wrong side. */
static void test_d02(void) {
    TR_EQ("Limit[ArcTan[-1 - x, (x - 2) Sqrt[x] + (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]], x -> 2, Direction -> -1]", "Pi");
    TR_EQ("Limit[ArcTan[-1 - x, (x - 2) Sqrt[x] + (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]], x -> 2, Direction -> 1]", "-Pi");
    TR_TRUE("r3Close[Limit[r3F1, x -> 2, Direction -> -1], r3F1 /. x -> 2 + 10^-20]");
    TR_TRUE("r3Close[Limit[r3F1, x -> 2, Direction -> 1], r3F1 /. x -> 2 - 10^-20]");
    TR_TRUE("r3Close[Limit[r3F1, x -> -7, Direction -> -1], r3F1 /. x -> -7 + 10^-20]");
    TR_TRUE("r3Close[Limit[r3F1, x -> -7, Direction -> 1], r3F1 /. x -> -7 - 10^-20]");
}

#define R3_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    R3_GROUP("d01", test_d01);
    R3_GROUP("d02", test_d02);
    printf("trager_adversarial_r3 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
