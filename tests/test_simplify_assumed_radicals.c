/* test_simplify_assumed_radicals.c -- Simplify of rational-power radicals under
 * positivity and reality assumptions (transform_power_distribute shape (D),
 * src/simp/simp_power.c).
 *
 * A radicand that is a sum -- often a quotient in disguise, 1 + 1/x^2 =
 * (1 + x^2)/x^2 -- is brought to its factored rational normal form, and every
 * factor provably positive under the assumptions splits out of the power:
 * (P R)^e = P^e R^e for P > 0, any R, any e.  A real factor to an even power
 * splits as |f|^(k e).  Thirty identities that need it, the soundness siblings
 * that must not become 0 (a radicand split where a factor is not provably
 * positive), and leak checks.
 */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* cond) { assert_eval_eq(cond, "True", 0); }

/* the thirty identities: each difference simplifies to 0 under its assumptions */
static void test_identities(void) {
    assert_eval_eq("Simplify[(1 + 1/x^2)^(3/2) - (1 + x^2)^(3/2)/x^3, x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[1 + 1/x^2] - Sqrt[1 + x^2]/x, x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[(x + 1)/x] - Sqrt[x + 1]/Sqrt[x], x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x + 1/x] - Sqrt[x^2 + 1]/Sqrt[x], x > 0]", "0", 0);
    assert_eval_eq("Simplify[(1/x + 1/y)^(1/3) - (x + y)^(1/3)/(x y)^(1/3), x > 0 && y > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[1 - 1/x^2] - Sqrt[x^2 - 1]/x, x > 1]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[a^2 + a^2 b] - a Sqrt[1 + b], a > 0 && b > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x^3 + x^2] - x Sqrt[x + 1], x > 0]", "0", 0);
    assert_eval_eq("Simplify[(x^4 + 2 x^2 + 1)^(1/4) - Sqrt[x^2 + 1], Element[x, Reals]]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x^2 + 2 x y + y^2] - x - y, x > 0 && y > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[(x^2 - 1)/(x + 1)] - Sqrt[x - 1], x > 1]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[(x - 1)/(x^2 - 1)] - 1/Sqrt[x + 1], x > 1]", "0", 0);
    assert_eval_eq("Simplify[(1 + 1/x)^(5/2) - (x + 1)^(5/2)/x^(5/2), x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x^2/(1 + x^2)] - x/Sqrt[1 + x^2], x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x^2 y + x y^2] - Sqrt[x y] Sqrt[x + y], x > 0 && y > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[1 + 2/x + 1/x^2] - (x + 1)/x, x > 0]", "0", 0);
    assert_eval_eq("Simplify[(1 + 3/x + 3/x^2 + 1/x^3)^(1/3) - (x + 1)/x, x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[E^(2 x) + E^(2 x) y] - E^x Sqrt[1 + y], y > 0 && Element[x, Reals]]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[(a + b)^2 c] - (a + b) Sqrt[c], a > 0 && b > 0 && c > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x^(-2) + y^(-2)] - Sqrt[x^2 + y^2]/(x y), x > 0 && y > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[1 + 1/x^2] Sqrt[x^2/(1 + x^2)] - 1, x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[(1 + x)/(1 - x)] Sqrt[1 - x] - Sqrt[1 + x], 0 < x < 1]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[Pi x^2 + Pi] - Sqrt[Pi] Sqrt[1 + x^2], Element[x, Reals]]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[2 + 2/x] - Sqrt[2] Sqrt[x + 1]/Sqrt[x], x > 0]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[(x - 2)/x] - Sqrt[x - 2]/Sqrt[x], x > 0]", "0", 0);
    assert_eval_eq("Simplify[(x^6)^(1/3) - x^2, Element[x, Reals]]", "0", 0);
    assert_eval_eq("Simplify[Sqrt[x^2 + x^4] - x Sqrt[1 + x^2], x > 0]", "0", 0);
    assert_eval_eq("Simplify[(x^5 + x^3)^(1/3) - x (x^2 + 1)^(1/3), x > 0]", "0", 0);
    assert_eval_eq("Simplify[(27 x^3 + 27 x^3/y)^(1/3) - 3 x (1 + 1/y)^(1/3), x > 0 && y > 0]", "0", 0);
    assert_eval_eq("Simplify[((x^2 + 1)^3/x^6)^(1/2) - (x^2 + 1)^(3/2)/x^3, x > 0]", "0", 0);
}

/* soundness siblings: not zero, and not simplified to 0 */
static void test_soundness(void) {
    assert_true("!PossibleZeroQ[Sqrt[(x - 2) (x - 3)] - Sqrt[x - 2] Sqrt[x - 3]] && (Simplify[Sqrt[(x - 2) (x - 3)] - Sqrt[x - 2] Sqrt[x - 3], x > 0]) =!= 0");
    assert_true("!PossibleZeroQ[Sqrt[1 + 1/x^2] - Sqrt[1 + x^2]/x] && (Simplify[Sqrt[1 + 1/x^2] - Sqrt[1 + x^2]/x]) =!= 0");
    /* the identity fails for x < 0 (Sqrt[x^2] = -x there) */
    assert_true("(Simplify[Sqrt[1 + 1/x^2] - Sqrt[1 + x^2]/x, x < 0]) =!= 0");
    /* a real factor to an even power is |f|^k, never f^k */
    assert_eval_eq("Simplify[Sqrt[x^2 + 2 x y + y^2], Element[x | y, Reals]]", "Abs[x + y]", 0);
    assert_eval_eq("Simplify[(x^4)^(1/4) - x, Element[x, Reals]]", "-x + Abs[x]", 0);
    assert_eval_eq("Simplify[Sqrt[(x - 1)^2], Element[x, Reals]]", "Abs[-1 + x]", 0);
    assert_eval_eq("Simplify[Sqrt[(x - 1)^2], x > 1]", "-1 + x", 0);
    /* no reality assumption: x^6 is not split */
    assert_eval_eq("Simplify[(x^6)^(1/3), Element[x, Complexes]]", "(x^6)^(1/3)", 0);
    /* an exponential radicand: shape (D)'s FactorList[-1 + E^(3 x)] recursed
     * to $RecursionLimit (facpoly_list.c refactor), which hung
     * Integrate[x/(E^(3 x) - 1)^(1/3), {x, 0, Infinity}] for 20+ minutes */
    assert_true("Head[TimeConstrained[Simplify[(E^(3 x) - 1)^(1/3), x > 0], 20]] === Power");
    assert_true("Head[TimeConstrained[Simplify[x/(E^(3 x) - 1)^(1/3), x > 0], 20]] === Times");
}

static void test_no_leaks(void) {
    assert_eval_leak_free("Simplify[(1 + 1/x^2)^(3/2) - (1 + x^2)^(3/2)/x^3, x > 0]");
    assert_eval_leak_free("Simplify[Sqrt[(x - 2) (x - 3)] - Sqrt[x - 2] Sqrt[x - 3], x > 0]");
    assert_eval_leak_free("Simplify[Sqrt[x^2 + 2 x y + y^2], Element[x | y, Reals]]");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    TEST(test_identities);
    TEST(test_soundness);
    TEST(test_no_leaks);
    printf("All assumed-radical Simplify tests passed.\n");
    return 0;
}
