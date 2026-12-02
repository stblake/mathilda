/* test_exponent_generators.c
 *
 * Two fixes found on FeynCalc's FactorList2 self-check (FCFeynmanRegularize-
 * Divergence took 3-6 s; the reference 0.06 s).  Expected values computed by
 * the reference kernel.
 *
 *  1. Together and Cancel read b^(n + k t) as b^n (b^t)^k (expsplit.c, as
 *     Factor already did), so x^(-2 e) and x^(-1 - 2 e) share the generator
 *     x^(-e): Together[2 x^(-2 e) - 2 x x^(-1 - 2 e)] is 0, not a quotient
 *     over the "LCM" x^(1 + 4 e).
 *
 *  2. Simplify's prime-power rebase (64^x -> 2^(6 x)) tested an integer base
 *     by trial division up to its square root: 33M divisions per pass for a
 *     16-digit base, which the check substitutes as random primes.  It now
 *     takes exact integer roots.
 */

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <time.h>

static void test_together_exponent_generators(void) {
    assert_eval_eq("Together[2 x^(-2 e) - 2 x x^(-1 - 2 e)]", "0", 0);
    assert_eval_eq("Together[2^n + 2^(n + 1)]", "3 2^n", 0);
    assert_eval_eq("Together[x^e/(x^(e + 1) + x^e)]", "1/(1 + x)", 0);
    assert_eval_eq("Together[2 X^(-2 e) - (2 X + 2 Y) X^(-1 - 2 e)]", "-2 X^(-1 - 2 e) Y", 0);
    assert_eval_eq("Simplify[2 (5 + 7 s)^(-2 e) - (10 + 14 s) (5 + 7 s)^(-1 - 2 e)]", "0", 0);
}

static void test_prime_rebase(void) {
    assert_eval_eq("Simplify[64^x 2^y]", "2^(6 x + y)", 0);
    assert_eval_eq("Simplify[49^x 7^y]", "7^(2 x + y)", 0);
    assert_eval_eq("Simplify[12^x]", "12^x", 0);
    clock_t t0 = clock();
    assert_eval_eq("Simplify[(4445811199353361^(3 e) - 4445811199353361^(3 e) (1 + q))/q]",
                   "-4445811199353361^(3 e)", 0);
    double secs = (double)(clock() - t0) / CLOCKS_PER_SEC;
    ASSERT_MSG(secs < 0.5, "Simplify with a 16-digit power base took %.2f s", secs);
}

static void test_assumed_positive_power_split(void) {
    /* (a b)^c = a^c b^c for a > 0 by assumption (simp_power.c): FeynCalc's
     * projectivity check depended on it whenever its random primes made the
     * F polynomial negative (FCFeynmanFindDivergences then listed regions
     * that are not divergent). Reference values. */
    assert_eval_eq("Simplify[(-la^4)^s la^(-4 s), Assumptions -> la > 0]", "(-1)^s", 0);
    assert_eval_eq("Simplify[(-5 la^4)^s la^(-4 s), Assumptions -> la > 0]", "(-5)^s", 0);
    assert_eval_eq("Simplify[(-la^4 x)^s la^(-4 s), Assumptions -> la > 0]", "(-x)^s", 0);
    assert_eval_eq("Simplify[(la x)^s la^(-s), Assumptions -> la > 0]", "x^s", 0);
    assert_eval_eq("Simplify[(-la)^s la^(-s), Assumptions -> la > 0]", "(-1)^s", 0);
    /* not positive by assumption: no split */
    assert_eval_eq("Simplify[(-la^4)^s la^(-4 s)]", "(-la^4)^s/la^(4 s)", 0);
}

static void test_numeric_basis_keeps_symbolic_powers(void) {
    /* The numeric-power-basis pre-pass (4 = 2^2 here) abstracts only the
     * numeric-base powers: (la^2)^ep reaches the core whole, so the la > 0
     * rules still split it. Abstracted, la survived and FeynCalc's
     * FCFeynmanProjectiveQ reported spurious divergent regions
     * (FCFeynmanFindDivergences ID2/3). Reference values. */
    assert_eval_eq("Simplify[4^ep (la^2)^ep + 2^(2 ep) (la^2)^ep, Assumptions -> la > 0]",
                   "2^(1 + 2 ep) la^(2 ep)", 0);
    assert_eval_eq("Simplify[6^ep (la^2)^ep - 2^ep 3^ep la^(2 ep), Assumptions -> la > 0]", "0", 0);
    assert_eval_eq("Simplify[4^ep (la^2)^ep + 2^(2 ep) (la^2)^ep]", "2^(1 + 2 ep) (la^2)^ep", 0);
}

/* A construct that binds a variable is left whole by the exponent split: a
 * generator abstracted inside Integrate[f, x] hides x, and the re-evaluated
 * integral reads the kernel as a constant.  Simplify[Integrate[c ArcTan[x]^n, x]]
 * went through FactorList's split as Integrate[c g0, x] and came back
 * c x ArcTan[x]^n, a wrong answer (v0.6957). */
static void test_binding_constructs_left_whole(void) {
    assert_eval_eq("Simplify[Integrate[c ArcTan[x]^n, x]]", "Integrate[c ArcTan[x]^n, x]", 0);
    assert_eval_eq("Simplify[Integrate[ArcTan[x]^n/a, x]]", "Integrate[ArcTan[x]^n/a, x]", 0);
    assert_eval_eq("Simplify[-Integrate[(c ArcTan[l x]^n)/a, x]]", "-Integrate[(c ArcTan[l x]^n)/a, x]", 0);
    assert_eval_eq("FactorList[Integrate[c Sin[x]^n, x]]", "{{1, 1}, {Integrate[c Sin[x]^n, x], 1}}", 0);
    /* a kernel FREE of the bound variables is still split inside the binder:
     * E^(x^2) in the RootSum body of benchmark 267 case a0e1e9660c128cf8 (a
     * zero lost when v0.6957 left every binder whole) */
    assert_eval_eq("Simplify[D[(2/Sqrt[1 + E^(2*x^2)] + RootSum[16/5 - (8*#1^2)/5 + #1^4 &, Log[(88*Sqrt[1 + (E^x^2)^2] - 36*#1 + 44*E^x^2*#1 - 30*Sqrt[1 + (E^x^2)^2]*#1^2 + 35*#1^3 - 15*E^x^2*#1^3)/(32*E^x^2)]*#1 &]/2)/2, x] - ((2*E^x^2*(2 + E^x^2)*x)/((1 + E^(2*x^2))^(3/2)*(1 + 2*E^x^2 + 2*E^(2*x^2))))]", "0", 0);
    /* a kernel that mentions the bound variable is not: the slot, the
     * integration variable */
    assert_eval_eq("Simplify[Integrate[c ArcTan[x]^n, x] - c x ArcTan[x]^n] === 0", "False", 0);
    /* outside a binding construct the split still works */
    assert_eval_eq("Simplify[2^x 3^x - 6^x]", "0", 0);
    assert_eval_eq("Together[2^n + 2^(n + 1)]", "3 2^n", 0);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_together_exponent_generators);
    TEST(test_prime_rebase);
    TEST(test_assumed_positive_power_split);
    TEST(test_numeric_basis_keeps_symbolic_powers);
    TEST(test_binding_constructs_left_whole);
    printf("All exponent-generator / prime-rebase tests passed.\n");
    return 0;
}
