/* Unit tests for GroebnerBasis[..., CoefficientDomain -> RationalFunctions]
 * by evaluation and interpolation (src/poly/gb_ratfun.c).
 *
 * The modular route must return exactly what the ring route (a basis over
 * Q[params] under the block order, autoreduced over Q(params)) returns --
 * the same reduced basis, normalised the same way -- on every system it
 * answers, and decline (leaving the ring route to answer) on the ones it
 * cannot certify: positive-dimensional ideals and systems with solutions at
 * infinity.  Unlucky specialisations are forced through the test hook.
 *
 * Run binary directly: ./groebner_ratfun_tests */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "gb_ratfun.h"

static char* eval_fullform(const char* input) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    expr_free(e);
    expr_free(res);
    return got;
}

static void check_eq(const char* input, const char* expected) {
    char* got = eval_fullform(input);
    if (strcmp(got, expected) != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        ASSERT_STR_EQ(got, expected);
    }
    free(got);
}

static void check_true(const char* input) { check_eq(input, "True"); }

/* The RationalFunctions basis of `sys` ({polys}, {vars}) by the modular
 * route and by the ring route: identical.  `routed`: the modular route must
 * have answered (1) or declined (0); -1: either. */
static void check_same(const char* sys, int routed) {
    char in[4096];
    snprintf(in, sizeof in, "GroebnerBasis[Sequence @@ %s, CoefficientDomain -> RationalFunctions]", sys);
    long h0 = gb_ratfun_modular_route(1);
    char* a = eval_fullform(in);
    long h1 = gb_ratfun_modular_route(0);
    char* b = eval_fullform(in);
    gb_ratfun_modular_route(1);
    if (strcmp(a, b) != 0) {
        fprintf(stdout, "FAIL (modular != ring): %s\n  modular: %s\n  ring:    %s\n", sys, a, b);
        ASSERT_STR_EQ(a, b);
    }
    if (routed >= 0 && (h1 != h0) != routed) {
        fprintf(stdout, "FAIL (route %s): %s\n", routed ? "did not answer" : "answered", sys);
        ASSERT(0);
    }
    free(a);
    free(b);
}

/* Zero-dimensional systems in one, two and three parameters: answered by
 * the modular route, identical to the ring route. */
static void test_matches_ring_route(void) {
    check_same("{{a x^2 + 5 x - 1, 2 x + 3 x y + y^2}, {x, y}}", 1);
    check_same("{{a x + b y, x^2 - y}, {x, y}}", 1);
    check_same("{{x^2 + y^2 - a, x y - b}, {x, y}}", 1);
    check_same("{{x^2 + a y - 1, y^2 + b x - 2}, {x, y}}", 1);
    check_same("{{a x y - 1, x^2 + y^2 - 3}, {x, y}}", 1);
    check_same("{{x + y + z - a, x y + y z + z x - b, x y z - c}, {x, y, z}}", 1);
    check_same("{{x^2 - a y, y^2 - a x}, {x, y}}", 1);
    check_same("{{x^2 + a x y + y^2 - 1, x - b y}, {x, y}}", 1);
    check_same("{{a x^3 + y - 1, b y^3 + x - 2}, {x, y}}", 1);
    check_same("{{x^2 - 2, y^2 - a, z^2 - x y}, {x, y, z}}", 1);
    check_same("{{x^5 + a x + 1, y^2 - x - a^2}, {x, y}}", 1);
    check_same("{{x^2 + y^2 + z^2 - r^2, x + y + z - s, x - y}, {x, y, z}}", 1);
    check_same("{{(a^2 + 1) x^2 - 2 a x + 1/3, (a - b) y - x, z^2 - c x}, {x, y, z}}", 1);
    check_same("{{x^3 - a x + b, y^2 + c y - x, x y - c}, {x, y}}", -1);
}

/* The unit ideal over Q(params) (only (c) is needed: D_p = 0); systems with
 * solutions at infinity, where (c) has no bound and the dimension comes from
 * the certified DRL basis of the homogenised ideal instead; and positive-
 * dimensional ideals, where every candidate element must reduce to 0 by
 * that DRL basis (c'). */
static void test_unit_and_declines(void) {
    check_same("{{(a - 1) x - 1, x^2 - a}, {x}}", 1);
    check_same("{{a x - 1, b x - 1}, {x}}", 1);
    check_same("{{u x + v y - 1, v x - u y, x^2 + y^2 - w}, {x, y}}", 1);
    check_eq("GroebnerBasis[{a x - 1, b x - 1}, {x}, CoefficientDomain -> RationalFunctions]",
             "List[1]");
    check_same("{{x^2 + y^2 - 1, (x - a)^2 + y^2 - b^2}, {x, y}}", 1); /* circular points */
    check_same("{{x^4 - a x - b, y - x^2 - c}, {y, x}}", 1);      /* a point at infinity */
    check_same("{{x^3 - a, y^2 - x - b, z - x y}, {x, y, z}}", 1);
    check_same("{{t^2 x - 1, y - t x^2}, {x, y}}", 1);
    check_same("{{x y - a, x z - b}, {x, y, z}}", 1);              /* positive-dimensional */
    check_same("{{x^2 + y^2 + z^2 - a, x + y + z - b}, {x, y, z}}", 1);
    check_same("{{x^2 - a y z, y^2 - b x z, z^2 - c x y}, {x, y, z}}", 1);
    check_same("{{(x - a) (y - b), (x - a) (z - c)}, {x, y, z}}", 1);
    check_same("{{a x + b y + c z - 1, x^2 + y^2 - z^2}, {x, y, z}}", 1);
    check_same("{{x w - a y z, y w - b x z}, {w, x, y, z}}", -1);
}

/* Kauers' system from the algebraic integrator (the first logarithmic-part
 * basis of D[Log[x + y]] on (y^2 - a)^2 = x^3 + 1): no answer in minutes by
 * the ring route, a 3-element basis here. */
static void test_kauers_system(void) {
    const char* F =
        "{-1 + a^2 - x^3 - 2*a*y^2 + y^4, 4 - 8*a^2 + 4*a^4 + 8*a*x^2 - 8*a^3*x^2 + 12*x^3 - 16*a^2*x^3"
        " + 4*a^4*x^3 - 4*x^4 + 4*a^2*x^4 + 16*a*x^5 - 8*a^3*x^5 + 12*x^6 - 8*a^2*x^6 - 8*x^7"
        " + 4*a^2*x^7 + 8*a*x^8 + 4*x^9 - 4*x^10, 8*a*x - 8*a^3*x + 3*x^2 - 3*a^4*x^2 - 4*x^3"
        " + 4*a^2*x^3 + 13*a*x^4 - 5*a^3*x^4 + 6*x^5 - 8*x^6 + 4*a^2*x^6 + 5*a*x^7 + 3*x^8 - 4*x^9"
        " - 8*a*y + 8*a^3*y + 4*x^2*y - 4*a^2*x^2*y - 7*a*x^3*y + 11*a^3*x^3*y + 5*x^5*y"
        " - 7*a^2*x^5*y + a*x^6*y + x^8*y - 4*x*y^2 + 4*a^2*x*y^2 - 3*a*x^2*y^2 + 3*a^3*x^2*y^2"
        " - 5*x^4*y^2 + a^2*x^4*y^2 - 3*a*x^5*y^2 - x^7*y^2 + 4*y^3 - 4*a^2*y^3 + 5*x^3*y^3"
        " - 7*a^2*x^3*y^3 + 3*a*x^5*y^3 + x^6*y^3 - (16*a*x - 16*a^3*x + 36*x^2 - 48*a^2*x^2"
        " + 12*a^4*x^2 - 16*x^3 + 16*a^2*x^3 + 80*a*x^4 - 40*a^3*x^4 + 72*x^5 - 48*a^2*x^5 - 56*x^6"
        " + 28*a^2*x^6 + 64*a*x^7 + 36*x^8 - 40*x^9)*Z22, -1 + Z22}";
    char in[4096];
    snprintf(in, sizeof in,
             "TimeConstrained[GroebnerBasis[%s, {x, y, Z22}, CoefficientDomain -> RationalFunctions], 30]", F);
    check_eq(in, "List[Plus[-1, Z22], Plus[-1, Power[a, 2], Times[-2, a, Power[y, 2]], Power[y, 3], "
                 "Power[y, 4]], Plus[x, y]]");
    /* the specialisation a = 3 agrees with the basis over Q at a = 3 */
    snprintf(in, sizeof in,
             "With[{g = GroebnerBasis[%s, {x, y, Z22}, CoefficientDomain -> RationalFunctions]},"
             " GroebnerBasis[g /. a -> 3, {x, y, Z22}] === GroebnerBasis[%s /. a -> 3, {x, y, Z22}]]", F, F);
    check_true(in);
}

/* Forced unlucky specialisations: the answer is the same and the route still
 * answers.  At a = 0 the ideal <x^2 - a, x y - 1> becomes the unit ideal
 * (the inputs keep their leading terms there). */
static void test_forced_unlucky(void) {
    const char* sys = "{{x^2 - a, x y - 1}, {x, y}}";
    const char* want = "List[Plus[-1, Times[a, Power[y, 2]]], Plus[x, Times[-1, a, y]]]";
    char in[512];
    snprintf(in, sizeof in, "GroebnerBasis[Sequence @@ %s, CoefficientDomain -> RationalFunctions]", sys);
    int64_t zero[1] = { 0 };
    /* (1) the first images all unlucky: the reference is wrong, (c) rejects
     * it, and a second reference is picked */
    for (int k = 1; k <= 4; k++) {
        gb_ratfun_force_points(zero, 1, 0, k);
        long h0 = gb_ratfun_modular_route(1);
        check_eq(in, want);
        ASSERT(gb_ratfun_modular_route(1) == h0 + 1);
    }
    /* (2) unlucky images inside the interpolation, skipped */
    for (int skip = 2; skip <= 6; skip += 2) {
        gb_ratfun_force_points(zero, 1, skip, 3);
        long h0 = gb_ratfun_modular_route(1);
        check_eq(in, want);
        ASSERT(gb_ratfun_modular_route(1) == h0 + 1);
    }
    /* (3) two parameters: at (a, b) = (1, 1) the two lines below meet in a
     * line instead of a point */
    int64_t one[2] = { 1, 1 };
    for (int skip = 0; skip <= 8; skip += 4) {
        gb_ratfun_force_points(one, 2, skip, 5);
        check_same("{{x + a y - b, b x + y - a, z^2 - x - y}, {x, y, z}}", -1);
    }
    gb_ratfun_force_points(NULL, 0, 0, 0);
    check_same("{{x + a y - b, b x + y - a, z^2 - x - y}, {x, y, z}}", 1);
}

/* TimeConstrained stops the route (the deadline is polled at every image):
 * $Aborted, and the next call answers normally. */
static void test_timeconstrained(void) {
    check_eq("TimeConstrained[GroebnerBasis[{x^3 - a^40 x - b^37 c^11 + 1, y^3 - x - c^29 a^31 b^7,"
             " z^2 - x y - a b c}, {x, y, z}, CoefficientDomain -> RationalFunctions], 1/100]",
             "$Aborted");
    check_same("{{a x + b y, x^2 - y}, {x, y}}", 1);
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();

    TEST(test_matches_ring_route);
    TEST(test_unit_and_declines);
    TEST(test_kauers_system);
    TEST(test_forced_unlucky);
    TEST(test_timeconstrained);

    printf("All GroebnerBasis RationalFunctions tests passed!\n");
    return 0;
}
