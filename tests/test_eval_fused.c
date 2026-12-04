/* Unit tests for the fused Mod of an integer polynomial expression
 * (src/eval_fused.c, cryptography review item 14).
 *
 * The fast path must be invisible: every case below either gives the value the
 * ordinary evaluation gives or declines to the ordinary path.  The
 * differential sweep compares Mod[x, m] (fused when x is an integer
 * polynomial expression) with Mod[Evaluate[x], m] (whose Evaluate wrapper
 * defeats the fusion, so x is evaluated by Plus / Times / Power first). */

#include "test_utils.h"
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include <stdio.h>
#include <string.h>

static void check(const char* in, const char* want) { assert_eval_eq(in, want, 0); }

static void test_values(void) {
    check("Mod[3 5, 7]", "1");
    check("Mod[-3 5, 7]", "6");
    check("Mod[3 5, -7]", "-6");
    check("Mod[-3 5, -7]", "-1");
    check("Mod[2^100 + 3^70 - 5, 2^61 - 1] == Mod[Evaluate[2^100 + 3^70 - 5], 2^61 - 1]", "True");
    check("a1 = 2^200 + 7; b1 = 3^120; p1 = NextPrime[2^127]; Mod[a1 b1 - a1^2 + 3, p1] == Mod[Evaluate[a1 b1 - a1^2 + 3], p1]", "True");
    check("Mod[(2 + 3)^4, 7]", "2");
    check("Mod[2^10, 1000]", "24");
    check("Mod[(-2)^3, 5]", "2");
    check("Mod[(-2)^3, -5]", "-3");
    check("Mod[10^30 + 1, 1]", "0");
    check("Mod[10^30 + 1, -1]", "0");
    /* An integer-valued symbol, immediate or delayed. */
    check("x7 = 12; y7 := 5; Mod[x7 y7 + 1, 7]", "5");
    /* A conditional value and a pattern-valued symbol: ordinary path. */
    check("z7 := 3 /; True; Mod[z7 2, 5]", "1");
}

static void test_declines(void) {
    test_mute_messages();
    /* Mod[x, 0] is Mod::indet, from Mod itself. */
    check("Mod[2 3, 0]", "Indeterminate");
    /* 0^0 is Indeterminate with Power's message. */
    check("Mod[0^0, 5]", "Indeterminate");
    check("Mod[(2 - 2)^0, 5]", "Indeterminate");
    /* Negative exponents, rationals and symbols are not integer polynomials. */
    check("Mod[2^-1, 5]", "1/2");
    check("Mod[(1/2) 4, 5]", "2");
    check("Mod[3 q9, 5]", "Mod[3 q9, 5]");
    check("Mod[2 3, m9]", "Mod[6, m9]");
    /* A non-integer value. */
    check("w7 = 1.5; Mod[w7 2, 2]", "1.0");
    /* User rules on Times are honoured (the fast path steps aside). */
    check("Unprotect[Times]; Times[7, 11] := 100; Protect[Times]; Mod[7 11, 1000]", "100");
    check("Unprotect[Times]; Times[7, 11] =.; Protect[Times]; Mod[7 11, 1000]", "77");
    /* A Hold attribute on Mod keeps the product unevaluated, fused or not. */
    check("x8 = 12; y8 = 5; Unprotect[Mod]; SetAttributes[Mod, HoldFirst];"
          "r8 = ToString[Mod[x8 y8, 1000]]; ClearAttributes[Mod, HoldFirst]; Protect[Mod];"
          "{r8, Mod[x8 y8, 1000]}", "{\"Mod[x8 y8, 1000]\", 60}");
}

static void test_trace(void) {
    /* Under Trace the ordinary path runs, so the Times step is recorded. */
    check("MemberQ[Trace[Mod[3 5, 7]], HoldForm[3 5], Infinity]", "True");
}

static void test_differential(void) {
    /* Random integer polynomial expressions in a few variables, generated
     * while the variables are unset (so ex stays a symbolic Plus / Times /
     * Power tree), then evaluated with bignum, negative and small values
     * bound: Mod[ex, m] takes the fused path, Mod[Evaluate[ex], m] the
     * ordinary one. */
    check("SeedRandom[1405];"
          "vars = {va, vb, vc, vd};"
          "gen[0] := RandomChoice[{RandomInteger[{-10^30, 10^30}], RandomChoice[vars], RandomInteger[{-9, 9}]}];"
          "gen[d_] := RandomChoice[{gen[0], Plus[gen[d - 1], gen[d - 1]], Times[gen[d - 1], gen[d - 1]],"
          "  Plus[gen[d - 1], Times[-1, gen[d - 1]]], Power[gen[d - 1], RandomInteger[{0, 4}]]}];"
          "bad = 0; fusable = 0;"
          "Do[Clear[va, vb, vc, vd];"
          "   ex = gen[RandomInteger[{1, 4}]];"
          "   If[MatchQ[ex, _Plus | _Times | _Power], fusable++];"
          "   va = RandomInteger[{-2^200, 2^200}]; vb = RandomInteger[{-2^64, 2^64}];"
          "   vc = RandomInteger[{-5, 5}]; vd = RandomPrime[2^127];"
          "   m = RandomChoice[{vd, -vd, RandomInteger[{2, 2^40}], -RandomInteger[{2, 2^40}], 1, -1}];"
          "   With[{ex = ex, m = m},"
          "     If[Quiet[Mod[ex, m]] =!= Quiet[Mod[Evaluate[ex], m]], bad++]], {3000}];"
          "{bad, fusable > 1000}", "{0, True}");
}

static void test_leaks(void) {
    int64_t d = test_eval_live_delta("Module[{u = 2^200 + 1, q = 3^90, p = NextPrime[2^255]}, "
                                     "Do[u = Mod[u q + u^2 - 7, p], {200}]; u]", 3);
    if (d != 0) { fprintf(stderr, "FAIL: fused Mod leaks %lld bytes\n", (long long)d); abort(); }
}

int main(void) {
    symtab_init();
    core_init();
    test_values();
    test_declines();
    test_trace();
    test_differential();
    test_leaks();
    printf("All fused-Mod tests passed!\n");
    return 0;
}
