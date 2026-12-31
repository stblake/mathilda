/*
 * test_zero_test.c — unit + stress tests for PossibleZeroQ.
 *
 * Test groups
 *   1.  Stage 0  — structural shortcuts (literal zero, Pi, Complex, …)
 *   2.  Stage 1  — polynomial and rational identities over Q[x_1,…,x_n]
 *   3.  Stage 2  — closed-form numeric expressions
 *                  (including catastrophic-cancellation regression)
 *   4.  Stage 3  — Schwartz–Zippel identity testing for transcendental
 *                  expressions with free symbols
 *   5.  Listable threading and registration smoke tests
 *   6.  Stress tests: large polynomial identities, multivariate
 *       Vieta-style, trig/log identities, complex-number identities,
 *       memory-leak smoke load
 *
 * All Stage-3 tests pre-seed the global PRNG via SeedRandom[42] so test
 * outcomes are reproducible.
 */

#include "expr.h"
#include "eval.h"
#include "core.h"
#include "parse.h"
#include "symtab.h"
#include "test_utils.h"
#include "numeric.h"
#include "random.h"
#include "zero_test.h"
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

/* Evaluate a Mathilda input string and assert that the result prints as
 * the given expected symbol ("True" / "False" / "{True, False, ...}"). */
static void assert_pzq(const char* input, const char* expected) {
    Expr* parsed = parse_expression(input);
    ASSERT(parsed != NULL);
    Expr* evald  = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(evald);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n",
                input, expected, s);
        free(s);
        expr_free(evald);
        exit(1);
    }
    free(s);
    expr_free(evald);
}

/* Assert the verdict AND that it is produced within `budget_s` seconds. Used as
 * a coarse regression guard for the large-antiderivative round-trip perf fix
 * (the precision-ladder early-exit): the bound is deliberately generous so it
 * only trips on a gross regression, never on machine-speed jitter. */
static void assert_pzq_timed(const char* input, const char* expected,
                             double budget_s) {
    Expr* parsed = parse_expression(input);
    ASSERT(parsed != NULL);
    clock_t t0 = clock();
    Expr* evald = evaluate(parsed);
    double dt = (double)(clock() - t0) / (double)CLOCKS_PER_SEC;
    expr_free(parsed);
    char* s = expr_to_string(evald);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n",
                input, expected, s);
        free(s); expr_free(evald); exit(1);
    }
    if (dt > budget_s) {
        fprintf(stderr, "FAIL (too slow): %s\n  verdict %s ok, but took %.2fs "
                "(budget %.2fs)\n", input, s, dt, budget_s);
        free(s); expr_free(evald); exit(1);
    }
    free(s);
    expr_free(evald);
}

/* Assert the verdict is STABLE across many independent evaluations (the
 * structural-hash seeding makes Stage-3 a pure function of the input; the
 * rigorous stages don't sample at all). Catches any reintroduction of
 * run-to-run flakiness. */
static void assert_pzq_stable(const char* input, const char* expected, int reps) {
    for (int i = 0; i < reps; ++i) assert_pzq(input, expected);
}

/* Convenience: re-seed the PRNG to a known value for reproducibility. */
static void seed_rng(int64_t seed) {
    char buf[64];
    snprintf(buf, sizeof buf, "SeedRandom[%lld]", (long long)seed);
    Expr* p = parse_expression(buf);
    Expr* r = evaluate(p);
    expr_free(p);
    expr_free(r);
}

/* ============================================================== */
/*  1. Stage 0 — structural shortcuts                             */
/* ============================================================== */

static void test_stage0_integer_zero(void) {
    assert_pzq("PossibleZeroQ[0]", "True");
}
static void test_stage0_real_zero(void) {
    assert_pzq("PossibleZeroQ[0.0]", "True");
}
static void test_stage0_real_negzero(void) {
    assert_pzq("PossibleZeroQ[-0.0]", "True");
}
static void test_stage0_integer_one(void) {
    assert_pzq("PossibleZeroQ[1]", "False");
}
static void test_stage0_integer_negone(void) {
    assert_pzq("PossibleZeroQ[-1]", "False");
}
static void test_stage0_bigint(void) {
    assert_pzq("PossibleZeroQ[10^100]", "False");
}
static void test_stage0_bigint_negative(void) {
    assert_pzq("PossibleZeroQ[-2^200]", "False");
}
static void test_stage0_complex_zero(void) {
    assert_pzq("PossibleZeroQ[Complex[0, 0]]", "True");
}
static void test_stage0_complex_pure_imag(void) {
    assert_pzq("PossibleZeroQ[Complex[0, 1]]", "False");
}
static void test_stage0_pi(void) {
    assert_pzq("PossibleZeroQ[Pi]", "False");
}
static void test_stage0_e(void) {
    assert_pzq("PossibleZeroQ[E]", "False");
}
static void test_stage0_eulergamma(void) {
    assert_pzq("PossibleZeroQ[EulerGamma]", "False");
}
static void test_stage0_free_symbol(void) {
    assert_pzq("PossibleZeroQ[someUnboundSymbol]", "False");
}
static void test_stage0_rational_zero(void) {
    assert_pzq("PossibleZeroQ[Rational[0, 5]]", "True");
}
static void test_stage0_rational_nonzero(void) {
    assert_pzq("PossibleZeroQ[1/7]", "False");
}

/* ============================================================== */
/*  2. Stage 1 — rational identities                              */
/* ============================================================== */

static void test_stage1_diff_of_squares(void) {
    assert_pzq("PossibleZeroQ[(x + 1)(x - 1) - x^2 + 1]", "True");
}
static void test_stage1_cube_expansion(void) {
    assert_pzq("PossibleZeroQ[(x + y)^3 - x^3 - 3 x^2 y - 3 x y^2 - y^3]",
               "True");
}
static void test_stage1_common_denominator(void) {
    assert_pzq("PossibleZeroQ[1/x + 1/y - (x + y)/(x y)]", "True");
}
static void test_stage1_cancel_linear(void) {
    /* (x^2 - 1)/(x - 1) is x + 1 after Cancel. */
    assert_pzq("PossibleZeroQ[(x^2 - 1)/(x - 1) - (x + 1)]", "True");
}
static void test_stage1_perfect_square(void) {
    assert_pzq("PossibleZeroQ[x^2 - 2 x + 1 - (x - 1)^2]", "True");
}
static void test_stage1_obvious_nonzero(void) {
    assert_pzq("PossibleZeroQ[x + y]", "False");
}
static void test_stage1_nonzero_constant(void) {
    assert_pzq("PossibleZeroQ[x^2 + 1]", "False");
}
static void test_stage1_triple_product(void) {
    assert_pzq(
        "PossibleZeroQ[(x - a)(x - b)(x - c) - (x^3 - (a + b + c) x^2 + "
        "(a b + a c + b c) x - a b c)]",
        "True");
}
static void test_stage1_partial_fraction(void) {
    /* 1/((x-1)(x-2)) == 1/(x-2) - 1/(x-1) */
    assert_pzq(
        "PossibleZeroQ[1/((x - 1)(x - 2)) - (1/(x - 2) - 1/(x - 1))]",
        "True");
}
static void test_stage1_three_var_rational(void) {
    assert_pzq(
        "PossibleZeroQ[a/(b c) + b/(a c) + c/(a b) - "
        "(a^2 + b^2 + c^2)/(a b c)]",
        "True");
}

/* ============================================================== */
/*  3. Stage 2 — closed-form numeric                              */
/* ============================================================== */

static void test_stage2_exp_ipi_quarter(void) {
    /* E^(I Pi/4) - (-1)^(1/4) = 0 */
    assert_pzq("PossibleZeroQ[E^(I Pi/4) - (-1)^(1/4)]", "True");
}
static void test_stage2_binomial_e_pi(void) {
    assert_pzq(
        "PossibleZeroQ[(E + Pi)^2 - E^2 - Pi^2 - 2 E Pi]", "True");
}
static void test_stage2_e_pi_vs_pi_e(void) {
    /* E^Pi ≈ 23.14, Pi^E ≈ 22.46.  Definitely non-zero. */
    assert_pzq("PossibleZeroQ[E^Pi - Pi^E]", "False");
}
static void test_stage2_sin_pi(void) {
    assert_pzq("PossibleZeroQ[Sin[Pi]]", "True");
}
static void test_stage2_cos_pi_half(void) {
    assert_pzq("PossibleZeroQ[Cos[Pi/2]]", "True");
}
static void test_stage2_sqrt_two_squared(void) {
    assert_pzq("PossibleZeroQ[Sqrt[2]^2 - 2]", "True");
}
static void test_stage2_pyth_at_one(void) {
    assert_pzq("PossibleZeroQ[Sin[1]^2 + Cos[1]^2 - 1]", "True");
}
static void test_stage2_double_angle_sin_at_one(void) {
    assert_pzq("PossibleZeroQ[Sin[2] - 2 Sin[1] Cos[1]]", "True");
}
static void test_stage2_complex_two_2i(void) {
    /* 2^(2I) - 2^(-2I) - 2 I Sin[Log[4]] = 0 (Euler/De Moivre). */
    assert_pzq(
        "PossibleZeroQ[2^(2 I) - 2^(-2 I) - 2 I Sin[Log[4]]]", "True");
}
static void test_stage2_log_product(void) {
    assert_pzq("PossibleZeroQ[Log[2] + Log[3] - Log[6]]", "True");
}
static void test_stage2_log_quotient(void) {
    assert_pzq("PossibleZeroQ[Log[10] - Log[2] - Log[5]]", "True");
}
static void test_stage2_tiny_nonzero(void) {
    assert_pzq("PossibleZeroQ[10^(-30)]", "False");
}
static void test_stage2_sqrt_irrational_close(void) {
    assert_pzq("PossibleZeroQ[Sqrt[2] - 1.41421356]", "False");
}
static void test_stage2_catastrophic_cancellation(void) {
    /* 10^20 + 1 - 10^20 = 1 in exact arithmetic, but at machine
     * precision the 1 is lost.  The precision-bumping ladder must
     * detect this and answer False. */
    assert_pzq("PossibleZeroQ[10^20 + 1 - 10^20]", "False");
}
static void test_stage2_complex_conjugate(void) {
    /* (1 + I)(1 - I) = 2, not 0. */
    assert_pzq("PossibleZeroQ[(1 + I)(1 - I) - 2]", "True");
}
static void test_stage2_complex_imag_squared(void) {
    assert_pzq("PossibleZeroQ[I^2 + 1]", "True");
}

/* ============================================================== */
/*  4. Stage 3 — Schwartz–Zippel symbolic non-rational            */
/* ============================================================== */

static void test_stage3_pythagorean_identity(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Sin[x]^2 + Cos[x]^2 - 1]", "True");
}
static void test_stage3_double_angle_sin(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Sin[2 x] - 2 Sin[x] Cos[x]]", "True");
}
static void test_stage3_sqrt_x_squared_minus_x(void) {
    seed_rng(42);
    /* Sqrt[x^2] != x in general (false at x = -2, complex x, …). */
    assert_pzq("PossibleZeroQ[Sqrt[x^2] - x]", "False");
}
static void test_stage3_exp_log_identity(void) {
    seed_rng(42);
    /* Exp[Log[x]] = x is an identity on the principal branch for all
     * non-zero complex x (Log defined as principal-value inverse). */
    assert_pzq("PossibleZeroQ[Exp[Log[x]] - x]", "True");
}
static void test_stage3_cos_double_angle(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Cos[2 x] - (Cos[x]^2 - Sin[x]^2)]", "True");
}
static void test_stage3_tan_in_terms_of_sin_cos(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Tan[x] - Sin[x]/Cos[x]]", "True");
}
static void test_stage3_sqrt_tan_derivative_identity(void) {
    /* D[Integrate[Sqrt[Tan[x]], x], x] == Sqrt[Tan[x]].  A true identity
     * that was misreported False because the Schwartz-Zippel sampler drew
     * a huge imaginary part (|Im| ~ 450), where Tan saturates to +-I and
     * 1 + Tan^2 (= Sec^2) catastrophically cancels to 0 in IEEE arithmetic
     * -- so the Sec^2-scaled derivative read as 0 while Sqrt[Tan[x]] stayed
     * O(1).  Bounding the sampled imaginary magnitude fixes it. */
    seed_rng(42);
    assert_pzq(
        "PossibleZeroQ[D[ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]"
        " + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]"
        " - 1/2 Log[1 + Tan[x] + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]"
        " + 1/2 Log[1 + Tan[x] - Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2], x]"
        " - Sqrt[Tan[x]]]", "True");
}
static void test_stage3_branch_dependent_nonzero(void) {
    /* D[2 Sqrt[1-Cos[x]], x] - Sqrt[1+Cos[x]] is identically 0 on (0,pi),
     * (2pi,3pi), ... but genuinely non-zero on (pi,2pi), (3pi,4pi), ... (the
     * two Sqrt factors sit on different analytic branches).  It is NOT an
     * identical zero, so PossibleZeroQ must report False.  With only 4
     * Schwartz-Zippel samples it returned True ~6% of the time -- whenever all
     * four random real parts happened to land in a zero interval.  A small
     * imaginary perturbation does not help (by the identity theorem the
     * function is zero on a whole complex neighbourhood of each zero interval);
     * defeating it requires many sample POINTS, which the machine-precision
     * screen now provides.  Sweep several seeds so the screen is exercised. */
    for (int64_t s = 1; s <= 8; ++s) {
        seed_rng(s);
        assert_pzq(
            "PossibleZeroQ[D[2 Sqrt[1 - Cos[x]], x] - Sqrt[1 + Cos[x]]]",
            "False");
    }
}

/* ============================================================== */
/*  5. Listable threading and registration                        */
/* ============================================================== */

static void test_listable_threading(void) {
    assert_pzq("PossibleZeroQ[{0, x - x, 1, Pi - Pi}]",
               "{True, True, False, True}");
}
static void test_listable_nested_list(void) {
    assert_pzq("PossibleZeroQ[{{0, 1}, {x - x, 2}}]",
               "{{True, False}, {True, False}}");
}
static void test_attributes_registered(void) {
    /* PossibleZeroQ is Protected but deliberately NOT Listable — it threads its
     * FIRST argument manually (see zero_test.c) so a second Assumptions arg is
     * never mis-threaded. Matches Mathematica's Attributes[PossibleZeroQ]. */
    assert_pzq("Attributes[PossibleZeroQ]", "{Protected}");
}
static void test_arity_mismatch_unevaluated(void) {
    /* Wrong arity should leave the call unevaluated (returns NULL inside
     * the builtin); Listable could also thread but with 0 args there's
     * nothing to thread so we expect the original form back. */
    assert_pzq("PossibleZeroQ[]", "PossibleZeroQ[]");
}

/* ============================================================== */
/*  6. Stress tests — large polynomial identities                 */
/* ============================================================== */

static void test_stress_binomial_5(void) {
    /* (a + b)^5 = sum of 6 terms. */
    assert_pzq(
        "PossibleZeroQ[(a + b)^5 - (a^5 + 5 a^4 b + 10 a^3 b^2 + "
        "10 a^2 b^3 + 5 a b^4 + b^5)]",
        "True");
}
static void test_stress_binomial_10(void) {
    assert_pzq(
        "PossibleZeroQ[(a + b)^10 - "
        "(a^10 + 10 a^9 b + 45 a^8 b^2 + 120 a^7 b^3 + 210 a^6 b^4 + "
        "252 a^5 b^5 + 210 a^4 b^6 + 120 a^3 b^7 + 45 a^2 b^8 + "
        "10 a b^9 + b^10)]",
        "True");
}
static void test_stress_vieta_quartic(void) {
    /* (x - r1)(x - r2)(x - r3)(x - r4) expansion versus elementary
     * symmetric polynomial form. */
    assert_pzq(
        "PossibleZeroQ["
        "(x - r1)(x - r2)(x - r3)(x - r4) - "
        "(x^4 - (r1 + r2 + r3 + r4) x^3 + "
        "(r1 r2 + r1 r3 + r1 r4 + r2 r3 + r2 r4 + r3 r4) x^2 - "
        "(r1 r2 r3 + r1 r2 r4 + r1 r3 r4 + r2 r3 r4) x + "
        "r1 r2 r3 r4)]",
        "True");
}
static void test_stress_sophie_germain(void) {
    /* Sophie Germain identity: a^4 + 4 b^4 = (a^2 + 2 b^2 + 2 a b)(a^2 + 2 b^2 - 2 a b) */
    assert_pzq(
        "PossibleZeroQ[a^4 + 4 b^4 - "
        "(a^2 + 2 b^2 + 2 a b)(a^2 + 2 b^2 - 2 a b)]",
        "True");
}
static void test_stress_difference_of_cubes(void) {
    assert_pzq(
        "PossibleZeroQ[a^3 - b^3 - (a - b)(a^2 + a b + b^2)]", "True");
}
static void test_stress_sum_of_cubes(void) {
    assert_pzq(
        "PossibleZeroQ[a^3 + b^3 - (a + b)(a^2 - a b + b^2)]", "True");
}
static void test_stress_lagrange_identity_4d(void) {
    /* Lagrange's identity in 2 dimensions:
     * (a1^2 + a2^2)(b1^2 + b2^2) - (a1 b1 + a2 b2)^2 - (a1 b2 - a2 b1)^2 == 0 */
    assert_pzq(
        "PossibleZeroQ["
        "(a1^2 + a2^2)(b1^2 + b2^2) - (a1 b1 + a2 b2)^2 - "
        "(a1 b2 - a2 b1)^2]",
        "True");
}
static void test_stress_rational_telescoping(void) {
    /* 1/(k(k+1)) = 1/k - 1/(k+1) */
    assert_pzq(
        "PossibleZeroQ[1/(k(k + 1)) - (1/k - 1/(k + 1))]", "True");
}
static void test_stress_rational_three_var_sum(void) {
    /* Common-denominator collapse: a/(bc) + b/(ac) + c/(ab) - (a+b+c)^2/(abc)
     * + 2 (ab+ac+bc)/(abc) is identically 0. */
    assert_pzq(
        "PossibleZeroQ["
        "a/(b c) + b/(a c) + c/(a b) - (a + b + c)^2/(a b c) + "
        "2 (a b + a c + b c)/(a b c)]",
        "True");
}

/* ============================================================== */
/*  7. Stress tests — complex / trig / log                        */
/* ============================================================== */

static void test_stress_complex_conjugate_product(void) {
    /* (a + b I)(a - b I) - (a^2 + b^2) == 0 for real a, b. */
    seed_rng(42);
    assert_pzq("PossibleZeroQ[(a + b I)(a - b I) - (a^2 + b^2)]", "True");
}
static void test_stress_log_power_rule(void) {
    /* Log[x^2] - 2 Log[x] holds on the principal branch only when x is
     * positive real.  Random complex sampling reveals the branch
     * dependence, so the answer is False. */
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Log[x^2] - 2 Log[x]]", "False");
}
static void test_stress_complex_e_to_ipi(void) {
    /* Euler's identity: E^(I Pi) + 1 == 0 */
    assert_pzq("PossibleZeroQ[E^(I Pi) + 1]", "True");
}
static void test_stress_sin_cos_pi_third(void) {
    /* Sin[Pi/3] - Sqrt[3]/2 == 0 */
    assert_pzq("PossibleZeroQ[Sin[Pi/3] - Sqrt[3]/2]", "True");
}
static void test_stress_cos_pi_quarter(void) {
    assert_pzq("PossibleZeroQ[Cos[Pi/4] - Sqrt[2]/2]", "True");
}
static void test_stress_sum_of_5th_roots_of_unity(void) {
    /* Sum of all five 5th roots of unity is 0. */
    assert_pzq(
        "PossibleZeroQ["
        "Sum[E^(2 Pi I k/5), {k, 0, 4}]]",
        "True");
}
static void test_stress_log_e_squared(void) {
    /* Log[E^2] - 2 == 0 (Log[Exp[2]] simplifies via the symbolic rule). */
    assert_pzq("PossibleZeroQ[Log[E^2] - 2]", "True");
}

/* ============================================================== */
/*  8. Catastrophic-cancellation regressions                      */
/* ============================================================== */

static void test_cancel_machine_overflow_1(void) {
    /* Same as Stage 2 case but at 30 orders of magnitude. */
    assert_pzq("PossibleZeroQ[10^30 + 1 - 10^30]", "False");
}
static void test_cancel_machine_overflow_2(void) {
    assert_pzq("PossibleZeroQ[2^100 + 1 - 2^100]", "False");
}
static void test_cancel_pair_diff(void) {
    /* Sum that is exactly 0 numerically; should *still* be True. */
    assert_pzq("PossibleZeroQ[10^30 - 10^30]", "True");
}
static void test_cancel_trig_near_zero_real(void) {
    /* Sin[Pi] is ~1e-16 at machine precision — must NOT mistake the
     * tiny non-zero in (Sin[Pi] + 1) for actual zero. */
    assert_pzq("PossibleZeroQ[Sin[Pi] + 1]", "False");
}

/* ============================================================== */
/*  9. Memory-leak smoke load                                     */
/* ============================================================== */

static void test_memory_smoke_load(void) {
    /* 500 invocations across all three stages.  Run under
     * `valgrind --leak-check=full` to confirm no per-call leaks. */
    seed_rng(42);
    for (int i = 0; i < 500; ++i) {
        Expr* p; Expr* r;
        const char* inputs[] = {
            "PossibleZeroQ[0]",
            "PossibleZeroQ[(x + 1)(x - 1) - x^2 + 1]",
            "PossibleZeroQ[E^Pi - Pi^E]",
            "PossibleZeroQ[Sin[x]^2 + Cos[x]^2 - 1]",
            "PossibleZeroQ[Sqrt[x^2] - x]"
        };
        const char* in = inputs[i % 5];
        p = parse_expression(in);
        r = evaluate(p);
        expr_free(p);
        expr_free(r);
    }
}

/* ============================================================== */
/*  10. Documented failure battery (POSSIBLE_ZEROQ_FAILURES.md)    */
/* ============================================================== */

/* Each case below is an identically-zero expression that the previous
 * implementation reported False on some runs (flaky) or always (consistently
 * wrong).  The verdict is now deterministic (the Schwartz-Zippel sampler is
 * seeded from the input's structural hash, independent of the global PRNG), so
 * a single assertion suffices.  The fixes: real-line sampling (no branch-cut
 * crossings, no special-function magnitude blow-up) and a shrinkage-trend
 * numeric ladder that does not commit False on deep cancellation.  We also
 * reseed the global PRNG to a hostile value first to prove the verdict no
 * longer depends on it. */

static void test_battery_gamma_recurrence(void) {
    /* Catastrophic cancellation: Gamma was large at the old complex samples,
     * so the identically-zero difference read as non-zero. */
    seed_rng(1);
    assert_pzq("PossibleZeroQ[Gamma[x + 1] - x Gamma[x]]", "True");
    seed_rng(999983);
    assert_pzq("PossibleZeroQ[Gamma[x + 1] - x Gamma[x]]", "True");
}

static void test_battery_gamma_recurrence_perturbed(void) {
    /* Control: the same shape plus 1 is a genuine non-zero -> False. */
    seed_rng(7);
    assert_pzq("PossibleZeroQ[Gamma[x + 1] - x Gamma[x] + 1]", "False");
}

static void test_battery_weierstrass_cosh_roundtrip(void) {
    /* Antiderivative roundtrip whose closed form carries ArcTan/Log: the old
     * complex samples crossed branch cuts.  This is the integrate_jeffrey
     * flake. */
    seed_rng(3);
    assert_pzq(
        "PossibleZeroQ[D[Integrate[1/(5 + 3 Cosh[x]), x] /. Floor[_] -> 0, x]"
        " - 1/(5 + 3 Cosh[x])]", "True");
}

static void test_battery_weierstrass_cosh_product_roundtrip(void) {
    seed_rng(5);
    assert_pzq(
        "PossibleZeroQ[D[Integrate[Cosh[x] Cosh[2 x], x, Method -> \"Weierstrass\"]"
        " /. Floor[_] -> 0, x] - Cosh[x] Cosh[2 x]]", "True");
}

static void test_battery_log_exp_real_line(void) {
    /* Log[Exp[x]] - x vanishes on the real line and on the principal strip
     * |Im x| < Pi, and is -2 Pi I for Im x in (Pi, 3 Pi]: not identically zero
     * over C, the domain of a symbol with no assumption.  Over the reals it is
     * zero. */
    seed_rng(11);
    assert_pzq("PossibleZeroQ[Log[Exp[x]] - x]", "False");
    assert_pzq("PossibleZeroQ[Log[Exp[x]] - x, Assumptions -> Element[x, Reals]]", "True");
}

/* With no assumption a free symbol is a generic COMPLEX number.  An
 * expression that vanishes at every real point but not as an analytic
 * function over C -- a principal-branch expression is only piecewise analytic
 * -- is not identically zero, and one that vanishes on one side of a cut only
 * (Sqrt[x^2] - x, zero for Re x > 0) is not either.  An assumption confines
 * the sample points to its region. */
static void test_complex_default_domain(void) {
    /* zero for every real x; at x = 1/2 + I, (x^4)^(1/4) = -I x != Sqrt[x^2] = x */
    assert_pzq("PossibleZeroQ[(x^4)^(1/4) - Sqrt[x^2]]", "False");
    assert_pzq("PossibleZeroQ[(x^4)^(1/4) - Sqrt[x^2], Assumptions -> Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[(x^4)^(1/4) - Abs[x], Assumptions -> Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[(x^6)^(1/6) - (x^2)^(1/2)]", "False");
    /* zero on the half plane Re x > 0 only */
    assert_pzq("PossibleZeroQ[Sqrt[x^2] - x]", "False");
    assert_pzq("PossibleZeroQ[(x^2)^(1/2) - x, Assumptions -> x > 0]", "True");
    assert_pzq("PossibleZeroQ[(x^2)^(1/2) - x, Assumptions -> Re[x] > 0]", "True");
    /* a G form in x^4 of a Bessel function: equal to BesselJ[1/3, 2 x^2] on
     * the real line and on |Arg[x]| < Pi/4, not elsewhere (an antiderivative
     * verifier used to accept such forms) */
    assert_pzq("PossibleZeroQ[MeijerG[{{}, {}}, {{1/6}, {-1/6}}, x^4] - BesselJ[1/3, 2 x^2]]", "False");
    assert_pzq("PossibleZeroQ[MeijerG[{{}, {}}, {{1/6}, {-1/6}}, x^4] - BesselJ[1/3, 2 x^2], "
               "Assumptions -> Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[(x^4)^(1/6) BesselJ[1/3, 2 x^2]/(x^2)^(1/3) - BesselJ[1/3, 2 x^2]]", "False");
    /* one parameter real, the other not: Sqrt[a^2 b^2] - Sqrt[a^2] Sqrt[b^2] */
    assert_pzq("PossibleZeroQ[Sqrt[a^2 b^2] - Sqrt[a^2] Sqrt[b^2]]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[a^2 b^2] - Sqrt[a^2] Sqrt[b^2], "
               "Assumptions -> Element[{a, b}, Reals]]", "True");
    /* analytic identities stay identities over C */
    assert_pzq("PossibleZeroQ[Sqrt[x^2]^2 - x^2]", "True");
    assert_pzq("PossibleZeroQ[Gamma[x + 1] - x Gamma[x]]", "True");
    assert_pzq("PossibleZeroQ[D[ArcTan[x], x] - 1/(1 + x^2)]", "True");
    assert_pzq("PossibleZeroQ[Exp[Log[x]] - x]", "True");
    assert_pzq("PossibleZeroQ[ArcSin[x] + ArcCos[x] - Pi/2]", "True");
}

/* ============================================================== */
/*  11. Algebraic-constant guard (Phase 2)                        */
/*                                                                */
/*  Expressions mixing free symbols with a radical / root of      */
/*  unity bypass the Stage-1 Together∘Cancel (which blows up over  */
/*  an extension Q(α)) and are decided by Schwartz–Zippel.  These  */
/*  pin both correctness (true zeros → True, true non-zeros →      */
/*  False) and termination (the projection would hang otherwise).  */
/* ============================================================== */

/* True zero over Q(ζ_6): (x - a)(x + a) - (x^2 - a^2), a = (-1)^(1/3),
 * a^2 = (-1)^(2/3). */
static void test_alg_cyclotomic_diff_of_squares(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[(x - (-1)^(1/3)) (x + (-1)^(1/3)) "
               "- (x^2 - (-1)^(2/3))]", "True");
}

/* True zero: 1 + ζ_3 + ζ_3^2 = 0 with ζ_3 = (-1)^(2/3), scaled by free x. */
static void test_alg_roots_of_unity_sum_zero(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[x (1 + (-1)^(2/3) + ((-1)^(2/3))^2)]", "True");
}

/* True zero: Sqrt[x]^2 - x. */
static void test_alg_sqrt_square(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Sqrt[x]^2 - x]", "True");
}

/* True zero: (Sqrt[x+1] - Sqrt[x])(Sqrt[x+1] + Sqrt[x]) - 1. */
static void test_alg_conjugate_radical_product(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[(Sqrt[x+1] - Sqrt[x]) (Sqrt[x+1] + Sqrt[x]) - 1]",
               "True");
}

/* The headline non-blowup case: the 4-term cyclotomic V4 projection of
 * t/(t^3+8) over the involutions of t^3-1 (Exp[2πI/3] = (-1)^(2/3)
 * inlined).  It is identically zero; before the guard this did not finish
 * in minutes (Stage-1 Together over Q(ζ_3) is super-polynomial), now it is
 * decided by sampling in ~40ms.  The test PASSING within the suite's normal
 * runtime IS the termination regression guard. */
static void test_alg_cyclotomic_projection_nonblowup(void) {
    seed_rng(42);
    assert_pzq(
        "PossibleZeroQ[t/(8 + t^3) + (2 + t)/((-1 + t) (8 + (2 + t)^3/(-1 + t)^3))"
        " + (-2 (-1)^(1/3) + t)/((-1 + (-1)^(2/3) t)"
        " (8 + (-2 (-1)^(1/3) + t)^3/(-1 + (-1)^(2/3) t)^3))"
        " + (2 (-1)^(2/3) + t)/((-1 - (-1)^(1/3) t)"
        " (8 + (2 (-1)^(2/3) + t)^3/(-1 - (-1)^(1/3) t)^3))]", "True");
}

/* True non-zeros — the guard must still reach FALSE via sampling. */
static void test_alg_nonzero_root_of_unity_shift(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[x + (-1)^(1/3)]", "False");
}

static void test_alg_nonzero_sqrt_shift(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Sqrt[x] - 1]", "False");
}

static void test_alg_nonzero_quadratic(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[x^2 - (-1)^(1/3)]", "False");
}

static void test_alg_nonzero_radical_integrand(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[(x - 1)/((x + 2) Sqrt[x^3 - 1])]", "False");
}

/* No regression: a purely rational identity has no algebraic constant, so
 * the guard does NOT fire and Stage-1 Together∘Cancel still proves it. */
static void test_alg_rational_no_regression(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[1/x + 1/y - (x + y)/(x y)]", "True");
    assert_pzq("PossibleZeroQ[(x^2 - 1)/(x - 1) - (x + 1)]", "True");
}

/* ============================================================== */
/*  12. Zippel rigor — pure rational functions decide False        */
/*      RIGOROUSLY (exact Q-normalization, no sampling).           */
/* ============================================================== */

/* Genuine non-zero pure rational functions: the normalized numerator is a
 * non-zero polynomial over Q, so False is exact (DeMillo-Lipton-Schwartz-Zippel
 * realized by exact arithmetic — no probability of error, no random draw). */
static void test_rigor_linear_nonzero(void) {
    assert_pzq("PossibleZeroQ[x + y]", "False");
}
static void test_rigor_multivar_monomial_nonzero(void) {
    assert_pzq("PossibleZeroQ[x y z - 1]", "False");
}
static void test_rigor_rational_form_nonzero(void) {
    assert_pzq("PossibleZeroQ[(x + 1)/(x - 1)]", "False");
}
static void test_rigor_negative_power_nonzero(void) {
    /* 1/x^2 + 1/y is a rational function (Power with integer exponents). */
    assert_pzq("PossibleZeroQ[1/x^2 + 1/y]", "False");
}
static void test_rigor_binomial_residue_nonzero(void) {
    /* (x + y)^2 - x^2 - y^2 = 2 x y, a non-zero polynomial. */
    assert_pzq("PossibleZeroQ[(x + y)^2 - x^2 - y^2]", "False");
}
static void test_rigor_high_degree_nonzero(void) {
    assert_pzq("PossibleZeroQ[x^25 - x^24 + x - 1]", "False");
}
static void test_rigor_three_var_rational_nonzero(void) {
    assert_pzq("PossibleZeroQ[a/(b c) + b/(a c) - c/(a b)]", "False");
}
/* Rigor must be DETERMINISTIC and require no PRNG: reseed hostile, verify. */
static void test_rigor_deterministic_no_prng(void) {
    seed_rng(999983);
    assert_pzq_stable("PossibleZeroQ[x + y]", "False", 5);
    seed_rng(1);
    assert_pzq_stable("PossibleZeroQ[(x + y)^2 - x^2 - y^2]", "False", 5);
}
/* The rigorous-False path must NOT be misapplied to expressions whose apparent
 * "non-zero numerator" is only an artifact of treating a transcendental head as
 * an opaque indeterminate — these are genuine identities and must stay True. */
static void test_rigor_not_misapplied_trig(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Sin[2 x] - 2 Sin[x] Cos[x]]", "True");
}
static void test_rigor_not_misapplied_tan(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Tan[x] - Sin[x]/Cos[x]]", "True");
}
static void test_rigor_not_misapplied_exp(void) {
    seed_rng(42);
    assert_pzq("PossibleZeroQ[Exp[x + y] - Exp[x] Exp[y]]", "True");
}
/* Named ALGEBRAIC constants satisfy polynomial relations, so they must be
 * EXCLUDED from the pure-rational class (else GoldenRatio^2 - GoldenRatio - 1,
 * an identity, would be mis-decided False). */
static void test_rigor_algebraic_constant_excluded(void) {
    assert_pzq("PossibleZeroQ[GoldenRatio^2 - GoldenRatio - 1]", "True");
}
/* Pure-rational identities still decide True (Stage 1's TRUE path, unchanged). */
static void test_rigor_pure_rational_zero_still_true(void) {
    assert_pzq("PossibleZeroQ[(x^3 - 1)/(x - 1) - (x^2 + x + 1)]", "True");
    assert_pzq("PossibleZeroQ[1/(x (x + 1)) - (1/x - 1/(x + 1))]", "True");
}

/* ============================================================== */
/*  13. Precision-ladder early-exit — deep-cancellation zeros      */
/*      stay True; genuine tiny non-zeros stay False.              */
/* ============================================================== */

/* Radical denesting identities cancel to ~machine-epsilon and only survive via
 * the MPFR ladder; the deep-zero early-exit must still return True. */
static void test_ladder_denest_sqrt6(void) {
    assert_pzq("PossibleZeroQ[Sqrt[5 + 2 Sqrt[6]] - Sqrt[3] - Sqrt[2]]", "True");
}
static void test_ladder_denest_sqrt2(void) {
    assert_pzq("PossibleZeroQ[Sqrt[3 + 2 Sqrt[2]] - 1 - Sqrt[2]]", "True");
}
static void test_ladder_denest_cube(void) {
    /* (2 + Sqrt[5])^(1/3) - (1 + Sqrt[5])/2 :  a Ramanujan-style denesting. */
    assert_pzq("PossibleZeroQ[(2 + Sqrt[5])^(1/3) - (1 + Sqrt[5])/2]", "True");
}
/* Genuine small non-zeros must NOT be swallowed by the early-exit: a residual
 * that plateaus (never shrinks) at its true value is decisively False. */
static void test_ladder_tiny_nonzero_resolvable(void) {
    /* Sqrt[10^12 + 1] - 10^6 ~ 5e-7 : small but a genuine non-zero. */
    assert_pzq("PossibleZeroQ[Sqrt[10^12 + 1] - 10^6]", "False");
}
static void test_ladder_close_irrational_nonzero(void) {
    assert_pzq("PossibleZeroQ[Sqrt[2] - 1.41421356]", "False");
}
/* Free-symbol algebraic true-zero routed through the confirm ladder (the exact
 * path the early-exit optimizes) must stay True across hostile seeds. */
static void test_ladder_conjugate_radical_symbolic(void) {
    for (int64_t s = 1; s <= 4; ++s) {
        seed_rng(s);
        assert_pzq(
            "PossibleZeroQ[(Sqrt[x + 1] - Sqrt[x]) (Sqrt[x + 1] + Sqrt[x]) - 1]",
            "True");
    }
}

/* ============================================================== */
/*  14. Large-tree performance guard (POSSIBLE_ZEROQ_FAILURES B2)  */
/* ============================================================== */

/* A large identically-zero algebraic expression with free symbols forces the
 * Schwartz-Zippel confirm phase to climb the MPFR ladder on a big tree — the
 * exact cost pattern of case B2 (the parametric Goursat round-trip). Before the
 * ladder early-exit each confirm sample climbed to 1000 bits on the whole tree;
 * now it stops once the residual has provably shrunk. We assert both the
 * correct verdict (True) and a generous wall-clock ceiling so a regression that
 * re-introduces the full-ladder cost is caught. The zero factor
 * (Sqrt[x]^2 - x) is multiplied by a large expanded multinomial to inflate the
 * tree without changing the verdict. */
static void test_perf_large_algebraic_zero(void) {
    seed_rng(42);
    assert_pzq_timed(
        "PossibleZeroQ[(Sqrt[x]^2 - x) Expand[(a + b + c + d)^10]]",
        "True", 4.0);
}
/* A large PURE-rational non-zero must be decided instantly by the rigorous
 * Stage-1 path (no sampling, no ladder) — a strong upper bound proves it. */
static void test_perf_large_rational_nonzero_instant(void) {
    assert_pzq_timed(
        "PossibleZeroQ[Expand[(a + b + c + d)^12] - Expand[(a + b + c + d)^12] + a]",
        "False", 2.0);
}

/* ============================================================== */
/*  15. FLINT kernel-generator zero test (flint_mpoly_is_zero)     */
/*                                                                */
/*  These exercise the FLINT-backed is_zero_poly accelerator on   */
/*  the "opaque generator" regime it was written for: polynomials */
/*  whose indeterminates are not bare symbols but maximal          */
/*  non-polynomial kernels (Log[x], Sin[x], x^x, …). The verdict   */
/*  must be identical to the classical path; running the whole     */
/*  binary under MATHILDA_ZEROTEST_DIFF=1 additionally aborts on   */
/*  any FLINT-vs-classical disagreement.                           */
/* ============================================================== */

/* Kernel generators expand atomically: (Log[x]+1)^3 - its expansion == 0. */
static void test_flint_kernel_log_cube_zero(void) {
    assert_pzq("PossibleZeroQ[(Log[x] + 1)^3 - Expand[(Log[x] + 1)^3]]", "True");
}
/* Several distinct kernel generators sharing an inner symbol stay independent. */
static void test_flint_kernel_multi_zero(void) {
    assert_pzq(
        "PossibleZeroQ[(Log[x] + Sin[x] + x)^2 - Expand[(Log[x] + Sin[x] + x)^2]]",
        "True");
}
/* x^x is one generator; x is another — a genuine multi-generator identity. */
static void test_flint_kernel_powtower_zero(void) {
    assert_pzq("PossibleZeroQ[(x^x + x)^2 - x^(2 x) - 2 x^x x - x^2]", "True");
}
/* Rational coefficients over Q must be carried exactly by fmpq_mpoly. */
static void test_flint_kernel_rational_coeff_zero(void) {
    assert_pzq(
        "PossibleZeroQ[(1/3) Log[x]^2 + (2/5) Log[x] - Expand[(1/3) Log[x]^2 + (2/5) Log[x]]]",
        "True");
}
/* A near-miss: same shape but one coefficient off — provably non-zero. */
static void test_flint_kernel_nonzero(void) {
    assert_pzq("PossibleZeroQ[(Log[x] + 1)^2 - Log[x]^2 - 2 Log[x]]", "False");
}
static void test_flint_kernel_nonzero_multi(void) {
    assert_pzq("PossibleZeroQ[Sin[x] Cos[y] - Cos[y] Sin[x] + Sin[x]]", "False");
}
/* Orderless commuting kernels cancel to zero. */
static void test_flint_kernel_commute_zero(void) {
    assert_pzq("PossibleZeroQ[Sin[x] Cos[y] - Cos[y] Sin[x]]", "True");
}
/* Decline cases: FLINT can't model these coefficients, so is_zero_poly must
 * fall back to the classical path and still return the right verdict. */
static void test_flint_decline_pi_coeff_zero(void) {
    assert_pzq("PossibleZeroQ[Pi Log[x] - Log[x] Pi]", "True");
}
static void test_flint_decline_complex_coeff_zero(void) {
    assert_pzq("PossibleZeroQ[(2 + 3 I) x - x (2 + 3 I)]", "True");
}
static void test_flint_decline_frac_power_nonzero(void) {
    /* x^(1/2) is not a polynomial in x — classical returns non-zero. */
    assert_pzq("PossibleZeroQ[Sqrt[x] + 1]", "False");
}

/* ---- Differential fuzzer over random kernel polynomials ---------------- *
 * Builds random polynomials in a fixed generator set that mixes bare symbols
 * and opaque kernels, then asserts the two invariants that must hold for ANY
 * polynomial P:  P - Expand[P] == 0  and  P - Expand[P] + g != 0  (g a
 * generator). Deterministic (fixed-seed LCG) so failures reproduce. Under
 * MATHILDA_ZEROTEST_DIFF=1 every one of these calls also cross-checks the
 * FLINT and classical verdicts inside is_zero_poly and aborts on any mismatch,
 * making this the primary correctness gate for the accelerator. */
static uint64_t fz_state;
static void fz_seed(uint64_t s) { fz_state = s ? s : 1; }
static uint32_t fz_rand(void) {
    /* SplitMix64 step — good distribution, fully deterministic. */
    fz_state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = fz_state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    return (uint32_t)z;
}

/* The generator alphabet the fuzzer draws from: bare symbols and kernels that
 * collect_variables treats as opaque indeterminates. */
static const char* const FZ_GENS[] = {
    "x", "y", "Log[x]", "Sin[y]", "x^x", "Cos[x]", "z"
};
#define FZ_NGEN ((int)(sizeof(FZ_GENS) / sizeof(FZ_GENS[0])))

/* Append a random monomial "c g1^e1 g2^e2 ..." to buf. Returns bytes written. */
static void fz_build_poly(char* buf, size_t cap, int nterms) {
    size_t len = 0;
    buf[0] = '\0';
    for (int t = 0; t < nterms; t++) {
        char term[256];
        int64_t num = (int64_t)(fz_rand() % 9) + 1;          /* 1..9 */
        int64_t den = (int64_t)(fz_rand() % 4) + 1;          /* 1..4 */
        int sign = (fz_rand() & 1) ? 1 : -1;
        int n = snprintf(term, sizeof term, "%s%lld/%lld",
                         sign < 0 ? "-" : "+", (long long)num, (long long)den);
        int ngfac = 1 + (int)(fz_rand() % 3);                /* 1..3 gens */
        for (int f = 0; f < ngfac; f++) {
            const char* g = FZ_GENS[fz_rand() % FZ_NGEN];
            int e = 1 + (int)(fz_rand() % 3);                /* exp 1..3 */
            n += snprintf(term + n, sizeof term - (size_t)n, " %s^%d", g, e);
        }
        if (len + (size_t)n + 1 >= cap) break;
        memcpy(buf + len, term, (size_t)n + 1);
        len += (size_t)n;
    }
    if (len == 0) snprintf(buf, cap, "1");
}

static void test_flint_fuzz_kernel_differential(void) {
    fz_seed(0xC0FFEEULL);
    char poly[4096], input[8300];
    const int ITERS = 400;
    for (int i = 0; i < ITERS; i++) {
        int nterms = 2 + (int)(fz_rand() % 6);
        fz_build_poly(poly, sizeof poly, nterms);

        /* Invariant 1: P - Expand[P] is identically zero. */
        snprintf(input, sizeof input,
                 "PossibleZeroQ[(%s) - Expand[(%s)]]", poly, poly);
        assert_pzq(input, "True");

        /* Invariant 2: P - Expand[P] + g is non-zero for a generator g. */
        const char* g = FZ_GENS[fz_rand() % FZ_NGEN];
        snprintf(input, sizeof input,
                 "PossibleZeroQ[(%s) - Expand[(%s)] + %s]", poly, poly, g);
        assert_pzq(input, "False");
    }
}

/* ============================================================== */
/*  16. Exponential-combining normalisation (Stage 0.5)           */
/*                                                                */
/*  A Gaussian x Erf residual                                    */
/*  whose same-base exponentials (E^(-x^2/2) from the solution,   */
/*  E^(x^2/2) from differentiating Erf[-I x/Sqrt2]) sit in        */
/*  SEPARATE summands never combined to E^0, so every             */
/*  Schwartz-Zippel sample numericalised as a tiny*huge           */
/*  catastrophic cancellation and the precision ladder climbed to */
/*  1000 bits, hanging (> 20 s, flooding $IterationLimit).  The    */
/*  recogniser now ExpandAlls a non-linear-exponent input first,  */
/*  collapsing the exponentials before the ladder runs.  The      */
/*  timed asserts are the hang-regression guard.                  */
/* ============================================================== */

/* Body b solving y'' + x y' + y == 0 — the exact repro. */
#define ZT_ERF_BODY \
    "E^(-1/2 x^2) (C[1] + I (C[2] Sqrt[Pi] Erf[-(I x)/Sqrt[2]]) / Sqrt[2])"

static void test_expcomb_erf_ode_residual(void) {
    assert_pzq_timed(
        "PossibleZeroQ[With[{b = " ZT_ERF_BODY "}, D[b, {x, 2}] + x D[b, x] + b]]",
        "True", 5.0);
}
static void test_expcomb_erf_ode_residual_numeric_consts(void) {
    assert_pzq_timed(
        "PossibleZeroQ[With[{b = E^(-1/2 x^2) (3 + I (5 Sqrt[Pi] "
        "Erf[-(I x)/Sqrt[2]]) / Sqrt[2])}, D[b, {x, 2}] + x D[b, x] + b]]",
        "True", 5.0);
}
static void test_expcomb_gaussian_only_residual(void) {
    /* C[1] E^(-x^2/2) alone also solves y'' + x y' + y == 0 (no Erf); the
     * Gaussian's non-linear exponent still trips the normalisation. */
    assert_pzq_timed(
        "PossibleZeroQ[With[{b = C[1] E^(-x^2/2)}, D[b, {x, 2}] + x D[b, x] + b]]",
        "True", 5.0);
}
static void test_expcomb_erf_derivative_identity(void) {
    assert_pzq_timed("PossibleZeroQ[D[Erf[x], x] - 2/Sqrt[Pi] E^(-x^2)]", "True", 5.0);
}
static void test_expcomb_erfi_derivative_identity(void) {
    assert_pzq_timed("PossibleZeroQ[D[Erfi[x], x] - 2/Sqrt[Pi] E^(x^2)]", "True", 5.0);
}

/* Matched non-identities: adding a clean, non-overflowing term to the zero
 * residual must still be rejected — the normalisation must not become a
 * yes-machine.  (A genuine non-identity differing only INSIDE the E*Erf
 * tiny*huge terms, e.g. D[b,x]-b, is a documented pre-existing sampler
 * limitation, not asserted here.) */
static void test_expcomb_residual_plus_gaussian_nonzero(void) {
    assert_pzq("PossibleZeroQ[With[{b = " ZT_ERF_BODY
               "}, D[b, {x, 2}] + x D[b, x] + b + E^(-x^2/2)]]", "False");
}
static void test_expcomb_residual_plus_one_nonzero(void) {
    assert_pzq("PossibleZeroQ[With[{b = " ZT_ERF_BODY
               "}, D[b, {x, 2}] + x D[b, x] + b + 1]]", "False");
}
static void test_expcomb_residual_plus_x_nonzero(void) {
    assert_pzq("PossibleZeroQ[With[{b = " ZT_ERF_BODY
               "}, D[b, {x, 2}] + x D[b, x] + b + x]]", "False");
}

/* Verdict preservation: ExpandAll is value-preserving, so every pre-existing
 * exponential / trig-exp verdict is unchanged (whether or not the non-linear
 * gate fires). */
static void test_expcomb_preserve_exp_product(void) {
    assert_pzq("PossibleZeroQ[E^(2 x) - E^x E^x]", "True");   /* linear: gate skips */
    assert_pzq("PossibleZeroQ[E^(x + y) - E^x E^y]", "True"); /* linear: gate skips */
    assert_pzq("PossibleZeroQ[E^(-x^2) E^(x^2) - 1]", "True");/* non-linear: gate fires */
}
static void test_expcomb_preserve_exp_nonzero(void) {
    assert_pzq("PossibleZeroQ[E^x - E^(2 x)]", "False");
}
static void test_expcomb_preserve_trigexp(void) {
    assert_pzq("PossibleZeroQ[E^(I x) + E^(-I x) - 2 Cos[x]]", "True");
}

/* Determinism: the verdict is a pure function of the normalised input. */
static void test_expcomb_stable(void) {
    assert_pzq_stable(
        "PossibleZeroQ[With[{b = " ZT_ERF_BODY "}, D[b, {x, 2}] + x D[b, x] + b]]",
        "True", 5);
}

/* Group 17 — structural non-zero certificate (Stage 0b).  The exponential is
 * entire and has no zeros, so any product of exponentials and finite non-zero
 * constants is provably non-zero — decided FALSE with no numeric sampling.  The
 * flagship case (-E^(-a x)) previously read as True: its exponent -a x reaches
 * ~10^3 at the sampler's moderate range, so E over/underflows at every point
 * and the residual is mistaken for an identity. */
static void test_nonzero_cert_neg_exp(void) {
    assert_pzq("PossibleZeroQ[-E^(-a x)]", "False");
}
static void test_nonzero_cert_bare_exp(void) {
    assert_pzq("PossibleZeroQ[E^x]", "False");
    assert_pzq("PossibleZeroQ[Exp[x]]", "False");
}
static void test_nonzero_cert_const_times_exp(void) {
    assert_pzq("PossibleZeroQ[3 E^(x + y)]", "False");
    assert_pzq("PossibleZeroQ[-1/E^(a x)]", "False");
}
static void test_nonzero_cert_nonE_base(void) {
    assert_pzq("PossibleZeroQ[2^n]", "False");       /* non-zero constant base */
    assert_pzq("PossibleZeroQ[(E^x)^y]", "False");   /* recursive: base non-zero */
}
static void test_nonzero_cert_complex(void) {
    assert_pzq("PossibleZeroQ[3 + I y]", "False");   /* non-zero real part */
}
/* The certificate is sound: it never fires on something that can vanish, so
 * genuine identities are unaffected and still decide TRUE. */
static void test_nonzero_cert_preserves_identities(void) {
    assert_pzq("PossibleZeroQ[E^x - E^x]", "True");
    assert_pzq("PossibleZeroQ[Sin[x]^2 + Cos[x]^2 - 1]", "True");
    assert_pzq("PossibleZeroQ[x^2]", "False");       /* not id. zero; cert abstains */
}
/* Unconditional, so it holds under assumptions too. */
static void test_nonzero_cert_assuming(void) {
    assert_pzq("PossibleZeroQ[-E^(-a x), Assumptions -> a > 0]", "False");
}

/* Group 18 — overflow-robust Schwartz-Zippel sampler
 * (wide dynamic range).  A Plus of widely-
 * separated exponentials is not covered by the Stage-0b certificate and reaches
 * the sampler.  At a sample where a symbol-dependent exponent is large, E over-
 * flows to IEEE +/-Inf; the old sampler ABORTED on the first such UNKNOWN and
 * collapsed the whole test to True — a wrong/flaky verdict for a nowhere-zero
 * function, decided only by which hash-seeded draw came first.  The fix re-draws
 * an overflow point from a smaller magnitude shell (or skips it), so the finite
 * points decide FALSE.  Only the IEEE-overflow class is re-drawn, so identities
 * and non-overflowing inputs are unchanged. */
static void test_overflow_wide_exp_sum(void) {
    /* Nowhere zero; both terms overflow at negative samples in the full shell. */
    assert_pzq("PossibleZeroQ[E^(-10 t) + E^(-100 t)]", "False");
    assert_pzq("PossibleZeroQ[E^(-t) + E^(-1000 t)]", "False");
}
static void test_overflow_gaussian_plus_recurrence(void) {
    /* Gamma[x+1] - x Gamma[x] == 0, so this is E^(x^2) — nowhere zero; E^(x^2)
     * overflows at the full shell and must re-draw to a finite point. */
    assert_pzq("PossibleZeroQ[Gamma[x + 1] - x Gamma[x] + E^(x^2)]", "False");
}
static void test_overflow_verdict_stable(void) {
    /* Deterministic: the overflow re-draw consumes a seeded stream, so the
     * verdict is a pure function of the input (no draw-order flakiness). */
    assert_pzq_stable("PossibleZeroQ[E^(-10 t) + E^(-100 t)]", "False", 8);
}
static void test_overflow_preserves_true_identities(void) {
    /* Overflow-prone GENUINE identities must still decide True: the re-draw finds
     * a finite shell where the residual resolves to zero. */
    assert_pzq("PossibleZeroQ[Gamma[x + 1] - x Gamma[x]]", "True");
    assert_pzq("PossibleZeroQ[E^(x^2) (Cos[x]^2 + Sin[x]^2 - 1)]", "True");
    assert_pzq("PossibleZeroQ[D[Erfi[x], x] - 2/Sqrt[Pi] E^(x^2)]", "True");
}
static void test_overflow_unimplemented_head_unchanged(void) {
    /* A genuinely unimplemented head is a symbolic residue (NOT overflow).  The
     * builtin abstracts it to a fresh symbol (v0.6127), so it is sampled like
     * any variable and the answer is the reference's False. */
    assert_pzq("PossibleZeroQ[UndefinedZQHead[x] + 1]", "False");
}

/* Group 19 — numeric-function-head magnitude-decline re-draw
 * A numeric special function can DECLINE
 * past its numeric window and return its own unevaluated head on numeric args
 * (the live case is N[PolyLog[2, z]] for |z| >~ 300 -> PolyLog[2.0, z]).  That is
 * a numeric coordinate the evaluator could compute at a smaller argument, not a
 * symbolic residue — the old sampler treated it as undecidable and ABORTED the
 * whole test to UNKNOWN -> True on the first such point, a wrong/flaky verdict
 * for a nowhere-zero function.  The fix recognises a residue built only from
 * ATTR_NUMERICFUNCTION heads on numeric args (residue_is_numeric_decline) and
 * re-draws it from a smaller magnitude shell, exactly like an IEEE overflow, so a
 * resolving point decides FALSE.  (Gamma, the backlog's original example, no
 * longer declines — it returns a finite extended-range value that overflows a
 * double and is already handled by the Group-18 overflow path.) */
static void test_decline_polylog_nowhere_zero(void) {
    /* PolyLog[2, x^2] + c is nowhere zero; at large sampled x the dilog declines,
     * and the re-draw must reach a small-x point where it resolves to FALSE. */
    assert_pzq("PossibleZeroQ[PolyLog[2, x^2] + 1]", "False");
    assert_pzq("PossibleZeroQ[PolyLog[2, x^2] + 5]", "False");
    assert_pzq("PossibleZeroQ[PolyLog[3, x^4] + 1]", "False");
}
static void test_decline_verdict_stable(void) {
    /* Deterministic: the re-draw consumes a seeded stream, so the verdict is a
     * pure function of the input (no draw-order flakiness). */
    assert_pzq_stable("PossibleZeroQ[PolyLog[2, x^2] + 1]", "False", 8);
}
static void test_decline_preserves_true_identity(void) {
    /* A genuine identity whose terms decline at large shells must still decide
     * True: the re-draw finds a resolving shell (and here the structural stage
     * cancels it outright). */
    assert_pzq("PossibleZeroQ[PolyLog[2, x^2] - PolyLog[2, x^2]]", "True");
}
static void test_decline_undefined_head_unchanged(void) {
    /* An undefined head carries NO ATTR_NUMERICFUNCTION, so it is NOT a magnitude
     * decline; the builtin abstracts it to a fresh symbol (v0.6127), giving the
     * reference's False. */
    assert_pzq("PossibleZeroQ[UndefinedZQHead[x^2] + 1]", "False");
}

/* Group 20 — huge-scale deep-cancellation false-negative
 * An identically-zero expression whose two
 * terms are astronomically large (Cosh[x]^(2k) and (1 - Tanh[x]^2)^(-k) are
 * equal since 1 - Tanh^2 = Sech^2 = 1/Cosh^2) defeats the machine-precision
 * screen: the (1 - near-1) subtraction inside Tanh loses far more than the
 * 52-bit mantissa, so the rung-0 residual is a large fraction of scale — above
 * the ZT_OBVIOUS_NONZERO_BITS gate — and the old decide_numeric / screen_point
 * settled a decisive FALSE without climbing (a WRONG answer).  The fix climbs
 * the full MPFR ladder at huge scale (decide_numeric_huge_scale) and trusts the
 * residual's shrink/plateau trend, so the cancellation collapses and the verdict
 * is TRUE. */
static void test_huge_cancel_zero_is_true(void) {
    assert_pzq("PossibleZeroQ[Cosh[27/2]^20 - (1 - Tanh[27/2]^2)^(-10)]", "True");
    assert_pzq("PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^(-15)]", "True");
    assert_pzq("PossibleZeroQ[Cosh[15]^40 - (1 - Tanh[15]^2)^(-20)]", "True");
    assert_pzq("PossibleZeroQ[Cosh[16]^20 - (1 - Tanh[16]^2)^(-10)]", "True");
}
static void test_huge_cancel_verdict_stable(void) {
    /* Deterministic: climbing the fixed ladder is a pure function of the input. */
    assert_pzq_stable("PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^(-15)]", "True", 8);
}
static void test_huge_cancel_genuine_nonzero_stays_false(void) {
    /* A genuine small non-zero whose huge terms cancel to a constant: the +1 is
     * masked by the machine artifact until ~1000 bits, where it resolves above
     * the top-rung floor and the verdict is correctly FALSE (NOT a wrong True). */
    assert_pzq("PossibleZeroQ[Cosh[14]^30 - (1 - Tanh[14]^2)^(-15) + 1]", "False");
    /* A genuine HUGE non-zero with no cancellation (a SUM) plateaus at the first
     * MPFR rung and rejects after a single extra evaluation. */
    assert_pzq("PossibleZeroQ[Cosh[14]^30 + (1 - Tanh[14]^2)^(-15)]", "False");
}
/* Group 22 -- magnitudes outside the double range.  The numeric stages read
 * every magnitude through a double, so a value below 2^-1074 was 0 ("zero")
 * and an operand scale above 2^1024 was Inf.  Every expected value here is
 * independent of the implementation: c 10^-k and c 10^k are non-zero for any
 * non-zero c; Exp[-10^4] - Exp[-10^4 - 10^-20] = e^-10^4 (1 - e^-10^-20) > 0;
 * 10^500 (Pi + 10^-30) - 10^500 Pi = 10^470; Exp[1 + 10^-20] - E =
 * E (e^10^-20 - 1) ~ 2.7 10^-20; Sin^2 + Cos^2 - 1 = 0 at any scale. */
static void test_range_tiny_and_huge_constants_nonzero(void) {
    static const char* cs[] = { "Pi", "E", "Sqrt[2]", "Log[3]", "Zeta[3]", "1/7" };
    static const char* ks[] = { "300", "309", "400", "1000", "10^5" };
    char buf[128];
    for (size_t i = 0; i < sizeof cs / sizeof cs[0]; ++i)
        for (size_t j = 0; j < sizeof ks / sizeof ks[0]; ++j) {
            snprintf(buf, sizeof buf, "PossibleZeroQ[%s 10^-%s]", cs[i], ks[j]);
            assert_pzq(buf, "False");
            snprintf(buf, sizeof buf, "PossibleZeroQ[%s 10^%s]", cs[i], ks[j]);
            assert_pzq(buf, "False");
        }
    assert_pzq("PossibleZeroQ[Pi/3^700]", "False");
    assert_pzq("PossibleZeroQ[I Pi/3^700]", "False");
    assert_pzq("PossibleZeroQ[I Pi/10^20]", "False");
    assert_pzq("PossibleZeroQ[(1 + I) Exp[-10^4]]", "False");
    assert_pzq("PossibleZeroQ[Pi/3^700 + E/3^700]", "False");
    assert_pzq("PossibleZeroQ[Pi/3^700 + Log[2]/3^800]", "False");
}
static void test_range_differences(void) {
    assert_pzq("PossibleZeroQ[Exp[-10^4] - Exp[-10^4 - 10^-20]]", "False");
    assert_pzq("PossibleZeroQ[10^500 (Pi + 10^-30) - 10^500 Pi]", "False");
    assert_pzq("PossibleZeroQ[Expand[10^500 (Pi + 10^-30)] - 10^500 Pi]", "False");
    assert_pzq("PossibleZeroQ[I 10^500 (Pi + 10^-30) - I 10^500 Pi]", "False");
    /* an exact machine zero followed by a resolved value is no plateau */
    assert_pzq("PossibleZeroQ[Exp[1 + 10^-20] - E]", "False");
    /* 1, hidden under a residual of e^10^4 2^-1000 at the top ladder rung */
    assert_pzq("PossibleZeroQ[Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1) + 1]", "False");
}
static void test_range_true_zeros_stay_zero(void) {
    assert_pzq("PossibleZeroQ[Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1]", "True");
    assert_pzq("PossibleZeroQ[Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1)]", "True");
    assert_pzq("PossibleZeroQ[Exp[-10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1)]", "True");
    assert_pzq("PossibleZeroQ[(Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1)/3^700]", "True");
    assert_pzq("PossibleZeroQ[10^500 (Sqrt[5 + 2 Sqrt[6]] - Sqrt[3] - Sqrt[2])]", "True");
    assert_pzq("PossibleZeroQ[(Sin[x]^2 + Cos[x]^2 - 1)/3^700]", "True");
}
static void test_range_symbolic_tiny_factor(void) {
    assert_pzq("PossibleZeroQ[x Pi/3^700]", "False");
    assert_pzq("PossibleZeroQ[x Exp[-10^4]]", "False");
    assert_pzq("PossibleZeroQ[Sin[x]/10^400]", "False");
}
static void test_huge_cancel_preserves_normal_identities(void) {
    /* Moderate-scale hyperbolic identities (below the huge gate) are unchanged. */
    assert_pzq("PossibleZeroQ[1/(1 - Tanh[x]^2) - Cosh[x]^2]", "True");
    assert_pzq("PossibleZeroQ[Sech[x]^(-2) - Cosh[x]^2]", "True");
    assert_pzq("PossibleZeroQ[Cosh[x]^2 - Sinh[x]^2 - 1]", "True");
}
/* A huge-scale point drawn as a MACHINE real.  N of a machine number stays
 * machine, so the MPFR rungs used to re-evaluate the same rounded point and
 * the cancellation noise of 1 - Tanh[x/2]^2 (~100 bits at |x| ~ 34) read as
 * a plateaued non-zero.  The ladder now climbs on the point's exact value, and
 * a residual that keeps falling with the bits added is a zero.  Before v0.593
 * half of these shifted identities came out False.  Since v0.596 every rung is
 * climbed on an exact point and the top two decide: at |x| ~ 60 the cancellation
 * needs ~400 bits, so the 200-bit rung still showed the uncancelled value. */
/* G-pzq-1: a cancellation deeper than the 1000-bit top rung.  Integrate's
 * Euler-substitution answer for (1 + u)(1 + u + u^2)^(3/2)/(2 u^2), u = E^(x^2)
 * (257 cM-3-152): E^(x^2) ~ 2^90 under (2 Sqrt[q] - 2 u - 1)^k denominators.
 * At x ~ -7.9 the residual reads 2^274 at 200/500/1000 bits and only collapses
 * at 2000; the exact-point climb now doubles past the ladder while the residual
 * is flat.  Read FALSE before.  Two genuine perturbations stay non-zero. */
static void test_huge_cancel_beyond_ladder(void) {
    assert_pzq("ztG = "
               "(21*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)]))/32 - (-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^2/"
               "8 + (-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^3/48 - 23/(-128 + 256*(-E^x^2 + Sqrt[1 + E^x^2 "
               "+ E^(2*x^2)])) + 667/(128 - 512*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)]) + 512*(-E^x^2 + Sqr"
               "t[1 + E^x^2 + E^(2*x^2)])^2) - 905/(128 - 768*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)]) + 140"
               "8*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^2 - 256*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^3 "
               "- 1536*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^4 + 1024*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2"
               ")])^5) + (2624*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)]))/(128 - 768*(-E^x^2 + Sqrt[1 + E^x^2"
               " + E^(2*x^2)]) + 1408*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^2 - 256*(-E^x^2 + Sqrt[1 + E^"
               "x^2 + E^(2*x^2)])^3 - 1536*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^4 + 1024*(-E^x^2 + Sqrt["
               "1 + E^x^2 + E^(2*x^2)])^5) - (1655*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^2)/(128 - 768*(-"
               "E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)]) + 1408*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^2 - 256"
               "*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^3 - 1536*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^4 "
               "+ 1024*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])^5) - (5*ArcTanh[-E^x^2 + Sqrt[1 + E^x^2 + E^"
               "(2*x^2)]])/2 - (41*Log[-1 + 2*(-E^x^2 + Sqrt[1 + E^x^2 + E^(2*x^2)])])/32"
               "; ztf = ((1 + E^x^2)*(1 + E^x^2 + E^(2*x^2))^(3/2)*x)/E^x^2; Null", "Null");
    assert_pzq("PossibleZeroQ[D[ztG, x] - ztf]", "True");
    assert_pzq("PossibleZeroQ[D[ztG, x] - ztf + x E^(x^2)/10^6]", "False");
    assert_pzq("PossibleZeroQ[D[ztG, x] - ztf + 1/10^20]", "False");
    /* the constant at one point: the rung-1 plateau no longer compares against
     * the machine residual, and a residual still falling at the top rung is a zero */
    assert_pzq("PossibleZeroQ[(D[ztG, x] - ztf) /. x -> -791127/100000]", "True");
    assert_pzq("PossibleZeroQ[Exp[300] + 1 - Exp[300]]", "False");
    assert_pzq("PossibleZeroQ[Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1) + 1]", "False");
}

/* Exact zeros whose top two ladder rungs read the same MAGNITUDE with
 * different VALUES (G-pzq-1, v0.6700).  ztR36 is D[F, x] - f for the ArcTan
 * form of the antiderivative of f = D[x + Log[-E^x + (1 + E^(3 x))^(1/3)], x]
 * (paper example E3-6): at x = 63.7477 its terms are ratios of two sums of
 * size 2^560, and it reads 1.6, 2.98, 2.975 at 200/500/1000 bits, 0 from
 * 2000.  A FALSE now needs the top two rungs to agree; this one climbs. */
static void test_unresolved_rungs_climb(void) {
    assert_pzq("ztR36 = "
               "1 - (1 + 2*E^(3*x) - 2*E^x*(1 + E^(3*x))^(2/3))/(1 + E^(3*x) - E^x*(1 + E^(3*x))^(2/3)) - (1"
               "08*E^(3*x) + 108*E^(6*x) - (36*E^(5*x))/(1 + E^(3*x))^(2/3) - (36*E^(8*x))/(1 + E^(3*x))^(2/"
               "3) - 72*E^(2*x)*(1 + E^(3*x))^(1/3) - 36*E^(5*x)*(1 + E^(3*x))^(1/3) - 108*E^(3*x)*(1 + E^(3"
               "*x)) + 72*E^(2*x)*(1 + E^(3*x))^(4/3))/(6*(12 + 36*E^(3*x) + 36*E^(6*x) - 36*E^(2*x)*(1 + E^"
               "(3*x))^(1/3) - 36*E^(5*x)*(1 + E^(3*x))^(1/3) - 36*E^(3*x)*(1 + E^(3*x)) + 36*E^(2*x)*(1 + E"
               "^(3*x))^(4/3))) + (108*E^(3*x) + 108*E^(6*x) - (36*E^(8*x))/(1 + E^(3*x))^(2/3) - (72*E^(4*x"
               "))/(1 + E^(3*x))^(1/3) - 36*E^(5*x)*(1 + E^(3*x))^(1/3) - 36*E^x*(1 + E^(3*x))^(2/3) - 108*E"
               "^(3*x)*(1 + E^(3*x)) + 72*E^(2*x)*(1 + E^(3*x))^(4/3))/(3*(12 + 36*E^(3*x) + 36*E^(6*x) - 36"
               "*E^(5*x)*(1 + E^(3*x))^(1/3) - 36*E^x*(1 + E^(3*x))^(2/3) - 36*E^(3*x)*(1 + E^(3*x)) + 36*E^"
               "(2*x)*(1 + E^(3*x))^(4/3))) + ((Sqrt[3]*(18*E^(3*x) - (3*E^(5*x))/(1 + E^(3*x))^(2/3) - (6*E"
               "^(4*x))/(1 + E^(3*x))^(1/3) - 6*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(3"
               " + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))^2 - (3*Sqrt[3]*E^("
               "2*x)*(1 + E^(3*x))^(1/3)*(18*E^(3*x) - (3*E^(5*x))/(1 + E^(3*x))^(2/3) - (6*E^(4*x))/(1 + E^"
               "(3*x))^(1/3) - 6*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(3 + 6*E^(3*x) - "
               "3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))^2 + (3*Sqrt[3]*E^x*(1 + E^(3*x))^"
               "(2/3)*(18*E^(3*x) - (3*E^(5*x))/(1 + E^(3*x))^(2/3) - (6*E^(4*x))/(1 + E^(3*x))^(1/3) - 6*E^"
               "(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3"
               "*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))^2 + (3*Sqrt[3]*E^(5*x))/((1 + E^(3*x))^(2/3)*(3 + 6*"
               "E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))) - (6*Sqrt[3]*E^(4*x))/"
               "((1 + E^(3*x))^(1/3)*(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2"
               "/3))) + (6*Sqrt[3]*E^(2*x)*(1 + E^(3*x))^(1/3))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/"
               "3) - 3*E^x*(1 + E^(3*x))^(2/3)) - (3*Sqrt[3]*E^x*(1 + E^(3*x))^(2/3))/(3 + 6*E^(3*x) - 3*E^("
               "2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(2*Sqrt[3]*(1 + (-(Sqrt[3]/(3 + 6*E^("
               "3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))) + (3*Sqrt[3]*E^(2*x)*(1 +"
               " E^(3*x))^(1/3))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))"
               " - (3*Sqrt[3]*E^x*(1 + E^(3*x))^(2/3))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^"
               "x*(1 + E^(3*x))^(2/3)))^2)) + (-((Sqrt[3]*(18*E^(3*x) - (3*E^(5*x))/(1 + E^(3*x))^(2/3) - (6"
               "*E^(4*x))/(1 + E^(3*x))^(1/3) - 6*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/"
               "(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))^2) + (3*Sqrt[3]*"
               "E^(2*x)*(1 + E^(3*x))^(1/3)*(18*E^(3*x) - (3*E^(5*x))/(1 + E^(3*x))^(2/3) - (6*E^(4*x))/(1 +"
               " E^(3*x))^(1/3) - 6*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(3 + 6*E^(3*x)"
               " - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))^2 - (3*Sqrt[3]*E^x*(1 + E^(3*x"
               "))^(2/3)*(18*E^(3*x) - (3*E^(5*x))/(1 + E^(3*x))^(2/3) - (6*E^(4*x))/(1 + E^(3*x))^(1/3) - 6"
               "*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E"
               "^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))^2 - (3*Sqrt[3]*E^(5*x))/((1 + E^(3*x))^(2/3)*(3 +"
               " 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))) + (6*Sqrt[3]*E^(4*x"
               "))/((1 + E^(3*x))^(1/3)*(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))"
               "^(2/3))) - (6*Sqrt[3]*E^(2*x)*(1 + E^(3*x))^(1/3))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^"
               "(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)) + (3*Sqrt[3]*E^x*(1 + E^(3*x))^(2/3))/(3 + 6*E^(3*x) - 3*"
               "E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)))/(2*Sqrt[3]*(1 + (Sqrt[3]/(3 + 6*E^"
               "(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3)) - (3*Sqrt[3]*E^(2*x)*(1 +"
               " E^(3*x))^(1/3))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^x*(1 + E^(3*x))^(2/3))"
               " + (3*Sqrt[3]*E^x*(1 + E^(3*x))^(2/3))/(3 + 6*E^(3*x) - 3*E^(2*x)*(1 + E^(3*x))^(1/3) - 3*E^"
               "x*(1 + E^(3*x))^(2/3)))^2))"
               "; Null", "Null");
    assert_pzq("PossibleZeroQ[ztR36]", "True");
    assert_pzq("PossibleZeroQ[ztR36 /. x -> 637477/10000]", "True");
    assert_pzq("PossibleZeroQ[ztR36 + 1/10^6]", "False");
    assert_pzq("PossibleZeroQ[ztR36 + 1/(1 + x^2)]", "False");
    assert_pzq("PossibleZeroQ[ztR36 /. x -> 637477/10000 + 1/10^30]", "True");
    /* genuine values still agree rung to rung and read FALSE at once */
    assert_pzq("PossibleZeroQ[E^(16 x) + 1 - E^(16 x)]", "False");
    assert_pzq("PossibleZeroQ[(1 + E^(80 x))^2 - 1 - 2 E^(80 x) - E^(160 x) + 10^-6]", "False");
    assert_pzq("PossibleZeroQ[Exp[2000] + x - Exp[2000]]", "False");
}

/* A radicand real by value but computed through complex arithmetic, whose
 * imaginary part cancels to a SIGNED ZERO: its sign picks the side of the cut,
 * so the point is re-drawn (v0.6700).  ztR6d is D[F, x] - f for Bronstein's
 * answer to f = Sqrt[Tan[x]] + Sqrt[Cot[x]] (paper example E6d-4), which holds
 * Sqrt[(-I - I E^(-2 I x))/(-1 + E^(-2 I x))] (= Sqrt[Cot[x]]); at the machine
 * point x = -3.26342 (Cot < 0) the 200-bit radicand reads -8.17 + 0.*^-60 I.
 * The cut test also reads the EXACT point now, not the machine real. */
static void test_signed_zero_cut_redraw(void) {
    assert_pzq("ztR6d = "
               "-Sqrt[Cot[x]] + (I/2)*(((-1/3 - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4] + (2*Root[2 + 4*#1 + 2*#"
               "1^2 + #1^4 &, 4]^2)/3 - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3/3)*((-6*I)*E^((-2*I)*x) - (10*"
               "I)*E^((-2*I)*x)*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))] + (5*(-1 + E^((-2*I)*x))*((("
               "2*I)*E^((-2*I)*x)*(-I - I*E^((-2*I)*x)))/(-1 + E^((-2*I)*x))^2 - (2*E^((-2*I)*x))/(-1 + E^(("
               "-2*I)*x))))/(2*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]) - (6*I)*E^((-2*I)*x)*Sqrt[(-"
               "I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4] + (3*(-1 + E^(("
               "-2*I)*x))*(((2*I)*E^((-2*I)*x)*(-I - I*E^((-2*I)*x)))/(-1 + E^((-2*I)*x))^2 - (2*E^((-2*I)*x"
               "))/(-1 + E^((-2*I)*x)))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4])/(2*Sqrt[(-I - I*E^((-2*I)*x))/("
               "-1 + E^((-2*I)*x))]) + (2*I)*E^((-2*I)*x)*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*Ro"
               "ot[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 - ((-1 + E^((-2*I)*x))*(((2*I)*E^((-2*I)*x)*(-I - I*E^(("
               "-2*I)*x)))/(-1 + E^((-2*I)*x))^2 - (2*E^((-2*I)*x))/(-1 + E^((-2*I)*x)))*Root[2 + 4*#1 + 2*#"
               "1^2 + #1^4 &, 4]^2)/(2*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]) - (4*I)*E^((-2*I)*x)"
               "*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3 + ((-"
               "1 + E^((-2*I)*x))*(((2*I)*E^((-2*I)*x)*(-I - I*E^((-2*I)*x)))/(-1 + E^((-2*I)*x))^2 - (2*E^("
               "(-2*I)*x))/(-1 + E^((-2*I)*x)))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3)/Sqrt[(-I - I*E^((-2*I"
               ")*x))/(-1 + E^((-2*I)*x))]))/(3*E^((-2*I)*x) + 5*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*"
               "x))]*(-1 + E^((-2*I)*x)) + 3*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*(-1 + E^((-2*I)"
               "*x))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4] - Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*("
               "-1 + E^((-2*I)*x))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 + 2*Sqrt[(-I - I*E^((-2*I)*x))/(-1 "
               "+ E^((-2*I)*x))]*(-1 + E^((-2*I)*x))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3) + ((5/3 + Root[2"
               " + 4*#1 + 2*#1^2 + #1^4 &, 4] - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2/3 + (2*Root[2 + 4*#1 +"
               " 2*#1^2 + #1^4 &, 4]^3)/3)*((-6*I)*E^((-2*I)*x) + (2*I)*E^((-2*I)*x)*Sqrt[(-I + I*E^((-2*I)*"
               "x))/(1 + E^((-2*I)*x))] - ((1 + E^((-2*I)*x))*(((2*I)*E^((-2*I)*x)*(-I + I*E^((-2*I)*x)))/(1"
               " + E^((-2*I)*x))^2 + (2*E^((-2*I)*x))/(1 + E^((-2*I)*x))))/(2*Sqrt[(-I + I*E^((-2*I)*x))/(1 "
               "+ E^((-2*I)*x))]) + (6*I)*E^((-2*I)*x)*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]*Root[2"
               " + 4*#1 + 2*#1^2 + #1^4 &, 4] - (3*(1 + E^((-2*I)*x))*(((2*I)*E^((-2*I)*x)*(-I + I*E^((-2*I)"
               "*x)))/(1 + E^((-2*I)*x))^2 + (2*E^((-2*I)*x))/(1 + E^((-2*I)*x)))*Root[2 + 4*#1 + 2*#1^2 + #"
               "1^4 &, 4])/(2*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]) - (4*I)*E^((-2*I)*x)*Sqrt[(-I "
               "+ I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 + ((1 + E^((-2*I"
               ")*x))*(((2*I)*E^((-2*I)*x)*(-I + I*E^((-2*I)*x)))/(1 + E^((-2*I)*x))^2 + (2*E^((-2*I)*x))/(1"
               " + E^((-2*I)*x)))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2)/Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^("
               "(-2*I)*x))] + (2*I)*E^((-2*I)*x)*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]*Root[2 + 4*#"
               "1 + 2*#1^2 + #1^4 &, 4]^3 - ((1 + E^((-2*I)*x))*(((2*I)*E^((-2*I)*x)*(-I + I*E^((-2*I)*x)))/"
               "(1 + E^((-2*I)*x))^2 + (2*E^((-2*I)*x))/(1 + E^((-2*I)*x)))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &,"
               " 4]^3)/(2*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))])))/(3*E^((-2*I)*x) - Sqrt[(-I + I*E"
               "^((-2*I)*x))/(1 + E^((-2*I)*x))]*(1 + E^((-2*I)*x)) - 3*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^(("
               "-2*I)*x))]*(1 + E^((-2*I)*x))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4] + 2*Sqrt[(-I + I*E^((-2*I)"
               "*x))/(1 + E^((-2*I)*x))]*(1 + E^((-2*I)*x))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 - Sqrt[(-I"
               " + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]*(1 + E^((-2*I)*x))*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4"
               "]^3) + (6*E^((-2*I)*x)*(-1/3 - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4] + (2*Root[2 + 4*#1 + 2*#1"
               "^2 + #1^4 &, 4]^2)/3 - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3/3)*((E^((2*I)*x)*((-6*I)*E^((-2"
               "*I)*x)*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))] + (3*(1 + E^((-2*I)*x))*(((2*I)*E^((-2"
               "*I)*x)*(-I + I*E^((-2*I)*x)))/(1 + E^((-2*I)*x))^2 + (2*E^((-2*I)*x))/(1 + E^((-2*I)*x))))/("
               "2*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))])))/6 + (I/3)*E^((2*I)*x)*(1 + 3*Sqrt[(-I + "
               "I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]*(1 + E^((-2*I)*x)) + 3*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, "
               "4] - 2*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 + Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3)))/(1 +"
               " 3*Sqrt[(-I + I*E^((-2*I)*x))/(1 + E^((-2*I)*x))]*(1 + E^((-2*I)*x)) + 3*Root[2 + 4*#1 + 2*#"
               "1^2 + #1^4 &, 4] - 2*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 + Root[2 + 4*#1 + 2*#1^2 + #1^4 &"
               ", 4]^3) + (6*E^((-2*I)*x)*(5/3 + Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4] - Root[2 + 4*#1 + 2*#1^"
               "2 + #1^4 &, 4]^2/3 + (2*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^3)/3)*((E^((2*I)*x)*((-6*I)*E^(("
               "-2*I)*x)*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))] + (3*(-1 + E^((-2*I)*x))*(((2*I)*E^"
               "((-2*I)*x)*(-I - I*E^((-2*I)*x)))/(-1 + E^((-2*I)*x))^2 - (2*E^((-2*I)*x))/(-1 + E^((-2*I)*x"
               "))))/(2*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))])))/6 + (I/3)*E^((2*I)*x)*(5 + 3*Sqrt"
               "[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*(-1 + E^((-2*I)*x)) + 3*Root[2 + 4*#1 + 2*#1^2 +"
               " #1^4 &, 4] - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 + 2*Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^"
               "3)))/(5 + 3*Sqrt[(-I - I*E^((-2*I)*x))/(-1 + E^((-2*I)*x))]*(-1 + E^((-2*I)*x)) + 3*Root[2 +"
               " 4*#1 + 2*#1^2 + #1^4 &, 4] - Root[2 + 4*#1 + 2*#1^2 + #1^4 &, 4]^2 + 2*Root[2 + 4*#1 + 2*#1"
               "^2 + #1^4 &, 4]^3)) - Sqrt[Tan[x]]"
               "; Null", "Null");
    assert_pzq("PossibleZeroQ[ztR6d]", "True");
    assert_pzq("PossibleZeroQ[ztR6d + 1/10^6]", "False");
    /* the same radical against its value: equal, and twice it is not zero */
    assert_pzq("PossibleZeroQ[Sqrt[(-I - I E^(-2 I x))/(-1 + E^(-2 I x))] + Sqrt[Cot[x]]]", "False");
    /* a cut met by a radicand computed as a REAL is a genuine failure */
    assert_pzq("PossibleZeroQ[Sqrt[x^2] - x]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[(1 - x)/(1 + x)] - Sqrt[1 - x]/Sqrt[1 + x]]", "False");
    /* The exact radicand on such a cut is REAL, so its principal value is the
     * expression's: the point is read with b -> Re[b], not re-drawn.  Both
     * radicands below are exp forms (R1 = Cot, R2 = Tan), and Sqrt[R1] Sqrt[R2]
     * - 1 is -2 wherever Tan < 0: read TRUE before (correlated noise, then the
     * re-draw left the interval) */
    assert_pzq("ztC = (-I - I E^(-2 I x))/(-1 + E^(-2 I x)); "
               "ztT = (-I + I E^(-2 I x))/(1 + E^(-2 I x)); Null", "Null");
    assert_pzq("PossibleZeroQ[Sqrt[ztC] Sqrt[ztT] - 1]", "False");
    assert_pzq("PossibleZeroQ[(Sqrt[ztC] Sqrt[ztT] - 1) UnitStep[-Tan[x]]]", "False");
    assert_pzq("PossibleZeroQ[ztR6d + Sqrt[ztC] Sqrt[ztT] - 1]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[ztC] - Sqrt[Cot[x]]]", "True");
    assert_pzq("PossibleZeroQ[Sqrt[ztC ztT] - 1]", "True");
    assert_pzq("PossibleZeroQ[Log[ztC] - Log[Cot[x]]]", "True");
    assert_pzq("PossibleZeroQ[Sqrt[ztC] - I Sqrt[-Cot[x]]]", "False");
    /* every cut function is snapped, not only the radical: at x < -1 the
     * 200-bit Sqrt[x] reads eps + 1.94 I, and ArcTan[s] and Log[1 + I s] cross
     * their cuts together; snapping the Log alone read this residual as Pi */
    assert_pzq("PossibleZeroQ[D[Integrate[ArcTan[Sqrt[x]], x, Method -> \"Bronstein\"], x] - ArcTan[Sqrt[x]]]", "True");
    assert_pzq("PossibleZeroQ[D[Integrate[ArcTan[Sqrt[x]], x, Method -> \"Bronstein\"], x] - ArcTan[Sqrt[x]] + 1/10^6]", "False");
}

/* A radicand whose genuine imaginary part is far below any fixed noise gap is
 * NOT snapped onto its cut.  -3 + E^(30 x) at Re x << 0 is -3 plus a complex
 * number of size e^(30 Re x): its imaginary part is exact at every precision,
 * so it reads the same at 400 and 800 bits.  Snapping it to Re[b] moved
 * Sqrt[b] onto I Sqrt[3] exactly, where E^(30 x)/(Sqrt[b] - I Sqrt[3]) has a
 * removable singularity, and the identity read as non-zero.  The stress case
 * (bronstein_fricas_stress, perturb seed 4, a correct Bronstein antiderivative
 * of x (-2 + E^x^2)^(1/3) + ...) was rejected that way at x = -0.33 + 17.8 I. */
static void test_genuine_tiny_imaginary_not_snapped(void) {
    assert_pzq("ztY = Sqrt[-3 + E^(30 x)]; ztc = I Sqrt[3]; Null", "Null");
    assert_pzq("PossibleZeroQ[E^(30 x)/(ztY - ztc) - (ztY + ztc)]", "True");
    assert_pzq("PossibleZeroQ[E^(30 x)/(ztY - ztc) - (ztY + ztc) + 1/10^6]", "False");
    assert_pzq("ztY3 = (-2 + E^(40 x^2))^(1/3); ztc3 = 2^(1/3) (-1)^(1/3); Null", "Null");
    assert_pzq("PossibleZeroQ[x E^(40 x^2)/(ztY3 - ztc3) - x (ztY3^2 + ztc3 ztY3 + ztc3^2)]", "True");
    assert_pzq("ztf = (-2 + E^x^2)^(1/3)*x - (2*E^x^2*(-2 + E^x^2)^(1/3)*x)/(1 + 2*E^x^2 + E^(2*x^2)) + "
               "(2*E^x^2*x)/(3*(-2 + E^x^2)^(2/3) + 3*E^x^2*(-2 + E^x^2)^(2/3)); "
               "ztr = Root[108 + #1^6 &, 6]; "
               "ztF = (5*(-2 + E^x^2)^(1/3) + 3*E^x^2*(-2 + E^x^2)^(1/3))/(2 + 2*E^x^2) + "
               "(Log[72 + 6*(-2 + E^x^2)^(1/3)*ztr^2 + (-2 + E^x^2)^(1/3)*ztr^5]*ztr)/2 + "
               "(Log[6 - (-2 + E^x^2)^(1/3)*ztr^2]*(6*ztr - ztr^4))/24 + (Log[E^x^2]*(-18*ztr + ztr^4))/72; Null",
               "Null");
    assert_pzq("PossibleZeroQ[D[ztF, x] - ztf]", "True");
    assert_pzq("PossibleZeroQ[D[ztF, x] - ztf + 1/10^6]", "False");
}

static void test_huge_cancel_machine_point_exact_climb(void) {
    assert_pzq("ztF[x_] := -(2 Tanh[x/2])/(-1 + Tanh[x/2]^2) - "
               "(16 Tanh[x/2])/(3 - 6 Tanh[x/2]^2 + 3 Tanh[x/2]^4) - "
               "(16 Tanh[x/2])/(-3 + 9 Tanh[x/2]^2 - 9 Tanh[x/2]^4 + 3 Tanh[x/2]^6); Null",
               "Null");
    assert_pzq("Union[Table[PossibleZeroQ[D[ztF[x + k], x] - "
               "Cosh[x + k] Cosh[2 x + 2 k]], {k, 1, 20}]]", "{True}");
    /* The same terms plus a genuine constant stay non-zero.  (A constant
     * below ~10^-2 is still missed -- a pre-existing sampler gap, every draw
     * lands at |x| where the scale is ~10^40.) */
    assert_pzq("PossibleZeroQ[D[ztF[x + 1], x] - Cosh[x + 1] Cosh[2 x + 2] + 1]",
               "False");
}

/* ============================================================== */
/*  Main driver                                                   */
/* ============================================================== */

/* Group 21 -- non-holomorphic heads are sampled off the real line.
 * Conjugate[x] - x and Re[x] - x vanish at every REAL x, so a real-only draw
 * misread them as identities; the identity theorem only licenses real samples
 * for holomorphic expressions.  A symbol under Conjugate/Re/Im/Abs/Arg/Sign is
 * now drawn at complex points unless an assumption fact constrains it. */
/* Deep cancellation BELOW the top-level operand scale.  The residual of
 * D[F] - f for a correct Trager antiderivative of 1/(x^4+1)^(1/4) cancels inside
 * its Log argument at negative x (terms of order x^4 summing to ~1): the
 * machine residual landed above the obvious-non-zero gate, and a denominator
 * cancelling to exactly 0.0 read as a pole -- both "decisive" FALSEs for an
 * exact zero.  A machine non-zero now has to survive the precision ladder
 * (two agreeing MPFR rungs), and a machine infinity is re-evaluated higher. */
/* v0.6161: three false negatives found by the PossibleZeroQ-only DSolve corpus
 * verifier, each with its genuine non-zero twin. */
static void test_ladder_on_exact_point_top_rungs(void) {
    /* 1/2 - Tanh[x^2]/2 ~ 1e-178 at x^2 ~ 205: the 200/500-bit rungs agreed on
     * the uncancelled value (and a machine-real point pinned them to machine) */
    assert_pzq("PossibleZeroQ[Sech[x^2]^2 - 4 (1/2 - Tanh[x^2]/2) (1/2 + Tanh[x^2]/2)]", "True");
    /* u ~ -355: e^-710 outruns the 1000-bit rung -> the point is re-drawn */
    assert_pzq("PossibleZeroQ[((1 - x) Sech[(x - x^2/2 - c)/2]^2)/4 - (-1 + x) (-1/2 + "
               "Tanh[(x - x^2/2 - c)/2]/2) (1/2 + Tanh[(x - x^2/2 - c)/2]/2)]", "True");
    assert_pzq("PossibleZeroQ[Sech[x^2]^3 - 4 (1/2 - Tanh[x^2]/2) (1/2 + Tanh[x^2]/2)]", "False");
    assert_pzq("PossibleZeroQ[Sech[x^2]^2 - 4 (1/2 - Tanh[x^2]/2) (1/2 + Tanh[x^2]/2) + E^(-x^2)]", "False");
    assert_pzq("PossibleZeroQ[Gamma[x], Assumptions -> Element[x, Integers] && x <= 0]", "False");
}

static void test_distributions(void) {
    assert_pzq("PossibleZeroQ[Cos[t] DiracDelta[t - Pi] + DiracDelta[t - Pi]]", "True");
    assert_pzq("PossibleZeroQ[t Derivative[1][DiracDelta][t] + DiracDelta[t]]", "True");
    assert_pzq("PossibleZeroQ[DiracDelta[2 t - 2] - DiracDelta[t - 1]/2]", "True");
    assert_pzq("PossibleZeroQ[HeavisideTheta[t - 1] - HeavisideTheta[t - 1]^2]", "True");
    assert_pzq("PossibleZeroQ[HeavisideTheta[1 - t] + HeavisideTheta[t - 1] - 1]", "True");
    assert_pzq("PossibleZeroQ[DiracDelta[t - Pi]]", "False");
    assert_pzq("PossibleZeroQ[t Derivative[1][DiracDelta][t]]", "False");
    assert_pzq("PossibleZeroQ[Sin[t] DiracDelta[t - Pi/2]]", "False");
    assert_pzq("PossibleZeroQ[HeavisideTheta[t - 1] - HeavisideTheta[t - 2]]", "False");
}

static void test_trigexp_opaque_false_untrusted(void) {
    /* E^(t/2) and E^((-1/2 - I) t) are dependent on each other and the kernel */
    assert_pzq("PossibleZeroQ[E^(t/2) (E^((-1/2 - I) t) + E^((-1/2 + I) t)) - 2 Cos[t]]", "True");
    assert_pzq("PossibleZeroQ[E^(t/2) (E^((-1/2 - I) t) + E^((-1/2 + I) t)) - Cos[t]]", "False");
}

static void test_deep_cancellation_zero_is_true(void) {
    assert_pzq("PossibleZeroQ[D[1/4 ArcTan[(-2 x^3 (1 + x^4)^(1/4) + 2 x (1 + x^4)^(3/4))/"
               "(1 + 2 x^4 - 2 x^2 Sqrt[1 + x^4])] + 1/4 Log[1 + 2 x^4 + 2 x^3 (1 + x^4)^(1/4) + "
               "2 x^2 Sqrt[1 + x^4] + 2 x (1 + x^4)^(3/4)], x] - 1/(x^4 + 1)^(1/4)]", "True");
    /* genuine non-zeros of the same shape stay False */
    assert_pzq("PossibleZeroQ[D[1/4 ArcTan[(-2 x^3 (1 + x^4)^(1/4) + 2 x (1 + x^4)^(3/4))/"
               "(1 + 2 x^4 - 2 x^2 Sqrt[1 + x^4])] + 1/4 Log[1 + 2 x^4 + 2 x^3 (1 + x^4)^(1/4) + "
               "2 x^2 Sqrt[1 + x^4] + 2 x (1 + x^4)^(3/4)], x] - 1/(x^4 + 1)^(1/4) + 1/10^8]", "False");
    assert_pzq("PossibleZeroQ[Gamma[-x^2 - 1 + x^2]]", "False");     /* a genuine pole */
    /* a principal-branch identity that FAILS on the real cut x < -1 stays False:
     * on the cut the principal values are part of "zero for all complex x" */
    assert_pzq("PossibleZeroQ[Sqrt[(1 - x)/(1 + x)] (1 + x) - Sqrt[1 - x^2]]", "False");
}

/* A cut function inside another cut function's base, at a REAL point:
 * Sqrt[x - 1] Sqrt[x + 1] at x < -1 is real (-Sqrt[x^2 - 1]) but computed as
 * a product of two imaginary MPFR square roots whose real parts are noise of
 * either sign, so Log[x + Sqrt[x - 1] Sqrt[x + 1]] sat on its cut on +I Pi at
 * one rung and -I Pi at the next.  The sign-split antiderivative of
 * ArcCosh[x]/Sqrt[x^2 - 1] (Bronstein ED-1) read False for 1 sample stream in
 * 30 (the multipliers below each select one such stream).  The cut base is
 * now read on the exact point, as at a complex point. */
static void test_nested_cut_at_real_point(void) {
    const char* r = "With[{F = -1/4 (1 - Sqrt[-1 + x] Sqrt[1 + x]/Sqrt[-1 + x^2]) Log[x - Sqrt[-1 + x^2]]^2"
                    " + (1 + Sqrt[-1 + x] Sqrt[1 + x]/Sqrt[-1 + x^2]) Log[x + Sqrt[-1 + x^2]]^2/4},"
                    " D[F, x] - Log[x + Sqrt[-1 + x] Sqrt[1 + x]]/Sqrt[-1 + x^2]]";
    const int ks[] = { 1, 21, 30, 45, 79, 174, 175, 222, 255, 300, 308 };
    char buf[1024];
    for (size_t i = 0; i < sizeof ks / sizeof ks[0]; i++) {
        snprintf(buf, sizeof buf, "PossibleZeroQ[%d %s]", ks[i], r);
        assert_pzq(buf, "True");
    }
    /* genuine differences on the same nested cuts stay False */
    assert_pzq("PossibleZeroQ[Log[x + Sqrt[x - 1] Sqrt[x + 1]] - Log[x + Sqrt[x^2 - 1]]]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[x - 1] Sqrt[x + 1] - Sqrt[x^2 - 1]]", "False");
    assert_pzq("PossibleZeroQ[Log[x + Sqrt[x - 1] Sqrt[x + 1]] - ArcCosh[x]]", "True");
}

static void test_nonholomorphic_conjugate_minus_x(void) {
    assert_pzq("PossibleZeroQ[Conjugate[x] - x]", "False");
}
static void test_nonholomorphic_re_minus_x(void) {
    assert_pzq("PossibleZeroQ[Re[x] - x]", "False");
    assert_pzq("PossibleZeroQ[Im[x]]", "False");
    assert_pzq("PossibleZeroQ[Abs[x]^2 - x^2]", "False");
}
static void test_nonholomorphic_genuine_identities(void) {
    assert_pzq("PossibleZeroQ[Abs[x]^2 - x Conjugate[x]]", "True");
    assert_pzq("PossibleZeroQ[Re[x]^2 + Im[x]^2 - Abs[x]^2]", "True");
    assert_pzq("PossibleZeroQ[Re[x] - (x + Conjugate[x])/2]", "True");
    /* holomorphic symbol y keeps real draws alongside complex x */
    assert_pzq("PossibleZeroQ[Sin[y]^2 + Cos[y]^2 - 1 + Conjugate[x] - Conjugate[x]]", "True");
}
static void test_nonholomorphic_assumed_real_stays_real(void) {
    assert_pzq("PossibleZeroQ[Conjugate[x] - x, Assumptions -> Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[Re[x] - x, Assumptions -> x > 0]", "True");
    /* a fact about ANOTHER symbol does not make x real */
    assert_pzq("PossibleZeroQ[Conjugate[x] - x, Assumptions -> y > 0]", "False");
}

/* A sample point whose numeric value is Indeterminate by ROUNDING (Coth[63.9]
 * is exactly 1.0 in doubles, so (-1 + Coth[x])^(3/2) in a denominator is 1/0)
 * or out of the MPFR range (Overflow[]) carries no information and is
 * re-drawn; it used to abort the whole test to UNKNOWN, reported True, and
 * the wrong-signed antiderivatives below passed Integrate's verifier.  The
 * true antiderivatives (Sinh - Csch; Log[Cosh + Sqrt[Sinh^2 - a^2]]) are
 * derived by the substitutions u = Coth[x], u = Cosh[x]. */
static void test_uninformative_points_are_redrawn(void) {
    assert_pzq("PossibleZeroQ[D[(2 - 3 Coth[x]^2 + Coth[x]^4)/((-1 + Coth[x])^(3/2) (1 + Coth[x])^(3/2)), x]"
               " - Cosh[x] Coth[x]^2]", "False");
    /* right on the real line only: (-1 + u)^(1/2) (1 + u)^(1/2) is Csch[x]
     * for |Im x| < Pi/2 and -Csch[x] on Pi/2 < Im x < 3 Pi/2, where Coth[x]
     * has crossed the cut [-1, 1], so the derivative there is -Cosh Coth^2 */
    assert_pzq("PossibleZeroQ[D[(-2 + 3 Coth[x]^2 - Coth[x]^4)/((-1 + Coth[x])^(3/2) (1 + Coth[x])^(3/2)), x]"
               " - Cosh[x] Coth[x]^2, Assumptions -> Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[D[(-2 + 3 Coth[x]^2 - Coth[x]^4)/((-1 + Coth[x])^(3/2) (1 + Coth[x])^(3/2)), x]"
               " - Cosh[x] Coth[x]^2]", "False");
    assert_pzq("PossibleZeroQ[D[Log[-33 + 32 Sinh[x]^2 - (8 (-49 - 33 Sinh[x]^2 + 16 Sinh[x]^4))/"
               "(Sqrt[-7 + 4 Sinh[x]] Sqrt[7 + 4 Sinh[x]] Sqrt[1 + Sinh[x]^2])]/2, x]"
               " - Sinh[x]/Sqrt[-49/16 + Sinh[x]^2]]", "False");
    assert_pzq("PossibleZeroQ[D[Log[Cosh[x] + Sqrt[Sinh[x]^2 - 49/16]], x] - Sinh[x]/Sqrt[-49/16 + Sinh[x]^2]]",
               "True");
}

/* Log[a] has magnitude ~ log|a|, not |a|.  Scored as |a|, Log[43774]
 * (value 2^3.4, "scale" 2^15.4) sat 12 bits under its scale, never shrank up
 * the ladder, and was read as a cancellation zero: PossibleZeroQ[Log[n]] was
 * True for every integer n >= 43774, and Solve[x Log[10^6] == 1, x] was {}.
 * True zeros built from such logarithms must stay zero. */
static void test_log_of_large_integer_nonzero(void) {
    assert_pzq("PossibleZeroQ[Log[43774]]", "False");
    assert_pzq("PossibleZeroQ[Log[10^6]]", "False");
    assert_pzq("PossibleZeroQ[Log[2^201]]", "False");
    assert_pzq("PossibleZeroQ[Log[2^15 3]]", "False");
    assert_pzq("PossibleZeroQ[2 Log[43774]]", "False");
    assert_pzq("PossibleZeroQ[Log[10^6] - 6 Log[10]]", "True");
    assert_pzq("PossibleZeroQ[Log[2^201] - 201 Log[2]]", "True");
    assert_pzq("PossibleZeroQ[Log[43774] - Log[2] - Log[43] - Log[509]]", "True");
}

/* A cancellation deeper than the top ladder rung at a sample point (benchmark
 * 257 cM-1-176): at x ~ -49.6 the Log argument of this correct antiderivative of
 * 2/(1 + E^(12 x))^(1/4) cancels to E^(24 x) ~ 2^-1720 against operands of 2^2,
 * every rung up to 1000 bits read D[F, x] - f as -f, and their agreement was
 * taken for a genuine non-zero.  A FALSE must now survive a doubling of the
 * precision (zt_range_guard). */
static void test_deep_cancellation_point_is_not_evidence(void) {
    assert_pzq("With[{f = 2/(1 + E^(12*x))^(1/4), F = ArcTan[-2/(2*(1 + E^(12*x))^(1/4) - 2*(1 + E^(12*x))^(3/4)) - E^(12*x)/(2*(1 + E^(12*x))^(1/4) - 2*(1 + E^(12*x))^(3/4)) + (2*Sqrt[1 + E^(12*x)])/(2*(1 + E^(12*x))^(1/4) - 2*(1 + E^(12*x))^(3/4))]/6 + Log[E^(12*x)]/3 - Log[2 + E^(12*x) + 2*(1 + E^(12*x))^(1/4) + 2*Sqrt[1 + E^(12*x)] + 2*(1 + E^(12*x))^(3/4)]/6 - Log[4 + 4*E^(12*x) + E^(24*x) - 4*Sqrt[1 + E^(12*x)] - 4*E^(12*x)*Sqrt[1 + E^(12*x)] - 4*(1 + E^(12*x)) + 4*(1 + E^(12*x))^(3/2)]/12}, PossibleZeroQ[D[F, x] - f]]", "True");
    /* still decides a genuine non-zero of the same shape */
    assert_pzq("With[{f = 2/(1 + E^(12*x))^(1/4), F = ArcTan[-2/(2*(1 + E^(12*x))^(1/4) - 2*(1 + E^(12*x))^(3/4)) - E^(12*x)/(2*(1 + E^(12*x))^(1/4) - 2*(1 + E^(12*x))^(3/4)) + (2*Sqrt[1 + E^(12*x)])/(2*(1 + E^(12*x))^(1/4) - 2*(1 + E^(12*x))^(3/4))]/6 + Log[E^(12*x)]/3 - Log[2 + E^(12*x) + 2*(1 + E^(12*x))^(1/4) + 2*Sqrt[1 + E^(12*x)] + 2*(1 + E^(12*x))^(3/4)]/6 - Log[4 + 4*E^(12*x) + E^(24*x) - 4*Sqrt[1 + E^(12*x)] - 4*E^(12*x)*Sqrt[1 + E^(12*x)] - 4*(1 + E^(12*x)) + 4*(1 + E^(12*x))^(3/2)]/12}, PossibleZeroQ[D[F, x] - f + E^(-x^2)/1000]]", "False");
    /* the hyperbolic dress of the same exponentials: 1 - Tanh[u]^2 at |u| ~ 57 */
    assert_pzq("PossibleZeroQ[D[Log[Cosh[3 x]] + Tanh[x]/7, x] - 3 Tanh[3 x] - Sech[x]^2/7]", "True");
    assert_pzq("PossibleZeroQ[D[Log[Cosh[3 x]], x] - 3 Tanh[3 x] + Sech[x]^2/7]", "False");
}

/* A symbol-free constant over several radicals and I (a Cardano-root
 * difference): Stage 1's Together o Cancel can only return UNKNOWN off the
 * pure-rational class, yet it ran anyway and took ~14 s combining over
 * Q(2^(1/3), 3^(1/6), 55^(1/3), I) before the millisecond numeric ladder
 * decided it.  It is now skipped there.  Timed: the budget is ~10x the fixed
 * cost and well under the old one.  The z + 10^-40 and z + 1 companions keep
 * the ladder honest on the same shape; the rest pin that the pure-rational
 * Stage 1 verdicts (TRUE and FALSE) and the cheap Expand attempt on constant
 * radicals are untouched. */
#define ZT_CARDANO_DIFF "-(3 (3/110)^(1/3))/(2 (31/9 + I Sqrt[3])) + ((16 2^(1/3) (55/3)^(2/3))/(3 (31/9 - I Sqrt[3])^3) - (62 (2/55)^(1/3))/(3^(2/3) (31/9 - I Sqrt[3])^2) - ((2*I) 2^(2/3) 55^(1/3))/(3^(5/6) (31/9 - I Sqrt[3])^2) + ((31/2*I) 3^(1/6))/(2^(1/3) 55^(2/3) (31/9 - I Sqrt[3])))/(6 2^(2/3) (1 - (8 2^(1/3) (55/3)^(2/3))/(3 (31/9 - I Sqrt[3])^2) + ((2*I) 2^(2/3) 55^(1/3))/(3^(5/6) (31/9 - I Sqrt[3])))) - (((4*I) 110^(1/3))/(3^(5/6) (31/9 - I Sqrt[3])^2) - ((31*I) 3^(1/6))/(110^(2/3) (31/9 - I Sqrt[3])))/(3 2^(2/3) (2^(2/3) - ((4*I) 110^(1/3))/(3^(5/6) (31/9 - I Sqrt[3])))) + (((4*I) 2^(2/3) 55^(1/3))/(3^(5/6) (31/9 - I Sqrt[3])^2) - ((31*I) 3^(1/6))/(2^(1/3) 55^(2/3) (31/9 - I Sqrt[3])))/(3 2^(2/3) (1 + 1/3 (-1 - ((4*I) 2^(2/3) 55^(1/3))/(3^(5/6) (31/9 - I Sqrt[3])))^2))"
static void test_radical_constant_skips_together(void) {
    assert_pzq_timed("PossibleZeroQ[" ZT_CARDANO_DIFF "]", "True", 1.0);
    assert_pzq_timed("PossibleZeroQ[" ZT_CARDANO_DIFF " + 10^-40]", "False", 1.0);
    assert_pzq_timed("PossibleZeroQ[" ZT_CARDANO_DIFF " + 1]", "False", 1.0);
    /* constant radical identities: Expand alone, and one needing a reciprocal */
    assert_pzq("PossibleZeroQ[(1 + Sqrt[2])^2 - 3 - 2 Sqrt[2]]", "True");
    assert_pzq("PossibleZeroQ[1/(1 + Sqrt[2]) - Sqrt[2] + 1]", "True");
    assert_pzq("PossibleZeroQ[1/(1 + Sqrt[2]) - Sqrt[2]]", "False");
    assert_pzq("PossibleZeroQ[1/(2^(1/3) + I) - (2^(2/3) - I 2^(1/3) - 1)/(2 - I)]", "True");
    /* pure rational functions still decided by Together o Cancel */
    assert_pzq("PossibleZeroQ[1/x + 1/y - (x + y)/(x y)]", "True");
    assert_pzq("PossibleZeroQ[1/x + 1/y - (x + y)/(x y) + 1/(x - 1)]", "False");
    assert_pzq("PossibleZeroQ[1/3 + 1/7 - 10/21]", "True");
}

#ifdef USE_FLINT
/* The sampler numericalizes constant subexpressions exactly as N does, so a
 * radical whose exact radicand lies on the cut with a rounding residue of
 * either sign (nbcA is exactly -1/8; machine -0.125 - 6.9*10^-18 I) is read
 * on the principal side, deterministically. nbcP is the antiderivative
 * Integrate[rho, u, Method -> "BronsteinRational"] gave at v0.6764, with its
 * radicals named; with the principal values it is correct (its difference
 * over [1/5, 7/10] matches NIntegrate to 20 digits), and with the other
 * branch of the straddling radical it is not. Before the fix the machine
 * value of its residual at u = 3/10 was 0.0222 - 0.168 I. */
static void test_branch_cut_straddle_constants(void) {
    assert_pzq("nbcC = ((-35/2048 + ((9*I)/1024)*Sqrt[3])/2)^(1/3); "
               "nbcA = -1/48 - 13/(768*nbcC) - nbcC/3; "
               "nbcC2 = ((-35/131072 + ((9*I)/65536)*Sqrt[3])/2)^(1/3); "
               "nbcA2 = -1/192 - 13/(12288*nbcC2) - nbcC2/3; "
               "nbcS1 = Sqrt[nbcA]; nbcT1 = Sqrt[-1/24 + 13/(768 nbcC) + nbcC/3 + 1/(16 nbcS1)]; "
               "nbcS2 = Sqrt[nbcA2]; nbcT2 = Sqrt[-1/96 + 13/(12288 nbcC2) + nbcC2/3 - 1/(128 nbcS2)]; "
               "nbcW = Sqrt[-68 I - 48 I Sqrt[2]]; nbcD = 6 + 4 Sqrt[2]; "
               "nbcRho = ((4 + 2*Sqrt[2])*u^2)/((3 + 2*Sqrt[2])*(I + 5*u^2 + (5*I)*u^4 + u^6)); "
               "nbcP[s1_] := (1/8 + (-s1 - nbcT1)/2) Log[(-1 - I)/Sqrt[2] + u] "
               "  + (-1/8 + (nbcS1 + nbcT1)/2) Log[(1 + I)/Sqrt[2] + u] "
               "  + (1/16 + (nbcS2 - nbcT2)/2) (Log[(-6 + 6 I)/nbcD + (-4 + 4 I) Sqrt[2]/nbcD - nbcW/nbcD + u] "
               "      + Log[(6 - 6 I)/nbcD + (4 - 4 I) Sqrt[2]/nbcD - nbcW/nbcD + u]) "
               "  + (-1/16 + (nbcT2 - nbcS2)/2) (Log[(-6 + 6 I)/nbcD + (-4 + 4 I) Sqrt[2]/nbcD + nbcW/nbcD + u] "
               "      + Log[(6 - 6 I)/nbcD + (4 - 4 I) Sqrt[2]/nbcD + nbcW/nbcD + u]); "
               "RootReduce[{nbcA, nbcA2}] === {-1/8, -1/32}", "True");
    assert_pzq("Table[PossibleZeroQ[nbcS1 - I/(2 Sqrt[2])], {3}]", "{True, True, True}");
    assert_pzq("Table[PossibleZeroQ[nbcS1 + I/(2 Sqrt[2])], {3}]", "{False, False, False}");
    assert_pzq("Table[PossibleZeroQ[Log[u + 2] (nbcS1 + I/(2 Sqrt[2]))], {3}]", "{False, False, False}");
    assert_pzq("Table[PossibleZeroQ[Log[nbcA] - Log[1/8] - I Pi], {3}]", "{True, True, True}");
    assert_pzq("Table[PossibleZeroQ[ArcSin[16 nbcA] - ArcSin[-2]], {3}]", "{True, True, True}");
    /* the antiderivative: correct with the principal value ... */
    assert_pzq("Table[PossibleZeroQ[D[nbcP[nbcS1], u] - nbcRho], {3}]", "{True, True, True}");
    assert_pzq("Abs[N[(D[nbcP[nbcS1], u] - nbcRho) /. u -> 3/10]] < 10^-12", "True");
    /* ... and wrong with the other branch of the straddling radical */
    assert_pzq("Table[PossibleZeroQ[D[nbcP[-nbcS1], u] - nbcRho], {3}]", "{False, False, False}");
    assert_pzq("Table[PossibleZeroQ[D[nbcP[nbcS1] + nbcS1 u + I u/(2 Sqrt[2]), u] - nbcRho], {3}]",
               "{False, False, False}");
    assert_pzq("ClearAll[nbcC, nbcA, nbcC2, nbcA2, nbcS1, nbcT1, nbcS2, nbcT2, nbcW, nbcD, nbcRho, nbcP]; nbcP",
               "nbcP");
}
#endif

/* The elliptic-atom pre-test (zt_elliptic_pretest): elliptic calls that
 * depend on a free symbol are abstracted to complex symbols first, and only a
 * TRUE of the abstracted expression is taken.  The residual of the Legendre
 * form of Int dx/((x - 3) Sqrt[1 + x^3]) cancels its EllipticPi terms
 * identically; sampled with them it took 8 s (Arb integrates EllipticPi
 * numerically wherever x is in (-1, 3)), abstracted it takes well under one.
 * Identities that need the atoms' values still fall through to the ordinary
 * test, and a non-zero is still FALSE. */
/* A List is a container, never an opaque atom.  The clause list of a
 * Piecewise -- D[Floor[g], x] is a Piecewise[{{0, g > Floor[g]}}, ...] -- was
 * abstracted to one sampled scalar, so every probe printed Piecewise::pairs
 * (and tripped an enclosing Check) from inside a PossibleZeroQ. */
static void test_list_is_not_an_atom(void) {
    assert_eval_eq("Check[PossibleZeroQ[D[Floor[(3 x - Pi)/(2 Pi)], x]], fired]", "True", 0);
    assert_eval_eq("Check[PossibleZeroQ[Sin[x] Piecewise[{{0, x > Floor[x]}}, Indeterminate]], fired]",
                   "True", 0);
    assert_eval_eq("Check[Integrate[Cos[2 x]/(3 - Cos[2 x]), x, Method -> \"DerivativeDivides\"]; ok, fired]",
                   "ok", 0);
    assert_eval_eq("Check[Integrate[1/(2 + Sin[3 x]), x, Method -> \"DerivativeDivides\"]; ok, fired]",
                   "ok", 0);
    /* the elements are still abstracted one by one */
    assert_eval_eq("PossibleZeroQ[h[{a, b}] - h[{a, b}]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[h[{a, b}] - h[{a, c}]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[{f[1], 2}[[1]] - f[1]]", "True", 0);
}

/* A RootSum whose summand carries an opaque call is written out over its
 * roots, so f[#] is f[Root[p, 1]], f[Root[p, 2]], ... -- distinct atoms.  Kept
 * whole, it could not be sampled and the UNKNOWN read as True, so a wrong
 * antiderivative of f[x]/(1 + x^2) passed as verified. */
static void test_rootsum_opaque_summand(void) {
    assert_eval_eq("PossibleZeroQ[RootSum[1 + #1^2 &, f[#1] &] - 3]", "False", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[1 + #1^2 &, f[#1] &]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[1 + #1^2 &, f[#1] #1 &]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[1 + #1^3 &, f[#1] &] - 3 f[-1]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[-(f[x]/(1 + x^2)) + "
                   "RootSum[1 + #1^2 &, -1/2*(f[#1]*#1)/(x - #1) &]]", "False", 0);
    /* genuine identities stay True */
    assert_eval_eq("PossibleZeroQ[RootSum[1 + #1^2 &, f[#1] &] - f[I] - f[-I]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[#1^3 - 2 &, f[#1^3] &] - 3 f[2]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[1 + #1^2 &, f[x] #1 &]]", "True", 0);
}

/* A malformed Root or RootSum -- no slot (the constant function), the slot
 * under a foreign head, an index out of range -- denotes no number the sampler
 * can reach; it stayed symbolic at every point, the decision was UNKNOWN, and
 * PossibleZeroQ answered True, so malformed Trager answers passed the
 * D[F, x] - f verifier.  It is an opaque atom now; well-formed and parametric
 * Roots are still sampled, and their true identities stay True. */
static void test_malformed_root_is_opaque(void) {
    assert_eval_eq("PossibleZeroQ[Root[-1 - s + s^3 &, 1] - 1]", "False", 0);
    assert_eval_eq("PossibleZeroQ[Root[RootSumPresent`Private`tidyProducts[#^3 - # - 1] &, 1]]",
                   "False", 0);
    assert_eval_eq("PossibleZeroQ[Root[RootSumPresent`Private`tidyProducts[#^3 - # - 1] &, 1] - 1]",
                   "False", 0);
    assert_eval_eq("Quiet[PossibleZeroQ[Root[#^3 - # - 1 &, 7] - 1]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[Root[Sin[#] &, 1] - 1]", "False", 0);
    assert_eval_eq("PossibleZeroQ[Root[#^3 + Sin[#] &, 1] - 1]", "False", 0);
    assert_eval_eq("PossibleZeroQ[Root[f, 1] - 1]", "False", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[g[#] &, Log[x - #] &] - 3]", "False", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[-1 - s + s^3 &, Log[x - #] &] - 3]", "False", 0);
    /* N of a malformed Root stays unevaluated, never 0 */
    assert_eval_eq("N[Root[-1 - s + s^3 &, 1]]", "Root[-1 - s + s^3 &, 1]", 0);
    /* a named pure function is Root's slot form, and is sampled */
    assert_eval_eq("Root[Function[{v}, v^3 - v - 1], 1]", "Root[#1^3 - #1 - 1 &, 1]", 0);
    assert_eval_eq("PossibleZeroQ[Root[Function[{v}, v^3 - v - 1], 1] - 1]", "False", 0);
    /* a parametric Root is well formed: sampled through a */
    assert_eval_eq("PossibleZeroQ[Root[#^3 - a # - 1 &, 1] - 1]", "False", 0);
    /* true zeros stay True */
    assert_eval_eq("PossibleZeroQ[Root[#^3 - # - 1 &, 1]^3 - Root[#^3 - # - 1 &, 1] - 1]",
                   "True", 0);
    assert_eval_eq("PossibleZeroQ[Root[#^3 - a # - 1 &, 1]^3 - a Root[#^3 - a # - 1 &, 1] - 1]",
                   "True", 0);
    assert_eval_eq("PossibleZeroQ[Root[-1 - s + s^3 &, 1] - Root[-1 - s + s^3 &, 1]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[Root[Function[{v}, v^3 - v - 1], 1]^3 - "
                   "Root[Function[{v}, v^3 - v - 1], 1] - 1]", "True", 0);
}

/* The formal parameters of a named pure function are bound, not free: the
 * sampler gave v in RootSum[p, Function[{v}, b]] a random value like x, so
 * the summand became a constant of the root and an identically zero residual
 * read False -- D[F, x] - f for eleven correct GeneralisedGoursat answers of
 * benchmark 265 (the outer RootSum over a cubic field's conjugates).  A free
 * x beside a Function[{x}, ...] keeps the inner x bound. */
static void test_function_parameters_are_bound(void) {
    assert_eval_eq("PossibleZeroQ[RootSum[#1^3 - #1 - 1 &, Function[{v}, Log[x - v]]] - "
                   "RootSum[#1^3 - #1 - 1 &, Log[x - #1] &]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[#1^3 - #1 - 1 &, Function[{v}, Log[Sqrt[x] - v]]] - "
                   "RootSum[#1^3 - #1 - 1 &, Log[Sqrt[x] - #1] &]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[#1^3 - #1 - 1 &, Function[v, v Log[Sqrt[x] - v]]] - "
                   "RootSum[#1^3 - #1 - 1 &, #1 Log[Sqrt[x] - #1] &]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[x RootSum[#1^3 - #1 - 1 &, Function[{x}, x^2 Log[2 - x]]] - "
                   "x RootSum[#1^3 - #1 - 1 &, #1^2 Log[2 - #1] &]]", "True", 0);
    /* a body that differs is still told apart */
    assert_eval_eq("PossibleZeroQ[RootSum[#1^3 - #1 - 1 &, Function[{v}, Log[x - v] + v^2/10^20]] - "
                   "RootSum[#1^3 - #1 - 1 &, Log[x - #1] &]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[RootSum[#1^3 - #1 - 1 &, Function[{v}, Log[Sqrt[x] - v] + v^2/10^20]] - "
                   "RootSum[#1^3 - #1 - 1 &, Log[Sqrt[x] - #1] &]]", "False", 0);
    assert_eval_eq("PossibleZeroQ[x RootSum[#1^3 - #1 - 1 &, Function[{x}, x^2 Log[2 - x]]] - "
                   "x RootSum[#1^3 - #1 - 1 &, #1^2 Log[3 - #1] &]]", "False", 0);
}

/* The eleven benchmark-265 answers themselves, stored ({id, f, F}) so the
 * test does not depend on the integrator: every residual D[F, x] - f is
 * identically zero (|r| < 10^-40 at real and complex points) and must read
 * True; one shifted by 10^-20 x must still read False.  The ids of the
 * records that fail are printed. */
#ifndef MATHILDA_TEST_DATA_DIR
#define MATHILDA_TEST_DATA_DIR "data"
#endif
static void test_goursat_bound_function_residuals(void) {
    assert_eval_eq("Length[zt$gb = Get[\"" MATHILDA_TEST_DATA_DIR
                   "/zero_test/goursat_bound_function.m\"]]", "11", 0);
    assert_eval_eq("Select[zt$gb, !TrueQ[PossibleZeroQ[D[#[[3]], x] - #[[2]]]] &][[All, 1]]",
                   "{}", 0);
    /* two of them suffice for the shifted check (all eleven cost ~10 s) */
    assert_eval_eq("Select[zt$gb[[{6, 11}]], PossibleZeroQ[D[#[[3]], x] - #[[2]] + 10^-20 x] =!= False &]"
                   "[[All, 1]]", "{}", 0);
}

/* A List inside a numeric head is a parameter list, not an atom (v0.6789):
 * HypergeometricPFQ / MeijerG now sample to numbers, so their identities are
 * actually tested.  Before, {1/2, 1/2} became an atom, every sample was a
 * non-numeric residue, and PossibleZeroQ said True for WRONG antiderivatives
 * too (the "wrong" lines below).  Two follow-ups were needed: a declined
 * HypergeometricPFQ at a large sample (its parameter lists included) is a
 * magnitude decline and is re-drawn, not a symbolic residue that aborts the
 * test; and the deeply cancelling pFq series is summed by arb, so the
 * x = -63.5 sample of the Erf[x]/x antiderivative costs ~0.1 s, not 3 s. */
static void test_parameter_lists_are_sampled(void) {
    const char* erf_r = "(2 x HypergeometricPFQ[{1/2, 1/2}, {3/2, 3/2}, -x^2])/Sqrt[Pi]";
    char buf[1024];
    snprintf(buf, sizeof buf, "PossibleZeroQ[D[%s, x] - Erf[x]/x]", erf_r);
    assert_pzq_timed(buf, "True", 6.0);
    snprintf(buf, sizeof buf, "PossibleZeroQ[D[%s, x] - Erfc[x]/x]", erf_r);
    assert_eval_eq(buf, "False", 0);
    assert_eval_eq("PossibleZeroQ[D[x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2], x] - BesselJ[0, x]^2]",
                   "True", 0);
    assert_eval_eq("PossibleZeroQ[D[x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2], x] - BesselJ[0, x]^2 + 10^-6 x^2]",
                   "False", 0);
    assert_eval_eq("PossibleZeroQ[D[x HypergeometricPFQ[{1/2}, {3/2, 3/2}, -x^2/4], x] - Sin[x]/x]", "True", 0);
    assert_eval_eq("PossibleZeroQ[Hypergeometric2F1[a, b, c, x] - HypergeometricPFQ[{b, a}, {c}, x]]", "True", 0);
    assert_eval_eq("PossibleZeroQ[MeijerG[{{1/2, 1/2}, {}}, {{0, -nu, nu}, {-1/2}}, x^2] - "
                   "MeijerG[{{1/2, 1/2}, {}}, {{0, -nu, 2 nu}, {-1/2}}, x^2], x > 0]", "False", 0);
    /* The Mellin-Barnes antiderivative of BesselY[nu, x]^2 holds on Re x > 0
     * only: its MeijerG[.., x^2] is even in x where BesselY[nu, x]^2 is not
     * (at nu = 1/3, x = -2 + I/2 the residual is 0.534 + 0.051 I).  So it is
     * zero under x > 0 and, honestly, not zero for all x. */
    const char* gy =
        "-((2^(-1 - 2 nu) x^(1 + 2 nu) HypergeometricPFQ[{1/2 + nu, 1/2 + nu}, {1 + nu, 1 + 2 nu, 3/2 + nu}, -x^2])/"
        "((1/2 + nu) Gamma[1 + nu]^2)) + (x Cos[nu Pi] MeijerG[{{1/2, 1/2}, {}}, {{0, -nu, nu}, {-1/2}}, x^2])/Pi^(5/2)";
    snprintf(buf, sizeof buf, "PossibleZeroQ[D[%s, x] - BesselY[nu, x]^2, x > 0]", gy);
    assert_pzq_timed(buf, "True", 6.0);
    snprintf(buf, sizeof buf, "PossibleZeroQ[D[%s, x] - BesselY[nu, x]^2]", gy);
    assert_eval_eq(buf, "False", 0);
    /* the Piecewise clause list stays well formed and is still compared */
    assert_eval_eq("Check[PossibleZeroQ[D[Piecewise[{{x^2, x > 0}}, -x^2], x] - Piecewise[{{2 x, x > 0}}, -2 x]], fired]",
                   "True", 0);
    assert_eval_eq("Check[PossibleZeroQ[D[Piecewise[{{x^2, x > 0}}, -x^2], x] - Piecewise[{{2 x, x > 0}}, 2 x]], fired]",
                   "False", 0);
}

static void test_elliptic_atoms_pretest(void) {
    const char* r =
        "(Sqrt[1 + x^3] EllipticF[ArcSin[Sqrt[(1 + (-1)^(1/3))/(1 + x)]], (1 - I Sqrt[3])/2])/"
        "(2 Sqrt[(1 + (-1)^(1/3))/(1 + x)] (1 + x)^2 Sqrt[1 - (1 + (-1)^(1/3))/(1 + x)]"
        " Sqrt[1 - ((1 + (-1)^(1/3)) (1 - I Sqrt[3]))/(2 (1 + x))]) - "
        "(Sqrt[1 + x^3] EllipticPi[4/(1 + (-1)^(1/3)), ArcSin[Sqrt[(1 + (-1)^(1/3))/(1 + x)]], (1 - I Sqrt[3])/2])/"
        "(2 Sqrt[(1 + (-1)^(1/3))/(1 + x)] (1 + x)^2 Sqrt[1 - (1 + (-1)^(1/3))/(1 + x)]"
        " Sqrt[1 - ((1 + (-1)^(1/3)) (1 - I Sqrt[3]))/(2 (1 + x))])";
    char buf[4096];
    snprintf(buf, sizeof buf, "PossibleZeroQ[D[%s, x] - 1/((x - 3) Sqrt[1 + x^3])]", r);
    assert_pzq_timed(buf, "True", 4.0);
    snprintf(buf, sizeof buf, "PossibleZeroQ[D[%s, x] - 1/((x - 3) Sqrt[1 + x^3]), "
             "Assumptions -> Element[x, Complexes]]", r);
    assert_pzq_timed(buf, "True", 4.0);
    /* identities between atoms are the ordinary test's */
    assert_pzq("PossibleZeroQ[EllipticK[x] - EllipticF[Pi/2, x]]", "True");
    assert_pzq("PossibleZeroQ[EllipticF[x, 1/2] - x]", "False");
    /* an atom times a function zero on the real line only is not zero on C */
    assert_pzq("PossibleZeroQ[EllipticF[x, 1/2] (Sqrt[(I - x)^2] - (I - x)), "
               "Assumptions -> Element[x, Complexes]]", "False");
    assert_pzq("PossibleZeroQ[EllipticE[ArcSin[x], m] (Sqrt[x]^2 - x)]", "True");
}

/* 0^p is constant on each half-plane of p (0, ComplexInfinity, Indeterminate),
 * so sampling p proves nothing: the sampler drew Re(1 - a) > 0 and read
 * 0^(1 - a) as 0.  Each zero-based power is an independent quantity. */
static void test_zero_base_power_is_independent(void) {
    assert_pzq("PossibleZeroQ[0^(1 - a)]", "False");
    assert_pzq("PossibleZeroQ[0^p]", "False");
    assert_pzq("PossibleZeroQ[0^(1 - a)/(a - 1)]", "False");
    assert_pzq("PossibleZeroQ[0^(1 - a) - 0^(1 - a)]", "True");
    assert_pzq("PossibleZeroQ[0^p (1 + x) - 0^p x - 0^p]", "True");
    assert_pzq("Simplify[0^(1 - a)/(a - 1) + c] === 0^(1 - a)/(-1 + a) + c", "True");
    assert_pzq("Simplify[0^(1 - a) + c] === 0^(1 - a) + c", "True");
    assert_pzq("Simplify[0^(-1 + a) + x] === 0^(-1 + a) + x", "True");
}

/* The machine rung reads a sample point through the subtree memo
 * (numericalize_machine_unplanned_memo).  A hit must be the value the
 * re-evaluation gives -- bit for bit, at real and at complex points, for an
 * expression whose subtrees repeat (a complex machine 2F1 is an arb call). */
static void assert_memo_same_value(const char* input) {
    Expr* parsed = parse_expression(input);
    ASSERT(parsed != NULL);
    Expr* held = evaluate(parsed);       /* Hold[...] keeps the tree unevaluated */
    expr_free(parsed);
    ASSERT(held && held->type == EXPR_FUNCTION && held->data.function.arg_count == 1);
    const Expr* e = held->data.function.args[0];
    Expr* a = numericalize_machine_unplanned(e);
    Expr* b = numericalize_machine_unplanned_memo(e);
    ASSERT(a != NULL && b != NULL);
    if (!expr_eq(a, b)) {
        char* sa = expr_to_string(a);
        char* sb = expr_to_string(b);
        fprintf(stderr, "FAIL: memo value differs for %s\n  plain: %s\n  memo:  %s\n",
                input, sa, sb);
        free(sa); free(sb);
        exit(1);
    }
    expr_free(a); expr_free(b); expr_free(held);
}

static void test_machine_memo_same_value(void) {
    assert_memo_same_value(
        "Hold[Hypergeometric2F1[1/3, 0.7 + 0.2 I, 2.1, (1 - Sin[0.4 - 0.3 I])/2] "
        "(1 - Sin[0.4 - 0.3 I])^(0.35 + 0.1 I) + "
        "(1 - Sin[0.4 - 0.3 I])^(0.35 + 0.1 I) Cos[0.4 - 0.3 I] "
        "Hypergeometric2F1[1/3, 0.7 + 0.2 I, 2.1, (1 - Sin[0.4 - 0.3 I])/2]^2]");
    assert_memo_same_value(
        "Hold[Hypergeometric2F1[0.3, 1.7, 2.1, (1 - Sin[0.4])/2] (1 - Sin[0.4])^0.35 - "
        "3 (1 - Sin[0.4])^0.35 Hypergeometric2F1[0.3, 1.7, 2.1, (1 - Sin[0.4])/2] + "
        "Sqrt[2] Log[1 + (1 - Sin[0.4])^0.35]]");
}

/* A residual of the size and shape of a DSolve PDE check (the first integral
 * of pde-668 has 57 copies of three 2F1 calls in 10k leaves): every symbol
 * unassumed, so half the screen is at complex points, where each 2F1 is an
 * arb call and every radicand is read against its cut.  Gauss's contiguous
 * relation, weighted by repeated radicals and differentiated, is identically
 * zero.  The point cost was dominated by work repeated at each copy -- the
 * cut pre-read of every radicand copy on an exact twin of the whole tree, the
 * operand scale read in a second evaluation -- not by the 2F1s themselves;
 * it took ~2.3 s of CPU and now takes ~0.25 s (over the reals 0.9 s ->
 * 0.09 s), so the budgets sit well between the two.  The neighbours pin the verdicts the speed must not cost: a
 * 10^-8 perturbation is found, and a term zero only on the real line is
 * non-zero over C and zero under x > 0. */
static void test_complex_screen_repeated_subtrees(void) {
    const char* defs =
        "zz = (1 - Sin[l x])/2; "
        "ww = (1 - Sin[l x])^(a/(2 l)) (1 + (-1 + Sin[l x])/2)^(b/(2 l)); "
        "r0 = c (c - 1) (zz - 1) Hypergeometric2F1[a, b, c - 1, zz] + "
        "c (c - 1 - (2 c - a - b - 1) zz) Hypergeometric2F1[a, b, c, zz] + "
        "(c - a) (c - b) zz Hypergeometric2F1[a, b, c + 1, zz]; "
        "res = Expand[ww r0 + ww^2 D[r0, x]/(1 + y^2)];";
    Expr* p = parse_expression(defs);
    ASSERT(p != NULL);
    Expr* v = evaluate(p);
    expr_free(p);
    expr_free(v);
    assert_pzq_timed("PossibleZeroQ[res]", "True", 1.5);
    assert_pzq("PossibleZeroQ[res + 10^-8 ww Hypergeometric2F1[a, b, c, zz]]", "False");
    assert_pzq("PossibleZeroQ[res + ww (Sqrt[x^2] - x)]", "False");
    assert_pzq("PossibleZeroQ[res + ww (Sqrt[x^2] - x), Assumptions -> x > 0]", "True");
    assert_pzq_timed("PossibleZeroQ[res, Assumptions -> Element[{a, b, c, l, x, y}, Reals]]",
                     "True", 0.8);
}

/* Stage 1a: a visibly non-zero element of Q(x1, ..., xn) is decided without
 * the Together/Cancel/FLINT normalisation (Rubi's EqQ asks tens of thousands
 * of these per integral).  The verdict must be decide_rational's: FALSE only
 * for a canonical sum of distinct monomials, a product or integer power of
 * such; everything else falls through to the full stages and keeps its old
 * verdict.  The cost guard: 20000 questions in well under a second (they took
 * 10-45 us each through the normalisation, under 1 us now). */
static void test_visibly_nonzero_polynomials(void) {
    assert_pzq("PossibleZeroQ[b c - a d]", "False");
    assert_pzq("PossibleZeroQ[-1 + m + 2 p]", "False");
    assert_pzq("PossibleZeroQ[m]", "False");
    assert_pzq("PossibleZeroQ[3 x^2 y - 2/3 x y^2 + 5]", "False");
    assert_pzq("PossibleZeroQ[(b c - a d)^2 x^-3 (1 + m)]", "False");
    /* still zero: not visible, so decided by the full normalisation */
    assert_pzq("PossibleZeroQ[(a + b)^2 - a^2 - 2 a b - b^2]", "True");
    assert_pzq("PossibleZeroQ[x (y + z) - x y - x z]", "True");
    assert_pzq("PossibleZeroQ[1/x + 1/y - (x + y)/(x y)]", "True");
    /* named constants keep their own path: Degree is Pi/180 */
    assert_pzq("PossibleZeroQ[180 Degree - Pi]", "True");
    assert_pzq("PossibleZeroQ[GoldenRatio^2 - GoldenRatio - 1]", "True");
    /* over Q(i): decided exactly, not sampled */
    assert_pzq("PossibleZeroQ[(I/2) (1 - I a) b + (5 I/2) (1 + I a) b]", "False");
    assert_pzq("PossibleZeroQ[(I x + 1) (1 - I x) - 1 - x^2]", "True");
    assert_pzq("PossibleZeroQ[1/(x - I) - 1/(x + I) - 2 I/(x^2 + 1)]", "True");
    assert_pzq("PossibleZeroQ[1/(x - I) - 1/(x + I) - 2/(x^2 + 1)]", "False");
    assert_pzq("PossibleZeroQ[x (1 + I) - x - I x]", "True");
    assert_pzq("PossibleZeroQ[3 I x - 2 y]", "False");
    /* a sum with an isolated variable h v^q + g, g and h free of v */
    assert_pzq("PossibleZeroQ[Sqrt[b] + x]", "False");
    assert_pzq("PossibleZeroQ[b + d^(-2)]", "False");
    assert_pzq("PossibleZeroQ[-1/2 + 1/Sqrt[b]]", "False");
    assert_pzq("PossibleZeroQ[(b c - a d)^4 + x]", "False");
    assert_pzq("PossibleZeroQ[Pi x + Sin[y]]", "False");
    /* ... but not when v is elsewhere too */
    assert_pzq("PossibleZeroQ[x^(1/2) - Sqrt[x]]", "True");
    assert_pzq("PossibleZeroQ[x + Sqrt[y^2] - Sqrt[y^2]]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[x^2] - x]", "False");
    assert_pzq("PossibleZeroQ[Indeterminate]", "False");
    /* an abstracted call is not an independent variable: C[1] stands as an
     * atom in one term and still sits inside the Root of another, so the
     * isolated-variable rule must not read it as isolated (a true zero) */
    assert_pzq("With[{r = Root[#1^3 - #1 x - C[1] &, 1]}, "
               "PossibleZeroQ[E^(3 (2 I Pi C[2] + Log[r])) - E^(2 I Pi C[2] + Log[r]) x - C[1]]]", "True");
    assert_pzq("AllTrue[Solve[Exp[3 t] - x Exp[t] == C[1], t] /. ConditionalExpression[a_, b_] :> a, "
               "PossibleZeroQ[(Exp[3 t] - x Exp[t] - C[1]) /. #] &]", "True");
    assert_eval_eq("Refine[b c - a d == 0]", "b c - a d == 0", 0);
    assert_eval_eq("Refine[(x + 1)^2 == x^2 + 2 x + 1]", "True", 0);
    Expr* p = parse_expression("First[Timing[Do[PossibleZeroQ[b c - a d + k], {k, 20000}]]] < 1.0");
    Expr* r = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(r);
    if (strcmp(s, "True") != 0) {
        fprintf(stderr, "FAIL: 20000 PossibleZeroQ of a visible polynomial took over 1 s\n");
        exit(1);
    }
    free(s);
    expr_free(r);
}

/* ---- Issue #210: repeated sampled decisions --------------------------------
 * The sampler seeds GMP's Mersenne Twister from expr_hash(e) once per decision;
 * the seeding (a 19937-bit modular exponentiation) was ~86% of a non-zero
 * decision.  Seeded states are now remembered per seed and copied, and sampled
 * verdicts are memoized under the evaluator clock.  These tests pin: the
 * verdicts; that the points did not move (a cached state draws the same stream
 * as a freshly seeded GMP state); that the user's stream is untouched; and that
 * the memo is invalidated by assumptions and by definitions. */

#define E1_210 "(a + Sqrt[2]*b)^2 - a^2 - 2*Sqrt[2]*a*b - 2*b^2"
#define E2_210 "(a + Sqrt[2]*b)^2 - a^2 - 2*Sqrt[2]*a*b - b^2"

static void test_issue210_verdicts_and_memo_hits(void) {
    uint64_t h0, m0, h1, m1;
    assert_pzq("PossibleZeroQ[" E1_210 "]", "True");
    assert_pzq("PossibleZeroQ[" E2_210 "]", "False");
    zero_test_memo_stats(&h0, &m0);
    for (int i = 0; i < 5; ++i) {
        assert_pzq("PossibleZeroQ[" E1_210 "]", "True");
        assert_pzq("PossibleZeroQ[" E2_210 "]", "False");
    }
    zero_test_memo_stats(&h1, &m1);
    ASSERT_MSG(h1 - h0 >= 10, "expected memo hits for repeated questions, got %llu",
               (unsigned long long)(h1 - h0));
    /* a fresh expression each call still decides correctly */
    assert_pzq("Table[PossibleZeroQ[(a + k Sqrt[2] b)^2 - a^2 - 2 k Sqrt[2] a b - 2 k^2 b^2], {k, 5}]",
               "{True, True, True, True, True}");
    assert_pzq("Table[PossibleZeroQ[" E2_210 " + k], {k, 3}]", "{False, False, False}");
    /* the repeated loop is cheap: 2000 calls of each well under the ~0.3 s /
     * ~1.5 s (or more) a call cost before (generous bound against jitter) */
    assert_pzq_timed("Do[PossibleZeroQ[" E1_210 "], {2000}]; Do[PossibleZeroQ[" E2_210 "], {2000}]; True",
                     "True", 2.0);
}

/* The sample points are bit-identical: the internal stream after a push of
 * seed s -- from a cache miss AND from a cache hit -- equals the stream of a
 * GMP Mersenne Twister freshly seeded with s, drawn the way
 * random_internal_int_range draws. */
static void test_issue210_points_bit_identical(void) {
    const uint64_t seeds[3] = { 0x5A3D9E1Bull, 0x123456789ABCDEF0ull, 42ull };
    for (int si = 0; si < 3; ++si) {
        uint64_t seed = seeds[si];
        int64_t ref[64];
        gmp_randstate_t g;
        gmp_randinit_mt(g);
        gmp_randseed_ui(g, (unsigned long)seed);
        mpz_t span, d;
        mpz_init_set_ui(span, 2000001);       /* [lo, hi] = [-10^6, 10^6] */
        mpz_init(d);
        for (int i = 0; i < 64; ++i) {
            mpz_urandomm(d, g, span);
            ref[i] = (int64_t)mpz_get_si(d) - 1000000;
        }
        mpz_clear(span); mpz_clear(d);
        gmp_randclear(g);
        for (int pass = 0; pass < 3; ++pass) {   /* miss, then hits */
            random_push_seed(seed);
            for (int i = 0; i < 64; ++i) {
                int64_t v = random_internal_int_range(-1000000, 1000000);
                ASSERT_MSG(v == ref[i], "seed %d pass %d draw %d: %lld != %lld",
                           si, pass, i, (long long)v, (long long)ref[i]);
            }
            random_pop_seed();
        }
    }
    uint64_t hits = 0, misses = 0;
    random_seeded_cache_stats(&hits, &misses);
    ASSERT(hits >= 6);
}

/* The user's RandomInteger / RandomReal streams after SeedRandom are the same
 * with and without zero tests in between, on a cache miss and on a hit. */
static void test_issue210_user_stream_untouched(void) {
    const char* plain = "SeedRandom[2101]; {RandomInteger[10^9, 4], RandomReal[1, 2]}";
    Expr* p = parse_expression(plain);
    Expr* r = evaluate(p);
    expr_free(p);
    char* want = expr_to_string(r);
    expr_free(r);
    assert_pzq("SeedRandom[2101]; {PossibleZeroQ[" E2_210 " + 7/11], PossibleZeroQ[" E1_210 " + 0],"
               " RandomInteger[10^9, 4], RandomReal[1, 2]} // Rest // Rest",
               want);
    /* again: now every decision is a memo or state-cache hit */
    assert_pzq("SeedRandom[2101]; {PossibleZeroQ[" E2_210 " + 7/11], PossibleZeroQ[" E1_210 " + 0],"
               " RandomInteger[10^9, 4], RandomReal[1, 2]} // Rest // Rest",
               want);
    free(want);
}

/* A sample whose machine value is -Infinity (Times[-1, Infinity]) is a point
 * to climb the ladder with, like +Infinity: it read as a symbolic residue, the
 * test ended UNKNOWN, and PossibleZeroQ said True.  ArcTanh[Tanh[x]] - x is
 * -I Pi at x = 1 + 2 I. */
static void test_negative_infinity_sample(void) {
    assert_pzq("PossibleZeroQ[ArcTanh[Tanh[x]] - x]", "False");
    assert_pzq("PossibleZeroQ[x - ArcTanh[Tanh[x]]]", "False");
    assert_pzq("PossibleZeroQ[ArcCoth[Coth[x]] - x]", "False");
    assert_pzq("PossibleZeroQ[ArcTanh[Tanh[2 x]] - 2 x]", "False");
    assert_pzq("PossibleZeroQ[ArcTanh[Tanh[x y]] - x y]", "False");
    assert_pzq("PossibleZeroQ[ArcTanh[(E^x - E^-x)/(E^x + E^-x)] - x]", "False");
    assert_pzq("PossibleZeroQ[ArcTanh[Tanh[x]] + ArcTanh[Tanh[y]] - x - y]", "False");
    assert_pzq("PossibleZeroQ[Log[E^x] - x]", "False");
    /* zero on the real line, and true identities through the same samples */
    assert_pzq("PossibleZeroQ[ArcTanh[Tanh[x]] - x, Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[ArcCoth[Coth[x]] - x, Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[Log[1 - Tanh[x]] + x + Log[Cosh[x]], Element[x, Reals]]", "True");
    assert_pzq("PossibleZeroQ[D[ArcTanh[Tanh[x]], x] - 1]", "True");
    assert_pzq("PossibleZeroQ[ArcTanh[Tanh[x]] - Log[1 + Tanh[x]]/2 + Log[1 - Tanh[x]]/2]", "True");
}

/* The memo never answers across a change of what the verdict reads. */
static void test_issue210_memo_invalidation(void) {
    /* assumptions: $Assumptions, the positional argument, Assuming, Block */
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "False");
    assert_pzq("$Assumptions = x > 0; PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "True");
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "True");
    assert_pzq("$Assumptions = x < 0; PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "False");
    assert_pzq("$Assumptions = True; PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "False");
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x, x > 0]", "True");
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x, x > 0]", "True");
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x, x < 0]", "False");
    assert_pzq("Assuming[x > 0, PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]]", "True");
    assert_pzq("Block[{$Assumptions = x > 0}, PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]]", "True");
    assert_pzq("PossibleZeroQ[Sqrt[2] Sqrt[x^2] - Sqrt[2] x]", "False");

    /* definitions: the same unevaluated question, asked of the C entry point,
     * must be re-decided after a symbol it evaluates gets a value or rule */
    Expr* q = parse_expression("(a210 + Sqrt[2] c210)^2 - a210^2 - 2 Sqrt[2] a210 c210 - c210^2");
    ASSERT(zero_test_decide(q) == ZERO_TEST_FALSE);
    ASSERT(zero_test_decide(q) == ZERO_TEST_FALSE);
    Expr* set = parse_expression("c210 = 0");
    expr_free(evaluate(set));
    expr_free(set);
    ASSERT(zero_test_decide(q) == ZERO_TEST_TRUE);
    set = parse_expression("Clear[c210]");
    expr_free(evaluate(set));
    expr_free(set);
    ASSERT(zero_test_decide(q) == ZERO_TEST_FALSE);
    expr_free(q);

    q = parse_expression("Sqrt[2] g210[a210] - Sqrt[2] a210 + (a210 + Sqrt[3] b210)^2 - a210^2 - 2 Sqrt[3] a210 b210 - 3 b210^2");
    set = parse_expression("g210[t_] := t");
    expr_free(evaluate(set));
    expr_free(set);
    ASSERT(zero_test_decide(q) == ZERO_TEST_TRUE);
    ASSERT(zero_test_decide(q) == ZERO_TEST_TRUE);
    set = parse_expression("g210[t_] := 2 t");
    expr_free(evaluate(set));
    expr_free(set);
    ASSERT(zero_test_decide(q) == ZERO_TEST_FALSE);
    set = parse_expression("ClearAll[g210]");
    expr_free(evaluate(set));
    expr_free(set);
    expr_free(q);
}

int main(void) {
    symtab_init();
    core_init();

    /* Group 1 — Stage 0 */
    TEST(test_stage0_integer_zero);
    TEST(test_stage0_real_zero);
    TEST(test_stage0_real_negzero);
    TEST(test_stage0_integer_one);
    TEST(test_stage0_integer_negone);
    TEST(test_stage0_bigint);
    TEST(test_stage0_bigint_negative);
    TEST(test_stage0_complex_zero);
    TEST(test_stage0_complex_pure_imag);
    TEST(test_stage0_pi);
    TEST(test_stage0_e);
    TEST(test_stage0_eulergamma);
    TEST(test_stage0_free_symbol);
    TEST(test_stage0_rational_zero);
    TEST(test_stage0_rational_nonzero);

    /* Group 2 — Stage 1 */
    TEST(test_stage1_diff_of_squares);
    TEST(test_stage1_cube_expansion);
    TEST(test_stage1_common_denominator);
    TEST(test_stage1_cancel_linear);
    TEST(test_stage1_perfect_square);
    TEST(test_stage1_obvious_nonzero);
    TEST(test_stage1_nonzero_constant);
    TEST(test_stage1_triple_product);
    TEST(test_stage1_partial_fraction);
    TEST(test_stage1_three_var_rational);

    /* Group 3 — Stage 2 */
    TEST(test_stage2_exp_ipi_quarter);
    TEST(test_stage2_binomial_e_pi);
    TEST(test_stage2_e_pi_vs_pi_e);
    TEST(test_stage2_sin_pi);
    TEST(test_stage2_cos_pi_half);
    TEST(test_stage2_sqrt_two_squared);
    TEST(test_stage2_pyth_at_one);
    TEST(test_stage2_double_angle_sin_at_one);
    TEST(test_stage2_complex_two_2i);
    TEST(test_stage2_log_product);
    TEST(test_stage2_log_quotient);
    TEST(test_stage2_tiny_nonzero);
    TEST(test_stage2_sqrt_irrational_close);
    TEST(test_stage2_catastrophic_cancellation);
    TEST(test_stage2_complex_conjugate);
    TEST(test_stage2_complex_imag_squared);

    /* Group 4 — Stage 3 */
    TEST(test_stage3_pythagorean_identity);
    TEST(test_stage3_double_angle_sin);
    TEST(test_stage3_sqrt_x_squared_minus_x);
    TEST(test_stage3_exp_log_identity);
    TEST(test_stage3_cos_double_angle);
    TEST(test_stage3_tan_in_terms_of_sin_cos);
    TEST(test_stage3_sqrt_tan_derivative_identity);
    TEST(test_stage3_branch_dependent_nonzero);

    /* Group 5 — Listable / registration */
    TEST(test_listable_threading);
    TEST(test_listable_nested_list);
    TEST(test_attributes_registered);
    TEST(test_arity_mismatch_unevaluated);

    /* Group 6 — Large polynomial identities */
    TEST(test_stress_binomial_5);
    TEST(test_stress_binomial_10);
    TEST(test_stress_vieta_quartic);
    TEST(test_stress_sophie_germain);
    TEST(test_stress_difference_of_cubes);
    TEST(test_stress_sum_of_cubes);
    TEST(test_stress_lagrange_identity_4d);
    TEST(test_stress_rational_telescoping);
    TEST(test_stress_rational_three_var_sum);

    /* Group 7 — Complex / trig / log */
    TEST(test_stress_complex_conjugate_product);
    TEST(test_stress_log_power_rule);
    TEST(test_stress_complex_e_to_ipi);
    TEST(test_stress_sin_cos_pi_third);
    TEST(test_stress_cos_pi_quarter);
    TEST(test_stress_sum_of_5th_roots_of_unity);
    TEST(test_stress_log_e_squared);

    /* Group 8 — Catastrophic cancellation regressions */
    TEST(test_cancel_machine_overflow_1);
    TEST(test_cancel_machine_overflow_2);
    TEST(test_cancel_pair_diff);
    TEST(test_cancel_trig_near_zero_real);

    /* Group 9 — Memory smoke */
    TEST(test_memory_smoke_load);

    /* Group 10 — Documented failure battery (POSSIBLE_ZEROQ_FAILURES.md) */
    TEST(test_battery_gamma_recurrence);
    TEST(test_battery_gamma_recurrence_perturbed);
    TEST(test_battery_weierstrass_cosh_roundtrip);
    TEST(test_battery_weierstrass_cosh_product_roundtrip);
    TEST(test_battery_log_exp_real_line);

    /* Group 11 — Algebraic-constant guard (Phase 2) */
    TEST(test_alg_cyclotomic_diff_of_squares);
    TEST(test_alg_roots_of_unity_sum_zero);
    TEST(test_alg_sqrt_square);
    TEST(test_alg_conjugate_radical_product);
    TEST(test_alg_cyclotomic_projection_nonblowup);
    TEST(test_alg_nonzero_root_of_unity_shift);
    TEST(test_alg_nonzero_sqrt_shift);
    TEST(test_alg_nonzero_quadratic);
    TEST(test_alg_nonzero_radical_integrand);
    TEST(test_alg_rational_no_regression);

    /* Group 12 — Zippel rigor (pure rational functions decide False exactly) */
    TEST(test_rigor_linear_nonzero);
    TEST(test_rigor_multivar_monomial_nonzero);
    TEST(test_rigor_rational_form_nonzero);
    TEST(test_rigor_negative_power_nonzero);
    TEST(test_rigor_binomial_residue_nonzero);
    TEST(test_rigor_high_degree_nonzero);
    TEST(test_rigor_three_var_rational_nonzero);
    TEST(test_rigor_deterministic_no_prng);
    TEST(test_rigor_not_misapplied_trig);
    TEST(test_rigor_not_misapplied_tan);
    TEST(test_rigor_not_misapplied_exp);
    TEST(test_rigor_algebraic_constant_excluded);
    TEST(test_rigor_pure_rational_zero_still_true);

    /* Group 13 — Precision-ladder early-exit */
    TEST(test_ladder_denest_sqrt6);
    TEST(test_ladder_denest_sqrt2);
    TEST(test_ladder_denest_cube);
    TEST(test_ladder_tiny_nonzero_resolvable);
    TEST(test_ladder_close_irrational_nonzero);
    TEST(test_ladder_conjugate_radical_symbolic);

    /* Group 14 — Large-tree performance guard (B2) */
    TEST(test_perf_large_algebraic_zero);
    TEST(test_perf_large_rational_nonzero_instant);

    /* Group 15 — FLINT kernel-generator zero test + differential fuzzer */
    TEST(test_flint_kernel_log_cube_zero);
    TEST(test_flint_kernel_multi_zero);
    TEST(test_flint_kernel_powtower_zero);
    TEST(test_flint_kernel_rational_coeff_zero);
    TEST(test_flint_kernel_nonzero);
    TEST(test_flint_kernel_nonzero_multi);
    TEST(test_flint_kernel_commute_zero);
    TEST(test_flint_decline_pi_coeff_zero);
    TEST(test_flint_decline_complex_coeff_zero);
    TEST(test_flint_decline_frac_power_nonzero);
    TEST(test_flint_fuzz_kernel_differential);

    /* Group 16 — exponential-combining normalisation (Stage 0.5) */
    TEST(test_expcomb_erf_ode_residual);
    TEST(test_expcomb_erf_ode_residual_numeric_consts);
    TEST(test_expcomb_gaussian_only_residual);
    TEST(test_expcomb_erf_derivative_identity);
    TEST(test_expcomb_erfi_derivative_identity);
    TEST(test_expcomb_residual_plus_gaussian_nonzero);
    TEST(test_expcomb_residual_plus_one_nonzero);
    TEST(test_expcomb_residual_plus_x_nonzero);
    TEST(test_expcomb_preserve_exp_product);
    TEST(test_expcomb_preserve_exp_nonzero);
    TEST(test_expcomb_preserve_trigexp);
    TEST(test_expcomb_stable);

    /* Group 17 — structural non-zero certificate (Stage 0b) */
    TEST(test_nonzero_cert_neg_exp);
    TEST(test_nonzero_cert_bare_exp);
    TEST(test_nonzero_cert_const_times_exp);
    TEST(test_nonzero_cert_nonE_base);
    TEST(test_nonzero_cert_complex);
    TEST(test_nonzero_cert_preserves_identities);
    TEST(test_nonzero_cert_assuming);

    /* Group 18 — overflow-robust Schwartz-Zippel sampler */
    TEST(test_overflow_wide_exp_sum);
    TEST(test_overflow_gaussian_plus_recurrence);
    TEST(test_overflow_verdict_stable);
    TEST(test_overflow_preserves_true_identities);
    TEST(test_overflow_unimplemented_head_unchanged);

    /* Group 19 — numeric-function-head magnitude-decline re-draw */
    TEST(test_decline_polylog_nowhere_zero);
    TEST(test_decline_verdict_stable);
    TEST(test_decline_preserves_true_identity);
    TEST(test_decline_undefined_head_unchanged);
    /* Group 20 — huge-scale deep-cancellation false-negative */
    TEST(test_huge_cancel_zero_is_true);
    TEST(test_huge_cancel_verdict_stable);
    TEST(test_huge_cancel_genuine_nonzero_stays_false);
    TEST(test_huge_cancel_preserves_normal_identities);
    TEST(test_huge_cancel_machine_point_exact_climb);
    TEST(test_huge_cancel_beyond_ladder);
    TEST(test_unresolved_rungs_climb);
    TEST(test_signed_zero_cut_redraw);
    TEST(test_genuine_tiny_imaginary_not_snapped);
    /* Group 22 — magnitudes outside the double range */
    TEST(test_range_tiny_and_huge_constants_nonzero);
    TEST(test_range_differences);
    TEST(test_range_true_zeros_stay_zero);
    TEST(test_range_symbolic_tiny_factor);
    /* Group 21 — non-holomorphic heads sampled at complex points */
    TEST(test_deep_cancellation_zero_is_true);
    TEST(test_ladder_on_exact_point_top_rungs);
    TEST(test_distributions);
    TEST(test_trigexp_opaque_false_untrusted);
    TEST(test_rootsum_opaque_summand);
    TEST(test_malformed_root_is_opaque);
    TEST(test_function_parameters_are_bound);
    TEST(test_goursat_bound_function_residuals);
    TEST(test_nonholomorphic_conjugate_minus_x);
    TEST(test_nonholomorphic_re_minus_x);
    TEST(test_nonholomorphic_genuine_identities);
    TEST(test_nonholomorphic_assumed_real_stays_real);
    TEST(test_complex_default_domain);
    TEST(test_uninformative_points_are_redrawn);
    TEST(test_log_of_large_integer_nonzero);
    TEST(test_deep_cancellation_point_is_not_evidence);
    TEST(test_radical_constant_skips_together);
    TEST(test_elliptic_atoms_pretest);
    TEST(test_list_is_not_an_atom);
    TEST(test_parameter_lists_are_sampled);
    TEST(test_zero_base_power_is_independent);
    TEST(test_machine_memo_same_value);
    TEST(test_complex_screen_repeated_subtrees);
    TEST(test_visibly_nonzero_polynomials);
#ifdef USE_FLINT
    TEST(test_branch_cut_straddle_constants);
    TEST(test_nested_cut_at_real_point);
#endif

    /* Issue #210 -- seeded-state cache and sampled-verdict memo */
    TEST(test_issue210_verdicts_and_memo_hits);
    TEST(test_issue210_points_bit_identical);
    TEST(test_issue210_user_stream_untouched);
    TEST(test_issue210_memo_invalidation);
    TEST(test_negative_infinity_sample);

    printf("\nAll PossibleZeroQ tests passed.\n");
    return 0;
}
