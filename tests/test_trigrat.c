/*
 * test_trigrat.c -- Tests for the algebraic-normal-form trig rational
 * fast path in src/trigrat.c.
 *
 * Coverage:
 *   - Pythagorean reductions (trig and hyperbolic).
 *   - Tan/Sec/Csc/Cot rationalisation.
 *   - Multi-argument cases (within budget).
 *   - The two user-reported derivative-of-Risch-Norman cases as
 *     correctness + performance smoke tests.
 *   - Non-applicable inputs: the leaf-count gate must not let the
 *     fast path regress short, identity-recognisable inputs.
 */

#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include "trig_fourier.h"
#include <time.h>

#define TEST(func) do { printf("Running test: %s\n", #func); func(); } while(0)

/* ---- Pythagorean reductions ---- */

void test_trigrat_pythagorean(void) {
    assert_eval_eq("Simplify[Sin[x]^2 + Cos[x]^2]", "1", 0);
    assert_eval_eq("Simplify[(Sin[x]^2 + Cos[x]^2)^5]", "1", 0);
}

void test_trigrat_hyperbolic_pythagorean(void) {
    assert_eval_eq("Simplify[Cosh[x]^2 - Sinh[x]^2]", "1", 0);
}

void test_trigrat_sec_minus_tan(void) {
    assert_eval_eq("Simplify[Sec[x]^2 - Tan[x]^2]", "1", 0);
}

/* ---- Tan/Cot/Sec/Csc rationalisation ---- */

void test_trigrat_tan_cos_product(void) {
    assert_eval_eq("Simplify[Tan[x] Cos[x]]", "Sin[x]", 0);
}

void test_trigrat_sin_over_cos_equals_tan(void) {
    assert_eval_eq("Simplify[Sin[x]/Cos[x] - Tan[x]]", "0", 0);
}

/* ---- Multi-argument (within budget) ---- */

void test_trigrat_angle_addition_sin(void) {
    /* This is recognised by simp_search's TanAddition / TrigReduce; the
     * trig-rational fast path does not see it (under the leaf-count
     * floor), but the result must remain correct. */
    assert_eval_eq("Simplify[Sin[a] Cos[b] + Cos[a] Sin[b]]",
                   "Sin[a + b]", 0);
}

/* ---- Large user-reported cases (correctness + performance) ---- */

/* Wall-clock helper. */
static double seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

void test_trigrat_risch_tan_squared_derivative(void) {
    /* D[Integrate[Tan[x]^2 + Tan[x] + 1, x], x] // Simplify
     * should reduce to the integrand. Without the trig-rational fast
     * path, Simplify hangs indefinitely. We allow <= 30 s wall-clock
     * and accept any equivalent compact form (Sec[x]^2 + Tan[x], or the
     * factored Sec[x]^2 (1 + Cos[x] Sin[x]), etc.). */
    struct Expr* parsed = parse_expression(
        "Simplify[D[Integrate[Tan[x]^2 + Tan[x] + 1, x], x]]");
    assert(parsed != NULL);
    double t0 = seconds();
    struct Expr* r = evaluate(parsed);
    double dt = seconds() - t0;
    expr_free(parsed);
    char* s = expr_to_string(r);
    /* The result should be small (under ~20 leaves) and not contain any
     * leftover Log[...] -- if the Log terms didn't cancel, the
     * algorithm failed. */
    int has_log = (strstr(s, "Log[") != NULL);
    if (has_log) {
        fprintf(stderr, "FAIL: trigrat_risch_tan_squared: Log not cancelled. Got: %s\n", s);
    }
    if (dt > 30.0) {
        fprintf(stderr, "FAIL: trigrat_risch_tan_squared: took %.2f s (> 30 s budget)\n", dt);
    }
    assert(!has_log);
    assert(dt <= 30.0);
    free(s);
    expr_free(r);
}

void test_trigrat_risch_xn_sin_cos_derivative(void) {
    /* D[Integrate[x^4 Sin[x] Cos[x], x], x] // Simplify
     * should give back x^4 Sin[x] Cos[x] (or an equivalent compact
     * polynomial-times-trig product). Performance budget: < 5 s. */
    struct Expr* parsed = parse_expression(
        "Simplify[D[Integrate[x^4 Sin[x] Cos[x], x], x]]");
    assert(parsed != NULL);
    double t0 = seconds();
    struct Expr* r = evaluate(parsed);
    double dt = seconds() - t0;
    expr_free(parsed);
    char* s = expr_to_string(r);
    /* The simplified form contains x^4, Sin, Cos and is short. We
     * assert the result is *not* large (under 50 leaves printed). */
    size_t L = strlen(s);
    if (L > 200) {
        fprintf(stderr, "FAIL: trigrat_risch_xn_sin_cos: result too large (len=%zu). Got: %s\n",
                L, s);
    }
    if (dt > 5.0) {
        fprintf(stderr, "FAIL: trigrat_risch_xn_sin_cos: took %.2f s (> 5 s budget)\n", dt);
    }
    assert(L <= 200);
    assert(dt <= 5.0);
    free(s);
    expr_free(r);
}

/* ---- Quadratic-radical generators: Sqrt[Tan[x]] etc. ---- */

void test_trigrat_sqrt_tan_derivative(void) {
    /* D[Integrate[Sqrt[Tan[x]], x], x] is a rational function of the
     * radical kernel Sqrt[Tan[x]] (Tan = t^2, Sec^2 = 1 + t^4).  Before
     * the trig-rational quadratic-radical generators existed, Simplify
     * hung indefinitely on this (Factor over Q(Sqrt[2]) blew up).  It must
     * now collapse to Sqrt[Tan[x]] within a generous wall-clock budget. */
    const char* expr =
        "Simplify[D[ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]"
        " + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]"
        " - 1/2 Log[1 + Tan[x] + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]"
        " + 1/2 Log[1 + Tan[x] - Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2], x]]";
    struct Expr* parsed = parse_expression(expr);
    assert(parsed != NULL);
    double t0 = seconds();
    struct Expr* r = evaluate(parsed);
    double dt = seconds() - t0;
    expr_free(parsed);
    char* s = expr_to_string(r);
    if (strcmp(s, "Sqrt[Tan[x]]") != 0) {
        fprintf(stderr, "FAIL: trigrat_sqrt_tan: expected Sqrt[Tan[x]], got: %s\n", s);
    }
    if (dt > 30.0) {
        fprintf(stderr, "FAIL: trigrat_sqrt_tan: took %.2f s (> 30 s budget)\n", dt);
    }
    assert(strcmp(s, "Sqrt[Tan[x]]") == 0);
    assert(dt <= 30.0);
    free(s);
    expr_free(r);
}

void test_trigrat_sqrt_tan_rational_combos(void) {
    /* Rational functions of Sqrt[Tan[x]] reduce algebraically. */
    assert_eval_eq("Simplify[Tan[x]/Sqrt[Tan[x]]]", "Sqrt[Tan[x]]", 0);
    assert_eval_eq(
        "Simplify[(Sqrt[Tan[x]] + Tan[x]^(3/2))/(1 + Tan[x])]",
        "Sqrt[Tan[x]]", 0);
    /* Radical-only inputs (no trig) also reduce. */
    assert_eval_eq("Simplify[(x + Sqrt[x])/Sqrt[x]]", "1 + Sqrt[x]", 0);
}

void test_trigrat_sqrt_cot_derivative(void) {
    /* Mirror of test_trigrat_sqrt_tan_derivative for Cot.  The radicand
     * Cot = Cos/Sin is rational with the *odd* generator Sin in its
     * denominator, so the radical relation l^2 = Cos/Sin injects Sin^(-1)
     * into the rationalisation.  Before the inverse-odd-generator clearing,
     * the conjugate substitution Sin -> 0 evaluated Power[0,-1] (a literal
     * 1/0) and Simplify returned Indeterminate; it must now collapse to
     * Sqrt[Cot[x]]. */
    const char* expr =
        "Simplify[D[-ArcTan[-1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2]"
        " - ArcTan[1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2]"
        " - 1/2 Log[1 + Cot[x] - Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2]"
        " + 1/2 Log[1 + Cot[x] + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2], x]]";
    struct Expr* parsed = parse_expression(expr);
    assert(parsed != NULL);
    double t0 = seconds();
    struct Expr* r = evaluate(parsed);
    double dt = seconds() - t0;
    expr_free(parsed);
    char* s = expr_to_string(r);
    if (strcmp(s, "Sqrt[Cot[x]]") != 0) {
        fprintf(stderr, "FAIL: trigrat_sqrt_cot: expected Sqrt[Cot[x]], got: %s\n", s);
    }
    if (dt > 30.0) {
        fprintf(stderr, "FAIL: trigrat_sqrt_cot: took %.2f s (> 30 s budget)\n", dt);
    }
    assert(strcmp(s, "Sqrt[Cot[x]]") == 0);
    assert(dt <= 30.0);
    free(s);
    expr_free(r);
}

void test_trigrat_sqrt_cot_rational_combos(void) {
    /* Rational functions of Sqrt[Cot[x]] reduce algebraically (Csc is the
     * analogous 1/Sin radicand). */
    assert_eval_eq("Simplify[Cot[x]/Sqrt[Cot[x]]]", "Sqrt[Cot[x]]", 0);
    assert_eval_eq("Simplify[Csc[x]/Sqrt[Csc[x]]]", "Sqrt[Csc[x]]", 0);
}

/* ---- Non-applicable inputs: must not regress simp_search wins ---- */

void test_trigrat_double_angle_preserved(void) {
    /* 2 Tan[x]/(1+Tan[x]^2) -> Sin[2x]. The fast path does NOT fire
     * (below leaf floor). simp_search must still produce Sin[2x]. */
    assert_eval_eq("Simplify[2 Tan[x]/(1+Tan[x]^2)]", "Sin[2 x]", 0);
}

void test_trigrat_half_angle_preserved(void) {
    /* Sin[x]/(2 (Cos[x]+1)) -> Tan[x/2]/2. Below leaf floor; relies
     * on simp_search's HalfAngle transform. */
    assert_eval_eq("Simplify[Sin[x]/(2 (Cos[x] + 1))]",
                   "1/2 Tan[1/2 x]", 0);
}

/* ---- Fourier (multiple-angle) contraction, issue #292 ---- */

/* trig_fourier_terms(poly, key) must be an identity: TrigToExp of
 * (sum of the terms) - key*poly ExpandAll's to exactly 0 (an exact test in
 * exponentials, for circular and hyperbolic kernels alike).  `want` (or NULL) is the
 * expected InputForm of the sum, for the presentation cases. */
static void check_fourier(const char* poly_s, const char* key_s, const char* want) {
    Expr* pe = parse_expression(poly_s);
    Expr* poly = evaluate(pe);
    Expr* ke = parse_expression(key_s);
    Expr* key = evaluate(ke);
    Expr** t = NULL;
    size_t nt = 0;
    bool ok = trig_fourier_terms(poly, key, &t, &nt);
    if (!ok) { printf("FAIL: trig_fourier_terms declined %s\n", poly_s); ASSERT(ok); }
    Expr* sum = expr_new_function(expr_new_symbol("Plus"), t, nt);
    free(t);
    Expr* sumv = evaluate(sum);
    Expr* diff = expr_new_function(expr_new_symbol("ExpandAll"), (Expr*[]){
        expr_new_function(expr_new_symbol("TrigToExp"), (Expr*[]){
            expr_new_function(expr_new_symbol("Subtract"), (Expr*[]){
                expr_copy(sumv),
                expr_new_function(expr_new_symbol("Times"), (Expr*[]){ expr_copy(key), expr_copy(poly) }, 2)
            }, 2) }, 1) }, 1);
    Expr* dv = evaluate(diff);
    char* ds = expr_to_string(dv);
    if (strcmp(ds, "0") != 0) {
        char* ss = expr_to_string(sumv);
        printf("FAIL: Fourier form of %s is %s; residual %s\n", poly_s, ss, ds);
        free(ss);
        ASSERT_STR_EQ(ds, "0");
    }
    if (want) {
        Expr* we = parse_expression(want);
        Expr* wv = evaluate(we);
        if (!expr_eq(wv, sumv)) {
            char* ss = expr_to_string(sumv);
            printf("FAIL: Fourier form of %s is %s, expected %s\n", poly_s, ss, want);
            ASSERT_STR_EQ(ss, want);
        }
        expr_free(we); expr_free(wv);
    }
    free(ds);
    expr_free(pe); expr_free(poly); expr_free(ke); expr_free(key);
    expr_free(sum); expr_free(sumv); expr_free(diff); expr_free(dv);
}

static void check_fourier_declines(const char* poly_s) {
    Expr* pe = parse_expression(poly_s);
    Expr* poly = evaluate(pe);
    Expr* key = expr_new_integer(1);
    Expr** t = NULL;
    size_t nt = 0;
    bool ok = trig_fourier_terms(poly, key, &t, &nt);
    if (ok) { printf("FAIL: trig_fourier_terms accepted %s\n", poly_s); ASSERT(!ok); }
    expr_free(pe); expr_free(poly); expr_free(key);
}

void test_trig_fourier_identity(void) {
    check_fourier("Sin[y] - 12 Cos[y]^2 Sin[y] + 16 Cos[y]^4 Sin[y]", "1", "Sin[5 y]");
    check_fourier("2 Cos[y]^2 - 1", "x", "x Cos[2 y]");
    check_fourier("4 Cos[y]^2 Sin[y] - Sin[y]", "Log[x]", "Log[x] Sin[3 y]");
    check_fourier("Sin[y]^2", "1", "1/2 - Cos[2 y]/2");
    check_fourier("Sin[x] Cos[y]", "1", "Sin[x - y]/2 + Sin[x + y]/2");
    check_fourier("Sin[a] Cos[b] + Cos[a] Sin[b]", "1", "Sin[a + b]");
    check_fourier("Cos[a] Cos[b] + Sin[a] Sin[b]", "1", "Cos[a - b]");
    check_fourier("Sin[y]^2 + Cos[y]^2", "z", "z");
    check_fourier("Sin[y]^7 Cos[y]^4 - 3/7 Cos[y]^9", "1", NULL);
    check_fourier("(Sin[x] + 2 Cos[y])^3 (1 - Sin[x] Cos[x])", "1", NULL);
    check_fourier("(2 + I) Sin[y]^3 + I Cos[y]", "1", NULL);
    check_fourier("Sin[2 y]^2 Cos[y]", "1", NULL);
    check_fourier("Sin[x + y] Cos[x - y]", "1", NULL);
    /* hyperbolic */
    check_fourier("2 Cosh[y]^2 - 1", "1", "Cosh[2 y]");
    check_fourier("Cosh[y]^2 - Sinh[y]^2", "1", "1");
    check_fourier("4 Sinh[y]^3 + 3 Sinh[y]", "1", "Sinh[3 y]");
    check_fourier("Sinh[x] Cosh[y]^3 - 5 Sinh[y]^2", "w", NULL);
    /* identically zero: no terms */
    check_fourier("Sin[2 y] - 2 Sin[y] Cos[y] + 0", "1", "0");
}

void test_trig_fourier_declines(void) {
    check_fourier_declines("Sin[y] Cosh[y]");              /* circular with hyperbolic */
    check_fourier_declines("Sqrt[2] Sin[y]^2");            /* inexact-free but not rational */
    check_fourier_declines("0.5 Sin[y]^2");                /* a machine coefficient */
    check_fourier_declines("x Sin[y]^2");                  /* a non-trig factor */
    check_fourier_declines("Sin[y]^(-2)");                 /* a negative power */
    check_fourier_declines("Tan[y]^2");                    /* not a Sin/Cos kernel */
}

/* Through Simplify: the trig-rational stage presents its result in multiple
 * angles where that is smaller (issue #292), per group of addends. */
void test_trigrat_multiple_angle_contraction(void) {
    assert_eval_eq("Module[{f}, f[x_, y_] = Integrate[x ((t x)^2 + 2 t x Sin[t y]) + "
                   "y (Sin[5 t y] + (t x)^2 Cos[t y]), {t, 0, 1}]; "
                   "Simplify[{D[f[x, y], x], D[f[x, y], y]}] == "
                   "Simplify[{x^2 + 2 x Sin[y], x^2 Cos[y] + Sin[5 y]}]]", "True", 0);
    const char* pad = "((4 (-(y Cos[y]) + Sin[y]))/y^3 + (2 (2 y Cos[y] + (-2 + y^2) Sin[y]))/y^3 "
                      "- (2 Cos[y] + (-2 + y^2) Cos[y])/y^2 - (2 Sin[y])/y + Cos[y])";
    char buf[1024];
    snprintf(buf, sizeof buf, "Simplify[%s + Log[x] Sin[3 y] + Sin[5 y] + Cos[2 y] x] === "
             "x Cos[2 y] + Log[x] Sin[3 y] + Sin[5 y]", pad);
    assert_eval_eq(buf, "True", 0);
    /* idempotent */
    snprintf(buf, sizeof buf, "With[{r = Simplify[%s + x^2 Cos[y] + Sin[5 y]]}, "
             "r === x^2 Cos[y] + Sin[5 y] && Simplify[r] === r]", pad);
    assert_eval_eq(buf, "True", 0);
    /* hyperbolic, and a flat sum (no nested zero-factor Simplify) */
    snprintf(buf, sizeof buf, "Simplify[%s + Sinh[3 y] + Sinh[y]^2 + z Cosh[2 y]] === "
             "-1/2 + Cosh[2 y]/2 + z Cosh[2 y] + Sinh[3 y]", pad);
    assert_eval_eq(buf, "True", 0);
    snprintf(buf, sizeof buf, "Simplify[%s + Sin[5 y]]", pad);
    assert_eval_leak_free(buf);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_trigrat_pythagorean);
    TEST(test_trigrat_hyperbolic_pythagorean);
    TEST(test_trigrat_sec_minus_tan);
    TEST(test_trigrat_tan_cos_product);
    TEST(test_trigrat_sin_over_cos_equals_tan);
    TEST(test_trigrat_angle_addition_sin);
    TEST(test_trigrat_risch_tan_squared_derivative);
    TEST(test_trigrat_risch_xn_sin_cos_derivative);
    TEST(test_trigrat_sqrt_tan_derivative);
    TEST(test_trigrat_sqrt_tan_rational_combos);
    TEST(test_trigrat_sqrt_cot_derivative);
    TEST(test_trigrat_sqrt_cot_rational_combos);
    TEST(test_trigrat_double_angle_preserved);
    TEST(test_trigrat_half_angle_preserved);
    TEST(test_trig_fourier_identity);
    TEST(test_trig_fourier_declines);
    TEST(test_trigrat_multiple_angle_contraction);

    printf("All trigrat tests passed!\n");
    return 0;
}
