/* test_cherry_li.c — Cherry's logarithmic integral: LogIntegral (li) engine.
 *
 * Pins for cherry_li.c (CHERRY_PLAN.md §5): the single-log tower multi-li cases
 * from G. W. Cherry, "Integration in Finite Terms with Special Functions: The
 * Logarithmic Integral" (1986), plus the decline-safety cases.  Because a plain
 * Simplify diff-back cannot reduce Log[w^k] = k Log[w] (branch-cut safety),
 * correctness is checked by an exact PowerExpand diff-back AND, independently, a
 * numeric interior-point diff-back.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>

static Expr* eval_str(const char* s) {
    Expr* e = parse_expression(s);
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}
static bool eval_is(const char* s, const char* expected) {
    Expr* r = eval_str(s);
    char* got = expr_to_string_fullform(r);
    bool ok = strcmp(got, expected) == 0;
    if (!ok) printf("  [%s] -> %s (expected %s)\n", s, got, expected);
    free(got);
    expr_free(r);
    return ok;
}

/* Integrate f via RischTranscendental; assert it closes to a LogIntegral form
 * that (a) PowerExpand-diff-backs to 0 exactly and (b) numeric-diff-backs to 0 at
 * an interior point. */
static void assert_li(const char* f) {
    char buf[1500];
    snprintf(buf, sizeof(buf),
        "With[{r = Integrate[%s, x, Method -> \"RischTranscendental\"]},"
        " Head[r] =!= Integrate && !FreeQ[r, LogIntegral | ExpIntegralEi]]", f);
    /* li(w^k) is written ExpIntegralEi[k Log[w]] for k != 1 (review 5b) */
    ASSERT_MSG(eval_is(buf, "True"), "%s: expected a closed LogIntegral/ExpIntegralEi form", f);
    snprintf(buf, sizeof(buf),
        "Simplify[PowerExpand[D[Integrate[%s, x, Method -> \"RischTranscendental\"], x]"
        " - (%s)]]", f, f);
    ASSERT_MSG(eval_is(buf, "0"), "%s: PowerExpand diff-back nonzero", f);
    snprintf(buf, sizeof(buf),
        "Abs[N[(D[Integrate[%s, x, Method -> \"RischTranscendental\"], x] - (%s))"
        " /. x -> 17/10]] < 1/10^6", f, f);
    ASSERT_MSG(eval_is(buf, "True"), "%s: numeric diff-back nonzero", f);
}

/* Integrate f via RischTranscendental; assert it closes to an ExpIntegralEi form
 * (the Wolfram rendering of li(w^k) for negative k) that (a) PowerExpand-diff-backs
 * to 0 exactly and (b) numeric-diff-backs to 0 at an interior point. */
static void assert_ei(const char* f) {
    char buf[1500];
    snprintf(buf, sizeof(buf),
        "With[{r = Integrate[%s, x, Method -> \"RischTranscendental\"]},"
        " Head[r] =!= Integrate && !FreeQ[r, ExpIntegralEi]]", f);
    ASSERT_MSG(eval_is(buf, "True"), "%s: expected a closed ExpIntegralEi form", f);
    snprintf(buf, sizeof(buf),
        "Simplify[PowerExpand[D[Integrate[%s, x, Method -> \"RischTranscendental\"], x]"
        " - (%s)]]", f, f);
    ASSERT_MSG(eval_is(buf, "0"), "%s: PowerExpand diff-back nonzero", f);
    snprintf(buf, sizeof(buf),
        "Abs[N[(D[Integrate[%s, x, Method -> \"RischTranscendental\"], x] - (%s))"
        " /. x -> 17/10]] < 1/10^6", f, f);
    ASSERT_MSG(eval_is(buf, "True"), "%s: numeric diff-back nonzero", f);
}

static void assert_declines(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
        "Head[Integrate`RischTranscendental[%s, x]] === Integrate`RischTranscendental", f);
    ASSERT_MSG(eval_is(buf, "True"), "%s: expected a clean decline", f);
}

/* Cherry 1986 paper pins. */
static void test_cherry_1986_li(void) {
    /* Ex 1.1 / d1: INT x/Log[x]^2 dx = 2 li(x^2) - x^2/Log[x] on x > 0, written
     * 2 ExpIntegralEi[2 Log[x]] - x^2/Log[x], which holds everywhere
     * (LogIntegral[x^2] needs Log[x^2] = 2 Log[x]; review 5b, v0.6601). */
    assert_li("x/Log[x]^2");
    ASSERT_MSG(eval_is(
        "Integrate[x/Log[x]^2, x, Method -> \"RischTranscendental\"]"
        " - (2 ExpIntegralEi[2 Log[x]] - x^2/Log[x])", "0"), "d1 exact form");
    /* d3: INT x^2/Log[x+1] dx = li((x+1)^3) - 2 li((x+1)^2) + li(x+1). */
    assert_li("x^2/Log[x+1]");
    /* Ex 5.1: INT x^3/Log[x^2-1] dx = (1/2) li(x^2-1) + (1/2) li((x^2-1)^2). */
    assert_li("x^3/Log[x^2-1]");
}

/* Review 5b: every li answer holds off the positive axis too.  The derivative
 * is compared with the integrand at x = -7/5 and x = -1/2 + 2 I, where
 * Log[x^k] != k Log[x] and Log[c x] != Log[c] + Log[x] can fail. */
static void test_cherry_li_branch(void) {
    const char* fs[] = { "x/Log[x]^2", "x/Log[x]", "x^2/Log[x]", "1/(Log[x]+3)",
        "(Log[x]^2+3)/(Log[x]^2+3 Log[x]+2)", "x^3/Log[x^2]", "1/(Log[x]-1)",
        "x^2/Log[x+1]", "E^x (1 + x)/(x + Log[x])" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[600];
        snprintf(buf, sizeof buf,
            "With[{f = %s}, With[{F = Integrate[f, x]}, Head[F] =!= Integrate &&"
            " And @@ Table[PossibleZeroQ[(D[F, x] - f) /. x -> p], {p, {-7/5, -1/2 + 2 I}}]]]", fs[i]);
        ASSERT_MSG(eval_is(buf, "True"), "%s: valid off the positive axis", fs[i]);
        snprintf(buf, sizeof buf,
            "With[{f = %s}, With[{F = Integrate[f, x, Method -> \"RischTranscendental\"]},"
            " Head[F] === Integrate || And @@ Table[PossibleZeroQ[(D[F, x] - f) /. x -> p], {p, {-7/5, -1/2 + 2 I}}]]]", fs[i]);
        ASSERT_MSG(eval_is(buf, "True"), "%s: RischTranscendental valid off the positive axis", fs[i]);
    }
}

/* Broader single-log multi-li coverage. */
static void test_cherry_li_stress(void) {
    assert_li("1/Log[x]");            /* li(x)                    */
    assert_li("x/Log[x]");            /* li(x^2)                  */
    assert_li("1/Log[2 x]");          /* affine argument          */
    assert_li("x^2/Log[x-1]");        /* shifted                  */
    assert_li("x^3/Log[x^2]");        /* w = x^2                  */
    assert_li("x^4/Log[x+2]");        /* multi-li                 */
    assert_li("x^5/Log[x+1]");
    assert_li("(x+1)/Log[x]^2");
    assert_li("x^2/Log[3 x + 1]");
    assert_li("x/Log[x^2+1]");
    assert_li("2/Log[x]^3");          /* m = 3                    */
}

/* Transcendental-constant rescaling: a constant root rho of the theta-denominator
 * gives a rescaled li(e^(-rho) w) term (Log[w] - rho = Log[e^(-rho) w]). */
static void test_cherry_li_rescale(void) {
    /* d2: INT 1/(Log[x]+3) dx = e^-3 li(e^3 x) on x > 0, written
     * e^-3 ExpIntegralEi[Log[x] + 3], which holds everywhere (review 5b). */
    assert_li("1/(Log[x]+3)");
    ASSERT_MSG(eval_is(
        "Simplify[Integrate[1/(Log[x]+3), x, Method -> \"RischTranscendental\"]"
        " - ExpIntegralEi[3 + Log[x]]/E^3]", "0"), "d2 exact form");
    /* d4: INT (Log[x]^2+3)/(Log[x]^2+3 Log[x]+2) dx
     *       = x + 4 e^-1 li(e x) - 7 e^-2 li(e^2 x). */
    assert_li("(Log[x]^2+3)/(Log[x]^2+3 Log[x]+2)");
    assert_li("1/(Log[x]+1)");
    assert_li("1/((Log[x]+1)(Log[x]+2))");
}

/* Laurent extension: a Laurent-polynomial numerator over Log[x] closes to a sum
 * of ExpIntegralEi terms (li(w^k) = Ei(k Log[w]) for negative k), and higher Log
 * poles bring an elementary Laurent part v = Sum_i b_i(x) Log[x]^i with b_i itself
 * Laurent in x.  All verified by exact PowerExpand + numeric diff-back. */
static void test_cherry_li_laurent(void) {
    /* Single Log pole — pure Ei.  INT 1/(x^4 Log[x]) = Ei(-3 Log x). */
    assert_ei("1/(x^4 Log[x])");
    ASSERT_MSG(eval_is(
        "Simplify[PowerExpand[Integrate[1/(x^4 Log[x]), x, Method -> \"RischTranscendental\"]"
        " - ExpIntegralEi[-3 Log[x]]]]", "0"), "1/(x^4 Log[x]) exact form");
    assert_ei("1/(x^2 Log[x])");        /* Ei(-Log x)   */
    assert_ei("1/(x^3 Log[x])");        /* Ei(-2 Log x) */
    /* Higher Log poles — Ei terms + Laurent elementary part (user examples). */
    assert_ei("1/(x^4 Log[x]^2)");      /* -3 Ei(-3 Log x) - 1/(x^3 Log x)         */
    assert_ei("(x-1)/(x^4 Log[x]^2)");  /* 3 Ei(-3 Log x) - 2 Ei(-2 Log x) + ...   */
    assert_ei("(x-1)^2/(x^4 Log[x]^3)");/* 3-Ei + 2-Laurent form                   */
}

/* Decline-safety (later increments): multi-log towers requiring a product
 * Sigma-decomposition, and a non-polynomial log argument — decline cleanly. */
static void test_cherry_li_declines(void) {
    assert_declines("x/Log[Sin[x]]");       /* non-polynomial w                */
    assert_declines("x^3/Log[x^3-x]");      /* reducible w -> product args     */
}

/* A radical of the log kernel (Sqrt[x + Log[x]] is Sqrt[t + x] in t = Log[x])
 * is outside every Cherry ansatz.  Their probes used to hand that
 * non-polynomial to CoefficientList, whose CoefficientList::poly reached the
 * user and fired an enclosing Check[] (rt_coefficient_list now tests
 * PolynomialQ first).  Each must decline or answer with no message. */
static void test_cherry_no_coefficientlist_leak(void) {
    static const char* const cases[] = {
        "Integrate[Sqrt[x + Log[x]], x, Method -> \"RischTranscendental\"]",
        "Integrate[Sqrt[x + Log[x]], x]",
        "Integrate[Sqrt[Log[x]], x]",
        "Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]",
        "Integrate[x/Sqrt[1 + Log[x]], x, Method -> \"RischTranscendental\"]",
        "Integrate[Log[x]^(1/3)/x^2, x, Method -> \"RischTranscendental\"]" };
    char buf[512];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        /* Integrate::nonelem is a genuine certificate, not the leak */
        snprintf(buf, sizeof buf,
            "Quiet[Check[%s; \"clean\", \"msg\", {CoefficientList::poly}], {Integrate::nonelem}]",
            cases[i]);
        ASSERT_MSG(eval_is(buf, "\"clean\""), "%s: CoefficientList::poly leaked", cases[i]);
    }
}

/* Generalized mixed exp/log kernel g = Exp[D]: f = c g'/Log[g] with g not a
 * polynomial in x (Log[g] present as a SUM, not a Log node).  The kernel is
 * discovered from the denominator, so these close where the polynomial-w
 * engines cannot. */
static void test_cherry_li_kernel(void) {
    assert_li("(E^x (1 + x))/(x + Log[x])");      /* li(x E^x)   */
    assert_li("(x E^x (2 + x))/(x + 2 Log[x])");  /* li(x^2 E^x) */
}

/* The li engine and the mixed-kernel li recogniser accept an answer only
 * through the analytic verifier (rt_answer_verified_analytic), not
 * Simplify[PowerExpand[.]]: the answers hold off the positive axis too. */
static void test_cherry_li_analytic(void) {
    const char* fs[] = { "x^2/Log[x]", "x/Log[1 + x]^2", "1/(Log[x] + 3)", "x^3/Log[x^2]",
                         "(E^x (1 + x))/(x + Log[x])", "(x E^x (2 + x))/(x + 2 Log[x])" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[1400];
        snprintf(buf, sizeof(buf),
            "With[{r = Integrate[%s, x]}, FreeQ[r, Integrate] && PossibleZeroQ[D[r, x] - (%s)] &&"
            " Max[Abs[N[(D[r, x] - (%s)) /. {{x -> -3/2 + 4 I}, {x -> -2 - 7 I}, {x -> -5/2 + I/10}}]]]"
            " < 1/10^6]", fs[i], fs[i], fs[i]);
        ASSERT_MSG(eval_is(buf, "True"), "%s: answer analytic off the positive axis", fs[i]);
    }
    for (size_t i = 0; i < 3; i++) {
        char buf[1400];
        snprintf(buf, sizeof(buf),
            "With[{r = Integrate`Cherry`Li[%s, x]}, Head[r] =!= Integrate`Cherry`Li &&"
            " PossibleZeroQ[D[r, x] - (%s)]]", fs[i], fs[i]);
        ASSERT_MSG(eval_is(buf, "True"), "%s: direct li engine closes, analytic", fs[i]);
    }
}

int main(void) {
    core_init();
    TEST(test_cherry_1986_li);
    TEST(test_cherry_li_stress);
    TEST(test_cherry_li_rescale);
    TEST(test_cherry_li_branch);
    TEST(test_cherry_li_laurent);
    TEST(test_cherry_li_declines);
    TEST(test_cherry_li_kernel);
    TEST(test_cherry_li_analytic);
    TEST(test_cherry_no_coefficientlist_leak);
    printf("All Cherry LogIntegral tests passed.\n");
    return 0;
}
