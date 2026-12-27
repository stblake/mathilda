/* test_risch_structure.c — the Risch structure theorems (Bronstein §9.3).
 *
 * Verifies:
 *   - Risch`RationalSpan: the rational Q-linear membership decision;
 *   - Risch`LogReducible / Risch`ExpReducible: the structure-theorem decision of
 *     whether a proposed new logarithm/exponential is reducible over the tower
 *     (returning the rational coefficients) or a genuinely new monomial (False).
 *
 * Classic reducibility facts under test: log(x^2)=2log(x), log(2x)=log2+log(x),
 * exp(2x)=exp(x)^2, exp(x+log x)=x e^x; and genuine-new cases log(x+1),
 * exp(x^2), exp(x log x)=x^x.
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

static void run_test(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* s = expr_to_string_fullform(res);
    if (strcmp(s, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, s);
    }
    ASSERT_MSG(strcmp(s, expected) == 0, "%s: expected %s, got %s", input, expected, s);
    free(s);
    expr_free(res);
    expr_free(e);
}

/* Assert that the rational expression `diff` is identically zero. */
static void run_zero(const char* diff) {
    char buf[2048];
    snprintf(buf, sizeof buf, "Expand[Together[%s]]", diff);
    run_test(buf, "0");
}

/* ---- The rational Q-span decision ------------------------------------- */
static void test_rational_span(void) {
    run_test("Risch`RationalSpan[1/x, {1/x}, {x}]", "List[1]");
    run_test("Risch`RationalSpan[2/x, {1/x}, {x}]", "List[2]");
    run_test("Risch`RationalSpan[1/(2 x), {1/x}, {x}]", "List[Rational[1, 2]]");
    run_test("Risch`RationalSpan[3/x + 2/(x + 1), {1/x, 1/(x + 1)}, {x}]", "List[3, 2]");
    run_test("Risch`RationalSpan[1/(x + 1), {1/x}, {x}]", "False");
    run_test("Risch`RationalSpan[0, {1/x}, {x}]", "List[0]");
    /* Dependent generators: a solution exists (non-unique); check it reconstructs. */
    run_zero("{1/x, 2/x} . Risch`RationalSpan[1/x, {1/x, 2/x}, {x}] - 1/x");
}

/* ---- Structure theorem: logarithms ------------------------------------ */
static void test_log_reducible(void) {
    /* log(x^2) = 2 log(x): Da/a = 2/x = 2 (1/x). */
    run_test("Risch`LogReducible[x^2, x, {{t1, \"Log\", 1/x}}]", "List[2]");
    /* log(2x) = log 2 + log(x): Da/a = 1/x. */
    run_test("Risch`LogReducible[2 x, x, {{t1, \"Log\", 1/x}}]", "List[1]");
    /* log(x) itself is (trivially) reducible. */
    run_test("Risch`LogReducible[x, x, {{t1, \"Log\", 1/x}}]", "List[1]");
    /* log(x+1) is a genuinely new monomial. */
    run_test("Risch`LogReducible[x + 1, x, {{t1, \"Log\", 1/x}}]", "False");
}

/* ---- Structure theorem: exponentials ---------------------------------- */
static void test_exp_reducible(void) {
    /* exp(2x) = exp(x)^2: Db = 2 = 2 (Dt/t) with Dt/t = 1. */
    run_test("Risch`ExpReducible[2 x, x, {{t1, \"Exp\", t1}}]", "List[2]");
    /* exp(3x): Db = 3. */
    run_test("Risch`ExpReducible[3 x, x, {{t1, \"Exp\", t1}}]", "List[3]");
    /* exp(x) itself. */
    run_test("Risch`ExpReducible[x, x, {{t1, \"Exp\", t1}}]", "List[1]");
    /* exp(x^2) is a genuinely new monomial: Db = 2x is not constant. */
    run_test("Risch`ExpReducible[x^2, x, {{t1, \"Exp\", t1}}]", "False");
}

/* ---- Mixed tower: log(x) and exp(x) together -------------------------- */
static void test_mixed_tower(void) {
    /* tower {t1 = log(x), Dt1 = 1/x ; t2 = exp(x), Dt2 = t2}. */
#define MIX "{{t1, \"Log\", 1/x}, {t2, \"Exp\", t2}}"
    /* exp(x + log x) = x e^x is reducible: Db = 1 + 1/x = 1(1) + 1(1/x). */
    run_test("Risch`ExpReducible[x + t1, x, " MIX "]", "List[1, 1]");
    /* exp(x log x) = x^x is a new monomial: Db = t1 + 1 has a t1 term. */
    run_test("Risch`ExpReducible[x t1, x, " MIX "]", "False");
    /* log(x) reduces onto the log generator only: {1, 0}. */
    run_test("Risch`LogReducible[x, x, " MIX "]", "List[1, 0]");
    /* exp(x) reduces onto the exp generator only: {0, 1}. */
    run_test("Risch`ExpReducible[x, x, " MIX "]", "List[0, 1]");
#undef MIX
}

/* ---- RationalSpan: more coefficient shapes ---------------------------- */
static void test_rational_span_more(void) {
    /* Negative and mixed-sign rational coefficients. */
    run_test("Risch`RationalSpan[5/x - 2/(x + 1), {1/x, 1/(x + 1)}, {x}]", "List[5, -2]");
    run_test("Risch`RationalSpan[-1/x, {1/x}, {x}]", "List[-1]");
    run_test("Risch`RationalSpan[1/(3 x) + 1/(2 (x + 1)), {1/x, 1/(x + 1)}, {x}]",
             "List[Rational[1, 3], Rational[1, 2]]");
    /* Three generators. */
    run_test("Risch`RationalSpan[1/x + 1/(x + 1) + 1/(x + 2), "
             "{1/x, 1/(x + 1), 1/(x + 2)}, {x}]", "List[1, 1, 1]");
    /* Not in the span: an independent generator is missing. */
    run_test("Risch`RationalSpan[1/(x + 2), {1/x, 1/(x + 1)}, {x}]", "False");
    /* Zero target -> the zero combination. */
    run_test("Risch`RationalSpan[0, {1/x, 1/(x + 1)}, {x}]", "List[0, 0]");
}

/* ---- Deeper towers + nested logs/exponentials ------------------------- */
static void test_deep_tower(void) {
    /* 3-deep tower {t1 = log x, t2 = log(x+1), t3 = exp x}. */
#define T3 "{{t1, \"Log\", 1/x}, {t2, \"Log\", 1/(x + 1)}, {t3, \"Exp\", t3}}"
    /* log(x(x+1)) = log x + log(x+1) -> {1, 1, 0}. */
    run_test("Risch`LogReducible[x (x + 1), x, " T3 "]", "List[1, 1, 0]");
    /* log(x^2(x+1)) = 2 log x + log(x+1) -> {2, 1, 0}. */
    run_test("Risch`LogReducible[x^2 (x + 1), x, " T3 "]", "List[2, 1, 0]");
    /* exp(2x) = exp(x)^2 -> {0, 0, 2}. */
    run_test("Risch`ExpReducible[2 x, x, " T3 "]", "List[0, 0, 2]");
    /* exp(x + log x + log(x+1)) reducible -> {1, 1, 1}. */
    run_test("Risch`ExpReducible[x + t1 + t2, x, " T3 "]", "List[1, 1, 1]");
    /* Genuinely new: log(x^2+1) is not a Q-combination of the log generators. */
    run_test("Risch`LogReducible[x^2 + 1, x, " T3 "]", "False");
    /* Genuinely new: exp(x^2). */
    run_test("Risch`ExpReducible[x^2, x, " T3 "]", "False");
#undef T3

    /* Nested log(log x): over the tower {t1 = log x}, log(t1) is a NEW monomial
     * (Da/a = (1/x)/t1 is not in the Q-span of {1/x}). */
    run_test("Risch`LogReducible[t1, x, {{t1, \"Log\", 1/x}}]", "False");
    /* Nested exp(exp x): over {t3 = exp x}, exp(t3) is NEW (Db = t3 not const). */
    run_test("Risch`ExpReducible[t3, x, {{t3, \"Exp\", t3}}]", "False");
}

/* ---- Transcendental constants (issue #288) ----------------------------
 * An algebraically independent set of constants is a set of indeterminates
 * (Lindemann-Weierstrass, Nesterenko); an open case stays undecided. */
static void test_span_transcendental_constants(void) {
    run_test("Risch`RationalSpan[-I Pi, {-I}, {x}]", "False");          /* E^(I Pi x) beside E^(I x) */
    run_test("Risch`RationalSpan[2 Pi, {Pi}, {x}]", "List[2]");
    run_test("Risch`RationalSpan[Pi x, {x}, {x}]", "False");
    run_test("Risch`RationalSpan[Pi + 1, {Pi, 1}, {x}]", "List[1, 1]");
    run_test("Risch`RationalSpan[Pi^2, {Pi, 1}, {x}]", "False");
    run_test("Risch`RationalSpan[Log[2] x, {x}, {x}]", "False");
    run_test("Risch`RationalSpan[E^2, {E}, {x}]", "False");
    run_test("Risch`RationalSpan[E^Sqrt[2], {E}, {x}]", "False");      /* Lindemann-Weierstrass */
    run_test("Risch`RationalSpan[E^Sqrt[2] + 3 E, {E^Sqrt[2], E}, {x}]", "List[1, 3]");
    run_test("Risch`RationalSpan[E^Pi, {Pi}, {x}]", "False");           /* Nesterenko */
    /* open problems and unclassified constants: undecided, never False */
    run_test("Risch`RationalSpan[E, {Pi}, {x}]", "$Failed");
    run_test("Risch`RationalSpan[Sqrt[Pi], {1}, {x}]", "$Failed");
    run_test("Risch`RationalSpan[EulerGamma, {1}, {x}]", "$Failed");
}

/* ---- Algebraic constants: the split over Q(theta) (issue #288) -------- */
static void test_span_algebraic_constants(void) {
    run_test("Risch`RationalSpan[Sqrt[2], {1}, {x}]", "False");
    run_test("Risch`RationalSpan[I Sqrt[2] x, {I x, Sqrt[2] x}, {x}]", "False");
    run_test("Risch`RationalSpan[Sqrt[8] x, {Sqrt[2] x}, {x}]", "List[2]");
    run_test("Risch`RationalSpan[(1 + Sqrt[2])/(x - Sqrt[2]), "
             "{1/(x - Sqrt[2]), Sqrt[2]/(x - Sqrt[2])}, {x}]", "List[1, 1]");
    run_test("Risch`RationalSpan[Sqrt[6], {Sqrt[2], Sqrt[3]}, {x}]", "False");
    run_test("Risch`RationalSpan[2^(2/3) + 2^(1/3), {2^(1/3), 2^(2/3)}, {x}]", "List[1, 1]");
    /* a parametric log-derivative question of an E^(I Sqrt[2] x) tower */
    run_test("Risch`RationalSpan[I Sqrt[2] - 1/(2 t), {I, 1/t, Sqrt[2] I}, {x, t}]",
             "List[0, Rational[-1, 2], 1]");
}

/* ---- Robustness ------------------------------------------------------- */
static void test_structure_robustness(void) {
    run_test("Head[Risch`LogReducible[x]] === Risch`LogReducible", "True");        /* arity */
    run_test("Head[Risch`RationalSpan[1/x, {1/x}]] === Risch`RationalSpan", "True");/* arity */
}

/* ---- Tri-state: False is a proof, $Failed an undecided answer ---------
 * Until v0.6545 every failure (a tower that does not decode, a linear solve that
 * gave up, a non-rational particular solution) was reported as False, which the
 * Bronstein package reads as "a new, algebraically independent monomial" -- a
 * premise of its non-elementarity certificates.  A failure must never be False. */
static void test_structure_tristate(void) {
    /* malformed towers: an unknown monomial kind, a spec without its derivative */
    run_test("Risch`LogReducible[x + 1, x, {{t1, \"Foo\", 1/x}}]", "$Failed");
    run_test("Risch`ExpReducible[x, x, {{t1, \"Exp\"}}]", "$Failed");
    run_test("Risch`TanReducible[x, x, {{t1, \"Foo\", 1}}]", "$Failed");
    run_test("Risch`ArcTanReducible[x, x, {{t1, \"Foo\", 1}}]", "$Failed");
    run_test("Risch`LogarithmicDerivativeOfRadical[1/x, x, {{t1, \"Bar\", 1}}]", "$Failed");
    /* a non-rational UNIQUE solution (c = Sqrt[2]) proves there is no rational
     * relation (review F9, v0.6599; it was $Failed); a transcendental one is
     * decided too since v0.7478 (issue #288: Pi is an indeterminate over Qbar),
     * while constants of unknown independence stay undecided */
    run_test("Risch`RationalSpan[Sqrt[2]/x, {1/x}, {x}]", "False");
    run_test("Risch`RationalSpan[(1 + Sqrt[2])/x, {(2 + 2 Sqrt[2])/x}, {x}]", "List[Rational[1, 2]]");
    run_test("Risch`RationalSpan[Pi/x, {1/x}, {x}]", "False");
    run_test("Risch`RationalSpan[E/x, {Pi/x}, {x}]", "$Failed");
    /* proofs stay False */
    run_test("Risch`LogReducible[x + 1, x, {{t1, \"Log\", 1/x}}]", "False");
    run_test("Risch`RationalSpan[1/(x + 1), {1/x}, {x}]", "False");
    run_test("Risch`RationalSpan[1/x, {}, {x}]", "False");
    run_test("Risch`ExpReducible[x^2, x, {{t1, \"Exp\", t1}}]", "False");
}

/* ---- Symbolic parameters: the r_i are rational NUMBERS ----------------
 * A free parameter c is a constant of the derivation, and the relation must
 * hold identically in it.  Until the parameters joined the SolveAlways
 * variables, c was solved for beside the unknown r: E^(-c x) over E^(c x) gave
 * the underdetermined -c - r c == 0 ($Failed, Solve::nsdim), so the Bronstein
 * package reported "exponential relation not decided". */
static void test_structure_parameters(void) {
#define EC "{{t1, \"Exp\", c t1}}"
    run_test("Risch`ExpReducible[-c x, x, " EC "]", "List[-1]");
    run_test("Risch`ExpReducible[2 c x, x, " EC "]", "List[2]");
    run_test("Risch`ExpReducible[c x/2, x, " EC "]", "List[Rational[1, 2]]");
    /* x over E^(c x): new -- never the bogus r = 1/c */
    run_test("Risch`ExpReducible[x, x, " EC "]", "False");
    run_test("Risch`ExpReducible[c x, x, {{t1, \"Exp\", t1}}]", "False");
    /* two parameters, and a parameter beside a Constant symbol */
    run_test("Risch`ExpReducible[(c + d) x, x, {{t1, \"Exp\", c t1}, {t2, \"Exp\", d t2}}]", "List[1, 1]");
    run_test("Risch`ExpReducible[c x + Pi x, x, {{t1, \"Exp\", c t1}, {t2, \"Exp\", Pi t2}}]", "List[1, 1]");
    /* a parameter outside a rational position: SolveAlways reads Sqrt[c] and
     * Log[c] as extra unknowns ({{r -> 0}}), so neither its solution nor its
     * contradiction is evidence -- undecided, never a relation or "new"
     * (even where the relation is true: 2 Sqrt[c] x over E^(Sqrt[c] x)) */
    run_test("Risch`ExpReducible[2 Sqrt[c] x, x, {{t1, \"Exp\", Sqrt[c] t1}}]", "$Failed");
    run_test("Risch`ExpReducible[Sqrt[c] x, x, " EC "]", "$Failed");
    run_test("Risch`ExpReducible[Log[c] x, x, " EC "]", "$Failed");
#undef EC
    /* logarithms: Log[x^c] is new over Log[x] (c transcendental); a parameter
     * inside the argument is a constant of the tower */
    run_test("Risch`LogReducible[x^c, x, {{t1, \"Log\", 1/x}}]", "False");
    run_test("Risch`LogReducible[c x^2, x, {{t1, \"Log\", 1/x}}]", "List[2]");
    run_test("Risch`LogReducible[(x + c)^3, x, {{t1, \"Log\", 1/(x + c)}}]", "List[3]");
    run_test("Risch`LogReducible[x + c, x, {{t1, \"Log\", 1/x}}]", "False");
    run_test("Risch`LogReducible[(x^2 + c)^3/x, x, {{t1, \"Log\", 2 x/(x^2 + c)}, {t2, \"Log\", 1/x}}]",
             "List[3, -1]");
    /* the span decision and the radical test share the routine */
    run_test("Risch`RationalSpan[c/x, {1/x}, {x}]", "False");
    run_test("Risch`RationalSpan[c/x, {c/x, 1/x}, {x}]", "List[1, 0]");
    run_test("Risch`LogarithmicDerivativeOfRadical[c/x, x, {{t1, \"Log\", 1/x}}]", "False");
    run_test("Risch`LogarithmicDerivativeOfRadical[c/2, x, {{t1, \"Exp\", c t1}}]", "List[2, t1]");
}

int main(void) {
    core_init();

    TEST(test_rational_span);
    TEST(test_log_reducible);
    TEST(test_exp_reducible);
    TEST(test_mixed_tower);
    TEST(test_rational_span_more);
    TEST(test_deep_tower);
    TEST(test_structure_robustness);
    TEST(test_structure_tristate);
    TEST(test_structure_parameters);
    TEST(test_span_transcendental_constants);
    TEST(test_span_algebraic_constants);

    printf("All risch_structure tests passed.\n");
    return 0;
}
