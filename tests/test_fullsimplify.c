/*
 * test_fullsimplify.c -- framework tests for FullSimplify.
 *
 * Exercises the FullSimplify driver and relevance engine: genuine gaps that
 * Simplify alone does not close, the >=-Simplify guarantee, option handling
 * (ComplexityFunction, TransformationFunctions, Assumptions, TimeConstraint),
 * and protection. The per-identity corpus lives in
 * test_fullsimplify_corpus.c / fullsimplify_corpus.m.
 *
 * Uses a hard-failing checker (exit(1)) rather than test_utils.h's
 * assert_eval_eq, whose libc assert() is compiled out under -DNDEBUG.
 */

#include "expr.h"
#include "symtab.h"
#include "parse.h"
#include "eval.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern void core_init(void);

static int failures = 0;

/* Assert that evaluating `input` prints exactly `expected`. */
static void chk(const char* input, const char* expected) {
    Expr* parsed = parse_expression(input);
    if (!parsed) { fprintf(stderr, "FAIL: parse: %s\n", input); failures++; return; }
    Expr* res = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(res);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n",
                input, expected, s);
        failures++;
    }
    free(s);
    expr_free(res);
}

/* Assert that evaluating `input` prints a string containing `needle`. */
static void chk_contains(const char* input, const char* needle) {
    Expr* parsed = parse_expression(input);
    if (!parsed) { fprintf(stderr, "FAIL: parse: %s\n", input); failures++; return; }
    Expr* res = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(res);
    if (!strstr(s, needle)) {
        fprintf(stderr, "FAIL: %s\n  expected to contain: %s\n  actual: %s\n",
                input, needle, s);
        failures++;
    }
    free(s);
    expr_free(res);
}

/* A constant factor over an inverse-trig sum, and a sum inside a larger
 * constant, fold by the addition identity too. */
static void test_invtrig_scaled_sums(void) {
    chk("FullSimplify[2 (ArcTan[1/2] + ArcTan[2])]", "Pi");
    chk("FullSimplify[3 (ArcTan[1/3] + ArcTan[3]) + 1]", "1 + 3/2 Pi");
    chk("FullSimplify[(ArcTan[1/2] + ArcTan[2])/Pi]", "1/2");
    chk("FullSimplify[2 (4 ArcTan[1/5] - ArcTan[1/239])]", "1/2 Pi");
    chk("FullSimplify[ArcTan[1/2] + ArcTan[2]]", "1/2 Pi");
}

int main(void) {
    symtab_init();
    core_init();
    test_invtrig_scaled_sums();

    /* --- The driver is available and protected. --- */
    chk("Attributes[FullSimplify]", "{Protected}");

    /* --- Special-function identities (FullSimplify; plain Simplify closes
     * the Gamma recurrence too since the special-function engine,
     * src/simp/simp_sf_engine.c). --- */
    chk("Simplify[Gamma[x+1]/Gamma[x]]", "x");
    chk("FullSimplify[Gamma[x+1]/Gamma[x]]", "x");
    chk("FullSimplify[Gamma[x+1] - x Gamma[x]]", "0");
    chk("FullSimplify[LogGamma[x+1] - LogGamma[x]]", "Log[x]");
    chk("FullSimplify[PolyGamma[0, x+1] - PolyGamma[0, x]]", "1/x");
    /* A polygamma at a rational point closes where FunctionExpand gives a
     * value (Gauss's digamma theorem), and the transformed form is simplified
     * in turn, so the difference with the elementary value reaches 0. */
    chk("FullSimplify[EulerGamma + PolyGamma[0, 3/2] - (2 - 2 Log[2])]", "0");
    chk("FullSimplify[PolyGamma[0, 1/3] + EulerGamma + Pi/(2 Sqrt[3]) + 3/2 Log[3]]", "0");
    chk("FullSimplify[PolyGamma[0, -1/2] - 2 + EulerGamma + 2 Log[2]]", "0");
    chk("FullSimplify[PolyGamma[1, 1/4] - Pi^2 - 8 Catalan]", "0");
    /* alone, the symbolic digamma is the simpler form and stays */
    chk("FullSimplify[PolyGamma[0, 3/2]]", "PolyGamma[0, 3/2]");
    chk("FullSimplify[Erf[x] + Erfc[x]]", "1");
    chk("FullSimplify[PolyLog[2, z] + PolyLog[2, -z]]", "1/2 PolyLog[2, z^2]");
    chk("FullSimplify[Surd[x, 3]^3]", "x");
    /* Conversion rule (Pochhammer -> Gamma) enables a downstream cancellation. */
    chk("FullSimplify[Pochhammer[a, n]/Gamma[a+n]]", "1/Gamma[a]");

    /* --- logexp.m: Log of trig/hyperbolic combinations collapse to a single
     * inverse/linear form. These are a genuine FullSimplify gap -- Simplify
     * leaves them untouched. --- */
    chk("Simplify[Log[Sec[x] + Tan[x]]]", "Log[Sec[x] + Tan[x]]"); /* gap */
    /* Real-log identities hold only where the log argument is positive, so
     * each fires only when the assumptions PROVE it (Log[Sec[3] + Tan[3]] is
     * 0.142 + I Pi, ArcTanh[Sin[3]] is 0.142).  Unassumed input is left alone. */
    chk("FullSimplify[Log[Sec[x] + Tan[x]]]", "Log[Sec[x] + Tan[x]]");
    chk("FullSimplify[Log[Tan[x/2]]]", "Log[Tan[1/2 x]]");
    chk("FullSimplify[Log[Coth[x] + Csch[x]]]", "Log[Coth[x] + Csch[x]]");
    chk("FullSimplify[Log[Sec[x] + Tan[x]], x > 0]", "Log[Sec[x] + Tan[x]]");
    chk("FullSimplify[Log[Sec[x] + Tan[x]], Pi/2 < x < 3 Pi/2]", "Log[Sec[x] + Tan[x]]");
    chk("FullSimplify[Log[Csc[x] + Cot[x]], 0 < x < 4]", "Log[Cot[x] + Csc[x]]");
    chk("FullSimplify[Log[Sec[x] + Tan[x]], -Pi/2 < x < Pi/2]", "ArcTanh[Sin[x]]");
    chk("FullSimplify[Log[Sec[x] - Tan[x]], -Pi/2 < x < Pi/2]", "-ArcTanh[Sin[x]]");
    chk("FullSimplify[Log[2 Sec[x] - 2 Tan[x]], -Pi/2 < x < Pi/2]", "-ArcTanh[Sin[x]] + Log[2]");
    chk("FullSimplify[Log[Sec[x] + Tan[x]], -5 Pi/2 < x < -3 Pi/2]", "ArcTanh[Sin[x]]");
    chk("FullSimplify[Log[Sec[2 x] + Tan[2 x]], 0 < x < Pi/4]", "ArcTanh[Sin[2 x]]");
    chk("Assuming[-Pi/2 < x < Pi/2, FullSimplify[Log[Sec[x] + Tan[x]]]]", "ArcTanh[Sin[x]]");
    chk("FullSimplify[Log[Csc[x] + Cot[x]], 0 < x < Pi]", "ArcTanh[Cos[x]]");
    chk("FullSimplify[Log[Tan[x/2]], 0 < x < Pi]", "-ArcTanh[Cos[x]]");
    chk("FullSimplify[Log[Tan[x/2]], -Pi < x < 0]", "Log[Tan[1/2 x]]");
    chk("FullSimplify[Log[Coth[x] + Csch[x]], x > 0]", "ArcCoth[Cosh[x]]");
    chk("FullSimplify[Log[Coth[x] - Csch[x]], x > 0]", "-ArcCoth[Cosh[x]]");
    chk("FullSimplify[Log[Tanh[x/2]], x < 0]", "Log[Tanh[1/2 x]]");
    /* Non-firing guards return the input unchanged (sound: no branch crossed). */
    chk("FullSimplify[Log[2 Sec[x] + 3 Tan[x]]]", "Log[2 Sec[x] + 3 Tan[x]]");
    chk("FullSimplify[Log[Sec[x] + Tan[y]]]", "Log[Sec[x] + Tan[y]]");

    /* --- >= Simplify: never worse on inputs Simplify already handles. --- */
    chk("FullSimplify[(x-1)(x+1)(x^2+1)+1]", "x^4");
    chk("FullSimplify[Sin[x]^2 + Cos[x]^2]", "1");

    /* --- Assumptions (positional). --- */
    chk("FullSimplify[Log[E^(x+y)], Element[{x, y}, Reals]]", "x + y");
    chk("FullSimplify[Sqrt[x^2], x > 0]", "x");

    /* --- TransformationFunctions: user transforms merge with the relevance
     * set (Automatic is always kept). --- */
    chk("FullSimplify[a + b, TransformationFunctions -> {(# /. a -> 0 &)}]", "b");

    /* --- ComplexityFunction is forwarded to Simplify. --- */
    chk_contains("FullSimplify[100 Log[2], ComplexityFunction -> LeafCount]", "Log");

    /* --- TimeConstraint -> {tLoc, tTot} | t | Infinity all preserve the
     * result for fast transforms (the budgets are plumbed, not tripped). --- */
    chk("FullSimplify[Gamma[x+1]/Gamma[x], TimeConstraint -> {1, 5}]", "x");
    chk("FullSimplify[Gamma[x+1]/Gamma[x], TimeConstraint -> 5]", "x");
    chk("FullSimplify[Gamma[x+1]/Gamma[x], TimeConstraint -> Infinity]", "x");

    /* --- Relevance: a plain expression with no special-function heads still
     * simplifies (and behaves exactly like Simplify). --- */
    chk("FullSimplify[a x + b x + c]", "c + (a + b) x");

    if (failures == 0) {
        printf("All FullSimplify framework tests passed.\n");
        return 0;
    }
    fprintf(stderr, "%d FullSimplify framework test(s) failed.\n", failures);
    return 1;
}
