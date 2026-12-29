/* test_integrate_logsubst.c
 *
 * Tests for definite integration by the logarithmic substitution x = E^(+-t)
 * (src/calculus/integrate_logsubst.c, issue #257), and for the two
 * convergence-condition fixes that landed with it:
 *   - the Gamma[a, 0] resolution in the definite dispatcher (Newton-Leibniz and
 *     the G&R table returned the incomplete gamma at its branch point with no
 *     condition, even under assumptions refuting convergence);
 *   - Mellin strips stated on Re s (x^k E^-x converges for Re[k] > -1).
 *
 * Coverage: the issue's integral with and without assumptions; every
 * orientation ([a, Infinity), (0, b], (0, Infinity)); a non-unit anchor;
 * logarithms of monomials; nested logarithms; the log-normal Gaussian;
 * Laplace transforms of trig functions of Log; divergence under refuting
 * assumptions; the negative controls that MUST stay unevaluated (x outside a
 * logarithm or a monomial, a proper interval); and the explicit entry point.
 * Values not pinned exactly are checked against NIntegrate.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <string.h>

static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n",
                input, expected, s);
    }
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

/* `value` evaluates to a number within 1e-8 of NIntegrate[f, spec]. */
static void check_num(const char* value, const char* f, const char* spec) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Abs[N[%s] - NIntegrate[%s, %s]] < 10^-8", value, f, spec);
    check_eq(buf, "True");
}

/* -------------------------------------------------------------------------
 * Issue #257 itself.
 * ---------------------------------------------------------------------- */
static void test_issue_257(void) {
    check_eq("Integrate[Log[u]^k/u^2, {u, 1, Infinity}]",
             "ConditionalExpression[Gamma[1 + k], Re[k] > -1]");
    check_eq("Integrate[Log[u]^k/u^2, {u, 1, Infinity}, Assumptions -> k > 0]",
             "Gamma[1 + k]");
    /* the Gamma integral the substitution lands on: its strip is on Re k */
    check_eq("Integrate[t^k Exp[-t], {t, 0, Infinity}]",
             "ConditionalExpression[Gamma[1 + k], Re[k] > -1]");
}

/* -------------------------------------------------------------------------
 * Orientations and anchors.
 * ---------------------------------------------------------------------- */
static void test_orientations(void) {
    /* [1, Infinity): x = E^t */
    check_eq("Integrate[Log[u]^k/u^3, {u, 1, Infinity}]",
             "ConditionalExpression[2^(-1 - k) Gamma[1 + k], Re[k] > -1]");
    check_eq("Integrate[u^a Log[u]^k, {u, 1, Infinity}]",
             "ConditionalExpression[(-1 - a)^(-1 - k) Gamma[1 + k], Re[k] > -1 && Re[a] < -1]");
    /* (0, 1]: x = E^-t; Log[u]^k = (-1)^k (-Log[u])^k on the principal branch */
    check_eq("Integrate[Log[1/u]^k u^a, {u, 0, 1}]",
             "ConditionalExpression[(1 + a)^(-1 - k) Gamma[1 + k], Re[k] > -1 && Re[a] > -1]");
    check_eq("Integrate[Log[x]^k x^a, {x, 0, 1}]",
             "ConditionalExpression[(-1)^k (1 + a)^(-1 - k) Gamma[1 + k], Re[k] > -1 && Re[a] > -1]");
    check_eq("Integrate[(-Log[u])^k, {u, 0, 1}]",
             "ConditionalExpression[Gamma[1 + k], Re[k] > -1]");
    check_eq("Integrate[Log[1/x]^(s - 1), {x, 0, 1}]",
             "ConditionalExpression[Gamma[s], Re[s] > 0]");
    /* anchors away from 1: the new range still starts at 0 */
    check_eq("Integrate[Log[x]^k/x^2, {x, 2, Infinity}]", "Gamma[1 + k, Log[2]]");
    check_eq("Integrate[(-Log[x])^k x, {x, 0, 1/2}]",
             "2^(-1 - k) Gamma[1 + k, 2 Log[2]]");
    check_eq("Integrate[Log[2 x]^k/x^3, {x, 1/2, Infinity}]",
             "ConditionalExpression[2^(1 - k) Gamma[1 + k], Re[k] > -1]");
    check_eq("Integrate[Log[x^2]^k/x^3, {x, 1, Infinity}]",
             "ConditionalExpression[1/2 Gamma[1 + k], Re[k] > -1]");
}

/* -------------------------------------------------------------------------
 * The wider class: any function of Log[x] times monomials.
 * ---------------------------------------------------------------------- */
static void test_class(void) {
    check_eq("Integrate[Sin[Log[x]]/x^2, {x, 1, Infinity}]", "1/2");
    check_eq("Integrate[Log[Log[x]]/x^2, {x, 1, Infinity}]", "-EulerGamma");
    check_eq("Integrate[(Log[x]^2 + 1)/x^3, {x, 1, Infinity}]", "3/4");
    check_eq("Integrate[Sqrt[Log[x]]/x^2, {x, 1, Infinity}]", "1/2 Sqrt[Pi]");
    check_eq("Integrate[1/(x^2 Sqrt[Log[x]]), {x, 1, Infinity}]", "Sqrt[Pi]");
    /* log-normal moments: a Gaussian on the whole line */
    check_eq("Integrate[Exp[-Log[x]^2], {x, 0, Infinity}]", "E^(1/4) Sqrt[Pi]");
    check_eq("Integrate[x^p Exp[-Log[x]^2], {x, 0, Infinity}]",
             "E^(1/4 (1 + p)^2) Sqrt[Pi]");
    check_eq("Integrate[x^p Exp[-Log[x]^2/2], {x, 0, Infinity}]",
             "Sqrt[2] E^(1/2 (1 + p)^2) Sqrt[Pi]");
    /* a non-elementary member, pinned numerically */
    check_num("Integrate[Log[x]^(1/3) Sin[Log[x]]/x^3, {x, 1, Infinity}]",
              "Log[x]^(1/3) Sin[Log[x]]/x^3", "{x, 1, Infinity}");
    check_num("Integrate[Cos[Log[x]] x^(1/2), {x, 0, 1}]",
              "Cos[Log[x]] x^(1/2)", "{x, 0, 1}");
    /* integer powers keep closing */
    check_eq("Integrate[Log[u]^3/u^2, {u, 1, Infinity}]", "6");
    check_eq("Integrate[Log[x]^n/x^2, {x, 1, Infinity}, "
             "Assumptions -> Element[n, Integers] && n >= 0]", "Gamma[1 + n]");
}

/* -------------------------------------------------------------------------
 * Divergence and the Gamma[a, 0] resolution.
 * ---------------------------------------------------------------------- */
static void test_divergence(void) {
    /* the convergence condition refuted: no value (was Gamma[1 + k, 0]) */
    check_eq("Quiet[Integrate[Log[x]^k/x^2, {x, 1, Infinity}, Assumptions -> k < -1]]",
             "Integrate[Log[x]^k/x^2, {x, 1, Infinity}, Assumptions -> k < -1]");
    check_eq("Quiet[Integrate[t^k E^-t, {t, 0, Infinity}, Assumptions -> k < -1]]",
             "Integrate[t^k/E^t, {t, 0, Infinity}, Assumptions -> k < -1]");
    /* the divergence is reported under the user's integral */
    check_eq("Check[Integrate[Log[x]^k/x^2, {x, 1, Infinity}, Assumptions -> k < -1], "
             "\"diverged\", Integrate::idiv]", "\"diverged\"");
    /* Newton-Leibniz's Gamma[a, 0] carries its condition (was unconditional) */
    check_eq("Integrate[t^k E^-t, {t, 0, Infinity}, Method -> \"NewtonLeibniz\"]",
             "ConditionalExpression[Gamma[1 + k], Re[k] > -1]");
}

/* -------------------------------------------------------------------------
 * Negative controls: outside the class or a proper interval.
 * ---------------------------------------------------------------------- */
static void test_negative(void) {
    /* x outside a logarithm and outside a monomial */
    check_eq("Integrate`LogSubstitution[Log[x]^k/(1 + x)^2, {x, 1, Infinity}]",
             "Integrate`LogSubstitution[Log[x]^k/(1 + x)^2, {x, 1, Infinity}]");
    check_eq("Integrate`LogSubstitution[Log[x]^k Exp[-x], {x, 1, Infinity}]",
             "Integrate`LogSubstitution[Log[x]^k/E^x, {x, 1, Infinity}]");
    check_eq("Integrate`LogSubstitution[Log[1 + x]/x^2, {x, 1, Infinity}]",
             "Integrate`LogSubstitution[Log[1 + x]/x^2, {x, 1, Infinity}]");
    /* no logarithm: nothing to remove */
    check_eq("Integrate`LogSubstitution[x^-2, {x, 1, Infinity}]",
             "Integrate`LogSubstitution[1/x^2, {x, 1, Infinity}]");
    /* a proper interval has no improper end */
    check_eq("Integrate`LogSubstitution[Log[x]^k, {x, 1, 2}]",
             "Integrate`LogSubstitution[Log[x]^k, {x, 1, 2}]");
    /* Log of a non-positive coefficient: Log[-x] is not Log[-1] + Log[x] */
    check_eq("Integrate`LogSubstitution[Log[-x]^k/x^2, {x, 1, Infinity}]",
             "Integrate`LogSubstitution[Log[-x]^k/x^2, {x, 1, Infinity}]");
}

/* -------------------------------------------------------------------------
 * The explicit entry point.
 * ---------------------------------------------------------------------- */
static void test_entry_point(void) {
    check_eq("Integrate`LogSubstitution[Log[u]^k/u^2, {u, 1, Infinity}]",
             "ConditionalExpression[Gamma[1 + k], Re[k] > -1]");
    check_eq("Integrate`LogSubstitution[Log[u]^k/u^2, {u, 1, Infinity}, "
             "Assumptions -> k > -1]", "Gamma[1 + k]");
    check_eq("Integrate`LogSubstitution[Sin[Log[x]] x, {x, 0, 1}]", "-1/5");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_issue_257);
    TEST(test_orientations);
    TEST(test_class);
    TEST(test_divergence);
    TEST(test_negative);
    TEST(test_entry_point);
    printf("All integrate_logsubst tests passed.\n");
    return 0;
}
