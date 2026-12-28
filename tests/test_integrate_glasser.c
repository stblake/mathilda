/* test_integrate_glasser.c
 *
 * Tests for Glasser's Master Theorem as a whole-line definite-integration stage
 * (src/calculus/integrate_glasser.c):
 *   Integrate[f, {x, -Infinity, Infinity}]                       (auto-dispatch)
 *   Integrate[f, {x, -Infinity, Infinity}, Method -> "Glasser"]  (strict)
 *   Integrate`Glasser[f, {x, -Infinity, Infinity}]               (entry point)
 *
 * and for the rule that Integrate::nonelem -- a statement about
 * ANTIDERIVATIVES -- is never emitted by a definite integral, while the
 * indefinite integral keeps it.
 *
 * Every closed form is cross-checked numerically.  The rational / exponential
 * members by NIntegrate on the two half-lines.  The Tan / Cot members have
 * infinitely many poles, so their integral is a sum over periods: on period k
 * of x + c Tan[x] put x = k Pi + ArcTan[t] (dx = dt/(1 + t^2)), which turns
 * the period into a smooth whole-line integral in t, split at the root
 * t = -k Pi/c of u = 0 where the integrand peaks; the partial sums over
 * |k| <= n miss O(1/n) and are extrapolated (Richardson, n = 20, 40, 80).
 */

#define _POSIX_C_SOURCE 200809L   /* dup, fileno */
#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static Expr* run(const char* input) {
    Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "FAIL (parse): %s\n", input); exit(1); }
    Expr* r = evaluate(p);
    expr_free(p);
    return r;
}

static void check_eq(const char* input, const char* expected) {
    Expr* r = run(input);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(r);
}

static void check_true(const char* input) { check_eq(input, "True"); }

/* `input` evaluates to an expression whose head is Integrate (or the entry
 * point), i.e. the stage declined and the call stayed unevaluated. */
static void check_unevaluated(const char* input) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "MatchQ[Hold[Evaluate[%s]], Hold[(Integrate | Integrate`Glasser)[__]]]", input);
    check_true(buf);
}

/* Evaluate `input` with stderr captured; return whether `needle` appeared. */
static int stderr_contains(const char* input, const char* needle) {
    fflush(stderr);
    int saved = dup(fileno(stderr));
    if (saved == -1) { fprintf(stderr, "FAIL: dup\n"); exit(1); }
    FILE* cap = tmpfile();
    if (!cap) { fprintf(stderr, "FAIL: tmpfile\n"); exit(1); }
    dup2(fileno(cap), fileno(stderr));
    Expr* r = run(input);
    expr_free(r);
    fflush(stderr);
    dup2(saved, fileno(stderr));
    close(saved);
    rewind(cap);
    char buf[16384];
    size_t n = fread(buf, 1, sizeof(buf) - 1, cap);
    buf[n] = '\0';
    fclose(cap);
    return strstr(buf, needle) != NULL;
}

static void check_prints(const char* input, const char* needle, int want) {
    int got = stderr_contains(input, needle);
    if (got != want)
        fprintf(stderr, "FAIL: %s\n  expected stderr %s \"%s\"\n", input,
                want ? "to contain" : "NOT to contain", needle);
    ASSERT(got == want);
}

/* Numeric helpers, defined once in the session. */
static void define_numeric_helpers(void) {
    Expr* r = run(
        "(glNLine[f_] := NIntegrate[f, {x, -Infinity, 0}] + NIntegrate[f, {x, 0, Infinity}];"
        /* period k of u = x + c Tan[x] + s (s an x-free shift), x = k Pi + o + ArcTan[t]:
         * F[k Pi + o + ArcTan[t] + c t + s]/(1 + t^2), split at the peak */
        " glPer[F_, c_, o_, s_, k_] := With[{t0 = -(k Pi + o + s)/c},"
        "   NIntegrate[F[k Pi + o + ArcTan[t] + c t + s]/(1 + t^2), {t, -Infinity, t0}] +"
        "   NIntegrate[F[k Pi + o + ArcTan[t] + c t + s]/(1 + t^2), {t, t0, Infinity}]];"
        " glSum[F_, c_, o_, s_, n_] := Sum[glPer[F, c, o, s, k], {k, -n, n}];"
        " glRich[F_, c_, o_, s_] := With[{a = glSum[F, c, o, s, 20], b = glSum[F, c, o, s, 40],"
        "   d = glSum[F, c, o, s, 80]}, (8 d - 6 b + a)/3]; Null)");
    expr_free(r);
}

/* ------------------------------------------------------------------------ */

/* The reported integral: x + Tan[x] = x - Sum 1/(x - (k + 1/2) Pi). */
static void test_user_example(void) {
    check_eq("Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]", "Pi");
    /* numerically: Sum over periods, extrapolated */
    check_true("Abs[glRich[1/(1 + #^2) &, 1, 0, 0] - N[Pi]] < 10^-4");
    /* no message, and Check does not fail it */
    check_eq("Check[Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}], failed]", "Pi");
}

/* Finitely many poles (Glasser's original theorem). */
static void test_rational_shifts(void) {
    check_eq("Integrate[1/(1 + (x - 1/x)^2), {x, -Infinity, Infinity}]", "Pi");
    check_true("Abs[glNLine[1/(1 + (x - 1/x)^2)] - N[Pi]] < 10^-6");

    check_eq("Integrate[Exp[-(x - 1/x)^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]");
    check_true("Abs[glNLine[Exp[-(x - 1/x)^2]] - N[Sqrt[Pi]]] < 10^-6");

    /* several pole terms, F with a double pole at +-I */
    check_eq("Integrate[1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, {x, -Infinity, Infinity}]",
             "1/2 Pi");
    check_true("Abs[NIntegrate[1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, {x, -Infinity, -3}] + "
               "NIntegrate[1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, {x, -3, 1}] + "
               "NIntegrate[1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, {x, 1, Infinity}] - N[Pi/2]] < 10^-6");

    /* three poles, F = 1/(4 + y^2): Pi/2 */
    check_eq("Integrate[1/(4 + (x - 1/(x + 1) - 1/(2 x) - 3/(x - 5))^2), {x, -Infinity, Infinity}]",
             "1/2 Pi");

    /* a shifted u = x - a - ...: the shift is absorbed */
    check_eq("Integrate[Exp[-(x - 3 - 2/(x - 1))^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]");
    check_true("Abs[NIntegrate[Exp[-(x - 3 - 2/(x - 1))^2], {x, -Infinity, 1}] + "
               "NIntegrate[Exp[-(x - 3 - 2/(x - 1))^2], {x, 1, Infinity}] - N[Sqrt[Pi]]] < 10^-6");
    check_eq("Integrate[1/(1 + (x + 1 - 1/x)^2)^2, {x, -Infinity, Infinity}]", "1/2 Pi");

    /* a linear coefficient k != 1: the value is divided by |k| */
    check_eq("Integrate[1/(1 + (2 x + 1 - 1/x)^2), {x, -Infinity, Infinity}]", "1/2 Pi");
    check_true("Abs[glNLine[1/(1 + (2 x + 1 - 1/x)^2)] - N[Pi/2]] < 10^-6");
    /* k < 0 with residues of the opposite sign: -u is of Glasser's form */
    check_eq("Integrate[Exp[-(1/x - 3 x)^2], {x, -Infinity, Infinity}]", "1/3 Sqrt[Pi]");
    check_true("Abs[glNLine[Exp[-(1/x - 3 x)^2]] - N[Sqrt[Pi]/3]] < 10^-6");

    /* poles written over a common denominator: x - 2x/(x^2 - 2) has residues
     * -1 at +-Sqrt[2] (an irreducible quadratic over Q, two real roots) */
    check_eq("Integrate[1/(1 + (x - 2 x/(x^2 - 2))^2), {x, -Infinity, Infinity}]", "Pi");
    check_true("Abs[NIntegrate[1/(1 + (x - 2 x/(x^2 - 2))^2), {x, -Infinity, -Sqrt[2]}] + "
               "NIntegrate[1/(1 + (x - 2 x/(x^2 - 2))^2), {x, -Sqrt[2], 0}] + "
               "NIntegrate[1/(1 + (x - 2 x/(x^2 - 2))^2), {x, 0, Sqrt[2]}] + "
               "NIntegrate[1/(1 + (x - 2 x/(x^2 - 2))^2), {x, Sqrt[2], Infinity}] - N[Pi]] < 10^-6");
    check_eq("Integrate[Exp[-((x^2 - 1)/x)^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]");

    /* a parameter, signed by the assumptions */
    check_eq("Integrate[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}, Assumptions -> a > 0]", "Pi");
    check_true("Abs[glNLine[1/(1 + (x - (1/8)/x)^2)] - N[Pi]] < 10^-6");
    check_eq("Integrate[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}, Assumptions -> a > 0, "
             "Method -> \"Glasser\"]", "Pi");
}

/* Infinitely many poles: c Tan[w x + d] has residue -c/w, e Cot[v x + g] has
 * residue e/v, and each must be of the sign opposite to the coefficient of x. */
static void test_trig_shifts(void) {
    check_eq("Integrate[Exp[-(x + Tan[x])^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]");
    check_true("Abs[glRich[Exp[-#^2] &, 1, 0, 0] - N[Sqrt[Pi]]] < 10^-4");

    check_eq("Integrate[1/(1 + (x + 3 Tan[x])^2), {x, -Infinity, Infinity}]", "Pi");
    check_true("Abs[glRich[1/(1 + #^2) &, 3, 0, 0] - N[Pi]] < 10^-3");

    /* x - Cot[x] = (x - Pi/2) + Tan[x - Pi/2] + Pi/2: periods offset by Pi/2 */
    check_eq("Integrate[1/(1 + (x - Cot[x])^2), {x, -Infinity, Infinity}]", "Pi");
    check_true("Abs[glRich[1/(1 + #^2) &, 1, Pi/2, 0] - N[Pi]] < 10^-4");
    check_eq("Integrate[Exp[-(x - 2 Cot[x])^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]");

    /* a shift and a frequency */
    check_eq("Integrate[1/(1 + (x + Tan[x] - 1)^2), {x, -Infinity, Infinity}]", "Pi");
    check_true("Abs[glRich[1/(1 + #^2) &, 1, 0, -1] - N[Pi]] < 10^-4");
    check_eq("Integrate[1/(1 + (x + Tan[2 x + 1])^2), {x, -Infinity, Infinity}]", "Pi");
    check_eq("Integrate[1/(1 + (x - Cot[x/3])^2), {x, -Infinity, Infinity}]", "Pi");
    /* Tan with a negative frequency and a negative coefficient: residue -c/w = -1 */
    check_eq("Integrate[1/(1 + (x - Tan[-x])^2), {x, -Infinity, Infinity}]", "Pi");

    /* mixed: rational poles and a Tan, all residues negative */
    check_eq("Integrate[1/(1 + (x + Tan[x] - 1/x)^2), {x, -Infinity, Infinity}]", "Pi");
    /* k = 2 with a Tan: Pi/2 */
    check_eq("Integrate[1/(1 + (2 x + Tan[x])^2), {x, -Infinity, Infinity}]", "1/2 Pi");

    /* the explicit entry point and the pinned method */
    check_eq("Integrate`Glasser[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]", "Pi");
    check_eq("Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}, Method -> \"Glasser\"]",
             "Pi");
}

/* The conditions are not met: the stage declines, silently. */
static void test_declines(void) {
    /* wrong sign of the residues */
    check_unevaluated("Integrate`Glasser[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + (x + Cot[x])^2), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + (x + 1/x)^2), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Exp[-(x - 1/x + 1/(x - 2))^2], {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + (x + Tan[x] + 1/x)^2), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + (-x + Tan[x])^2), {x, -Infinity, Infinity}]");
    /* x + 1/x is not Glasser's form, but the residue method still answers it */
    check_eq("Integrate[1/(1 + (x + 1/x)^2), {x, -Infinity, Infinity}]", "Pi/Sqrt[5]");
    /* complex shift, complex pole, no real roots of a quadratic, a double pole */
    check_unevaluated("Integrate`Glasser[Exp[-(x + I - 1/x)^2], {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Exp[-(x - 1/(x - I))^2], {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Exp[-(x - 1/(x^2 + 1))^2], {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Exp[-(x - 1/x^2)^2], {x, -Infinity, Infinity}]");
    /* a parameter of unknown sign */
    check_unevaluated("Integrate`Glasser[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}, "
                      "Assumptions -> a < 0]");
    /* no linear term, or no pole term */
    check_unevaluated("Integrate`Glasser[Exp[-(1/x)^2], {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Exp[-(x^2 - 1/x)^2], {x, -Infinity, Infinity}]");
    /* finite or half-line ranges */
    check_unevaluated("Integrate`Glasser[1/(1 + (x - 1/x)^2), {x, 0, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + (x + Tan[x])^2), {x, -1, 1}]");
    /* x also outside u */
    check_unevaluated("Integrate`Glasser[x/(1 + (x - 1/x)^2)^2, {x, -Infinity, Infinity}]");
    /* F not absolutely integrable: divergent, and conditionally convergent */
    check_unevaluated("Integrate`Glasser[1/(x - 1/x), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[1/(1 + Abs[x - 1/x]), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Sin[x - 1/x]/(x - 1/x), {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate`Glasser[Sin[x + Tan[x]]/(x + Tan[x]), {x, -Infinity, Infinity}]");
    /* the automatic cascade leaves the wrong-sign integral alone, silently */
    check_unevaluated("Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]");
    check_eq("Check[Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}], failed] === "
             "Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]", "True");
    check_prints("Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]", "::", 0);
    check_prints("Integrate`Glasser[Sin[x - 1/x]/(x - 1/x), {x, -Infinity, Infinity}]", "::", 0);
}

/* Integrate::nonelem is about antiderivatives: never from a definite call. */
static void test_definite_never_nonelem(void) {
    check_prints("Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]", "nonelem", 0);
    check_prints("Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]", "nonelem", 0);
    check_prints("Integrate[1/(1 + (x - Tan[x])^2), {x, 0, 1}]", "nonelem", 0);
    check_prints("Integrate[x^x, {x, 1, 2}]", "nonelem", 0);
    check_prints("Integrate[x^x, {x, 0, Infinity}]", "nonelem", 0);
    /* (Exp[x^3]: Exp[x^2] Sin[x] has an Erfi antiderivative since issue #270) */
    check_prints("Integrate[Exp[x^3] Sin[x], {x, a, b}]", "nonelem", 0);
    check_prints("Integrate[Sin[x - 1/x]/(x - 1/x), {x, -Infinity, Infinity}]", "::", 0);
    check_prints("Integrate[1/Sqrt[x^3 + 1], {x, 0, 1}, Method -> \"Trager\"]", "nonelem", 0);
    check_prints("Integrate[Exp[x^3] Sin[x], {x, 0, 1}, Method -> \"Bronstein\"]", "nonelem", 0);
    check_prints("Integrate[Exp[x^3] Sin[x], {x, 0, 1}, Method -> \"RischTranscendental\"]",
                 "nonelem", 0);
    check_prints("Integrate[Exp[x^3] Sin[x], {x, 0, 1}, Method -> \"ParallelMixedTower\"]",
                 "nonelem", 0);
    /* a multiple integral and a complex line */
    check_prints("Integrate[x^x y, {x, 1, 2}, {y, 0, 1}]", "nonelem", 0);
    check_prints("Integrate[Exp[x^3] Sin[x], {x, 0, 1 + I}]", "nonelem", 0);
    /* Check sees nothing to fail */
    check_true("Check[Integrate[x^x, {x, 1, 2}], failed] === Integrate[x^x, {x, 1, 2}]");
    check_true("Check[Integrate[1/Sqrt[x^3 + 1], {x, 0, 1}, Method -> \"Trager\"], failed] =!= failed");

    /* the indefinite integral keeps its message, Check and Quiet unchanged */
    check_prints("Integrate[x^x, x]", "Integrate::nonelem", 1);
    check_prints("Integrate[Exp[x^3] Sin[x], x]", "Integrate::nonelem", 1);
    check_prints("Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\"]", "Integrate::nonelem", 1);
    check_prints("Integrate[1/(1 + (x + Tan[x])^2), x]", "Integrate::nonelem", 1);
    check_prints("Quiet[Integrate[x^x, x]]", "nonelem", 0);
    check_eq("Check[Integrate[x^x, x], failed]", "failed");
    /* an indefinite integral after a definite one still speaks (no state
     * stranded by the definite call) */
    check_prints("Integrate[x^x, {x, 1, 2}]; Integrate[x^x, x]", "Integrate::nonelem", 1);
    /* ...even in the same command, where the definite call's Newton-Leibniz
     * probe recorded the failure in the per-command memo (a silent record) */
    check_prints("{Integrate[Exp[x^3] Cos[2 x], {x, 0, 1}], Integrate[Exp[x^3] Cos[2 x], x]}",
                 "Integrate::nonelem", 1);
}

int main(void) {
    symtab_init();
    core_init();
    define_numeric_helpers();

    TEST(test_user_example);
    TEST(test_rational_shifts);
    TEST(test_trig_shifts);
    TEST(test_declines);
    TEST(test_definite_never_nonelem);

    printf("All integrate_glasser tests passed.\n");
    return 0;
}
