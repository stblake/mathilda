/* Tests for NRoots — numerical roots of a univariate polynomial equation.
 *
 * Cover: real and complex roots; complex coefficients; multiplicity (identical
 * equations); exact zero roots (trailing x^m factor); canonical ordering;
 * arbitrary precision via PrecisionGoal; degenerate equations (True/False);
 * the explicit Method settings; unevaluated forms; Protected attribute; and
 * memory hygiene.
 *
 * Roots are verified *inside* the language: either compared to a known value
 * (N[Abs[root - expected]] < tol) or substituted back into the polynomial
 * (residual ~ 0).  The disjunction  x==r1 || ... || x==rd  is indexed with
 * Part[res, k, 2] to pull out the k-th root.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

static bool lang_true(const char* input) {
    char* s = eval_str(input);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) fprintf(stderr, "  expected True: %s  =>  %s\n", input, s);
    free(s);
    return ok;
}

/* |Part[call, idx, 2] - expected| < tol */
static bool root_close(const char* call, int idx, const char* expected, double tol) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "N[Abs[Re[Part[%s,%d,2]-(%s)]]+Abs[Im[Part[%s,%d,2]-(%s)]]] < %.17g",
             call, idx, expected, call, idx, expected, tol);
    bool ok = lang_true(buf);
    if (!ok) fprintf(stderr, "  root_close FAIL: %s[[%d,2]] ~= %s\n", call, idx, expected);
    return ok;
}

#define ASSERT_ROOT(call, idx, exp, tol) \
    ASSERT_MSG(root_close((call), (idx), (exp), (tol)), \
               "%s[[%d,2]] ~= %s (tol %g)", (call), (idx), (exp), (tol))

#define ASSERT_TRUE(input) ASSERT_MSG(lang_true(input), "expected True: %s", (input))

/* ---------------------------------------------------------------------- */

static void test_real_roots(void) {
    /* x^2 - 2 == 0 : -Sqrt2 then Sqrt2 (reals ascending). */
    ASSERT_TRUE("Length[NRoots[x^2-2==0,x]] == 2");
    ASSERT_ROOT("NRoots[x^2-2==0,x]", 1, "-Sqrt[2]", 1e-10);
    ASSERT_ROOT("NRoots[x^2-2==0,x]", 2, "Sqrt[2]",  1e-10);

    /* (x-1)(x-2)(x-3) = x^3 - 6 x^2 + 11 x - 6. */
    ASSERT_TRUE("Length[NRoots[x^3-6x^2+11x-6==0,x]] == 3");
    ASSERT_ROOT("NRoots[x^3-6x^2+11x-6==0,x]", 1, "1", 1e-9);
    ASSERT_ROOT("NRoots[x^3-6x^2+11x-6==0,x]", 2, "2", 1e-9);
    ASSERT_ROOT("NRoots[x^3-6x^2+11x-6==0,x]", 3, "3", 1e-9);

    /* Linear : single bare equation (not a disjunction). */
    ASSERT_TRUE("N[Abs[Part[NRoots[2x-6==0,x],2] - 3]] < 1e-12");
}

static void test_cubic_example(void) {
    /* The documentation example: 1 + 2x + 3x^2 + 4x^3 == 0. */
    const char* C = "NRoots[1+2x+3x^2+4x^3==0,x]";
    ASSERT_TRUE("Length[NRoots[1+2x+3x^2+4x^3==0,x]] == 3");
    ASSERT_ROOT(C, 1, "-0.605829", 1e-4);
    ASSERT_ROOT(C, 2, "-0.0720854 - 0.638327 I", 1e-4);
    ASSERT_ROOT(C, 3, "-0.0720854 + 0.638327 I", 1e-4);
    /* Residual: every root substituted back gives ~0. */
    ASSERT_TRUE("N[Abs[1+2 r+3 r^2+4 r^3] /. r->Part[NRoots[1+2x+3x^2+4x^3==0,x],1,2]] < 1e-9");
    ASSERT_TRUE("N[Abs[1+2 r+3 r^2+4 r^3] /. r->Part[NRoots[1+2x+3x^2+4x^3==0,x],2,2]] < 1e-9");
}

static void test_complex_roots(void) {
    /* x^2 + 1 : -I then I. */
    ASSERT_ROOT("NRoots[x^2+1==0,x]", 1, "-I", 1e-10);
    ASSERT_ROOT("NRoots[x^2+1==0,x]", 2, "I",  1e-10);

    /* x^4 - 1 : -1, 1, -I, I (reals first). */
    ASSERT_TRUE("Length[NRoots[x^4-1==0,x]] == 4");
    ASSERT_ROOT("NRoots[x^4-1==0,x]", 1, "-1", 1e-10);
    ASSERT_ROOT("NRoots[x^4-1==0,x]", 2, "1",  1e-10);
    ASSERT_ROOT("NRoots[x^4-1==0,x]", 3, "-I", 1e-10);
    ASSERT_ROOT("NRoots[x^4-1==0,x]", 4, "I",  1e-10);

    /* x^3 - 1 : 1, then the primitive cube roots. */
    ASSERT_ROOT("NRoots[x^3-1==0,x]", 1, "1", 1e-10);
    ASSERT_ROOT("NRoots[x^3-1==0,x]", 2, "-1/2 - Sqrt[3]/2 I", 1e-9);
    ASSERT_ROOT("NRoots[x^3-1==0,x]", 3, "-1/2 + Sqrt[3]/2 I", 1e-9);
}

static void test_complex_coefficients(void) {
    /* x^2 = 3 + 4 I  ->  +-(2 + I). */
    ASSERT_TRUE("Length[NRoots[x^2-(3+4 I)==0,x]] == 2");
    ASSERT_ROOT("NRoots[x^2-(3+4 I)==0,x]", 1, "-2 - I", 1e-9);
    ASSERT_ROOT("NRoots[x^2-(3+4 I)==0,x]", 2, "2 + I",  1e-9);

    /* (x - (1+I)) (x - (2-3I)) = x^2 - (3-2I) x + (5 - I). */
    ASSERT_TRUE("N[Abs[Part[NRoots[x^2-(3-2I)x+(5-I)==0,x],1,2] - (1+I)]] < 1e-8 || "
                "N[Abs[Part[NRoots[x^2-(3-2I)x+(5-I)==0,x],2,2] - (1+I)]] < 1e-8");
}

static void test_multiplicity(void) {
    /* (x-1)^3 : three identical equations. */
    ASSERT_TRUE("Length[NRoots[(x-1)^3==0,x]] == 3");
    ASSERT_ROOT("NRoots[(x-1)^3==0,x]", 1, "1", 1e-4);
    ASSERT_ROOT("NRoots[(x-1)^3==0,x]", 3, "1", 1e-4);
    /* Identical equations print identically. */
    ASSERT_TRUE("Part[NRoots[(x-1)^3==0,x],1] == Part[NRoots[(x-1)^3==0,x],3]");

    /* x^2 - 2x + 1 = (x-1)^2. */
    ASSERT_TRUE("Length[NRoots[x^2-2x+1==0,x]] == 2");
    ASSERT_ROOT("NRoots[x^2-2x+1==0,x]", 1, "1", 1e-6);

    /* (x^2+1)^2 : -I, -I, I, I. */
    ASSERT_TRUE("Length[NRoots[(x^2+1)^2==0,x]] == 4");
    ASSERT_ROOT("NRoots[(x^2+1)^2==0,x]", 1, "-I", 1e-4);
    ASSERT_ROOT("NRoots[(x^2+1)^2==0,x]", 4, "I",  1e-4);
}

static void test_zero_roots(void) {
    /* x^3 : triple root at 0. */
    ASSERT_TRUE("Length[NRoots[x^3==0,x]] == 3");
    ASSERT_ROOT("NRoots[x^3==0,x]", 1, "0", 1e-12);
    ASSERT_ROOT("NRoots[x^3==0,x]", 3, "0", 1e-12);

    /* x^3 - x = x(x-1)(x+1). */
    ASSERT_TRUE("Length[NRoots[x^3-x==0,x]] == 3");
    ASSERT_ROOT("NRoots[x^3-x==0,x]", 1, "-1", 1e-10);
    ASSERT_ROOT("NRoots[x^3-x==0,x]", 2, "0",  1e-10);
    ASSERT_ROOT("NRoots[x^3-x==0,x]", 3, "1",  1e-10);
}

static void test_precision(void) {
    /* PrecisionGoal -> 30 : 30-digit Sqrt[2]. */
    ASSERT_TRUE("N[Abs[Part[NRoots[x^2-2==0,x,PrecisionGoal->30],2,2] - Sqrt[2]], 40] < 10^-29");
    /* High-precision cube root of 2. */
    ASSERT_TRUE("N[Abs[Part[NRoots[x^3-2==0,x,PrecisionGoal->40],1,2] - 2^(1/3)], 50] < 10^-38");
}

static void test_degenerate(void) {
    ASSERT_STR_EQ(eval_str("NRoots[1==0,x]"), "False");
    ASSERT_STR_EQ(eval_str("NRoots[1==1,x]"), "True");
    ASSERT_STR_EQ(eval_str("NRoots[2==2,x]"), "True");
}

static void test_method_aberth(void) {
    ASSERT_ROOT("NRoots[x^2-2==0,x,Method->\"Aberth\"]", 1, "-Sqrt[2]", 1e-10);
    ASSERT_ROOT("NRoots[x^2-2==0,x,Method->\"Aberth\"]", 2, "Sqrt[2]",  1e-10);
    ASSERT_ROOT("NRoots[x^3-1==0,x,Method->\"Aberth\"]", 2, "-1/2 - Sqrt[3]/2 I", 1e-9);
    /* MaxIterations is accepted. */
    ASSERT_ROOT("NRoots[x^2-2==0,x,MaxIterations->200]", 2, "Sqrt[2]", 1e-10);
}

static void test_method_companion(void) {
    /* Real coefficients: direct real QR. */
    ASSERT_ROOT("NRoots[x^2-2==0,x,Method->\"CompanionMatrix\"]", 1, "-Sqrt[2]", 1e-10);
    ASSERT_ROOT("NRoots[x^2-2==0,x,Method->\"CompanionMatrix\"]", 2, "Sqrt[2]",  1e-10);
    ASSERT_TRUE("Length[NRoots[1+2x+3x^2+4x^3==0,x,Method->\"CompanionMatrix\"]] == 3");
    ASSERT_ROOT("NRoots[x^3-6x^2+11x-6==0,x,Method->\"CompanionMatrix\"]", 2, "2", 1e-9);
    /* Multiplicity. */
    ASSERT_TRUE("Length[NRoots[(x-1)^3==0,x,Method->\"CompanionMatrix\"]] == 3");
    ASSERT_ROOT("NRoots[(x-1)^3==0,x,Method->\"CompanionMatrix\"]", 1, "1", 1e-4);

    /* Complex coefficients via the 2n real embedding. */
    ASSERT_ROOT("NRoots[x^2-(3+4 I)==0,x,Method->\"CompanionMatrix\"]", 1, "-2 - I", 1e-9);
    ASSERT_ROOT("NRoots[x^2-(3+4 I)==0,x,Method->\"CompanionMatrix\"]", 2, "2 + I",  1e-9);
    /* Complex polynomial with a real root: 1 must appear once, not twice. */
    ASSERT_TRUE("Length[NRoots[x^2-(1+I)x+I==0,x,Method->\"CompanionMatrix\"]] == 2");
    ASSERT_TRUE("(N[Abs[Part[NRoots[x^2-(1+I)x+I==0,x,Method->\"CompanionMatrix\"],1,2]-1]]<1e-8) || "
                "(N[Abs[Part[NRoots[x^2-(1+I)x+I==0,x,Method->\"CompanionMatrix\"],2,2]-1]]<1e-8)");
    /* Complex double root + simple root. */
    ASSERT_TRUE("Length[NRoots[(x-(1+I))^2 (x-2)==0,x,Method->\"CompanionMatrix\"]] == 3");
}

static void test_method_jenkinstraub(void) {
    ASSERT_ROOT("NRoots[x^2-2==0,x,Method->\"JenkinsTraub\"]", 1, "-Sqrt[2]", 1e-10);
    ASSERT_ROOT("NRoots[x^2-2==0,x,Method->\"JenkinsTraub\"]", 2, "Sqrt[2]",  1e-10);
    ASSERT_TRUE("Length[NRoots[1+2x+3x^2+4x^3==0,x,Method->\"JenkinsTraub\"]] == 3");
    ASSERT_ROOT("NRoots[1+2x+3x^2+4x^3==0,x,Method->\"JenkinsTraub\"]", 1, "-0.605829", 1e-4);
    ASSERT_ROOT("NRoots[x^3-6x^2+11x-6==0,x,Method->\"JenkinsTraub\"]", 3, "3", 1e-9);
    /* Complex roots and coefficients. */
    ASSERT_ROOT("NRoots[x^3-1==0,x,Method->\"JenkinsTraub\"]", 2, "-1/2 - Sqrt[3]/2 I", 1e-9);
    ASSERT_ROOT("NRoots[x^2-(3+4 I)==0,x,Method->\"JenkinsTraub\"]", 2, "2 + I", 1e-9);
    /* Multiplicity (found m times by deflation). */
    ASSERT_TRUE("Length[NRoots[(x-1)^3==0,x,Method->\"JenkinsTraub\"]] == 3");
    ASSERT_ROOT("NRoots[(x-1)^3==0,x,Method->\"JenkinsTraub\"]", 1, "1", 1e-4);
    /* High precision. */
    ASSERT_TRUE("N[Abs[Part[NRoots[x^2-2==0,x,Method->\"JenkinsTraub\",PrecisionGoal->30],2,2] - Sqrt[2]], 40] < 10^-29");
}

/* ---------------------------------------------------------------------- *
 *  Cross-method / cross-precision stress battery.
 *
 *  Each polynomial is solved with every Method at both machine and 25-digit
 *  precision, and the canonically-ordered roots are compared element-by-element
 *  against the known exact set.  Covers real and complex coefficients, real and
 *  complex roots, and multiplicity.
 * ---------------------------------------------------------------------- */
/* Solve once into a scratch symbol, then check the count and every root against
 * the known set element-by-element (avoids With/Table over a held body). */
static void check_roots(const char* poly, const char* expected, int deg,
                        const char* method, const char* prec, const char* tol) {
    char buf[4096];
    snprintf(buf, sizeof buf, "nrtmp = NRoots[(%s) == 0, x%s%s]", poly, method, prec);
    free(eval_str(buf));

    snprintf(buf, sizeof buf, "Length[nrtmp] == %d", deg);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "True") == 0,
               "NRoots[(%s)==0, x%s%s] count != %d", poly, method, prec, deg);
    free(s);

    for (int k = 1; k <= deg; k++) {
        snprintf(buf, sizeof buf,
            "N[Abs[Re[Part[nrtmp, %d, 2] - Part[%s, %d]]] + "
            "Abs[Im[Part[nrtmp, %d, 2] - Part[%s, %d]]], 45] < %s",
            k, expected, k, k, expected, k, tol);
        s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "True") == 0,
                   "NRoots[(%s)==0, x%s%s] root %d mismatch (=> %s)",
                   poly, method, prec, k, s);
        free(s);
    }
}

static void test_stress_all_methods(void) {
    struct { const char* poly; const char* exp; int deg; } cases[] = {
        /* real coefficients, real roots */
        { "x^2-2", "{-Sqrt[2], Sqrt[2]}", 2 },
        { "x^3-6x^2+11x-6", "{1, 2, 3}", 3 },
        { "x^2-2x+1", "{1, 1}", 2 },
        /* real coefficients, complex roots */
        { "x^2+1", "{-I, I}", 2 },
        { "x^4-1", "{-1, 1, -I, I}", 4 },
        { "x^3-1", "{1, -1/2 - Sqrt[3]/2 I, -1/2 + Sqrt[3]/2 I}", 3 },
        { "x^3-2", "{2^(1/3), -2^(1/3)/2 - 2^(1/3) Sqrt[3]/2 I, -2^(1/3)/2 + 2^(1/3) Sqrt[3]/2 I}", 3 },
        { "x^4+1", "{-1/Sqrt[2] - I/Sqrt[2], -1/Sqrt[2] + I/Sqrt[2], 1/Sqrt[2] - I/Sqrt[2], 1/Sqrt[2] + I/Sqrt[2]}", 4 },
        { "x^6-1", "{-1, 1, -1/2 - Sqrt[3]/2 I, -1/2 + Sqrt[3]/2 I, 1/2 - Sqrt[3]/2 I, 1/2 + Sqrt[3]/2 I}", 6 },
        /* real coefficients, multiplicity (exact squarefree path) */
        { "(x-1)^2 (x-3)", "{1, 1, 3}", 3 },
        { "(x^2-2)^3", "{-Sqrt[2], -Sqrt[2], -Sqrt[2], Sqrt[2], Sqrt[2], Sqrt[2]}", 6 },
        { "(x-1)^4", "{1, 1, 1, 1}", 4 },
        /* complex coefficients, distinct roots */
        { "x^2-(3+4 I)", "{-2 - I, 2 + I}", 2 },
        { "x^3-I", "{-Sqrt[3]/2 + I/2, -I, Sqrt[3]/2 + I/2}", 3 },
        { "(x-(1+I)) (x-(2-I))", "{1 + I, 2 - I}", 2 },
    };
    const char* methods[] = {
        "", ", Method->\"Aberth\"", ", Method->\"CompanionMatrix\"", ", Method->\"JenkinsTraub\""
    };
    struct { const char* opt; const char* tol; } precs[] = {
        { "", "1*10^-6" },
        { ", PrecisionGoal->25", "1*10^-20" },
    };
    int nc = (int)(sizeof(cases)/sizeof(cases[0]));
    for (int i = 0; i < nc; i++)
        for (int m = 0; m < 4; m++)
            for (int pp = 0; pp < 2; pp++)
                check_roots(cases[i].poly, cases[i].exp, cases[i].deg,
                            methods[m], precs[pp].opt, precs[pp].tol);
}

static void test_stress_high_multiplicity(void) {
    /* The reported bug: a high power must stay well-conditioned (squarefree
     * path), giving exactly the repeated roots at full precision and fast.
     * (x^2-2)^30 ⇒ 60 roots, each within 1e-25 of ±Sqrt[2] at 30 digits. */
    free(eval_str("nrbig = NRoots[(x^2-2)^30 == 0, x, PrecisionGoal -> 30]"));
    ASSERT_TRUE("Length[nrbig] == 60");
    for (int k = 1; k <= 60; k++) {
        char buf[512];
        snprintf(buf, sizeof buf,
            "N[Min[Abs[Part[nrbig,%d,2] - Sqrt[2]], Abs[Part[nrbig,%d,2] + Sqrt[2]]], 45] < 10^-25",
            k, k);
        char* s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "True") == 0, "(x^2-2)^30 root %d off ±Sqrt[2] (=> %s)", k, s);
        free(s);
    }
    /* High multiplicity at machine precision via the squarefree path. */
    check_roots("(x-2)^20", "Table[2, {20}]", 20, ", Method->\"JenkinsTraub\"", "", "1*10^-8");
    check_roots("(x^2+1)^10", "Join[Table[-I, {10}], Table[I, {10}]]", 20, ", Method->\"CompanionMatrix\"", "", "1*10^-6");
}

static void test_unevaluated(void) {
    /* Non-polynomial in x -> unevaluated. */
    ASSERT_STR_EQ(eval_str("Head[NRoots[Sin[x]==0,x]]"), "NRoots");
    /* Second argument not a symbol -> unevaluated. */
    ASSERT_STR_EQ(eval_str("Head[NRoots[x^2-2==0,5]]"), "NRoots");
    /* Unknown method -> unevaluated. */
    ASSERT_STR_EQ(eval_str("Head[NRoots[x^2-2==0,x,Method->\"Bogus\"]]"), "NRoots");
}

static void test_attributes(void) {
    ASSERT_TRUE("MemberQ[Attributes[NRoots], Protected]");
}

static void test_memory_loop(void) {
    const char* inputs[] = {
        "NRoots[1+2x+3x^2+4x^3==0,x]",
        "NRoots[x^4-1==0,x]",
        "NRoots[(x-1)^3==0,x]",
        "NRoots[x^2-(3+4 I)==0,x]",
        "NRoots[x^3-x==0,x]",
        "NRoots[x^2-2==0,x,PrecisionGoal->30]",
    };
    for (int i = 0; i < 3; i++)
        for (size_t k = 0; k < sizeof(inputs)/sizeof(inputs[0]); k++) {
            Expr* p = parse_expression(inputs[k]);
            ASSERT(p != NULL);
            Expr* v = evaluate(p);
            expr_free(p);
            expr_free(v);
        }
}

/* ---------------------------------------------------------------------- *
 *  High degree with a cancelling expansion (the adaptive-precision engine)
 * ---------------------------------------------------------------------- */

/* The monomial expansion of LaguerreL[1000, x] has |c_k x^k| up to ~1e1118
 * where |L_1000| ~ 1e856 (and ~1e470 digits of cancellation mid-spectrum):
 * every root needs its own evaluation precision.  Truth: the largest zero
 * 3943.24739484527095238972810775344564096526363934564746059856857487
 * (computed independently by Newton on the three-term recurrence at 100
 * digits), and the zero count 1000 (L_n has n simple positive zeros). */
static void test_laguerre_1000_wp50(void) {
    ASSERT_TRUE("Module[{r = x /. NSolve[LaguerreL[1000, x] == 0, x, WorkingPrecision -> 50]}, "
                "Length[r] == 1000 && Count[r, _Real] == 1000 && Min[r] > 0 && "
                "Abs[Max[r] - 3943.247394845270952389728107753445640965263639345647460598568574874867`70] "
                "< 10^-44 && Precision[Max[r]] >= 49]");
}

/* Degree-200..300 orthogonal polynomials at 30 digits: every zero real, and
 * sampled zeros bracketed to 10^-27 relative by a sign change of the
 * polynomial evaluated numerically at 90 digits (its own recurrence, not the
 * cancelling monomial expansion the root finder works on). */
static bool polished_ok(const char* fn, int n, const char* idx) {
    char buf[4096];
    snprintf(buf, sizeof buf,
        "Module[{f = %s, r}, r = Sort[x /. NSolve[f[x] == 0, x, WorkingPrecision -> 30]]; "
        "Length[r] == %d && Count[r, _Real] == %d && "
        "And @@ Table[Sign[f[SetPrecision[r[[k]] (1 - 10^-27), 90]]] "
        "Sign[f[SetPrecision[r[[k]] (1 + 10^-27), 90]]] == -1, {k, %s}]]",
        fn, n, n, idx);
    return lang_true(buf);
}

static void test_orthogonal_high_degree(void) {
    ASSERT_MSG(polished_ok("LaguerreL[200, #] &", 200, "{1, 100, 200}"), "LaguerreL[200]");
    ASSERT_MSG(polished_ok("HermiteH[300, #] &", 300, "{1, 150, 151, 300}"), "HermiteH[300]");
    ASSERT_MSG(polished_ok("LegendreP[256, #] &", 256, "{1, 128, 256}"), "LegendreP[256]");
    /* ChebyshevT zeros are known in closed form: cos((2k-1) Pi / (2n)). */
    ASSERT_TRUE("Module[{r = Sort[x /. NSolve[ChebyshevT[400, x] == 0, x, WorkingPrecision -> 30]]}, "
                "Length[r] == 400 && Max[Abs[r - Sort[N[Table[Cos[(2 k - 1) Pi/800], {k, 400}], 40]]]] < 10^-28]");
}

/* Machine precision on the same polynomials: the coefficients overflow a
 * double (L_1000) or cancel far beyond it, so the machine answer must come
 * from the escalating engine -- correct digits, never garbage. */
static void test_machine_high_degree(void) {
    ASSERT_TRUE("Module[{r = x /. NSolve[LaguerreL[1000, x] == 0, x]}, "
                "Length[r] == 1000 && Count[r, _Real] == 1000 && "
                "Abs[Max[r] - 3943.2473948452709523897] < 10^-9 && Precision[Max[r]] === MachinePrecision]");
    ASSERT_TRUE("Module[{r = Sort[List @@ NRoots[ChebyshevT[300, x] == 0, x][[All, 2]]]}, "
                "Length[r] == 300 && Max[Abs[r - Sort[N[Table[Cos[(2 k - 1) Pi/600], {k, 300}]]]]] < 10^-14]");
}

/* Wilkinson's polynomial: exact integer roots, a classical ill-conditioned
 * expansion (perturbing one coefficient by 2^-23 moves roots into the
 * complex plane), at machine precision and at 30 digits. */
static void test_wilkinson(void) {
    ASSERT_TRUE("Module[{r = Sort[x /. NSolve[Product[x - k, {k, 20}] == 0, x]]}, "
                "Length[r] == 20 && Max[Abs[r - Range[20]]] < 10^-12]");
    ASSERT_TRUE("Module[{r = Sort[x /. NSolve[Product[x - k, {k, 20}] == 0, x, WorkingPrecision -> 30]]}, "
                "Length[r] == 20 && Max[Abs[r - Range[20]]] < 10^-28]");
    /* Close rational roots k/40, degree 40. */
    ASSERT_TRUE("Module[{r = Sort[x /. NSolve[Product[40 x - k, {k, 40}] == 0, x, WorkingPrecision -> 25]]}, "
                "Length[r] == 40 && Max[Abs[r - Range[40]/40]] < 10^-23]");
}

/* Mixed real and complex roots at high degree with a cancelling expansion:
 * the real walk takes the real zeros, Aberth the rest. */
static void test_mixed_high_degree(void) {
    ASSERT_TRUE("Module[{r = x /. NSolve[(x^2 + 1) LaguerreL[60, x] == 0, x, WorkingPrecision -> 30]}, "
                "Length[r] == 62 && Count[r, _Real] == 60 && "
                "Max[Abs[Sort[Select[r, Head[#] === Complex &], Im[#1] < Im[#2] &] - {-I, I}]] < 10^-28]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^100 - 1 == 0, x]}, Length[r] == 100 && "
                "Max[Abs[r^100 - 1]] < 10^-10 && Count[r, _Real] == 2]");
}

/* An exact quadratic (machine coefficients are exact dyadic rationals) is
 * solved in closed form from the exact discriminant, without the squarefree /
 * Aberth engine: two real roots (both signs of b, b = 0), a double root, a
 * complex pair, at machine precision and at 40 digits, against the roots
 * computed at 100 digits; a root's relative error must be below the target. */
static void test_quadratic_closed_form(void) {
    ASSERT_TRUE("Module[{r = (List @@ NRoots[0.04 + 1.2 x + x^2 == 1/9, x])[[All, 2]], "
                "e = (List @@ NRoots[Rationalize[0.04, 0] + Rationalize[1.2, 0] x + x^2 == 1/9, x, "
                "PrecisionGoal -> 100])[[All, 2]]}, Max[Abs[r - e]/Abs[e]] < 2.3*^-16]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[3 x^2 - 7 x - 11 == 0, x, PrecisionGoal -> 40])[[All, 2]]}, "
                "Max[Abs[r - {(7 - Sqrt[181])/6, (7 + Sqrt[181])/6}]] < 10^-39]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^2 + 2 x + 5 == 0, x])[[All, 2]]}, "
                "Sort[r] == Sort[{-1. - 2. I, -1. + 2. I}]]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[4 x^2 - 4 x + 1 == 0, x])[[All, 2]]}, r == {0.5, 0.5}]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^2 - 2 == 0, x])[[All, 2]]}, r == {-Sqrt[2.], Sqrt[2.]}]");
    /* The exact reference root cancels 20 digits, so it is taken with N at 60
     * digits first: subtracted from a 30-digit number directly it is
     * numericalised at 30 digits (fixed precision, no significance arithmetic)
     * and the comparison measures that cancellation, not NRoots. */
    ASSERT_TRUE("Module[{r = (List @@ NRoots[10^-20 x^2 - x + 1 == 0, x, PrecisionGoal -> 30])[[All, 2]]}, "
                "Abs[Min[r] - N[(1 - Sqrt[1 - 4/10^20])/(2/10^20), 60]] < 10^-29]");
    ASSERT_TRUE("Length[NSolve[(0.5 + t 0.6 - 1)^2 + (0.1 + t 0.8 - 1)^2 == 1/9, t, Reals]] == 2");
}


/* ---------------------------------------------------------------------- */
/* Item: roots far from modulus 1.  The answer is checked against the closed
 * form, or against the 40-digit solve of the same exact (dyadic) polynomial;
 * a machine answer outside [$MinMachineNumber, $MaxMachineNumber] is the
 * 53-bit MPFR of that value, never 0. or Infinity. */
static void test_extreme_root_scales(void) {
    /* 1.*^200 x^2 - 1.*^-200: the clustering floor 1 merged +-1.*^-200 into 0. */
    ASSERT_TRUE("Module[{r = x /. NSolve[1.*^200 x^2 - 1.*^-200 == 0, x]}, "
                "Length[r] == 2 && Max[Abs[r 10^200 - {-1, 1}]] < 10^-14]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^2 - 1.*^-40 == 0, x])[[All, 2]]}, "
                "Max[Abs[r 10^20 - {-1, 1}]] < 10^-14]");
    ASSERT_TRUE("Module[{r = x /. NSolve[1.*^-300 x^2 - 1.*^300 == 0, x]}, "
                "Max[Abs[r 10^-300 - {-1, 1}]] < 10^-14]");
    /* Below DBL_MIN: a machine-precision MPFR, not 0. */
    ASSERT_TRUE("Module[{r = x /. NSolve[10^400 x - 1 == 0, x]}, "
                "Length[r] == 1 && Abs[r[[1]] 10^400 - 1] < 10^-15 && "
                "Precision[r[[1]]] === MachinePrecision]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^5 - 10^-2000 == 0, x, Reals]}, "
                "Length[r] == 1 && Abs[r[[1]] 10^400 - 1] < 10^-15]");
    /* Multi-scale: roots 1 and +-10^500 I; +-10^-600 I next to -10^600. */
    ASSERT_TRUE("Module[{r = x /. NSolve[10^-1000 x^3 + x - 1 == 0, x]}, "
                "Length[r] == 3 && Abs[r[[1]] - 1] < 10^-15 && "
                "Max[Abs[r[[2 ;; 3]] 10^-500 - {-I, I}]] < 10^-14]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^3 + 10^600 x^2 + 10^-600 == 0, x]}, "
                "Length[r] == 3 && Abs[r[[1]] 10^-600 + 1] < 10^-14 && "
                "Max[Abs[r[[2 ;; 3]] 10^600 - {-I, I}]] < 10^-14]");
    /* Wide exact and machine coefficient ranges, against 40 digits. */
    ASSERT_TRUE("Module[{p = 10^300 x^5 - 3 x^2 + 10^-300, a, b}, "
                "a = x /. NSolve[p == 0, x]; b = x /. NSolve[p == 0, x, WorkingPrecision -> 40]; "
                "Length[a] == 5 && Max[Table[Min[Abs[a[[i]] - b]]/Abs[a[[i]]], {i, 5}]] < 10^-15]");
    ASSERT_TRUE("Module[{p = -0.5346931889039572 - 6.717507412758588*^-76 x + "
                "1.8467735937138707*^126 x^2 - 5.584406768041559*^189 x^3 + "
                "1.7064185917126372*^-127 x^13, a, b}, "
                "a = x /. NSolve[p == 0, x]; "
                "b = x /. NSolve[Rationalize[p, 0] == 0, x, WorkingPrecision -> 40]; "
                "Length[a] == 13 && Max[Table[Min[Abs[a[[i]] - b]]/Abs[a[[i]]], {i, 13}]] < 10^-14]");
    /* Iterates crowded together are not roots: a cluster of six roots of
     * modulus 10^-30 among coefficients 10^0 .. 10^180. */
    ASSERT_TRUE("Module[{p = Sum[(Mod[k^3 7 + 11, 1000003] - 500000) 10^(Mod[k, 7] 30) x^k, {k, 0, 60}], a, b}, "
                "a = x /. NSolve[p == 0, x]; b = x /. NSolve[p == 0, x, WorkingPrecision -> 60]; "
                "Length[a] == 60 && Max[Table[Min[Abs[a[[i]] - b]]/Abs[a[[i]]], {i, 60}]] < 10^-15]");
    /* Negative cases: no real root at any scale. */
    ASSERT_TRUE("NSolve[1.*^200 x^2 + 1.*^-200 == 0, x, Reals] === {}");
    ASSERT_TRUE("NSolve[x^4 + 10^-800 == 0, x, Reals] === {}");
    /* A certified tiny real part of a complex root is kept. */
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^2 - 2 10^-9 x + 10^-18 + 2677 == 0, x])[[All, 2]]}, "
                "Max[Abs[Re[r] - 10^-9]] < 10^-24 && Max[Abs[Abs[Im[r]] - Sqrt[2677.]]] < 10^-12]");
}

/* Item: multiple roots.  Exact input carries exact multiplicities (the
 * squarefree decomposition), so nothing is merged that is not identical;
 * inexact input is merged by its backward error, at the cluster mean. */
static void test_multiple_roots(void) {
    ASSERT_TRUE("Module[{r = x /. NSolve[(x - 1)^20 == 0, x]}, Length[r] == 20 && Union[r] === {1.}]");
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x - 1)^20] == 0, x]}, Length[r] == 20 && Union[r] === {1.}]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[Expand[(x - 1.1)^5] == 0, x])[[All, 2]]}, "
                "Length[r] == 5 && Length[Union[r]] == 1 && Abs[r[[1]] - 11/10] < 10^-15]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[Expand[(x - 1.1)^20] == 0, x])[[All, 2]]}, "
                "Length[r] == 20 && Length[Union[r]] == 1 && Abs[r[[1]] - 11/10] < 10^-14]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[Expand[(x - 1.1)^3 (x - 2.3)^2] == 0, x])[[All, 2]]}, "
                "Length[Union[r]] == 2 && Max[Abs[r - {11/10, 11/10, 11/10, 23/10, 23/10}]] < 10^-13]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[Expand[(x^2 + 1.)^3] == 0, x])[[All, 2]]}, "
                "Length[Union[r]] == 2 && Max[Abs[r - {-I, -I, -I, I, I, I}]] < 10^-14]");
    ASSERT_TRUE("Check[Module[{r = (List @@ NRoots[Expand[(x - (1. + 2. I))^3] == 0, x])[[All, 2]]}, "
                "Length[Union[r]] == 1 && Abs[r[[1]] - (1 + 2 I)] < 10^-14], fired, NRoots::accgl]");
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x - 1/10)^4] == 0., x]}, "
                "Length[Union[r]] == 1 && Abs[r[[1]] - 1/10] < 10^-15]");
    /* 30-digit input: the mean to the input's own precision. */
    ASSERT_TRUE("Module[{r = (List @@ NRoots[N[Expand[(x - 11/10)^5], 30] == 0, x])[[All, 2]]}, "
                "Length[Union[r]] == 1 && Abs[r[[1]] - 11/10] < 10^-15]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[N[Expand[(x - 11/10)^5 (x + 3)], 30] == 0, x, "
                "PrecisionGoal -> 25])[[All, 2]]}, Length[Union[r]] == 2 && "
                "Max[Abs[r[[2 ;; 6]] - 11/10]] < 10^-20]");
    /* Negative cases: distinct roots are not merged. */
    ASSERT_TRUE("Length[Union[(List @@ NRoots[Expand[(x - 1.)(x - 1.001)] == 0, x])[[All, 2]]]] == 2");
    ASSERT_TRUE("Length[Union[(List @@ NRoots[Expand[(x - 1.)(x - 1.0000001)] == 0, x])[[All, 2]]]] == 2");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[(x - 1)^2 - 10^-20 == 0, x])[[All, 2]]}, "
                "Abs[r[[2]] - r[[1]] - 2 10^-10] < 10^-15]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^3 - 1.*^-30 == 0, x])[[All, 2]]}, "
                "Length[Union[r]] == 3 && Max[Abs[r^3 10^30 - 1]] < 10^-14]");
    /* A pseudo-cluster test never fires on a well-separated inexact root
     * set (the Wilkinson expansion at machine precision: 20 distinct). */
    ASSERT_TRUE("Length[Union[x /. NSolve[N[Expand[Product[x - k, {k, 20}]]] == 0, x]]] == 20");
}

/* Item: the double / compensated phases of the adaptive engine.  Every
 * machine root of high-degree dense polynomials (exact, machine, complex-
 * rooted) must agree with the 40-digit solve to a few ulps. */
static bool machine_matches_wp(const char* poly, int n, const char* tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
        "Module[{p = %s, a, b}, a = x /. NSolve[p == 0, x]; "
        "b = x /. NSolve[Rationalize[p, 0] == 0, x, WorkingPrecision -> 40]; "
        "Length[a] == %d && Max[Table[Min[Abs[a[[i]] - b]]/Abs[a[[i]]], {i, %d}]] < %s]",
        poly, n, n, tol);
    return lang_true(buf);
}

static void test_dense_high_degree_certified(void) {
    ASSERT_MSG(machine_matches_wp("Sum[(Mod[k 7919 + 13, 201] - 100) x^k, {k, 0, 400}]", 400, "10^-15"),
               "dense integer degree 400");
    ASSERT_MSG(machine_matches_wp("Sum[N[Mod[k 7919 + 13, 201] - 100] x^k, {k, 0, 200}]", 200, "10^-15"),
               "dense machine degree 200");
    ASSERT_MSG(machine_matches_wp("Sum[(Mod[k^2 31 + 7, 1009] - 504) 2^(Mod[k, 5] 40) x^k, {k, 0, 150}]", 150, "10^-15"),
               "dense degree 150, coefficients 2^0..2^160");
    /* The same at 30 digits: past the compensated phase, the MPFR phase. */
    ASSERT_TRUE("Module[{p = Sum[(Mod[k 7919 + 13, 201] - 100) x^k, {k, 0, 100}], a, b}, "
                "a = x /. NSolve[p == 0, x, WorkingPrecision -> 30]; "
                "b = x /. NSolve[p == 0, x, WorkingPrecision -> 60]; "
                "Length[a] == 100 && Max[Table[Min[Abs[a[[i]] - b]]/Abs[a[[i]]], {i, 100}]] < 10^-29]");
}

/* Item: a binomial a x^m + b in closed form (roots of unity times a
 * radius), exact and complex coefficients, axis roots exactly on the axis. */
static void test_binomial_closed_form(void) {
    ASSERT_TRUE("Module[{r = x /. NSolve[x^1000 - 1 == 0, x]}, Length[r] == 1000 && "
                "Count[r, _Real] == 2 && Max[Abs[r^1000 - 1]] < 10^-12 && "
                "Length[Union[Round[Arg[r] 500/Pi]]] == 1000]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^2000 - 3 == 0, x]}, Length[r] == 2000 && "
                "Max[Abs[r^2000/3 - 1]] < 10^-12 && Max[Abs[Abs[r] - 3^(1/2000)]] < 10^-15]");
    ASSERT_TRUE("(List @@ NRoots[x^6 - 64 == 0, x])[[All, 2]] == "
                "{-2., 2., -1. - Sqrt[3.] I, -1. + Sqrt[3.] I, 1. - Sqrt[3.] I, 1. + Sqrt[3.] I}");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^4 + 16 == 0, x])[[All, 2]]}, Max[Abs[r^4 + 16]] < 10^-13]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^4 - I == 0, x])[[All, 2]]}, Length[r] == 4 && Max[Abs[r^4 - I]] < 10^-14]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[2 x^3 + 54 == 0, x, PrecisionGoal -> 30])[[All, 2]]}, "
                "r[[1]] == -3 && Max[Abs[r^3 + 27]] < 10^-27]");
    ASSERT_TRUE("Module[{r = (List @@ NRoots[x^5 (x^3 - 8) == 0, x])[[All, 2]]}, "
                "Count[r, 0.] == 5 && MemberQ[r, 2.] && Length[r] == 8]");
    ASSERT_TRUE("Length[NSolve[x^999 - 1 == 0, x, Reals]] == 1");
    ASSERT_TRUE("NSolve[x^1000 + 1 == 0, x, Reals] === {}");
}

/* Sparse (lacunary) path: evaluation over the nonzero terms, per-root Newton
 * certified by disjoint inclusion discs, exponent-gcd reduction. */
#define NR_RELSTEP(p, prec) \
    "Max[Abs[(" p ") /. x -> SetPrecision[#, " prec "]]/(Abs[D[" p ", x] /. x -> SetPrecision[#, " prec "]] Abs[#]) & /@ r]"
static void test_sparse_lacunary(void) {
    /* Root count, every root a genuine root to ~1 ulp (relative Newton step
     * at 40 digits), all distinct, and the sparse path taken. */
    ASSERT_TRUE("Module[{s0 = \"SparseSolves\" /. Internal`NRootsEngineStats[], "
                "r = x /. NSolve[x^1000 + x + 1 == 0, x]}, Length[r] == 1000 && "
                NR_RELSTEP("x^1000 + x + 1", "40") " < 2^-50 && "
                "Length[Union[Round[r, 10.^-10]]] == 1000 && "
                "(\"SparseSolves\" /. Internal`NRootsEngineStats[]) > s0]");
    /* Trinomials of high degree. */
    ASSERT_TRUE("Module[{r = x /. NSolve[x^2000 + 7 x^999 + 3 == 0, x]}, Length[r] == 2000 && "
                NR_RELSTEP("x^2000 + 7 x^999 + 3", "40") " < 2^-50 && "
                "Length[Union[Round[r, 10.^-10]]] == 2000]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^10000 + x^37 - 2 == 0, x]}, Length[r] == 10000 && "
                NR_RELSTEP("x^10000 + x^37 - 2", "30") " < 2^-50 && "
                "Length[Union[Round[r, 10.^-9]]] == 10000]");
    /* Against an independent 50-digit solve (each machine root within 2 ulp
     * of a 50-digit root). */
    ASSERT_TRUE("Module[{a = x /. NSolve[x^300 - 5 x^7 + 3 x^2 - 1 == 0, x], "
                "b = x /. NSolve[x^300 - 5 x^7 + 3 x^2 - 1 == 0, x, WorkingPrecision -> 50]}, "
                "Length[a] == 300 && Precision[b] >= 49 && "
                "Max[Table[Min[Abs[SetPrecision[a[[i]], 50] - b]]/Abs[a[[i]]], {i, 300}]] < 2^-51]");
    /* WorkingPrecision 30 against 50. */
    ASSERT_TRUE("Module[{a = x /. NSolve[x^400 + 7 x^199 + 3 == 0, x, WorkingPrecision -> 30], "
                "b = x /. NSolve[x^400 + 7 x^199 + 3 == 0, x, WorkingPrecision -> 50]}, "
                "Length[a] == 400 && Precision[a] >= 29 && "
                "Max[Table[Min[Abs[a[[i]] - b]]/Abs[a[[i]]], {i, 400}]] < 10^-29]");
    /* Machine coefficients and a huge spread of coefficient magnitudes. */
    ASSERT_TRUE("Module[{r = x /. NSolve[x^2000 + 1.5 x^999 - 0.25 == 0, x]}, Length[r] == 2000 && "
                NR_RELSTEP("x^2000 + 3/2 x^999 - 1/4", "40") " < 2^-50]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^800 + 10^200 x^3 + 1 == 0, x]}, Length[r] == 800 && "
                NR_RELSTEP("x^800 + 10^200 x^3 + 1", "260") " < 2^-50 && "
                "Length[Union[Transpose[{Round[Log[Abs[r]], 10.^-8], Round[Arg[r], 10.^-9]}]]] == 800]");
    /* Same roots with the path forced each way. */
    ASSERT_TRUE("Module[{a, b}, Internal`SetNRootsEvaluationPath[\"Dense\"]; "
                "a = x /. NSolve[x^600 - x^599 - 1 == 0, x]; "
                "Internal`SetNRootsEvaluationPath[\"Sparse\"]; "
                "b = x /. NSolve[x^600 - x^599 - 1 == 0, x]; "
                "Internal`SetNRootsEvaluationPath[Automatic]; "
                "Length[a] == 600 && Max[Abs[a - b]/Abs[a]] < 2^-50]");
}

/* Dense input keeps the dense path; edge cases of the sparse one. */
static void test_sparse_edges(void) {
    ASSERT_TRUE("Module[{s = Internal`NRootsEngineStats[], t}, "
                "NSolve[Sum[(Mod[7 k^2 + 3, 19] - 9) x^k, {k, 0, 200}] == 0, x]; "
                "t = Internal`NRootsEngineStats[]; "
                "(\"DenseSolves\" /. t) > (\"DenseSolves\" /. s) && "
                "(\"SparseSolves\" /. t) == (\"SparseSolves\" /. s)]");
    /* Multiple roots: every root of x^500 - 1 twice (squarefree split). */
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x^500 - 1)^2] == 0, x]}, Length[r] == 1000 && "
                "Length[Union[r]] == 500 && Max[Abs[r^500 - 1]] < 10^-12]");
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x^300 + x + 1)^2] == 0, x]}, Length[r] == 600 && "
                "Length[Union[r]] == 300 && " NR_RELSTEP("x^300 + x + 1", "40") " < 2^-50]");
    /* Zero constant term: the roots at 0, the rest solved sparse. */
    ASSERT_TRUE("Module[{r = x /. NSolve[x^5 (x^700 + x^3 + 2) == 0, x]}, Length[r] == 705 && "
                "Count[r, 0 | 0.] == 5 && Module[{q = DeleteCases[r, 0 | 0.]}, "
                "Max[Abs[(x^700 + x^3 + 2 /. x -> SetPrecision[#, 40])]/(Abs[700 x^699 + 3 x^2 /. x -> SetPrecision[#, 40]] Abs[#]) & /@ q] < 2^-50]]");
    /* Every exponent even (gcd 200): solved as a quintic in x^200;
     * conjugate pairs exact for the real polynomial. */
    ASSERT_TRUE("Module[{g = \"ExponentGCDReductions\" /. Internal`NRootsEngineStats[], "
                "r = x /. NSolve[x^1000 + 3 x^400 - 2 == 0, x]}, Length[r] == 1000 && "
                NR_RELSTEP("x^1000 + 3 x^400 - 2", "40") " < 2^-50 && "
                "Sort[Select[r, Im[#] > 0 &]] == Sort[Conjugate[Select[r, Im[#] < 0 &]]] && "
                "(\"ExponentGCDReductions\" /. Internal`NRootsEngineStats[]) > g]");
    ASSERT_TRUE("Module[{r = x /. NSolve[x^5000 - 3 x^2500 + 1 == 0, x, WorkingPrecision -> 30]}, "
                "Length[r] == 5000 && Precision[r] >= 29 && "
                "Max[Abs[r^5000 - 3 r^2500 + 1]/(Abs[5000 r^4999 - 7500 r^2499] Abs[r])] < 10^-29]");
    /* No real root (x^1000 + x + 1 > 0 on the reals). */
    ASSERT_TRUE("NSolve[x^1000 + x + 1 == 0, x, Reals] === {}");
    ASSERT_TRUE("Length[NSolve[x^1001 + x + 1 == 0, x, Reals]] == 1");
}

/* Complex coefficients through the adaptive engine (complex double,
 * double-double and MPFR phases), against independent 60-digit solves. */
#define NR_VS60(p, n, opts, tol) \
    "Module[{a = x /. NSolve[" p " == 0, x" opts "], b = x /. NSolve[" p " == 0, x, WorkingPrecision -> 60]}, " \
    "Length[a] == Exponent[" p ", x] && Length[a] >= " n " - 1 && Max[Table[If[a[[i]] == 0, 0, Min[Abs[SetPrecision[a[[i]], 60] - b]]/Abs[a[[i]]]], {i, Length[a]}]] < " tol "]"
static void test_complex_adaptive(void) {
    /* Dense Gaussian-integer coefficients, degrees 10 and 200: 2 ulp. */
    ASSERT_TRUE(NR_VS60("Sum[(Mod[7 k^2 + 3, 19] - 9 + I (Mod[5 k^3 + 1, 17] - 8)) x^k, {k, 0, 10}]", "10", "", "2^-51"));
    ASSERT_TRUE(NR_VS60("Sum[(Mod[7 k^2 + 3, 19] - 9 + I (Mod[5 k^3 + 1, 17] - 8)) x^k, {k, 0, 200}]", "200", "", "2^-51"));
    /* The complex path was the LAPACK companion matrix: now the engine's. */
    ASSERT_TRUE("Module[{s = Internal`NRootsEngineStats[]}, "
                "NSolve[Sum[(Mod[7 k^2 + 3, 19] - 9 + I (Mod[5 k^3 + 1, 17] - 8)) x^k, {k, 0, 60}] == 0, x]; "
                "(\"DenseSolves\" /. Internal`NRootsEngineStats[]) > (\"DenseSolves\" /. s)]");
    /* Rational complex parts, Wilkinson-type imaginary shifts, a huge spread. */
    ASSERT_TRUE(NR_VS60("Sum[(1/(k + 1) + I k/7) x^k, {k, 0, 30}]", "30", "", "2^-51"));
    ASSERT_TRUE(NR_VS60("Expand[Product[x - k I, {k, 1, 15}]]", "15", "", "2^-50"));
    ASSERT_TRUE(NR_VS60("x^50 + (10^100 + I) x^3 + I 10^-50", "50", "", "2^-51"));
    /* Machine and 40-digit complex coefficients (solved at their exact value). */
    ASSERT_TRUE(NR_VS60("Sum[(N[Sin[k]] + I N[Cos[3 k]]) x^k, {k, 0, 60}]", "60", "", "2^-50"));
    ASSERT_TRUE(NR_VS60("Sum[(N[Sin[k], 40] + I N[Cos[3 k], 40]) x^k, {k, 0, 40}]", "40", "", "2^-50"));
    /* WorkingPrecision 30 / 50. */
    ASSERT_TRUE(NR_VS60("Sum[(Mod[7 k^2 + 3, 19] - 9 + I (Mod[5 k^3 + 1, 17] - 8)) x^k, {k, 0, 60}]", "60",
                        ", WorkingPrecision -> 30", "10^-29"));
    ASSERT_TRUE(NR_VS60("Sum[(Mod[7 k^2 + 3, 19] - 9 + I (Mod[5 k^3 + 1, 17] - 8)) x^k, {k, 0, 40}]", "40",
                        ", WorkingPrecision -> 50", "10^-49"));
    /* Lacunary complex: the sparse path. */
    ASSERT_TRUE("Module[{r = x /. NSolve[x^2000 + I x + 1 == 0, x]}, Length[r] == 2000 && "
                NR_RELSTEP("x^2000 + I x + 1", "40") " < 2^-50 && Length[Union[Round[r, 10.^-10]]] == 2000]");
}

/* Edge cases of complex input: zero imaginary parts, real up to a unit,
 * purely imaginary, a zero constant term, multiple roots, inexact clusters. */
static void test_complex_edges(void) {
    /* Purely imaginary coefficients and (1 + 2 I) times a real polynomial:
     * the real path's roots, conjugate pairs exactly conjugate. */
    ASSERT_TRUE("(x /. NSolve[I x^3 + 2 I == 0, x]) == (x /. NSolve[x^3 + 2 == 0, x])");
    ASSERT_TRUE("Module[{r = x /. NSolve[(1 + 2 I) (x^5 - 3 x + 1) == 0, x]}, "
                "r == (x /. NSolve[x^5 - 3 x + 1 == 0, x]) && "
                "Sort[Select[r, Im[#] > 0 &]] == Sort[Conjugate[Select[r, Im[#] < 0 &]]]]");
    ASSERT_TRUE("(x /. NSolve[(1. + 0. I) x^4 - (2. + 0. I) == 0, x]) == (x /. NSolve[x^4 - 2. == 0, x])");
    /* A zero constant term: the root 0, the rest from the engine. */
    ASSERT_TRUE("Module[{r = x /. NSolve[x^3 (x^40 + I x + 2) == 0, x]}, Length[r] == 43 && "
                "Count[r, _?(# == 0 &)] == 3 && Module[{q = Select[r, # != 0 &]}, "
                "Max[Abs[(x^40 + I x + 2 /. x -> SetPrecision[#, 40])]/(Abs[40 x^39 + I /. x -> SetPrecision[#, 40]] Abs[#]) & /@ q] < 2^-50]]");
    /* Multiple complex roots of exact input: squarefree factors over Q(i),
     * identical copies. */
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x - I)^3 (x + 2 - I)^2 (x - 5)] == 0, x]}, "
                "Length[r] == 6 && Count[r, _?(Abs[# - I] < 10^-15 &)] == 3 && "
                "Count[r, _?(Abs[# + 2 - I] < 10^-15 &)] == 2]");
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x^20 + I x + 1)^2 (x - 3 I)^3] == 0, x]}, "
                "Length[r] == 43 && Length[Union[r]] == 21]");
    /* An inexact cluster: the 4-fold root at its mean. */
    ASSERT_TRUE("Module[{r = x /. NSolve[Expand[(x - (1.1 + 0.5 I))^4] == 0, x]}, "
                "Length[r] == 4 && Length[Union[r]] == 1 && Abs[r[[1]] - (1.1 + 0.5 I)] < 10^-14]");
    /* Linear and quadratic complex input. */
    ASSERT_TRUE("Abs[(x /. NSolve[(2 + I) x - (1 + 3 I) == 0, x])[[1]] - (1 + I)] < 10^-15");
    ASSERT_TRUE("Max[Abs[Sort[x /. NSolve[x^2 + I == 0, x]] - Sort[{(1 - I)/Sqrt[2], -(1 - I)/Sqrt[2]}]]] < 10^-15");
}

/* TimeConstrained / MemoryConstrained reach every engine loop: the call
 * returns $Aborted promptly (wall time bounded), and the engine is usable
 * afterwards (the stop flag is reset per call). */
static void test_time_constrained(void) {
    /* Dense degree 20000 at 60 digits (the adaptive MPFR phases). */
    ASSERT_TRUE("Module[{p = Sum[(Mod[7 k^2 + 3, 19] - 9) x^k, {k, 0, 20000}], r}, "
                "r = AbsoluteTiming[TimeConstrained[NRoots[p == 0, x, PrecisionGoal -> 60], 0.2]]; "
                "r[[2]] === $Aborted && r[[1]] < 1.5]");
    /* Hard sparse (per-root Newton), complex (Gaussian path), Jenkins-Traub
     * and the fixed-precision fallback for root radii far apart. */
    ASSERT_TRUE("Module[{r = AbsoluteTiming[TimeConstrained[NRoots[x^20000 + 3 x^7919 - x^13 + 2 == 0, x, "
                "PrecisionGoal -> 60], 0.2]]}, r[[2]] === $Aborted && r[[1]] < 1.5]");
    ASSERT_TRUE("Module[{r = AbsoluteTiming[TimeConstrained[NRoots[Sum[(Mod[7 k^2 + 3, 19] - 9 + "
                "I (Mod[5 k^3 + 1, 17] - 8)) x^k, {k, 0, 3000}] == 0, x, PrecisionGoal -> 60], 0.2]]}, "
                "r[[2]] === $Aborted && r[[1]] < 1.5]");
    ASSERT_TRUE("Module[{r = AbsoluteTiming[TimeConstrained[NRoots[Sum[(Mod[7 k^2 + 3, 19] - 9) x^k, "
                "{k, 0, 3000}] == 0, x, Method -> \"JenkinsTraub\", PrecisionGoal -> 40], 0.2]]}, "
                "r[[2]] === $Aborted && r[[1]] < 1.5]");
    ASSERT_TRUE("Module[{r = AbsoluteTiming[TimeConstrained[NRoots[10^-1000 x^3000 + x^2 + "
                "Sum[(Mod[7 k^2 + 3, 19] - 9) x^k, {k, 0, 3000}] - 1 == 0, x, PrecisionGoal -> 40], 0.3]]}, "
                "r[[2]] === $Aborted && r[[1]] < 1.6]");
    ASSERT_TRUE("MemoryConstrained[NRoots[Sum[(Mod[7 k^2 + 3, 19] - 9) x^k, {k, 0, 20000}] == 0, x, "
                "PrecisionGoal -> 60], 10^6] === $Aborted");
    /* The next call runs normally. */
    ASSERT_TRUE("Length[NRoots[x^1000 + x + 1 == 0, x]] == 1000");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_real_roots);
    TEST(test_quadratic_closed_form);
    TEST(test_cubic_example);
    TEST(test_complex_roots);
    TEST(test_complex_coefficients);
    TEST(test_multiplicity);
    TEST(test_zero_roots);
    TEST(test_precision);
    TEST(test_degenerate);
    TEST(test_method_aberth);
    TEST(test_method_companion);
    TEST(test_method_jenkinstraub);
    TEST(test_stress_all_methods);
    TEST(test_stress_high_multiplicity);
    TEST(test_unevaluated);
    TEST(test_attributes);
    TEST(test_memory_loop);
    TEST(test_laguerre_1000_wp50);
    TEST(test_orthogonal_high_degree);
    TEST(test_machine_high_degree);
    TEST(test_wilkinson);
    TEST(test_mixed_high_degree);
    TEST(test_extreme_root_scales);
    TEST(test_multiple_roots);
    TEST(test_dense_high_degree_certified);
    TEST(test_binomial_closed_form);
    TEST(test_sparse_lacunary);
    TEST(test_sparse_edges);
    TEST(test_complex_adaptive);
    TEST(test_complex_edges);
    TEST(test_time_constrained);

    printf("All nroots_tests passed.\n");
    return 0;
}
