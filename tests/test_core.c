#include "core.h"
#include "expr.h"
#include "symtab.h"
#include "eval.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include "print.h"
#include "parse.h"

void test_numericq(void) {
    assert_eval_eq("NumericQ[3]", "True", 0);
    assert_eval_eq("NumericQ[3.14]", "True", 0);
    assert_eval_eq("NumericQ[Pi]", "True", 0);
    assert_eval_eq("NumericQ[E]", "True", 0);
    assert_eval_eq("NumericQ[I]", "True", 0);
    /* An infinity is not a number (audit NumericQ#1). */
    assert_eval_eq("NumericQ[Infinity]", "False", 0);
    assert_eval_eq("NumericQ[x]", "False", 0);
    assert_eval_eq("NumericQ[Sin[Sqrt[2]]]", "True", 0);
    assert_eval_eq("NumericQ[Sin[x]]", "False", 0);
    
    assert_eval_eq("SetAttributes[f, NumericFunction]", "Null", 0);
    assert_eval_eq("NumericQ[f[Pi, Sin[1+I]]]", "True", 0);
    assert_eval_eq("NumericQ[f[Pi, x]]", "False", 0);
    assert_eval_eq("Clear[f]", "Null", 0);

    /* MPFR values are numeric quantities. Previously returned False,
     * which cascaded into Median / Mean / Variance / etc. all rejecting
     * MPFR inputs as "not real numeric." */
    assert_eval_eq("NumericQ[N[1, 35]]", "True", 0);
    assert_eval_eq("NumericQ[N[3.14, 50]]", "True", 0);
    assert_eval_eq("NumericQ[N[1, 35] + N[2, 35]]", "True", 0);
    assert_eval_eq("NumericQ[Sin[N[1, 35]]]", "True", 0);
}

void test_numberq(void) {
    // Test case 1: NumberQ[123] -> True
    Expr* e1 = parse_expression("NumberQ[123]");
    Expr* res1 = evaluate(e1);
    char* s1 = expr_to_string(res1);
    assert(strcmp(s1, "True") == 0);
    free(s1);
    expr_free(e1);
    expr_free(res1);

    // Test case 2: NumberQ[1.23] -> True
    Expr* e2 = parse_expression("NumberQ[1.23]");
    Expr* res2 = evaluate(e2);
    char* s2 = expr_to_string(res2);
    assert(strcmp(s2, "True") == 0);
    free(s2);
    expr_free(e2);
    expr_free(res2);

    // Test case 3: NumberQ[Complex[1, 2]] -> True
    Expr* e3 = parse_expression("NumberQ[Complex[1, 2]]");
    Expr* res3 = evaluate(e3);
    char* s3 = expr_to_string(res3);
    assert(strcmp(s3, "True") == 0);
    free(s3);
    expr_free(e3);
    expr_free(res3);

    // Test case 4: NumberQ[Rational[3,4]] -> True
    Expr* e4 = parse_expression("NumberQ[Rational[3,4]]");
    Expr* res4 = evaluate(e4);
    char* s4 = expr_to_string(res4);
    assert(strcmp(s4, "True") == 0);
    free(s4);
    expr_free(e4);
    expr_free(res4);

    // Test case 5: NumberQ[x] -> False
    Expr* e5 = parse_expression("NumberQ[x]");
    Expr* res5 = evaluate(e5);
    char* s5 = expr_to_string(res5);
    assert(strcmp(s5, "False") == 0);
    free(s5);
    expr_free(e5);
    expr_free(res5);

    // Test case 6: NumberQ["hello"] -> False
    Expr* e6 = parse_expression("NumberQ[\"hello\"]");
    Expr* res6 = evaluate(e6);
    char* s6 = expr_to_string(res6);
    assert(strcmp(s6, "False") == 0);
    free(s6);
    expr_free(e6);
    expr_free(res6);

    // Test case 7: NumberQ[f[x]] -> False
    Expr* e7 = parse_expression("NumberQ[f[x]]");
    Expr* res7 = evaluate(e7);
    char* s7 = expr_to_string(res7);
    assert(strcmp(s7, "False") == 0);
    free(s7);
    expr_free(e7);
    expr_free(res7);

    // Test case 8: NumberQ[Infinity] -> False
    Expr* e8 = parse_expression("NumberQ[Infinity]");
    Expr* res8 = evaluate(e8);
    char* s8 = expr_to_string(res8);
    assert(strcmp(s8, "False") == 0);
    free(s8);
    expr_free(e8);
    expr_free(res8);

    /* Regression: NumberQ on EXPR_MPFR. The builtin enumerated
     * EXPR_INTEGER, EXPR_REAL, EXPR_BIGINT but omitted EXPR_MPFR,
     * so NumberQ[N[Pi, 35]] returned False even though MPFR is a
     * concrete numeric representation just like a machine double. */
    const char* mpfr_cases[] = {
        "NumberQ[N[Pi, 35]]",
        "NumberQ[N[1, 35]]",
        "NumberQ[N[3.5, 50]]",
        "NumberQ[N[10^30, 40]]",
    };
    for (size_t i = 0; i < sizeof(mpfr_cases) / sizeof(mpfr_cases[0]); i++) {
        Expr* in = parse_expression(mpfr_cases[i]);
        Expr* out = evaluate(in);
        char* s = expr_to_string(out);
        assert(strcmp(s, "True") == 0);
        free(s);
        expr_free(in);
        expr_free(out);
    }
}

void test_stringq(void) {
    /* Strings -> True, including the empty string and numeric-looking text. */
    assert_eval_eq("StringQ[\"AbC\"]", "True", 0);
    assert_eval_eq("StringQ[\"\"]", "True", 0);
    assert_eval_eq("StringQ[\"123\"]", "True", 0);

    /* Non-strings -> False (never symbolic, never NULL). */
    assert_eval_eq("StringQ[123]", "False", 0);
    assert_eval_eq("StringQ[1.5]", "False", 0);
    assert_eval_eq("StringQ[x]", "False", 0);
    assert_eval_eq("StringQ[Pi]", "False", 0);

    /* A list is not a string, and StringQ is not Listable, so it does not
     * thread element-wise -- the whole list is classified as non-string. */
    assert_eval_eq("StringQ[{\"a\", \"b\"}]", "False", 0);

    /* The argument is evaluated before classification. */
    assert_eval_eq("StringQ[If[True, \"yes\", 0]]", "True", 0);
    assert_eval_eq("StringQ[If[False, \"yes\", 0]]", "False", 0);

    /* Wrong arity: emit StringQ::argx on stderr and leave unevaluated. */
    assert_eval_eq("StringQ[]", "StringQ[]", 0);
}

void test_atomq(void) {
    // Test case 1: AtomQ[x] -> True
    Expr* e1 = parse_expression("AtomQ[x]");
    Expr* res1 = evaluate(e1);
    char* s1 = expr_to_string(res1);
    assert(strcmp(s1, "True") == 0);
    free(s1);
    expr_free(e1);
    expr_free(res1);

    // Test case 2: AtomQ[123] -> True
    Expr* e2 = parse_expression("AtomQ[123]");
    Expr* res2 = evaluate(e2);
    char* s2 = expr_to_string(res2);
    assert(strcmp(s2, "True") == 0);
    free(s2);
    expr_free(e2);
    expr_free(res2);

    // Test case 3: AtomQ[f[x]] -> False
    Expr* e3 = parse_expression("AtomQ[f[x]]");
    Expr* res3 = evaluate(e3);
    char* s3 = expr_to_string(res3);
    assert(strcmp(s3, "False") == 0);
    free(s3);
    expr_free(e3);
    expr_free(res3);

    // Test case 4: AtomQ[Complex[1, 2]] -> True
    Expr* e4 = parse_expression("AtomQ[Complex[1, 2]]");
    Expr* res4 = evaluate(e4);
    char* s4 = expr_to_string(res4);
    assert(strcmp(s4, "True") == 0);
    free(s4);
    expr_free(e4);
    expr_free(res4);
}

void test_integerq(void) {
    // Test case 1: IntegerQ[123] -> True
    Expr* e1 = parse_expression("IntegerQ[123]");
    Expr* res1 = evaluate(e1);
    char* s1 = expr_to_string(res1);
    assert(strcmp(s1, "True") == 0);
    free(s1);
    expr_free(e1);
    expr_free(res1);


    // Test case 2: IntegerQ[-5] -> True
    Expr* e2 = parse_expression("IntegerQ[-5]");
    Expr* res2 = evaluate(e2);
    char* s2 = expr_to_string(res2);
    assert(strcmp(s2, "True") == 0);
    free(s2);
    expr_free(e2);
    expr_free(res2);

    // Test case 3: IntegerQ[1.0] -> False
    Expr* e3 = parse_expression("IntegerQ[1.0]");
    Expr* res3 = evaluate(e3);
    char* s3 = expr_to_string(res3);
    assert(strcmp(s3, "False") == 0);
    free(s3);
    expr_free(e3);
    expr_free(res3);

    // Test case 4: IntegerQ[1.23] -> False
    Expr* e4 = parse_expression("IntegerQ[1.23]");
    Expr* res4 = evaluate(e4);
    char* s4 = expr_to_string(res4);
    assert(strcmp(s4, "False") == 0);
    free(s4);
    expr_free(e4);
    expr_free(res4);

    // Test case 5: IntegerQ[3/4] -> False
    Expr* e5 = parse_expression("IntegerQ[3/4]");
    Expr* res5 = evaluate(e5);
    char* s5 = expr_to_string(res5);
    assert(strcmp(s5, "False") == 0);
    free(s5);
    expr_free(e5);
    expr_free(res5);

    // Test case 6: IntegerQ[x] -> False
    Expr* e6 = parse_expression("IntegerQ[x]");
    Expr* res6 = evaluate(e6);
    char* s6 = expr_to_string(res6);
    assert(strcmp(s6, "False") == 0);
    free(s6);
    expr_free(e6);
    expr_free(res6);

    // Test case 7: IntegerQ[Complex[1, 1]] -> False
    Expr* e7 = parse_expression("IntegerQ[Complex[1, 1]]");
    Expr* res7 = evaluate(e7);
    char* s7 = expr_to_string(res7);
    assert(strcmp(s7, "False") == 0);
    free(s7);
    expr_free(e7);
    expr_free(res7);
}

void test_evenq_oddq(void) {
    // EvenQ tests
    assert_eval_eq("EvenQ[2]", "True", 0);
    assert_eval_eq("EvenQ[3]", "False", 0);
    assert_eval_eq("EvenQ[0]", "True", 0);
    assert_eval_eq("EvenQ[-4]", "True", 0);
    assert_eval_eq("EvenQ[2.0]", "False", 0);
    assert_eval_eq("EvenQ[x]", "False", 0);
    assert_eval_eq("EvenQ[1/2]", "False", 0);

    // OddQ tests
    assert_eval_eq("OddQ[3]", "True", 0);
    assert_eval_eq("OddQ[2]", "False", 0);
    assert_eval_eq("OddQ[-5]", "True", 0);
    assert_eval_eq("OddQ[0]", "False", 0);
    assert_eval_eq("OddQ[3.0]", "False", 0);
    assert_eval_eq("OddQ[x]", "False", 0);
    assert_eval_eq("OddQ[1/2]", "False", 0);
}

void assert_streq_double(const char* actual, const char* expected) {
    if (strcmp(actual, expected) == 0) {
        assert(true);
        return;
    }
    char expected_with_zero[256];
    snprintf(expected_with_zero, sizeof(expected_with_zero), "%s0", expected);
    if (strcmp(actual, expected_with_zero) == 0) {
        assert(true);
        return;
    }
    assert(false);
}

void test_mod(void) {
    // Integer tests
    assert_eval_eq("Mod[7, 3]", "1", 0);
    assert_eval_eq("Mod[-7, 3]", "2", 0);
    assert_eval_eq("Mod[7, -3]", "-2", 0);
    assert_eval_eq("Mod[-7, -3]", "-1", 0);
    assert_eval_eq("Mod[6, 3]", "0", 0);
    assert_eval_eq("Mod[0, 5]", "0", 0);

    // Real tests
    assert_eval_eq("Mod[11.25, 3]", "2.25", 0);
    assert_streq_double(expr_to_string(eval_and_free(parse_expression("Mod[11.25, 4.125]"))), "3.");
    assert_streq_double(expr_to_string(eval_and_free(parse_expression("Mod[7.5, 2.5]"))), "0.");

    // Mixed type tests
    assert_streq_double(expr_to_string(eval_and_free(parse_expression("Mod[10, 2.5]"))), "0.");
    assert_eval_eq("Mod[10.5, 3]", "1.5", 0);

    // 3-argument offset tests
    assert_eval_eq("Mod[11, 5, 2]", "6", 0);
    assert_eval_eq("Mod[1, 5, 2]", "6", 0);
    assert_eval_eq("Mod[2, 5, 2]", "2", 0);
    assert_eval_eq("Mod[6, 5, 2]", "6", 0);
    assert_eval_eq("Mod[7, 5, 2]", "2", 0);
    assert_eval_eq("Mod[11.5, 5, 2]", "6.5", 0);
    assert_eval_eq("Mod[11, 5, -1]", "1", 0);

    /* MPFR inputs: Mod computes at the maximum input precision rather
     * than collapsing to a machine double. */
    char* s_mod_mpfr1 = expr_to_string(eval_and_free(parse_expression("Mod[N[10.5, 35], 3]")));
    assert(strncmp(s_mod_mpfr1, "1.5", 3) == 0);
    free(s_mod_mpfr1);
    char* s_mod_mpfr2 = expr_to_string(eval_and_free(parse_expression("Mod[10, N[3, 35]]")));
    assert(strncmp(s_mod_mpfr2, "1.0", 3) == 0);
    free(s_mod_mpfr2);
    char* s_mod_mpfr3 = expr_to_string(eval_and_free(parse_expression("Mod[N[10.5, 35], N[3, 35]]")));
    assert(strncmp(s_mod_mpfr3, "1.5", 3) == 0);
    free(s_mod_mpfr3);

    /* Regression: Mod on Rational[BigInt, _]. The numeric-admission
     * gate accepted only Integer/Real/BigInt/MPFR and short-circuited
     * any Rational input to NULL. Adding is_rational_like to the gate
     * (and an mpq-based computation path) makes Mod[100/3, 7] reduce
     * to 16/3 instead of staying unevaluated, and lets Mod handle
     * Rational components that overflow int64. */
    assert_eval_eq("Mod[100/3, 7]",                  "16/3", 0);
    assert_eval_eq("Mod[8/3, 1/2]",                  "1/6", 0);
    assert_eval_eq("Mod[Rational[10^50, 3], 7]",     "16/3", 0);
    assert_eval_eq("Mod[Rational[10^30, 11], 5]",    "45/11", 0);
    assert_eval_eq("Mod[8/3, 7, 1]",                 "8/3", 0);
    assert_eval_eq("Mod[Rational[10^50, 3], 7, 1]",  "16/3", 0);
}

void test_quotient(void) {
    // Integer tests (floor)
    assert_eval_eq("Quotient[10, 3]", "3", 0);
    assert_eval_eq("Quotient[-10, 3]", "-4", 0);
    assert_eval_eq("Quotient[10, -3]", "-4", 0);
    assert_eval_eq("Quotient[-10, -3]", "3", 0);

    // Rational and Real tests (floor)
    assert_eval_eq("Quotient[111/4, 5/4]", "22", 0);
    assert_eval_eq("Quotient[144.144, 11.12]", "12", 0);

    /* Complex arguments: Quotient is Gaussian-integer division, so it ROUNDS
     * each part of the ratio to the nearest integer (ties to even, like Round[]),
     * NOT Floor as the real path does. Matches Mathematica. Ratio 5.9 - 5.8 I. */
    char* s_complex = expr_to_string_fullform(eval_and_free(parse_expression("Quotient[17.5+6I, 1+2I]")));
    assert(strcmp(s_complex, "Complex[6, -6]") == 0);
    free(s_complex);

    /* Regression guards for the round-vs-floor distinction (a prior change
     * floored these, giving 1 - I, 1 and 2 + I). */
    char* s_c2 = expr_to_string_fullform(eval_and_free(parse_expression("Quotient[10.4 + 8I, 4. + 5I]")));
    assert(strcmp(s_c2, "2") == 0);                 /* ratio ~1.99 - 0.49 I -> 2 */
    free(s_c2);
    char* s_c3 = expr_to_string_fullform(eval_and_free(parse_expression("Quotient[5.5 + 1. I, 3.]")));
    assert(strcmp(s_c3, "2") == 0);                 /* ratio 1.83 + 0.33 I -> 2 */
    free(s_c3);
    /* Ties-to-even specifically: ratio 2.5 + 1.5 I -> 2 + 2 I (both .5 round to
     * the even 2). Plain round() (ties away from zero) would give 3 + 2 I. */
    char* s_c4 = expr_to_string_fullform(eval_and_free(parse_expression("Quotient[5+3I, 2]")));
    assert(strcmp(s_c4, "Complex[2, 2]") == 0);
    free(s_c4);

    // 3-argument tests
    assert_eval_eq("Quotient[11, 3, 1]", "3", 0);
    assert_eval_eq("Quotient[10, 3, 1]", "3", 0);
    assert_eval_eq("Quotient[12, 3, 1]", "3", 0);

    /* BigInt: do not collapse through a lossy double. Previously
     * Quotient[10^50, 7] returned INT64_MIN (signed overflow), and
     * Quotient[10^18, 7] was off by ~7 due to double-precision loss. */
    assert_eval_eq("Quotient[10^50, 7]", "14285714285714285714285714285714285714285714285714", 0);
    assert_eval_eq("Quotient[10^20, 3]", "33333333333333333333", 0);
    assert_eval_eq("Quotient[10^18, 7]", "142857142857142857", 0);
    assert_eval_eq("Quotient[10^50, 10^20]", "1000000000000000000000000000000", 0);
    assert_eval_eq("Quotient[-(10^50), 7]", "-14285714285714285714285714285714285714285714285715", 0);
    assert_eval_eq("Quotient[10^50, 7, 1]", "14285714285714285714285714285714285714285714285714", 0);

    /* MPFR inputs: Quotient returns an integer derived from the
     * floor of the MPFR ratio. */
    assert_eval_eq("Quotient[N[10.5, 35], 3]", "3", 0);
    assert_eval_eq("Quotient[N[10.7, 35], 3]", "3", 0);

    /* Regression: Quotient on Rational[BigInt, _]. Previously fell
     * through to the double fallback which collapsed the BigInt
     * numerator via mpz_get_d and returned a corrupted int64. */
    assert_eval_eq("Quotient[100/3, 7]",                                              "4", 0);
    assert_eval_eq("Quotient[8/3, 1/2]",                                              "5", 0);
    assert_eval_eq("Quotient[Rational[10^50, 3], 7]",
                   "4761904761904761904761904761904761904761904761904", 0);
    assert_eval_eq("Quotient[Rational[10^50, 3], 7, 1]",
                   "4761904761904761904761904761904761904761904761904", 0);
}

void test_quotientremainder(void) {
    // Basic test
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("QuotientRemainder[10, 3]")));
    assert(strcmp(s1, "List[3, 1]") == 0);
    free(s1);

    // Real numbers test
    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("QuotientRemainder[11.25, 3]")));
    assert(strcmp(s2, "List[3, 2.25]") == 0);
    free(s2);

    // Negative test
    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("QuotientRemainder[-10, 3]")));
    assert(strcmp(s3, "List[-4, 2]") == 0);
    free(s3);
}

void test_re_im(void) {
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("Re[Complex[2, 3]]")));
    assert(strcmp(s1, "2") == 0);
    free(s1);

    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("Im[Complex[2, 3]]")));
    assert(strcmp(s2, "3") == 0);
    free(s2);

    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("Re[5]")));
    assert(strcmp(s3, "5") == 0);
    free(s3);

    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression("Im[5]")));
    assert(strcmp(s4, "0") == 0);
    free(s4);

    /* MPFR (high-precision Real): Re returns the value, Im returns 0. */
    char* s_re_mpfr = expr_to_string_fullform(eval_and_free(parse_expression("Re[N[3, 35]]")));
    assert(strncmp(s_re_mpfr, "3.0", 3) == 0);
    free(s_re_mpfr);

    char* s_im_mpfr = expr_to_string_fullform(eval_and_free(parse_expression("Im[N[3, 35]]")));
    assert(strcmp(s_im_mpfr, "0") == 0);
    free(s_im_mpfr);

    char* s5 = expr_to_string_fullform(eval_and_free(parse_expression("ReIm[Complex[2, 3]]")));
    assert(strcmp(s5, "List[2, 3]") == 0);
    free(s5);

    char* s6 = expr_to_string_fullform(eval_and_free(parse_expression("ReIm[5]")));
    assert(strcmp(s6, "List[5, 0]") == 0);
    free(s6);

    /* Re, Im, Abs, Arg are real-valued by construction, so Re/Im fold even
     * for symbolic arguments: Re[f[z]] -> f[z], Im[f[z]] -> 0. */
    char* s7 = expr_to_string_fullform(eval_and_free(parse_expression("Re[Re[z]]")));
    assert(strcmp(s7, "Re[z]") == 0);
    free(s7);

    char* s8 = expr_to_string_fullform(eval_and_free(parse_expression("Im[Re[z]]")));
    assert(strcmp(s8, "0") == 0);
    free(s8);

    char* s9 = expr_to_string_fullform(eval_and_free(parse_expression("Re[Im[z]]")));
    assert(strcmp(s9, "Im[z]") == 0);
    free(s9);

    char* s10 = expr_to_string_fullform(eval_and_free(parse_expression("Im[Im[z]]")));
    assert(strcmp(s10, "0") == 0);
    free(s10);

    char* s11 = expr_to_string_fullform(eval_and_free(parse_expression("Re[Abs[z]]")));
    assert(strcmp(s11, "Abs[z]") == 0);
    free(s11);

    char* s12 = expr_to_string_fullform(eval_and_free(parse_expression("Im[Abs[z]]")));
    assert(strcmp(s12, "0") == 0);
    free(s12);

    char* s13 = expr_to_string_fullform(eval_and_free(parse_expression("Re[Arg[z]]")));
    assert(strcmp(s13, "Arg[z]") == 0);
    free(s13);

    char* s14 = expr_to_string_fullform(eval_and_free(parse_expression("Im[Arg[z]]")));
    assert(strcmp(s14, "0") == 0);
    free(s14);

    char* s15 = expr_to_string_fullform(eval_and_free(parse_expression("ReIm[Re[z]]")));
    assert(strcmp(s15, "List[Re[z], 0]") == 0);
    free(s15);
}

void test_abs_conjugate(void) {
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("Abs[-5]")));
    assert(strcmp(s1, "5") == 0);
    free(s1);

    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("Abs[-3.14]")));
    assert(strcmp(s2, "3.14") == 0);
    free(s2);

    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("Abs[Complex[3, 4]]")));
    assert(strcmp(s3, "5") == 0);
    free(s3);

    /* MPFR (high-precision Real): Abs must reduce, not stay symbolic.
     * Regression test for `Abs[N[1, 35]]` returning `Abs[1.0]`, which
     * cascaded into `Norm[N[v, 35]]` failing to evaluate the radicand. */
    char* s_mpfr_pos = expr_to_string_fullform(eval_and_free(parse_expression("Abs[N[1, 35]]")));
    assert(strncmp(s_mpfr_pos, "1.0", 3) == 0);
    free(s_mpfr_pos);

    char* s_mpfr_neg = expr_to_string_fullform(eval_and_free(parse_expression("Abs[N[-3, 35]]")));
    assert(strncmp(s_mpfr_neg, "3.0", 3) == 0);
    free(s_mpfr_neg);

    char* s_mpfr_norm = expr_to_string_fullform(eval_and_free(parse_expression(
        "Norm[N[{1, 0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1}, 35]]")));
    assert(strncmp(s_mpfr_norm, "2.2360679774997896", 18) == 0);
    free(s_mpfr_norm);

    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Complex[2, 3]]")));
    assert(strcmp(s4, "Complex[2, -3]") == 0);
    free(s4);

    char* s5 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[5]")));
    assert(strcmp(s5, "5") == 0);
    free(s5);

    /* Symbolic real numerics (anything that numericalizes to a machine real)
     * are Conjugate-fixed: 3/Sqrt[11], Sqrt[2], Pi, etc. */
    char* s6 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[3/Sqrt[11]]")));
    assert(strcmp(s6, "Times[3, Power[11, Rational[-1, 2]]]") == 0);
    free(s6);

    char* s7 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Sqrt[11]]")));
    assert(strcmp(s7, "Power[11, Rational[1, 2]]") == 0);
    free(s7);

    char* s8 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Pi]")));
    assert(strcmp(s8, "Pi") == 0);
    free(s8);

    /* Involution: Conjugate[Conjugate[z]] -> z. */
    char* s9 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Conjugate[z]]")));
    assert(strcmp(s9, "z") == 0);
    free(s9);

    /* Three nested Conjugates collapse to one (odd parity). */
    char* s10 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Conjugate[Conjugate[z]]]")));
    assert(strcmp(s10, "Conjugate[z]") == 0);
    free(s10);

    /* Re, Im, Abs, Arg are real-valued and therefore Conjugate-fixed,
     * even for symbolic arguments that don't numericalize. */
    char* s11 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Re[z]]")));
    assert(strcmp(s11, "Re[z]") == 0);
    free(s11);

    char* s12 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Im[z]]")));
    assert(strcmp(s12, "Im[z]") == 0);
    free(s12);

    char* s13 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Abs[z]]")));
    assert(strcmp(s13, "Abs[z]") == 0);
    free(s13);

    char* s14 = expr_to_string_fullform(eval_and_free(parse_expression("Conjugate[Arg[z]]")));
    assert(strcmp(s14, "Arg[z]") == 0);
    free(s14);
}

void test_sign(void) {
    /* Integer */
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[5]")));
    assert(strcmp(s1, "1") == 0); free(s1);
    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[-3]")));
    assert(strcmp(s2, "-1") == 0); free(s2);
    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[0]")));
    assert(strcmp(s3, "0") == 0); free(s3);

    /* Real */
    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[3.5]")));
    assert(strcmp(s4, "1") == 0); free(s4);
    char* s5 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[-3.5]")));
    assert(strcmp(s5, "-1") == 0); free(s5);

    /* Rational */
    char* s6 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[2/3]")));
    assert(strcmp(s6, "1") == 0); free(s6);
    char* s7 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[-7/4]")));
    assert(strcmp(s7, "-1") == 0); free(s7);

    /* BigInt — exceeds int64_t */
    char* s8 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[10^100]")));
    assert(strcmp(s8, "1") == 0); free(s8);
    char* s9 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[-10^100]")));
    assert(strcmp(s9, "-1") == 0); free(s9);

    /* MPFR */
    char* s10 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[N[5, 35]]")));
    assert(strcmp(s10, "1") == 0); free(s10);
    char* s11 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[N[-7, 35]]")));
    assert(strcmp(s11, "-1") == 0); free(s11);
    char* s12 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[N[0, 35]]")));
    assert(strcmp(s12, "0") == 0); free(s12);

    /* Complex */
    char* s13 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[Complex[3, 4]]")));
    assert(strcmp(s13, "Complex[Rational[3, 5], Rational[4, 5]]") == 0); free(s13);
    char* s14 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[Complex[0, 0]]")));
    assert(strcmp(s14, "0") == 0); free(s14);

    /* Symbolic */
    char* s15 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[x]")));
    assert(strcmp(s15, "Sign[x]") == 0); free(s15);

    /* Listable */
    char* s16 = expr_to_string_fullform(eval_and_free(parse_expression("Sign[{1, -2, 0, 3}]")));
    assert(strcmp(s16, "List[1, -1, 0, 1]") == 0); free(s16);
}

/* Re / Im / ReIm / Abs / Sign / Arg of EXACT numeric constants: the sign of
 * each part is certified by an Arb ball evaluation (flint_cert_parts_sign),
 * matching Mathematica.  An exact zero that does not autosimplify must stay
 * unevaluated (a straddling ball), never be given a guessed sign. */
static void expect_true(const char* src) {
    char* s = expr_to_string_fullform(eval_and_free(parse_expression(src)));
    if (strcmp(s, "True") != 0) { fprintf(stderr, "FAIL: %s -> %s\n", src, s); }
    assert(strcmp(s, "True") == 0);
    free(s);
}

void test_exact_constant_complex_heads(void) {
    /* real constants */
    expect_true("SameQ[Abs[Sqrt[2]], Sqrt[2]]");
    expect_true("SameQ[Abs[-Pi], Pi]");
    expect_true("SameQ[Abs[Pi - 4], 4 - Pi]");
    expect_true("SameQ[Abs[1 - Sqrt[2]], -1 + Sqrt[2]]");
    expect_true("SameQ[Abs[Sin[10]], -Sin[10]]");
    expect_true("SameQ[Abs[Gamma[1/3] - 3], 3 - Gamma[1/3]]");
    expect_true("SameQ[Abs[Exp[-Pi] - 1/23], 1/23 - E^(-Pi)]");
    expect_true("SameQ[{Sign[Pi], Sign[Sqrt[2]], Sign[Pi - 3], Sign[Log[2] - 7/10]}, {1, 1, 1, -1}]");
    expect_true("SameQ[{Re[Pi], Im[Pi - 4], ReIm[Pi - 4]}, {Pi, 0, {Pi - 4, 0}}]");
    expect_true("SameQ[{Arg[Pi - 4], Arg[-Sqrt[2]], Arg[Sqrt[3]]}, {Pi, Pi, 0}]");
    /* exact complex constants */
    expect_true("SameQ[Abs[1 + I Sqrt[2]], Sqrt[3]]");
    expect_true("SameQ[Abs[Sqrt[2] I], Sqrt[2]]");
    expect_true("SameQ[Abs[-Pi I], Pi]");
    expect_true("SameQ[{Re[E + I Pi], Im[E + I Pi], ReIm[E + I Pi]}, {E, Pi, {E, Pi}}]");
    expect_true("SameQ[{Sign[I Pi], Sign[-I Sqrt[3]]}, {I, -I}]");
    expect_true("SameQ[Sign[1 + I Sqrt[2]], (1 + I Sqrt[2])/Sqrt[3]]");
    expect_true("SameQ[{Arg[I Pi], Arg[-I E]}, {Pi/2, -Pi/2}]");
    expect_true("SameQ[Arg[1 + I Sqrt[2]], ArcTan[Sqrt[2]]]");
    expect_true("SameQ[Arg[-1 + I Sqrt[2]], Pi - ArcTan[Sqrt[2]]]");
    expect_true("SameQ[Arg[-1 - I Sqrt[2]], -Pi + ArcTan[Sqrt[2]]]");
    /* exact zero that does not autosimplify: sign undecidable, stay put */
    expect_true("MatchQ[Abs[Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]], _Abs]");
    expect_true("MatchQ[Sign[(1 + Sqrt[2])^2 - 3 - 2 Sqrt[2]], _Sign]");
    expect_true("MatchQ[Arg[Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]], _Arg]");
    /* symbolic / off-language arguments are untouched */
    expect_true("SameQ[{Abs[x], Sign[a b], Abs[1 + I x], Re[Pi + x]}, {Abs[x], Sign[a b], Abs[1 + I x], Re[Pi + x]}]");
    expect_true("MatchQ[Abs[f[2]], _Abs]");
    /* an inverse function on its real-axis cut is a certified constant (v0.6783):
       |ArcSin[2]| = Sqrt[Pi^2/4 + ArcCosh[2]^2], ArcCosh[2] = Log[7 + 4 Sqrt[3]]/2 */
    expect_true("SameQ[Abs[ArcSin[2]], Sqrt[Pi^2/4 + Log[7 + 4 Sqrt[3]]^2/4]]");
    /* a product's numeric factors come out of Abs and Conjugate (the symbolic
     * factors stay together); Abs is idempotent */
    expect_true("SameQ[{Abs[2 x], Abs[-x], Abs[-x y], Abs[(1 + I) x], Abs[Pi x], Abs[x Log[2]], "
                "Abs[2/3 x y], Abs[0.5 I x], Abs[2 Abs[x]]}, {2 Abs[x], Abs[x], Abs[x y], "
                "Sqrt[2] Abs[x], Pi Abs[x], Abs[x] Log[2], 2/3 Abs[x y], 0.5 Abs[x], 2 Abs[x]}]");
    expect_true("SameQ[{Conjugate[2 x], Conjugate[(1 + I) x], Conjugate[-x y]}, "
                "{2 Conjugate[x], (1 - I) Conjugate[x], -Conjugate[x y]}]");
    expect_true("MatchQ[Abs[x Infinity], _Abs]");
    /* (Abs[u]^p)^q = Abs[u]^(p q) for exact rational p, q only */
    expect_true("SameQ[{Sqrt[Abs[x]^2], (Abs[x]^3)^(1/3), (Abs[x]^3)^(-1/3), (Abs[x]^2)^(1/3)}, "
                "{Abs[x], Abs[x], 1/Abs[x], Abs[x]^(2/3)}]");
    expect_true("MatchQ[{(Abs[x]^2)^Pi, (Abs[x]^2.)^0.5, (Abs[x]^2)^y}, "
                "{Power[Power[_Abs, 2], Pi], Power[Power[_Abs, 2.], 0.5], Power[Power[_Abs, 2], y]}]");
}

void test_arg(void) {
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[0]")));
    assert(strcmp(s1, "0") == 0);
    free(s1);

    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[5]")));
    assert(strcmp(s2, "0") == 0);
    free(s2);

    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[-5]")));
    assert(strcmp(s3, "Pi") == 0);
    free(s3);

    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[0, 2]]")));
    assert(strcmp(s4, "Times[Rational[1, 2], Pi]") == 0);
    free(s4);

    char* s5 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[0, -2]]")));
    assert(strcmp(s5, "Times[Rational[-1, 2], Pi]") == 0);
    free(s5);
    
    char* s6 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[x]")));
    assert(strcmp(s6, "Arg[x]") == 0);
    free(s6);

    char* s7 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[1, 1]]")));
    assert(strcmp(s7, "Times[Rational[1, 4], Pi]") == 0);
    free(s7);

    char* s8 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[-1, 1]]")));
    assert(strcmp(s8, "Times[Rational[3, 4], Pi]") == 0);
    free(s8);

    char* s9 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[-1, -1]]")));
    assert(strcmp(s9, "Times[Rational[-3, 4], Pi]") == 0);
    free(s9);

    char* s10 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[1, -1]]")));
    assert(strcmp(s10, "Times[Rational[-1, 4], Pi]") == 0);
    free(s10);

    char* s11 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[Complex[1, 2]]")));
    assert(strcmp(s11, "ArcTan[2]") == 0);   /* ArcTan[1, 2] = ArcTan[2] (ArcTan#2) */
    free(s11);

    /* MPFR (high-precision Real): Arg is symbolic 0 / Pi by sign, not the
     * lossy machine-double atan2 result. */
    char* s_arg_pos_mpfr = expr_to_string_fullform(eval_and_free(parse_expression("Arg[N[5, 35]]")));
    assert(strcmp(s_arg_pos_mpfr, "0") == 0);
    free(s_arg_pos_mpfr);

    char* s_arg_neg_mpfr = expr_to_string_fullform(eval_and_free(parse_expression("Arg[N[-3, 35]]")));
    assert(strcmp(s_arg_neg_mpfr, "Pi") == 0);
    free(s_arg_neg_mpfr);

    char* s_arg_zero_mpfr = expr_to_string_fullform(eval_and_free(parse_expression("Arg[N[0, 35]]")));
    assert(strcmp(s_arg_zero_mpfr, "0") == 0);
    free(s_arg_zero_mpfr);

    /* Root-of-unity-like constants: arg is an exact rational multiple of Pi,
     * recovered structurally from products of real-rational powers (the generic
     * a+bI re/im split cannot see it).  (-1)^(1/6) = Exp[I Pi/6]. */
    char* s_ru1 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[(-1)^(1/6)]")));
    assert(strcmp(s_ru1, "Times[Rational[1, 6], Pi]") == 0);
    free(s_ru1);

    char* s_ru2 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[(-1)^(5/6)]")));
    assert(strcmp(s_ru2, "Times[Rational[5, 6], Pi]") == 0);
    free(s_ru2);

    /* -(-1)^(1/6) = Exp[I 7 Pi/6], arg reduced into (-Pi, Pi] is -5 Pi/6. */
    char* s_ru3 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[-(-1)^(1/6)]")));
    assert(strcmp(s_ru3, "Times[Rational[-5, 6], Pi]") == 0);
    free(s_ru3);

    /* Negative real base: (-8)^(1/3) = 2 Exp[I Pi/3], arg Pi/3. */
    char* s_ru4 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[(-8)^(1/3)]")));
    assert(strcmp(s_ru4, "Times[Rational[1, 3], Pi]") == 0);
    free(s_ru4);

    /* Imaginary-unit factor: I (-1)^(1/4) = Exp[I 3 Pi/4], arg 3 Pi/4. */
    char* s_ru5 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[I (-1)^(1/4)]")));
    assert(strcmp(s_ru5, "Times[Rational[3, 4], Pi]") == 0);
    free(s_ru5);

    /* Positive real power stays arg 0; a free symbol stays unevaluated. */
    char* s_ru6 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[2^(1/2)]")));
    assert(strcmp(s_ru6, "0") == 0);
    free(s_ru6);

    char* s_ru7 = expr_to_string_fullform(eval_and_free(parse_expression("Arg[x^(1/3)]")));
    assert(strcmp(s_ru7, "Arg[Power[x, Rational[1, 3]]]") == 0);
    free(s_ru7);
}

/* A directed (complex) infinity c + (b I) Infinity must NOT collapse to a real
 * Infinity in Plus: the imaginary direction is preserved so a Mellin-Barnes
 * vertical line s = c +/- I Infinity stays recognisable.  Real +/-Infinity
 * arithmetic is unchanged. */
void test_directed_infinity(void) {
    /* 1/2 - I Infinity stays a Plus of the finite offset and -I Infinity. */
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("1/2 - I Infinity")));
    assert(strcmp(s1, "Plus[Rational[1, 2], Times[Complex[0, -1], Infinity]]") == 0);
    free(s1);

    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("1/2 + I Infinity")));
    assert(strcmp(s2, "Plus[Rational[1, 2], Times[Complex[0, 1], Infinity]]") == 0);
    free(s2);

    /* Real infinities still absorb a finite shift. */
    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("Infinity + 3")));
    assert(strcmp(s3, "Infinity") == 0);
    free(s3);

    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression("2 - 3 Infinity")));
    assert(strcmp(s4, "Times[-1, Infinity]") == 0 || strcmp(s4, "DirectedInfinity[-1]") == 0);
    free(s4);
}

/* Phase 2: Abs/Arg/Sign on Complex[MPFR, MPFR] must produce results at
 * the input's MPFR precision rather than coercing to a machine double.
 *
 * The asserted printed forms are the FullForm strings; precision is
 * verified via a Precision[...] round-trip which itself produces an
 * MPFR with the right magnitude (e.g. ~50.27 decimal digits for a
 * 50-digit-bit MPFR result, since the result floor is set to the
 * input's MPFR prec and Precision converts bits back to digits). */
void test_mpfr_complex_abs_arg_sign(void) {
    /* Abs[Complex[N[3, 50], N[4, 50]]] = MPFR 5.0 — direct hypot fold
     * rather than the symbolic Sqrt[Plus[Power[re,2], Power[im,2]]]
     * tree that would otherwise reach the evaluator. */
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression(
        "Abs[Complex[N[3, 50], N[4, 50]]]")));
    assert(strncmp(s1, "5.0", 3) == 0);
    free(s1);
    char* s1p = expr_to_string_fullform(eval_and_free(parse_expression(
        "Precision[Abs[Complex[N[3, 50], N[4, 50]]]]")));
    assert(strncmp(s1p, "50.", 3) == 0);
    free(s1p);

    /* Abs[Complex[N[1, 80], N[1, 80]]] = MPFR Sqrt[2] at 80 digits. */
    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression(
        "Abs[Complex[N[1, 80], N[1, 80]]]")));
    assert(strncmp(s2, "1.41421356237309504880168872420969807856967187537694",
                   50) == 0);
    free(s2);
    char* s2p = expr_to_string_fullform(eval_and_free(parse_expression(
        "Precision[Abs[Complex[N[1, 80], N[1, 80]]]]")));
    assert(strncmp(s2p, "80.", 3) == 0);
    free(s2p);

    /* Arg[Complex[N[1, 80], N[1, 80]]] = MPFR Pi/4 at 80 digits. The
     * pre-Phase-2 behaviour was to drop to machine atan2 (~15 digits). */
    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression(
        "Arg[Complex[N[1, 80], N[1, 80]]]")));
    assert(strncmp(s3, "0.78539816339744830961566084581987572104929234984377",
                   50) == 0);
    free(s3);
    char* s3p = expr_to_string_fullform(eval_and_free(parse_expression(
        "Precision[Arg[Complex[N[1, 80], N[1, 80]]]]")));
    assert(strncmp(s3p, "80.", 3) == 0);
    free(s3p);

    /* Sign[Complex[N[3, 50], N[4, 50]]] = MPFR(0.6) + MPFR(0.8) I, the
     * unit-modulus direction at the input's MPFR precision. */
    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression(
        "Sign[Complex[N[3, 50], N[4, 50]]]")));
    /* FullForm prints Complex[Re, Im] for nonzero imag. */
    assert(strncmp(s4, "Complex[0.6", 11) == 0);
    free(s4);
    char* s4p = expr_to_string_fullform(eval_and_free(parse_expression(
        "Precision[Sign[Complex[N[3, 50], N[4, 50]]]]")));
    assert(strncmp(s4p, "50.", 3) == 0);
    free(s4p);

    /* Mixed-type Complex (one MPFR, one Integer) still goes MPFR via
     * get_approx_mpfr widening the exact integer. */
    char* s5 = expr_to_string_fullform(eval_and_free(parse_expression(
        "Abs[Complex[N[3, 35], 4]]")));
    assert(strncmp(s5, "5.0", 3) == 0);
    free(s5);
    char* s5p = expr_to_string_fullform(eval_and_free(parse_expression(
        "Precision[Abs[Complex[N[3, 35], 4]]]")));
    assert(strncmp(s5p, "35.", 3) == 0);
    free(s5p);

    /* Exact-integer Complex remains exact (no MPFR machinery fires). */
    char* s6 = expr_to_string_fullform(eval_and_free(parse_expression(
        "Abs[Complex[3, 4]]")));
    assert(strcmp(s6, "5") == 0);
    free(s6);
}

void test_trig(void) {
    char* s1 = expr_to_string_fullform(eval_and_free(parse_expression("Sin[0]")));
    assert(strcmp(s1, "0") == 0); free(s1);
    
    char* s2 = expr_to_string_fullform(eval_and_free(parse_expression("Cos[0]")));
    assert(strcmp(s2, "1") == 0); free(s2);

    char* s3 = expr_to_string_fullform(eval_and_free(parse_expression("Sin[Times[Rational[1, 6], Pi]]")));
    assert(strcmp(s3, "Rational[1, 2]") == 0); free(s3);

    char* s4 = expr_to_string_fullform(eval_and_free(parse_expression("Cos[Times[Rational[1, 3], Pi]]")));
    assert(strcmp(s4, "Rational[1, 2]") == 0); free(s4);

    char* s5 = expr_to_string_fullform(eval_and_free(parse_expression("Tan[Times[Rational[1, 4], Pi]]")));
    assert(strcmp(s5, "1") == 0); free(s5);
    
    char* s6 = expr_to_string_fullform(eval_and_free(parse_expression("ArcSin[0]")));
    assert(strcmp(s6, "0") == 0); free(s6);
    
    char* s7 = expr_to_string_fullform(eval_and_free(parse_expression("ArcCos[1]")));
    assert(strcmp(s7, "0") == 0); free(s7);

    char* s8 = expr_to_string_fullform(eval_and_free(parse_expression("ArcTan[0]")));
    assert(strcmp(s8, "0") == 0); free(s8);
}

void test_gcd_lcm(void) {
    // GCD tests
    assert_eval_eq("GCD[12, 18, 24]", "6", 1);
    assert_eval_eq("GCD[1/2, 1/3]", "Rational[1, 6]", 1);
    assert_eval_eq("GCD[0, 5]", "5", 1);
    assert_eval_eq("GCD[]", "0", 1);
    assert_eval_eq("GCD[-5]", "5", 1);
    assert_eval_eq("GCD[x]", "x", 1);

    // LCM tests
    assert_eval_eq("LCM[12, 18, 24]", "72", 1);
    assert_eval_eq("LCM[1/2, 1/3]", "1", 1);
    assert_eval_eq("LCM[0, 5]", "0", 1);
    assert_eval_eq("Quiet[LCM[]]", "LCM[]", 1);   /* LCM::argm */
    assert_eval_eq("LCM[-5]", "5", 1);
    assert_eval_eq("LCM[x]", "x", 1);

    /* Bigint integers must fold through GMP, not fall back to symbolic. */
    assert_eval_eq("LCM[20!, 10^100 + 3]",
        "3475574297395200000000000000000000000000000000000000000000000000000000000000000000000000000000000001042672289218560000",
        1);
    assert_eval_eq("LCM[10^50, 10^50 + 1]",
        "10000000000000000000000000000000000000000000000000100000000000000000000000000000000000000000000000000",
        1);
    assert_eval_eq("LCM[-(10^100), 1]",
        "10000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
        1);
    assert_eval_eq("LCM[0, 10^100]", "0", 1);

    /* Regression: GCD / LCM on Rational[BigInt, _]. Previously the
     * int64-only is_rational fallback returned NULL on any rational
     * with a BigInt component. The mpz fold uses
     * gcd(a/b, c/d) = gcd(a, c) / lcm(b, d) and the LCM analog,
     * canonicalised at the end via mpz_pair_to_rational_expr. */
    assert_eval_eq("GCD[Rational[10^50, 3], Rational[10^60, 7]]",
                   "Rational[100000000000000000000000000000000000000000000000000, 21]", 1);
    assert_eval_eq("GCD[Rational[10^30, 11], 5]",
                   "Rational[5, 11]", 1);
    assert_eval_eq("GCD[2/3, 4/9]", "Rational[2, 9]", 1);
    assert_eval_eq("LCM[Rational[10^50, 3], Rational[10^60, 7]]",
                   "1000000000000000000000000000000000000000000000000000000000000", 1);
    assert_eval_eq("LCM[2/3, 4/9]", "Rational[4, 3]", 1);
    assert_eval_eq("GCD[0, Rational[10^30, 11]]",
                   "Rational[1000000000000000000000000000000, 11]", 1);
}

void test_primeq(void) {
    assert_eval_eq("PrimeQ[2]", "True", 1);
    assert_eval_eq("PrimeQ[3]", "True", 1);
    assert_eval_eq("PrimeQ[4]", "False", 1);
    assert_eval_eq("PrimeQ[17]", "True", 1);
    assert_eval_eq("PrimeQ[1]", "False", 1);
    assert_eval_eq("PrimeQ[0]", "False", 1);
    assert_eval_eq("PrimeQ[-2]", "True", 1);
    assert_eval_eq("PrimeQ[-17]", "True", 1);
    assert_eval_eq("PrimeQ[11.5]", "False", 1);
    /* *Q predicates must always return True/False — never symbolic, never NULL. */
    assert_eval_eq("PrimeQ[x]", "False", 1);
    assert_eval_eq("PrimeQ[Sqrt[2]]", "False", 1);
    assert_eval_eq("PrimeQ[Exp[2 Pi I / 3]]", "False", 1);
    assert_eval_eq("Quiet[PrimeQ[]]", "PrimeQ[]", 1);   /* PrimeQ::argx */

    // Large prime (from user request)
    assert_eval_eq("PrimeQ[-59]", "True", 1);

    // Gaussian primes: both parts nonzero, norm is prime
    assert_eval_eq("PrimeQ[1 + I]", "True", 1);       // norm=2, prime
    assert_eval_eq("PrimeQ[1 + 2 I]", "True", 1);     // norm=5, prime
    assert_eval_eq("PrimeQ[2 + I]", "True", 1);        // norm=5, prime
    assert_eval_eq("PrimeQ[4 + I]", "True", 1);        // norm=17, prime
    assert_eval_eq("PrimeQ[2 + 2 I]", "False", 1);     // norm=8, not prime

    // Gaussian primes: pure imaginary, |b| prime and b ≡ 3 mod 4
    assert_eval_eq("PrimeQ[3 I]", "True", 1);
    assert_eval_eq("PrimeQ[7 I]", "True", 1);
    assert_eval_eq("PrimeQ[5 I]", "False", 1);         // 5 ≡ 1 mod 4
    assert_eval_eq("PrimeQ[2 I]", "False", 1);          // 2 ≡ 2 mod 4

    // Gaussian primes: negative imaginary
    assert_eval_eq("PrimeQ[-3 I]", "True", 1);
    assert_eval_eq("PrimeQ[1 - 2 I]", "True", 1);      // norm=5, prime

    /* GaussianIntegers option: tests primality in Z[i]. A rational
     * integer n is a Gaussian prime iff |n| is prime in Z AND n ≡ 3
     * mod 4 (the ≡ 1 mod 4 primes split, and n=2 is associate of (1+i)^2). */
    assert_eval_eq("PrimeQ[5, GaussianIntegers -> True]", "False", 1);
    assert_eval_eq("PrimeQ[3, GaussianIntegers -> True]", "True", 1);
    assert_eval_eq("PrimeQ[7, GaussianIntegers -> True]", "True", 1);
    assert_eval_eq("PrimeQ[2, GaussianIntegers -> True]", "False", 1);
    assert_eval_eq("PrimeQ[13, GaussianIntegers -> True]", "False", 1);
    assert_eval_eq("PrimeQ[5, GaussianIntegers -> False]", "True", 1);
    /* Option still gives sensible answers on non-integer / non-Gaussian args. */
    assert_eval_eq("PrimeQ[x, GaussianIntegers -> True]", "False", 1);
    assert_eval_eq("PrimeQ[5.5, GaussianIntegers -> True]", "False", 1);
}

void test_factorinteger(void) {
    assert_eval_eq("FactorInteger[12]", "List[List[2, 2], List[3, 1]]", 1);
    assert_eval_eq("FactorInteger[-12]", "List[List[-1, 1], List[2, 2], List[3, 1]]", 1);
    assert_eval_eq("FactorInteger[1/2]", "List[List[2, -1]]", 1);
    assert_eval_eq("FactorInteger[3/4]", "List[List[2, -2], List[3, 1]]", 1);
    
    // Partial factorization
    /* Mathematica: at most k entries, the last an unfactored remainder. */
    assert_eval_eq("FactorInteger[100, 1]", "List[List[100, 1]]", 1);
    assert_eval_eq("FactorInteger[100, 2]", "List[List[2, 2], List[5, 2]]", 1);  /* 2 primes fit in k = 2 */
    assert_eval_eq("FactorInteger[1]", "List[List[1, 1]]", 1);
    
    // Automatic (easy factors)
    // Removed flaky ECM test
}

void test_eulerphi(void) {
    Expr* e; Expr* res; char* s;

    e = parse_expression("EulerPhi[10]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "4") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("EulerPhi[1]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "1") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("EulerPhi[0]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "0") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("EulerPhi[-10]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "4") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("EulerPhi[{10, 20, 30}]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "List[4, 8, 8]") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("EulerPhi[9]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "6") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("EulerPhi[100]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "40") == 0); free(s); expr_free(res); expr_free(e);

    /* Bigint: 2^64. phi(2^64) = 2^63. */
    e = parse_expression("EulerPhi[2^64]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "9223372036854775808") == 0); free(s); expr_free(res); expr_free(e);

    /* Bigint prime power: 3^40 (> 2^63). phi(3^40) = 3^40 - 3^39 = 8105110306037952534. */
    e = parse_expression("EulerPhi[3^40]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "8105110306037952534") == 0); free(s); expr_free(res); expr_free(e);

    /* Mixed exponents: 2^70 * 3. phi = phi(2^70) * phi(3) = 2^69 * 2 = 2^70. */
    e = parse_expression("EulerPhi[2^70 * 3]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "1180591620717411303424") == 0); free(s); expr_free(res); expr_free(e);

    /* Mersenne prime M89 = 2^89 - 1 (well-known prime). phi = M89 - 1 = 2^89 - 2. */
    e = parse_expression("EulerPhi[2^89 - 1]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "618970019642690137449562110") == 0); free(s); expr_free(res); expr_free(e);

    /* Negative bigint: phi(-n) = phi(n). */
    e = parse_expression("EulerPhi[-(2^70)]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "590295810358705651712") == 0); free(s); expr_free(res); expr_free(e);
}

void test_factorial(void) {
    Expr* e; Expr* res; char* s;

    e = parse_expression("Factorial[0]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "1") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("5!"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "120") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("(-1)!"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "ComplexInfinity") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("(1/2)!"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "Times[Rational[1, 2], Power[Pi, Rational[1, 2]]]") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("(-1/2)!"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "Power[Pi, Rational[1, 2]]") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("(-3/2)!"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "Times[-2, Power[Pi, Rational[1, 2]]]") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("21!"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "51090942171709440000") == 0); free(s); expr_free(res); expr_free(e);

    /* Real input: Factorial via Gamma[x+1] via tgamma. */
    e = parse_expression("Factorial[5.0]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strncmp(s, "120", 3) == 0); free(s); expr_free(res); expr_free(e);

    /* MPFR input: Factorial via mpfr_gamma at full input precision. */
    e = parse_expression("Factorial[N[10, 35]]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strncmp(s, "3.62880000000000", 16) == 0 && strstr(s, "*^6") != NULL); free(s); expr_free(res); expr_free(e);

    e = parse_expression("Factorial[N[1/2, 35]]"); res = evaluate(e); s = expr_to_string_fullform(res);
    /* Expected ~ 0.886226925452758013649083741670572591... */
    assert(strncmp(s, "0.8862269254", 12) == 0); free(s); expr_free(res); expr_free(e);
}

void test_binomial(void) {
    Expr* e; Expr* res; char* s;

    e = parse_expression("Binomial[10, 3]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "120") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("Binomial[8, 4]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "70") == 0); free(s); expr_free(res); expr_free(e);

    /* Half-integer args reduce via Subtract[9/2, 7/2] = 1 (symmetric
     * identity) to Binomial[9/2, 1] = 9/2. */
    e = parse_expression("Binomial[9/2, 7/2]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "Rational[9, 2]") == 0); free(s); expr_free(res); expr_free(e);

    /* Symbolic n with concrete small m: falling-factorial polynomial. */
    e = parse_expression("Binomial[n, 4]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "Times[Rational[1, 24], Plus[-3, n], Plus[-2, n], Plus[-1, n], n]") == 0);
    free(s); expr_free(res); expr_free(e);

    /* Symmetric identity for symbolic n: Subtract[n, n-1] = 1. */
    e = parse_expression("Binomial[n, n - 1]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "n") == 0); free(s); expr_free(res); expr_free(e);

    /* Binomial[n, n] -> 1 via Subtract[n, n] = 0. */
    e = parse_expression("Binomial[n, n]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "1") == 0); free(s); expr_free(res); expr_free(e);

    /* Complex n folds through Times/Plus: (1+I) I (-1+I) (-2+I) (-3+I) / 120
     *   = (-10 - 10 I) / 120 = -1/12 - I/12. */
    e = parse_expression("Binomial[1 + I, 5]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "Complex[Rational[-1, 12], Rational[-1, 12]]") == 0);
    free(s); expr_free(res); expr_free(e);

    e = parse_expression("Binomial[0, 1]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "0") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("Binomial[-1, 1]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "-1") == 0); free(s); expr_free(res); expr_free(e);

    e = parse_expression("Binomial[-1, 0]"); res = evaluate(e); s = expr_to_string_fullform(res);
    assert(strcmp(s, "1") == 0); free(s); expr_free(res); expr_free(e);

    /* Both indices negative: the Gamma quotient's poles cancel when m <= n,
     * (-1)^(n-m) Binomial[-m-1, n-m]; m > n is 0 (reference values). */
    assert_eval_eq("{Binomial[-1, -1], Binomial[-1, -3], Binomial[-2, -5], Binomial[-2, -1], Binomial[-3, -1]}",
                   "List[1, 1, -4, 0, 0]", 1);
    /* The smaller of m and n - m is the one that must fit a machine word. */
    assert_eval_eq("Binomial[2^70 + 1, 2^70]", "1180591620717411303425", 1);
    /* Exact rationals: a denominator pole gives 0, a half-integer lattice point
     * closes over Sqrt[Pi], a numerator pole is ComplexInfinity, anything else
     * stays (reference values). */
    assert_eval_eq("{Binomial[1/3, 4/3], Binomial[1/3, -2], Binomial[3/2, 5/2], Binomial[-1/2, -3/2]}",
                   "List[0, 0, 0, Rational[-1, 2]]", 1);
    assert_eval_eq("{Binomial[0, 1/2], Binomial[5, 1/2], Binomial[3, -1/2], Binomial[-5/2, -7/2]}",
                   "List[Times[2, Power[Pi, -1]], Times[Rational[512, 63], Power[Pi, -1]], "
                   "Times[Rational[32, 35], Power[Pi, -1]], Rational[-5, 2]]", 1);
    assert_eval_eq("{Binomial[-2, 1/2], Binomial[-1, -1/2]}", "List[ComplexInfinity, ComplexInfinity]", 1);
    assert_eval_eq("{Binomial[1/3, 1/2], Binomial[1/4, 1/2], Binomial[x, -1]}",
                   "List[Binomial[Rational[1, 3], Rational[1, 2]], Binomial[Rational[1, 4], Rational[1, 2]], Binomial[x, -1]]", 1);
    /* A symbolic n expands only up to k = 5; an explicit number n further. */
    assert_eval_eq("{Head[Binomial[a + 5, a]], Head[Binomial[a + 6, a]], Head[Binomial[a, 6]]}",
                   "List[Times, Binomial, Binomial]", 1);
    assert_eval_eq("Binomial[28/3, 1/3]", "Rational[3803800, 1594323]", 1);
}

/* Multinomial: the product of binomials over the partial sums of the sorted
 * arguments, with the reference's declines.  Every expected value is the
 * reference's output. */
void test_multinomial(void) {
    assert_eval_eq("{Multinomial[], Multinomial[x], Multinomial[0, 0, 0], Multinomial[x, 0]}",
                   "List[1, 1, 1, 1]", 1);
    assert_eval_eq("{Multinomial[2, 3, 4, 5], Multinomial[-5, 2, 1], Multinomial[-2, 1], Multinomial[-1, -1], Multinomial[3, -1, -1]}",
                   "List[2522520, -12, -1, 0, 0]", 1);
    assert_eval_eq("Multinomial[a, b, 0]", "Binomial[Plus[a, b], b]", 1);
    assert_eval_eq("Multinomial[a, b, c, 0]", "Multinomial[a, b, c]", 1);
    assert_eval_eq("Multinomial[a, 2]", "Times[Rational[1, 2], Plus[1, a], Plus[2, a]]", 1);
    assert_eval_eq("{Multinomial[1/2, -1/2], Multinomial[-1/2, -1/2], Multinomial[1, 1, I], Multinomial[1, 2, 1/3]}",
                   "List[Times[2, Power[Pi, -1]], ComplexInfinity, Complex[1, 3], Rational[140, 27]]", 1);
    /* One unevaluated binomial is kept in the product; two, or two symbolic
     * arguments, leave Multinomial alone. */
    assert_eval_eq("Multinomial[1, 1/3, 1/5]", "Times[Rational[23, 15], Binomial[Rational[8, 15], Rational[1, 3]]]", 1);
    assert_eval_eq("Multinomial[2, 3, 4, a]", "Times[1260, Binomial[Plus[9, a], a]]", 1);
    assert_eval_eq("Multinomial[-2, 1, a]", "Times[-1, Binomial[Plus[-1, a], a]]", 1);
    assert_eval_eq("{Multinomial[1/2, 1/3, 1/5], Multinomial[2, a, b], Multinomial[1, E, Pi]}",
                   "List[Multinomial[Rational[1, 5], Rational[1, 3], Rational[1, 2]], Multinomial[2, a, b], Multinomial[1, E, Pi]]", 1);
    assert_eval_eq("Multinomial[{1, 2}, 3]", "List[4, 10]", 1);
    assert_eval_eq("Multinomial[1.5, 2, a]", "Times[4.375, Binomial[Plus[3.5, a], a]]", 1);
    assert_eval_eq("Attributes[Multinomial]", "List[Listable, NumericFunction, Orderless, Protected]", 1);
    /* Compile[] lowers it to the same product of binomials. */
    assert_eval_eq("Compile[{{n, _Integer}}, Multinomial[n, 2, 3]][-7]", "-60", 1);
}

void test_nextprime(void) {
    assert_eval_eq("NextPrime[2]", "3", 1);
    assert_eval_eq("NextPrime[3]", "5", 1);
    assert_eval_eq("NextPrime[4]", "5", 1);
    assert_eval_eq("NextPrime[2.5]", "3", 1);
    assert_eval_eq("NextPrime[10, 1]", "11", 1);
    assert_eval_eq("NextPrime[10, 2]", "13", 1);
    assert_eval_eq("NextPrime[5, -1]", "3", 1);
    assert_eval_eq("NextPrime[5, -2]", "2", 1);
    assert_eval_eq("NextPrime[2, -1]", "-2", 1);   /* negative primes count */
}

void test_primepi(void) {
    assert_eval_eq("PrimePi[10]", "4", 1);
    assert_eval_eq("PrimePi[100]", "25", 1);
    assert_eval_eq("PrimePi[1000]", "168", 1);
    assert_eval_eq("PrimePi[10000]", "1229", 1);
    
    // Listable
    assert_eval_eq("PrimePi[{10, 100}]", "List[4, 25]", 1);
}

void test_depth(void) {
    assert_eval_eq("Depth[a]", "1", 1);
    assert_eval_eq("Depth[{a}]", "2", 1);
    assert_eval_eq("Depth[{{a}}]", "3", 1);
    assert_eval_eq("Depth[{{{a}}}]", "4", 1);
    assert_eval_eq("Depth[{{{a}, b}}]", "4", 1);
    assert_eval_eq("Depth[1 + x^2]", "3", 1);
    assert_eval_eq("Depth[f[f[f[x]]]]", "4", 1);
    assert_eval_eq("Depth[f[g[h[x]]]]", "4", 1);
    assert_eval_eq("Depth[12345]", "1", 1);
    Expr* e_depth = eval_and_free(parse_expression("Depth[3+I]"));
    char* s_depth = expr_to_string_fullform(e_depth);
    assert(strcmp(s_depth, "1") == 0);
    free(s_depth);
    expr_free(e_depth);

    assert_eval_eq("Depth[1/2]", "1", 1);
    assert_eval_eq("Depth[Sqrt[2]]", "2", 1);
    assert_eval_eq("Depth[h[{{{a}}}][x, y]]", "2", 1);
    assert_eval_eq("Depth[h[{{{a}}}][x, y], Heads -> True]", "6", 1);
}

void test_leafcount() {
    assert_eval_eq("LeafCount[1+a+b^2]", "6", 1);
    assert_eval_eq("LeafCount[f[x,y]]", "3", 1);
    assert_eval_eq("LeafCount[f[a,b][x,y]]", "5", 1);
    assert_eval_eq("LeafCount[I]", "3", 1);
    assert_eval_eq("LeafCount[{1/2, 1+I}]", "7", 1);
    assert_eval_eq("LeafCount[f[x,y], Heads->False]", "2", 1);
}

void test_bytecount() {
    Expr* e; Expr* res;
    
    e = parse_expression("ByteCount[1]");
    res = evaluate(e);
    assert(res->type == EXPR_INTEGER);
    assert(res->data.integer > 0);
    expr_free(res); expr_free(e);

    e = parse_expression("ByteCount[x]");
    res = evaluate(e);
    assert(res->type == EXPR_INTEGER);
    assert(res->data.integer > sizeof(Expr)); // Should include string length
    expr_free(res); expr_free(e);

    e = parse_expression("ByteCount[f[x,y]]");
    res = evaluate(e);
    assert(res->type == EXPR_INTEGER);
    assert(res->data.integer > sizeof(Expr) * 3); // head + 2 args
    expr_free(res); expr_free(e);

    /* --- BigInt: counts GMP significand limbs, not just the Expr node. --- */
    /* A large bigint outweighs a small machine integer. */
    assert_eval_eq("ByteCount[2^100] > ByteCount[7]", "True", 0);
    /* Cost grows with magnitude: 2^5000 has ~50x the limbs of 2^100. */
    assert_eval_eq("ByteCount[2^5000] > ByteCount[2^100]", "True", 0);

    /* --- NDArray: must count the dims[] array and the flat data buffer. --- */
    /* Buffer dominates: a bigger array costs strictly more. */
    assert_eval_eq("ByteCount[NDArray[Range[1000]]] > ByteCount[NDArray[Range[10]]]", "True", 0);
    /* Exact per-element scaling. Both operands are rank-1 float64, so the Expr
     * node and the dims[] allocation are identical and cancel in the diff,
     * leaving exactly (100 - 10) elements * 8 bytes each. */
    assert_eval_eq("ByteCount[NDArray[Range[100]]] - ByteCount[NDArray[Range[10]]] === 90 * 8", "True", 0);
    /* dtype width is honored: float64 (8B/elem) vs float32 (4B/elem), same
     * shape -> exactly 100 * (8 - 4) bytes apart. */
    assert_eval_eq("ByteCount[NDArray[Range[100], DataType -> \"float64\"]] - "
                   "ByteCount[NDArray[Range[100], DataType -> \"float32\"]] === 100 * 4", "True", 0);
    /* complex64 (16B/elem) vs complex32 (8B/elem), same shape -> 2 * (16 - 8). */
    assert_eval_eq("ByteCount[NDArray[{Complex[1,2], Complex[3,4]}, DataType -> \"complex64\"]] - "
                   "ByteCount[NDArray[{Complex[1,2], Complex[3,4]}, DataType -> \"complex32\"]] === 2 * 8", "True", 0);
    /* complex64 costs more per element than the float64 of the same shape. */
    assert_eval_eq("ByteCount[NDArray[Range[100], DataType -> \"complex64\"]] > "
                   "ByteCount[NDArray[Range[100], DataType -> \"float64\"]]", "True", 0);

#ifdef USE_MPFR
    /* --- MPFR: significand storage scales with the requested precision. --- */
    assert_eval_eq("ByteCount[N[Pi, 1000]] > ByteCount[N[Pi, 30]]", "True", 0);
#endif
}

void test_information(void) {
    Expr* e1 = parse_expression("Information[Range]");
    Expr* res1 = evaluate(e1);
    ASSERT(res1->type == EXPR_STRING);
    ASSERT(strstr(res1->data.string, "Range[n, m, d]") != NULL);
    expr_free(e1);
    expr_free(res1);

    Expr* e2 = parse_expression("?Range");
    Expr* res2 = evaluate(e2);
    ASSERT(res2->type == EXPR_STRING);
    ASSERT(strstr(res2->data.string, "Range[n, m, d]") != NULL);
    ASSERT(strstr(res2->data.string, "Attributes[Range]") == NULL);   /* ?: usage only */
    expr_free(e2);
    expr_free(res2);
    
    /* ??Range: the usage, then the attribute line (issue #142). */
    Expr* e4 = parse_expression("??Range");
    Expr* res4 = evaluate(e4);
    ASSERT(res4->type == EXPR_STRING);
    ASSERT(strstr(res4->data.string, "Range[n, m, d]") != NULL);
    ASSERT(strstr(res4->data.string, "Attributes[Range] = ") != NULL);
    expr_free(e4);
    expr_free(res4);

    Expr* e3 = parse_expression("?NonExistentSymbol");
    Expr* res3 = evaluate(e3);
    ASSERT(res3->type == EXPR_STRING);
    ASSERT(strstr(res3->data.string, "No information available") != NULL);
    expr_free(e3);
    expr_free(res3);
}


void test_factor_methods() {
    // 2^60 - 1 = 3^2 * 5^2 * 7 * 11 * 13 * 31 * 41 * 61 * 151 * 331 * 1321
    // The prime components for some algorithms might remain composite if they don't resolve.
    // We'll just ensure they don't crash and parse the method rule correctly.
    /* The p-1 / p+1 / ECM front ends split off primes below 2^10 first (a
     * seed sharing a factor with n crashes GMP-ECM). */
    assert_eval_eq("FactorInteger[91, Method -> \"PollardP-1\"]", "List[List[7, 1], List[13, 1]]", 1);
    /* p+1 splits 91: the word walk backtracks prime by prime when a batch
     * catches 7 and 13 together. */
    assert_eval_eq("FactorInteger[91, Method -> \"WilliamsP+1\"]", "List[List[7, 1], List[13, 1]]", 1);
    
    // Fermat
    assert_eval_eq("FactorInteger[5959, Method -> \"Fermat\"]", "List[List[59, 1], List[101, 1]]", 1);

    // BlakeRationalBaseDescent
    assert_eval_eq("FactorInteger[13434917067328449643383271289062122492729438008563207396013386022436439625786814860310635092648849808707283885079425559380060603741711887741983827702536077124606526390026531236424033896417798802339681855054916007583273591721147874872971014173899334436432277372280112100845364029259802969568473368054409653616559493278947418005745364854816116209, Method -> {\"BlakeRationalBaseDescent\", \"Base\" -> 22/7}]", "List[List[31415926535897932384626433832795028841971693993751058209749445923078164119021, 1], List[427646692258998556040057979899735431275177165797172063573559165768095800190402040091181222919605426534412322698619636704599813270516030490251834195211040830685432130941412817396056010802865303531028012177861105952338794347041755868615176860993347787824047880817012629, 1]]", 1);

    
    // CFRAC
    assert_eval_eq("FactorInteger[8051, Method -> \"CFRAC\"]", "List[List[83, 1], List[97, 1]]", 1);
}

void test_clear_attributes(void) {
    // ClearAttributes returns Null
    assert_eval_eq("ClearAttributes[testClearF, Protected]", "Null", 0);

    // Set multiple attributes, then clear one at a time
    assert_eval_eq("SetAttributes[testClearF, {Flat, Orderless, OneIdentity}]", "Null", 0);
    assert_eval_eq("Attributes[testClearF]", "{Flat, OneIdentity, Orderless}", 0);

    // Clear a single attribute; remaining ones are retained
    assert_eval_eq("ClearAttributes[testClearF, OneIdentity]", "Null", 0);
    assert_eval_eq("Attributes[testClearF]", "{Flat, Orderless}", 0);

    // Clear multiple attributes at once with a list
    assert_eval_eq("ClearAttributes[testClearF, {Flat, Orderless}]", "Null", 0);
    assert_eval_eq("Attributes[testClearF]", "{}", 0);

    // Clearing an attribute that is not set is a no-op
    assert_eval_eq("ClearAttributes[testClearF, Listable]", "Null", 0);
    assert_eval_eq("Attributes[testClearF]", "{}", 0);

    // Listable threading: set Listable, clear it, verify behavior
    assert_eval_eq("SetAttributes[testClearG, Listable]", "Null", 0);
    assert_eval_eq("Attributes[testClearG]", "{Listable}", 0);
    assert_eval_eq("ClearAttributes[testClearG, Listable]", "Null", 0);
    assert_eval_eq("Attributes[testClearG]", "{}", 0);

    // Clear attributes using string symbol name
    assert_eval_eq("SetAttributes[testClearH, {Flat, Protected}]", "Null", 0);
    assert_eval_eq("ClearAttributes[\"testClearH\", Protected]", "Null", 0);
    assert_eval_eq("Attributes[testClearH]", "{Flat}", 0);
    assert_eval_eq("ClearAttributes[testClearH, Flat]", "Null", 0);

    // Clear attributes from a list of symbols
    assert_eval_eq("SetAttributes[testClearS1, {Flat, Orderless}]", "Null", 0);
    assert_eval_eq("SetAttributes[testClearS2, {Flat, Orderless}]", "Null", 0);
    assert_eval_eq("ClearAttributes[{testClearS1, testClearS2}, Flat]", "Null", 0);
    assert_eval_eq("Attributes[testClearS1]", "{Orderless}", 0);
    assert_eval_eq("Attributes[testClearS2]", "{Orderless}", 0);

    // Clear list of attributes from list of symbols
    assert_eval_eq("ClearAttributes[{testClearS1, testClearS2}, {Orderless}]", "Null", 0);
    assert_eval_eq("Attributes[testClearS1]", "{}", 0);
    assert_eval_eq("Attributes[testClearS2]", "{}", 0);

    // ClearAttributes itself has HoldFirst and Protected
    assert_eval_eq("Attributes[ClearAttributes]", "{HoldFirst, Protected}", 0);

    // Clean up
    assert_eval_eq("Clear[testClearF]", "Null", 0);
    assert_eval_eq("Clear[testClearG]", "Null", 0);
    assert_eval_eq("Clear[testClearH]", "Null", 0);
    assert_eval_eq("Clear[testClearS1]", "Null", 0);
    assert_eval_eq("Clear[testClearS2]", "Null", 0);
}

void test_valueq(void) {
    /* Undefined symbol -> False. Uses a fresh name so prior tests can't taint it. */
    assert_eval_eq("ValueQ[vqUndefined]", "False", 0);

    /* Immediate OwnValue -> True. */
    assert_eval_eq("vqX = 5", "5", 0);
    assert_eval_eq("ValueQ[vqX]", "True", 0);

    /* Delayed OwnValue -> True, and the RHS must NOT be forced (HoldAll). If the
     * RandomReal[] were evaluated here the test would still pass on value, but
     * the point is that ValueQ never triggers it — covered structurally. */
    assert_eval_eq("vqY := RandomReal[]", "Null", 0);
    assert_eval_eq("ValueQ[vqY]", "True", 0);

    /* DownValues on the head -> True for any f[...], matching or not. */
    assert_eval_eq("vqF[x_] := x^2", "Null", 0);
    assert_eval_eq("ValueQ[vqF[1]]", "True", 0);
    assert_eval_eq("ValueQ[vqF[2]]", "True", 0);
    assert_eval_eq("ValueQ[vqF[a, b]]", "True", 0);

    /* Bare symbol that only carries DownValues (no OwnValue) -> False. */
    assert_eval_eq("ValueQ[vqF]", "False", 0);

    /* HoldAll: x bound to unassigned y. ValueQ[x] sees x's OwnValue (True);
     * ValueQ[y] sees no value (False). */
    assert_eval_eq("vqA = vqB", "vqB", 0);
    assert_eval_eq("{ValueQ[vqA], ValueQ[vqB]}", "{True, False}", 0);

    /* Non-symbol / non-function atoms -> False. */
    assert_eval_eq("ValueQ[5]", "False", 0);
    assert_eval_eq("ValueQ[1.5]", "False", 0);
    assert_eval_eq("ValueQ[\"str\"]", "False", 0);

    /* Attributes: HoldAll + Protected. */
    assert_eval_eq("MemberQ[Attributes[ValueQ], HoldAll]", "True", 0);
    assert_eval_eq("MemberQ[Attributes[ValueQ], Protected]", "True", 0);

    /* Wrong arity: reports ValueQ::argx and leaves the expression unevaluated. */
    assert_eval_eq("ValueQ[]", "ValueQ[]", 0);

    /* Clean up so later tests aren't contaminated. */
    assert_eval_eq("ClearAll[vqX, vqY, vqF, vqA, vqB]", "Null", 0);
}

/* Thread::tdlen from the evaluator's Listable threading goes through the
 * message funnel: Check sees it (it used to be a raw printf, so Check took the
 * value branch -- a wrong answer), and Quiet keeps the unevaluated value. */
static void test_listable_tdlen_funnel(void) {
    assert_eval_eq("SetAttributes[tdlenG, Listable]", "Null", 0);
    assert_eval_eq("Check[tdlenG[{1, 2}, {1, 2, 3}], failed]", "failed", 0);
    assert_eval_eq("Quiet[tdlenG[{1, 2}, {1, 2, 3}]]", "tdlenG[{1, 2}, {1, 2, 3}]", 0);
    assert_eval_eq("Quiet[Check[tdlenG[{1, 2}, {1, 2, 3}], failed]]", "failed", 0);
    assert_eval_eq("Check[tdlenG[{1, 2}, {3, 4}], failed]", "{tdlenG[1, 3], tdlenG[2, 4]}", 0);
    /* Builtin Listable heads take the same path, packed operands included. */
    assert_eval_eq("Check[Plus[{1, 2}, {1, 2, 3}], failed]", "failed", 0);
    assert_eval_eq("Check[GCD[Range[3], Range[2]], failed]", "failed", 0);
    assert_eval_eq("Check[BitSet[{1, 2, 3}, {0, 1}], failed]", "failed", 0);
    /* Not Listable: no threading, no message. */
    assert_eval_eq("Check[tdlenF[{1, 2}, {1, 2, 3}], failed]", "tdlenF[{1, 2}, {1, 2, 3}]", 0);
}

/* Protect / Unprotect of a string pattern that names no symbol is {} with no
 * message: it is a valid pattern, not a malformed spec (review item 12). */
static void test_protect_nomatch_pattern(void) {
    assert_eval_eq("Check[Protect[\"nomatchZZQ*\"], failed]", "{}", 0);
    assert_eval_eq("Check[Unprotect[\"nomatchZZQ*\"], failed]", "{}", 0);
    assert_eval_eq("Quiet[Check[Protect[1], failed]]", "failed", 0);
}

/* Append / Prepend accumulators: a numeric List packs once it is long, so
 * l = Append[l, i] is bandwidth-bound; a one-entry Append to an association
 * keeps the entries' stamps.  Values are those of the plain loop. */
static void test_append_accumulators(void) {
    assert_eval_eq("l = {}; Do[l = Append[l, i], {i, 600}]; {Length[l], Total[l], l[[-1]]}",
                   "{600, 180300, 600}", 0);
    assert_eval_eq("l = {}; Do[l = Prepend[l, i], {i, 600}]; {l[[1]], l[[-1]]}", "{600, 1}", 0);
    assert_eval_eq("l = Range[300]; l = Append[l, 1/2]; {Length[l], l[[-1]]}", "{301, 1/2}", 0);
    assert_eval_eq("l = Range[300]; l = Append[l, 2.5]; l[[{1, -1}]]", "{1, 2.5}", 0);
    assert_eval_eq("as = <||>; Do[as = Append[as, i -> i^2], {i, 400}]; {Length[as], as[400], as[7]}",
                   "{400, 160000, 49}", 0);
    assert_eval_eq("Append[<|1 -> u, 2 -> v|>, 1 -> w]", "<|2 -> v, 1 -> w|>", 0);
    assert_eval_eq("Prepend[<|1 -> u, 2 -> v|>, 2 -> w]", "<|2 -> w, 1 -> u|>", 0);
    assert_eval_eq("Append[<|1 -> u|>, {2 -> v, 2 -> w}]", "<|1 -> u, 2 -> w|>", 0);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_protect_nomatch_pattern);
    TEST(test_append_accumulators);

    TEST(test_numberq);
    TEST(test_numericq);
    TEST(test_exact_constant_complex_heads);
    TEST(test_stringq);
    TEST(test_atomq);
    TEST(test_integerq);
    TEST(test_valueq);
    TEST(test_evenq_oddq);
    TEST(test_mod);
    TEST(test_quotient);
    TEST(test_quotientremainder);
    TEST(test_re_im);
    TEST(test_abs_conjugate);
    TEST(test_sign);
    TEST(test_arg);
    TEST(test_directed_infinity);
    TEST(test_mpfr_complex_abs_arg_sign);
    TEST(test_trig);
    TEST(test_gcd_lcm);
    TEST(test_primeq);
    TEST(test_primepi);
    TEST(test_factorinteger);
    TEST(test_factor_methods);
    TEST(test_eulerphi);
    TEST(test_factorial);
    TEST(test_binomial);
    TEST(test_multinomial);
    TEST(test_nextprime);
    TEST(test_depth);
    TEST(test_leafcount);
    TEST(test_bytecount);
    TEST(test_information);
    TEST(test_clear_attributes);
    TEST(test_listable_tdlen_funnel);

    printf("All core tests passed!\n");
    return 0;
}
