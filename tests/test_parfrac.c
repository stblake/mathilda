#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

/* Assert that Apart[input] prints exactly as `expected`. */
static void assert_apart_form(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* res_str = expr_to_string(res);
    if (strcmp(res_str, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n",
               input, expected, res_str);
        free(res_str); expr_free(e); expr_free(res);
        ASSERT(false);
    }
    printf("PASS: %s -> %s\n", input, expected);
    free(res_str); expr_free(e); expr_free(res);
}

/* Correctness by recombination: Together[Apart[f] - f] must be exactly 0.
 * This is immune to output-form canonicalisation (unlike a string compare):
 * it directly proves the partial-fraction decomposition is mathematically
 * equal to the original rational function.  `var` may be NULL (1-arg Apart
 * with automatic variable selection) or an explicit variable string. */
static void assert_apart_recombines(const char* f, const char* var) {
    char buf[4096];
    if (var)
        snprintf(buf, sizeof(buf),
                 "Together[(Apart[%s, %s]) - (%s)]", f, var, f);
    else
        snprintf(buf, sizeof(buf),
                 "Together[(Apart[%s]) - (%s)]", f, f);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* res_str = expr_to_string(res);
    if (strcmp(res_str, "0") != 0) {
        printf("FAIL recombination: Apart[%s%s%s]\n"
               "  Together[Apart[f] - f] = %s  (expected 0)\n",
               f, var ? ", " : "", var ? var : "", res_str);
        free(res_str); expr_free(e); expr_free(res);
        ASSERT(false);
    }
    printf("PASS recombination: Apart[%s%s%s]\n",
           f, var ? ", " : "", var ? var : "");
    free(res_str); expr_free(e); expr_free(res);
}

/* Baseline pure-rational-over-Q forms (all route through the FLINT fast path).
 * These output forms are stable — exact string compare.  Multivariate cases,
 * whose printed form drifts with Factor/Together canonicalisation, are checked
 * by recombination instead (test_apart_multivariate_decline). */
void test_apart_basic(void) {
    struct { const char* input; const char* expected; } tests[] = {
        {"Apart[1/((1+x)(5+x))]", "1/(4 (1 + x)) - 1/(4 (5 + x))"},
        {"Apart[(x^5-2)/((1+x+x^2)(2+x)(1-x))]", "2 + 1/(9 (-1 + x)) - x - 34/(9 (2 + x)) + (-3 - x)/(3 (1 + x + x^2))"},
        {"Apart[1/(1-x^3)]", "-1/(3 (-1 + x)) + (2 + x)/(3 (1 + x + x^2))"},
        {"Apart[16x/((1+x)^2*(5+x))]", "-4/(1 + x)^2 + 5/(1 + x) - 5/(5 + x)"},
    };
    for (int i = 0; i < (int)(sizeof(tests) / sizeof(tests[0])); i++)
        assert_apart_form(tests[i].input, tests[i].expected);
}

/* Exact output-form locks for the FLINT-native pure-rational-over-Q path:
 * distinct/repeated linear, irreducible + repeated irreducible quadratic,
 * improper fractions, non-monic and rational-coefficient factors.  Output must
 * match the classical RowReduce Apart byte-for-byte. */
void test_apart_flint_forms(void) {
    struct { const char* input; const char* expected; } tests[] = {
        /* irreducible quadratic: (a + b x)/(x^2 + 1) numerator preserved */
        {"Apart[(2x+1)/((x^2+1)(x-3)), x]",
         "7/(10 (-3 + x)) + (-1 - 7 x)/(10 (1 + x^2))"},
        /* repeated irreducible quadratic + a linear factor */
        {"Apart[(x^3+1)/((x^2+x+1)^2 (x+5)), x]",
         "-124/(441 (5 + x)) - (2 (-4 + x))/(21 (1 + x + x^2)^2) + (-55 + 124 x)/(441 (1 + x + x^2))"},
        /* improper fraction: polynomial (quotient) part present */
        {"Apart[(x^5+1)/((x+1)(x+2)(x+3)), x]",
         "25 - 6 x + x^2 + 31/(2 + x) - 121/(3 + x)"},
        /* repeated linear */
        {"Apart[1/((x-1)^2 (x+2)), x]",
         "1/(3 (-1 + x)^2) - 1/(9 (-1 + x)) + 1/(9 (2 + x))"},
        /* rational leading content in the denominator */
        {"Apart[(x+1)/(2 (x-1)(x-3)), x]",
         "1/(-3 + x) - 1/(2 (-1 + x))"},
        /* non-monic linear factors */
        {"Apart[1/((2x+1)(3x-2)), x]",
         "-2/(7 (1 + 2 x)) + 3/(7 (-2 + 3 x))"},
        /* two repeated linear factors, higher multiplicity */
        {"Apart[(x^2+1)/((x-1)^3 (x+2)^2), x]",
         "2/(9 (-1 + x)^3) + 2/(27 (-1 + x)^2) + 1/(27 (-1 + x)) - 5/(27 (2 + x)^2) - 1/(27 (2 + x))"},
        /* two linear + one irreducible quadratic (x^4 - 1) */
        {"Apart[1/(x^4-1), x]",
         "1/(4 (-1 + x)) - 1/(4 (1 + x)) - 1/(2 (1 + x^2))"},
        /* repeated irreducible quadratic + linear, non-trivial numerators */
        {"Apart[(5x^2-3)/((x^2+2)^2 (x-1)), x]",
         "2/(9 (-1 + x)) + (13 (1 + x))/(3 (2 + x^2)^2) - (2 (1 + x))/(9 (2 + x^2))"},
    };
    for (int i = 0; i < (int)(sizeof(tests) / sizeof(tests[0])); i++)
        assert_apart_form(tests[i].input, tests[i].expected);
}

/* Broad correctness sweep of the FLINT path via recombination — every shape a
 * proper/improper rational function over Q can take. */
void test_apart_recombination(void) {
    const char* cases[] = {
        /* distinct linear */
        "1/((x+1)(x+2)(x+3))",
        "(x^2+x+1)/((x-1)(x-2)(x-3)(x-4))",
        "(3x-7)/((x+5)(x-11)(2x+1))",
        /* repeated linear, various multiplicities */
        "1/((x-1)^2 (x+2))",
        "(x^2+1)/((x-1)^3 (x+2)^2)",
        "1/((x+1)^5)",
        "(x^3-2x+5)/((x-2)^4 (x+3)^3)",
        /* irreducible quadratics (ArcTan-form numerators) */
        "(2x+1)/((x^2+1)(x-3))",
        "1/(x^3+1)",
        "1/(x^4+1)",
        "(x+2)/((x^2+x+1)(x^2+2))",
        /* repeated irreducible quadratics */
        "(x^3+1)/((x^2+x+1)^2 (x+5))",
        "(5x^2-3)/((x^2+2)^2 (x-1))",
        "1/((x^2+1)^3)",
        /* improper fractions (nonzero polynomial part) */
        "(x^5+1)/((x+1)(x+2)(x+3))",
        "(x^7)/((x^2+1)(x-2))",
        "(x^6-3x^2+2)/((x-1)^2 (x+4))",
        /* rational / large integer coefficients, non-monic factors */
        "(x+1)/(2 (x-1)(x-3))",
        "1/((2x+1)(3x-2))",
        "(7x-3)/((5x+2)^2 (x-9))",
        "(x^2+100000)/((x-123)(x+456))",
        /* everything at once: linear + repeated linear + quadratic + repeated */
        "(x^2-2)/((x+1)^3 (x^2+2)^2 (x-4))",
        /* higher degree — exercises the packed FLINT loop */
        "(x-99)/((x+2)^8 (x-3)^6)",
        "1/((x-1)^10 (x+1)^8)",
        "(x^3+x+1)/((x^2+1)^6 (x-2)^4)",
    };
    for (int i = 0; i < (int)(sizeof(cases) / sizeof(cases[0])); i++)
        assert_apart_recombines(cases[i], "x");
}

/* The multivariate / algebraic decline path (coefficients carrying another
 * symbol) must fall back to the classical elimination and still recombine. */
void test_apart_multivariate_decline(void) {
    assert_apart_recombines("1/((x+a)(x+b)(x+c))", "x");
    assert_apart_recombines("(a x + 1)/((x+1)(x+a))", "x");
    assert_apart_recombines("(x+y)/((x+1)(y+1)(x-y))", "x");
    assert_apart_recombines("(x+y)/((x+1)(y+1)(x-y))", "y");
    assert_apart_recombines("1/((x-k)^2 (x+k))", "x");
    /* radical coefficient: also declines the fmpq_poly conversion */
    assert_apart_recombines("1/((x - Sqrt[2])(x + Sqrt[3]))", "x");
}

/* Structural edge cases. */
void test_apart_edge_cases(void) {
    /* constant (degree-0) denominator in var -> pure Expand, no fractions */
    assert_apart_form("Apart[(x^2+2x+1)/4, x]", "1/4 + 1/2 x + 1/4 x^2");
    /* already a polynomial: unchanged (Expanded) */
    assert_apart_form("Apart[x^2 + 3 x + 2, x]", "2 + 3 x + x^2");
    /* single simple pole */
    assert_apart_form("Apart[1/(x-5), x]", "1/(-5 + x)");
    /* numerator degree exactly one less than denominator (proper, no quotient) */
    assert_apart_recombines("(2x+3)/((x+1)(x+4))", "x");
    /* negative leading coefficients throughout */
    assert_apart_recombines("(-x-1)/((-x+2)(-x-5))", "x");
    /* zero numerator -> 0 */
    assert_apart_form("Apart[0/((x+1)(x+2)), x]", "0");
}

/* Radical *of the decomposition variable*: the explicit 2-arg form
 * Apart[f(x^(1/m)), x] must decompose in the generator g = x^(1/m) exactly
 * like the 1-arg form (regression: the 2-arg form used to return the
 * Together'd single fraction because x^(1/m) is not polynomial in x). A
 * radical of a *different* symbol must still be treated as a constant. */
void test_apart_radical_of_variable(void) {
    /* reported case: 2-arg form now matches the 1-arg decomposition */
    assert_apart_form("Apart[1/((Sqrt[x] + 2) (Sqrt[x] + 3)), x]",
                      "1/(2 + Sqrt[x]) - 1/(3 + Sqrt[x])");
    assert_apart_form("Apart[1/((Sqrt[x] + 2) (Sqrt[x] + 3))]",
                      "1/(2 + Sqrt[x]) - 1/(3 + Sqrt[x])");
    /* cube-root generator over a different symbol name */
    assert_apart_form("Apart[1/((y^(1/3) + 2) (y^(1/3) + 3)), y]",
                      "1/(2 + y^(1/3)) - 1/(3 + y^(1/3))");
    /* a polynomial part in the generator is carried out correctly */
    assert_apart_form("Apart[(x + Sqrt[x])/((Sqrt[x]+1)(Sqrt[x]+2)), x]",
                      "1 - 2/(2 + Sqrt[x])");
    /* correctness by recombination for the 2-arg radical path */
    assert_apart_recombines("1/((Sqrt[x] + 2) (Sqrt[x] + 3))", "x");
    assert_apart_recombines("1/((y^(1/3) + 2) (y^(1/3) + 3))", "y");
    /* radical of a DIFFERENT symbol stays a constant in the given variable:
     * only the (x + 3) factor is in x, so there is nothing to split. */
    assert_apart_form("Apart[1/((Sqrt[y] + 2) (x + 3)), x]",
                      "1/((3 + x) (2 + Sqrt[y]))");
}

/* The auto-picked variable (the last in canonical order) can leave the
 * denominator free of it: then the answer is the polynomial in that variable
 * with coefficients in Q(params), and an x-only fraction is a coefficient
 * kept as written -- not spread over an expanded common denominator.  A
 * kernel (y[3], Sin[z], Log[x]) can be that variable too. */
static void test_apart_variable_free_denominator(void) {
    assert_eval_eq("Apart[1/((x - 1) (x + 2)) + y]", "1/((-1 + x) (2 + x)) + y", 0);
    assert_eval_eq("Apart[y/((x - 1) (x + 2))]", "y/((-1 + x) (2 + x))", 0);
    assert_eval_eq("Apart[1/((x - 1) (x + 2)) + y[3]]", "1/((-1 + x) (2 + x)) + y[3]", 0);
    assert_eval_eq("Apart[1/((x - 1) (x + 2)) + Sin[z]]", "1/((-1 + x) (2 + x)) + Sin[z]", 0);
    assert_eval_eq("Apart[x/((x - 1) (x + 2)) + Log[x]]", "x/((-1 + x) (2 + x)) + Log[x]", 0);
    assert_eval_eq("Apart[1/((Sin[z] - 1) (Sin[z] + 1))]",
                   "1/(2 (-1 + Sin[z])) - 1/(2 (1 + Sin[z]))", 0);
    assert_eval_eq("Apart[1/((y[3] - 1) (y[3] + 2)) + x]",
                   "x + 1/(3 (-1 + y[3])) - 1/(3 (2 + y[3]))", 0);
    assert_eval_eq("Apart[1.0/((x - 1) (x + 2)) + y[3]]",
                   "1/((-1.0 + x) (2.0 + x)) + y[3]", 0);
}

/* x^m +- 1 is split into cyclotomic factors and each numerator read off in
 * closed form (no general factoring, no extended gcd): degree 10^5 is
 * milliseconds where it used to cost about n^2 (1.3 s at n = 2000). */
static void test_apart_cyclotomic_binomial(void) {
    assert_eval_eq("Apart[1/(x^12 - 1), x]",
        "1/(12 (-1 + x)) - 1/(12 (1 + x)) - 1/(6 (1 + x^2)) + (-2 + x)/(12 (1 - x + x^2))"
        " + (-2 - x)/(12 (1 + x + x^2)) + (-2 + x^2)/(6 (1 - x^2 + x^4))", 0);
    assert_eval_eq("Apart[1/(4 - 4 x^6), x]",
        "-1/(24 (-1 + x)) + 1/(24 (1 + x)) + (2 - x)/(24 (1 - x + x^2)) + (2 + x)/(24 (1 + x + x^2))", 0);
    assert_eval_eq("Apart[1/(x^5 - x), x]",
        "1/(4 (-1 + x)) - 1/x + 1/(4 (1 + x)) + x/(2 (1 + x^2))", 0);
    assert_eval_eq("Apart[x^15/(x^12 - 1), x]",
        "1/(12 (-1 + x)) + x^3 + 1/(12 (1 + x)) + x/(6 (1 + x^2)) + (2 - x)/(12 (1 - x + x^2))"
        " + (-2 - x)/(12 (1 + x + x^2)) + (-x - x^3)/(6 (1 - x^2 + x^4))", 0);
    assert_eval_eq("Apart[1/((x^6 - 1) y), x]",
        "1/(6 (-1 + x) y) - 1/(6 (1 + x) y) + (-2 + x)/(6 (1 - x + x^2) y) + (-2 - x)/(6 (1 + x + x^2) y)", 0);
    /* exact identities at rational points, and the large degrees */
    assert_eval_eq("With[{r = Apart[1/(x^1000 - 1), x]}, {r /. x -> 3, r /. x -> 2/7} == {1/(3^1000 - 1), 1/((2/7)^1000 - 1)}]", "True", 0);
    assert_eval_eq("With[{r = Apart[1/(x^1000 + 1), x]}, (r /. x -> 3) == 1/(3^1000 + 1)]", "True", 0);
    assert_eval_eq("Together[Apart[(x^7 - 3 x + 5)/(2 x^60 - 2), x] - (x^7 - 3 x + 5)/(2 x^60 - 2)]", "0", 0);
    assert_eval_eq("Together[Apart[1/(x^3 (x^12 - 1)^2), x] - 1/(x^3 (x^12 - 1)^2)]", "0", 0);
    assert_eval_eq("Length[Apart[1/(x^100000 - 1), x]]", "36", 0);
}

int main(void) {
    symtab_init();
    core_init();

    printf("Running parfrac tests...\n");
    TEST(test_apart_basic);
    TEST(test_apart_flint_forms);
    TEST(test_apart_recombination);
    TEST(test_apart_multivariate_decline);
    TEST(test_apart_edge_cases);
    TEST(test_apart_radical_of_variable);
    TEST(test_apart_variable_free_denominator);
    TEST(test_apart_cyclotomic_binomial);
    printf("All parfrac tests passed!\n");
    return 0;
}
