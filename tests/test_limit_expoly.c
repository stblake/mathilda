/*
 * test_limit_expoly.c -- Limit of exponential polynomials with constant
 * bases (src/calculus/limit_expoly.c; issue #291).
 *
 * The geometric partial sum (1 - r^n)/(1 - r) under -1 < r < 1 stayed
 * unevaluated: no layer compared the moduli |r|^n of atoms whose base has an
 * unknown sign. The two corpora below are the issue's family: 46 cases with
 * numeric bases (negative, complex, |b| = 1, towers of scales) and 60 cases
 * whose answer depends on assumptions. Every expected value was checked
 * numerically at large n for parameter values satisfying the assumptions.
 *
 * A finite symbolic answer is compared as Together[lim - expected] == 0, so
 * the tests do not pin the printed form.
 */

#include "test_utils.h"
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { const char* in; const char* out; } LimCase;

static bool symbolic_value(const char* out) {
    return strcmp(out, "Infinity") != 0 && strcmp(out, "-Infinity") != 0 &&
           strcmp(out, "ComplexInfinity") != 0 && strcmp(out, "Indeterminate") != 0 &&
           strncmp(out, "Limit[", 6) != 0;
}

static void check_case(const LimCase* c) {
    if (strncmp(c->out, "Limit[", 6) == 0) {
        assert_eval_startswith(c->in, "Limit[");
    } else if (symbolic_value(c->out)) {
        char buf[1024];
        snprintf(buf, sizeof buf, "Together[(%s) - (%s)]", c->in, c->out);
        assert_eval_eq(buf, "0", 0);
    } else {
        assert_eval_eq(c->in, c->out, 0);
    }
}

static void run_cases(const LimCase* cs, size_t n) {
    for (size_t i = 0; i < n; i++) check_case(&cs[i]);
}

/* The issue's report, both assumption spellings, and its subexpression. */
static void test_issue_291(void) {
    static const LimCase cs[] = {
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> -1 < r < 1]", "1/(1 - r)" },
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> Abs[r] < 1]", "1/(1 - r)" },
        { "Limit[r^n, n -> Infinity, Assumptions -> -1 < r < 1]", "0" },
        { "Limit[r^n, n -> Infinity, Assumptions -> Abs[r] < 1]", "0" },
        { "Limit[r^n, n -> Infinity, Assumptions -> 0 < r < 1]", "0" },
    };
    run_cases(cs, sizeof cs / sizeof cs[0]);
    /* The user's form is kept. */
    assert_eval_eq("Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> -1 < r < 1]",
                   "1/(1 - r)", 0);
}

/* Numeric bases of any sign or phase. */
static void test_numeric_bases(void) {
    static const LimCase cs[] = {
        { "Limit[(1-(1/2)^n)/(1-1/2), n -> Infinity]", "2" },
        { "Limit[(1-(-1/2)^n)/(1+1/2), n -> Infinity]", "2/3" },
        { "Limit[(-1/2)^n, n -> Infinity]", "0" },
        { "Limit[n (-1/2)^n, n -> Infinity]", "0" },
        { "Limit[n^5 (-9/10)^n, n -> Infinity]", "0" },
        { "Limit[((-2)^n+1)/((-2)^n+3), n -> Infinity]", "1" },
        { "Limit[((-3)^n + 2^n)/((-3)^n - 2^n), n -> Infinity]", "1" },
        { "Limit[(-1/3)^n + 1/n, n -> Infinity]", "0" },
        { "Limit[(1 - (I/2)^n)/(1 - I/2), n -> Infinity]", "4/5 + (2*I)/5" },
        { "Limit[((1+I)/2)^n n^2, n -> Infinity]", "0" },
        { "Limit[((1+I)/3)^n, n -> Infinity]", "0" },
        { "Limit[(1 - (-1/3)^(n+1))/(1+1/3), n -> Infinity]", "3/4" },
        { "Limit[((-1/2)^(n+1)-1)/(-3/2), n -> Infinity]", "2/3" },
        { "Limit[(-1)^n/n, n -> Infinity]", "0" },
        { "Limit[(-1)^n/Sqrt[n], n -> Infinity]", "0" },
        { "Limit[(-1)^n Exp[-n], n -> Infinity]", "0" },
        { "Limit[Cos[n] (-1/2)^n, n -> Infinity]", "0" },
        { "Limit[(-1/2)^n Log[n], n -> Infinity]", "0" },
        { "Limit[(3^n + (-2)^n)/(3^(n+1) + (-2)^(n+1)), n -> Infinity]", "1/3" },
        { "Limit[(-2)^n/3^n, n -> Infinity]", "0" },
        { "Limit[(n + (-1/2)^n)/(n+1), n -> Infinity]", "1" },
        { "Limit[1/(1 + (-1/2)^n), n -> Infinity]", "1" },
        { "Limit[(2 + (-1/2)^n)/(3 - (-1/2)^n), n -> Infinity]", "2/3" },
        { "Limit[((-1/2)^n + (1/2)^n)/((1/3)^n + 1), n -> Infinity]", "0" },
        { "Limit[((-1/2)^n + n)/n^2, n -> Infinity]", "0" },
        { "Limit[(n (-1/2)^n + 1)/(2 + (-1/3)^n), n -> Infinity]", "1/2" },
        { "Limit[(-2)^n/((-2)^n + n), n -> Infinity]", "1" },
        { "Limit[((-2)^n + n^10)/(-2)^n, n -> Infinity]", "1" },
        { "Limit[((-3)^n + 1)/((-3)^n + (-2)^n), n -> Infinity]", "1" },
        { "Limit[(1 - (-1/2)^(2 n))/(1 - 1/4), n -> Infinity]", "4/3" },
        { "Limit[(-1/2)^(n^2), n -> Infinity]", "0" },
        { "Limit[(-1/2)^Sqrt[n], n -> Infinity]", "0" },
        { "Limit[(-1/2)^Log[n], n -> Infinity]", "0" },
        { "Limit[Exp[(-1/2)^n], n -> Infinity]", "1" },
        { "Limit[Sqrt[4 + (-1/2)^n], n -> Infinity]", "2" },
        { "Limit[((-1)^n + n)/n, n -> Infinity]", "1" },
        { "Limit[(2^n - (-2)^n)/4^n, n -> Infinity]", "0" },
        { "Limit[((-5)^n + 4^n)/(-5)^n, n -> Infinity]", "1" },
        { "Limit[(-1/2)^(-n), n -> -Infinity]", "0" },
        { "Limit[(1 - (-2)^n)/3, n -> -Infinity]", "1/3" },
        { "Limit[x (-1/2)^(1/x), x -> 0, Direction -> \"FromAbove\"]", "0" },
        { "Limit[(-1/2)^(1/x), x -> 0, Direction -> \"FromAbove\"]", "0" },
        { "Limit[Log[1 + (-1/2)^n]/(-1/2)^n, n -> Infinity]", "1" },
        { "Limit[(1 + (-1/2)^n)^n, n -> Infinity]", "1" },
        { "Limit[(-1)^n, n -> Infinity]", "Indeterminate" },
        { "Limit[(-1/2)^n + (-1)^n, n -> Infinity]", "Indeterminate" },
    };
    run_cases(cs, sizeof cs / sizeof cs[0]);
}

/* Answers that depend on assumptions. */
static void test_assumption_bases(void) {
    static const LimCase cs[] = {
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> -1<r<1]", "(1 - r)^(-1)" },
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> Abs[r]<1]", "(1 - r)^(-1)" },
        { "Limit[r^n, n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[n r^n, n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[n^k r^n, n -> Infinity, Assumptions -> -1<r<1 && k>0]", "0" },
        { "Limit[(1 - r^(n+1))/(1-r), n -> Infinity, Assumptions -> -1<r<1]", "(1 - r)^(-1)" },
        { "Limit[a (1-r^n)/(1-r), n -> Infinity, Assumptions -> -1<r<1]", "a/(1 - r)" },
        { "Limit[(1 + r^n)/(2 + r^n), n -> Infinity, Assumptions -> Abs[r]<1]", "1/2" },
        { "Limit[r^n + s^n, n -> Infinity, Assumptions -> Abs[r]<1 && Abs[s]<1]", "0" },
        { "Limit[r^n/s^n, n -> Infinity, Assumptions -> 0<r<s]", "0" },
        { "Limit[(r^n - 1)/(r^n + 1), n -> Infinity, Assumptions -> r>1]", "1" },
        { "Limit[(r^n - 1)/(r^n + 1), n -> Infinity, Assumptions -> r < -1]", "1" },
        { "Limit[(r^n - 1)/(r^n + 1), n -> Infinity, Assumptions -> Abs[r]>1]", "1" },
        { "Limit[(r^n - 1)/(r^n + 1), n -> Infinity, Assumptions -> Abs[r]<1]", "-1" },
        { "Limit[r^n/(1+r^n), n -> Infinity, Assumptions -> r < -1]", "1" },
        { "Limit[r^n n^2, n -> Infinity, Assumptions -> Abs[r]<1]", "0" },
        { "Limit[r^(2n), n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[(r^2)^n, n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[(1-(r/2)^n)/(1-r/2), n -> Infinity, Assumptions -> -1<r<1]", "(1 - r/2)^(-1)" },
        { "Limit[r^n + 1/n, n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[r^n Sin[n], n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[r^n Log[n], n -> Infinity, Assumptions -> Abs[r]<1]", "0" },
        { "Limit[1/(1 - r^n), n -> Infinity, Assumptions -> r < -1]", "0" },
        { "Limit[(a r^n + b)/(c r^n + d), n -> Infinity, Assumptions -> Abs[r]<1 && d != 0]", "b/d" },
        { "Limit[(a r^n + b)/(c r^n + d), n -> Infinity, Assumptions -> Abs[r]>1 && c != 0]", "a/c" },
        { "Limit[(r^n - s^n)/(r - s), n -> Infinity, Assumptions -> -1<r<1 && -1<s<1 && r != s]", "0" },
        { "Limit[(1 - (-r)^n)/(1+r), n -> Infinity, Assumptions -> 0<r<1]", "(1 + r)^(-1)" },
        { "Limit[(1 - (r x)^n)/(1 - r x), n -> Infinity, Assumptions -> Abs[r x]<1]", "(1 - r*x)^(-1)" },
        { "Limit[x^m, m -> Infinity, Assumptions -> -1<x<1]", "0" },
        { "Limit[(1 - q^n)(1 - q^(n+1)), n -> Infinity, Assumptions -> Abs[q]<1]", "1" },
        { "Limit[(1 - q^n)^2/(1-q)^2, n -> Infinity, Assumptions -> Abs[q]<1]", "(1 - q)^(-2)" },
        { "Limit[r^n/(1 + r^(2n)), n -> Infinity, Assumptions -> r < -1]", "0" },
        { "Limit[(r^(2n) + r^n)/(r^(2n) - 1), n -> Infinity, Assumptions -> Abs[r]>1]", "1" },
        { "Limit[(2^n + r^n)/3^n, n -> Infinity, Assumptions -> -3<r<3]", "0" },
        { "Limit[(2^n + r^n)/(3^n + r^n), n -> Infinity, Assumptions -> r < -3]", "1" },
        { "Limit[(a^n + b^n)^(1/n), n -> Infinity, Assumptions -> a>b>0]", "a" },
        { "Limit[x^n/(1+x^n), n -> Infinity, Assumptions -> x>1]", "1" },
        { "Limit[x^n/(1+x^n), n -> Infinity, Assumptions -> 0<x<1]", "0" },
        { "Limit[x^n/(1+x^n), n -> Infinity, Assumptions -> -1<x<1]", "0" },
        { "Limit[x^n/(1+x^n), n -> Infinity, Assumptions -> x < -1]", "1" },
        { "Limit[(r^n - r^(n+1))/(1-r), n -> Infinity, Assumptions -> Abs[r]<1]", "0" },
        { "Limit[(1 - r^n)/(1 - r) - 1/(1-r), n -> Infinity, Assumptions -> Abs[r]<1]", "0" },
        { "Limit[Exp[r^n], n -> Infinity, Assumptions -> Abs[r]<1]", "1" },
        { "Limit[Sqrt[1 + r^n], n -> Infinity, Assumptions -> -1<r<1]", "1" },
        { "Limit[r^(n^2), n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[r^Sqrt[n], n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[k r^k, k -> Infinity, Assumptions -> Abs[r]<1]", "0" },
        { "Limit[1 - (1 - p)^n, n -> Infinity, Assumptions -> 0<p<1]", "1" },
        { "Limit[1 - (1 - p)^n, n -> Infinity, Assumptions -> 0<p<2]", "1" },
        { "Limit[n p (1-p)^(n-1), n -> Infinity, Assumptions -> 0<p<2]", "0" },
        { "Limit[r^n/(1 - r), n -> Infinity, Assumptions -> Abs[r]<1 && r != 1]", "0" },
        { "Limit[((1 + r)/2)^n, n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[((r - 1)/2)^n, n -> Infinity, Assumptions -> -1<r<1]", "0" },
        { "Limit[r^(-n), n -> Infinity, Assumptions -> r < -1]", "0" },
        { "Limit[r^n, n -> -Infinity, Assumptions -> Abs[r]>1]", "0" },
        { "Limit[(1 - r^n)/(1-r), n -> -Infinity, Assumptions -> Abs[r]>1]", "(1 - r)^(-1)" },
        { "Limit[(1 - r^n)/(1-r), n -> Infinity, Assumptions -> r < -1]", "ComplexInfinity" },
        { "Limit[r^(a n), n -> Infinity, Assumptions -> -1<r<1 && a>0]", "0" },
        { "Limit[(1 - r^n)/(1 - r), n -> Infinity, Assumptions -> -1<r<0]", "(1 - r)^(-1)" },
        { "Limit[Exp[n] r^n, n -> Infinity, Assumptions -> -1/E<r<1/E]", "0" },
    };
    run_cases(cs, sizeof cs / sizeof cs[0]);
}

/* What must not evaluate: the answer depends on information the assumptions
 * do not give, or no limit exists. */
static void test_declines_and_nonexistence(void) {
    static const LimCase cs[] = {
        { "Limit[r^n, n -> Infinity]", "Limit[" },
        { "Limit[(1-r^n)/(1-r), n -> Infinity]", "Limit[" },
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> -1 <= r < 1]", "Limit[" },
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> r > 0]", "Limit[" },
        { "Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> Element[r, Reals]]", "Limit[" },
        { "Limit[r^n, n -> Infinity, Assumptions -> Abs[r] == 1]", "Indeterminate" },
        { "Limit[(-1)^n, n -> Infinity]", "Indeterminate" },
        { "Limit[(-1/2)^n + (-1)^n, n -> Infinity]", "Indeterminate" },
        { "Limit[((-3)^n + 3^n)/3^n, n -> Infinity]", "Indeterminate" },
        { "Limit[(2^n + (-2)^n)/2^n, n -> Infinity]", "Indeterminate" },
        { "Limit[(-1/2)^n/(1/2)^n, n -> Infinity]", "Indeterminate" },
        /* |f| -> Infinity with a turning phase. */
        { "Limit[(-2)^n, n -> Infinity]", "ComplexInfinity" },
        { "Limit[n (-1)^n, n -> Infinity]", "ComplexInfinity" },
        { "Limit[((-2)^n + 1)/(n + 1), n -> Infinity]", "ComplexInfinity" },
        { "Limit[(1 - r^n)/(1 - r), n -> Infinity, Assumptions -> Abs[r] > 1]", "ComplexInfinity" },
    };
    run_cases(cs, sizeof cs / sizeof cs[0]);
}

/* Dominance between several parametric bases, and directed infinities. */
static void test_dominance(void) {
    static const LimCase cs[] = {
        { "Limit[r^n/n, n -> Infinity, Assumptions -> r > 1]", "Infinity" },
        { "Limit[-r^n/n, n -> Infinity, Assumptions -> r > 1]", "-Infinity" },
        { "Limit[r^n - s^n, n -> Infinity, Assumptions -> r > s > 1]", "Infinity" },
        { "Limit[r^n - n^5, n -> Infinity, Assumptions -> r > 1]", "Infinity" },
        { "Limit[(r^n + 1)/(s^n + 1), n -> Infinity, Assumptions -> r > s > 1]", "Infinity" },
        { "Limit[(r^n + 1)/(s^n + 1), n -> Infinity, Assumptions -> s > r > 1]", "0" },
        { "Limit[(r^n + 1)/(s^n + 1), n -> Infinity, Assumptions -> Abs[r] < 1 && Abs[s] < 1]", "1" },
        { "Limit[(a^n - b^n)/(a^n + b^n), n -> Infinity, Assumptions -> a > b > 0]", "1" },
        { "Limit[(a^n - b^n)/(a^n + b^n), n -> Infinity, Assumptions -> b > a > 0]", "-1" },
        { "Limit[2^n (-1/3)^n, n -> Infinity]", "0" },
        { "Limit[E^(-n) (-1)^n n^3, n -> Infinity]", "0" },
        /* r^2 < 1 is false for r < -1 although r < 1: the modulus test must
         * not reduce X^a < 1 to X < 1 for a negative X. */
        { "Limit[r^(2 n), n -> Infinity, Assumptions -> r < -1]", "ComplexInfinity" },
        { "Limit[1/(1 + r^(2 n)), n -> Infinity, Assumptions -> r < -1]", "0" },
    };
    run_cases(cs, sizeof cs / sizeof cs[0]);
}

static void test_no_leaks(void) {
    assert_eval_leak_free("Limit[(1-r^n)/(1-r), n -> Infinity, Assumptions -> -1 < r < 1]");
    assert_eval_leak_free("Limit[(1 + (-1/2)^n)^n, n -> Infinity]");
    assert_eval_leak_free("Limit[(a^n + b^n)^(1/n), n -> Infinity, Assumptions -> a > b > 0]");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();

    TEST(test_issue_291);
    TEST(test_numeric_bases);
    TEST(test_assumption_bases);
    TEST(test_declines_and_nonexistence);
    TEST(test_dominance);
    TEST(test_no_leaks);

    printf("All limit_expoly tests passed!\n");
    return 0;
}
