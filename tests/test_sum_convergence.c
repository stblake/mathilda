/*
 * test_sum_convergence.c -- SumConvergence (src/sum/sum_convergence.c and
 * the engine in sum_conv_scale.c / sum_conv_cond.c), Sum's divergence gate
 * through that engine, and Sum[..., GenerateConditions -> True].
 *
 * Expected values are derived from first principles (Gauss / DLMF 16.2 for
 * hypergeometric terms, the p-test and Bertrand's test, Dirichlet with
 * bounded variation, Euler-Maclaurin for slowly oscillating phases), not
 * copied from a reference system.  Where the reference kernel answers
 * differently it is wrong or incomplete, and the case says so (docs:
 * docs/spec/builtins/calculus.md, SumConvergence, "Differences").
 *
 * check()  exact printed form.
 * at()     a parametric answer evaluated at a parameter point must be True
 *          or False as the mathematics says -- inside, outside and ON each
 *          boundary (the boundary is where a condition is easiest to get
 *          wrong).
 * held()   the input stays unevaluated (undecided, never False).
 */

#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;
static int checks = 0;

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "PARSE FAIL: %s\n", input); exit(1); }
    Expr* v = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(v);
    expr_free(v);
    return s;
}

static void check(const char* input, const char* expected) {
    checks++;
    char* got = eval_str(input);
    if (strcmp(got, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        failures++;
    }
    free(got);
}

/* The condition of `sc` with the rules applied: True or False as expected. */
static void at(const char* sc, const char* rules, int expect) {
    checks++;
    size_t n = strlen(sc) + strlen(rules) + 64;
    char* buf = malloc(n);
    snprintf(buf, n, "FullSimplify[(%s) /. %s]", sc, rules);
    char* s = eval_str(buf);
    const char* want = expect ? "True" : "False";
    if (strcmp(s, want) != 0) {
        fprintf(stderr, "FAIL (at): %s at %s\n  expected %s, got %s\n", sc, rules, want, s);
        failures++;
    }
    free(s); free(buf);
}

static void held(const char* input) {
    checks++;
    char* got = eval_str(input);
    if (strncmp(got, "SumConvergence[", 15) != 0) {
        fprintf(stderr, "FAIL (held): %s\n  expected unevaluated, got: %s\n", input, got);
        failures++;
    }
    free(got);
}

static void sum_held(const char* input) {
    checks++;
    char* got = eval_str(input);
    if (strncmp(got, "Sum[", 4) != 0) {
        fprintf(stderr, "FAIL (sum held): %s\n  got: %s\n", input, got);
        failures++;
    }
    free(got);
}

int main(void) {
    symtab_init();
    core_init();

    /* ============ numeric terms (reference documentation inputs) ============ */
    check("SumConvergence[1/n, n]", "False");
    check("SumConvergence[3^n n^2/n!, n]", "True");
    check("SumConvergence[(-1/2)^n, n]", "True");
    check("SumConvergence[2^n, n]", "False");
    check("SumConvergence[(1/2)^n n^10, n]", "True");
    check("SumConvergence[(n + 3)/((n^2 + 2) (n + 1)), n]", "True");
    check("SumConvergence[HarmonicNumber[n]/((2 n + 1) (3 n + 1)), n]", "True");
    check("SumConvergence[PolyGamma[n]/n!, n]", "True");
    check("SumConvergence[Zeta[n] (-1)^n/Log[n], n]", "True");
    check("SumConvergence[Max[1/n, 1/n^2] + UnitStep[7 - n]/n^4, n]", "False");
    check("SumConvergence[Boole[n^2 < 1000] n, n]", "True");
    check("SumConvergence[1/(n Log[n] Log[Log[n]]), n]", "False");
    check("SumConvergence[1/(n Log[n] Log[Log[n]]^2), n]", "True");
    check("SumConvergence[(-1)^n, n]", "False");
    check("SumConvergence[(-1)^n/(2 n + 1), n]", "True");
    check("SumConvergence[Exp[n 2 Pi I/8]/n, n]", "True");
    check("SumConvergence[1/(n^2 + I n + 2 I), n]", "True");
    check("SumConvergence[(4 n)! (1103 + 26390 n)/(n!)^4/396^(4 n), n]", "True");
    check("SumConvergence[n!/n^n, n]", "True");
    check("SumConvergence[Binomial[2 n, n]/4^n, n]", "False");   /* ~ 1/Sqrt[Pi n] */
    check("SumConvergence[1/n - 1/(n + 1), n]", "True");          /* telescoping */
    check("SumConvergence[(-1)^n Log[n]/n, n]", "True");
    check("SumConvergence[(-1)^n/Log[n], n]", "True");
    check("SumConvergence[Exp[-n] n^100, n]", "True");
    check("SumConvergence[1/Gamma[n/2], n]", "True");
    check("SumConvergence[ArcTan[n]/n^2, n]", "True");
    check("SumConvergence[Log[1 + 1/n], n]", "False");
    check("SumConvergence[Mod[n, 3] - 1, n]", "False");
    check("SumConvergence[1/(n^2 - 4), n]", "True");
    check("SumConvergence[1/(n - 3/2), n]", "False");
    check("SumConvergence[1/Fibonacci[n], n]", "True");
    check("SumConvergence[(1 + 1/n)^(-n^2), n]", "True");         /* ~ E^(-n + 1/2) */
    check("SumConvergence[1/Prime[n], n]", "False");               /* ~ 1/(n Log n) */
    check("SumConvergence[1/(n Log[n]), n]", "False");
    check("SumConvergence[n^(-1 - 1/n), n]", "False");
    check("SumConvergence[1/n^(1 + 1/Log[n]), n]", "False");       /* = 1/(E n) */
    /* the reference leaves these unevaluated; decided here */
    check("SumConvergence[Sin[1/n], n]", "False");
    check("SumConvergence[1 - Cos[1/n], n]", "True");
    check("SumConvergence[Sin[n]^2/n, n]", "False");               /* 1/(2n) survives */
    /* conditionally convergent (Dirichlet); SymPy's suite asserts the
     * sin(n)/log(log(n)) case diverges */
    check("SumConvergence[Sin[n]/n, n]", "True");
    check("SumConvergence[Sin[n]/Log[Log[n]], n]", "True");
    check("SumConvergence[(Mod[n, 3] - 1)/Log[n], n]", "True");    /* zero-mean period */
    /* constant terms */
    check("SumConvergence[0, n]", "True");
    check("SumConvergence[5, n]", "False");
    check("SumConvergence[n, x]", "n == 0");

    /* ============ parametric terms ============ */
    check("SumConvergence[1/n^a, n]", "Re[a] > 1");
    check("SumConvergence[1/n^(x + 1), n]", "Re[x] > 0");
    check("SumConvergence[x^n, n]", "Abs[x] < 1");
    check("SumConvergence[1/x^n, n]", "Abs[x] > 1");
    check("SumConvergence[x^n/n!, n]", "True");
    check("SumConvergence[x^n/n, n]", "Abs[x] <= 1 && x != 1");
    check("SumConvergence[x^n/n^2, n]", "Abs[x] <= 1");
    check("SumConvergence[(-1)^n/n^p, n]", "Re[p] > 0");
    check("SumConvergence[Exp[-a n^2], n]", "Re[a] > 0");
    check("SumConvergence[a^Sqrt[n], n]", "Abs[a] < 1");
    check("SumConvergence[a^n/z^n, n]", "Abs[a] < Abs[z]");
    check("SumConvergence[Piecewise[{{a^n, n >= 0}, {b^n, n < 0}}] z^n, n]", "Abs[a] < 1/Abs[z]");
    check("SumConvergence[a^n Exp[-I n w], n]", "Abs[a] < E^(-Im[w])");
    check("SumConvergence[Fibonacci[n] x^n, n]", "Abs[x] < 1/GoldenRatio");
    check("SumConvergence[(x/2)^n + x^(-n), n]", "Abs[x] < 2 && Abs[x] > 1");
    /* terminating at a, b in Z <= 0 (the series is then a polynomial) */
    check("SumConvergence[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!), n]",
          "Re[c] > Re[a + b] || Element[a, Integers] && a <= 0 || Element[b, Integers] && b <= 0");
    /* stress-corpus fixes (2026-12-29) */
    check("SumConvergence[Pochhammer[a, n]/n!, n]", "Re[a] < 0 || Element[a, Integers] && a <= 0");
    check("SumConvergence[Gamma[n + a]/Gamma[n + b], n]", "Re[a - b] < -1");   /* poles, no termination */
    check("SumConvergence[n! x^n, n]", "x == 0");                                /* zero terms at x = 0 */
    check("SumConvergence[Binomial[a, n], n]", "Re[a] > -1 || Element[a, Integers] && a >= 0");
    check("SumConvergence[Cos[Log[n]]/n, n]", "False");
    check("SumConvergence[Cos[Log[n]]/(n Log[n]^2), n]", "True");
    check("SumConvergence[Sin[n] Sin[n + 1]/n, n]", "False");
    check("SumConvergence[HarmonicNumber[n] - Log[n] - EulerGamma, n]", "False");
    check("SumConvergence[1/(n^2 Sin[n]^2), n]", "False");                      /* Dirichlet approximation */
    check("SumConvergence[n! x^n, n, Method -> \"RatioTest\"]", "x == 0");
    check("SumConvergence[(x/(1 + x))^n, n, Method -> \"RootTest\", Assumptions -> Element[x, Reals]]",
          "x > -1/2");
    check("SumConvergence[Pochhammer[a, n]/Pochhammer[b, n], n, Method -> \"RaabeTest\", "
          "Assumptions -> Element[a | b, Reals]] /. {a -> 1/2, b -> 3}", "True");
    check("SumConvergence[1/(n Log[n]^p), n]", "Re[p] > 1");      /* reference: p > 1 */
    /* the case split on a leading coefficient (never assumed nonzero) */
    check("SumConvergence[1/(n + p n^2), n]", "p != 0");
    /* the reference misses the complex boundary points of these */
    check("SumConvergence[x^n/(n 3^n), n]", "Abs[x] <= 3 && x != 3");
    check("SumConvergence[(-3)^n x^(2 n)/n, n]",
          "Abs[x] <= 1/Sqrt[3] && x != -I/Sqrt[3] && x != I/Sqrt[3]");
    check("SumConvergence[Binomial[2 n, n] x^n, n]", "Abs[x] <= 1/4 && x != 1/4");
    check("SumConvergence[n^n x^n/n!, n]", "Abs[x] <= 1/E && x != 1/E");
    check("SumConvergence[(-1)^n x^n/n, n]", "Abs[x] <= 1 && x != -1");
    /* sinusoids of a symbolic frequency */
    check("SumConvergence[Sin[n x]/n, n]", "Im[x] == 0");
    check("SumConvergence[Sin[n x]/n^2, n]", "Im[x] == 0");       /* reference: True */
    check("SumConvergence[Cos[n x]/n, n]", "Im[x] == 0 && NotElement[x/(2 Pi), Integers]");
    check("SumConvergence[Cos[n]/n^p, n]", "Re[p] > 0");
    /* assumptions */
    check("SumConvergence[x^n/(n 3^n), n, Assumptions -> Element[x, Reals]]", "-3 <= x < 3");
    check("SumConvergence[x^n, n, Assumptions -> x > 0]", "x < 1");
    check("SumConvergence[1/n^p, n, Assumptions -> p > 0]", "p > 1");
    check("SumConvergence[1/n^p, n, Assumptions -> Element[p, Reals]]", "p > 1");
    check("SumConvergence[Sin[n x]/n, n, Assumptions -> Element[x, Reals]]", "True");

    /* assumptions settle literals everywhere in the condition (v0.7551) */
    check("SumConvergence[x^n/n^p, n, Assumptions -> p > 1]", "Abs[x] <= 1");
    check("SumConvergence[x^n/n^p, n, Assumptions -> 0 < p <= 1]", "Abs[x] <= 1 && x != 1");
    check("SumConvergence[x^n/n^p, n, Assumptions -> Abs[x] == 1 && x != 1]", "Re[p] > 0");
    check("SumConvergence[(-1)^(k n)/n, n, Assumptions -> Element[k, Integers]]",
          "Element[1/2 (-1 + k), Integers]");                          /* k odd */
    check("SumConvergence[Cos[Pi a n]/n, n, Assumptions -> Element[a, Integers]]",
          "Element[1/2 (-1 + a), Integers]");
    check("SumConvergence[Pochhammer[a, n]/n!, n, Assumptions -> Element[a, Integers]]", "a <= 0");
    check("SumConvergence[Binomial[a, n], n, Assumptions -> Element[a, Integers] && a >= 0]", "True");
    check("SumConvergence[1/(n - a)^2, {n, 1, Infinity}, Assumptions -> Element[a, Integers] && a > 0]",
          "False");
    check("SumConvergence[1/(n - a)^2, {n, 1, Infinity}, Assumptions -> a < 0]", "True");
    check("SumConvergence[Sin[n x]/n^p, n, Assumptions -> Element[x, Reals] && p > 0]", "True");
    check("SumConvergence[n^a/n^b, n, Assumptions -> a > b]", "False");
    check("SumConvergence[Log[n]^q/n^p, n, Assumptions -> p == 1 && q < -1]", "True");

    /* point checks of the parametric answers (truth from the mathematics) */
    {
        const char* c = "SumConvergence[x^n/n^p, n]";
        at(c, "{x -> 1/2, p -> -3}", 1);    /* inside the disk */
        at(c, "{x -> 2, p -> 5}", 0);       /* outside */
        at(c, "{x -> 1, p -> 2}", 1);       /* x = 1: p-series, p > 1 */
        at(c, "{x -> 1, p -> 1}", 0);       /* harmonic */
        at(c, "{x -> -1, p -> 1/2}", 1);    /* Leibniz, conditional */
        at(c, "{x -> I, p -> 1}", 1);       /* Dirichlet on the circle */
        at(c, "{x -> -1, p -> 0}", 0);      /* terms do not tend to 0 */
        at(c, "{x -> 1, p -> 2 + I}", 1);   /* Re p > 1 */
        at(c, "{x -> 1, p -> 1 + I}", 0);   /* Re p = 1, p != 1: still divergent */
        at(c, "{x -> -1, p -> I}", 0);      /* |terms| = 1 */
    }
    {
        /* Bertrand with a complex exponent: Sum Log[n]^q/n^p */
        const char* c = "SumConvergence[Log[n]^q/n^p, n]";
        at(c, "{p -> 2, q -> 7}", 1);
        at(c, "{p -> 1, q -> -2}", 1);      /* 1/(n Log^2 n): reference says no */
        at(c, "{p -> 1, q -> -1}", 0);
        at(c, "{p -> 1 + I, q -> -1/2}", 1);   /* Dirichlet integral in Log n */
        at(c, "{p -> 1 + I, q -> 0}", 0);
        at(c, "{p -> 1/2, q -> -5}", 0);
    }
    {
        const char* c = "SumConvergence[x^n/(n 3^n), n]";
        at(c, "{x -> -3}", 1);
        at(c, "{x -> 3}", 0);
        at(c, "{x -> 3 I}", 1);             /* a complex boundary point */
        at(c, "{x -> 4}", 0);
    }
    {
        const char* c = "SumConvergence[Cos[n x]/n, n]";
        at(c, "{x -> Pi}", 1);              /* alternating harmonic */
        at(c, "{x -> 2 Pi}", 0);            /* harmonic */
        at(c, "{x -> 1}", 1);
        at(c, "{x -> I}", 0);               /* grows like E^n */
    }
    {
        const char* c = "SumConvergence[1/(n + p n^2), n]";
        at(c, "{p -> 0}", 0);
        at(c, "{p -> -7}", 1);
    }

    /* ============ forms ============ */
    check("SumConvergence[1/n^2, {n}]", "True");
    check("SumConvergence[1/n^2, {n, 1, Infinity}]", "True");
    check("SumConvergence[1/n^2, {n, 0, Infinity}]", "False");     /* 1/0 in range */
    check("SumConvergence[1/Log[n], {n, 1, Infinity}]", "False");
    check("SumConvergence[1/(n - a)^2, {n, 5, Infinity}]", "NotElement[a, Integers] || a < 5");
    check("SumConvergence[1/n^3, {n, a, Infinity}]", "NotElement[a, Integers] || a > 0");
    check("SumConvergence[1/(3 n + a)^2, {n, 1, Infinity}]", "NotElement[1/3 a, Integers] || a > -3");
    check("SumConvergence[1/(3 n + a)^2, {n, -1, Infinity}]", "NotElement[1/3 a, Integers] || a > 3");
    check("SumConvergence[1/(3 n + a)^2, {n, -Infinity, Infinity}]", "NotElement[1/3 a, Integers]");
    check("SumConvergence[1/n^2, n, Direction -> -1]", "True");
    check("SumConvergence[x^n, n, Direction -> -1]", "Abs[x] > 1");

    /* ============ multiple sums ============ */
    check("SumConvergence[a^n b^m, {n, m}]", "Abs[a] < 1 && Abs[b] < 1");
    check("SumConvergence[1/(n^2 m^2), {n, m}]", "True");
    check("SumConvergence[1/(n^2 m^2), {n, 1, Infinity}, {m, 1, Infinity}]", "True");
    check("SumConvergence[1/(n^2 + m^2), {n, m}]", "False");       /* degree 2 = dimension */
    check("SumConvergence[1/(n + m)^p, {n, m}]", "Re[p] > 2");
    check("SumConvergence[1/(n^2 + m^3), {n, m}]", "True");        /* 1/2 + 1/3 < 1 */
    check("SumConvergence[1/(n^2 + m^2)^2, {n, m}]", "True");
    check("SumConvergence[1/(n + m^2), {n, m}]", "False");         /* 1 + 1/2 > 1 */
    check("SumConvergence[1/(n^p + m^q), {n, m}, Assumptions -> p > 0 && q > 0]",
          "p > 1 && q > p/(-1 + p)");

    /* ============ Method ============ */
    check("SumConvergence[a^n/n!, n, Method -> \"RatioTest\"]", "True");
    check("SumConvergence[(2 n + 1)!/((5 n)! n), n, Method -> \"RatioTest\"]", "True");
    held("SumConvergence[1/n, n, Method -> \"RatioTest\"]");       /* inconclusive */
    check("SumConvergence[x^n/n, n, Method -> \"RootTest\"]", "Abs[x] <= 1 && x != 1");
    check("SumConvergence[((2 n + 3)/(5 n - 4))^n, n, Method -> \"RootTest\"]", "True");
    held("SumConvergence[(1 - 1/n)^n, n, Method -> \"RootTest\"]");
    check("SumConvergence[n/(n^3 + 2 n + 1), n, Method -> \"RaabeTest\"]", "True");
    check("SumConvergence[1/Sqrt[n], n, Method -> \"RaabeTest\"]", "False");
    check("SumConvergence[Product[2 k - 1, {k, 1, n}]/Product[2 k, {k, 1, n}], n, "
          "Method -> \"RaabeTest\"]", "False");
    held("SumConvergence[x^n, n, Method -> \"RaabeTest\"]");
    check("SumConvergence[1/Log[n]^2, n, Method -> \"IntegralTest\"]", "False");
    check("SumConvergence[1/(n Log[n] Log[Log[n]]^2), n, Method -> \"IntegralTest\"]", "True");
    held("SumConvergence[1/Prime[n], n, Method -> \"IntegralTest\"]");
    held("SumConvergence[x^n, n, Method -> \"Foo\"]");

    /* ============ undecided: never False ============ */
    held("SumConvergence[f[n], n]");
    held("SumConvergence[1/(n^3 Sin[n]^2), n]");     /* Flint Hills: open */
    held("SumConvergence[Exp[I n^2]/n, n]");         /* a Weyl sum */
    held("SumConvergence[1/(n^a + n^b), n]");
    held("SumConvergence[x^n y^m/(n + m)!, {n, m}]");

    /* ============ Sum: the gate and GenerateConditions ============ */
    sum_held("Sum[Sin[n]^2/n, {n, 1, Infinity}]");
    check("Sum[x^n, {n, 0, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[1/(1 - x), Abs[x] < 1]");
    check("Sum[x^n/n, {n, 1, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[-Log[1 - x], Abs[x] <= 1 && x != 1]");
    check("Sum[1/n^s, {n, 1, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[Zeta[s], Re[s] > 1]");
    check("Sum[1/n^2, {n, 1, Infinity}, GenerateConditions -> True]", "1/6 Pi^2");
    check("Sum[x^n, {n, 0, Infinity}]", "1/(1 - x)");             /* default: no condition */
    /* divergent under the assumptions: held with Sum::div, not the continuation */
    sum_held("Sum[x^n, {n, 0, Infinity}, Assumptions -> x > 1, GenerateConditions -> True]");
    /* Stirling: |k! E^k/k^k| ~ Sqrt[2 Pi k] grows, so Sum::div; the alternating
     * reciprocal converges conditionally and stays held.  Neither may recurse:
     * -(-E)^k split and re-merged in Times until $RecursionLimit::reclim. */
    check("Quiet[Check[Sum[(-1)^k k! E^k/k^k, {k, 1, Infinity}], \"div\", Sum::div]]", "\"div\"");
    check("Quiet[Check[Sum[(-1)^k k! E^k/k^k, {k, 1, Infinity}], \"reclim\", $RecursionLimit::reclim], Sum::div]",
          "Sum[(-1)^k Factorial[k] E^k/k^k, {k, 1, Infinity}]");
    check("Check[Sum[(-1)^k k^k/(k! E^k), {k, 1, Infinity}], \"fired\"]",
          "Sum[(-1)^k k^k/(Factorial[k] E^k), {k, 1, Infinity}]");
    /* a double sum carries both conditions, once each */
    check("Sum[x^i y^j, {i, 0, Infinity}, {j, 0, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[1/((1 - x) (1 - y)), Abs[y] < 1 && Abs[x] < 1]");

    if (failures == 0)
        printf("All %d SumConvergence tests passed!\n", checks);
    else
        fprintf(stderr, "%d/%d SumConvergence checks FAILED\n", failures, checks);
    return failures ? 1 : 0;
}
