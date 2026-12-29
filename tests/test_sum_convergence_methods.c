/*
 * test_sum_convergence_methods.c -- the named tests of SumConvergence's Method
 * option (src/sum/sum_conv_methods.c) and the engine tiers added with them.
 *
 * Semantics under test, shared by every method: the test decides where it is
 * conclusive, its inconclusive region is completed by the Automatic engine,
 * and the input stays unevaluated where the test does not apply or is
 * conclusive nowhere.  Expected values are derived from each test's theorem.
 *
 * check()      exact printed form.
 * held()       unevaluated.
 * consistent() the property test: on a corpus of numeric terms, every method
 *              that decides must agree with Automatic -- a test applied
 *              outside its preconditions shows up here as a contradiction.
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

static void held(const char* input) {
    checks++;
    char* got = eval_str(input);
    if (strncmp(got, "SumConvergence[", 15) != 0) {
        fprintf(stderr, "FAIL (held): %s\n  expected unevaluated, got: %s\n", input, got);
        failures++;
    }
    free(got);
}

/* Every method that decides a corpus term must give Automatic's answer. */
static void consistent(void) {
    checks++;
    const char* prog =
        "Module[{fs, ms, bad = {}},"
        " fs = {1/n, 1/n^2, 3^n n^2/n!, (-1/2)^n, 2^n, (1/2)^n n^10, (n + 3)/((n^2 + 2) (n + 1)),"
        "  HarmonicNumber[n]/((2 n + 1) (3 n + 1)), 1/(n Log[n] Log[Log[n]]),"
        "  1/(n Log[n] Log[Log[n]]^2), (-1)^n/(2 n + 1), n!/n^n, Binomial[2 n, n]/4^n,"
        "  1/n - 1/(n + 1), (-1)^n Log[n]/n, Exp[-n] n^100, 1/Gamma[n/2], ArcTan[n]/n^2,"
        "  Log[1 + 1/n], 1/(n^2 - 4), 1/(n - 3/2), 1/Fibonacci[n], 1/Prime[n], 1/(n Log[n]),"
        "  1/(n Log[n]^2), n^(-1 - 1/n), Sin[1/n], 1 - Cos[1/n], Sin[n]/n, 1/Sqrt[n],"
        "  n/(n^3 + 2 n + 1), 2^n/n!, (2 n)!/(n!^2 5^n), 1/Log[n]^2, (1 + 1/n)^(-n^2),"
        "  (Product[2 k - 1, {k, 1, n}]/Product[2 k, {k, 1, n}])^2,"
        "  (Product[2 k - 1, {k, 1, n}]/Product[2 k, {k, 1, n}])^3};"
        " ms = {\"RatioTest\", \"RootTest\", \"RaabeTest\", \"IntegralTest\", \"GaussTest\","
        "  \"BertrandTest\", {\"BertrandTest\", \"Depth\" -> 2}, \"KummerTest\","
        "  {\"KummerTest\", \"Sequence\" -> n Log[n]}, \"CondensationTest\","
        "  {\"CondensationTest\", \"Sequence\" -> n^2}, \"ErmakoffTest\", \"DirichletTest\","
        "  \"AbelTest\", \"EulerMaclaurinTest\", \"VanDerCorputTest\"};"
        " Do[With[{a = SumConvergence[f, n]},"
        "   If[a === True || a === False,"
        "    Do[With[{r = TimeConstrained[SumConvergence[f, n, Method -> m], 20, $Aborted]},"
        "      If[(r === True || r === False) && r =!= a, AppendTo[bad, {f, m, r}]]], {m, ms}],"
        "    AppendTo[bad, {f, \"Automatic undecided\", a}]]], {f, fs}];"
        " bad]";
    char* got = eval_str(prog);
    if (strcmp(got, "{}") != 0) {
        fprintf(stderr, "FAIL (consistency): methods disagree with Automatic:\n  %s\n", got);
        failures++;
    }
    free(got);
}

int main(void) {
    symtab_init();
    core_init();

    /* ============ M1: Gauss ============ */
    check("SumConvergence[1/n, n, Method -> \"GaussTest\"]", "False");      /* h = 1 decides */
    check("SumConvergence[1/n^2, n, Method -> \"GaussTest\"]", "True");
    check("SumConvergence[(Product[2 k - 1, {k, 1, n}]/Product[2 k, {k, 1, n}])^2, n, "
          "Method -> \"GaussTest\"]", "False");                              /* h = 1 */
    check("SumConvergence[(Product[2 k - 1, {k, 1, n}]/Product[2 k, {k, 1, n}])^3, n, "
          "Method -> \"GaussTest\"]", "True");                               /* h = 3/2 */
    check("SumConvergence[1/n^p, n, Method -> \"GaussTest\", Assumptions -> Element[p, Reals]]",
          "p > 1");
    check("SumConvergence[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!), n, "
          "Method -> \"GaussTest\", Assumptions -> Element[a | b | c, Reals]]", "c > a + b");
    held("SumConvergence[(-1)^n/n, n, Method -> \"GaussTest\"]");           /* not one-signed */
    held("SumConvergence[2^n, n, Method -> \"GaussTest\"]");                 /* ratio -> 2 */
    held("SumConvergence[1/(n Log[n]^2), n, Method -> \"GaussTest\"]");      /* no O(n^-1-d) */
    held("SumConvergence[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!), n, "
         "Method -> \"GaussTest\"]");                                        /* complex a, b, c */

    /* ============ M1: Bertrand / De Morgan ============ */
    check("SumConvergence[1/(n Log[n]^2), n, Method -> \"BertrandTest\"]", "True");
    held("SumConvergence[1/(n Log[n]), n, Method -> \"BertrandTest\"]");    /* B -> 1 */
    held("SumConvergence[1/(n Log[n] Log[Log[n]]^2), n, Method -> \"BertrandTest\"]");
    check("SumConvergence[1/(n Log[n] Log[Log[n]]^2), n, Method -> {\"BertrandTest\", \"Depth\" -> 2}]",
          "True");
    held("SumConvergence[1/(n Log[n] Log[Log[n]]), n, Method -> {\"BertrandTest\", \"Depth\" -> 2}]");
    check("SumConvergence[1/n^2, n, Method -> \"BertrandTest\"]", "True");
    check("SumConvergence[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!), n, "
          "Method -> {\"BertrandTest\", \"Depth\" -> 2}, Assumptions -> Element[a | b | c, Reals]]",
          "c > a + b");

    /* ============ M1: Kummer ============ */
    check("SumConvergence[1/n^2, n, Method -> \"KummerTest\"]", "True");    /* b = n: Raabe */
    held("SumConvergence[1/n, n, Method -> \"KummerTest\"]");               /* rho = 0 */
    check("SumConvergence[1/(n Log[n]^2), n, Method -> {\"KummerTest\", \"Sequence\" -> n Log[n]}]",
          "True");
    held("SumConvergence[1/(n Log[n]), n, Method -> {\"KummerTest\", \"Sequence\" -> n Log[n]}]");
    check("SumConvergence[2^n/n!, n, Method -> {\"KummerTest\", \"Sequence\" -> 1}]", "True");
    held("SumConvergence[1/n^2, n, Method -> {\"KummerTest\", \"Sequence\" -> (#^2 &)}]"); /* rho = 0 */

    /* ============ M1: condensation ============ */
    check("SumConvergence[1/(n Log[n]^2), n, Method -> \"CondensationTest\"]", "True");
    check("SumConvergence[1/(n Log[n]), n, Method -> \"CondensationTest\"]", "False");
    check("SumConvergence[1/n^p, n, Method -> \"CondensationTest\", Assumptions -> p > 0]", "p > 1");
    check("SumConvergence[1/(n Log[n]^2), n, Method -> {\"CondensationTest\", \"Sequence\" -> n^2}]",
          "True");
    held("SumConvergence[Sin[n]/n, n, Method -> \"CondensationTest\"]");   /* not one-signed */

    /* ============ M1: Ermakoff ============ */
    check("SumConvergence[1/(n Log[n] Log[Log[n]]^2), n, Method -> \"ErmakoffTest\"]", "True");
    check("SumConvergence[1/(n Log[n] Log[Log[n]]), n, Method -> \"ErmakoffTest\"]", "False");
    check("SumConvergence[1/n^2, n, Method -> \"ErmakoffTest\"]", "True");
    check("SumConvergence[1/n, n, Method -> \"ErmakoffTest\"]", "False");

    /* ============ M2: Dirichlet / Dedekind ============ */
    check("SumConvergence[Sin[n]/Log[n], n, Method -> \"DirichletTest\"]", "True");
    check("SumConvergence[Sin[n]/n^p, n, Method -> \"DirichletTest\", Assumptions -> Element[p, Reals]]",
          "p > 0");
    check("SumConvergence[(-1)^n/n^p, n, Method -> \"DirichletTest\"]", "Re[p] > 0");
    check("SumConvergence[x^n/n, n, Method -> \"DirichletTest\"]", "Abs[x] <= 1 && x != 1");
    check("SumConvergence[(Mod[n, 3] - 1)/Log[n], n, Method -> \"DirichletTest\"]", "True");
    check("SumConvergence[Sin[n x]/n, n, Method -> \"DedekindTest\"]", "Im[x] == 0");
    held("SumConvergence[1/n^2, n, Method -> \"DirichletTest\"]");      /* no oscillation */

    /* ============ M2: Abel ============ */
    check("SumConvergence[ArcTan[n] (-1)^n/n, n, Method -> \"AbelTest\"]", "True");
    check("SumConvergence[(1 + 1/n)^n/n^2, n, Method -> \"AbelTest\"]", "True");
    held("SumConvergence[1/n^2, n, Method -> \"AbelTest\"]");           /* no bounded factor */

    /* ============ M2: Euler-Maclaurin (Method and Automatic tier) ============ */
    check("SumConvergence[Sin[Sqrt[n]]/n, n, Method -> \"EulerMaclaurinTest\"]", "True");
    check("SumConvergence[Sin[Sqrt[n]]/n, n]", "True");                   /* new in Automatic */
    check("SumConvergence[Sin[n^(1/3)]/Sqrt[n], n]", "False");            /* 1/2 < 1 - 1/3 */
    check("SumConvergence[E^(I Sqrt[n])/n^(3/5), n]", "True");
    check("SumConvergence[1/n^2, n, Method -> \"EulerMaclaurinTest\"]", "True");
    held("SumConvergence[(-1)^n/n, n, Method -> \"EulerMaclaurinTest\"]");   /* not smooth in n */
    held("SumConvergence[Sin[n]/n, n, Method -> \"EulerMaclaurinTest\"]");   /* Int |f'| = oo */

    /* ============ M3: van der Corput ============ */
    /* 0 < e < 1: converges iff alpha > 1 - e (or = with beta < 0) -- exact */
    check("SumConvergence[E^(I Sqrt[n])/n^(2/5), n]", "False");
    check("SumConvergence[E^(I Sqrt[n])/n^(1/2), n]", "False");
    check("SumConvergence[E^(I Sqrt[n])/n^(3/5), n]", "True");
    check("SumConvergence[E^(I Sqrt[n])/(Sqrt[n] Log[n]), n]", "True");
    check("SumConvergence[Sin[n^(1/3)]/n^a, n, Assumptions -> Element[a, Reals]]", "a > 2/3");
    check("SumConvergence[Sin[Sqrt[n]]/n^a, n, Assumptions -> Element[a, Reals]]", "a > 1/2");
    check("SumConvergence[Cos[2 n^(1/4)]/n^(4/5), n]", "True");
    check("SumConvergence[E^(I Sqrt[n]), n]", "False");
    /* 1 < e < 2: alpha > e/2 converges, alpha <= 0 diverges, between open */
    check("SumConvergence[E^(I n^(3/2))/n^(4/5), n]", "True");
    held("SumConvergence[E^(I n^(3/2))/n^(1/2), n]");
    held("SumConvergence[E^(I n^(3/2))/n^(1/2), n, Method -> \"VanDerCorputTest\"]");
    held("SumConvergence[E^(I n^(5/2))/n^(9/10), n]");                 /* 9/10 < 11/12 */
    held("SumConvergence[E^(I n^2)/n, n]");                            /* polynomial phase */

    /* ============ M4: Diophantine (mu(Pi) <= 7.1032...) ============ */
    check("SumConvergence[1/(n^14 Sin[n]^2), n]", "True");             /* 14 > 13.2064 */
    check("SumConvergence[1/(n Sin[n]^2), n]", "False");
    check("SumConvergence[Csc[n]^2/Sqrt[n], n]", "False");
    check("SumConvergence[1/(n^8 Abs[Sin[2 n/3]]), n]", "True");       /* 8 > 7.1032 */
    check("SumConvergence[Cot[n]^2/n^14, n]", "True");
    held("SumConvergence[1/(n^3 Sin[n]^2), n]");                       /* Flint Hills: open */
    held("SumConvergence[1/(n^7 Abs[Sin[n]]), n]");                    /* 7 < 7.1032 */
    held("SumConvergence[Tan[n]^2/n^3, n]");

    /* ============ option syntax ============ */
    held("SumConvergence[1/n^2, n, Method -> {\"GaussTest\", \"Depth\" -> 2}]");     /* no such suboption */
    held("SumConvergence[1/n^2, n, Method -> {\"BertrandTest\", \"Depth\" -> 0}]");
    held("SumConvergence[1/n^2, n, Method -> \"SommerfeldWatson\"]");                 /* rejected */
    check("SumConvergence[x^n/n, n, Method -> \"RootTest\"]", "Abs[x] <= 1 && x != 1");

    consistent();

    if (failures == 0)
        printf("All %d SumConvergence method tests passed!\n", checks);
    else
        fprintf(stderr, "%d/%d SumConvergence method checks FAILED\n", failures, checks);
    return failures ? 1 : 0;
}
