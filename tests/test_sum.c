/*
 * test_sum.c -- Sum (Stages 0-3) and DifferenceDelta.
 *
 * Uses an explicit aborting checker rather than assert_eval_eq because libc
 * assert() compiles out under -DNDEBUG (Release).  check() compares the
 * InputForm string of the evaluated input against an expected string;
 * oracle() cross-checks a symbolic closed form against direct finite
 * expansion at a concrete bound.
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
#include <time.h>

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
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  got:      %s\n",
                input, expected, got);
        failures++;
    }
    free(got);
}

/* Cross-check mathematical equality: Simplify[(a) - (b)] must be 0.  Robust to
 * the two sides being printed in different (but equivalent) forms. */
static void same(const char* a, const char* b) {
    checks++;
    size_t n = strlen(a) + strlen(b) + 32;
    char* buf = malloc(n);
    snprintf(buf, n, "Simplify[(%s) - (%s)]", a, b);
    char* s = eval_str(buf);
    if (strcmp(s, "0") != 0) {
        fprintf(stderr, "FAIL (oracle): %s  vs  %s\n  Simplify[diff] = %s\n",
                a, b, s);
        failures++;
    }
    free(s); free(buf);
}

/* Regression: a finite Sum whose summand is a LARGE expression must ENUMERATE,
 * not run the closed-form cascade (Polynomial/Gosper/Rational -> Cancel/
 * PolynomialGCD/Expand/FLINT) over the giant body once per stage.  Here each
 * z[[i]] carries the whole 20-vector, so the held body Part[z, i] hides its
 * true size behind the symbol z.  Before the fix, building a 20-term rotated-
 * Rastrigin-style objective this way took MINUTES (the cascade churned over the
 * vector and failed before falling through to the expansion); it is now
 * sub-millisecond.  A 3 s ceiling separates the two regimes with a wide margin
 * without being machine-sensitive (correct answers alone cannot catch this --
 * both paths return the same expansion). */
static void check_large_body_sum_fast(void) {
    checks++;
    Expr* p = parse_expression(
        "z = Table[Sum[(i + j) x[j], {j, 1, 20}], {i, 1, 20}];");
    if (p) { expr_free(evaluate(p)); expr_free(p); }
    clock_t t0 = clock();
    char* got = eval_str(
        "LeafCount[Sum[z[[i]]^2 - 10 Cos[2 Pi z[[i]]], {i, 1, 20}]] > 100");
    double secs = (double)(clock() - t0) / (double)CLOCKS_PER_SEC;
    if (strcmp(got, "True") != 0) {
        fprintf(stderr, "FAIL: large-body finite Sum gave %s (expected True)\n", got);
        failures++;
    } else if (secs > 3.0) {
        fprintf(stderr, "FAIL: large-body finite Sum took %.2f s -- closed-form "
                        "cascade not skipped for a short range\n", secs);
        failures++;
    }
    free(got);
    /* z was assigned above; clear it so later checks see a clean symbol. */
    { Expr* q = parse_expression("Clear[z]"); if (q) { expr_free(evaluate(q)); expr_free(q); } }
}

int main(void) {
    symtab_init();
    core_init();

    /* ---- Stage 0: finite explicit expansion ---- */
    /* An in-flight Throw / Abort ends the enumeration at once: the terms
     * after it are never evaluated (before, every remaining term ran -- and a
     * TimeConstrained timeout's Abort[] let the loop run on until the
     * backstop unwound it, leaking every term). */
    check("Reap[Catch[Sum[If[k == 3, Throw[-k], Sow[k]; k], {k, 6}]]]", "{-3, {{1, 2}}}");
    check("Reap[CheckAbort[Sum[If[k == 3, Abort[], Sow[k]; k], {k, 6}], ab]]", "{ab, {{1, 2}}}");
    check("Reap[Catch[Sum[If[k == 3, Throw[-k], Sow[k]; k], {k, {1, 2, 3, 4, 5}}]]]", "{-3, {{1, 2}}}");
    /* A finite range is enumerated, as in the reference: the closed form
     * evaluated the body at a SYMBOLIC index, wrong for a body that takes the
     * index apart (v0.6055; values checked against the reference). */
    check("Sum[Length[Delete[{2, 3, 4}, m]], {m, 1, 3}]", "6");
    check("sdt[a_, b_] := 4; Sum[sdt @@ Delete[{2, 3, 4}, m], {m, 1, 3}]", "12");
    check("Sum[(-1)^(m + 1) sdt @@ Delete[{2, 3, 4}, m], {m, 1, 3}]", "4");
    check("Sum[x^i, {i, 0, 5}]", "1 + x + x^2 + x^3 + x^4 + x^5");
    /* each term evaluated exactly once (the compiled path's probe is reused) */
    check("scnt = 0; sh[k_] := (scnt++; k); Sum[sh[m], {m, 1, 3}]; scnt", "3");
    check("scnt = 0; Sum[(-1)^m sh[m], {m, 1, 4}]; scnt", "4");
    /* Gosper's SolveAlways also solves for a PARAMETER of the summand (x -> -1
     * for Binomial[3, k] x^k); an antidifference valid at that value alone was
     * returned, so these were 0 and -x^3. */
    check("Sum[Binomial[3, k] x^k, {k, 0, 3}]", "1 + 3 x + 3 x^2 + x^3");
    check("Sum[Binomial[3, k] x^k, {k, 0, 2}]", "1 + 3 x + 3 x^2");
    check("Expand[(x + 2)^60] === Sum[Binomial[60, k] x^k 2^(60 - k), {k, 0, 60}]", "True");
    check("Check[Sum[Binomial[3, k] x^k, {k, 0, 3}], $Failed] === 1 + 3 x + 3 x^2 + x^3", "True");
    same("Sum[k k!, {k, 0, n}]", "(n + 1)! - 1");
    check("Sum[i, {i, 1, 10}]", "55");
    check("Sum[i^2, {i, 1, 100}]", "338350");
    check("Sum[2^i, {i, 0, 10}]", "2047");
    check("Sum[1/i, {i, 1, 5}]", "137/60");
    check("Sum[i, {i, 2, 10, 2}]", "30");
    check("Sum[i, {i, {1, 3, 5}}]", "9");
    check("Sum[i, {i, {2, 3, 5, 7}}]", "17");
    check("Sum[i j, {i, 1, 3}, {j, 1, 3}]", "36");
    /* outer bound depends on inner variable */
    check("Sum[f[i, j], {i, 1, 3}, {j, 1, i}]",
          "f[1, 1] + f[2, 1] + f[2, 2] + f[3, 1] + f[3, 2] + f[3, 3]");
    check("Sum[f[i], {i, 1, 5}]", "f[1] + f[2] + f[3] + f[4] + f[5]");
    /* symbolic body over a symbolic list */
    check("Sum[f[i], {i, {a, b, c}}]", "f[a] + f[b] + f[c]");
    /* unsummable symbolic-bound case stays held */
    check("Sum[f[i], {i, 1, n}]", "Sum[f[i], {i, 1, n}]");

    /* ---- Stage 1: polynomial ---- */
    check("Sum[i, {i, 1, n}]", "1/2 n (1 + n)");
    check("Sum[i^2, {i, 1, n}]", "1/6 n (1 + n) (1 + 2 n)");
    check("Sum[i^3, {i, 1, n}]", "1/4 n^2 (1 + n)^2");
    check("Sum[i^2, i]", "1/6 (-1 + i) i (-1 + 2 i)");
    check("Sum[i, i]", "1/2 (-1 + i) i");
    /* oracle: closed form at n=7 equals direct finite sum */
    same("Sum[i^2, {i, 1, n}] /. n -> 7", "Sum[i^2, {i, 1, 7}]");
    same("Sum[i^4, {i, 1, n}] /. n -> 9", "Sum[i^4, {i, 1, 9}]");
    same("Sum[i^3 + (i + 3)^5, {i, 1, n}] /. n -> 6",
         "Sum[i^3 + (i + 3)^5, {i, 1, 6}]");

    /* ---- Stage 2: geometric / polynomial-exponential ---- */
    check("Sum[a^i, i]", "a^i/(-1 + a)");
    check("Sum[2^i, i]", "2^i");
    check("Sum[q1^i q2^i, i]", "(q1 q2)^i/(-1 + q1 q2)");
    same("Sum[a^i, {i, 0, n}] /. {a -> 3, n -> 5}", "Sum[3^i, {i, 0, 5}]");
    same("Sum[i 2^i, {i, 1, n}] /. n -> 6", "Sum[i 2^i, {i, 1, 6}]");
    same("Sum[i^2 a^i, {i, 0, n}] /. {a -> 2, n -> 4}",
         "Sum[i^2 2^i, {i, 0, 4}]");

    /* ---- Stage 3: Gosper + DifferenceDelta ---- */
    check("Sum[k k!, k]", "Factorial[k]");
    check("Sum[k k!, {k, 1, n}]", "-1 + Factorial[1 + n]");
    check("Sum[1/(i (i + 1)), i]", "-1/i");
    same("Sum[1/(i (i + 1)), {i, 1, n}] /. n -> 8", "Sum[1/(i (i + 1)), {i, 1, 8}]");
    same("Sum[1/(i (i + 1) (i + 2)), {i, 1, n}] /. n -> 7",
         "Sum[1/(i (i + 1) (i + 2)), {i, 1, 7}]");
    /* DifferenceDelta is the left inverse of indefinite Sum */
    same("DifferenceDelta[Sum[k k!, k], k]", "k k!");
    same("DifferenceDelta[Sum[1/(i (i + 1)), i], i]", "1/(i (i + 1))");
    check("DifferenceDelta[i^2, i]", "1 + 2 i");

    /* Var-dependent radical summands are not hypergeometric: Gosper must reject
     * them up front rather than let its term-ratio Simplify diverge.  Before the
     * has_var_radical guard, the inner sum of the nested cases below hung the
     * evaluator (Thomson-problem repulsion energy).  Indefinite: Gosper declines,
     * the sum stays held.  Nested finite: the outer closed-form attempt declines
     * and the sum expands term-by-term. */
    check("Sum[1/Sqrt[k^2 + 1], k]", "Sum[1/Sqrt[k^2 + 1], k]");
    check("Length[Sum[1/Sqrt[(a[i] - a[j])^2 + 1], {i, 1, 4}, {j, i + 1, 5}]]", "10");
    check("Sum[1/Sqrt[(i - j)^2 + 1], {i, 1, 3}, {j, i + 1, 4}]",
          "3/Sqrt[2] + 2/Sqrt[5] + 1/Sqrt[10]");

    /* ---- Closed-form-first on wide finite numeric ranges ----
     * A unit-step integer range with a polynomial/geometric body must
     * telescope via the closed form (independent of span width) instead of
     * expanding term-by-term, while keeping the exact same value. */
    check("Sum[3/2 i^2 - i/2, {i, -10000, 10000}]", "1000150005000");
    check("Sum[i^2, {i, 1, 100000}]", "333338333350000");
    check("Sum[2^i, {i, 0, 100}]", "2535301200456458802993406410751");
    /* gates that must still force expansion / correct edge results */
    check("Sum[i^2, {i, 5, 1}]", "0");          /* empty ascending range -> 0 */
    check("Sum[i^2, {i, 0, 10, 2}]", "220");    /* step != 1 -> expansion     */
    check("Sum[If[i > 2, i, -i], {i, 1, 5}]", "9"); /* non-poly body -> expand */
    /* outer binding of the iterator must not leak into the closed form */
    check("i = 7; Sum[i^2, {i, 1, 4}]", "30");
    check("Clear[i]; i", "i");
    /* symbolic-bound sum with a non-unit step has no step-aware closed form:
     * it must stay held, NOT collapse to the wrong unit-step result. */
    check("Sum[i, {i, 1, n, 2}]", "Sum[i, {i, 1, n, 2}]");
    check("Sum[i^2, {i, 1, n, 3}]", "Sum[i^2, {i, 1, n, 3}]");

    /* ---- Infinite hypergeometric series (Sum`Hypergeometric) ---- */
    check("Sum[z^k/k!, {k, 0, Infinity}]", "E^z");        /* 0F0 -> E^z      */
    check("Sum[1/k!, {k, 0, Infinity}]", "E");
    check("Sum[x^k, {k, 0, Infinity}]", "1/(1 - x)");      /* geometric (1F0) */
    /* Cosh[2 Sqrt[z/4]] == Cosh[Sqrt[z]] is correct but Simplify cannot reduce
     * the nested radical; verify numerically instead. */
    check("Chop[N[((Sum[z^k/(2 k)!, {k, 0, Infinity}]) - Cosh[Sqrt[z]]) /. z -> 2]]", "0");
    same("Sum[1/(2 k + 1)!, {k, 0, Infinity}]", "Sinh[1]");
    same("Sum[z^k/k!, {k, 1, Infinity}]", "E^z - 1");      /* via 1F1 reduction */
    /* divergent series must stay unevaluated, NOT return an analytic
     * continuation (Sum[2^k] is Infinity, never 1/(1-2) = -1). */
    check("Sum[2^k, {k, 0, Infinity}]", "Sum[2^k, {k, 0, Infinity}]");
    check("Sum[k, {k, 1, Infinity}]", "Sum[k, {k, 1, Infinity}]");

    /* ---- Infinite polynomial * geometric, |r| < 1 (Sum`Geometric) ----
     * p(k) r^k with |r| < 1 sums to the exact rational -F(imin) since the
     * boundary term q(n+1) r^(n+1) -> 0.  Recognised for every surface form of
     * the exponential (2^(-k), 1/2^k, (1/2)^k, ...). */
    check("Sum[k^2/2^k, {k, 1, Infinity}]", "6");
    check("Sum[k^2/2^k, {k, 0, Infinity}]", "6");
    check("Sum[k^3/2^k, {k, 0, Infinity}]", "26");
    check("Sum[1/2^k, {k, 0, Infinity}]", "2");
    check("Sum[k/3^k, {k, 1, Infinity}]", "3/4");
    check("Sum[(2/3)^k, {k, 0, Infinity}]", "3");
    /* high-degree closed form matches a long truncation (numeric cross-check) */
    check("Chop[N[Sum[k^5/2^k, {k, 1, Infinity}] - Sum[k^5/2^k, {k, 1, 200}]]]", "0");
    /* |r| >= 1 diverges: stays held, never a false analytic continuation */
    check("Sum[k 2^k, {k, 0, Infinity}]", "Sum[k 2^k, {k, 0, Infinity}]");

    /* ---- Binomial / hypergeometric-term sums (Sum`Hypergeometric) ----
     * Binomials expand to factorials so the term ratio is rational; the
     * central-binomial 2F1 family then collapses to an elementary closed form. */
    same("Sum[2^k/Binomial[2 k, k], {k, 1, Infinity}]", "1 + Pi/2");
    same("Sum[2^k/Binomial[2 k, k], {k, 0, Infinity}]", "2 + Pi/2");
    same("Sum[1/Binomial[2 k, k], {k, 0, Infinity}]", "4/3 + 2 Pi/(9 Sqrt[3])");

    /* Very-well-poised Ramanujan 1/Pi series (table-backed VWP 4F3). */
    check("Sum[(4 k + 1) Binomial[2 k, k]^3/(-64)^k, {k, 0, Infinity}]", "2/Pi");

    /* Large-summand finite Sum must enumerate, not churn the closed-form
     * cascade over the giant body (rotated-Rastrigin build regression). */
    check_large_body_sum_fast();

    /* A finite Sum whose body applies an integer-membership predicate to the
     * index (EvenQ/OddQ/PrimeQ/... fold to a definite Boolean for a SYMBOLIC
     * index) must ENUMERATE: the closed-form cascade evaluates the body
     * symbolically, collapsing the conditional and telescoping the wrong summand
     * (this gave Sum[If[EvenQ[k],k,-k],{k,1,10}] = -55 instead of 5). */
    check("Sum[If[EvenQ[k], k, -k], {k, 1, 10}]", "5");
    /* The index as a Part position: at a symbolic j, D[a^2, {a, b}[[j]]] folds
     * to 0 against the unevaluated Part, so the closed form summed 0. */
    check("Sum[D[a^2 + b^2, {a, b}[[j]]], {j, 1, 2}]", "2 a + 2 b");
    check("Sum[If[OddQ[k], k, -k], {k, 1, 10}]", "-5");
    check("Sum[Boole[EvenQ[k]] k, {k, 1, 10}]", "30");
    check("Sum[Boole[PrimeQ[k]], {k, 1, 20}]", "8");
    check("Sum[If[IntegerQ[k], k^2, 0], {k, 1, 5}]", "55");
    /* A predicate applied only to CONSTANTS folds identically per term, so the
     * closed form is still valid and must NOT be blocked. */
    check("Sum[If[PrimeQ[7], k, -k], {k, 1, 10}]", "55");

    /* A single-element iterator {c}, as in the reference: a real c is c
     * copies of the summand, each evaluated separately (Floor[c] of them, none
     * for c <= 0); a free symbol n is the indefinite sum Sum[f, n]; anything
     * else (a string, -n, a non-real number) is Sum::vloc / Sum::iterb and
     * stays unevaluated.  Bare Sum[f, 3] (no braces) stays unevaluated. */
    check("Sum[a, {3}]", "3 a");
    check("Sum[a, {0}]", "0");
    check("Sum[a, {-2}]", "0");
    check("Sum[a, {2.5}]", "2 a");
    check("Sum[a, {Pi}]", "3 a");
    check("Sum[a, {3/2}]", "a");
    check("Sum[a, {1 + 2}]", "3 a");
    check("Sum[a, {x, 2}, {3}]", "6 a");
    check("Sum[i j, {i, 2}, {3}]", "9 j");
    check("Sum[Sum[b, {2}], {3}]", "6 b");
    check("Sum[a, {10^9}]", "1000000000 a");
    check("Sum[a, {n}]", "a n");
    check("Sum[n^2, {n}] === Sum[n^2, n]", "True");
    check("Module[{m = 4}, Sum[a, {m}]]", "4 a");
    check("Block[{k = 0}, {Sum[k++, {4}], k}]", "{6, 4}");
    check("Module[{r}, SeedRandom[1]; r = Table[Sum[RandomInteger[{1, 10^6}], {3}], {5}]; Length[Union[r]]]", "5");
    check("Quiet[Sum[a, {-n}]]", "Sum[a, {-n}]");
    check("Check[Sum[a, {-n}], \"msg\"]", "\"msg\"");
    check("Check[Sum[a, {3 + I}], \"msg\"]", "\"msg\"");
    check("Sum[a, 3]", "Sum[a, 3]");
    /* the private dummy iterator never leaks into an answer */
    check("FreeQ[{Sum[f[q], {2}], Sum[a, {m}]}, _Symbol?(StringMatchQ[SymbolName[#], \"count$*\"] &)]", "True");

    /* Sum`Hurwitz: Sum c (a k + b)^-s = c a^-s Zeta[s, k0 + b/a] for any
     * non-integer or symbolic order, first in the cascade.  An exponent with
     * a huge denominator ran Factor on k^(10^13 + 1) (Factor::lrgexp,
     * $RecursionLimit) and Simplify for minutes; no stage closed even
     * Sum[1/k^(3/2)].  Re s > 1 and Re q > 0 are decided exactly (never on a
     * rounded double) or returned as the condition. */
    check("Check[Sum[1/k^(1 + 10^-13), {k, 1, Infinity}] === Zeta[1 + 10^-13], msg]", "True");
    check("Sum[k^(-1 - 10^-13), {k, 1, Infinity}] === Zeta[1 + 10^-13]", "True");
    check("Sum[1/k^(1 + 1/12345678901), {k, 1, Infinity}] === Zeta[1 + 1/12345678901]", "True");
    /* (10^20 + 1)/10^20 is 1. as a double: the p-test read the harmonic series
     * and held the sum with Sum::div */
    check("Check[Sum[1/k^((10^20 + 1)/10^20), {k, 1, Infinity}] === Zeta[1 + 10^-20], msg]", "True");
    check("Abs[N[Sum[1/(2 k + 1)^(1 + 10^-9), {k, 0, Infinity}], 30]/"
          "N[(1 - 2^(-1 - 10^-9)) Zeta[1 + 10^-9], 30] - 1] < 10^-25", "True");
    check("Abs[N[Sum[1/(2 k + 1)^(1 + 10^-9), {k, 1, Infinity}], 30]/"
          "N[(1 - 2^(-1 - 10^-9)) Zeta[1 + 10^-9] - 1, 30] - 1] < 10^-25", "True");
    check("Sum[1/k^(3/2), {k, 1, Infinity}] === Zeta[3/2]", "True");
    check("Sum[x/k^(3/2), {k, 5, Infinity}] === x Zeta[3/2, 5]", "True");
    check("Sum[1/(3 k + 2)^(5/2), {k, 0, Infinity}] === 3^(-5/2) Zeta[5/2, 2/3]", "True");
    check("Sum[1/k^(3/2 + 2 I), {k, 1, Infinity}] === Zeta[3/2 + 2 I]", "True");
    check("Abs[Sum[1/k^1.5, {k, 1, Infinity}] - 2.612375348685488] < 10^-12", "True");
    check("Sum[1/k^s, {k, 1, Infinity}] === ConditionalExpression[Zeta[s], Re[s] > 1]", "True");
    check("Sum[1/k^(p/q), {k, 1, Infinity}] === ConditionalExpression[Zeta[p/q], Re[p/q] > 1]", "True");
    check("Sum[1/(3 k + 2)^s, {k, 0, Infinity}] === "
          "ConditionalExpression[3^-s Zeta[s, 2/3], Re[s] > 1]", "True");
    check("Sum[1/(k + a)^s, {k, 0, Infinity}] === "
          "ConditionalExpression[Zeta[s, a], Re[s] > 1 && Re[a] > 0]", "True");
    check("Assuming[s > 2, Sum[1/k^s, {k, 1, Infinity}]]", "Zeta[s]");
    /* outside the identity's region: divergent, the continuation is not the sum */
    check("Head[Quiet[Sum[1/k^(1/2), {k, 1, Infinity}]]]", "Sum");
    check("Head[Sum[1/k^(1 + I), {k, 1, Infinity}]]", "Sum");
    check("Head[Sum[1/k^(1/3 + 2 I), {k, 1, Infinity}]]", "Sum");
    /* a base reaching the negative axis breaks the principal-power split */
    check("Head[Sum[1/(1 - 2 k)^(3/2), {k, 1, Infinity}]]", "Sum");
    /* a term on a pole of a fractional power: a series with an infinite
     * term does not converge -- held with Sum::div (review W10; it was
     * ComplexInfinity) */
    check("Check[Sum[1/k^(3/2), {k, 0, Infinity}], \"div\"]", "\"div\"");
    check("Head[Quiet[Sum[1/(k - 3)^(3/2), {k, 1, Infinity}]]]", "Sum");
    /* integer orders stay with Sum`Rational's reduced forms */
    check("Sum[1/(2 k + 1)^2, {k, 0, Infinity}] === Pi^2/8", "True");

    /* A summand free of the index is the same constant c in every term: a
     * zero is that zero over any range (infinite at either end, stepped,
     * symbolic), any other c over an infinite range is Sum::div and held.
     * Sum[0, {j, 0, Infinity}] stayed unevaluated and over {j, -Infinity,
     * Infinity} it was Indeterminate. */
    check("Sum[0, {j, 0, Infinity}]", "0");
    check("Sum[0 j, {j, 0, Infinity}]", "0");
    check("Sum[j - j, {j, 1, Infinity}]", "0");
    check("Sum[0, {j, 0, Infinity}, {k, 0, Infinity}]", "0");
    check("Sum[0, {j, -Infinity, Infinity}]", "0");
    check("Sum[0, {j, -Infinity, 5}]", "0");
    check("Sum[0, {j, 0, Infinity, 2}]", "0");
    check("Sum[0, {j, a, Infinity}]", "0");
    check("Sum[0, {j, 1, n}]", "0");
    check("Sum[0., {j, 0, Infinity}] === 0.", "True");
    check("Product[1, {j, 1, Infinity}]", "1");
    check("Product[1, {j, -Infinity, Infinity}]", "1");
    check("Quiet[Sum[c, {j, 0, Infinity}]]", "Sum[c, {j, 0, Infinity}]");
    check("Check[Sum[c, {j, 0, Infinity}], \"div\"]", "\"div\"");
    check("Check[Sum[2, {j, 1, Infinity}], \"div\"]", "\"div\"");
    check("Check[Sum[c, {j, -Infinity, Infinity}], \"div\"]", "\"div\"");
    check("Sum[c, {j, 1, n}]", "c n");

    /* Issue 149: Sum/Product localise their iterator for ALL of their work on
     * the held body, not only the enumeration.  A recursive call made while
     * the outer Sum has m = 4 reaches an inner Sum over the same m; its body
     * analysis used to evaluate {a, b, c}[[4]] (Part::partw, and Check took
     * the failure branch).  Each Check below must take the success branch:
     * no message at all. */
    check("bad149[x_] := If[Length[x] > 2, Sum[g[Part[x, m]] * bad149[Delete[x, m]], "
          "{m, Length[x]}], 1]; "
          "good149[x_] := If[Length[x] > 2, Table[g[Part[x, m]] * good149[Delete[x, m]], "
          "{m, Length[x]}], 1]; "
          "alsogood149[x_] := Module[{m}, If[Length[x] > 2, "
          "Table[g[Part[x, m]] * alsogood149[Delete[x, m]], {m, Length[x]}], 1]]; "
          "{Check[bad149[{a, b, c, d}]; True, False, Part::partw], "
          "Check[good149[{a, b, c, d}]; True, False, Part::partw], "
          "Check[alsogood149[{a, b, c, d}]; True, False, Part::partw]}",
          "{True, True, True}");
    check("Check[bad149[{a, b, c, d}], $Failed] === "
          "g[d] (g[a] + g[b] + g[c]) + g[c] (g[a] + g[b] + g[d]) + "
          "g[b] (g[a] + g[c] + g[d]) + g[a] (g[b] + g[c] + g[d])", "True");
    check("prod149[x_] := If[Length[x] > 2, Product[g[Part[x, m]] + prod149[Delete[x, m]], "
          "{m, Length[x]}], 1]; Check[prod149[{a, b, c, d}]; True, False]", "True");
    check("do149[x_] := If[Length[x] > 2, Do[do149[Delete[x, m]]; g[Part[x, m]], "
          "{m, Length[x]}], 1]; Check[do149[{a, b, c, d}]; True, False]", "True");
    check("nest149[x_] := If[Length[x] > 2, Sum[Sum[g[Part[x, m]] h[Part[x, j]] "
          "nest149[Delete[x, m]], {j, Length[x]}], {m, Length[x]}], 1]; "
          "Check[nest149[{a, b, c, d}]; True, False]", "True");
    check("multi149[x_] := If[Length[x] > 2, Sum[g[Part[x, m]] h[Part[x, j]] "
          "multi149[Delete[x, m]], {m, Length[x]}, {j, Length[x]}], 1]; "
          "Check[multi149[{a, b, c, d}]; True, False]", "True");
    /* an outer binding of the index reaches neither the body analyses nor the
     * convergence tests (a constant summand would be Sum::div) */
    check("Check[Block[{m = 4}, Sum[g[Part[{a, b, c}, m]], {m, 3}]], $Failed]",
          "g[a] + g[b] + g[c]");
    check("Check[Block[{k = 4}, Sum[1/k^2, {k, 1, Infinity}]], $Failed] === Pi^2/6", "True");
    check("Check[Block[{k = 4}, Sum[2^k, {k, -Infinity, 0}]], $Failed]", "2");
    check("Check[Block[{m = 4}, Product[g[Part[{a, b, c}, m]], {m, 3}]], $Failed]",
          "g[a] g[b] g[c]");
    check("Check[Block[{k = 4}, Product[1 - 1/(k + 1)^2, {k, 1, Infinity}]], $Failed]", "1/2");
    /* the bounds still see the outer value; the iterator is restored after */
    check("Block[{k = 3}, {Sum[k, {k, 1, k}], Product[k, {k, 1, k}], k}]", "{6, 6, 3}");
    /* a symbolic upper limit with a recursive body still has its closed form */
    check("fs149[x_] := If[Length[x] > 1, Sum[g[x[[1]]] fs149[Rest[x]] i^2, {i, 1, n}], 1]; "
          "Check[fs149[{a, b, c}], $Failed] === "
          "(n^2 (1 + n)^2 (1 + 2 n)^2 g[a] g[b])/36", "True");

    /* ---- Issue #150: Gosper's polynomial equation went to SolveAlways,
     * which solved for the summand's PARAMETERS too: a nonlinear Groebner
     * computation, 30-60 s per sum (Vandermonde timed out), before the term
     * was found not Gosper-summable.  It is now a linear system in the
     * coefficients only.  The 20 s budget is ~500x the time they take now. */
    check("TimeConstrained[Sum`Gosper[Binomial[n, k] p^k q^(n - k), k], 20, $TimedOut]",
          "Sum`Gosper[p^k q^(-k + n) Binomial[n, k], k]");
    check("TimeConstrained[Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}], 20, $TimedOut] =!= $TimedOut",
          "True");
    check("TimeConstrained[Sum[Binomial[m, k] Binomial[n, r - k], {k, 0, r}], 20, $TimedOut] =!= $TimedOut",
          "True");
    check("TimeConstrained[Sum[Binomial[n, k] Binomial[m, k], {k, 0, n}], 20, $TimedOut] =!= $TimedOut",
          "True");
    /* a denominator in a parameter that is not a bound symbol is the generic
     * answer (Binomial[n + 1, m + 1] - Binomial[0, m + 1]) */
    same("Sum[Binomial[k, m], {k, 0, n}]", "Binomial[n + 1, m + 1] - Binomial[0, m + 1]");
    /* a denominator in the bound symbol still declines (n = 0 edge) */
    check("Sum`Gosper[(-1)^k Binomial[n, k], k, 0, n]", "Sum`Gosper[(-1)^k Binomial[n, k], k, 0, n]");

    /* ---- #150: the pFq stage on a finite symbolic bound ----
     * natural boundary off by a few terms at either end, presentation for an
     * integer bound symbol, verification against enumeration */
    check("Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}]", "(p + q)^n");
    check("Sum[Binomial[n, k] a^k b^(n - k) c, {k, 0, n}]", "(a + b)^n c");
    check("Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n - 1}]", "-p^n + (p + q)^n");
    check("Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n + 1}]", "(p + q)^n");
    check("Sum[Binomial[n, k] p^k q^(n - k), {k, 1, n}]", "-q^n + (p + q)^n");
    check("Sum[Binomial[n, k], {k, 1, n}]", "-1 + 2^n");
    check("Sum[k Binomial[n, k] p^k q^(n - k), {k, 0, n}]", "n p (p + q)^(-1 + n)");
    check("Sum[Binomial[n, k] p^k (1 - p)^(n - k) k, {k, 0, n}]", "n p");
    check("Sum[Binomial[n, k] p^k (1 - p)^(n - k) k^2, {k, 0, n}]", "n p (1 - p + n p)");
    check("Sum[Binomial[n, k]^2, {k, 0, n}]", "Binomial[2 n, n]");
    check("Sum[Binomial[m, k] Binomial[n, r - k], {k, 0, r}]", "Binomial[m + n, r]");
    check("Sum[Binomial[n, k] Binomial[m, k], {k, 0, n}]", "Binomial[m + n, m]");
    /* 2^(2 n - 1) is 1/2 at n = 0, where the sum is 1: the closed form is
     * patched there (review W12) */
    check("Sum[Binomial[2 n, 2 k], {k, 0, n}]", "2^(-1 + 2 n) + 1/2 KroneckerDelta[0, n]");
    check("Sum[Binomial[n, k] (-1)^k/(k + 1), {k, 0, n}]", "1/(1 + n)");
    /* Kummer's formula is a Gamma ratio with poles at every integer n: it
     * fails the enumeration check and the sum stays unevaluated (it was
     * returned, Indeterminate at every n) */
    check("Sum[(-1)^k Binomial[n, k]^2, {k, 0, n}]", "Sum[(-1)^k Binomial[n, k]^2, {k, 0, n}]");
    /* internal probes at poles stay silent (Check sees no message) */
    check("Check[Sum[Binomial[n, k] p^k q^(n - k), {k, 1, n}], fail]", "-q^n + (p + q)^n");

    /* ---- #150: Zeilberger + Hyper (Sum`Zeilberger) ----
     * creative telescoping finds the recurrence, Hyper its hypergeometric
     * solutions, initial values fix the combination, enumeration checks it */
    check("Sum[Binomial[n, k]/(k + 1), {k, 0, n}]", "(-1 + 2^(1 + n))/(1 + n)");
    check("Sum[Binomial[n + k, k]/2^k, {k, 0, n}]", "2^n");
    check("Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}, Method -> \"Zeilberger\"]", "(p + q)^n");
    check("Sum`Zeilberger[Binomial[n, k]^2, k, 0, n]", "Binomial[2 n, n]");
    check("Sum`Zeilberger[Binomial[n, k], k, 1, n]", "-1 + 2^n");
    check("Sum`Zeilberger[Binomial[n, k] p^k q^(n - k), k, 0, n]", "(p + q)^n");
    same("Sum[Binomial[2 n, k], {k, 0, n}]", "(4^n + Binomial[2 n, n])/2");
    /* a recurrence with no hypergeometric solution over Q(params) (Franel),
     * or one the sum is not a combination of: unevaluated, never wrong */
    check("Sum`Zeilberger[Binomial[n, k]^3, k, 0, n]",
          "Sum`Zeilberger[Binomial[n, k]^3, k, 0, n]");
    check("Sum[k!, {k, 0, n}]", "Sum[Factorial[k], {k, 0, n}]");
    check("Sum[1/Binomial[n, k], {k, 0, n}]", "Sum[1/Binomial[n, k], {k, 0, n}]");
    check("Sum`Zeilberger[(-1)^k Binomial[n, k]^2, k, 0, 2 n]",
          "Sum`Zeilberger[(-1)^k Binomial[n, k]^2, k, 0, 2 n]");
    check("Check[Sum[Binomial[n, k]/(k + 1), {k, 0, n}], fail]", "(-1 + 2^(1 + n))/(1 + n)");
    /* the sum is (-1)^n n! StirlingS2[2, n]: -1 at n = 1, 2 at n = 2, 0 after
     * -- Zeilberger's 0 held only from n = 3 (review W9) */
    check("Check[Sum[Binomial[n, k] (-1)^k k^2, {k, 0, n}], fail]",
          "-KroneckerDelta[1, n] + 2 KroneckerDelta[2, n]");

    /* ---- #279: Sum`Tail -- a sum to a symbolic bound as the whole series
     * minus its hypergeometric tail t(k + 1) pFq(...), the pFq reduced by
     * FunctionExpand where that is no larger ---- */
    check("Sum[1/n!, {n, 0, k}]", "(E Gamma[1 + k, 1])/Factorial[k]");
    check("Sum[x^n/n!, {n, 0, k}]", "(E^x Gamma[1 + k, x])/Factorial[k]");
    check("Sum[(-1)^n/n!, {n, 0, k}]", "Gamma[1 + k, -1]/(E Factorial[k])");
    check("Sum[3^n/n!, {n, 2, k}]", "-4 + (E^3 Gamma[1 + k, 3])/Factorial[k]");
    check("Sum[1/(n! (n + 3)), {n, 0, k}]", "-2 + (-2 - k + E Gamma[4 + k, 1])/Factorial[3 + k]");
    check("Sum[(-1)^n/(2 n + 1), {n, 0, k}]",
          "1/4 (Pi + (-1)^k (-PolyGamma[0, 1/4 (3 + 2 k)] + PolyGamma[0, 1/4 (5 + 2 k)]))");
    check("Sum[(-1)^n/(n + 1), {n, 0, k}]",
          "Log[2] + 1/2 (-1)^k (-PolyGamma[0, 1/2 (2 + k)] + PolyGamma[0, 1/2 (3 + k)])");
    check("Sum[1/(2 n)!, {n, 0, k}]",
          "Cosh[1] - HypergeometricPFQ[{1}, {3/2 + k, 2 + k}, 1/4]/Factorial[2 (1 + k)]");
    check("Sum[1/n!^2, {n, 0, k}]",
          "BesselI[0, 2] - HypergeometricPFQ[{1}, {2 + k, 2 + k}, 1]/Factorial[1 + k]^2");
    /* the pFq a stage reads off is presented reduced */
    check("Sum[1/n!^2, {n, 0, Infinity}]", "BesselI[0, 2]");
    /* a divergent series has no tail: unevaluated */
    check("Sum[2^n/n, {n, 1, k}]", "Sum[2^n/n, {n, 1, k}]");
    check("Sum[k!, {k, 0, n}]", "Sum[Factorial[k], {k, 0, n}]");
    /* a bilateral series no stage closes is f(0) plus its two halves
     * (it was Indeterminate) */
    check("Sum[1/(n^2 + 1), {n, -Infinity, Infinity}]", "Pi Coth[Pi]");
    check("Sum[1/(k + 1/2)^2, {k, -Infinity, Infinity}]", "Pi^2");
    /* review W1 (2026-12-29): a bilateral series that no stage closes is
     * held, never Indeterminate -- the hypergeometric stage shifted
     * k -> k - Infinity and the split kept its Indeterminate */
    check("Head[Sum[Sinc[k], {k, -Infinity, Infinity}]]", "Sum");
    check("Head[Sum[x^Abs[k], {k, -Infinity, Infinity}]]", "Sum");
    /* fix campaign 2: the bilateral closed forms (sum_bilateral.c) --
     * residues of Pi Cot[Pi k] R(k) (Pi Csc for (-1)^k R(k)) at the poles of
     * R, and theta functions for Gaussian summands */
    check("Sum[1/(k^2 + a^2), {k, -Infinity, Infinity}]", "(Pi Coth[a Pi])/a");
    check("Sum[(-1)^k/(k^2 + a^2), {k, -Infinity, Infinity}]", "(Pi Csch[a Pi])/a");
    check("Sum[(-1)^k/(k^2 + 1), {k, -Infinity, Infinity}]", "Pi Csch[Pi]");
    check("Sum[q^(k^2), {k, -Infinity, Infinity}]", "EllipticTheta[3, 0, q]");
    check("Sum[E^(-k^2), {k, -Infinity, Infinity}]", "EllipticTheta[3, 0, 1/E]");
    check("Sum[(-1)^k 2^(-k^2), {k, -Infinity, Infinity}]", "EllipticTheta[4, 0, 1/2]");
    check("Sum[q^(k^2) z^k, {k, -Infinity, Infinity}]", "EllipticTheta[3, (-1/2*I) Log[z], q]");
    check("Abs[Sum[Exp[-0.5 k^2], {k, -Infinity, Infinity}] - 2.5066282880429924] < 10^-12", "True");
    check("Sum[1/(k + a)^2, {k, -Infinity, Infinity}]", "Pi^2 Csc[a Pi]^2");
    check("Sum[(-1)^k/(k + a), {k, -Infinity, Infinity}]", "Pi Csc[a Pi]");
    check("Sum[1/((k^2 + 1) (k^2 + 4)), {k, -Infinity, Infinity}]", "1/12 Pi (3 Coth[Pi] - Tanh[Pi])");
    check("Sum[(1 + k^2)^(-2), {k, -Infinity, Infinity}]", "1/2 Pi (Coth[Pi] + Pi Csch[Pi]^2)");
    check("Sum[(-1)^k/(k + 1/3), {k, -Infinity, Infinity}]", "(2 Pi)/Sqrt[3]");
    /* each value against a partial sum: radical and RootSum forms */
    check("Abs[N[Sum[1/(k^4 + 1), {k, -Infinity, Infinity}]] - 2.1569551593342713] < 10^-10", "True");
    check("Abs[N[Sum[(k + 1)/(k^3 + 3), {k, -Infinity, Infinity}]] - 2.0886288492216316] < 10^-10", "True");
    check("Abs[N[Sum[1/(k^6 + 2), {k, -Infinity, Infinity}]] - 1.2003980579368014] < 10^-10", "True");
    check("Abs[N[Sum[(-1)^k/(k^5 + 1/2), {k, -Infinity, Infinity}]] - 3.3323726025262772] < 10^-10", "True");
    check("Abs[N[Sum[k^2/(k^2 + 1)^3, {k, -Infinity, Infinity}]] - 0.34508170029772087] < 10^-10", "True");
    /* a pole on the integers: a term is 1/0, Sum::div */
    check("Check[Sum[1/k^2, {k, -Infinity, Infinity}], \"div\"]", "\"div\"");
    check("Check[Sum[1/(k^2 - 4), {k, -Infinity, Infinity}], \"div\"]", "\"div\"");
    /* GenerateConditions: no pole on Z, |q| < 1 */
    check("Sum[1/(k^2 + a^2), {k, -Infinity, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[(Pi Coth[a Pi])/a, NotElement[I a, Integers]]");
    check("Sum[1/(k + a)^2, {k, -Infinity, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[Pi^2 Csc[a Pi]^2, NotElement[a, Integers]]");
    check("Sum[q^(k^2), {k, -Infinity, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[EllipticTheta[3, 0, q], Abs[q] < 1]");
    check("Sum[q^(k^2) z^k, {k, -Infinity, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[EllipticTheta[3, (-1/2*I) Log[z], q], Abs[q] < 1]");
    /* review W5: Assumptions decide convergence without GenerateConditions
     * -- a divergent series is held (Sum::div), not given its continuation */
    check("Head[Quiet[Sum[x^k, {k, 0, Infinity}, Assumptions -> x < -1]]]", "Sum");
    check("Head[Quiet[Sum[x^k/k, {k, 1, Infinity}, Assumptions -> x < -1]]]", "Sum");
    check("Head[Quiet[Sum[Binomial[n, k], {k, 0, Infinity}, Assumptions -> n < -1]]]", "Sum");
    check("Head[Quiet[Sum[Exp[a k], {k, 0, Infinity}, Assumptions -> a > 0]]]", "Sum");
    check("Head[Quiet[Sum[1/k^s, {k, 1, Infinity}, Assumptions -> s < 1]]]", "Sum");
    check("Check[Sum[x^k, {k, 0, Infinity}, Assumptions -> x < -1], \"div\"]", "\"div\"");
    check("Sum[x^k, {k, 0, Infinity}, Assumptions -> 0 < x < 1]", "1/(1 - x)");
    check("Sum[x^k/k!, {k, 0, Infinity}, Assumptions -> x > 0]", "E^x");
    /* review W7: a first term that is a combinatorial zero at integer
     * parameters (Binomial[0, j]) is not read off (it was 0 at j = 2); the
     * series is summed from its natural start k = j, under the condition
     * that makes the terms below it vanish (at j = 1/2 no term vanishes and
     * the series is another function) */
    check("Sum[Binomial[k, j] x^k, {k, 0, Infinity}]",
          "ConditionalExpression[(1 - x)^(-1 - j) x^j, Element[j, Integers] && j >= 0]");
    check("Sum[Binomial[k, j] x^k, {k, 1, Infinity}]",
          "ConditionalExpression[(1 - x)^(-1 - j) x^j, Element[j, Integers] && j >= 1]");
    check("Sum[Binomial[n, k] Binomial[k, j], {k, 0, n}]",
          "ConditionalExpression[2^(-j + n) Binomial[n, j], Element[j, Integers] && j >= 0]");
    check("Assuming[Element[j, Integers] && j >= 0, Sum[Binomial[k, j] x^k, {k, 0, Infinity}]]",
          "(1 - x)^(-1 - j) x^j");
    check("Sum[Binomial[k, j] x^k, {k, 0, Infinity}, Assumptions -> Element[j, Integers] && j >= 0]",
          "(1 - x)^(-1 - j) x^j");
    check("Table[Normal[Sum[Binomial[n, k] Binomial[k, j], {k, 0, n}]] /. {j -> jj, n -> nn}, {jj, 0, 3}, {nn, 0, 4}] == "
          "Table[Sum[Binomial[nn, k] Binomial[k, jj], {k, 0, nn}], {jj, 0, 3}, {nn, 0, 4}]", "True");
    /* review W8: the hockey stick from k = 0 -- Gosper's antidifference
     * contracted to Binomial[k, m + 1]; exact for every m (the second term is
     * 0 for integer m >= 0, 1 at m = -1, and the generic value elsewhere) */
    check("Sum[Binomial[k, m], {k, 0, n}]", "-Binomial[0, 1 + m] + Binomial[1 + n, 1 + m]");
    check("Table[(Sum[Binomial[k, m], {k, 0, n}] /. {m -> mm, n -> nn}) - "
          "Sum[Binomial[k, mm], {k, 0, nn}], {mm, -2, 4}, {nn, 0, 5}] == Table[0, {7}, {6}]", "True");
    check("Sum[Binomial[k, m], k]", "Binomial[k, 1 + m]");
    /* review W8: no 0^(-1 - m) continuation (divergent for integer m >= 0);
     * the hockey stick with two bound symbols is verified, else held */
    check("Head[Sum[Binomial[k, m], {k, m, Infinity}]]", "Sum");
    check("FreeQ[Sum[Binomial[k, m], {k, m, n}], Power[0, _]]", "True");
    check("Sum[Binomial[k, 3], {k, 3, 6}]", "35");
    /* review W9: 0^(n - 2) is KroneckerDelta; a closed form wrong at a small
     * index or at an integer combinatorial parameter is rejected */
    check("Table[Sum[Binomial[n, k] Binomial[k, 2] (-1)^k, {k, 0, n}], {n, 0, 5}]",
          "{0, 0, 1, 0, 0, 0}");
    check("Table[Sum[Binomial[n, k] Binomial[k, 2] (-1)^k, {k, 0, n}] /. n -> nn, {nn, 0, 5}]",
          "{0, 0, 1, 0, 0, 0}");
    /* Zeilberger's Sin[m Pi]/((m - n) Pi) is rejected; summed from the
     * natural start k = m it is (-1)^m KroneckerDelta[n, m] for integer m */
    check("Sum[Binomial[n, k] Binomial[k, m] (-1)^k, {k, 0, n}]",
          "ConditionalExpression[(-1)^m Binomial[n, m] KroneckerDelta[0, -m + n], "
          "Element[m, Integers] && m >= 0]");
    check("Table[Sum[(-1)^k Binomial[2 n, k], {k, 0, n}] /. n -> nn, {nn, 0, 4}]",
          "{1, -1, 3, -10, 35}");
    check("Table[Sum[Binomial[2 n, 2 k], {k, 0, n}] /. n -> nn, {nn, 0, 4}]",
          "{1, 2, 8, 32, 128}");
    /* review: an unknown option is Sum::optx and the sum stays held (Options[Sum]
     * lists the reference's six); an unknown Method string holds silently, as
     * in the reference; a string option name is the symbol's option */
    check("Quiet[Check[Sum[k, {k, 1, 3}, Foo -> 1], \"optx\", Sum::optx]]", "\"optx\"");
    check("Quiet[Sum[k, {k, 1, 3}, Foo :> 1]]", "Sum[k, {k, 1, 3}, Foo :> 1]");
    check("Quiet[Sum[i j, {i, 1, 2}, {j, 1, 3}, Bar -> 2]]", "Sum[i j, {i, 1, 2}, {j, 1, 3}, Bar -> 2]");
    check("Sum[k, {k, 1, 3}, Method -> \"Bogus\"]", "Sum[k, {k, 1, 3}, Method -> \"Bogus\"]");
    check("Sum[i j, {i, 1, 2}, {j, 1, 3}, Method -> Automatic, VerifyConvergence -> False, "
          "Regularization -> None, GeneratedParameters -> None]", "18");
    check("Sum[k, {k, 1, 3}, {Method -> Automatic}]", "6");
    check("Expand[Sum[k, {k, 1, n}, \"Method\" -> \"Gosper\"]]", "1/2 n + 1/2 n^2");
    check("Length[Options[Sum]]", "6");
    /* review W10: GenerateConditions excludes a pole on the lattice */
    check("Sum[1/(k + a)^2, {k, 0, Infinity}, GenerateConditions -> True]",
          "ConditionalExpression[Zeta[2, a], !(Element[a, Integers] && a <= 0)]");
    /* plain: the generic value, unconditioned; a numeric pole on the range
     * is Sum::div (it was ComplexInfinity) */
    check("Sum[1/(k + a)^2, {k, 0, Infinity}]", "Zeta[2, a]");
    check("Check[Sum[1/(k - 3)^2, {k, 0, Infinity}], \"div\"]", "\"div\"");
    check("Head[Quiet[Sum[1/(k - 3)^2, {k, 0, Infinity}]]]", "Sum");
    check("Quiet[Sum[1/(k - 3)^2, {k, 0, 10}]]", "ComplexInfinity");
    /* an odd order at a parameter not known to have Re[a] > 0 is written in
     * digammas: Zeta[3, a] (and LerchPhi[-1, 3, a]) read ((k + a)^2)^(-3/2),
     * which flips the sign of the terms with k + a < 0 -- Zeta[3, -5/2] is
     * 16.77, the series 0.0541 */
    check("Sum[1/(k + a)^3, {k, 0, Infinity}]", "-1/2 PolyGamma[2, a]");
    check("Abs[N[Sum[1/(k + a)^3, {k, 0, Infinity}] /. a -> -5/2] - 0.054102025820863672] < 10^-12", "True");
    check("Abs[N[Sum[1/(k + a)^3, {k, 0, Infinity}] /. a -> -3/2 - 2 I] - "
          "(0.0019346847656488812 - 0.061929059705761236 I)] < 10^-12", "True");
    check("Abs[N[Sum[(-1)^k/(k + a)^3, {k, 0, Infinity}] /. a -> -5/2] + 15.519272873778658748] < 10^-10", "True");
    check("Sum[1/(k + 1/2)^3, {k, 0, Infinity}]", "7 Zeta[3]");
    /* S-W5: a Sum held under Assuming stays held -- Block's value is final
     * when it mentions no blocked symbol; the Assumptions option is in force
     * as $Assumptions, so both spellings agree */
    check("Head[Quiet[Assuming[x > 1, Sum[x^k, {k, 0, Infinity}]]]]", "Sum");
    check("Head[Quiet[Block[{$Assumptions = x > 1}, Sum[x^k, {k, 0, Infinity}]]]]", "Sum");
    check("Check[Assuming[x < -1, Sum[x^k/k, {k, 1, Infinity}]], \"div\"]", "\"div\"");
    check("Assuming[Abs[x] < 1, Sum[x^k, {k, 0, Infinity}]]", "1/(1 - x)");
    check("Sum[1/k^s, {k, 1, Infinity}, Assumptions -> s > 2]", "Zeta[s]");
    check("x$blk = 5; r$blk = Block[{x$blk}, x$blk + y]; Clear[x$blk]; r$blk", "5 + y");
    /* review W11: a -Infinity lower bound generates its condition */
    check("Sum[x^k, {k, -Infinity, 0}, GenerateConditions -> True]",
          "ConditionalExpression[1/(1 - 1/x), Abs[x] > 1]");
    check("Head[Quiet[Sum[x^k, {k, -Infinity, 0}, Assumptions -> 0 < x < 1]]]", "Sum");
    /* review W2: a machine geometric ratio is solved symbolically and
     * substituted into the factored (Eulerian) form -- the float
     * coefficients cancelled to Indeterminate / ComplexInfinity / 5% off.
     * Truths: PolyLog[-d, r], evaluated exactly then numerically. */
    check("Abs[Sum[0.99^k k^10, {k, 0, Infinity}]/N[PolyLog[-10, 99/100]] - 1] < 10^-10", "True");
    check("Abs[Sum[0.99^k k^6, {k, 0, Infinity}]/N[PolyLog[-6, 99/100]] - 1] < 10^-10", "True");
    check("Abs[Sum[0.99^k k^5, {k, 0, Infinity}]/N[PolyLog[-5, 99/100]] - 1] < 10^-10", "True");
    check("Abs[Sum[0.9^k k^9, {k, 0, Infinity}]/N[PolyLog[-9, 9/10]] - 1] < 10^-10", "True");
    check("Abs[(Sum[0.99^k k^2, {k, 0, n}] /. n -> 50)/Sum[0.99^k k^2, {k, 0, 50}] - 1] < 10^-8", "True");
    /* review W3: the infinite rational stage declines a machine summand (the
     * Coth form cancels at a tiny machine parameter; it was -5551.1);
     * truth Zeta[2] - eps Zeta[4] + ... */
    check("Abs[Sum[1/(k^2 + 10.^-20), {k, 1, Infinity}] - N[Pi^2/6]] < 10^-12", "True");
    check("Abs[Sum[1/(k^2 + 10.^-12), {k, 1, Infinity}] - N[Pi^2/6 - 10^-12 Pi^4/90]] < 10^-12", "True");
    check("Abs[Sum[1/(k^2 + 10.^-8), {k, 1, Infinity}] - N[Pi^2/6 - 10^-8 Pi^4/90]] < 10^-12", "True");

    if (failures) {
        fprintf(stderr, "\n%d/%d sum checks FAILED\n", failures, checks);
        return 1;
    }
    printf("All %d sum tests passed!\n", checks);
    return 0;
}
