/*
 * test_product.c -- Product (Stages 0-3): finite expansion, Telescoping,
 * Rational (Pochhammer/Gamma), Geometric, the Method polyalgorithm, and the
 * multiplicative edge cases (empty/reversed range -> 1).
 *
 * check()  compares the InputForm string against an expected canonical string
 *          (reserved for cases whose output form is canonical).
 * same()   cross-checks mathematical equality via Simplify[(a)-(b)] == 0
 *          (robust to Pochhammer/Gamma vs rational output forms).
 * oracle() substitutes the symbolic bound n -> {0..8} into a closed form and
 *          compares it to the direct finite expansion -- the multiplicative
 *          ground truth (n=0 exercises the empty-product == 1 convention).
 */

#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include "compile/autocompile.h"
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
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  got:      %s\n",
                input, expected, got);
        failures++;
    }
    free(got);
}

static void same(const char* a, const char* b) {
    checks++;
    size_t n = strlen(a) + strlen(b) + 32;
    char* buf = malloc(n);
    snprintf(buf, n, "Simplify[(%s) - (%s)]", a, b);
    char* s = eval_str(buf);
    if (strcmp(s, "0") != 0) {
        fprintf(stderr, "FAIL (oracle): %s  vs  %s\n  Simplify[diff] = %s\n", a, b, s);
        failures++;
    }
    free(s); free(buf);
}

/* Substitute n -> {0..8} into a symbolic closed form `closed_n` and compare to
 * the direct finite expansion produced by `finite_fmt` (one %d for the bound
 * that `n` controls).  Both sides evaluate to exact numbers. */
/* `n_start` is the smallest n the closed form covers: for a product whose
 * range starts at lo, the natural domain is n >= lo-1 (below that the range is
 * already empty and the closed form's continuation may diverge). */
static void oracle_from(const char* closed_n, const char* finite_fmt, int n_start) {
    for (int N = n_start; N <= 8; N++) {
        char a[768], b[768], buf[1700];
        snprintf(a, sizeof a, "(%s) /. n -> %d", closed_n, N);
        snprintf(b, sizeof b, finite_fmt, N);
        snprintf(buf, sizeof buf, "Simplify[(%s) - (%s)]", a, b);
        char* s = eval_str(buf);
        if (strcmp(s, "0") != 0) {
            fprintf(stderr, "FAIL (oracle n=%d): %s\n  vs %s\n  diff = %s\n",
                    N, closed_n, b, s);
            failures++;
        }
        checks++;
        free(s);
    }
}

/* `prod` (a Product over a symbolic bound n, written with the parameters
 * a, x, q) must close -- no Product left -- and the closed form must agree,
 * to 25 digits after substituting a, x, q, with the explicit finite product
 * at every n in [n0, n1] (n0 is usually the empty range). */
static void closes(const char* prod, int n0, int n1) {
    checks++;
    char buf[2400];
    snprintf(buf, sizeof buf,
        "With[{cf = %s, s = {a -> 7/3, x -> 3/10, q -> 2/7}}, "
        "{FreeQ[cf, Product], And @@ Table[TrueQ[Abs[N[(cf /. s /. n -> j) - "
        "ReleaseHold[Hold[%s] /. s /. n -> j], 40]] < 10^-25], {j, %d, %d}]}]",
        prod, prod, n0, n1);
    char* r = eval_str(buf);
    if (strcmp(r, "{True, True}") != 0) {
        char* cf = eval_str(prod);
        fprintf(stderr, "FAIL (closes): %s\n  got %s  closed form: %s\n", prod, r, cf);
        free(cf);
        failures++;
    }
    free(r);
}

/* Default oracle: lower bound 1, so n >= 0 (n=0 is the empty product == 1). */
static void oracle(const char* closed_n, const char* finite_fmt) {
    oracle_from(closed_n, finite_fmt, 0);
}

int main(void) {
    symtab_init();
    core_init();

    /* ---- Stage 0: finite explicit expansion ---- */
    /* An in-flight Throw / Abort ends the enumeration at once: the terms
     * after it are never evaluated (before, every remaining term ran -- and a
     * TimeConstrained timeout's Abort[] let the loop run on until the
     * backstop unwound it, leaking every term). */
    check("Reap[Catch[Product[If[k == 3, Throw[-k], Sow[k]; k], {k, 6}]]]", "{-3, {{1, 2}}}");
    check("Reap[CheckAbort[Product[If[k == 3, Abort[], Sow[k]; k], {k, 6}], ab]]", "{ab, {{1, 2}}}");
    check("Reap[Catch[Product[If[k == 3, Throw[-k], Sow[k]; k], {k, {1, 2, 3, 4, 5}}]]]", "{-3, {{1, 2}}}");
    check("Product[k, {k, 1, 5}]", "120");
    check("Product[i^2, {i, 1, 6}]", "518400");
    check("Product[2, {k, 1, 3}]", "8");
    check("Product[3, {k, 1, 4}]", "81");
    check("Product[1/i, {i, 1, 4}]", "1/24");
    check("Product[i, {i, 2, 10, 2}]", "3840");        /* 2*4*6*8*10 */
    check("Product[f[i], {i, 1, 4}]", "f[1] f[2] f[3] f[4]");
    check("Product[f[i], {i, 1, 4, 2}]", "f[1] f[3]"); /* step 2 */
    check("Product[f[i], {i, {a, b, c}}]", "f[a] f[b] f[c]");
    check("Product[k, {k, {2, 3, 5}}]", "30");
    /* A finite Product whose body applies an integer-membership predicate to the
     * index must ENUMERATE, not run the closed-form cascade over the body
     * evaluated at the symbolic index (EvenQ[k] folds to False there, collapsing
     * the conditional): this gave Product[If[EvenQ[k],k,1],{k,1,4}] = 1, not 8. */
    check("Product[If[EvenQ[k], k, 1], {k, 1, 4}]", "8");    /* 2*4 */
    /* Part index: D[a^2 b, {a, b}[[j]]] folded to 0 at a symbolic j. */
    check("Product[D[a^2 b, Part[{a, b}, j]], {j, 1, 2}]", "2 a^3 b");
    check("Product[If[PrimeQ[k], k, 1], {k, 2, 5}]", "30");  /* 2*3*5 */
    /* empty / reversed range -> multiplicative identity 1 (NOT 0) */
    check("Product[k, {k, 1, 0}]", "1");
    check("Product[k, {k, 5, 1}]", "1");
    check("Product[i^2, {i, 3, 2}]", "1");
    /* multiple iterators: prod_i prod_j (i j) = (1*2)(2*4) = 16 */
    check("Product[i j, {i, 1, 2}, {j, 1, 2}]", "16");
    check("Product[f[i, j], {i, 1, 2}, {j, 1, 2}]",
          "f[1, 1] f[1, 2] f[2, 1] f[2, 2]");
    /* outer bound depends on inner variable */
    check("Product[f[i, j], {i, 1, 3}, {j, 1, i}]",
          "f[1, 1] f[2, 1] f[2, 2] f[3, 1] f[3, 2] f[3, 3]");
    /* attributes + degenerate calls stay unevaluated */
    check("MemberQ[Attributes[Product], HoldAll]", "True");
    check("MemberQ[Attributes[Product], Protected]", "True");
    check("Product[f]", "Product[f]");
    check("Product[k, {k, 1, n}, Method -> \"Bogus\"]",
          "Product[k, {k, 1, n}, Method -> \"Bogus\"]");
    /* an unknown option is Product::optx and the product stays held */
    check("Quiet[Check[Product[k, {k, 1, 3}, Foo -> 1], \"optx\", Product::optx]]", "\"optx\"");
    check("Quiet[Product[k, {k, 1, 3}, Foo -> 1]]", "Product[k, {k, 1, 3}, Foo -> 1]");
    check("Product[k, {k, 1, 4}, Assumptions -> x > 0, VerifyConvergence -> True]", "24");
    check("Length[Options[Product]]", "6");
    /* closed-form-first on a wide unit-step numeric range (no per-term blowup) */
    check("Product[k, {k, 1, 50}]",
          "30414093201713378043612608166064768844377641568960512000000000000");

    /* ---- Stage 1: Telescoping (Gamma-free rational anti-quotient) ---- */
    check("Product[1 + 1/k, {k, 1, n}]", "1 + n");
    check("Product[1/k + 1, {k, 1, n}]", "1 + n");
    same("Product[k/(k + 1), {k, 1, n}]", "1/(1 + n)");
    oracle("Product[1 + 1/k, {k, 1, n}]", "Product[1 + 1/k, {k, 1, %d}]");
    oracle("Product[k/(k + 1), {k, 1, n}]", "Product[k/(k + 1), {k, 1, %d}]");
    oracle_from("Product[1 - 1/k^2, {k, 2, n}]", "Product[1 - 1/k^2, {k, 2, %d}]", 1);
    oracle("Product[(k + 1)/(k + 2), {k, 1, n}]", "Product[(k + 1)/(k + 2), {k, 1, %d}]");
    /* Method -> "Telescoping" forces the stage and yields Gamma-free output */
    check("FreeQ[Product[1 - 1/k^2, {k, 2, n}, Method -> \"Telescoping\"], Gamma]",
          "True");
    check("FreeQ[Product[1 - 1/k^2, {k, 2, n}, Method -> \"Telescoping\"], Pochhammer]",
          "True");

    /* ---- Stage 2: Rational (Pochhammer / Gamma / Factorial) ---- */
    check("Product[k, {k, 1, n}]", "Factorial[n]");
    check("Product[k^2, {k, 1, n}]", "Factorial[n]^2");
    check("Product[k, k]", "Factorial[-1 + k]");        /* indefinite -> (k-1)! */
    oracle("Product[k, {k, 1, n}]", "Product[k, {k, 1, %d}]");
    oracle("Product[k^2, {k, 1, n}]", "Product[k^2, {k, 1, %d}]");
    oracle("Product[k + a, {k, 1, n}]", "Product[k + a, {k, 1, %d}]");
    oracle("Product[(2 k - 1)/(2 k), {k, 1, n}]", "Product[(2 k - 1)/(2 k), {k, 1, %d}]");
    oracle("Product[k + 1, {k, 1, n}]", "Product[k + 1, {k, 1, %d}]");
    oracle("Product[(k + 1) (k + 2), {k, 1, n}]", "Product[(k + 1) (k + 2), {k, 1, %d}]");
    /* shifted lower bound */
    same("Product[x + i, {i, 0, n - 1}] /. {x -> 3, n -> 5}", "Product[3 + i, {i, 0, 4}]");
    same("Product[x - i, {i, 0, n - 1}] /. {x -> 7, n -> 4}", "Product[7 - i, {i, 0, 3}]");
    /* Method -> "Rational" forces the stage */
    same("Product[k, {k, 1, n}, Method -> \"Rational\"] /. n -> 6", "720");

    /* ---- Stage 3: Geometric (base^k via Sum exponent) ---- */
    check("Product[2^k, {k, 1, n}]", "2^(1/2 n (1 + n))");
    oracle("Product[2^k, {k, 1, n}]", "Product[2^k, {k, 1, %d}]");
    oracle("Product[a^k, {k, 0, n}]", "Product[a^k, {k, 0, %d}]");
    oracle("Product[k 2^k, {k, 1, n}]", "Product[k 2^k, {k, 1, %d}]");
    oracle("Product[k^2 a^k, {k, 0, n}]", "Product[k^2 a^k, {k, 0, %d}]");
    same("Product[a^i, i] /. {a -> 2, i -> 6}", "2^15");   /* indefinite geometric */
    /* HANG REGRESSION: a symbolic exponent must NOT reach Together/Factor;
     * this must return promptly (a^(n(n+1)/2)), never hang. */
    check("FreeQ[Product[a^k, {k, 1, n}], Product]", "True");
    same("Product[a^k, {k, 1, n}] /. {a -> 3, n -> 5}", "Product[3^k, {k, 1, 5}]");

    /* ---- Method polyalgorithm: per-method == Automatic in-class, falls
     *      through (unevaluated) out-of-class. ---- */
    same("Product[1 + 1/k, {k, 1, n}, Method -> \"Telescoping\"]",
         "Product[1 + 1/k, {k, 1, n}]");
    same("Product[k, {k, 1, n}, Method -> \"Rational\"]", "Product[k, {k, 1, n}]");
    same("Product[2^k, {k, 1, n}, Method -> \"Geometric\"]", "Product[2^k, {k, 1, n}]");
    /* out-of-class: Rational cannot do a geometric body -> stays held */
    check("Product[2^k, {k, 1, n}, Method -> \"Rational\"]",
          "Product[2^k, {k, 1, n}, Method -> \"Rational\"]");
    /* out-of-class: Geometric on a pure rational body -> stays held */
    check("Product[k, {k, 1, n}, Method -> \"Geometric\"]",
          "Product[k, {k, 1, n}, Method -> \"Geometric\"]");

    /* ---- Stage 4: infinite products + convergence (Product`Infinite) ---- */
    /* Weierstrass sine/cosine family (recognised in C). */
    check("Product[1 + 1/k^2, {k, 1, Infinity}]", "Sinh[Pi]/Pi");
    same("Product[1 + 5/i^2, {i, 1, Infinity}]", "Sinh[Sqrt[5] Pi]/(Sqrt[5] Pi)");
    /* numeric oracle for the z-form (Sqrt[-z^2/Pi^2] does not auto-reduce) */
    check("Chop[N[(Product[1 - z^2/(Pi^2 i^2), {i, 1, Infinity}] - Sin[z]/z) /. z -> 2]]",
          "0");
    /* rational-telescoping infinite product via the limit route */
    check("Product[1 - 1/k^2, {k, 2, Infinity}]", "1/2");
    /* divergent products stay held (Product::div is printed to stderr) */
    check("Product[1 + 1/k, {k, 1, Infinity}]", "Product[1 + 1/k, {k, 1, Infinity}]");
    check("Product[k, {k, 1, Infinity}]", "Product[k, {k, 1, Infinity}]");
    /* VerifyConvergence -> False skips the gate (still no closed form here, but
     * must not error and must stay well-defined) */
    check("Head[Product[k, {k, 1, Infinity}, VerifyConvergence -> False]]", "Product");

    /* ---- Stage 5: q-products (Product`QProduct -> QPochhammer) ---- */
    check("Product[1 - q^k, {k, 1, n}]", "QPochhammer[q, q, n]");
    check("Product[1 - a q^k, {k, 0, n - 1}]", "QPochhammer[a, q, n]");
    check("Product[1 - a q^k, {k, 1, n}]", "QPochhammer[a q, q, n]");
    check("Product[(1 - a q^k)/(1 - b q^k), {k, 0, n - 1}]",
          "QPochhammer[a, q, n]/QPochhammer[b, q, n]");
    oracle("Product[1 - q^k, {k, 1, n}]", "Product[1 - q^k, {k, 1, %d}]");
    same("Product[1 - a q^k, {k, 0, n - 1}] /. {a -> 3, q -> 1/2, n -> 4}",
         "Product[1 - 3 (1/2)^k, {k, 0, 3}]");
    same("Product[1 - q^k, {k, 1, n}, Method -> \"QProduct\"]", "QPochhammer[q, q, n]");

    /* ---- Stage 6: named special-function products ---- */
    check("Product[k^k, {k, 1, n}]", "Hyperfactorial[n]");
    check("Product[Gamma[i], {i, 1, n - 1}]", "BarnesG[n]");
    oracle("Product[k^k, {k, 1, n}]", "Product[k^k, {k, 1, %d}]");
    same("Product[Gamma[i], {i, 1, n - 1}] /. n -> 6", "BarnesG[6]");

    /* ---- Unsummable / non-rational body stays held ---- */
    check("Product[f[i], {i, 1, n}]", "Product[f[i], {i, 1, n}]");

    /* ---- Inexact finite products: the compiled loops ----
     * Product[1 - z^k, {k, 1, 200}] at |z| = 1/2 against Euler's pentagonal
     * series sum_m (-1)^m z^(m (3m - 1)/2) (the factors past k = 200 and the
     * series terms past exponent 200 are below 2^-200), at a complex machine
     * z and at 50 digits (the MPFR loop, factors compiled at their own
     * precision; z^k by binary powering). */
    check("With[{z = N[Exp[I/3]/2]}, Abs[Product[1 - z^k, {k, 1, 200}]"
          " - Sum[(-1)^m z^(m (3 m - 1)/2), {m, -12, 12}]] < 10^-14]", "True");
    check("With[{z = N[Exp[I/3]/2, 50]}, Abs[Product[1 - z^k, {k, 1, 200}]"
          " - Sum[(-1)^m z^(m (3 m - 1)/2), {m, -12, 12}]] < 10^-45]", "True");
    check("With[{z = N[3/4, 50]}, Abs[Product[1 - z^k, {k, 1, 400}]"
          " - Sum[(-1)^m z^(m (3 m - 1)/2), {m, -17, 17}]] < 10^-45]", "True");
    /* z^k inside the compiled MPFR factor against the exact power: the
     * product of z^k for k = 1..10 is z^55 */
    check("With[{z = N[3/10 + 2/5 I, 50]}, Abs[Product[z^k, {k, 1, 10}]"
          " - N[(3/10 + 2/5 I)^55, 60]] < 10^-45 Abs[(3/10 + 2/5 I)^55]]", "True");
    /* precision is kept */
    check("With[{z = N[Exp[I/3]/2, 50]}, Precision[Product[1 - z^k, {k, 1, 30}]]]", "50.0");

    /* A single-element iterator {c} (see test_sum.c): c copies of the factor,
     * or the indefinite product for a free symbol (the reference's
     * a^(-1 + n), the standard indefinite-product convention). */
    check("Product[a, {3}]", "a^3");
    check("Product[a, {0}]", "1");
    check("Product[a, {2.9}]", "a^2");
    check("Product[a, {n}]", "a^(-1 + n)");
    check("Product[n, {n}] === Product[n, n]", "True");
    check("Check[Product[a, {\"s\"}], \"msg\"]", "\"msg\"");
    /* Each factor is evaluated exactly once, as in the reference: the
     * compiled path's probe and the closed-form cascade evaluated the body
     * as well, so k = 0; Product[k++; 2, {i, 4}] left k == 3. */
    check("Block[{k = 0}, {Product[k++; 2, {i, 1, 4}], k}]", "{16, 4}");
    check("Block[{k = 0}, {Product[k++; 2, {4}], k}]", "{16, 4}");
    check("Block[{k = 0}, {Product[k++; 2.5, {i, 1, 3}], k}]", "{15.625, 3}");
    /* short ranges enumerate; the forms are the usual ones */
    check("Product[x - i, {i, 1, 4}]", "(-4 + x) (-3 + x) (-2 + x) (-1 + x)");
    check("Product[(2 k - 1)/(2 k), {k, 1, 6}]", "231/1024");
    check("Product[i^2, {i, 1, n}]", "Factorial[n]^2");
    /* a factor 1 + g whose g decays with a (-1)^k (Limit cannot read it): Sum g
     * converges, Sum g^2 diverges, so the product tends to 0 */
    check("Product[1 + (-1)^k/Sqrt[k], {k, 2, Infinity}]", "0");
    /* balanced multiplication: 9000 exact rational factors (11 s when they
     * were multiplied in sequence) */
    check("Module[{t = First[AbsoluteTiming[p = Product[1 + 1/k^2, {k, 1, 9000}]]]}, "
          "{t < 2, p === Times @@ Table[1 + 1/k^2, {k, 1, 9000}]}]", "{True, True}");

    /* ---- Finite closed forms (review 2026-12-29, GAP 5-8, 10-12): each is
     * checked against the enumerated product, from the empty range up.
     * First the rational, q-product and iterator-level ones. ---- */
    /* irreducible quadratic factors, split over the splitting field */
    check("Product[k^2 + 1, {k, 1, n}]", "Pochhammer[1 - I, n] Pochhammer[1 + I, n]");
    closes("Product[k^2 + 2, {k, 1, n}]", 0, 6);
    closes("Product[k^2 - 2, {k, 1, n}]", 0, 6);
    closes("Product[k^2 + a^2, {k, 1, n}]", 0, 6);
    closes("Product[k^3 + 1, {k, 1, n}]", 0, 6);
    closes("Product[k^4 - 1, {k, 2, n}]", 1, 6);
    closes("Product[(k^3 - 1)/(k^3 + 1), {k, 2, n}]", 1, 6);
    closes("Product[(k^2 + 1)/k^2, {k, 1, n}]", 0, 6);
    closes("Product[k^2 + 1, {k, -n, n}]", 0, 5);
    closes("Product[1 + 1/(k^2 + k + 1), {k, 1, n}]", 0, 6);
    check("Product[x - E^(2 Pi I k/n), {k, 0, n - 1}]", "-1 + x^n");
    closes("Product[x - a E^(2 Pi I k/n), {k, 1, n}]", 1, 6);
    /* finite q-products with an affine exponent, and q-telescoping */
    check("Product[1 - q^(2 k), {k, 1, n}]", "QPochhammer[q^2, q^2, n]");
    check("Product[1 - q^(2 k - 1), {k, 1, n}]", "QPochhammer[q, q^2, n]");
    check("Product[1 - q^(k + 2), {k, 1, n}]", "QPochhammer[q^3, q, n]");
    check("Product[1 - q^(k - 3), {k, 4, n}]", "QPochhammer[q, q, -3 + n]");
    check("Product[(1 - q^(k + 1))/(1 - q^k), {k, 1, n}]", "(1 - q^(1 + n))/(1 - q)");
    closes("Product[(1 - q^k)/(1 - q^(k + 2)), {k, 1, n}]", 0, 6);
    closes("Product[(1 + a q^(k + 3))/(1 + a q^k), {k, 0, n}]", -1, 6);
    /* list bodies thread; a raw iterator variable is Product::itraw */
    check("Product[{k, k^2}, {k, 1, n}]", "{Factorial[n], Factorial[n]^2}");
    check("Check[Product[k, {1, 2, 3}], \"itraw\", Product::itraw]", "\"itraw\"");
    /* closed forms are right at every admissible bound: the empty range of
     * n^k, and a telescoped quotient at small symbolic-bound values */
    check("Product[n^k, {k, 1, n}] /. n -> 0", "1");
    closes("Product[n^k, {k, 1, n}]", 0, 6);
    check("Product[(k - 2)/(k + 2), {k, m, n}] /. {m -> 1, n -> 1}", "-1/3");
    check("Product[(k - 2)/(k + 2), {k, m, n}] /. {m -> 2, n -> 1}", "1");
    check("With[{cf = Product[(k - 2)/(k + 2), {k, m, n}]}, Union[Flatten[Table["
          "(cf /. {m -> i, n -> j}) - Product[(k - 2)/(k + 2), {k, i, j}], "
          "{i, -1, 3}, {j, i - 1, 5}]]]]", "{0}");
    check("With[{cf = Product[1 + 1/k, {k, m, n}]}, Union[Flatten[Table["
          "(cf /. {m -> i, n -> j}) - Product[1 + 1/k, {k, i, j}], "
          "{i, 1, 3}, {j, i - 1, 5}]]]]", "{0}");

    /* ---- Finite products of non-rational bodies (Product`FiniteSpecial)
     * and the indefinite form read as Product[f, {j, 1, k - 1}]. ---- */
    /* powers of k: the branch of Sqrt[-k] and (-k)^k */
    check("Product[k^a, {k, 1, n}]", "Factorial[n]^a");
    check("Product[Sqrt[k^2], {k, 1, n}]", "Factorial[n]");
    check("Product[k^(2 k), {k, 1, n}]", "Hyperfactorial[n]^2");
    check("Product[((k + 1)/k)^a, {k, 1, n}]", "(1 + n)^a");
    closes("Product[Sqrt[k], {k, 1, n}]", 0, 6);
    closes("Product[k^n, {k, 1, n}]", 0, 6);
    closes("Product[Sqrt[-k], {k, 1, n}]", 0, 6);
    closes("Product[(-k)^(1/3), {k, 1, n}]", 0, 6);
    closes("Product[(-k)^k, {k, 1, n}]", 0, 6);
    closes("Product[(k + 1)^k/k^k, {k, 1, n}]", 0, 6);
    closes("Product[(k + 1)^(-k), {k, 1, n}]", 0, 6);
    closes("Product[(2 k - 1)^a, {k, 1, n}]", 0, 6);
    check("Product[i j, {i, 1, n}, {j, 1, n}]", "Factorial[n]^(2 n)");
    check("Product[j, {i, 1, n}, {j, 1, i}]", "BarnesG[2 + n]");
    /* negative factors with a fractional power, or a 0^a, are not split */
    check("Product[Sqrt[k - 3], {k, 1, n}]", "Product[Sqrt[k - 3], {k, 1, n}]");
    check("Product[k^a, {k, 0, n}]", "Product[k^a, {k, 0, n}]");
    /* Gamma, Factorial, Pochhammer and Binomial bodies */
    check("Product[k!, {k, 1, n}]", "BarnesG[2 + n]");
    check("Product[(k + 1)!/k!, {k, 1, n}]", "Pochhammer[2, n]");
    check("Product[Gamma[k + 1]/Gamma[k], {k, 1, n}]", "Factorial[n]");
    closes("Product[Gamma[k + 1/2], {k, 1, n}]", 0, 6);
    closes("Product[Binomial[n, k], {k, 0, n}]", -1, 6);
    closes("Product[(2 k)!/(k!)^2, {k, 1, n}]", 0, 6);
    closes("Product[(3 k)!/k!, {k, 1, n}]", 0, 5);
    closes("Product[Pochhammer[a, k], {k, 1, n}]", 0, 6);
    closes("Product[Gamma[n - k + 1/2], {k, 1, n}]", 0, 6);
    closes("Product[Binomial[k, 2], {k, 1, n}]", 0, 6);
    check("Product[Gamma[k - 3], {k, 1, n}]", "Product[Gamma[k - 3], {k, 1, n}]");
    /* trigonometric products tied to the bound */
    check("Product[Sin[k Pi/n], {k, 1, n - 1}]", "2^(1 - n) n");
    check("Product[Cos[k Pi/(2 n + 1)], {k, 1, n}]", "2^(-n)");
    check("Product[Tan[k Pi/(2 n + 1)], {k, 1, n}]", "Sqrt[1 + 2 n]");
    closes("Product[Sin[k Pi/n], {k, 1, n - 1}]", 1, 8);
    closes("Product[Sin[k Pi/(2 n)], {k, 1, n - 1}]", 1, 8);
    closes("Product[Sin[k Pi/(2 n + 1)], {k, 1, n}]", 0, 8);
    closes("Product[Cos[k Pi/n], {k, 1, n - 1}]", 1, 8);
    closes("Product[Cos[k Pi/(2 n)], {k, 1, n - 1}]", 1, 8);
    closes("Product[Tan[k Pi/(2 n)], {k, 1, n - 1}]", 1, 8);
    check("Product[Sin[k Pi/n], {k, 1, m}]", "Product[Sin[k Pi/n], {k, 1, m}]");
    check("Product[2 Cos[2^k x], {k, 0, n - 1}]", "Csc[x] Sin[2^n x]");
    closes("Product[Cos[x/2^k], {k, 1, n}]", 0, 6);
    closes("Product[Cos[2^k x]^2, {k, 0, n}]", -1, 6);
    closes("Product[1 + x^(2^k), {k, 0, n}]", -1, 5);
    closes("Product[1 + x^(3^k) + x^(2 3^k), {k, 0, n}]", -1, 4);
    /* indefinite: F(k) = prod_{j=1}^{k-1} f(j) */
    check("Product[1 - q^k, k]", "QPochhammer[q, q, -1 + k]");
    check("Product[k^k, k]", "Hyperfactorial[-1 + k]");
    check("Product[k^2 + 1, k]", "Pochhammer[1 - I, -1 + k] Pochhammer[1 + I, -1 + k]");
    check("Product[E^(1/k), k]", "E^HarmonicNumber[-1 + k]");
    check("Product[k!, k]", "BarnesG[1 + k]");
    check("Simplify[(Product[Cos[x/2^k], k] /. k -> 4) - Cos[x/2] Cos[x/4] Cos[x/8]]", "0");

    /* An inexact body over a long finite range is multiplied out in index
     * order on the interpreter path too (automatic compilation off, or the
     * compiled loop declining), never sent to the closed-form cascade: past
     * PRODUCT_ENUMERATE_MAX factors, Product[1. + 1./i^2, {i, 10^5}] was a
     * Times of a ~10^6-digit rational and an arbitrary-precision complex zero
     * instead of the machine Real the compiled loop gives. */
    for (int ac = 0; ac <= 1; ac++) {
        autocompile_set_enabled(ac != 0);
        check("With[{r = Product[1. + 1./i^2, {i, 100000}]}, {Head[r], ToString[r, InputForm]}]",
              "{Real, \"3.6760411499635275\"}");
        check("With[{r = Product[1. - 1./i^3, {i, 2, 20000}]}, {Head[r], Abs[r - 0.80939659] < 10^-7}]",
              "{Real, True}");
        /* bit for bit the index-order product */
        check("With[{r = Product[1. + 0.5/i^2, {i, 20000}]}, "
              "{Head[r], r === Fold[Times, 1., Table[1. + 0.5/i^2, {i, 20000}]]}]",
              "{Real, True}");
        check("With[{r = Product[N[1 + 1/i^2, 30], {i, 20000}]}, {Head[r], Precision[r], "
              "Abs[r - Product[N[1 + 1/i^2, 60], {i, 20000}]] < 10^-25}]",
              "{Real, 30.0, True}");
    }
    autocompile_set_enabled(true);
    if (failures) {
        fprintf(stderr, "\n%d/%d product checks FAILED\n", failures, checks);
        return 1;
    }
    printf("All %d product tests passed!\n", checks);
    return 0;
}
