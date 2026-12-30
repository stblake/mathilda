/*
 * test_product_infinite_families.c -- extensive unit tests for the infinite
 * Product[] families added on top of Stages 0-3:
 *
 *   Product`Geometric (infinite base^summable-exponent),
 *   Product`Viete       (cosine double-angle telescoping),
 *   Product`Cantor      (double-exponential telescoping),
 *   Product`EulerPrime  (Euler products / Dirichlet chi_4),
 *   Product`LogSum      (Exp/log-sum bridge),
 *   Product`RationalInfinite (Gamma canonical form, complex-conjugate roots).
 *
 * check()  exact InputForm string (clean rational / symbolic outputs).
 * same()   Simplify[(a)-(b)] == 0 (robust to Csch vs 1/Sinh, term order, ...).
 * held()   asserts the product stayed unevaluated (head still Product) --
 *          the correct behaviour for divergent / unrecognised inputs.
 * nclose() numeric cross-check of a closed form against a long finite product.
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

static void same(const char* a, const char* b) {
    checks++;
    size_t n = strlen(a) + strlen(b) + 32;
    char* buf = malloc(n);
    snprintf(buf, n, "Simplify[(%s) - (%s)]", a, b);
    char* s = eval_str(buf);
    if (strcmp(s, "0") != 0) {
        fprintf(stderr, "FAIL (same): %s  vs  %s\n  Simplify[diff] = %s\n", a, b, s);
        failures++;
    }
    free(s); free(buf);
}

/* Assert the input stays unevaluated (head still Product). */
static void held(const char* input) {
    checks++;
    char* got = eval_str(input);
    if (strncmp(got, "Product[", 8) != 0) {
        fprintf(stderr, "FAIL (held): %s\n  expected held, got: %s\n", input, got);
        failures++;
    }
    free(got);
}

/* Numeric cross-check: |N[closed - finite]| < tol.  finite is a long partial
 * product; tol is loose because product tails converge slowly (~1/N or ~log). */
static void nclose(const char* closed, const char* finite, const char* tol) {
    checks++;
    char buf[1400];
    snprintf(buf, sizeof buf, "Abs[N[(%s) - (%s)]] < %s", closed, finite, tol);
    char* s = eval_str(buf);
    if (strcmp(s, "True") != 0) {
        fprintf(stderr, "FAIL (nclose): %s  vs  %s -> %s\n", closed, finite, s);
        failures++;
    }
    free(s);
}

int main(void) {
    symtab_init();
    core_init();

    /* ================= Product`Geometric (infinite) ================= */
    check("Product[2^(k/2^k), {k, 1, Infinity}]", "4");        /* 2^Sum[k/2^k]=2^2 */
    check("Product[3^(k/2^k), {k, 1, Infinity}]", "9");        /* 3^2 */
    check("Product[2^(1/2^k), {k, 1, Infinity}]", "2");        /* 2^Sum[1/2^k]=2^1 */
    same("Product[4^(k/3^k), {k, 1, Infinity}]", "4^(3/4)");   /* Sum[k/3^k]=3/4 */
    same("Product[E^(k/2^k), {k, 1, Infinity}]", "E^2");
    /* divergent exponent series -> held */
    held("Product[2^k, {k, 1, Infinity}]");
    held("Product[2^(1/k), {k, 1, Infinity}]");                /* Sum[1/k] diverges */

    /* ================= Product`Viete ================= */
    check("Product[Cos[Pi/2^(k+1)], {k, 1, Infinity}]", "2/Pi");
    same("Product[Cos[x/2^k], {k, 1, Infinity}]", "Sin[x]/x");
    same("Product[Cos[Pi/2^k], {k, 2, Infinity}]", "2/Pi");
    same("Product[Cos[1/2^k], {k, 1, Infinity}]", "Sin[1]");   /* Sin[1]/1 */
    nclose("2/Pi", "Product[Cos[Pi/2^(k+1)], {k, 1, 25}]", "10^-6");
    /* not halving / not a cosine -> held */
    held("Product[Cos[k], {k, 1, Infinity}]");
    held("Product[Cos[Pi/3^k], {k, 1, Infinity}]");
    /* Cosh[a] = Cos[I a] halves too (review 2026-12-29 GAP 9) */
    same("Product[Cosh[Pi/2^k], {k, 1, Infinity}]", "Sinh[Pi]/Pi");

    /* ================= Product`Cantor ================= */
    check("Product[1 + (1/3)^(2^k), {k, 0, Infinity}]", "3/2");
    check("Product[1 + (1/2)^(2^k), {k, 0, Infinity}]", "2");
    check("Product[1 + (1/4)^(2^k), {k, 0, Infinity}]", "4/3");
    check("Product[1 + (1/3)^(2^k), {k, 1, Infinity}]", "9/8"); /* M=2 -> 1/(1-1/9) */
    nclose("3/2", "Product[1 + (1/3)^(2^k), {k, 0, 12}]", "10^-6");
    /* |base| >= 1 -> held (would diverge / not the Cantor identity) */
    held("Product[1 + 2^(2^k), {k, 0, Infinity}]");
    held("Product[1 + (1/3)^(3^k), {k, 0, Infinity}]");        /* tripling, not doubling */

    /* ================= Product`EulerPrime ================= */
    same("Product[1/(1 - 1/Prime[k]^2), {k, 1, Infinity}]", "Pi^2/6");
    same("Product[1/(1 - 1/Prime[k]^4), {k, 1, Infinity}]", "Pi^4/90");
    same("Product[1/(1 - 1/Prime[k]^6), {k, 1, Infinity}]", "Pi^6/945");
    check("Product[1/(1 - 1/Prime[k]^3), {k, 1, Infinity}]", "Zeta[3]");
    same("Product[1/(1 - (-1)^((Prime[k]-1)/2)/Prime[k]), {k, 2, Infinity}]", "Pi/4");
    nclose("Pi^2/6", "Product[1/(1 - 1/Prime[k]^2), {k, 1, 500}]", "10^-2");
    nclose("Pi/4", "Product[1/(1 - (-1)^((Prime[k]-1)/2)/Prime[k]), {k, 2, 2000}]", "10^-2");
    /* divergent (s <= 1) -> held */
    held("Product[1/(1 - 1/Prime[k]), {k, 1, Infinity}]");
    /* a non-prime rational body is not EulerPrime's -- but still evaluates via the
     * ordinary rational/limit route (reciprocal of prod(1-1/k^2) = 1/2). */
    check("Product[1/(1 - 1/k^2), {k, 2, Infinity}]", "2");

    /* ================= Product`LogSum ================= */
    check("Product[Exp[(-1)^k/k], {k, 1, Infinity}]", "1/2");
    same("Product[Exp[1/k^2], {k, 1, Infinity}]", "E^(Pi^2/6)");
    same("Product[Exp[1/k^3], {k, 1, Infinity}]", "E^Zeta[3]");
    same("Product[Exp[(-1)^k/k^2], {k, 1, Infinity}]", "E^(-Pi^2/12)"); /* Sum[(-1)^k/k^2]=-Pi^2/12 */
    /* via Sum`LogZeta: k^(1/k^2) -> Exp[-Zeta'[2]] in the explicit Glaisher form
     * (the system has no symbolic Zeta', so we compare against that form). */
    same("Product[k^(1/k^2), {k, 1, Infinity}]",
         "Exp[(Pi^2/6)(12 Log[Glaisher] - EulerGamma - Log[2 Pi])]");
    nclose("Exp[(Pi^2/6)(12 Log[Glaisher] - EulerGamma - Log[2 Pi])]",
           "Product[k^(1/k^2), {k, 1, 4000}]", "10^-2");
    /* via Sum`LogRational */
    same("Product[E^(1/k) (1 - 1/k), {k, 2, Infinity}]", "E^(EulerGamma - 1)");
    nclose("E^(EulerGamma - 1)", "Product[E^(1/k) (1 - 1/k), {k, 2, 4000}]", "10^-3");
    /* divergent log-sum -> held */
    held("Product[Exp[1/k], {k, 1, Infinity}]");

    /* ================= Product`RationalInfinite (Gamma) ================= */
    same("Product[(k^2-1)/(k^2+1), {k, 2, Infinity}]", "Pi/Sinh[Pi]");
    check("Product[(k^3-1)/(k^3+1), {k, 2, Infinity}]", "2/3");
    same("Product[1 + 1/(2k-1)^2, {k, 1, Infinity}]", "Cosh[Pi/2]");
    same("Product[(k^2-4)/(k^2+4), {k, 3, Infinity}]", "(10 Pi)/(3 Sinh[2 Pi])");
    nclose("Pi/Sinh[Pi]", "Product[(k^2-1)/(k^2+1), {k, 2, 5000}]", "10^-2");
    nclose("2/3", "Product[(k^3-1)/(k^3+1), {k, 2, 5000}]", "10^-2");
    nclose("Cosh[Pi/2]", "Product[1 + 1/(2k-1)^2, {k, 1, 5000}]", "10^-2");
    /* irreducible quartic: the roots of k^4 + 1 pair by reflection,
     * Gamma(z) Gamma(1-z), and the conjugate Sines combine (review 2026-12-29) */
    nclose("Product[(k^4-1)/(k^4+1), {k, 2, Infinity}]",
           "Product[(k^4-1.)/(k^4+1), {k, 2, 20000}]", "10^-6");
    /* real-root convergent products keep their existing (Weierstrass/limit) route */
    same("Product[1 + 1/k^2, {k, 1, Infinity}]", "Sinh[Pi]/Pi");
    check("Product[1 - 1/k^2, {k, 2, Infinity}]", "1/2");
    /* divergent rational product -> held */
    held("Product[(k+1)/k, {k, 1, Infinity}]");

    /* ===== Review 2026-12-29 W1: Euler product needs Re[s] > 1 =====
     * For Re[s] < 0 the factors have modulus ~ p^Re[s] -> 0 (partial products
     * -> 0); for Re[s] = 0 they never tend to 1.  Neither is Zeta[s]. */
    held("Product[1/(1 - Prime[k]^(1 - I)), {k, 1, Infinity}]");   /* s = -1+I */
    held("Product[1/(1 - Prime[k]^(1/2 - I)), {k, 1, Infinity}]"); /* s = -1/2+I */
    held("Product[1/(1 - Prime[k]^(-I)), {k, 1, Infinity}]");      /* s = I */
    held("Product[1/(1 - Prime[k]^(-2 I)), {k, 1, Infinity}]");    /* s = 2I */
    check("Product[1/(1 - Prime[k]^(-2 - I)), {k, 1, Infinity}]", "Zeta[2 + I]");
    check("Check[Product[1/(1 - Prime[k]^(-2 - I)), {k, 1, Infinity}], \"F\"]",
          "Zeta[2 + I]");                                          /* no nord */
    check("Product[1/(1 - Prime[k]^(-s)), {k, 1, Infinity}]", "Zeta[s]");
    check("Product[1/(1 - Prime[k]^(-1 - I)), {k, 1, Infinity}]", "Zeta[1 + I]"); /* Re s = 1 */
    held("Product[1/(1 - Prime[k]^(-1)), {k, 1, Infinity}]");                     /* s = 1 */

    /* ===== Review 2026-12-29 W2: lower bound -Infinity =====
     * Reflect k -> -k (Prod_{k<=-2}(1-1/k^2) = Prod_{j>=2}(1-1/j^2) = 1/2);
     * a bilateral range splits at 0.  Values checked against long partial
     * products below. */
    check("Product[1 - 1/k^2, {k, -Infinity, -2}]", "1/2");
    check("Product[1 - 4/k^2, {k, -Infinity, -3}]", "1/6");
    nclose("Product[1 - x^2/k^2, {k, -Infinity, -1}] /. x -> 1/3",
           "Sin[Pi/3]/(Pi/3)", "10^-12");
    same("Product[1 - 1/(4 (2k+1)^2), {k, -Infinity, Infinity}]", "1/2");
    same("Product[1 - 1/(9 (k+1/2)^2), {k, -Infinity, Infinity}]", "1/4");
    check("Product[1 - 1/(2k+1)^2, {k, -Infinity, Infinity}]", "0");      /* k=0 */
    check("Product[1 - 1/(4(k+1/2)^2), {k, -Infinity, Infinity}]", "0");  /* k=0,-1 */
    check("Product[2^k, {k, -Infinity, 0}]", "0");
    same("Product[1 + 1/k^2, {k, -Infinity, -1}]", "Sinh[Pi]/Pi");
    nclose("Product[1 - 1/(9 (k+1/2)^2), {k, -Infinity, Infinity}]",
           "Product[1 - 1/(9 (k+1/2)^2), {k, -4000, 4000}]", "10^-4");
    nclose("Product[1 - 1/(3 k^2), {k, -Infinity, -1}]",
           "Product[1 - 1/(3 k^2), {k, -8000, -1}]", "10^-4");
    /* (1-k)/(-k) reflected: Prod_{k=2}^n (k-1)/k = 1/n -> 0 */
    check("Product[(k+1)/k, {k, -Infinity, -2}]", "0");
    held("Product[1 + 1/k, {k, -Infinity, Infinity}]");  /* 0 (k=-1) times a divergent half */

    /* ===== Review 2026-12-29 W3: Bessel-zero Hadamard product, nu <= -1 =====
     * J_-n = (-1)^n J_n: same positive zeros, product of the nu = n case.  A
     * non-integer nu < -1 has extra imaginary zeros: declined.  Symbolic nu
     * carries the condition nu > -1. */
    same("Product[1 - x^2/BesselJZero[-1, k]^2, {k, 1, Infinity}]", "2 BesselJ[1, x]/x");
    same("Product[1 - x^2/BesselJZero[-2, k]^2, {k, 1, Infinity}]", "8 BesselJ[2, x]/x^2");
    held("Product[1 - 1/BesselJZero[-3/2, k]^2, {k, 1, Infinity}]");
    check("Head[Product[1 - x^2/BesselJZero[nu, k]^2, {k, 1, Infinity}]]",
          "ConditionalExpression");

    /* ===== Review 2026-12-29 W4: infinite q-product needs |q^b| < 1 =====
     * |q| = 1, q not a root of unity: q^k is dense on the circle, the factors
     * never tend to 1.  x > 1 (Assumptions, now read): factors -> -Infinity. */
    held("Product[1 - (3/5 + 4 I/5)^k, {k, 1, Infinity}]");
    held("Product[1 + (4/5 + 3 I/5)^k, {k, 1, Infinity}]");
    held("Product[1 - x^k, {k, 1, Infinity}, Assumptions -> x > 1]");
    held("Product[1 - x^k, {k, 1, Infinity}, Assumptions -> x > 1, Method -> \"QProduct\"]");
    check("Product[1 - x^k, {k, 1, Infinity}, Assumptions -> 0 < x < 1]", "QPochhammer[x, x]");
    check("Product[1 - q^k, {k, 1, Infinity}]", "QPochhammer[q, q]");     /* generic q */
    check("Product[1 - (I/2)^k, {k, 1, Infinity}]", "QPochhammer[1/2*I, 1/2*I]");
    check("Product[k, {k, 1, n}, Assumptions -> n > 0]", "Factorial[n]");

    /* ===== Review 2026-12-29 W5: internal-probe messages reach Check[] =====
     * The convergence gate's and the stages' internal Limit/Sum probes must
     * not fire an enclosing Check[] on a correct answer. */
    check("Check[Product[(1 + 1/k) E^(-1/k), {k, 1, Infinity}], \"F\"]",
          "E^(-EulerGamma)");
    check("Check[Product[E^((-1)^k/k), {k, 1, Infinity}], \"F\"]", "1/2");
    held("Check[Product[k Sin[1/k], {k, 1, Infinity}], \"F\"]");
    /* a genuine divergence still reports Product::div */
    check("Check[Product[(k+1)/k, {k, 1, Infinity}], \"F\"]", "\"F\"");

    /* ===== Review 2026-12-29 W6: no limit is not Indeterminate =====
     * Partial products E^(I H_n): unit modulus, unbounded argument. */
    held("Product[E^(I/k), {k, 1, Infinity}]");
    /* ... and it is reported: Product::div (lambda = I, Re[lambda] = 0) */
    check("Quiet[Check[Product[E^(I/k), {k, 1, Infinity}], \"div\", Product::div]]", "\"div\"");

    /* ===== Review 2026-12-29 W7: no Product::div without a proof =====
     * f = 1 + lambda/k + O(1/k^2): |prod| ~ n^Re[lambda]. */
    check("Product[1 - 1/k + I/k, {k, 1, Infinity}]", "0");   /* |f|^2 = 1 - 2/k + .. */
    check("Product[(k + a)/(k + b), {k, 1, Infinity}, Assumptions -> a < b]", "0");
    held("Product[(k + a)/(k + b), {k, 1, Infinity}, Assumptions -> a > b]");
    check("Quiet[Check[Product[(k + a)/(k + b), {k, 1, Infinity}], \"div\", Product::div]]",
          "Product[(k + a)/(k + b), {k, 1, Infinity}]");     /* sign unknown: no message */
    check("Quiet[Check[Product[(k+a)(k+b)/((k+c)(k+d)), {k, 1, Infinity}], \"div\", Product::div]]",
          "Product[(k + a) (k + b)/((k + c) (k + d)), {k, 1, Infinity}]");
    same("Product[(k+a)(k+b)/((k+c)(k+d)), {k, 1, Infinity}, Assumptions -> a + b == c + d]",
         "Gamma[1 + c] Gamma[1 + d]/(Gamma[1 + a] Gamma[1 + b])");
    nclose("(Gamma[1 + c] Gamma[1 + d]/(Gamma[1 + a] Gamma[1 + b])) /. {a -> 1/2, b -> 1/3, c -> 1/4, d -> 7/12}",
           "Product[(k+0.5)(k+1/3.)/((k+0.25)(k+7/12.)), {k, 1, 20000}]", "10^-5");
    check("Product[(k+1)(k+2)/((k+3) k), {k, 1, Infinity}]", "3");

    /* ===== Review 2026-12-29 gap: an exact zero factor on the range =====
     * every later partial product is 0, whatever the tail does. */
    check("Product[1 + (-1)^k/k, {k, 1, Infinity}]", "0");      /* k = 1 */
    check("Product[1 - 1/k^3, {k, 1, Infinity}]", "0");
    check("Product[1 - (-1)^k, {k, 1, Infinity}]", "0");        /* k = 2 */
    check("Product[1 + (-1)^(2^k), {k, 0, Infinity}]", "0");    /* k = 0 */
    held("Product[(k-5)/(k-7), {k, 1, Infinity}]");            /* 0 and a pole */
    same("Product[1 - 3/k^2, {k, 1, Infinity}]", "Sin[Sqrt[3] Pi]/(Sqrt[3] Pi)");

    /* ===== Review 2026-12-29 gap: numeric-base q-products =====
     * (1/2)^k normalises to 2^(-k): the step -1 reads the base inverted. */
    check("Product[1 - 1/2^k, {k, 1, Infinity}]", "QPochhammer[1/2, 1/2]");
    check("Product[1 + 1/3^k, {k, 0, Infinity}]", "QPochhammer[-1, 1/3]");
    check("Product[1 - 2/3^k, {k, 1, Infinity}]", "QPochhammer[2/3, 1/3]");
    check("Product[1 - 2/2^k, {k, 2, Infinity}]", "QPochhammer[1/2, 1/2]");
    check("Product[1 - 2/2^k, {k, 1, Infinity}]", "0");           /* k = 1 factor */
    nclose("Product[1 - 1/2^k, {k, 1, Infinity}]", "Product[1 - 1./2^k, {k, 1, 200}]", "10^-12");

    /* ===== Review 2026-12-29 GAP 3: Euler products of cyclotomic factors =====
     * pf(p) = prod_e (1 - p^-e)^E[e]  ->  prod_{e>=2} Zeta[e]^-E[e]. */
    check("Product[1 - Prime[k]^-2, {k, 1, Infinity}]", "6/Pi^2");
    check("Product[1 + Prime[k]^-2, {k, 1, Infinity}]", "15/Pi^2");
    check("Product[(1 + Prime[k]^-2)/(1 - Prime[k]^-2), {k, 1, Infinity}]", "5/2");
    check("Product[(Prime[k]^2 - 1)/(Prime[k]^2 + 1), {k, 1, Infinity}]", "2/5");
    check("Product[1 - Prime[k]^-3, {k, 1, Infinity}]", "1/Zeta[3]");
    same("Product[1/(1 + Prime[k]^-2), {k, 1, Infinity}]", "Pi^2/15");
    check("Product[1 - Prime[k]^-2, {k, 2, Infinity}]", "8/Pi^2");    /* odd primes */
    check("Product[1 - Prime[k]^-s, {k, 1, Infinity}]", "1/Zeta[s]");
    check("Product[1 - 1/Prime[k], {k, 1, Infinity}]", "0");          /* Mertens: -> 0 */
    held("Product[1/(1 - 1/Prime[k]), {k, 1, Infinity}]");             /* diverges */
    held("Product[(Prime[k]^2 + Prime[k] + 1)/Prime[k]^2, {k, 1, Infinity}]"); /* Phi_3: div */
    held("Product[(Prime[k]^2 - 2)/Prime[k]^2, {k, 1, Infinity}]");    /* not cyclotomic */
    nclose("6/Pi^2", "Product[1 - Prime[k]^-2., {k, 1, 20000}]", "10^-5");
    nclose("2/5", "Product[(Prime[k]^2. - 1)/(Prime[k]^2 + 1), {k, 1, 20000}]", "10^-5");

    /* ===== Review 2026-12-29 GAP 4: a non-unit step, symbolic/infinite bound ===== */
    check("Product[1 - 1/k^2, {k, 2, Infinity, 2}]", "2/Pi");
    same("Product[1 - 1/k^2, {k, 3, Infinity, 2}]", "Pi/4");
    check("Product[1 - q^k, {k, 1, Infinity, 2}]", "QPochhammer[q, q^2]");
    check("Product[k, {k, n, 1, -1}]", "Factorial[n]");
    check("Product[k, {k, 1, n, 2}] /. n -> 9", "945");
    check("Product[k, {k, 1, n, 2}] /. n -> 10", "945");
    same("Product[1 - 1/k^2, {k, 2, Infinity, 3}]", "Gamma[2/3]^2/Gamma[1/3]");
    nclose("Gamma[2/3]^2/Gamma[1/3]", "Product[1 - 1./(3j+2)^2, {j, 0, 20000}]", "10^-4");

    /* ===== Review 2026-12-29 GAP 9: infinite closed forms ===== */
    same("Product[1 + 1/k^4, {k, 1, Infinity}]", "(Cosh[Sqrt[2] Pi] - Cos[Sqrt[2] Pi])/(2 Pi^2)");
    same("Product[1 - x^4/k^4, {k, 1, Infinity}]", "Sin[Pi x] Sinh[Pi x]/(Pi^2 x^2)");
    same("Product[(k^4 - 1)/(k^4 + 1), {k, 2, Infinity}]",
         "Pi Sinh[Pi]/(Cosh[Sqrt[2] Pi] - Cos[Sqrt[2] Pi])");
    nclose("Product[1 + 1/k^4, {k, 1, Infinity}]", "Product[1 + 1./k^4, {k, 1, 20000}]", "10^-6");
    check("Product[1 + (-1)^(k + 1)/k, {k, 1, Infinity}]", "1");
    check("Product[(1 + 1/k)^((-1)^k), {k, 1, Infinity}]", "2/Pi");
    same("Product[1 - (-1)^k/k^2, {k, 2, Infinity}]", "Cosh[Pi/2]/Pi");
    check("Product[(1 + (-1)^k/k)^2, {k, 2, Infinity}]", "1");
    same("Product[(1 + 1/k)^(k + 1/2)/E, {k, 1, Infinity}]", "E/Sqrt[2 Pi]");
    check("Product[(1 + 1/k)^k/E, {k, 1, Infinity}]", "0");
    check("Product[(1 + 1/k)^I E^(-I/k), {k, 1, Infinity}]", "E^(-I EulerGamma)");
    check("Product[k^(1/k)/(k + 1)^(1/(k + 1)), {k, 1, Infinity}]", "1");
    same("Product[1 + 1/k^2, {k, n, Infinity}]", "Gamma[n]^2/(Gamma[n - I] Gamma[n + I])");
    same("Product[Cos[x/2^k]^2, {k, 1, Infinity}]", "Sin[x]^2/x^2");
    same("Product[(1 + Cos[x/2^k])/2, {k, 1, Infinity}]", "4 Sin[x/2]^2/x^2");
    same("Product[Cos[I/2^k], {k, 1, Infinity}]", "Sinh[1]");
    same("Product[1/Cos[x/2^k], {k, 1, Infinity}]", "x/Sin[x]");
    check("Product[1 + (1/2)^(3 2^k), {k, 0, Infinity}]", "8/7");
    held("Product[1 + 3^(2^k), {k, 0, Infinity}]");
    held("Product[1 - (1/3)^(2^k), {k, 0, Infinity}]");                /* no closed form */
    same("Product[1 - x^2/BesselJZero[0, k]^2, {k, 2, Infinity}]",
         "BesselJ[0, x]/(1 - x^2/BesselJZero[0, 1]^2)");
    same("Product[(k^2 + 2)/(k^2 + 1), {k, -Infinity, Infinity}]", "Sinh[Sqrt[2] Pi]^2/Sinh[Pi]^2");
    same("Product[k^2/(k^2 + 1), {k, -Infinity, -1}]", "Pi/Sinh[Pi]");

    /* ===== Review 2026-12-29 GAP 12: a symbolic shift collapses ===== */
    check("Product[1 - 1/(k + a)^2, {k, 1, Infinity}]", "a/(1 + a)");
    same("Product[1 - 1/BesselJZero[0, k]^2, {k, 2, Infinity}]",
         "BesselJ[0, 1]/(1 - BesselJZero[0, 1]^-2)");
    nclose("a/(1 + a) /. a -> 2/5", "Product[1 - 1/(k + 0.4)^2, {k, 1, 20000}]", "10^-4");

    if (failures == 0)
        printf("All %d product-infinite-family tests passed!\n", checks);
    else
        fprintf(stderr, "%d/%d product-infinite-family checks FAILED\n", failures, checks);
    return failures ? 1 : 0;
}
