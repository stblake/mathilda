/* Tests for NProduct — numerical product.
 *
 * Cover: infinite products via Euler–Maclaurin (default) and explicit Wynn
 * epsilon; finite products (positive factors -> real, no spurious imaginary);
 * step di and the equivalent reindexing; multidimensional products with
 * independent and dependent inner bounds; complex infinite products;
 * AccuracyGoal/PrecisionGoal; NProductFactors; the Sin product identity;
 * arbitrary precision via WorkingPrecision; options and unevaluated forms; the
 * HoldAll/Protected attributes; and memory hygiene.
 *
 * Per Keiper 1992 ("The N functions of Mathematica") NProduct is evaluated as
 * Exp[NSum[Log[f], ...]].  Expected values come from closed forms or Keiper.
 * Numerical results are compared *inside* the language
 * (N[Abs[result - expected]] < tol) rather than by parsing the printed form.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <math.h>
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

/* |input - expected| < tol, evaluated at full internal precision; the L1
 * magnitude keeps a spurious tiny imaginary residual from leaving it complex. */
static bool close_to(const char* input, const char* expected, double tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "N[Abs[Re[(%s) - (%s)]] + Abs[Im[(%s) - (%s)]]] < %.17g",
             input, expected, input, expected, tol);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) fprintf(stderr, "  close_to FAIL: |%s - (%s)| < %g  =>  %s\n",
                     input, expected, tol, s);
    free(s);
    return ok;
}

#define ASSERT_CLOSE(input, expected, tol)                                   \
    ASSERT_MSG(close_to((input), (expected), (tol)),                         \
               "%s ~= %s (tol %g)", (input), (expected), (tol))

/* ---------------------------------------------------------------------- */

static void test_infinite_euler_maclaurin(void) {
    /* Infinite, Euler-Maclaurin (default). Keiper: Product[1+1/i^2] = Sinh[Pi]/Pi. */
    ASSERT_CLOSE("NProduct[1+1/i^2,{i,1,Infinity}]", "Sinh[Pi]/Pi", 1e-7);
    ASSERT_CLOSE("NProduct[1+1/n^2,{n,1,Infinity}]", "Sinh[Pi]/Pi", 1e-7);
}

static void test_finite(void) {
    /* finite products: positive factors -> real, no spurious imaginary */
    ASSERT_CLOSE("NProduct[1+(-1)^i/i^2,{i,100,10000}]", "1.00005", 1e-4);
    ASSERT_CLOSE("NProduct[i,{i,1,5}]", "120", 1e-9);          /* exact 5! */
    ASSERT_CLOSE("NProduct[1+1/i,{i,1,9}]", "10", 1e-9);       /* telescopes to 10 */
}

static void test_step_di(void) {
    ASSERT_CLOSE("NProduct[1+1/2^i,{i,0,Infinity,2}]", "2.71182", 1e-4);
    ASSERT_CLOSE("NProduct[1+1/2^(2j),{j,0,Infinity}]", "2.71182", 1e-4);
}

static void test_method_wynn(void) {
    /* Wynn's epsilon excels on geometric tails (it is documented-weak on
     * monotone ones): the explicit method routes through and agrees with the
     * default to machine precision on q = 1/2. */
    ASSERT_CLOSE("NProduct[1+1/2^n,{n,1,Infinity},Method->\"WynnEpsilon\"]",
                 "NProduct[1+1/2^n,{n,1,Infinity}]", 1e-9);
}

static void test_multidim(void) {
    /* Multidimensional recursion (the outer body is an inner NProduct over the
     * remaining specs), exact on finite ranges -- including a dependent inner
     * bound {j,1,i} that sees the outer index.  NProduct[i+j,{i,1,3},{j,1,2}]
     * = Prod_i (i+1)(i+2) = 6*12*20; with {j,1,i}: 2 * (3*4) * (4*5*6).
     * (Infinite-*outer* multidimensional products are only approximate -- see
     * the changelog note -- because the outer NSum must extrapolate over a
     * numeric black-box inner product; not asserted here.) */
    ASSERT_CLOSE("NProduct[i+j,{i,1,3},{j,1,2}]", "1440", 1e-9);
    ASSERT_CLOSE("NProduct[i+j,{i,1,3},{j,1,i}]", "2880", 1e-9);
}

static void test_complex(void) {
    /* Keiper: 1.43706 + 1.07945 I. */
    ASSERT_CLOSE("NProduct[1+E^(I n 2/3)/n^2,{n,1,Infinity}]",
                 "1.43706 + 1.07945 I", 1e-4);
}

static void test_goals(void) {
    /* AccuracyGoal/PrecisionGoal -> 8 target ~8 digits; on the machine path the
     * result tracks the closed form to that accuracy. */
    ASSERT_CLOSE("NProduct[1+1/n^2,{n,1,Infinity},AccuracyGoal->8,PrecisionGoal->8]",
                 "Sinh[Pi]/Pi", 1e-7);
}

static void test_factors(void) {
    /* NProductFactors maps to NSum's NSumTerms: taking more leading factors
     * explicitly leaves a convergent result unchanged. */
    ASSERT_CLOSE("NProduct[1+1/n^2,{n,1,Infinity},NProductFactors->30]",
                 "Sinh[Pi]/Pi", 1e-7);
}

/* Long finite products ride NSum's finite-range engine (Exp of a finite NSum
 * of Log[f]).  Through v0.6511 the log-sum was the difference of two
 * extrapolated tails and NProduct[1+1/k^2,{k,1,10^6}] came back 3.6760779
 * against 3.6760742.  Reference: the infinite product Sinh[Pi]/Pi divided by
 * the tail prod_{k>n}(1+1/k^2) = Exp[PolyGamma[1,n+1] - HurwitzZeta[4,n+1]/2
 * + ...]; at n >= 10^6 the quartic term is below 1e-18. */
static void test_long_finite(void) {
    ASSERT_CLOSE("NProduct[1+1/k^2,{k,1,10^6}]",
                 "N[Sinh[Pi]/Pi Exp[-PolyGamma[1,10^6+1]],30]", 1e-12);
    /* Each machine term Log[1. + 1/k^2] loses ~eps absolute to the rounding
     * of 1 + 1/k^2 (the compiled summand has no log1p), so 10^7 terms carry
     * ~1e-12 relative: inherent to machine precision, not to the method. */
    ASSERT_CLOSE("NProduct[1+1/k^2,{k,1,10^7}]",
                 "N[Sinh[Pi]/Pi Exp[-PolyGamma[1,10^7+1]],30]", 1e-11);
    ASSERT_CLOSE("NProduct[1+1/k,{k,1,10^6}]/10^6", "(10^6+1)/10^6", 1e-12);
    ASSERT_CLOSE("NProduct[(k+1)/k,{k,1,10^7}]/10^7", "(10^7+1)/10^7", 1e-12);
}

static void test_sin_identity(void) {
    ASSERT_CLOSE("Block[{x=1/2}, x NProduct[1-x^2/(Pi^2 k^2),{k,1,Infinity}]]",
                 "Sin[0.5]", 1e-5);
}

static void test_working_precision(void) {
    /* MPFR path: a finite product is exact at arbitrary working precision. */
    ASSERT_CLOSE("NProduct[i,{i,1,10},WorkingPrecision->30]", "3628800", 1e-15);
    /* Infinite product at 30 digits.  With NSum's WP-scaled Euler-Maclaurin tail
     * integral, numerical contour corrections and guard digits, the log-sum now
     * reaches the working precision, which Exp carries into the product. */
    ASSERT_CLOSE("NProduct[1+1/n^2,{n,1,Infinity},WorkingPrecision->30]",
                 "Sinh[Pi]/Pi", 1e-25);
}

/* A divergent log-sum is read by the SIGN of its divergence (ns_divergent):
 * Sum Log|f| -> -Infinity is a product tending to 0 (returned, silently),
 * +Infinity one without a finite limit (NProduct::div, ComplexInfinity), and a
 * divergence whose direction is not read declines.  NProduct[1 - 1/Prime[k]]
 * was ComplexInfinity with NProduct::div (Sum Log[1 - 1/p] = -Infinity: the
 * Euler product of zeta at 1, it IS 0), and the smooth products tending to 0
 * came back as numbers with NProduct::accgl.  A product whose log-sum the
 * tests cannot read but whose factor Product's test can (Sum g convergent,
 * Sum g^2 divergent) is 0 too. */
static char* np_quiet_check(const char* call) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Quiet[Check[If[(%s) === 0., w22zero, notzero], w22msg]]", call);
    return eval_str(buf);
}

static void test_divergence_direction(void) {
    const char* zero[] = {
        "NProduct[1 - 1/Prime[k], {k, 1, Infinity}]",
        "NProduct[1 - 1/(2 Prime[k]), {k, 1, Infinity}]",
        "NProduct[1 - 1/(k + 1), {k, 1, Infinity}]",
        "NProduct[1 - 1/(2 k), {k, 1, Infinity}]",
        "NProduct[1 - 1/Sqrt[k + 1], {k, 1, Infinity}]",
        "NProduct[Exp[-1/k], {k, 1, Infinity}]",
        "NProduct[1/k!, {k, 1, Infinity}]",
        "NProduct[1 + (-1)^k/Sqrt[k], {k, 2, Infinity}]",
        "NProduct[1 - 1/(k + 1), {k, 1, Infinity}, WorkingPrecision -> 30]",
    };
    for (size_t i = 0; i < sizeof zero / sizeof *zero; i++) {
        char* s = np_quiet_check(zero[i]);
        ASSERT_MSG(strcmp(s, "w22zero") == 0, "%s -> %s (want 0. without a message)", zero[i], s);
        free(s);
    }
    const char* infinite[] = {
        "NProduct[1 + 1/k, {k, 1, Infinity}]",
        "NProduct[1 + 1/Prime[k], {k, 1, Infinity}]",
        "NProduct[1 + 2^k, {k, 1, Infinity}]",
    };
    for (size_t i = 0; i < sizeof infinite / sizeof *infinite; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf, "Quiet[Check[%s, w22div, NProduct::div]]", infinite[i]);
        char* s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "w22div") == 0, "%s: no NProduct::div (%s)", infinite[i], s);
        free(s);
        snprintf(buf, sizeof buf, "Quiet[%s]", infinite[i]);
        s = eval_str(buf);
        ASSERT_MSG(strcmp(s, "ComplexInfinity") == 0, "%s -> %s", infinite[i], s);
        free(s);
    }
    /* |1 + I/Sqrt[k]| grows, but the log-sum's leading term is imaginary: the
     * direction is not read, and NProduct declines rather than guess */
    char* s = eval_str("Head[Quiet[NProduct[1 + I/Sqrt[k], {k, 1, Infinity}]]]");
    ASSERT_STR_EQ(s, "NProduct");
    free(s);
    /* convergent products are untouched */
    ASSERT_CLOSE("NProduct[1 - 1/Prime[k]^2, {k, 1, Infinity}]", "6/Pi^2", 1e-14);
    ASSERT_CLOSE("NProduct[1 - 1/k^2, {k, 2, Infinity}]", "1/2", 1e-14);
    /* Review 2026-12-29 H1: factors -> E (a limit, not a growth rate).  The
     * 1024-factor exact zero scan used to build rationals of millions of
     * digits and never returned; now NProduct::div at once. */
    s = eval_str("Quiet[Check[TimeConstrained[NProduct[(1 + 1/k^2)^(k^2), {k, 1, Infinity}], 20, to], w22div, NProduct::div]]");
    ASSERT_STR_EQ(s, "w22div");
    free(s);
    /* factors -> 1/2: the product is 0 */
    s = np_quiet_check("NProduct[1/2 + 1/k, {k, 1, Infinity}]");
    ASSERT_STR_EQ(s, "w22zero");
    free(s);
    /* a zero factor past the exact-scan prefix is still found (k = 100) */
    s = np_quiet_check("NProduct[1 - 100^2/k^2, {k, 1, Infinity}]");
    ASSERT_STR_EQ(s, "w22zero");
    free(s);
    /* VerifyConvergence -> False skips every test */
    s = eval_str("Head[Quiet[NProduct[1 - 1/(2 k), {k, 1, Infinity}, VerifyConvergence -> False]]]");
    ASSERT_STR_EQ(s, "Real");
    free(s);
}

static void test_unevaluated_forms(void) {
    char* s1 = eval_str("NProduct[1+1/i^2,{i,1,m}]");      /* symbolic upper bound */
    ASSERT_MSG(strstr(s1, "NProduct[") != NULL, "symbolic bound should stay: %s", s1);
    free(s1);
    char* s2 = eval_str("NProduct[1+1/i^2]");              /* too few args */
    ASSERT_MSG(strstr(s2, "NProduct[") != NULL, "1-arg NProduct should stay: %s", s2);
    free(s2);
    char* s3 = eval_str("NProduct[1+1/i^2,i]");            /* not an iterator spec */
    ASSERT_MSG(strstr(s3, "NProduct[") != NULL, "non-list spec should stay: %s", s3);
    free(s3);
    char* s4 = eval_str("NProduct[1+1/i^2,{i,1,Infinity},Bogus->1]"); /* unknown option */
    ASSERT_MSG(strstr(s4, "NProduct[") != NULL, "unknown option should stay: %s", s4);
    free(s4);
}

static void test_attributes(void) {
    char* s1 = eval_str("MemberQ[Attributes[NProduct], Protected]");
    ASSERT_MSG(strcmp(s1, "True") == 0, "NProduct should be Protected: %s", s1);
    free(s1);
    char* s2 = eval_str("MemberQ[Attributes[NProduct], HoldAll]");
    ASSERT_MSG(strcmp(s2, "True") == 0, "NProduct should be HoldAll: %s", s2);
    free(s2);
}

static void test_memory_loop(void) {
    /* A couple of passes over varied code paths suffices for leak detection.
     * The complex infinite product is intentionally omitted here -- it is the
     * slowest path (NSum's complex Euler-Maclaurin) and is already exercised by
     * test_complex; repeating it would push the suite past the harness alarm. */
    const char* inputs[] = {
        "NProduct[i,{i,1,5}]",
        "NProduct[1+1/i^2,{i,1,Infinity}]",
        "NProduct[1+1/2^i,{i,0,Infinity,2}]",
        "NProduct[i+j,{i,1,3},{j,1,i}]",
        "NProduct[1+1/n^2,{n,1,Infinity},WorkingPrecision->25]",
        "NProduct[1+1/i^2,{i,1,m}]",
    };
    for (int i = 0; i < 2; i++)
        for (size_t k = 0; k < sizeof(inputs)/sizeof(inputs[0]); k++) {
            Expr* p = parse_expression(inputs[k]);
            ASSERT(p != NULL);
            Expr* v = evaluate(p);
            expr_free(p);
            expr_free(v);
        }
}

/* Single-element iterators {c}, by the Product convention (v0.6511): a real c
 * is Floor[c] factors, each evaluated once; anything else is NProduct::itraw. */
static void test_count_iterator(void) {
    ASSERT_CLOSE("NProduct[2, {3}]", "8", 1e-12);
    ASSERT_CLOSE("NProduct[2, {Pi}]", "8", 1e-12);
    ASSERT_CLOSE("NProduct[3, {0}]", "1", 1e-12);
    ASSERT_CLOSE("NProduct[1 + 1/k^2, {k, 1, Infinity}, {2}]", "(Sinh[Pi]/Pi)^2", 1e-6);
    char* s = eval_str("Check[NProduct[2, {n}], \"msg\"]");
    ASSERT_MSG(strcmp(s, "\"msg\"") == 0, "NProduct[2, {n}] -> %s", s);
    free(s);
}

/* Infinite products whose factors are 1 + g with g far below the machine
 * epsilon in the tail.  Log[1 + g] in floating point keeps only the digits of
 * g that survive the addition, and is an exact 0 from g < 1e-16 on, so the
 * tail integral NSum samples far out saw a summand that stops dead:
 * NProduct[1 + 1/k^2, {k, 10^6 + 1, Infinity}] was 1 + 8e-11 (true 1 + 1e-6)
 * with NSum::ncvg and NSum::accgl, and from k = 1 the value was off in the
 * ninth digit.  The log-sum now uses 2 ArcTanh[g/(2 + g)].  Every call is
 * wrapped in Check: a spurious message fails the comparison.
 *
 * Closed forms: Prod_{k>n} (1 + 1/k^2) = Gamma(n+1)^2 / (Gamma(n+1+I)
 * Gamma(n+1-I)) (from (k+I)(k-I)/k^2 and Gamma(1+I) Gamma(1-I) = Pi/Sinh[Pi]);
 * Prod_{k>=1} (1 - z^2/k^2) = Sin[Pi z]/(Pi z), with z^2 = 2 for 1 - 2/k^2
 * and z^2 = -I for 1 + I/k^2. */
#define NP_TAIL_1E6 "Exp[2 LogGamma[N[10^6+1,50]] - LogGamma[N[10^6+1+I,50]]" \
                    " - LogGamma[N[10^6+1-I,50]]]"
static void test_far_tail(void) {
    ASSERT_CLOSE("Check[NProduct[1 + 1/k^2, {k, 10^6 + 1, Infinity}], \"msg\"]",
                 NP_TAIL_1E6, 4e-16);
    ASSERT_CLOSE("Check[NProduct[1 + 1/k^2, {k, 10^6 + 1, Infinity}, "
                 "WorkingPrecision -> 30], \"msg\"]", NP_TAIL_1E6, 1e-29);
    ASSERT_CLOSE("Check[NProduct[1 + 1/k^2, {k, 1, Infinity}], \"msg\"]",
                 "Sinh[Pi]/Pi", 4e-15);
    ASSERT_CLOSE("Check[NProduct[1 + 1/k^2, {k, 1, Infinity}, WorkingPrecision -> 30], \"msg\"]",
                 "N[Sinh[Pi]/Pi, 40]", 1e-28);
    /* the 1 cancels only over a common denominator (Together) */
    ASSERT_CLOSE("Check[NProduct[(k^2 + 1)/k^2, {k, 1, Infinity}], \"msg\"]",
                 "Sinh[Pi]/Pi", 4e-15);
    ASSERT_CLOSE("Check[NProduct[1 - 1/k^2, {k, 2, Infinity}], \"msg\"]", "1/2", 1e-15);
    /* a factor -1 (k = 1) is multiplied out; the sum starts after it */
    ASSERT_CLOSE("Check[NProduct[1 - 2/k^2, {k, 1, Infinity}], \"msg\"]",
                 "Sin[Sqrt[2] Pi]/(Sqrt[2] Pi)", 1e-15);
    ASSERT_CLOSE("Check[NProduct[1 - 2/k^2, {k, 1, Infinity}, WorkingPrecision -> 30], \"msg\"]",
                 "N[Sin[Sqrt[2] Pi]/(Sqrt[2] Pi), 40]", 1e-28);
    ASSERT_CLOSE("Check[NProduct[1 + I/k^2, {k, 1, Infinity}], \"msg\"]",
                 "Sin[Pi Exp[-I Pi/4]]/(Pi Exp[-I Pi/4])", 1e-14);
    /* E^h: the exponent is summed, no Log */
    ASSERT_CLOSE("Check[NProduct[Exp[1/k^2], {k, 1, Infinity}], \"msg\"]",
                 "Exp[Pi^2/6]", 1e-14);
    /* a global value of the index must not leak into the rewrite */
    ASSERT_CLOSE("Block[{k = 7}, Check[NProduct[1 + 1/k^2, {k, 1, Infinity}], \"msg\"]]",
                 "Sinh[Pi]/Pi", 4e-15);
}

/* Messages from the internal log-sum carry the NProduct head (as the
 * reference's do); an NSum around an NProduct keeps its own. */
static void test_message_head(void) {
    char* s = eval_str("Quiet[Check[NProduct[1 + 1/k^2, {k, 10^6 + 1, Infinity}, "
                       "Method -> \"WynnEpsilon\"], \"msg\", NProduct::accgl]]");
    ASSERT_MSG(strcmp(s, "\"msg\"") == 0, "NProduct::accgl expected, got %s", s);
    free(s);
    s = eval_str("Quiet[Check[NProduct[1 + 1/k^2, {k, 10^6 + 1, Infinity}, "
                 "Method -> \"WynnEpsilon\"], \"msg\", NSum::accgl]]");
    ASSERT_MSG(strcmp(s, "\"msg\"") != 0, "no NSum::accgl expected, got %s", s);
    free(s);
    s = eval_str("Quiet[Check[NSum[1/k^2, {k, 1, Infinity}, Method -> \"WynnEpsilon\"], "
                 "\"msg\", NSum::accgl]]");
    ASSERT_MSG(strcmp(s, "\"msg\"") == 0, "NSum::accgl expected, got %s", s);
    free(s);
}

/* Alternating factors are multiplied in consecutive pairs, whose signs are
 * fixed: NProduct[1 + (-1)^k/k, {k, 2, Infinity}] was 1.0249, and the pairs
 * (1 + 1/(2m))(1 - 1/(2m + 1)) are exactly 1.  The reference values are
 * derived by pairing: prod (1 + 1/(4m^2)) = Sinh[Pi/2]/(Pi/2) and
 * prod_(n odd >= 3) (1 - 1/n^2) = Pi/4; prod (4m - 1)^2/((4m - 2) 4m) =
 * Gamma[1/2] Gamma[1]/Gamma[3/4]^2. */
static void test_alternating_pairs(void) {
    ASSERT_CLOSE("Check[NProduct[1 + (-1)^k/k, {k, 2, Infinity}], \"msg\"]", "1", 1e-14);
    ASSERT_CLOSE("Check[NProduct[1 + (-1)^k/k^2, {k, 2, Infinity}], \"msg\"]",
                 "Sinh[Pi/2]/2", 1e-14);
    ASSERT_CLOSE("Check[NProduct[1 + (-1)^(k + 1)/(2 k), {k, 1, Infinity}], \"msg\"]",
                 "Sqrt[Pi]/Gamma[3/4]^2", 1e-13);
    ASSERT_CLOSE("Check[NProduct[1 + (-1)^k/k^2, {k, 2, Infinity}, WorkingPrecision -> 30], \"msg\"]",
                 "N[Sinh[Pi/2]/2, 40]", 1e-25);
    /* still 0 when Sum g^2 diverges */
    ASSERT_CLOSE("Check[NProduct[1 + (-1)^k/Sqrt[k], {k, 2, Infinity}], \"msg\"]", "0", 1e-14);
}

/* The term test: a factor that does not tend to 1 makes the product diverge
 * (NProduct[(-1)^k 2] was a meaningless number with only NProduct::accgl). */
static void test_term_test(void) {
    char* s = eval_str("Quiet[Check[NProduct[(-1)^k 2, {k, 1, Infinity}], \"msg\", NProduct::div]]");
    ASSERT_STR_EQ(s, "\"msg\"");
    free(s);
    s = eval_str("Quiet[NProduct[(-1)^k 2, {k, 1, Infinity}]]");
    ASSERT_STR_EQ(s, "ComplexInfinity");
    free(s);
    /* factors -> +-1 alternately: no limit, unevaluated with NProduct::div */
    s = eval_str("Quiet[Check[NProduct[(-1)^k (1 + 1/k^2), {k, 1, Infinity}], \"msg\", NProduct::div]]");
    ASSERT_STR_EQ(s, "\"msg\"");
    free(s);
    s = eval_str("Quiet[Head[NProduct[(-1)^k, {k, 1, Infinity}]]]");
    ASSERT_STR_EQ(s, "NProduct");
    free(s);
    /* |f| -> 1/2: the product is 0 */
    ASSERT_CLOSE("Check[NProduct[(-1)^k/2, {k, 1, Infinity}], \"msg\"]", "0", 1e-15);
}

/* Issue 149: an outer binding of the index must not reach the convergence
 * tests or the period-2 sign analysis, which work on the factor at a symbolic
 * index outside NProduct's own Block.  Under Block[{k = 4}, ...] the factor
 * was the constant 24/25, so the product "tended to 0" (0.0), and the
 * alternating product skipped its pairing (1.02488 instead of 1). */
static void test_outer_index_binding(void) {
    ASSERT_CLOSE("Block[{k = 4}, NProduct[1 - 1/(k + 1)^2, {k, 1, Infinity}]]", "1/2", 1e-9);
    ASSERT_CLOSE("Block[{k = 4}, NProduct[1 + (-1)^k/k, {k, 2, Infinity}]]", "1", 1e-9);
    ASSERT_CLOSE("Block[{k = 4}, NSum[(-1)^k/k, {k, 1, Infinity}]]", "-Log[2]", 1e-9);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_far_tail);
    TEST(test_alternating_pairs);
    TEST(test_term_test);
    TEST(test_message_head);

    TEST(test_infinite_euler_maclaurin);
    TEST(test_finite);
    TEST(test_count_iterator);
    TEST(test_step_di);
    TEST(test_method_wynn);
    TEST(test_multidim);
    TEST(test_complex);
    TEST(test_goals);
    TEST(test_factors);
    TEST(test_long_finite);
    TEST(test_sin_identity);
    TEST(test_working_precision);
    TEST(test_divergence_direction);
    TEST(test_unevaluated_forms);
    TEST(test_attributes);
    TEST(test_memory_loop);
    TEST(test_outer_index_binding);

    printf("All nprod_tests passed.\n");
    return 0;
}
