/* Tests for the one-dimensional NIntegrate engines and their symbolic
 * preprocessing (docs/design/nintegrate_review.md, Phases 1.1, 1.6, 3.4, 3.5,
 * 4.2, 4.3):
 *
 *  - MinRecursion: an initial uniform partition of 2^m panels (Gauss-Kronrod)
 *    or step 2^-m (double exponential), not a raised subdivision ceiling;
 *  - NIntegrate::izero when every sample is 0 (and its Check / Quiet surface,
 *    the AccuracyGoal escape, no message for an integrand free of x);
 *  - narrow peaks read off the integrand, at many positions and widths, on
 *    finite ranges, half lines and the whole line;
 *  - algebraic and logarithmic endpoint / interior singularities to full
 *    machine accuracy (offset substitution, the tanh-sinh range) and at
 *    WorkingPrecision -> 30;
 *  - the monotone phase substitution (Sin[Exp[x]] and its family) and the
 *    half-line cascade (contour rotation of a damped Fourier integrand, no
 *    General::unfl from internal samples);
 *  - the jumps of the lattice heads (Floor, Ceiling, Round, IntegerPart,
 *    FractionalPart, Mod, Quotient) and of relational heads of a
 *    non-polynomial argument;
 *  - sample-count bounds for smooth integrands and a per-call cost guard.
 *
 * Reference values are closed forms or mpmath (quad / quadosc at 25 digits),
 * never a Mathilda result.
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

/* |input - expected| < tol (absolute) */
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

/* relative error below 10^-d */
static bool rel_digits(const char* input, const char* expected, double d) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{r = (%s), t = N[%s, 60]}, NumberQ[r] && Abs[(r - t)/t] < 10^-%.3g]",
             input, expected, d);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) {
        char b2[4096];
        snprintf(b2, sizeof b2, "InputForm[N[%s, 17]]", input);
        char* v = eval_str(b2);
        fprintf(stderr, "  rel_digits FAIL: %s = %s, want %s to %g digits\n",
                input, v, expected, d);
        free(v);
    }
    free(s);
    return ok;
}

#define ASSERT_CLOSE(input, expected, tol)                                   \
    ASSERT_MSG(close_to((input), (expected), (tol)),                         \
               "%s ~= %s (tol %g)", (input), (expected), (tol))
#define ASSERT_DIGITS(input, expected, d)                                    \
    ASSERT_MSG(rel_digits((input), (expected), (d)),                         \
               "%s ~= %s (%g digits)", (input), (expected), (double)(d))

#define ASSERT_TRUE_EXPR(input)                                              \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, "True") == 0, "%s => %s", (input), _s);        \
        free(_s);                                                            \
    } while (0)

/* expr emits NIntegrate::tag (Check sees it) */
#define ASSERT_MSG_TAG(expr, tag)                                            \
    ASSERT_TRUE_EXPR("Check[" expr "; False, True, NIntegrate::" tag "]")
/* expr emits no message at all */
#define ASSERT_NO_MSG(expr)                                                  \
    ASSERT_TRUE_EXPR("Check[" expr "; True, False]")

/* ---------------------------------------------------------------------- */

static void test_minrecursion(void) {
    /* a peak the first rule never samples is found by the 2^m start panels;
     * the integrand is the quartic (no symbolic peak finder for it in the
     * Gauss-Kronrod method), the exact value 2 Gamma[5/4]/10^(3/2) */
    const char* q = "2 Gamma[5/4]/10^(3/2)";
    ASSERT_DIGITS("NIntegrate[Exp[-10^6 (x - 0.123456)^4], {x, 0, 10}, "
                  "Method -> \"GaussKronrodRule\", MinRecursion -> 6]", q, 10);
    /* the double-exponential rule: no verdict before step 2^-m */
    ASSERT_DIGITS("NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, "
                  "Method -> \"DoubleExponential\", MinRecursion -> 8]", "Sqrt[Pi]/1000", 9);
    /* the battery's I10 / O05 / O06 */
    ASSERT_DIGITS("NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, MinRecursion -> 5]",
                  "Sqrt[Pi]/1000", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-10^4 (x - 7.3)^2], {x, 0, 20}, MinRecursion -> 3]",
                  "Sqrt[Pi]/100", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, MinRecursion -> 10]",
                  "Sqrt[Pi]/1000", 10);
    /* MinRecursion on a smooth integrand changes nothing but the cost */
    ASSERT_DIGITS("NIntegrate[Exp[x], {x, 0, 1}, MinRecursion -> 4]", "E - 1", 14);
    ASSERT_DIGITS("NIntegrate[1/(1 + x^2), {x, -Infinity, Infinity}, MinRecursion -> 3]", "Pi", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x], {x, 0, Infinity}, MinRecursion -> 3]", "1", 13);
}

static void test_izero(void) {
    /* every sample 0: 0. with NIntegrate::izero */
    ASSERT_TRUE_EXPR("Quiet[NIntegrate[If[x > 2, 1, 0], {x, 0, 1}]] == 0");
    ASSERT_MSG_TAG("NIntegrate[If[x > 2, 1, 0], {x, 0, 1}]", "izero");
    ASSERT_MSG_TAG("NIntegrate[UnitStep[x - 2] Exp[x], {x, 0, 1}]", "izero");
    /* Quiet silences it, and Check does not see a message silenced inside */
    ASSERT_TRUE_EXPR("Check[Quiet[NIntegrate[If[x > 2, 1, 0], {x, 0, 1}]]; True, False]");
    /* a finite AccuracyGoal accepts a 0: no message */
    ASSERT_NO_MSG("NIntegrate[If[x > 2, 1, 0], {x, 0, 1}, AccuracyGoal -> 10]");
    /* an integrand free of x is 0 without doubt */
    ASSERT_NO_MSG("NIntegrate[0, {x, 0, 1}]");
    ASSERT_NO_MSG("NIntegrate[0, {x, -Infinity, Infinity}]");
    /* the double-exponential method sampling only zeros */
    ASSERT_MSG_TAG("NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, "
                   "Method -> \"DoubleExponential\"]", "izero");
    /* infinite ranges: no support found anywhere the probe looks */
    ASSERT_MSG_TAG("NIntegrate[UnitStep[x - 10^30] Exp[-x^2], {x, -Infinity, Infinity}]", "izero");
    ASSERT_MSG_TAG("NIntegrate[If[x > 10^30, 1, 0] Exp[-x], {x, 0, Infinity}]", "izero");
    /* the zero-run escalation finds a peak the symbolic scan cannot read
     * (a black-box integrand) instead of answering 0 */
    ASSERT_DIGITS("Module[{f}, f[x_?NumericQ] := Exp[-10^6 (x - 0.123456)^2]; "
                  "NIntegrate[f[x], {x, 0, 10}]]", "Sqrt[Pi]/1000", 9);
    /* a symmetric odd integrand that happens to cancel is not "all zero" */
    ASSERT_NO_MSG("NIntegrate[Sin[x]^3, {x, -Pi, Pi}]");
    ASSERT_NO_MSG("NIntegrate[x Exp[-x^2], {x, -Infinity, Infinity}]");
}

static void test_peaks_finite(void) {
    /* Gaussians of width 10^-2 .. 10^-5 at many positions in [0, 10] */
    static const char* cs[] = { "0.123456", "2.5", "7.3", "9.99", "0.001", "5" };
    static const int ks[] = { 4, 6, 8, 10 };
    char e[512], v[256];
    for (size_t i = 0; i < sizeof cs / sizeof cs[0]; i++)
        for (size_t j = 0; j < sizeof ks / sizeof ks[0]; j++) {
            snprintf(e, sizeof e, "NIntegrate[Exp[-10^%d (x - %s)^2], {x, 0, 10}]", ks[j], cs[i]);
            /* exact, a peak near an end being cut by it */
            snprintf(v, sizeof v, "Sqrt[Pi]/(2 10^%g) (Erf[10^%g (10 - %s)] + Erf[10^%g %s])",
                     ks[j] / 2.0, ks[j] / 2.0, cs[i], ks[j] / 2.0, cs[i]);
            /* the Automatic PrecisionGoal is 8 digits: ask 9 */
            ASSERT_DIGITS(e, v, 9);
        }
    /* a peak at an endpoint: half the Gaussian */
    ASSERT_DIGITS("NIntegrate[Exp[-10^8 x^2], {x, 0, 1}]", "Sqrt[Pi]/2/10^4", 9);
    /* Lorentzian, Sech^2 and a quartic peak */
    ASSERT_DIGITS("NIntegrate[1/((x - 0.37)^2 + 10^-10), {x, 0, 1}]",
                  "10^5 (ArcTan[0.37 10^5] + ArcTan[0.63 10^5])", 9);
    ASSERT_DIGITS("NIntegrate[Sech[2000 (x - 0.42)]^2, {x, 0, 1}]",
                  "(Tanh[2000 0.42] + Tanh[2000 0.58])/2000", 9);
    ASSERT_DIGITS("NIntegrate[Exp[-10^6 (x - 0.123456)^4], {x, 0, 10}]",
                  "2 Gamma[5/4]/10^(3/2)", 9);
    /* a peak on a background: both parts */
    ASSERT_DIGITS("NIntegrate[1 + Exp[-10^6 (x - 3.3)^2], {x, 0, 10}]", "10 + Sqrt[Pi]/1000", 10);
    /* the battery's D13 / F04 / F08 */
    ASSERT_DIGITS("NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}]", "Sqrt[Pi]/1000", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-10^4 (x - 7.3)^2], {x, 0, 20}]", "Sqrt[Pi]/100", 10);
}

static void test_peaks_infinite(void) {
    ASSERT_DIGITS("NIntegrate[Exp[-(x - 100)^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-(x + 500)^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-(x - 10^4)^2/4], {x, -Infinity, Infinity}]", "2 Sqrt[Pi]", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-10^4 (x - 3)^2], {x, -Infinity, Infinity}]", "Sqrt[Pi]/100", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-(x - 100)^2], {x, 0, Infinity}]", "Sqrt[Pi]", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-(x - 1000)^2], {x, 10, Infinity}]", "Sqrt[Pi]", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-(x + 100)^2], {x, -Infinity, 0}]", "Sqrt[Pi]", 10);
    ASSERT_DIGITS("NIntegrate[1/(1 + (x - 300)^2), {x, -Infinity, Infinity}]", "Pi", 10);
    /* two peaks, one broad next to the origin and one narrow far out */
    ASSERT_DIGITS("NIntegrate[Exp[-(x - 3)^2] + Exp[-10^4 (x - 500)^2], {x, -Infinity, Infinity}]",
                  "Sqrt[Pi] + Sqrt[Pi]/100", 10);
    /* the quartic, far out */
    ASSERT_DIGITS("NIntegrate[Exp[-(x - 1000)^4], {x, -Infinity, Infinity}]", "2 Gamma[5/4]", 10);
}

static void test_endpoint_singularities(void) {
    /* x^alpha at 0 for alpha in (-1, 0), and at nonzero endpoints */
    static const char* al[] = { "-0.1", "-0.5", "-0.7", "-0.9", "-0.95", "-1/3", "-2/3" };
    char e[512], v[256];
    for (size_t i = 0; i < sizeof al / sizeof al[0]; i++) {
        snprintf(e, sizeof e, "NIntegrate[x^(%s), {x, 0, 1}]", al[i]);
        snprintf(v, sizeof v, "1/(1 + (%s))", al[i]);
        ASSERT_DIGITS(e, v, 13);
        snprintf(e, sizeof e, "NIntegrate[(1 - x)^(%s), {x, 0, 1}]", al[i]);
        ASSERT_DIGITS(e, v, 13);
        snprintf(e, sizeof e, "NIntegrate[(x - 2)^(%s), {x, 2, 3}]", al[i]);
        ASSERT_DIGITS(e, v, 13);
        snprintf(e, sizeof e, "NIntegrate[Abs[x - 0.3]^(%s), {x, 0, 1}]", al[i]);
        snprintf(v, sizeof v, "(0.3^(1 + (%s)) + 0.7^(1 + (%s)))/(1 + (%s))", al[i], al[i], al[i]);
        ASSERT_DIGITS(e, v, 13);
    }
    /* the battery's B03 B05 B09 B14 C10 C12 */
    ASSERT_DIGITS("NIntegrate[x^(-0.9), {x, 0, 1}]", "10", 14);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}]", "Pi", 14);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}]", "Pi", 14);
    ASSERT_DIGITS("NIntegrate[x^(-1/3) (1 - x)^(-2/3), {x, 0, 1}]", "Gamma[2/3] Gamma[1/3]", 14);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}]", "2 Sqrt[0.3] + 2 Sqrt[0.7]", 14);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[Abs[x - 0.3]], {x, 0, 1}, Exclusions -> {0.3}]",
                  "2 Sqrt[0.3] + 2 Sqrt[0.7]", 14);
    /* with a smooth factor, and logarithms at nonzero endpoints */
    ASSERT_DIGITS("NIntegrate[x^(-0.9) Cos[x], {x, 0, 1}]", "Sum[(-1)^k/((2 k)! (2 k + 1/10)), {k, 0, 30}]", 13);
    ASSERT_DIGITS("NIntegrate[x^2/Sqrt[1 - x^2], {x, 0, 1}]", "Pi/4", 13);
    ASSERT_DIGITS("NIntegrate[Log[1 - x] Exp[x], {x, 0, 1}]", "-2.165382215326936359420986", 13);
    /* Gauss-Kronrod method: the endpoint handler alone (I43) */
    ASSERT_DIGITS("NIntegrate[x^(-0.9), {x, 0, 1}, Method -> \"GaussKronrodRule\"]", "10", 14);
    /* x^-0.9 costs a few hundred samples, not thousands */
    ASSERT_TRUE_EXPR("Module[{c = 0, f}, f[x_?NumericQ] := (c++; x^(-0.9)); "
                     "NIntegrate[f[x], {x, 0, 1}]; c < 600]");
}

static void test_endpoint_singularities_wp(void) {
    ASSERT_DIGITS("NIntegrate[x^(-9/10), {x, 0, 1}, WorkingPrecision -> 30]", "10", 26);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}, WorkingPrecision -> 30]", "Pi", 26);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}, WorkingPrecision -> 30]", "Pi", 26);
    ASSERT_DIGITS("NIntegrate[(1 - x)^(-2/3), {x, 0, 1}, WorkingPrecision -> 30]", "3", 26);
    /* both ends algebraic at a nonzero end: the offset substitution at the
     * working precision (32 of 40 places before, labelled 40: I48) */
    ASSERT_DIGITS("NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}, WorkingPrecision -> 40]", "Pi", 38);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}, WorkingPrecision -> 40]", "Pi", 38);
    ASSERT_DIGITS("NIntegrate[x^2/Sqrt[1 - x^2], {x, 0, 1}, WorkingPrecision -> 40]", "Pi/4", 38);
    ASSERT_DIGITS("NIntegrate[Log[1 - x] Exp[x], {x, 0, 1}, WorkingPrecision -> 40]",
                  "-E (EulerGamma + ExpIntegralE[1, 1])", 38);
    ASSERT_TRUE_EXPR("Precision[NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1}, WorkingPrecision -> 40]] >= 38");
}

static void test_phase_substitution(void) {
    ASSERT_DIGITS("NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]", "Pi/2 - SinIntegral[1]", 10);
    ASSERT_DIGITS("NIntegrate[Cos[Exp[x]], {x, 0, Infinity}]", "-CosIntegral[1]", 10);
    ASSERT_DIGITS("NIntegrate[Sin[Exp[x]], {x, -1, Infinity}]", "Pi/2 - SinIntegral[Exp[-1]]", 10);
    ASSERT_DIGITS("NIntegrate[Sin[-Exp[x]], {x, 0, Infinity}]", "SinIntegral[1] - Pi/2", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-x] Sin[Exp[2 x]], {x, 0, Infinity}]",
                  "0.2857366463228525949108082", 9);
    ASSERT_DIGITS("NIntegrate[Sin[x^2], {x, 1, Infinity}]", "0.3163887669343690237957889", 9);
    ASSERT_DIGITS("NIntegrate[Sin[x^2 + x], {x, 0, Infinity}]", "0.53487797453351756633", 9);
    ASSERT_DIGITS("NIntegrate[Sin[Sinh[x]], {x, 0, Infinity}]", "0.87308424265086753907", 9);
    /* fast: no exp-sinh march to x ~ e^700 (it ran past 60 s) */
    ASSERT_TRUE_EXPR("First[AbsoluteTiming[NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]]] < 2");
    /* the inverse-function caveat of the internal Solve is not the user's */
    ASSERT_NO_MSG("NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]");
}

static void test_halfline_cascade(void) {
    /* a damped Fourier integrand: rotated, no General::unfl from far samples */
    ASSERT_DIGITS("NIntegrate[Cos[1000 x] Exp[-x], {x, 0, Infinity}]", "1/(1 + 10^6)", 10);
    ASSERT_NO_MSG("NIntegrate[Cos[1000 x] Exp[-x], {x, 0, Infinity}]");
    ASSERT_DIGITS("NIntegrate[Exp[-x] Sin[50 x], {x, 0, Infinity}]", "50/2501", 10);
    ASSERT_DIGITS("NIntegrate[Exp[-2 x] Cos[300 x], {x, 0, Infinity}]", "2/(4 + 300^2)", 10);
    ASSERT_TRUE_EXPR("First[AbsoluteTiming[NIntegrate[Cos[1000 x] Exp[-x], {x, 0, Infinity}]]] < 1");
    /* exp-log integrands keep exp-sinh */
    ASSERT_DIGITS("NIntegrate[x^2 Exp[-x], {x, 0, Infinity}]", "2", 13);
}

static void test_lattice_heads(void) {
    ASSERT_DIGITS("NIntegrate[Floor[3 x] Exp[x], {x, 0, 1}]",
                  "Sum[k (Exp[(k + 1)/3] - Exp[k/3]), {k, 0, 2}]", 13);
    ASSERT_DIGITS("NIntegrate[Ceiling[x^2], {x, 0, 2}]",
                  "Sum[k (Sqrt[k] - Sqrt[k - 1]), {k, 1, 4}]", 13);
    ASSERT_DIGITS("NIntegrate[Round[x], {x, 0, 3.7}]", "6.8", 13);
    ASSERT_DIGITS("NIntegrate[Mod[x, 1], {x, 0, 3.5}]", "1.625", 13);
    ASSERT_DIGITS("NIntegrate[FractionalPart[x^2], {x, 0, 2}]",
                  "8/3 - Sum[k (Sqrt[k + 1] - Sqrt[k]), {k, 1, 3}]", 13);
    ASSERT_DIGITS("NIntegrate[IntegerPart[2 x], {x, 0, 1.7}]", "2.1", 13);
    ASSERT_DIGITS("NIntegrate[Floor[x] Sin[x], {x, 0, 10}]",
                  "Sum[k (Cos[k] - Cos[k + 1]), {k, 0, 9}]", 13);
    ASSERT_DIGITS("NIntegrate[Floor[1/x], {x, 1/100, 1}]", "HarmonicNumber[100] - 1", 13);
    ASSERT_DIGITS("NIntegrate[Round[x^2], {x, 0, 2}]", "2.616180823950703067709192", 13);
    ASSERT_DIGITS("NIntegrate[Quotient[7 x, 2], {x, 0, 1}]", "9/7", 13);
    /* relational heads of a non-polynomial argument, and If */
    ASSERT_DIGITS("NIntegrate[UnitStep[Sin[x]], {x, 0, 10}]", "2 Pi", 13);
    ASSERT_DIGITS("NIntegrate[Sign[Cos[x]], {x, 0, 5}]", "5 - 2 Pi", 13);
    ASSERT_DIGITS("NIntegrate[Abs[Sin[1000 x]], {x, 0, 1}]",
                  "(637 - Cos[1000 - 318 Pi])/1000", 10);
    ASSERT_DIGITS("NIntegrate[If[x < 0.7, 1, x^2], {x, 0, 1}]", "0.7 + (1 - 0.7^3)/3", 13);
    /* at WorkingPrecision the lattice levels are exact roots */
    ASSERT_DIGITS("NIntegrate[Floor[3 x] Exp[x], {x, 0, 1}, WorkingPrecision -> 30]",
                  "Sum[k (Exp[(k + 1)/3] - Exp[k/3]), {k, 0, 2}]", 25);
}

/* Infinite ranges with interior jumps or kinks: cut at the exact roots and
 * at the Exclusions points, each piece a NIntegrate of its own (issue #159
 * battery D01: 5 digits and NIntegrate::slwcon before). */
static void test_infinite_piecewise(void) {
    ASSERT_DIGITS("NIntegrate[Exp[-x] Boole[x < 2], {x, 0, Infinity}]", "1 - Exp[-2]", 14);
    ASSERT_DIGITS("NIntegrate[Exp[-x] If[x < 2, 1, 0], {x, 0, Infinity}]", "1 - Exp[-2]", 14);
    ASSERT_DIGITS("NIntegrate[Exp[-x] UnitStep[2 - x], {x, 0, Infinity}]", "1 - Exp[-2]", 14);
    ASSERT_DIGITS("NIntegrate[Exp[-x^2] Sign[x - 1], {x, -Infinity, Infinity}]",
                  "-Sqrt[Pi] Erf[1]", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-Abs[x - 3]], {x, -Infinity, Infinity}]", "2", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x] Piecewise[{{x, x < 1}, {1, x < 3}}, 0], {x, 0, Infinity}]",
                  "1 - 2/E + 1/E - Exp[-3]", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x] Boole[1 < x < 2], {x, 0, Infinity}]",
                  "Exp[-1] - Exp[-2]", 14);
    /* the piece where the integrand vanishes does not say izero */
    ASSERT_NO_MSG("NIntegrate[Exp[-x] Boole[x < 2], {x, 0, Infinity}]");
    /* an integral that is 0 still does */
    ASSERT_MSG_TAG("NIntegrate[If[x > 10^30, 1, 0] Exp[-x], {x, 0, Infinity}]", "izero");
}

static void test_smooth_sample_counts(void) {
    /* a smooth integrand is settled in one or a few panels; the bound leaves
     * room for the oscillation probe a black box needs (~46 samples) */
    ASSERT_TRUE_EXPR("Module[{c = 0, f}, f[x_?NumericQ] := (c++; Exp[x]); "
                     "NIntegrate[f[x], {x, 0, 1}]; c <= 80]");
    ASSERT_TRUE_EXPR("Module[{c = 0, f}, f[x_?NumericQ] := (c++; Sqrt[1 + x^3]); "
                     "NIntegrate[f[x], {x, 0, 2}]; c <= 110]");
    /* a first panel must not accept an undersampled oscillation (3183
     * periods; the 10-21 pair did, at 0.0375) */
    ASSERT_DIGITS("NIntegrate[Cos[10^4 x^2], {x, 0, 1}]",
                  "Sqrt[Pi/2] FresnelC[100 Sqrt[2/Pi]]/100", 10);
    ASSERT_DIGITS("NIntegrate[Sqrt[1 + x^3], {x, 0, 2}]", "3.241309263195272556705", 14);
    ASSERT_DIGITS("NIntegrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]", "2 Pi/Sqrt[3]", 14);
    ASSERT_DIGITS("NIntegrate[x^20, {x, 0, 1}]", "1/21", 14);
}

static void test_overhead_guard(void) {
    /* a loose bound on the per-call cost of a trivial integral (the integrand
     * varies, so nothing is memoised): well under 1 ms a call even on a
     * loaded machine */
    ASSERT_TRUE_EXPR("First[AbsoluteTiming[Do[NIntegrate[x^2 + k, {x, 0, 1}], {k, 200}]]]/200 < 0.001");
    ASSERT_TRUE_EXPR("First[AbsoluteTiming[Do[NIntegrate[k Exp[-x^2], {x, -Infinity, Infinity}], "
                     "{k, 200}]]]/200 < 0.002");
}

static void test_oscillatory_wp(void) {
    /* the half-line oscillatory rules at WorkingPrecision -> 30 deliver the
     * working precision (20 and 18 digits before) */
    ASSERT_DIGITS("NIntegrate[Sin[x]/x, {x, 0, Infinity}, WorkingPrecision -> 30]", "Pi/2", 27);
    ASSERT_DIGITS("NIntegrate[Sin[x^2], {x, 0, Infinity}, WorkingPrecision -> 30]", "Sqrt[Pi/8]", 27);
    ASSERT_DIGITS("NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, WorkingPrecision -> 30]",
                  "Pi/(2 E)", 27);
    ASSERT_DIGITS("NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, "
                  "Method -> \"DoubleExponentialOscillatory\", WorkingPrecision -> 30]", "Pi/(2 E)", 27);
    /* internal samples of the MPFR half line are silent */
    ASSERT_NO_MSG("NIntegrate[Exp[(-1 + I) x], {x, 0, Infinity}, WorkingPrecision -> 30]");
    ASSERT_DIGITS("NIntegrate[Exp[(-1 + I) x], {x, 0, Infinity}, WorkingPrecision -> 30]",
                  "(1 + I)/2", 27);
}

static void test_divergent_no_finite_part(void) {
    /* A non-integrable singularity is reported, never replaced by the finite
     * part Wynn's epsilon extrapolates a divergent sequence of totals to
     * (1/x^2 on [0, 1] was -1., 1/x^1.5 was -2., 1/x^3 was 0., silently) */
    static const char* ps[] = { "1", "3/2", "1.5", "2", "3" };
    static const char* forms[] = {
        "NIntegrate[x^-(%s), {x, 0, 1}]",
        "NIntegrate[(1 - x)^-(%s), {x, 0, 1}]",
        "NIntegrate[(x - 2)^-(%s), {x, 2, 3}]",
        "NIntegrate[Abs[x - 0.3]^-(%s), {x, 0, 1}]",
        "NIntegrate[x^-(%s), {x, 0, 1}, Method -> \"GaussKronrodRule\"]",
        "NIntegrate[x^-(%s), {x, 0, 1}, Method -> \"DoubleExponential\"]",
        "NIntegrate[x^-(%s), {x, 0, 1}, WorkingPrecision -> 30]",
        "NIntegrate[(1 - x)^-(%s), {x, 0, 1}, WorkingPrecision -> 30]",
    };
    char e[512], t[768];
    for (size_t i = 0; i < sizeof ps / sizeof ps[0]; i++)
        for (size_t j = 0; j < sizeof forms / sizeof forms[0]; j++) {
            /* the WorkingPrecision forms grind through every level (~7 s):
             * two exponents suffice there */
            if (strstr(forms[j], "WorkingPrecision") && i != 1 && i != 3) continue;
            snprintf(e, sizeof e, forms[j], ps[i]);
            /* a message, and no small finite value (one evaluation) */
            snprintf(t, sizeof t, "Module[{v}, Quiet[Check[v = %s; False, Abs[v] > 10]]]", e);
            ASSERT_TRUE_EXPR(t);
        }
    /* the same integrand plus a smooth part */
    ASSERT_TRUE_EXPR("Check[NIntegrate[1/x^2 + Sin[x], {x, 0, 1}]; False, True]");
    /* an integrable neighbour still converges silently */
    ASSERT_DIGITS("NIntegrate[x^-0.99, {x, 0, 1}]", "100", 12);
    ASSERT_NO_MSG("NIntegrate[x^-0.99, {x, 0, 1}]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_minrecursion);
    TEST(test_izero);
    TEST(test_peaks_finite);
    TEST(test_peaks_infinite);
    TEST(test_endpoint_singularities);
    TEST(test_endpoint_singularities_wp);
    TEST(test_phase_substitution);
    TEST(test_halfline_cascade);
    TEST(test_lattice_heads);
    TEST(test_infinite_piecewise);
    TEST(test_smooth_sample_counts);
    TEST(test_oscillatory_wp);
    TEST(test_divergent_no_finite_part);
    TEST(test_overhead_guard);

    printf("All nint_1d_tests passed.\n");
    return 0;
}
