/* Tests for the closing round of the NIntegrate campaign:
 *
 *  - the divergence screen of oscillatory integrands on infinite ranges
 *    (osc_tail_divergent_machine): a family of conditionally convergent
 *    integrals keeps full accuracy at machine precision and at
 *    WorkingPrecision -> 30, silently; a family of divergent ones (half-period
 *    integrals that do not decay) warns NIntegrate::slwcon instead of
 *    returning a regularised value in silence;
 *  - oscillatory integrands on the whole line at WorkingPrecision (the two
 *    half lines);
 *  - the offset substitution at WorkingPrecision keeps a non-dyadic exact far
 *    end exact (a 2F1 continuation integral split at its branch point 10/37
 *    had a relative error 1.7e-17 under a 40-digit label);
 *  - a finite-element solution integrated over a region its mesh does not
 *    cover stays unevaluated with NIntegrate::reg (it used to run for
 *    minutes, extrapolating the interpolant);
 *  - Method -> "SymbolicPreprocessing" and Method -> "UnitCubeRescaling".
 *
 * Reference values are closed forms or mpmath (quadosc / quad at 40 digits),
 * never a Mathilda result.  Every divergence verdict is derived from first
 * principles in the comment next to it.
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
#include <time.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

/* relative (or, for a zero reference, absolute) error below 10^-d, the
 * result a number */
static bool rel_digits(const char* input, const char* expected, double d) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{r = (%s), t = N[%s, 60]}, NumberQ[r] && "
             "Abs[r - t] < 10^-%.3g Max[Abs[t], 1/10]]",
             input, expected, d);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) {
        char b2[8192];
        snprintf(b2, sizeof b2, "InputForm[%s]", input);
        char* v = eval_str(b2);
        fprintf(stderr, "  rel_digits FAIL: %s = %s, want %s to %g digits\n",
                input, v, expected, d);
        free(v);
    }
    free(s);
    return ok;
}

#define ASSERT_DIGITS(input, expected, d)                                    \
    ASSERT_MSG(rel_digits((input), (expected), (d)),                         \
               "%s ~= %s (%g digits)", (input), (expected), (double)(d))

#define ASSERT_TRUE_EXPR(input)                                              \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, "True") == 0, "%s => %s", (input), _s);        \
        free(_s);                                                            \
    } while (0)

/* ---------------------------------------------------------------------- */

/* Conditionally convergent on [0, oo) (or the stated range), with their
 * values: closed forms, the rest mpmath quadosc at 40 digits. */
typedef struct { const char* f; const char* lo; const char* hi; const char* v; } OscCase;

static const OscCase CONVERGENT[] = {
    { "Sin[x]/x", "0", "Infinity", "Pi/2" },
    { "Sin[x]/Sqrt[x]", "0", "Infinity", "Sqrt[Pi/2]" },
    { "Sin[x^2]", "0", "Infinity", "Sqrt[Pi/8]" },
    { "Cos[x^2]", "0", "Infinity", "Sqrt[Pi/8]" },
    { "x Sin[x]/(x^2 + 1)", "0", "Infinity", "Pi/(2 E)" },
    { "Cos[x]/(1 + x^2)", "0", "Infinity", "Pi/(2 E)" },
    { "Sin[x] Log[x]/x", "0", "Infinity", "-EulerGamma Pi/2" },
    { "BesselJ[0, x]", "0", "Infinity", "1" },
    { "BesselJ[0, x] BesselJ[1, x]", "0", "Infinity", "1/2" },
    /* u = x^2: (1/2) u^(-1/4) Sin[u] du */
    { "Sqrt[x] Sin[x^2]", "0", "Infinity", "Gamma[3/4] Sin[3 Pi/8]/2" },
    { "Sin[x]/x^(3/10)", "0", "Infinity", "Gamma[7/10] Sin[7 Pi/20]" },
    { "Exp[-x/10] Sin[x]", "0", "Infinity", "100/101" },
    { "Sin[x]/Log[x + 2]", "0", "Infinity",
      "1.0515505877209876376137681194804929" },
    { "Cos[x]/Sqrt[1 + x]", "0", "Infinity",
      "0.23219939005526460574320638668269286" },
    { "x Sin[2 x]/(x^2 + 4)", "0", "Infinity", "Pi/(2 E^4)" },
    { "Cos[x]/(1 + x^2)", "-Infinity", "Infinity", "Pi/E" },
    { "Sin[x]/x", "-Infinity", "Infinity", "Pi" },
    /* Exp[x/10] decays toward -oo */
    { "Cos[x] Exp[x/10]", "-Infinity", "0", "10/101" },
};

/* Divergent: the integral over a half-period does not tend to 0, which is
 * necessary for the improper integral to converge.
 *   x^p Sin[x], p >= 0: half-period integrals ~ 2 x^p (p = 0: Sin, Cos;
 *     x^(1/10), Sqrt[x], x; Log[x] grows too);
 *   Exp[x/10] Cos[x]: they grow like e^(x/10);
 *   x Cos[x^2] = (1/2) Cos[u] du and x^2 Sin[x^2] = (1/2) Sqrt[u] Sin[u] du
 *     under u = x^2: non-decaying and growing;
 *   Sqrt[x] BesselJ[0, x] ~ Sqrt[2/Pi] Cos[x - Pi/4]: constant amplitude;
 *   Sin[x] (1 + 1/(1 + x^2)): amplitude -> 1.
 * On the whole line every one of them diverges at either end. */
static const OscCase DIVERGENT[] = {
    { "Sin[x] Sqrt[x]", "0", "Infinity", NULL },
    { "Sin[x]", "0", "Infinity", NULL },
    { "Cos[x]", "0", "Infinity", NULL },
    { "x Sin[x]", "0", "Infinity", NULL },
    { "Exp[x/10] Cos[x]", "0", "Infinity", NULL },
    { "x Cos[x^2]", "0", "Infinity", NULL },
    { "Sin[x] Log[x]", "0", "Infinity", NULL },
    { "x^(1/10) Sin[x]", "0", "Infinity", NULL },
    { "Sqrt[x] BesselJ[0, x]", "0", "Infinity", NULL },
    { "Sin[x] (1 + 1/(1 + x^2))", "0", "Infinity", NULL },
    { "x^2 Sin[x^2]", "0", "Infinity", NULL },
    { "Sqrt[x] Sin[3 x]", "0", "Infinity", NULL },
    { "Sin[x]", "-Infinity", "Infinity", NULL },
    { "Cos[x]", "-Infinity", "Infinity", NULL },
    { "x Sin[x]", "-Infinity", "Infinity", NULL },
    { "Cos[x] Exp[-x/10]", "-Infinity", "0", NULL },
};

#define NCASES(a) (sizeof(a) / sizeof((a)[0]))

static void test_osc_convergent(void) {
    char call[1024], chk[1200];
    for (size_t i = 0; i < NCASES(CONVERGENT); i++) {
        const OscCase* c = &CONVERGENT[i];
        snprintf(call, sizeof call, "NIntegrate[%s, {x, %s, %s}]", c->f, c->lo, c->hi);
        ASSERT_DIGITS(call, c->v, 12);
        snprintf(chk, sizeof chk, "Check[%s; True, False]", call);
        ASSERT_TRUE_EXPR(chk);
        snprintf(call, sizeof call, "NIntegrate[%s, {x, %s, %s}, WorkingPrecision -> 30]",
                 c->f, c->lo, c->hi);
        ASSERT_DIGITS(call, c->v, 28);
        snprintf(chk, sizeof chk, "Check[%s; True, False]", call);
        ASSERT_TRUE_EXPR(chk);
    }
}

static void test_osc_divergent(void) {
    char call[1024], chk[1400];
    for (size_t i = 0; i < NCASES(DIVERGENT); i++) {
        const OscCase* c = &DIVERGENT[i];
        for (int wp = 0; wp < 2; wp++) {
            snprintf(call, sizeof call, "NIntegrate[%s, {x, %s, %s}%s]", c->f, c->lo, c->hi,
                     wp ? ", WorkingPrecision -> 30" : "");
            /* the message, through Check ... */
            snprintf(chk, sizeof chk, "Check[%s; False, True, NIntegrate::slwcon]", call);
            ASSERT_TRUE_EXPR(chk);
            /* ... silenced by Quiet; a number or the call unevaluated */
            snprintf(chk, sizeof chk,
                     "Module[{r = Quiet[%s]}, NumberQ[r] || Head[r] === NIntegrate]", call);
            ASSERT_TRUE_EXPR(chk);
        }
    }
    /* the explicit oscillatory methods are screened as well */
    ASSERT_TRUE_EXPR("Check[NIntegrate[Sin[x] Sqrt[x], {x, 0, Infinity}, "
                     "Method -> \"LevinRule\"]; False, True, NIntegrate::slwcon]");
    ASSERT_TRUE_EXPR("Check[NIntegrate[x Sin[x], {x, 0, Infinity}, "
                     "Method -> \"DoubleExponentialOscillatory\"]; False, True, "
                     "NIntegrate::slwcon]");
    ASSERT_TRUE_EXPR("Check[NIntegrate[Sin[x], {x, 1, Infinity}, "
                     "Method -> \"ExtrapolatingOscillatory\"]; False, True, "
                     "NIntegrate::slwcon]");
    /* convergent ones under the explicit methods stay silent */
    ASSERT_TRUE_EXPR("Check[NIntegrate[Sin[x]/x, {x, 0, Infinity}, "
                     "Method -> \"LevinRule\"]; True, False]");
    /* a divergent integral is no longer escalated or ground at high
     * precision: well under a second */
    clock_t t0 = clock();
    char* s = eval_str("Quiet[NIntegrate[x^2 Sin[x^2], {x, 0, Infinity}, "
                       "WorkingPrecision -> 30]]");
    free(s);
    ASSERT_MSG((double)(clock() - t0) / CLOCKS_PER_SEC < 5.0, "%s", "divergent WP run too slow");
    /* no leak on the screen's paths */
    assert_eval_leak_free("Quiet[NIntegrate[Sin[x] Sqrt[x], {x, 0, Infinity}]]");
    assert_eval_leak_free("NIntegrate[Sin[x]/x, {x, 0, Infinity}]");
    assert_eval_leak_free("Quiet[NIntegrate[Exp[x/10] Cos[x], {x, 0, Infinity}]]");
}

/* the offset substitution of a singular end at WorkingPrecision: the far end
 * stays exact when it is not a double */
static void test_offset_exact_far_end(void) {
    /* Int_{1/3}^1 (1 - x)^(-1/2) dx = 2 Sqrt[2/3] */
    ASSERT_DIGITS("NIntegrate[1/Sqrt[1 - x], {x, 1/3, 1}, WorkingPrecision -> 40]",
                  "2 Sqrt[2/3]", 38);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[1 - x^2], {x, 1/3, 1}, WorkingPrecision -> 40]",
                  "Pi/2 - ArcSin[1/3]", 38);
    ASSERT_DIGITS("NIntegrate[1/Sqrt[x - 1/7], {x, 1/7, 10/37}, WorkingPrecision -> 40]",
                  "2 Sqrt[10/37 - 1/7]", 38);
    /* the HypergeometricPFQ continuation test: the [1/z, 1] piece carries
     * the branch point of 2F1 at t = 1/z (mpmath quad, 50 digits) */
    const char* f = "t^(-3/5) (1 - t)^(2/5) Hypergeometric2F1[1/3, 3/4, 7/4, 37/10 t]";
    char call[1024];
    snprintf(call, sizeof call, "Re[NIntegrate[%s, {t, 10/37, 1}, WorkingPrecision -> 40, "
             "PrecisionGoal -> 25]]", f);
    ASSERT_DIGITS(call, "0.80353605630883700970642437813220443008985639427754", 30);
    snprintf(call, sizeof call, "NIntegrate[%s, {t, 0, 10/37, 1}, WorkingPrecision -> 40, "
             "PrecisionGoal -> 25] Gamma[9/5]/(Gamma[2/5] Gamma[7/5])", f);
    ASSERT_DIGITS(call, "HypergeometricPFQ[{1/3, 3/4, 2/5}, {7/4, 9/5}, 37/10]", 30);
}

/* a finite-element solution over a region outside its mesh */
static void test_fem_region(void) {
    char* s = eval_str("sqW6 = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 1, "
                       "DirichletCondition[u[x, y] == 0, True]}, u, "
                       "{x, y} \\[Element] Rectangle[]]; 0");
    free(s);
    clock_t t0 = clock();
    ASSERT_TRUE_EXPR("Check[NIntegrate[sqW6[x, y], {x, y} \\[Element] Disk[]]; False, "
                     "True, NIntegrate::reg]");
    ASSERT_TRUE_EXPR("Head[Quiet[NIntegrate[sqW6[x, y], {x, y} \\[Element] Disk[]]]] === "
                     "NIntegrate");
    ASSERT_MSG((double)(clock() - t0) / CLOCKS_PER_SEC < 2.0, "%s", "outside region slow");
    /* inside the mesh: the region lowering, against the same integral in
     * polar coordinates */
    ASSERT_TRUE_EXPR("Abs[NIntegrate[sqW6[x, y], {x, y} \\[Element] Disk[{1/2, 1/2}, 1/4]] - "
                     "NIntegrate[r sqW6[1/2 + r Cos[t], 1/2 + r Sin[t]], {r, 0, 1/4}, "
                     "{t, 0, 2 Pi}]] < 10^-8");
    ASSERT_TRUE_EXPR("Check[NIntegrate[sqW6[x, y], {x, y} \\[Element] "
                     "Disk[{1/2, 1/2}, 1/4]]; True, False]");
    s = eval_str("ClearAll[sqW6]; 0");
    free(s);
}

/* P(x) e^q(x) {Cos|Sin}(w x + phi) on the line: the contour at the saddle */
static void test_gauss_fourier_shift(void) {
    /* Sqrt[100 Pi] e^-25 = 2.5e-10 from an integrand of size 1 */
    ASSERT_DIGITS("NIntegrate[Cos[x] Exp[-x^2/100], {x, -Infinity, Infinity}]",
                  "Sqrt[100 Pi] Exp[-25]", 13);
    ASSERT_DIGITS("NIntegrate[Cos[x] Exp[-x^2/100], {x, -Infinity, Infinity}, "
                  "WorkingPrecision -> 30]", "Sqrt[100 Pi] Exp[-25]", 27);
    ASSERT_DIGITS("NIntegrate[Cos[x] Exp[-x^2/100], {x, Infinity, -Infinity}]",
                  "-Sqrt[100 Pi] Exp[-25]", 13);
    ASSERT_DIGITS("NIntegrate[Cos[3 x] Exp[-x^2], {x, -Infinity, Infinity}]",
                  "Sqrt[Pi] Exp[-9/4]", 14);
    /* Int x^2 e^(x - x^2) Sin[2x + 1]: the closed form by completing the
     * square, Im of e^(i) Int x^2 e^(-x^2 + (1 + 2 i) x) dx
     *   = Im[e^i Sqrt[Pi] e^(c^2/4) (1/2 + c^2/4)], c = 1 + 2 i */
    ASSERT_DIGITS("NIntegrate[Sin[2 x + 1] x^2 Exp[-x^2 + x], {x, -Infinity, Infinity}]",
                  "Im[Exp[I] Sqrt[Pi] Exp[(1 + 2 I)^2/4] (1/2 + (1 + 2 I)^2/4)]", 13);
    /* silent */
    ASSERT_TRUE_EXPR("Check[NIntegrate[Cos[x] Exp[-x^2/100], {x, -Infinity, Infinity}]; "
                     "True, False]");
    assert_eval_leak_free("NIntegrate[Cos[x] Exp[-x^2/100], {x, -Infinity, Infinity}]");
}

/* Method -> "SymbolicPreprocessing" and "UnitCubeRescaling" */
static void test_preprocessor_methods(void) {
    const char* g = "Sqrt[Pi] Erf[1]";
    ASSERT_DIGITS("NIntegrate[Exp[-x^2], {x, -1, 1}, Method -> {\"SymbolicPreprocessing\", "
                  "\"EvenOddSubdivision\" -> True}]", g, 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x^2], {x, -1, 1}, Method -> {\"SymbolicPreprocessing\", "
                  "\"EvenOddSubdivision\" -> False, Method -> \"GaussKronrodRule\"}]", g, 13);
    ASSERT_DIGITS("NIntegrate[UnitStep[x - 1/3] Exp[x], {x, 0, 1}, Method -> "
                  "{\"SymbolicPreprocessing\", \"SymbolicPiecewiseSubdivision\" -> True}]",
                  "E - Exp[1/3]", 13);
    /* with the oscillatory rules switched off, Sin[x]/x on the half line is
     * left to the plain rules, which say they fell short */
    ASSERT_TRUE_EXPR("Check[NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> "
                     "{\"SymbolicPreprocessing\", \"OscillatorySelection\" -> False}]; False, True]");
    ASSERT_TRUE_EXPR("Check[NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> "
                     "{\"SymbolicPreprocessing\", \"EvenOddSubdivision\" -> 3}]; False, True, "
                     "NIntegrate::badopt]");
    ASSERT_TRUE_EXPR("Check[NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> "
                     "{\"SymbolicPreprocessing\", \"Bogus\" -> True}]; False, True, NIntegrate::optx]");
    /* UnitCubeRescaling: every kind of range, a dependent bound, an inner
     * method, WorkingPrecision */
    ASSERT_DIGITS("NIntegrate[Exp[-x^2], {x, 0, Infinity}, Method -> \"UnitCubeRescaling\"]",
                  "Sqrt[Pi]/2", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}, Method -> "
                  "{\"UnitCubeRescaling\", Method -> \"GaussKronrodRule\"}]", "Sqrt[Pi]", 12);
    ASSERT_DIGITS("NIntegrate[1/(1 + x^2), {x, -Infinity, 0}, Method -> \"UnitCubeRescaling\"]",
                  "Pi/2", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x], {x, Infinity, 0}, Method -> \"UnitCubeRescaling\"]", "-1", 13);
    ASSERT_DIGITS("NIntegrate[Exp[x], {x, 0, -Infinity}, Method -> \"UnitCubeRescaling\"]", "-1", 13);
    ASSERT_DIGITS("NIntegrate[x y, {x, 0, 1}, {y, 0, x}, Method -> \"UnitCubeRescaling\"]",
                  "1/8", 13);
    ASSERT_DIGITS("NIntegrate[x y, {x, 0, 1}, {y, 0, x}, Method -> {\"UnitCubeRescaling\", "
                  "\"FunctionalRangeChange\" -> False}]", "1/8", 13);
    ASSERT_DIGITS("NIntegrate[Exp[-x^2], {x, 0, Infinity}, Method -> \"UnitCubeRescaling\", "
                  "WorkingPrecision -> 30]", "Sqrt[Pi]/2", 27);
    ASSERT_DIGITS("NIntegrate[x^2 + y^2, {x, y} \\[Element] Disk[], Method -> "
                  "\"UnitCubeRescaling\"]", "Pi/2", 12);
    ASSERT_TRUE_EXPR("Check[NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> "
                     "{\"UnitCubeRescaling\", \"Foo\" -> 1}]; False, True, NIntegrate::optx]");
    ASSERT_TRUE_EXPR("Check[NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> {\"UnitCubeRescaling\", "
                     "Method -> \"UnitCubeRescaling\"}]; False, True, NIntegrate::method]");
    ASSERT_TRUE_EXPR("Check[NIntegrate[Exp[-x^2], {x, 0, 1}, Method -> {\"UnitCubeRescaling\", "
                     "\"FunctionalRangeChange\" -> 2}]; False, True, NIntegrate::badopt]");
    assert_eval_leak_free("NIntegrate[x y, {x, 0, 1}, {y, 0, x}, Method -> \"UnitCubeRescaling\"]");
    assert_eval_leak_free("NIntegrate[Exp[-x^2], {x, -1, 1}, Method -> "
                          "{\"SymbolicPreprocessing\", \"EvenOddSubdivision\" -> False}]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_offset_exact_far_end);
    TEST(test_fem_region);
    TEST(test_osc_convergent);
    TEST(test_osc_divergent);
    TEST(test_gauss_fourier_shift);
    TEST(test_preprocessor_methods);

    printf("All nint_osc tests passed.\n");
    return 0;
}
