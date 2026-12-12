#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_integrate_gunther_verbose.c
 *
 * The trace of Algorithm G, GeneralisedGunther`$VerboseLevel (the shared
 * trace of src/internal/algebraic/MethodVerbose.m, wired in
 * src/internal/gunther/: gVerbose and its siblings in GeneralisedGunther.m):
 *   - off (False, the default, and 0) prints nothing;
 *   - True prints the stages of an answered square root (the field, the
 *     Hermite step, the residues, the orders modulo good primes and the
 *     valuation test of Corollary 6.6, the Pade reconstruction, the remainder,
 *     the answer, the verification) and of a cube root (the Riemann-Hurwitz
 *     bound);
 *   - the presentation runs Trager's pipeline, whose passes print under
 *     GuntherPresent without Trager's flag (the nesting rule), once each;
 *     Trager's flag alone prints nothing of a GeneralisedGunther run;
 *   - a declined integrand prints its reason and the stage it came after;
 *   - level 2 adds the internal stages with their values;
 *   - the answer is the same with the trace off, at level 1 and at level 2.
 */
#include "trager_test_utils.h"
#include "verbose_trace_utils.h"

#define SQRT_OK "(x - 1)/((x + 2) Sqrt[x^3 - 1])"
#define CBRT_OK "x (3 - 2 x) (x^3 - x + 1)^(1/3)/(x - 1)^2"

static void define_helpers(void) {
    char* r = tr_eval(
        "guRun[f_, lvl_] := Block[{GeneralisedGunther`$VerboseLevel = lvl},"
        " Integrate[f, x, Method -> \"GeneralisedGunther\"]]; True");
    free(r);
}

static void test_default_off(void) {
    TRACE_EMPTY("Integrate[" SQRT_OK ", x, Method -> \"GeneralisedGunther\"]");
    /* the package is loaded lazily, by the call above: then the default is False */
    TR_TRUE("GeneralisedGunther`$VerboseLevel === False");
    TRACE_EMPTY("guRun[" CBRT_OK ", 0]");
    TRACE_EMPTY("guRun[1/Sqrt[x^3 + 1], False]");
    /* Trager's flag does not trace GeneralisedGunther, nor the Trager
       presentation pipeline it calls outside a Trager descent */
    TRACE_EMPTY("Block[{Trager`$VerboseLevel = True}, Integrate[" SQRT_OK ", x, Method -> \"GeneralisedGunther\"]]");
    TR_FALSE("GeneralisedGunther`Private`gVerboseQ[1]");
}

static void test_square_root(void) {
    TRACE_HAS("guRun[" SQRT_OK ", True]",
              "GeneralisedGunther: field (Field.m)",
              "base field K = Q",
              "eigencomponent, twist j = 1",
              "Hermite step (Hermite.m)",
              "f1 (simple poles) = (-1 + x)/(2 + x)",
              "residues: the factors a(z) of the residue polynomial",
              "orders modulo good primes (n = 2)",
              "N_p = {3, 3, 3}",
              "Corollary 6.6 valuation test",
              "torsion compatible = True",
              "fibre: the integer N (Order.m)",
              "Pade reconstruction (Pade.m) of u = A/(B y^j) at N = 3",
              "remainder = 0",
              "answer construction (Answer.m)",
              "verification: PossibleZeroQ[D[F, x] - f]",
              "verified = True",
              "GuntherIntegrate returns",
              "total CPU seconds",
              /* the nesting rule: Trager's pipeline under GuntherPresent */
              "  Trager: presentation: realForm (presentReal)",
              "  Trager: presentation: collectLogArgs",
              "presentation (Trager's pipeline",
              "GuntherPresent returns");
    /* each Trager pass printed once (no double printing) */
    TRACE_COUNT("guRun[" SQRT_OK ", True]", "Trager: presentation: collectLogArgs", 1);
}

static void test_cube_root(void) {
    TRACE_HAS("guRun[" CBRT_OK ", True]",
              "n = 3",
              "N by the Riemann-Hurwitz bound (n >= 3)",
              "Riemann-Hurwitz: N <= (2 g - 2 + n s)/((n - 2) d0)",
              "Pade reconstruction (Pade.m)",
              "GuntherIntegrate returns");
}

static void test_decline(void) {
    /* 1/Sqrt[x^3 + 1]: a holomorphic remainder, not a reduced sum of pullbacks */
    TRACE_HAS("guRun[1/Sqrt[x^3 + 1], True]",
              "GeneralisedGunther: No (not a reduced sum of pullbacks) thrown",
              "reason = holomorphic remainder is non-zero",
              "after stage = remainder f1 - Sum c_F",
              "GeneralisedGunther: declined",
              "value = $Failed");
    /* the Chebyshev obstruction (Hermite) */
    TRACE_HAS("guRun[1/((x + 1) (x^3 + 1)^(1/3)), True]", "thrown", "declined", "value = $Failed");
}

static void test_level_two(void) {
    TRACE_HAS("guRun[" SQRT_OK ", 2]",
              "GeneralisedGunther: split   [",
              "GeneralisedGunther: hermite   [",
              "GeneralisedGunther: candidateN   [",
              "leaves = ");
    TRACE_LACKS("guRun[" SQRT_OK ", 1]", "GeneralisedGunther: hermite   [");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        SQRT_OK, CBRT_OK, "1/Sqrt[x^3 + 1]", "1/((x + 1) (x^3 + 1)^(1/3))",
        "x/Sqrt[x^4 + 10 x^2 - 96 x - 71]", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{r0 = guRun[%s, False]}, Print[\"SAME=\", r0 === guRun[%s, 1] && r0 === guRun[%s, 2]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    TR_TRUE("GeneralisedGunther`$VerboseLevel === False");
}

int main(void) {
    tr_init();
    define_helpers();
    VT_TIMED(test_default_off);
    VT_TIMED(test_square_root);
    VT_TIMED(test_cube_root);
    VT_TIMED(test_decline);
    VT_TIMED(test_level_two);
    VT_TIMED(test_answers_unchanged);
    printf("gunther_verbose: %d assertions passed\n", tr_assertions);
    return 0;
}
