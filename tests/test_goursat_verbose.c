#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_goursat_verbose.c
 *
 * The trace of the generalised Goursat reduction, GeneralisedGoursat`
 * $VerboseLevel (the shared trace of src/internal/algebraic/MethodVerbose.m,
 * wired in src/internal/goursat/: ggVerbose and its siblings in Common.m):
 *   - off (False, the default, and 0) prints nothing;
 *   - True prints the stages of an answered square-root integrand (the
 *     classification, Hermite, Goursat's involution as a Moebius map with its
 *     conic descent and the reduced rational integrand, the residual's kind,
 *     the verification, the rational integral and the map back, the
 *     presentation), of a cube root and a fourth root;
 *   - a certified non-elementary integrand prints its second-kind residual, a
 *     declined one its reason and the stage it came after;
 *   - level 2 adds the internal stages with their values;
 *   - Trager's flag does not trace the method;
 *   - the answer is the same with the trace off, at level 1 and at level 2.
 */
#include "trager_test_utils.h"
#include "verbose_trace_utils.h"

#define SQRT_OK "(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1])"

static void define_helpers(void) {
    char* r = tr_eval(
        "ggRun[f_, lvl_] := Block[{GeneralisedGoursat`$VerboseLevel = lvl},"
        " Integrate[f, t, Method -> \"GeneralisedGoursat\"]]; True");
    free(r);
}

static void test_default_off(void) {
    TRACE_EMPTY("Integrate[" SQRT_OK ", t, Method -> \"GeneralisedGoursat\"]");
    /* the package is loaded lazily, by the call above: then the default is False */
    TR_TRUE("GeneralisedGoursat`$VerboseLevel === False");
    TRACE_EMPTY("ggRun[1/(t^3 - 1)^(1/3), 0]");
    TRACE_EMPTY("ggRun[1/Sqrt[t^3 - 1], False]");
    TRACE_EMPTY("ggRun[1/Sqrt[t^5 + 1], \"yes\"]");
    /* another method's flag does not trace this one */
    TRACE_EMPTY("Block[{Trager`$VerboseLevel = True}, Integrate[" SQRT_OK ", t, Method -> \"GeneralisedGoursat\"]]");
    TR_FALSE("GeneralisedGoursat`Private`ggVerboseQ[1]");
}

static void test_square_root(void) {
    TRACE_HAS("ggRun[" SQRT_OK ", True]",
              "GeneralisedGoursat: classification (Q(x, R^(1/n)))",
              "type = Sqrt",
              "R = 1 + t^4",
              "reduction of Integral F dt/y^1 on y^2 = R",
              "Hermite reduction (Hermite.m)",
              "Klein four-group of involutions",
              "Goursat involution (Moebius map)",
              "S(t) = t^(-1)",
              "descent X(t) = (1 + t^2)/t",
              "conic descent",
              "reduced rational integrand rho(m) = 2/(2 + m",   /* private context stripped */
              "kind = zero (elementary)",
              "verdict of the integrand",
              "verification (Verify.m): chain rule on the deferred answer",
              "verified = True",
              "reduced rational integral (RatInt.m, route",
              "map back",
              "GoursatIntegrate returns",
              "total CPU seconds",
              "presentation (Present.m)",
              "presentation candidate",
              "ArcTan continuity repair",
              "GoursatPresent returns");
}

static void test_cube_and_fourth_roots(void) {
    TRACE_HAS("ggRun[1/(t^3 - 1)^(1/3), True]",
              "type = Cbrt",
              "cube root: the Hessian covariant and its roots",
              "cube root: component on the Hessian root",
              "uniformiser u(t, y)",
              "GoursatIntegrate returns");
    TRACE_HAS("ggRun[1/(t^4 - 1)^(1/4), True]",
              "type = Qrt",
              "fourth root: binomial quartic",
              "uniformiser u = y/(t - e)",
              "GoursatIntegrate returns");
}

static void test_not_elementary_and_decline(void) {
    /* 1/Sqrt[t^3 - 1]: a first-kind residual, certified (Integrate keeps it) */
    TRACE_HAS("ggRun[1/Sqrt[t^3 - 1], True]",
              "kind = second-kind (not exact, no residues: a certificate of non-elementarity)",
              "status = non-elementary",
              "value = {\"not elementary\", 0, 1/Sqrt[-1 + t^3]}");
    /* a quintic radicand is out of scope */
    TRACE_HAS("ggRun[1/Sqrt[t^5 + 1], True]",
              "GeneralisedGoursat: Decline thrown",
              "reason = unsupported radicand",
              "after stage = classification (Q(x, R^(1/n)))",
              "value = $Failed");
}

static void test_level_two(void) {
    /* the internal stages with their values */
    TRACE_HAS("ggRun[" SQRT_OK ", 2]",
              "GeneralisedGoursat: hermite   [",
              "GeneralisedGoursat: sqrtReduce   [",
              "GeneralisedGoursat: verify (deferred)   [",
              "leaves = ",
              "presentation candidates");
    /* level 1 does not print them */
    TRACE_LACKS("ggRun[" SQRT_OK ", 1]", "GeneralisedGoursat: hermite   [");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        SQRT_OK, "1/(t^3 - 1)^(1/3)", "1/(t^4 - 1)^(1/4)", "t/Sqrt[(t^2-1)(t^2-4)]",
        "1/Sqrt[t^3 - 1]", "t (2 t^3 - 1)/(t^3 - 1)^(1/3)", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{r0 = ggRun[%s, False]}, Print[\"SAME=\", r0 === ggRun[%s, 1] && r0 === ggRun[%s, 2]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    TR_TRUE("GeneralisedGoursat`$VerboseLevel === False");
}

int main(void) {
    tr_init();
    define_helpers();
    VT_TIMED(test_default_off);
    VT_TIMED(test_square_root);
    VT_TIMED(test_cube_and_fourth_roots);
    VT_TIMED(test_not_elementary_and_decline);
    VT_TIMED(test_level_two);
    VT_TIMED(test_answers_unchanged);
    printf("goursat_verbose: %d assertions passed\n", tr_assertions);
    return 0;
}
