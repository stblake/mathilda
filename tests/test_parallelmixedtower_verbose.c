#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_parallelmixedtower_verbose.c
 *
 * The trace of the parallel mixed-tower method, ParallelMixed`$VerboseLevel
 * (the shared trace of src/internal/algebraic/MethodVerbose.m, wired in
 * src/internal/mixed/ParallelMixed.m: pmtVerbose and its siblings):
 *   - off (False, the default, and 0) prints nothing;
 *   - True prints the stages of an answered algebraic integrand (the mixed
 *     tower built, the solve on the tower: the analysis, the ansatz with its
 *     unknown count, the linear system with its size and solve time, the
 *     solution, the real form of the logarithmic part, the verification) and of
 *     a transcendental one;
 *   - a certificate prints its reason (a non-constant residue) and the stage
 *     it came after, a decline its reason;
 *   - level 2 adds the intermediate objects (the analysis records, the
 *     solution's substitution, the surface answer);
 *   - the answer is the same with the trace off, at level 1 and at level 2.
 */
#include "trager_test_utils.h"
#include "verbose_trace_utils.h"

#define ALG_OK "Sqrt[x + Sqrt[x]]"

static void define_helpers(void) {
    char* r = tr_eval(
        "pmRun[f_, lvl_] := Block[{ParallelMixed`$VerboseLevel = lvl},"
        " Integrate[f, x, Method -> \"ParallelMixedTower\"]]; True");
    free(r);
}

static void test_default_off(void) {
    TRACE_EMPTY("Integrate[" ALG_OK ", x, Method -> \"ParallelMixedTower\"]");
    /* the package is loaded lazily, by the call above: then the default is False */
    TR_TRUE("ParallelMixed`$VerboseLevel === False");
    TRACE_EMPTY("pmRun[x Log[x], 0]");
    TRACE_EMPTY("pmRun[E^x/x, False]");
    TRACE_EMPTY("Block[{Trager`$VerboseLevel = True}, Integrate[x Log[x], x, Method -> \"ParallelMixedTower\"]]");
    TR_FALSE("ParallelMixed`Private`pmtVerboseQ[1]");
}

static void test_answered(void) {
    TRACE_HAS("pmRun[" ALG_OK ", True]",
              "ParallelMixedTower: surface integrand",
              "mixed tower built (BuildTower, structure theorem)",
              "transcendental generators = {u",
              "algebraic generator = y^2 = u",
              "height (generators + radical) = 2",
              "integrand on the tower",
              "  ParallelMixedTower: tower (pair form)",
              "rung: base run (specials over Q)",
              "analysis (Steps 1-14 of Algorithm 4",
              "ansatz (Step 15, Algorithm 6)",
              "degree bounds = {3}",
              "unknowns = 9 (8 coefficients, 1 unit logs, 0 special logs)",
              "linear system (over one number field",
              "size = 9 equations x 9 unknowns",
              "solve CPU seconds = ",
              "result = solved",
              "solution",
              "log coefficients gamma, beta = {1/8}",
              "presentation: real form of the logarithmic part",
              "solve on the tower returns",
              "verification: PossibleZeroQ[D[F, x] - u f]",
              "unit u = 1",
              "ParallelMixedTower returns",
              "total CPU seconds");
    TRACE_COUNT("pmRun[" ALG_OK ", True]", "total CPU seconds", 1);
    TRACE_HAS("pmRun[x Log[x], True]",
              "algebraic generator = none",
              "ansatz (Step 15",
              "result = solved",
              "ParallelMixedTower returns");
}

static void test_certificate_and_decline(void) {
    TRACE_HAS("pmRun[E^x/x, True]",
              "ParallelMixedTower: NonElementary returned",
              "is not a constant",
              "after stage = rung: base run (specials over Q)",
              "certificate stands",
              "value = {\"not elementary\"");
    /* two radicals the tower does not take: a decline with its reason */
    TRACE_HAS("pmRun[Sqrt[x^3 + 1]/(x^(1/3) + Sqrt[x^2 + 1]), True]",
              "ParallelMixedTower: Decline returned",
              "reason = tower construction failed",
              "ParallelMixedTower returns");
}

static void test_level_two(void) {
    TRACE_HAS("pmRun[" ALG_OK ", 2]",
              "analysis details",
              "the solution's substitution",
              "the surface answer");
    TRACE_LACKS("pmRun[" ALG_OK ", 1]", "the solution's substitution");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        ALG_OK, "x Log[x]", "E^x/x", "Sqrt[Tan[x]]", "Log[x]/(x Sqrt[Log[x] + 1])",
        "E^x Sqrt[E^x + 1]", "1/(x Log[x])", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{r0 = pmRun[%s, False]}, Print[\"SAME=\", r0 === pmRun[%s, 1] && r0 === pmRun[%s, 2]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    TR_TRUE("ParallelMixed`$VerboseLevel === False");
}

int main(void) {
    tr_init();
    define_helpers();
    VT_TIMED(test_default_off);
    VT_TIMED(test_answered);
    VT_TIMED(test_certificate_and_decline);
    VT_TIMED(test_level_two);
    VT_TIMED(test_answers_unchanged);
    printf("parallelmixedtower_verbose: %d assertions passed\n", tr_assertions);
    return 0;
}
