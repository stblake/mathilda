#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_trager_verbose.c
 *
 * The trace of Trager's algorithm, Trager`$VerboseLevel (src/internal/trager/
 * Common.m, tragerVerbose and its siblings; wired at the stage boundaries of
 * Pipeline.m and the stage files).  The trace is Print output on stdout, so
 * each check captures fd 1 in a temporary file around one evaluation:
 *   - off (False, the default, and 0) prints nothing;
 *   - True prints the stage headers of the run: the worked example of the
 *     documentation (Unnest, Euler substitution, Kummer split, canonical form,
 *     shift, Hermite reduction, residue polynomial, log part, verification,
 *     back-substitution, presentation), a genus-1 torsion case (orders modulo
 *     two primes, N = 8), the general-curve engine;
 *   - a NonElementary verdict prints its certificate and the stage after which
 *     it was thrown;
 *   - level 2 adds the intermediate objects (divisor ideals, verifications);
 *   - the answer is the same with the trace off, at level 1 and at level 2.
 */
#include "trager_test_utils.h"
#include <unistd.h>

/* Evaluate `input` with stdout captured; returns the captured text (caller
 * frees).  The printed value of the evaluation itself is discarded. */
static char* capture_stdout(const char* input) {
    fflush(stdout);
    int saved = dup(1);
    FILE* tf = tmpfile();
    if (saved < 0 || !tf) {
        fprintf(stderr, "FAIL: cannot capture stdout\n");
        exit(1);
    }
    dup2(fileno(tf), 1);
    char* r = tr_eval(input);
    free(r);
    fflush(stdout);
    dup2(saved, 1);
    close(saved);
    long sz = ftell(tf);
    if (sz < 0) sz = 0;
    rewind(tf);
    char* buf = (char*)malloc((size_t)sz + 1);
    size_t n = fread(buf, 1, (size_t)sz, tf);
    buf[n] = '\0';
    fclose(tf);
    return buf;
}

/* Assert that the trace of `input` contains every string of `needles`
 * (NULL-terminated) -- or, with none, that it is empty. */
static void trace_has(const char* input, const char* const* needles, const char* file, int line) {
    char* out = capture_stdout(input);
    tr_assertions++;
    if (!needles[0] && out[0] != '\0') {
        fprintf(stderr, "FAIL %s:%d\n  input: %s\n  expected no output, got:\n%s\n", file, line, input, out);
        exit(1);
    }
    for (int i = 0; needles[i]; i++) {
        if (!strstr(out, needles[i])) {
            fprintf(stderr, "FAIL %s:%d\n  input: %s\n  missing in the trace: %s\n  trace:\n%s\n",
                    file, line, input, needles[i], out);
            exit(1);
        }
    }
    free(out);
}
#define TRACE_HAS(in, ...) do { static const char* const nd_[] = {__VA_ARGS__, NULL}; \
    trace_has((in), nd_, __FILE__, __LINE__); } while (0)
#define TRACE_EMPTY(in) do { static const char* const nd_[] = {NULL}; \
    trace_has((in), nd_, __FILE__, __LINE__); } while (0)

#define EXAMPLE "Sqrt[4 - (x - 1) (Sqrt[x^2 + 4] - x)]/Sqrt[x^2 + 3]"
#define TORSION "x/Sqrt[x^4 + 10 x^2 - 96 x - 71]"

static void define_helpers(void) {
    char* r = tr_eval(
        "tvRun[f_, lvl_] := Block[{Trager`$VerboseLevel = lvl}, Integrate[f, x, Method -> \"Trager\"]]; True");
    free(r);
}

static void test_default_off(void) {
    TR_TRUE("Trager`$VerboseLevel === False");
    TRACE_EMPTY("Integrate[" EXAMPLE ", x, Method -> \"Trager\"]");
    TRACE_EMPTY("tvRun[" TORSION ", 0]");
    TRACE_EMPTY("tvRun[1/Sqrt[x^3 + 1], False]");
    TRACE_EMPTY("tvRun[1/((x - a) Sqrt[x^2 + 1]), False]");
    /* only False, 0 and the positive integers mean anything: other values are off */
    TRACE_EMPTY("tvRun[x/Sqrt[x^2 + 1], \"yes\"]");
}

static void test_worked_example(void) {
    TRACE_HAS("tvRun[" EXAMPLE ", True]",
              "Trager: TragerIntegrate",
              "route: Unnest",
              "x + Sqrt[4 + x^2]",                      /* the Euler substitution */
              "route: KummerSplit",
              "Kummer classes = 1",
              "canonical form",
              "genus = 0",
              "curveBasis {d, s, delta}",
              "regularAtInfinityQ False -> shiftCurve",
              "a = 1", "k = 1",
              "hermiteReduce",
              "componentResiduePolynomial",
              "log part: choice of construction",
              "genus 0: every degree-0 divisor is principal",
              "construction = Orbit",
              "verification: r - Sum",
              "back to x (unshift",
              "Kummer back",
              "back-substitution (Unnest back)",
              "presentation: realForm (presentReal)",
              "presentation: presentLogs",
              "verification of the presented answer",
              "descent returns",
              "total CPU seconds");
    /* the residue polynomial of the component, in full */
    TRACE_HAS("tvRun[" EXAMPLE ", 1]", "R(Z) = 1 - (5*Z", "^2)/2 + Z");
}

static void test_genus_one_torsion(void) {
    TRACE_HAS("tvRun[" TORSION ", True]",
              "genus = 1",
              "construction = QBasis",
              "torsion by reduction",
              "good primes p, q",
              "torsion order (two-prime certificate)",
              "N = 8",
              "basis divisor delta_1",
              "generator of N delta (generatorTerms)",
              "verification: r - Sum c du/u = 0");
}

static void test_non_elementary(void) {
    /* no residues: a nonzero holomorphic differential, thrown after the residue stage */
    TRACE_HAS("tvRun[1/Sqrt[x^3 + 1], True]",
              "NonElementary thrown",
              "reason = the Hermite remainder is a nonzero holomorphic differential (no residues)",
              "after stage = componentResiduePolynomial",
              "not elementary");
    /* a torsion divisor whose log part leaves a holomorphic residual */
    TRACE_HAS("tvRun[1/((x - 2) Sqrt[x^3 + 1]), True]",
              "N = 3",
              "NonElementary thrown",
              "the remainder minus the logarithmic part is a nonzero holomorphic differential",
              "after stage = basis divisor delta_1");
}

static void test_level_two(void) {
    TRACE_HAS("tvRun[" EXAMPLE ", 2]",
              "divisor ideal of N delta (specIdealX)",
              "Hermite form = ",
              "divisor spec = ",
              "factors of G = ",
              "presentLogs: presentLogsRaw",
              "verification: PossibleZeroQ[D[F, x] - f]");
    TRACE_HAS("tvRun[" TORSION ", 2]", "goodPrime ", "order modulo ", "Weil bound");
}

static void test_general_curve_and_kauers(void) {
    TRACE_HAS("Block[{Trager`$GeneralCurves = True, Trager`$VerboseLevel = True},"
              " tragerIntegrateGeneralSurface[" EXAMPLE ", x, \"Trager\"]]",
              "general curve (curveFromRadicals",
              "primitive element theta",
              "curve F(x, y) = 0",
              "general record",
              "hermiteReduce (general record)",
              "residues (general record)",
              "residue norm",
              "log part (general)",
              "verification of the general-curve answer");
    /* the general one-point models now answer this curve on the TragerKauers
       route (GroebnerQBasis); Kauers' heuristic is traced with them off */
    TRACE_HAS("(Trager`Private`tragerOption[\"GroebnerKauersOnePoint\"] = False;"
              " tvK = Block[{Trager`$VerboseLevel = True}, Integrate[" TORSION ", x, Method -> \"TragerKauers\"]];"
              " Trager`Private`tragerOption[\"GroebnerKauersOnePoint\"] = True; tvK)",
              "method = Kauers",
              "Kauers' ideal J_q",
              "least principal power k");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        EXAMPLE, TORSION, "1/((x - 2) Sqrt[x^3 + 1])", "1/(x^4 + 1)^(1/4)",
        "1/((x - a) Sqrt[x^2 + 1])", "1/((x - Sqrt[2]) Sqrt[x^3 + 1])",
        "(x^2 + 2)/((x^2 + 1)*(x^3 + x)^(1/3))", "Sqrt[x] + Sqrt[x + 1]", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        /* the traces go to the capture; only the verdict line is read */
        snprintf(buf, sizeof buf,
                 "With[{r0 = tvRun[%s, False]}, Print[\"SAME=\", r0 === tvRun[%s, 1] && r0 === tvRun[%s, 2] &&"
                 " FreeQ[r0, _Symbol?(StringStartsQ[Context[#], \"Trager`\"] &)]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    /* the trace never leaves a setting behind */
    TR_TRUE("Trager`$VerboseLevel === False");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-30s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TC_TIMED(test_default_off);
    TC_TIMED(test_worked_example);
    TC_TIMED(test_genus_one_torsion);
    TC_TIMED(test_non_elementary);
    TC_TIMED(test_level_two);
    TC_TIMED(test_general_curve_and_kauers);
    TC_TIMED(test_answers_unchanged);
    printf("trager_verbose: %d assertions passed\n", tr_assertions);
    return 0;
}
