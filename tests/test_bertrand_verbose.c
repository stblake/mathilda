#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_bertrand_verbose.c
 *
 * The trace of Bertrand's algorithm, Bertrand`$VerboseLevel (the shared trace
 * of src/internal/algebraic/MethodVerbose.m, wired in src/internal/bertrand/:
 * btVerbose and its siblings in Common.m):
 *   - off (False, the default, and 0) prints nothing;
 *   - Trager`$VerboseLevel no longer traces Bertrand (btDescent turns it off
 *     for the run), while Bertrand's own trace shows Trager's shared machinery
 *     (the verification of a candidate) under it;
 *   - True prints the stages of an answered integrand (the model, Hermite, the
 *     residues and the basis divisors in Mumford representation, torsion by
 *     Cantor arithmetic, the generator, the residual check, the candidates and
 *     their verification, the presentation) and of an even-degree one (the
 *     Weierstrass point moved to infinity);
 *   - a NonElementary certificate and a decline print their reason and the
 *     stage they came after;
 *   - level 2 adds the intermediate objects (the reduced divisors);
 *   - the answer is the same with the trace off, at level 1 and at level 2.
 */
#include "trager_test_utils.h"
#include "verbose_trace_utils.h"

#define LOG_OK "D[Log[(x^2 + 3 + Sqrt[x^3 + 5])/(x^2 + 3 - Sqrt[x^3 + 5])], x]"
#define NONEL "1/((x - 2) Sqrt[x^3 + 1])"

static void define_helpers(void) {
    char* r = tr_eval(
        "btRun[f_, lvl_] := Block[{Bertrand`$VerboseLevel = lvl},"
        " Integrate[f, x, Method -> \"Bertrand\"]]; True");
    free(r);
}

static void test_default_off(void) {
    TRACE_EMPTY("Integrate[" LOG_OK ", x, Method -> \"Bertrand\"]");
    /* the package is loaded lazily, by the call above: then the default is False */
    TR_TRUE("Bertrand`$VerboseLevel === False");
    TRACE_EMPTY("btRun[" NONEL ", 0]");
    TRACE_EMPTY("btRun[x/Sqrt[x^2 + 1], False]");
    /* Trager's flag does not trace Bertrand any more */
    TRACE_EMPTY("Block[{Trager`$VerboseLevel = True}, Integrate[" NONEL ", x, Method -> \"Bertrand\"]]");
    TRACE_EMPTY("Block[{Trager`$VerboseLevel = 2}, Integrate[" LOG_OK ", x, Method -> \"Bertrand\"]]");
    TR_FALSE("Bertrand`Private`btVerboseQ[1]");
    TR_TRUE("Block[{Bertrand`$VerboseLevel = 2}, Bertrand`Private`btVerboseQ[2]]");
}

static void test_answered(void) {
    TRACE_HAS("btRun[" LOG_OK ", True]",
              "Bertrand: hyperelliptic model (Model.m)",
              "f = 5 + x^3",
              "genus = 1",
              "Hermite reduction (Hermite.m)",
              "Q = 4 + 6*x^2 - x^3 + x^4",
              "log part: Q-basis construction",
              "residues (Residues.m)",
              "residues = {1, -1}",
              "basis divisors E_i in Mumford representation",
              "E = {{4 + 6*x^2 - x^3 + x^4, -3 - x^2}}",
              "torsion by Cantor arithmetic (Torsion.m)",
              "primes = {7, 11, 17, 19, 23}",
              "torsion order of E_1",
              "generator of n E",
              "u = 3 + x^2",
              "residual check",
              "T vanishes = True",
              "two presentations of the log part",
              "verification of the candidates",
              "presentation: continuity repair (btContinuous",
              "BertrandIntegrate returns",
              "total CPU seconds");
    /* Trager's shared machinery traced under Bertrand without Trager's flag,
       once (the nesting rule) */
    TRACE_COUNT("btRun[" LOG_OK ", True]", "  Trager: verification of spotCheck", 1);
    TRACE_COUNT("btRun[" LOG_OK ", True]", "BertrandIntegrate returns", 1);
    /* the scope helpers by name */
    TRACE_HAS("Block[{Bertrand`$VerboseLevel = True}, Bertrand`Private`btVerbose[1, \"probe\", \"k\" -> 1]]",
              "Bertrand: probe", "k = 1");
    TRACE_EMPTY("Bertrand`Private`btVerbose[1, \"probe\", Print[\"evaluated\"]]");
    TRACE_HAS("Block[{Bertrand`$VerboseLevel = True}, Bertrand`Private`btDescent[1 + 1]]",
              "Bertrand: BertrandIntegrate returns", "value = 2");
    TRACE_HAS("Block[{Bertrand`$VerboseLevel = True}, Bertrand`Private`btVerboseContinuous[ArcTan[x], ArcTan[x]]]",
              "presentation: continuity repair", "unchanged");
}

static void test_even_degree(void) {
    TRACE_HAS("btRun[x/Sqrt[x^4 - 1], True]",
              "even degree: a rational Weierstrass point moved to infinity",
              "odd model W^2 = F(t)",
              "BertrandIntegrate returns");
}

static void test_certificate_and_decline(void) {
    TRACE_HAS("btRun[" NONEL ", True]",
              "order at p1 (p = 5) = 6",
              "T vanishes = False",
              "Bertrand: NonElementary thrown",
              "reason = a nonzero holomorphic differential remains after the logarithmic part",
              "after stage = residual check",
              "value = {\"not elementary\"");
    TRACE_HAS("btRun[x/Sqrt[x^2 + 1], True]",
              "Bertrand: Decline thrown",
              "reason = genus 0: the squarefree part of the radicand has degree < 3",
              "value = {\"failed\"");
}

static void test_level_two(void) {
    TRACE_HAS("btRun[" LOG_OK ", 2]",
              "the divisors reduced modulo the good primes",
              "residue divisors of the conjugate pairs (Mumford)",
              "PossibleZeroQ[D[F, x] - f] = True");
    TRACE_LACKS("btRun[" LOG_OK ", 1]", "the divisors reduced modulo the good primes");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        LOG_OK, NONEL, "x/Sqrt[x^4 - 1]", "x/Sqrt[x^2 + 1]", "(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])",
        "D[x Sqrt[x^5 + 2] + Log[(1 + x Sqrt[x^5 + 2])/(1 - x Sqrt[x^5 + 2])], x]", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{r0 = btRun[%s, False]}, Print[\"SAME=\", r0 === btRun[%s, 1] && r0 === btRun[%s, 2]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    TR_TRUE("Bertrand`$VerboseLevel === False");
    TR_TRUE("Trager`$VerboseLevel === False");
}

int main(void) {
    tr_init();
    define_helpers();
    VT_TIMED(test_default_off);
    VT_TIMED(test_answered);
    VT_TIMED(test_even_degree);
    VT_TIMED(test_certificate_and_decline);
    VT_TIMED(test_level_two);
    VT_TIMED(test_answers_unchanged);
    printf("bertrand_verbose: %d assertions passed\n", tr_assertions);
    return 0;
}
