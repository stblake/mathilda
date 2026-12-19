#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_bronstein_verbose.c
 *
 * The trace of Bronstein's algorithm, Bronstein`$VerboseLevel
 * (src/internal/bronstein/Common.m, brVerbose and its siblings, built on
 * Trager's trace machinery; wired at the stage boundaries of Pipeline.m and
 * the stage files).  The trace is Print output on stdout, captured around one
 * evaluation (verbose_trace_utils.h):
 *   - off (False, the default, 0, any other value) prints nothing;
 *   - True prints the stage headers of an elementary run ([B] p.134: tower,
 *     canonical form, component curve and integral basis, Hermite reduction,
 *     special places, residues, log part, algebraic part, verification,
 *     presentation, answer) and of an exponential one ([B] p.158) whose Risch
 *     DE and coordinate 0 print the Risch sub-stages beneath, without
 *     Risch`$VerboseLevel being set;
 *   - certificates print their reason and the stage that threw them
 *     (algebraic part, resultant criterion, and a torsion certificate whose
 *     Trager sub-stages print beneath without Trager`$VerboseLevel set);
 *   - each line once: setting Trager`$VerboseLevel as well adds no line;
 *   - level 2 adds the declined routes and intermediate objects;
 *   - answers are identical off, at level 1 and at level 2, and no flag is
 *     left behind.
 */
#include "bronstein_test_utils.h"
static int tr_assertions = 0;
static char* tr_eval(const char* input) { return br_eval(input); }
#include "verbose_trace_utils.h"

/* The number of occurrences of `needle` in the trace of `input`. */
static int bv_count(const char* input, const char* needle) {
    char* out = vt_capture(input);
    int n = 0;
    for (const char* p = strstr(out, needle); p; p = strstr(p + 1, needle)) n++;
    free(out);
    return n;
}

#define P134 "(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]])"
#define P158 "(3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3))"
#define P139 "Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x])"
#define NAGELL "5/(x (Log[x] - 3) Sqrt[Log[x]^3 - 2])"

static void define_helpers(void) {
    br_run("bvRun[f_, lvl_] := Block[{Bronstein`$VerboseLevel = lvl}, Quiet[Integrate`Bronstein[f, x]]]; True");
}

static void test_default_off(void) {
    BR_TRUE("Bronstein`$VerboseLevel === False");
    TRACE_EMPTY("Integrate[" P134 ", x, Method -> \"Bronstein\"]");
    TRACE_EMPTY("Quiet[Integrate`Bronstein[Sqrt[Log[x]], x]]");
    TRACE_EMPTY("bvRun[" P158 ", 0]");
    TRACE_EMPTY("bvRun[" P139 ", False]");
    TRACE_EMPTY("bvRun[" NAGELL ", False]");
    /* only False, 0 and the positive integers mean anything: other values are off */
    TRACE_EMPTY("bvRun[Sqrt[Log[x]], \"yes\"]");
}

static void test_elementary(void) {
    TRACE_HAS("bvRun[" P134 ", True]",
           "Bronstein: BronsteinIntegrate",
           "integrand = (1 + x)/(Sqrt[x + Log[x]]*(x^2 + x*Log[x]))",
           "Bronstein: tower (Tower.m",
           "brT1 = Log[x]   (Log)",
           "derivation = {x -> 1, brT1 -> x^(-1)}",
           "shape = A",
           "canonical form over k(theta)",
           "component 1 (yh^1): curve Y^m = G over k(theta)",
           "curve record and integral basis",
           "basis {d, s, delta} = ",
           "Hermite reduction at the normal places",
           "b = -2/(brT1 + x)",
           "reduction at the special places",
           "log part (LogPart.m",
           "algebraic part (AlgebraicPart.m",
           "verification of component 1",
           "antiderivative (shape A)",
           "presentation (Trager's presentable",
           "BronsteinIntegrate returns",
           "value = -2/Sqrt[x + Log[x]]",
           "total CPU seconds");
    /* an exponential theta: the special places, coordinate 0 by the Risch
     * algorithm and the special-place Risch DE, traced beneath Bronstein */
    TRACE_HAS("bvRun[" P158 ", True]",
           "brT1 = E^x   (Exp)",
           "coordinate 0: Int a_0 by the transcendental Risch algorithm",
           "  Risch: Integrate`RischTranscendental",
           "Risch: Risch`RischDECertified: D y + f y = g",
           "base-field Risch DE over Q(x)",
           "reduction at the special places (Special.m, [B] Sec 2.4)",
           "b = 3*x",
           "value = 3*x*(E^x + x)^(2/3) + 3*Log[x]");
    /* a transcendental integrand: handed to the Risch algorithm */
    TRACE_HAS("bvRun[x E^x + Log[x], True]",
           "shape = Transcendental",
           "integration by shape Transcendental",
           "Risch: cascade stage answered",
           "verification of the antiderivative");
}

static void test_certificates(void) {
    TRACE_HAS("bvRun[Sqrt[Log[x]], True]",
           "Bronstein: NonElementary thrown",
           "reason = no algebraic part: the Risch DE D b + s b = c has no solution",
           "after stage = algebraic part (AlgebraicPart.m",
           "result = {\"NoSolution\"}",
           "value = {\"not elementary\"");
    TRACE_HAS("bvRun[" P139 ", True]",
           "residue polynomial R(z) at the normal places",
           "criterion = NonConstant",
           "Bronstein: NonElementary thrown",
           "reason = resultant criterion ([B] Prop 2.9)",
           "after stage = residue polynomial R(z)");
    /* torsion through Trager's machinery: its stages print beneath, by name */
    TRACE_HAS("bvRun[" NAGELL ", True]",
           "residue field and Q-basis of the residues",
           "Trager: torsion by reduction",
           /* 7 has no root of t^3 - 2: good since the place at infinity is
              the frame (Jacobian.m, "Frame at infinity") */
           "good primes p, q = {7, 11}",
           "Trager: NonElementary thrown",
           "residue divisor of infinite order");
    BR_TRUE("Trager`$VerboseLevel === False && Risch`$VerboseLevel === False");
}

static void test_no_double_print(void) {
    /* Trager's flag as well changes nothing: every line prints once */
    const char* both = "Block[{Trager`$VerboseLevel = True}, bvRun[" NAGELL ", True]]";
    const char* one = "bvRun[" NAGELL ", True]";
    const char* keys[] = {"Trager: torsion by reduction", "Bronstein: tower (Tower.m",
                          "NonElementary thrown", "Risch: ", ": ", NULL};
    for (int i = 0; keys[i]; i++) {
        int a = bv_count(one, keys[i]), b = bv_count(both, keys[i]);
        tr_assertions++;
        if (a != b || (i < 2 && a < 1)) {
            fprintf(stderr, "FAIL %s:%d\n  %s: %d lines with Bronstein only, %d with both flags\n",
                    __FILE__, __LINE__, keys[i], a, b);
            exit(1);
        }
    }
    tr_assertions++;
    if (bv_count("bvRun[" P134 ", True]", "Bronstein: tower (Tower.m") != 1) {
        fprintf(stderr, "FAIL %s:%d: the tower of [B] p.134 is not printed exactly once\n", __FILE__, __LINE__);
        exit(1);
    }
}

static void test_level_two(void) {
    TRACE_HAS("bvRun[" P134 ", 2]",
           "does not apply (None)",                 /* a declined front-end route */
           "split by exact radical sets",
           "kernel substitution u = theta");
    TRACE_LACKS("bvRun[" P134 ", 1]", "does not apply (None)");
    TRACE_HAS("bvRun[" NAGELL ", 2]", "goodPrime ", "order modulo ");
}

static void test_helpers_direct(void) {
    /* each helper called directly (the coverage gate, make check-bronstein-coverage) */
    BR_TRUE("Block[{Bronstein`$VerboseLevel = False}, brVerboseLevel[] === 0 && !brVerboseQ[1]]");
    BR_TRUE("Block[{Bronstein`$VerboseLevel = 2}, brVerboseLevel[] === 2 && brVerboseQ[2]]");
    TRACE_EMPTY("brVerbose[1, \"stage\", \"v\" -> Print[\"evaluated\"]]");   /* held while off */
    TRACE_HAS("Block[{Bronstein`$VerboseLevel = 1}, brVerbose[1, \"stage one\", \"v\" -> 3]]", "Bronstein: stage one", "v = 3");
    TRACE_HAS("brVerbosePrint[\"stage two\", {\"w\" -> 4}]", "Bronstein: stage two", "w = 4");
    BR_TRUE("brVerboseNest[\"n\", 1 + 1] === 2 && brVerboseValue[1, \"s\", 2 + 1] === 3");
    TRACE_HAS("Block[{Bronstein`$VerboseLevel = 1}, brVerboseNest[\"block\", brVerboseValue[1, \"inner\", 5]]]",
           "Bronstein: inner", "value = 5", "Bronstein: block returns", "total CPU seconds");
    BR_TRUE("brVerboseRoute[\"r\", None] === None && brVerboseTrager[\"t\", 7] === 7");
    TRACE_HAS("Block[{Bronstein`$VerboseLevel = 2}, brVerboseRoute[\"route r\", None]]", "route r", "does not apply (None)");
    TRACE_HAS("Block[{Bronstein`$VerboseLevel = 1}, brVerboseCheck[2 x, x^2, x, \"a square\"]]",
           "verification of a square", "PossibleZeroQ[D[F, x] - f] = True");
    TRACE_HAS("Block[{Bronstein`$VerboseLevel = 1}, brVerboseTower[brTower[Sqrt[Log[x]], x]]; True]",
           "tower (Tower.m", "= Log[x]   (Log)", "shape = A");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        P134, P158, P139, NAGELL, "Sqrt[Log[x]]", "1/(x Sqrt[Log[x]^2 + 1])",
        "Log[x]/(x Sqrt[1 + Log[x]])", "E^x/Sqrt[E^(2 x) + 1]", "x E^x + Log[x]",
        "Sqrt[E^x + 1]", "Sin[x] Sqrt[Log[x]]", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{r0 = bvRun[%s, False]}, Print[\"SAME=\", r0 === bvRun[%s, 1] && r0 === bvRun[%s, 2]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    /* the trace never leaves a setting behind */
    BR_TRUE("Bronstein`$VerboseLevel === False && Trager`$VerboseLevel === False && Risch`$VerboseLevel === False");
}

#include <time.h>
#define BV_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-30s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    br_init();
    define_helpers();
    BV_TIMED(test_default_off);
    BV_TIMED(test_helpers_direct);
    BV_TIMED(test_elementary);
    BV_TIMED(test_certificates);
    BV_TIMED(test_no_double_print);
    BV_TIMED(test_level_two);
    BV_TIMED(test_answers_unchanged);
    printf("bronstein_verbose: %d trace assertions, %d value assertions passed\n", tr_assertions, br_assertions);
    return 0;
}
