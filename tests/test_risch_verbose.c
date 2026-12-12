#define _POSIX_C_SOURCE 200809L   /* dup, dup2, fileno: the stdout capture */
/* test_risch_verbose.c
 *
 * The trace of the transcendental Risch algorithm, Risch`$VerboseLevel
 * (src/calculus/risch_verbose.c; wired at the stage boundaries of
 * integrate_risch_transcendental.c, risch_field_integrate.c,
 * integrate_risch_rde.c, risch_coupled.c and risch_trig_frontend.c).  The
 * trace is Print-style text on stdout, captured around one evaluation
 * (verbose_trace_utils.h):
 *   - off (False, the default, 0, any other value) prints nothing;
 *   - True prints the stages of elementary runs: the cascade stage that
 *     answers (Int Log[x]/x), the differential tower with each monomial's kind
 *     and derivative and the structure theorem's verdict, the canonical
 *     representation, the field integrator per level, each Risch DE with the
 *     solver that decided it (Int E^x Log[x] + E^x/x), the degree bound and
 *     the SPDE case over a tower, Hermite reduction and the log part
 *     (Int 1/(x Log[x])), the trigonometric front end;
 *   - non-elementary runs print the certificate and its reason (Int x^x by
 *     Method -> "RischTranscendental"; Risch`ElementaryIntegralQ[E^(x^2), x]);
 *   - level 2 adds the cascade stages tried and declined;
 *   - Risch`RischDECertified traces its equation and verdict;
 *   - answers are identical off, at level 1 and at level 2, and the flag is
 *     never left raised (also across a TimeConstrained timeout).
 */
#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int rv_assertions = 0;
static int tr_assertions = 0;

static char* tr_eval(const char* input) {
    Expr* parsed = parse_expression(input);
    if (!parsed) {
        fprintf(stderr, "FAIL (parse): %s\n", input);
        exit(1);
    }
    Expr* v = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(v);
    expr_free(v);
    return s;
}
#include "verbose_trace_utils.h"

static void rv_true(const char* input, const char* file, int line) {
    char* got = tr_eval(input);
    rv_assertions++;
    if (strcmp(got, "True") != 0) {
        fprintf(stderr, "FAIL %s:%d\n  input: %s\n  expected True, got %s\n", file, line, input, got);
        exit(1);
    }
    free(got);
}
#define RV_TRUE(in) rv_true((in), __FILE__, __LINE__)

static void define_helpers(void) {
    free(tr_eval("rvRun[f_, lvl_] := Block[{Risch`$VerboseLevel = lvl}, "
                 "Quiet[Integrate[f, x, Method -> \"RischTranscendental\"]]]; True"));
}

static void test_default_off(void) {
    RV_TRUE("Risch`$VerboseLevel === False");
    TRACE_EMPTY("Integrate[E^x Log[x] + E^x/x, x, Method -> \"RischTranscendental\"]");
    TRACE_EMPTY("Quiet[Integrate[x^x, x, Method -> \"RischTranscendental\"]]");
    TRACE_EMPTY("Risch`ElementaryIntegralQ[E^(x^2), x]");
    TRACE_EMPTY("rvRun[Log[x]/x, 0]");
    TRACE_EMPTY("rvRun[E^(x^2), False]");
    TRACE_EMPTY("Block[{Risch`$VerboseLevel = False}, Integrate[Log[x] E^x + E^x/x, x]]");
    /* only False, 0 and the positive integers mean anything: other values are off */
    TRACE_EMPTY("rvRun[Log[x]/x, \"yes\"]");
    /* the usage is installed with the symbol */
    RV_TRUE("StringContainsQ[ToString[Information[\"Risch`$VerboseLevel\"]], \"traces the transcendental Risch algorithm\"]");
}

static void test_elementary(void) {
    /* a single logarithm: the cascade stage that answers */
    TRACE_HAS("rvRun[Log[x]/x, True]",
           "Risch: Integrate`RischTranscendental",
           "integrand = Log[x]/x",
           "Risch: cascade stage answered",
           "single logarithm: polynomial part (IntegratePrimitivePolynomial, Sec 5.8)",
           "antiderivative = Log[x]^2/2",
           "Integrate`RischTranscendental returns",
           "total CPU seconds");
    /* a mixed exp-log tower: the field integrator, level by level */
    TRACE_HAS("rvRun[E^x Log[x] + E^x/x, True]",
           "cascade stage: recursive tower integration",
           "differential tower (rt_tower_build_min",
           "2 monomials over C(x)",
           "= E^x   (exponential (hyperexponential))",
           "= Log[x]   (logarithm (primitive))",
           "structure theorem (Risch`RationalSpan of the D t_i): algebraically independent",
           "field integrator over K_1: a primitive (logarithmic) top",
           "canonical representation (Sec 3.5): F = f_p + f_s + f_n",
           "field integrator over K_0: a hyperexponential top",
           "Risch DE for the coefficient of t^1",
           "base-field Risch DE over Q(x)",
           "Laurent polynomial part (IntegrateHyperexponentialPolynomial, Sec 5.9)",
           "polynomial part (IntegratePrimitivePolynomial, Sec 5.8)",
           "verification in the tower variables",
           "value = E^x*Log[x]");
    /* repeated and simple poles over a logarithm: Hermite reduction and the
     * Lazard-Rioboo-Trager log part */
    TRACE_HAS("rvRun[1/(x Log[x] (Log[Log[x]]^2 + 1)), True]",
           "Hermite reduction (Sec 5.3)",
           "log part (Lazard-Rioboo-Trager resultant, Sec 5.6",
           "ArcTan[Log[Log[x]]]");
    /* the trigonometric front end */
    TRACE_HAS("rvRun[Sin[x] E^x, True]", "Risch: Integrate`RischTranscendental", "Risch: cascade stage answered");
}

static void test_non_elementary(void) {
    /* x^x: the Risch DE over the tower has no solution: degree bound, SPDE
     * case, the certificate and its reason */
    TRACE_HAS("rvRun[x^x, True]",
           "= E^(x*Log[x])   (exponential (hyperexponential))",
           "Risch DE over the tower (Ch. 6): primitive top",
           "degree bound (RdeBoundDegreePrim, Sec 6.3)",
           "SPDE (Sec 6.4)",
           "deg_tau b >= 1: no cancellation (PolyRischDENoCancel, Sec 6.5)",
           "no cascade stage answered",
           "certificate raised",
           "the Risch DE over the tower has no solution in K (Ch. 6, rde_tower)",
           "field decision over the tower",
           "NOT ELEMENTARY: the Risch DE over the tower has no solution in K",
           "not elementary (certificate)",
           "value = (no answer)");
    /* E^(x^2): the decision predicate */
    TRACE_HAS("Block[{Risch`$VerboseLevel = True}, Risch`ElementaryIntegralQ[E^(x^2), x]]",
           "Risch: Risch`ElementaryIntegralQ",
           "decision, True side: the integrator (elementary answers only)",
           "differential tower of the decision (rt_decide_tower)",
           "= E^x^2   (exponential (hyperexponential))",
           "certificate raised",
           "the Risch DE over C(x) has no rational solution (Ch. 6, rde_base)",
           "not elementary (certificate)",
           "value = False");
    /* the residue criterion: 1/Log[x] has non-constant residues */
    TRACE_HAS("Block[{Risch`$VerboseLevel = True}, Risch`ElementaryIntegralQ[1/Log[x], x]]",
           "certificate raised", "value = False");
    /* E^(x^2) by Method -> "RischTranscendental": the special-function output */
    TRACE_HAS("rvRun[E^(x^2), True]", "special-function output (Cherry", "Erfi[x]");
}

static void test_rde(void) {
    TRACE_HAS("Block[{Risch`$VerboseLevel = True}, Risch`RischDECertified[1, x, x]]",
           "Risch: Risch`RischDECertified: D y + f y = g",
           "kernels: none (the field C(x))",
           "base-field Risch DE over Q(x)",
           "value = -1 + 1*x");
    TRACE_HAS("Block[{Risch`$VerboseLevel = True}, Risch`RischDECertified[-2 x, 1, x]]",
           "Risch DE verdict", "no solution in the field (proved, Ch. 6)");
}

static void test_level_two(void) {
    TRACE_HAS("rvRun[Log[x]/x, 2]", "cascade stage: tried", "rational base case C(x)");
    TRACE_HAS("rvRun[E^x Log[x] + E^x/x, 2]", "cascade stage declined");
    TRACE_LACKS("rvRun[Log[x]/x, 1]", "cascade stage: tried");
}

static void test_answers_unchanged(void) {
    const char* fs[] = {
        "Log[x]/x", "E^x Log[x] + E^x/x", "x^x", "E^(x^2)", "1/(x Log[x] Log[Log[x]])",
        "E^x/(1 + E^x) + Log[x]", "(Log[x] + 1) E^(x Log[x])", "E^x/x", "Sin[x] E^x",
        "1/(x Log[x] (Log[Log[x]]^2 + 1))", "Tan[x]^2", "x E^x + Log[x]", NULL};
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{r0 = rvRun[%s, False]}, Print[\"SAME=\", r0 === rvRun[%s, 1] && r0 === rvRun[%s, 2]]]",
                 fs[i], fs[i], fs[i]);
        TRACE_HAS(buf, "SAME=True");
    }
    TRACE_HAS("With[{r0 = Risch`ElementaryIntegralQ[x^x, x]}, Print[\"SAME=\", r0 === "
           "Block[{Risch`$VerboseLevel = 2}, Risch`ElementaryIntegralQ[x^x, x]]]]", "SAME=True");
    RV_TRUE("Risch`$VerboseLevel === False");
    /* a timeout inside a traced run restores the trace state: the next run at
     * level 0 prints nothing */
    free(vt_capture("Block[{Risch`$VerboseLevel = True}, TimeConstrained[Integrate[x^x E^(x^2) Log[Log[x] + x]^3, x,"
                    " Method -> \"RischTranscendental\"], 0.003, $Aborted]]"));
    TRACE_EMPTY("rvRun[E^x Log[x] + E^x/x, False]");
}

#include <time.h>
#define RV_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-30s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    define_helpers();
    RV_TIMED(test_default_off);
    RV_TIMED(test_elementary);
    RV_TIMED(test_non_elementary);
    RV_TIMED(test_rde);
    RV_TIMED(test_level_two);
    RV_TIMED(test_answers_unchanged);
    printf("risch_verbose: %d trace assertions, %d value assertions passed\n", tr_assertions, rv_assertions);
    return 0;
}
