/* test_grtable.c
 *
 * The Gradshteyn & Ryzhik table stage of Integrate (Method -> "GRTable";
 * engine src/internal/GRTable.m, records in src/internal/GRTables/ generated
 * by tools/gr/build_table.py).  Each record is a G&R formula verified
 * numerically by the G&R oracle; the stage unifies the integrand with the
 * record's pattern, solves the record's parameters, checks the book's
 * conditions under the caller's Assumptions, and self-checks the answer
 * numerically before returning it.
 *
 * Covered: an indefinite record (symbolic and an instance), a definite
 * half-line record at a numeric instance (value checked against NIntegrate),
 * a symbolic record whose condition is not implied by the assumptions
 * (ConditionalExpression), the declines (an assumption contradicting the
 * book's condition, an integrand no record matches, an interval no record
 * covers), and the lazy load (GRTable`Count[] is 0 until the first query).
 */

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>

static void test_grtable_lazy_load(void) {
    /* The table is not read at startup: the first GRTable query loads it. */
    assert_eval_eq("Integrate[Sin[x]^2 + q, x, Method -> \"GRTable\"] // Head", "Integrate", 0);
    assert_eval_eq("GRTable`Count[] > 100", "True", 0);
}

static void test_grtable_indefinite(void) {
    /* G&R 2.325.7 */
    assert_eval_eq("Integrate[E^(a x^n)/x, x, Method -> \"GRTable\"]",
                   "ExpIntegralEi[a x^n]/n", 0);
    assert_eval_eq("Integrate[E^(3 x^2)/x, x, Method -> \"GRTable\"]",
                   "1/2 ExpIntegralEi[3 x^2]", 0);
    /* Integrate[1/x, x] is Log[x]: the book's Log[Abs[u]] antiderivatives
     * were rewritten Log[u] (tools/gr/logconv.py), after which the cascade
     * closes G&R 2.736.2 itself and the record left the table */
    assert_eval_eq("Head[Integrate[x Log[x^2 - a^2], x, Method -> \"GRTable\"]]", "Integrate", 0);
}

static void test_grtable_definite(void) {
    /* G&R 3.197.1 at nu = 7/2, mu = rho = 3, beta = 2, gamma = 5 */
    assert_eval_eq("Integrate[x^(5/2)/((2 + x)^3 (5 + x)^3), {x, 0, Infinity}, Method -> \"GRTable\"]",
                   "(3 Sqrt[5] Pi)/(8 (725 + 229 Sqrt[10]))", 0);
    assert_eval_eq("Abs[N[(3 Sqrt[5] Pi)/(8 (725 + 229 Sqrt[10]))] - "
                   "NIntegrate[x^(5/2)/((2 + x)^3 (5 + x)^3), {x, 0, Infinity}]] < 10^-10", "True", 0);
    /* the book's condition (mu > 1/2 here) is not implied by mu > 0: the
     * answer carries it */
    assert_eval_eq("Head[Integrate[x^(-1/2 + mu)/((a + x)^mu (b + x)^mu), {x, 0, Infinity}, "
                   "Method -> \"GRTable\", Assumptions -> mu > 0 && a > 0 && b > 0]]",
                   "ConditionalExpression", 0);
}

static void test_grtable_declines(void) {
    /* contradicts the book's condition: divergent, no answer */
    assert_eval_eq("Head[Integrate[x^(-1/2 + mu)/((a + x)^mu (b + x)^mu), {x, 0, Infinity}, "
                   "Method -> \"GRTable\", Assumptions -> mu < -1 && a > 0 && b > 0]]", "Integrate", 0);
    /* no record matches */
    assert_eval_eq("Head[Integrate[Sin[x]^2, x, Method -> \"GRTable\"]]", "Integrate", 0);
    /* no record on [1, Infinity) */
    assert_eval_eq("Head[Integrate[x^(5/2)/((2 + x)^3 (5 + x)^3), {x, 1, Infinity}, Method -> \"GRTable\"]]",
                   "Integrate", 0);
}

/* An antiderivative is served only when it differentiates back to the
 * integrand on every real component of the integrand's real domain: both
 * signs of x and several periods (IntegralTableCheck`RealLineQ).  G&R 2.621.1
 * (Int dx/Sqrt[Sin[2 x]]) was right on (0, Pi/2) and wrong on (Pi, 3 Pi/2) --
 * residual -2.47 at x = 7/2 -- and passed a check that sampled 0.31, 0.77,
 * 1.43 only.  It and the 101 other indefinite records whose elliptic
 * amplitude the book folds (2.464, 2.571-2.621, 5.132-5.133, ...) now carry
 * the continuous amplitude (tools/gr/value_fixes.tsv). */
static void test_grtable_real_line_components(void) {
    static const char* cases[][3] = {
        /* integrand, a point on a component the book's form got wrong */
        { "1/Sqrt[Sin[2 x]]", "3.5", "-2.8" },          /* 2.621.1 */
        { "1/Sqrt[3 + 2 Sin[x]]", "2.29", "4.1" },      /* 2.571.1a */
        { "1/Sqrt[1 - 4 Sin[x]^2]", "3.4", "-3.0" },    /* 2.595.1 */
        { "1/Sqrt[Cosh[x]^2 - 1/4]", "-1.43", "-0.5" }, /* 2.464.2a */
        { "x^2 ArcSec[x/2]", "-3.0", "5.0" },           /* 2.841.2a */
    };
    char buf[512];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        snprintf(buf, sizeof(buf),
                 "With[{F = Integrate[%s, x, Method -> \"GRTable\"]}, Head[F] =!= Integrate && "
                 "Max[Abs[(D[F, x] - %s) /. x -> {%s, %s}]] < 10^-9]",
                 cases[i][0], cases[i][0], cases[i][1], cases[i][2]);
        assert_eval_eq(buf, "True", 0);
    }
    /* the automatic cascade reaches the table for 2.621.1 */
    assert_eval_eq("With[{F = Integrate[1/Sqrt[Sin[2 x]], x]}, "
                   "Abs[(D[F, x] - 1/Sqrt[Sin[2 x]]) /. x -> {3.5, 4.0}] // Max] < 10^-9", "True", 0);
    /* the check rejects the book's 2.621.1 and accepts the correction */
    assert_eval_eq("IntegralTableCheck`RealLineQ[Sqrt[2] EllipticF[ArcSin[Sqrt[2 Sin[x]/(1 + Sin[x] + Cos[x])]], 1/2], "
                   "1/Sqrt[Sin[2 x]], x]", "False", 0);
    assert_eval_eq("IntegralTableCheck`RealLineQ[EllipticF[2 ArcTan[Sqrt[Tan[x]]], 1/2]/Sqrt[2], "
                   "1/Sqrt[Sin[2 x]], x]", "True", 0);
    /* a definite record with a parameter end, odd in that end (3.166.10) */
    assert_eval_eq("Integrate[1/Sqrt[1 + x^4], {x, 0, u}, Method -> \"GRTable\"]",
                   "1/2 EllipticF[2 ArcTan[u], 1/2]", 0);
}

/* A value the book prints as a decimal is served exactly (tools/gr/value_fixes.tsv):
 * never a machine number, and a bound iterator prints as the plain symbol. */
static void test_grtable_exact_values(void) {
    assert_eval_eq("Integrate[x^(-x), {x, 0, 1}, Method -> \"GRTable\"]",
                   "Sum[n^(-n), {n, 1, Infinity}]", 0);
    assert_eval_eq("Integrate[Log[Log[1/x]]/(1 + x), {x, 0, 1}, Method -> \"GRTable\"]",
                   "-1/2 Log[2]^2", 0);
    assert_eval_eq("Expand[Integrate[x/(2 Cosh[x] - 1), {x, 0, Infinity}, Method -> \"GRTable\"] - "
                   "(PolyGamma[1, 1/6] + PolyGamma[1, 1/3] - PolyGamma[1, 2/3] - PolyGamma[1, 5/6])/36]",
                   "0", 0);
    assert_eval_eq("FreeQ[{Integrate[x^(-x), {x, 0, 1}, Method -> \"GRTable\"], "
                   "Integrate[x/(2 Cosh[x] - 1), {x, 0, Infinity}, Method -> \"GRTable\"]}, _Real]", "True", 0);
}

/* A divergent integral never gets a table value.  G&R 3.462.12b,
 * Int_0^oo (a x - b)^m E^(-p x) dx, was transcribed with Abs[Arg[b/a]] < Pi
 * where the path must avoid the zero x = b/a of a x - b (Abs[Arg[-b/a]] < Pi):
 * Integrate[E^-x/(x + a), {x, 0, Infinity}, Assumptions -> a < 0] has a
 * non-integrable pole at x = -a > 0 and returned E^a Gamma[0, a].  The record
 * carries the corrected condition (tools/gr/cond_fixes.tsv, found by
 * tools/gr/grvalidate.m), and the run-time check now instantiates a symbolic
 * answer at a point of the assumptions: a complex value for a real integrand
 * on a real interval is a decline. */
static void test_grtable_divergent_parametric(void) {
    assert_eval_eq("Head[Integrate[E^(-x)/(x + a), {x, 0, Infinity}, Assumptions -> a < 0, "
                   "Method -> \"GRTable\"]]", "Integrate", 0);
    assert_eval_eq("Head[Integrate[E^(-x)/(x + a), {x, 0, Infinity}, Assumptions -> a < 0]]",
                   "Integrate", 0);
    assert_eval_eq("Head[Integrate[E^(-x) (x - 2)^(-7/3), {x, 0, Infinity}, Method -> \"GRTable\"]]",
                   "Integrate", 0);
    /* the convergent side is still served, and right */
    assert_eval_eq("With[{r = Integrate[E^(-x)/(x + a), {x, 0, Infinity}, Assumptions -> a > 0, "
                   "Method -> \"GRTable\"]}, Abs[N[r /. a -> 3/7] - NIntegrate[E^(-x)/(x + 3/7), "
                   "{x, 0, Infinity}]] < 10^-9]", "True", 0);
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    TEST(test_grtable_lazy_load);
    TEST(test_grtable_indefinite);
    TEST(test_grtable_definite);
    TEST(test_grtable_declines);
    TEST(test_grtable_exact_values);
    TEST(test_grtable_real_line_components);
    TEST(test_grtable_divergent_parametric);
    printf("All GRTable tests passed.\n");
    return 0;
}
