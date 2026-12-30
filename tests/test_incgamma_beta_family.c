/* Tests for the regularized incomplete gamma / beta family and its inverses
 * (issue #222): GammaRegularized[a, z] and [a, z0, z1],
 * InverseGammaRegularized[a, s] and [a, z0, s], BetaRegularized (three and four
 * arguments), InverseBetaRegularized[s, a, b] and [z0, s, a, b], and the
 * distribution quantiles built on them (Beta, Gamma, ChiSquare, Erlang,
 * StudentT, FRatio).
 *
 * Reference values: mpmath (gammainc / betainc with regularized=True, roots by
 * findroot) at 30-50 digits, at the exact double inputs.  Where the reference
 * system's machine value differs (InverseBetaRegularized[0.5, 2, 3] prints
 * 0.38572756813238984; the root is 0.385727568132389548...), mpmath decides.
 *
 * Covers: exact and symbolic values; machine values against the references
 * (<= 4 ulp for these well-conditioned points); a round-trip sweep; arbitrary
 * precision to the requested digits; every machine surface agreeing bit for
 * bit (scalar, unpacked List, packed List, NDArray, Compile[] at scalar and
 * rank 1) and CompileDiagnostics; the WorkingPrecision -> 30 lowering;
 * distribution quantiles; messages; attributes.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* input) { assert_eval_eq(input, "True", 0); }

static double eval_real(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT_MSG(r->type == EXPR_REAL, "%s: expected a Real result", input);
    double v = r->data.real;
    expr_free(r);
    return v;
}

/* |got - want| in units of the last place of want */
static double ulps(double got, double want) {
    int e;
    frexp(want, &e);
    return fabs(got - want) / ldexp(1.0, e - 53);
}

static const struct { const char* call; double want; double tol; } REF[] = {
    /* the issue's table */
    { "InverseBetaRegularized[0.5, 2, 3]",          0.385727568132389548275, 2 },
    { "InverseBetaRegularized[0.5, 12., 5.]",       0.714114075765577961946, 2 },
    { "InverseGammaRegularized[2, 0, 0.7]",         2.43921648328020415215, 2 },
    { "InverseGammaRegularized[2, Infinity, -0.3]", 2.43921648328020441305, 2 },
    { "GammaRegularized[2, Infinity, 2.439216483280204]", -0.30000000000000013, 4 },
    { "Quantile[BetaDistribution[2, 3], 0.5]",      0.385727568132389548275, 2 },
    { "Quantile[GammaDistribution[2, 1], 0.5]",     1.67834699001666065338, 2 },
    /* forward */
    { "GammaRegularized[2.5, 1.7]",                 0.638569923103795108, 4 },
    { "GammaRegularized[50., 55.]",                 0.232204780500856296, 4 },
    { "GammaRegularized[2, 1., 2.]",                0.329753032633046567509, 4 },
    { "GammaRegularized[-2.5, 1., 2.]",             -0.0970267116278311746258, 8 },
    { "BetaRegularized[0.3, 2, 3]",                 0.348299999999999980416, 4 },
    { "BetaRegularized[0.0009117755997274608, 66.06782023616825, 73641.58878364626]",
                                                    0.571449197343064218667, 8 },
    /* inverses */
    { "InverseGammaRegularized[2.5, 0.3]",          3.03221499207745242396, 2 },
    { "InverseGammaRegularized[100000., 0.5]",      99999.6666668641982520, 2 },
    { "InverseGammaRegularized[1/2, 0.3]",          0.537097085428792692853, 2 },
    { "InverseGammaRegularized[2, 1, 0.2]",         1.56668704543936409385, 2 },
    { "InverseGammaRegularized[2.5, 3, 0.1]",       3.59976497736377847746, 2 },
    { "InverseBetaRegularized[0.3, 2.5, 3.5]",      0.301772323247505474, 4 },
    { "InverseBetaRegularized[0.3, 0.5, 0.7]",      0.137262264963611820171, 4 },
    { "InverseBetaRegularized[0.2, 0.3, 0.5, 0.7]", 0.593921996443513537703, 8 },
    { "InverseBetaRegularized[0.25, -0.125, 2, 3]", 0.170083326260741775701, 4 },
    { "InverseBetaRegularized[0.999999, 0.01, 5.]", 0.790406208486927165386, 4 },
};

void test_reference_values() {
    for (size_t i = 0; i < sizeof REF / sizeof REF[0]; i++) {
        double v = eval_real(REF[i].call);
        ASSERT_MSG(ulps(v, REF[i].want) <= REF[i].tol, "%s = %.17g, want %.17g (%.1f ulp)",
                   REF[i].call, v, REF[i].want, ulps(v, REF[i].want));
    }
}

void test_exact_and_symbolic() {
    /* GammaRegularized */
    assert_eval_eq("GammaRegularized[a, Infinity]", "0", 0);
    assert_eval_eq("GammaRegularized[a, 0]", "GammaRegularized[a, 0]", 0);
    assert_eval_eq("GammaRegularized[5/2, 0]", "1", 0);
    assert_eval_eq("GammaRegularized[Pi, 0]", "1", 0);
    assert_eval_eq("GammaRegularized[2.5, 0.]", "1", 0);
    assert_eval_eq("GammaRegularized[-1/2, 0]", "ComplexInfinity", 0);
    assert_eval_eq("GammaRegularized[I, 0]", "Indeterminate", 0);
    assert_eval_eq("GammaRegularized[0, z]", "0", 0);
    assert_eval_eq("GammaRegularized[-1, z]", "0", 0);
    assert_eval_eq("GammaRegularized[-1., 2.]", "0", 0);
    assert_true("(GammaRegularized[1, z]) === (E^(-z))");
    assert_true("(GammaRegularized[2, 1]) === (2/E)");
    assert_true("(GammaRegularized[2, 3/2]) === (5/(2 E^(3/2)))");
    assert_eval_eq("GammaRegularized[2, Pi]", "GammaRegularized[2, Pi]", 0);
    assert_eval_eq("GammaRegularized[1/2, 1]", "GammaRegularized[1/2, 1]", 0);
    assert_eval_eq("GammaRegularized[2, z]", "GammaRegularized[2, z]", 0);
    assert_eval_eq("GammaRegularized[a, z, z]", "0", 0);
    assert_eval_eq("GammaRegularized[a, 0, 0]", "GammaRegularized[a, 0, 0]", 0);
    assert_eval_eq("GammaRegularized[a, z, Infinity]", "GammaRegularized[a, z]", 0);
    assert_eval_eq("GammaRegularized[2, 1, Infinity]", "2/E", 0);
    assert_eval_eq("GammaRegularized[2.5, 0, Infinity]", "1", 0);
    assert_eval_eq("GammaRegularized[a, Infinity, z]", "GammaRegularized[a, Infinity, z]", 0);
    assert_true("(GammaRegularized[1, z0, z1]) === (E^(-z0) - E^(-z1))");
    assert_eval_eq("GammaRegularized[3, 1, 2]", "GammaRegularized[3, 1, 2]", 0);
    assert_eval_eq("GammaRegularized[0, 1, 2]", "0", 0);
    /* InverseGammaRegularized */
    assert_eval_eq("InverseGammaRegularized[a, 0]", "InverseGammaRegularized[a, 0]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[Pi, 0]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1]", "0", 0);
    assert_true("InverseGammaRegularized[2., 1] === 0.");
    assert_eval_eq("InverseGammaRegularized[-1, 0]", "InverseGammaRegularized[-1, 0]", 0);
    assert_eval_eq("InverseGammaRegularized[1, 1/3]", "Log[3]", 0);
    assert_true("InverseGammaRegularized[1, Pi/4] === -Log[Pi/4]");
    assert_eval_eq("InverseGammaRegularized[1, s]", "InverseGammaRegularized[1, s]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1/3]", "InverseGammaRegularized[2, 1/3]", 0);
    assert_eval_eq("InverseGammaRegularized[a, Infinity, s]", "InverseGammaRegularized[a, -s]", 0);
    assert_eval_eq("InverseGammaRegularized[1, Infinity, -1/3]", "Log[3]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0, 0]", "0", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0, 1]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[a, 0, 0]", "InverseGammaRegularized[a, 0, 0]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0, 1/3]", "InverseGammaRegularized[2, 0, 1/3]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1., 0.7357588823428847]", "Infinity", 0);
    assert_true("InverseGammaRegularized[2.5, 3., 0] === 3.");
    /* out of range / non-positive a stay unevaluated */
    assert_true("Head[InverseGammaRegularized[2, 1, 0.8]] === InverseGammaRegularized");
    assert_true("Head[InverseGammaRegularized[2., 1.5]] === InverseGammaRegularized");
    assert_true("Head[InverseGammaRegularized[-2., 0.5]] === InverseGammaRegularized");
    /* complex arguments evaluate (an extension over the reference, which leaves
     * them unevaluated): the continuation of the real inverse */
    assert_true("Abs[GammaRegularized[2. + I, InverseGammaRegularized[2. + I, 0.3]] - 0.3] < 10^-14");
    /* BetaRegularized */
    assert_eval_eq("BetaRegularized[1, 2, 3]", "1", 0);
    assert_eval_eq("BetaRegularized[1, 1/2, 3]", "1", 0);
    assert_eval_eq("BetaRegularized[0, 2, 3]", "0", 0);
    assert_eval_eq("BetaRegularized[1, a, b]", "BetaRegularized[1, a, b]", 0);
    assert_eval_eq("BetaRegularized[z, z, a, b]", "0", 0);
    assert_eval_eq("BetaRegularized[1/3, 2/3, 2, 3]", "13/27", 0);
    /* InverseBetaRegularized */
    assert_eval_eq("InverseBetaRegularized[1/2, 2, 3]", "Root[-1 + 12 #1^2 - 16 #1^3 + 6 #1^4 &, 2]", 0);
    assert_eval_eq("InverseBetaRegularized[1/3, 2, 3]", "Root[-1 + 18 #1^2 - 24 #1^3 + 9 #1^4 &, 2]", 0);
    assert_eval_eq("InverseBetaRegularized[1/3, 2, 2]", "Root[1 - 9 #1^2 + 6 #1^3 &, 2]", 0);
    assert_true("(InverseBetaRegularized[1/3, 2, 1]) === (1/Sqrt[3])");
    assert_eval_eq("InverseBetaRegularized[1/2, 3, 3]", "1/2", 0);
    assert_eval_eq("InverseBetaRegularized[1/3, 1, 1]", "1/3", 0);
    assert_eval_eq("InverseBetaRegularized[1/3, 1/2, 1/2]", "1/4", 0);
    assert_true("(InverseBetaRegularized[1/4, 1/2, 1/2]) === (Sin[Pi/8]^2)");
    assert_true("ToString[InputForm[InverseBetaRegularized[1/3, 1/2, 2]]] === \"(1 - 2*Root[1 - 9*#1^2 + 6*#1^3 &, 2])^2\"");
    assert_true("Abs[N[InverseBetaRegularized[1/3, 2, 1/2]] - InverseBetaRegularized[N[1/3], 2, 1/2]] < 10^-14");
    assert_true("Abs[N[InverseBetaRegularized[1/3, 1/2, 3]] - InverseBetaRegularized[N[1/3], 1/2, 3]] < 10^-14");
    assert_true("Head[InverseBetaRegularized[1/3, 35, 35]] === Root");
    assert_eval_eq("InverseBetaRegularized[1/3, 60, 1]", "InverseBetaRegularized[1/3, 60, 1]", 0);
    assert_eval_eq("InverseBetaRegularized[1/3, 3/2, 1/2]", "InverseBetaRegularized[1/3, 3/2, 1/2]", 0);
    assert_true("Head[InverseBetaRegularized[Pi/4, 2, 3]] === InverseBetaRegularized");
    assert_eval_eq("InverseBetaRegularized[0, 2, 3]", "0", 0);
    assert_eval_eq("InverseBetaRegularized[1, 2, 3]", "1", 0);
    assert_true("InverseBetaRegularized[0., 2, 3] === 0.");
    assert_eval_eq("InverseBetaRegularized[0, a, b]", "InverseBetaRegularized[0, a, b]", 0);
    assert_eval_eq("InverseBetaRegularized[s, 1, 1]", "InverseBetaRegularized[s, 1, 1]", 0);
    assert_eval_eq("InverseBetaRegularized[0, 0, 2, 3]", "0", 0);
    assert_eval_eq("InverseBetaRegularized[1/4, 1/3, 1, 1]", "7/12", 0);
    assert_eval_eq("InverseBetaRegularized[1/4, -1/8, 1, 1]", "1/8", 0);
    assert_eval_eq("InverseBetaRegularized[0, 1/3, 2, 3]", "Root[-1 + 18 #1^2 - 24 #1^3 + 9 #1^4 &, 2]", 0);
    assert_eval_eq("InverseBetaRegularized[1, -q, 2, 3]", "InverseBetaRegularized[1, -q, 2, 3]", 0);
    assert_true("Head[InverseBetaRegularized[0.25, 0.9, 2, 3]] === InverseBetaRegularized");
    assert_true("Head[InverseBetaRegularized[1.5, 2, 3]] === InverseBetaRegularized");
    assert_true("Head[InverseBetaRegularized[0.5, -2, 3]] === InverseBetaRegularized");
    assert_true("Head[InverseBetaRegularized[0.5 + 0.1 I, 2., 3]] === InverseBetaRegularized");
}

void test_messages_attributes() {
    assert_true("Head[InverseBetaRegularized[0.5, 2, 3, 4, 5]] === InverseBetaRegularized");
    assert_true("Check[InverseBetaRegularized[1, 2], $Failed] === $Failed");
    assert_true("Check[InverseGammaRegularized[1, 2, 3, 4], $Failed] === $Failed");
    assert_true("Check[GammaRegularized[1], $Failed] === $Failed");
    assert_true("Quiet[Check[GammaRegularized[1], $Failed]] === $Failed");
    const char* heads[] = { "GammaRegularized", "InverseGammaRegularized",
                            "BetaRegularized", "InverseBetaRegularized" };
    for (int i = 0; i < 4; i++) {
        char buf[160];
        snprintf(buf, sizeof buf, "Attributes[%s]", heads[i]);
        assert_eval_eq(buf, "{Listable, NumericFunction, Protected}", 0);
    }
}

void test_roundtrips() {
    assert_true("Max[Table[Abs[GammaRegularized[a, InverseGammaRegularized[a, s]] - s]/s,"
                " {a, {0.01, 0.1, 0.5, 1., 2.5, 10., 30., 100., 1000., 1.*^5}},"
                " {s, {1.*^-200, 1.*^-10, 0.001, 0.1, 0.3, 0.5, 0.7, 0.9, 0.999, 1. - 1.*^-10}}]] < 10^-12");
    assert_true("Max[Table[Abs[GammaRegularized[a, 0, InverseGammaRegularized[a, 0, p]] - p]/p,"
                " {a, {0.1, 1.5, 10., 300.}}, {p, {1.*^-100, 0.01, 0.5, 0.99}}]] < 10^-12");
    /* (b = 0.05 is left out: there the root lies within 2^-54 of 1 for p >= 1/2,
     * so the machine answer is exactly 1., correctly rounded, and cannot round-trip) */
    assert_true("Max[Table[Abs[BetaRegularized[InverseBetaRegularized[p, a, b], a, b] - p]/p,"
                " {a, {0.05, 0.5, 2.5, 40., 600.}}, {b, {0.7, 3.5, 80., 1000.}},"
                " {p, {1.*^-30, 0.001, 0.3, 0.5, 0.9, 0.999}}]] < 10^-11");
    assert_true("InverseBetaRegularized[0.9, 2.5, 0.05] === 1.");
}

void test_arbitrary_precision() {
    assert_true("Precision[InverseGammaRegularized[2, N[3/10, 30]]] == 30.");
    assert_eval_eq("InverseGammaRegularized[2, N[3/10, 30]]", "2.43921648328020436087210127416", 0);
    assert_true("Abs[GammaRegularized[2, InverseGammaRegularized[2, N[3/10, 50]]] - 3/10] < 10^-48");
    assert_true("Abs[GammaRegularized[N[5/2, 100], 0, InverseGammaRegularized[N[5/2, 100], 0, N[1/3, 100]]] - 1/3] < 10^-98");
    assert_true("Abs[BetaRegularized[InverseBetaRegularized[N[1/3, 60], 5/2, 7/2], 5/2, 7/2] - 1/3] < 10^-58");
    assert_true("Abs[N[InverseBetaRegularized[1/3, 2, 3], 40] - Root[-1 + 18 #1^2 - 24 #1^3 + 9 #1^4 &, 2]] < 10^-38");
    /* N of the exact unevaluated forms */
    assert_true("Abs[N[InverseGammaRegularized[1/2, 0, 1/3], 50] - "
                "0.0927630031791793072693712233923136151281496141744320295201`50] < 10^-48");
    assert_true("Abs[N[GammaRegularized[1/2, 0, 1/3], 50] - "
                "0.58578382175747488334800118844551684053677816068478176257391707589515419046271`50] < 10^-48");
    /* deep tails beyond the double range: arbitrary precision keeps the exponent */
    assert_true("Abs[Log[InverseGammaRegularized[0.00001, 0.5]] + 69314.7] < 1");
    assert_true("InverseBetaRegularized[1.*^-300, 0.3, 2.] < 10^-900");
    assert_true("Abs[InverseBetaRegularized[N[1 - 1/10^400, 30], 5/2, 7/2] - 1] < 10^-29");
    /* complex arguments of the forward functions */
    assert_true("Abs[GammaRegularized[N[5/2, 30] + I, N[17/10, 30] - I/2] - "
                "GammaRegularized[2.5 + I, 1.7 - 0.5 I]] < 10^-14");
    assert_true("Precision[GammaRegularized[N[5/2, 30] + I, N[17/10, 30] - I/2]] >= 29");
}

/* Every machine surface agrees bit for bit: scalar, unpacked List, packed List,
 * NDArray and Compile[] (scalar and rank 1). */
void test_surfaces_bit_for_bit() {
    static const char* F[] = {
        "GammaRegularized[2.5, #] &", "GammaRegularized[2.5, 0, #] &",
        "InverseGammaRegularized[2.5, #] &", "InverseGammaRegularized[2.5, 0, #] &",
        "BetaRegularized[#, 2.5, 3.5] &", "InverseBetaRegularized[#, 2.5, 3.5] &",
        "InverseBetaRegularized[0.1, #, 2.5, 3.5] &",
    };
    for (size_t i = 0; i < sizeof F / sizeof F[0]; i++) {
        char buf[1200];
        snprintf(buf, sizeof buf,
            "Module[{f = %s, d = {0.01, 0.2, 0.3, 0.45, 0.7, 0.85}, sc}, sc = f /@ d;"
            " sc === f[Developer`FromPackedArray[d]] && sc === f[Developer`ToPackedArray[d]] &&"
            " sc === Normal[f[NDArray[d]]] && Developer`PackedArrayQ[f[Developer`ToPackedArray[d]]]]",
            F[i]);
        assert_true(buf);
    }
    assert_true("Module[{d = {0.01, 0.3, 0.5, 0.9, 0.999}, c1, c2},"
                " c1 = Compile[{{x, _Real}}, InverseGammaRegularized[2.5, x]];"
                " c2 = Compile[{{v, _Real, 1}}, InverseGammaRegularized[2.5, v]];"
                " (c1 /@ d) === (InverseGammaRegularized[2.5, #] & /@ d) && c2[d] === (c1 /@ d)]");
    assert_true("Module[{d = {0.01, 0.3, 0.5, 0.9, 0.999}, c1, c2},"
                " c1 = Compile[{{x, _Real}}, InverseBetaRegularized[x, 2.5, 3.5]];"
                " c2 = Compile[{{v, _Real, 1}}, InverseBetaRegularized[v, 2.5, 3.5]];"
                " (c1 /@ d) === (InverseBetaRegularized[#, 2.5, 3.5] & /@ d) && c2[d] === (c1 /@ d)]");
    assert_true("Module[{d = {0.1, 1.3, 2.5, 4.9, 11.}, c1},"
                " c1 = Compile[{{x, _Real}}, GammaRegularized[2.5, 0, x]];"
                " (c1 /@ d) === (GammaRegularized[2.5, 0, #] & /@ d)]");
    assert_true("Module[{d = {0.01, 0.3, 0.5, 0.9}, c1},"
                " c1 = Compile[{{x, _Real}}, InverseGammaRegularized[2.5, 0, x]];"
                " (c1 /@ d) === (InverseGammaRegularized[2.5, 0, #] & /@ d)]");
    static const char* DIAG[] = {
        "GammaRegularized[2.5, x]", "GammaRegularized[2.5, 0, x]",
        "InverseGammaRegularized[2.5, x]", "InverseGammaRegularized[2.5, 0, x]",
        "BetaRegularized[x, 2.5, 3.5]", "InverseBetaRegularized[x, 2.5, 3.5]",
        "InverseBetaRegularized[0.1, x, 2.5, 3.5]",
    };
    for (size_t i = 0; i < sizeof DIAG / sizeof DIAG[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "(\"Compiled\" /. CompileDiagnostics[{{x, _Real}}, %s]) === True", DIAG[i]);
        assert_true(buf);
        char vb[400], body[200];
        snprintf(body, sizeof body, "%s", DIAG[i]);
        /* the same with a rank-1 argument in x's place */
        char* p = strstr(body, "x");
        if (p) *p = 'v';
        snprintf(vb, sizeof vb, "(\"Compiled\" /. CompileDiagnostics[{{v, _Real, 1}}, %s]) === True", body);
        assert_true(vb);
    }
    /* the arbitrary-precision lowering (WorkingPrecision -> 30) */
    assert_true("Module[{c = Compile[{{x, _Real}}, InverseBetaRegularized[x, 5/2, 7/2], WorkingPrecision -> 30]},"
                " Abs[c[N[1/3, 30]] - InverseBetaRegularized[N[1/3, 30], 5/2, 7/2]] < 10^-28]");
    assert_true("Module[{c = Compile[{{x, _Real}}, InverseGammaRegularized[5/2, 0, x], WorkingPrecision -> 30]},"
                " Abs[c[N[1/3, 30]] - InverseGammaRegularized[5/2, 0, N[1/3, 30]]] < 10^-28]");
}

void test_distributions() {
    assert_eval_eq("Quantile[BetaDistribution[2, 3], 1/2]", "Root[-1 + 12 #1^2 - 16 #1^3 + 6 #1^4 &, 2]", 0);
    assert_eval_eq("Quantile[GammaDistribution[2, 1], 1/2]", "InverseGammaRegularized[2, 0, 1/2]", 0);
    assert_eval_eq("Quantile[BetaDistribution[2, 3], 0]", "0", 0);
    assert_eval_eq("Quantile[BetaDistribution[2, 3], 1]", "1", 0);
    assert_eval_eq("Quantile[GammaDistribution[2, 3], 1]", "Infinity", 0);
    assert_true("Head[Quantile[BetaDistribution[2, 3], 1.5]] === Quantile");
    assert_eval_eq("Quantile[BetaDistribution[a, b], q]",
        "ConditionalExpression[Piecewise[{{InverseBetaRegularized[q, a, b], 0 < q < 1}, {0, q <= 0}}, 1], 0 <= q <= 1]", 0);
    assert_eval_eq("Quantile[GammaDistribution[a, b], q]",
        "ConditionalExpression[Piecewise[{{b InverseGammaRegularized[a, 0, q], 0 < q < 1}, {0, q <= 0}}, Infinity], 0 <= q <= 1]", 0);
    assert_eval_eq("Quantile[ChiSquareDistribution[3], 1/2]", "2 InverseGammaRegularized[3/2, 0, 1/2]", 0);
    assert_true("Abs[Quantile[ChiSquareDistribution[3], 0.5] - 2.3659738843753377] < 10^-14");
    assert_true("Abs[Quantile[StudentTDistribution[3], 0.7] - 0.58438972743981854] < 10^-14");
    assert_true("Abs[Quantile[FRatioDistribution[3, 5], 0.7] - 1.6045308429008152] < 10^-13");
    assert_true("Abs[Quantile[ErlangDistribution[3, 2.], 0.7] - 1.807783832932995] < 10^-14");
    assert_true("Abs[InverseCDF[BetaDistribution[2, 3], 0.5] - 0.38572756813238955] < 10^-15");
    assert_true("Abs[Quantile[GammaDistribution[2, 3], 0.5] - 5.0350409700499838] < 10^-14");
    assert_true("Quantile[GammaDistribution[2, 3], {0.1, 0.5}] == {GammaRegularized[2, 0, 0.1] * 0 + 3 InverseGammaRegularized[2, 0, 0.1], 3 InverseGammaRegularized[2, 0, 0.5]}");
    assert_true("Developer`PackedArrayQ[Quantile[BetaDistribution[2, 3], Developer`ToPackedArray[Range[1000]/1001.]]]");
    assert_true("Quantile[BetaDistribution[2, 3], Range[1000]/1001.] === InverseBetaRegularized[Range[1000]/1001., 2, 3]");
    assert_true("Module[{v}, SeedRandom[7]; v = RandomVariate[GammaDistribution[2, 3], 10^4];"
                " Length[v] == 10^4 && Abs[Mean[v] - 6] < 0.2 && Min[v] > 0]");
    assert_true("Module[{u, v}, SeedRandom[3]; u = RandomVariate[BetaDistribution[2, 3], 5]; SeedRandom[3];"
                " v = RandomVariate[BetaDistribution[2, 3], 5]; u === v]");
    assert_eval_eq("Mean[BetaDistribution[a, b]]", "a/(a + b)", 0);
    assert_eval_eq("Variance[GammaDistribution[a, b]]", "a b^2", 0);
    assert_eval_eq("Median[BetaDistribution[a, b]]", "InverseBetaRegularized[1/2, a, b]", 0);
    assert_true("Abs[Median[GammaDistribution[2, 3.]] - 5.0350409700499838] < 10^-14");
    assert_true("Abs[CDF[BetaDistribution[2, 3], 0.3] - 0.3483] < 10^-15");
    assert_true("Abs[CDF[GammaDistribution[2, 3], 0.3] - 0.0046788401604444] < 10^-15");
    assert_eval_eq("CDF[BetaDistribution[a, b], x]",
        "Piecewise[{{BetaRegularized[x, a, b], 0 < x < 1}, {1, x >= 1}}, 0]", 0);
    assert_true("Check[Quantile[BetaDistribution[-2, 3], 0.5], $Failed] === $Failed");
    assert_true("Abs[N[Quantile[BetaDistribution[2, 3], 1/3], 40] - "
                "0.2914967370089274270014181863120517832407`40] < 10^-38");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_reference_values);
    TEST(test_exact_and_symbolic);
    TEST(test_messages_attributes);
    TEST(test_roundtrips);
    TEST(test_arbitrary_precision);
    TEST(test_surfaces_bit_for_bit);
    TEST(test_distributions);

    printf("All incomplete gamma / beta family tests passed.\n");
    return 0;
}
