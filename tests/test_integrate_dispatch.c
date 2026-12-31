/* test_integrate_dispatch.c
 *
 * Smoke tests for the three-stage Integrate cascade and the Method
 * option added 2026-05-15.  Covers:
 *  - Cascade routing: rational integrand goes through BronsteinRational, an
 *    elementary one through the transcendental Risch stage, an explicit CRCTable call
 *    survives without infinite-looping on the formerly-divergent
 *    inputs (the 1/(a + b x^2)^m reduction, Formula 67).
 *  - Method option: strict passthrough; unknown method bubbles back
 *    with Integrate::method.
 *  - Termination: pathological inputs that would have looped under
 *    the pre-2026-05-15 CRC table all return within a small budget.
 *
 * What we deliberately DO NOT test here:
 *  - Numerical correctness of every CRC formula.  Most rules don't
 *    fire today because Mathilda's matcher does not fully support
 *    /;-guarded multi-arg patterns (a separate work item); the
 *    cascade is in place for when that lands.
 *  - End-to-end Risch correctness (covered by the RischTranscendental path).
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double elapsed_seconds(const char* input) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    Expr* parsed = parse_expression(input);
    Expr* result = evaluate(parsed);
    expr_free(parsed);
    if (result) expr_free(result);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    return (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
}

static void test_cascade_rational(void) {
    /* Default cascade — first stage closes. */
    assert_eval_eq("Integrate[x^2, x]", "1/3 x^3", 0);
    assert_eval_eq("Integrate[1/(x^2 + 1), x]", "ArcTan[x]", 0);
}

static void test_cascade_risch(void) {
    /* Default cascade — Risch closes once Rational gives up. */
    Expr* parsed = parse_expression("Integrate[Sin[x], x]");
    Expr* result = evaluate(parsed);
    expr_free(parsed);
    /* Any non-NULL, non-Integrate-headed result is success — the
     * specific form differs across Risch-Norman builds. */
    ASSERT(result != NULL);
    ASSERT(!(result->type == EXPR_FUNCTION
             && result->data.function.head
             && result->data.function.head->type == EXPR_SYMBOL
             && strcmp(result->data.function.head->data.symbol.name, "Integrate") == 0));
    expr_free(result);
}

static void test_method_strict_rational(void) {
    /* Method -> "BronsteinRational" closes the polynomial case. */
    assert_eval_eq("Integrate[x^3, x, Method -> \"BronsteinRational\"]", "1/4 x^4", 0);

    /* Method -> "BronsteinRational" on a non-rational integrand bubbles back
     * with no Risch / CRC fallback. */
    Expr* parsed = parse_expression("Integrate[Sin[x], x, Method -> \"BronsteinRational\"]");
    Expr* result = evaluate(parsed);
    expr_free(parsed);
    ASSERT(result != NULL
        && result->type == EXPR_FUNCTION
        && result->data.function.head
        && result->data.function.head->type == EXPR_SYMBOL
        && strcmp(result->data.function.head->data.symbol.name, "Integrate") == 0);
    expr_free(result);
}

static void test_method_invalid(void) {
    /* Method -> "Bogus" emits Integrate::method (to stderr) and bubbles
     * back unevaluated with no crash. */
    Expr* parsed = parse_expression("Integrate[x, y, Method -> \"Bogus\"]");
    Expr* result = evaluate(parsed);
    expr_free(parsed);
    ASSERT(result != NULL);
    ASSERT(result->type == EXPR_FUNCTION
        && result->data.function.head
        && result->data.function.head->type == EXPR_SYMBOL
        && strcmp(result->data.function.head->data.symbol.name, "Integrate") == 0);
    expr_free(result);
}

/* Every definite-only method leaves an INDEFINITE integral unevaluated, at
 * once and silently (Check[] does not fire).  They used to fall through into
 * the Roach case, which ran its unbudgeted Meijer-G search: "TrigPower"
 * integrated x E^x and "Beta" took 6 s on x^(a-1) (1-x)^(b-1).  Roach itself
 * has an indefinite form and still answers. */
static void test_definite_only_methods_on_indefinite(void) {
    static const char* const methods[] = {
        "NewtonLeibniz", "LineIntegral", "Residue", "DiffUnderInt",
        "RamanujanMasterTheorem", "Symmetry", "Beta", "TrigPower",
        "SinPowerMonomial", "OscillatoryPower", "RationalLog",
        "IntegralRepresentation", "MeijerConvolution", "Piecewise",
        "SeriesExpansion", "King", "FeynmanParameter" };
    char in[256], out[256];
    for (size_t i = 0; i < sizeof(methods) / sizeof(methods[0]); i++) {
        snprintf(in, sizeof in, "Check[Integrate[x E^x, x, Method -> \"%s\"], \"msg\"]", methods[i]);
        snprintf(out, sizeof out, "Integrate[E^x x, x, Method -> \"%s\"]", methods[i]);
        assert_eval_eq(in, out, 0);
    }
    double t = elapsed_seconds("Integrate[x^(a - 1) (1 - x)^(b - 1), x, Method -> \"Beta\"]");
    ASSERT(t < 1.0);
    assert_eval_eq("Integrate[x E^x, x, Method -> \"Roach\"]", "E^x (-1 + x)", 0);
}

/* The post-method chokepoint (intsimp_finalize) rewrites E^(a + c Log[b]),
 * b depending on x and c free of x, as E^a b^c -- an identity for every
 * complex value, since b^c is defined as E^(c Log[b]).  ParallelMixedTower
 * answered x^(k-1) E^(x^k) with E^(x^k + (-1 + k) Log[x] - k Log[x]) x/k. */
static void test_exp_log_recombination(void) {
    assert_eval_eq("Integrate[x^(k - 1) Exp[x^k], x]", "E^x^k/k", 0);
    assert_eval_eq("Integrate[x^(k - 1) Exp[x^k], x, Method -> \"ParallelMixedTower\"]",
                   "E^x^k/k", 0);
    assert_eval_eq("Integrate[x^(2 k - 1) Exp[x^(2 k)], x]", "E^x^(2 k)/(2 k)", 0);
}

/* Summands sharing one transcendental kernel are merged over their symbolic
 * coefficients, so a combination that cancels is gone: the integrand below used
 * to give -((2 r - 2 c r)/2) ArcTan[g] - (-r + c r) ArcTan[g] - Sqrt[...], whose
 * ArcTan terms are identically 0 (DSolve shipped them inside the circle answer of
 * r y'' == (1 + y'^2)^(3/2)). */
static void test_like_kernels_merged(void) {
    assert_eval_eq("Integrate[(x + r c - r)/Sqrt[-((x + r c) (x + r c - 2 r))], x] === "
                   "-Sqrt[-((c r + x) (-2 r + c r + x))]", "True", 0);
    assert_eval_eq("FreeQ[Integrate[(x + a b - b)/Sqrt[-((x + a b) (x + a b - 2 b))], x], ArcTan]",
                   "True", 0);
    /* A neighbour whose kernel does NOT cancel keeps its (now merged) ArcSin term,
     * and the antiderivative still differentiates back. */
    assert_eval_eq("Module[{f = (x + r c)/Sqrt[-((x + r c) (x + r c - 2 r))]}, "
                   "PossibleZeroQ[D[Integrate[f, x], x] - f]]", "True", 0);
}

static void test_crctable_termination(void) {
    /* These integrands match the LHS of the 1/(a + b x^2)^m reduction
     * (Formula 67; the c^2-squared Formula 49 that first diverged here was
     * removed) with non-positive integer exponents -- the pre-2026-05-15
     * rule would have spun forever.  With the IntegerQ + bound guard each
     * call must return promptly. */
    double t1 = elapsed_seconds(
        "Integrate[1/(x^2 - 1)^(-3), x, Method -> \"CRCTable\"]");
    double t2 = elapsed_seconds(
        "Integrate[1/(x^2 - 1)^(-5), x, Method -> \"CRCTable\"]");
    double t3 = elapsed_seconds(
        "Integrate[1/(x^2 - 1)^(-7), x, Method -> \"CRCTable\"]");

    /* A correct termination guard returns within a few hundred
     * milliseconds even at REPL warm-up.  Allow 5s wall-clock as a
     * very generous ceiling -- the unguarded form would lock the
     * REPL indefinitely. */
    ASSERT_MSG(t1 < 5.0, "Formula 67 (m=-3) took %.2fs (>5s) — likely diverging.", t1);
    ASSERT_MSG(t2 < 5.0, "Formula 67 (m=-5) took %.2fs (>5s) — likely diverging.", t2);
    ASSERT_MSG(t3 < 5.0, "Formula 67 (m=-7) took %.2fs (>5s) — likely diverging.", t3);
}

static void test_crctable_reciprocal_sqrt_branch(void) {
    /* Formulas 398-401: 1/Sqrt[1 +- Cos/Sin[x]].  The classical
     * Sqrt[2] Log[Tan[...]] primitives are real on only every other
     * inter-pole interval of the integrand and sign-wrong elsewhere (the
     * integrand carries an absolute value).  The branch-correct forms keep
     * the literal radical so D[result, x] - integrand vanishes on every
     * pole-bounded interval, including the one the old form got wrong.
     *
     * Each check picks a point on an interval where the OLD form failed:
     *   1/Sqrt[1-Sin] at x=0.7 (old form -> complex; this was the corpus
     *   DIFF-NONZERO regression), the Cos/+Sin siblings at x=8 (second
     *   inter-pole interval).  We assert Abs[diff] < 1e-6 numerically. */
    assert_eval_eq(
        "Abs[N[(D[Integrate[1/Sqrt[1 - Sin[x]], x, Method -> \"CRCTable\"], x]"
        " - 1/Sqrt[1 - Sin[x]]) /. x -> 0.7]] < 0.000001", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[1/Sqrt[1 - Sin[x]], x, Method -> \"CRCTable\"], x]"
        " - 1/Sqrt[1 - Sin[x]]) /. x -> 2.6]] < 0.000001", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[1/Sqrt[1 - Cos[x]], x, Method -> \"CRCTable\"], x]"
        " - 1/Sqrt[1 - Cos[x]]) /. x -> 8.0]] < 0.000001", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[1/Sqrt[1 + Cos[x]], x, Method -> \"CRCTable\"], x]"
        " - 1/Sqrt[1 + Cos[x]]) /. x -> 8.0]] < 0.000001", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[1/Sqrt[1 + Sin[x]], x, Method -> \"CRCTable\"], x]"
        " - 1/Sqrt[1 + Sin[x]]) /. x -> 8.0]] < 0.000001", "True", 0);
}

/* The CRC table's answers must differentiate back to the integrand on EVERY
 * real component of its real domain, negative x included.  Each formula below
 * was right for x > 0 only (ArcSec[x/c], whose derivative carries |x|; the
 * CRC's Log[a x + Sqrt[a^2 x^2 - 1]]; Sqrt[v/u] for u, v < 0; a lost Abs on
 * x in an ArcSin; the |Cos| of 1/Sqrt[a + b Tan^2]).  The residual is checked
 * at a point on the component the old form got wrong. */
static void test_crctable_negative_components(void) {
    static const char* cases[][2] = {
        { "1/(x^3 (x^2 - 4)^(3/2))", "-3.0" },        /* Formula 181 */
        { "1/(x (x^2 - 4)^(3/2))", "-3.0" },          /* Formula 178 */
        { "1/(x Sqrt[x^2 - 9])", "-4.0" },            /* Formula 171 */
        { "Sqrt[x^2 - 9]/x", "-4.0" },
        { "ArcSec[2 x]", "-1.0" },                    /* ArcSec / ArcCsc integrals */
        { "x ArcCsc[3 x]", "-1.0" },
        { "x^2 ArcSec[3 x]", "-1.0" },
        { "ArcSec[x]/x^2", "-1.5" },
        { "1/((1 + x) Sqrt[(1 + x) (2 + 3 x)])", "-2.0" },  /* Formula 141 */
        { "1/(x Sqrt[-4 + 3 x + 5 x^2])", "-2.0" },   /* 1/(x Sqrt[R]), a < 0 */
        { "1/Sqrt[5 + 3 Tan[2 x]^2]", "2.0" },        /* Formula 422 */
    };
    char buf[512];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        snprintf(buf, sizeof(buf),
                 "With[{F = Integrate[%s, x, Method -> \"CRCTable\"]}, "
                 "Head[F] =!= Integrate && Abs[(D[F, x] - %s) /. x -> %s] < 10^-9]",
                 cases[i][0], cases[i][0], cases[i][1]);
        assert_eval_eq(buf, "True", 0);
    }
    /* the run-time check is the one the G&R table runs: it rejects the CRC's
     * printed Formula 181 (ArcSec) and accepts the corrected one */
    assert_eval_eq("Integrate[x, x, Method -> \"CRCTable\"]; "
                   "IntegralTableCheck`RealLineQ[-3/(32 Sqrt[-4 + x^2]) + 1/(8 x^2 Sqrt[-4 + x^2]) "
                   "- 3/64 ArcSec[x/2], 1/(x^3 (x^2 - 4)^(3/2)), x]", "False", 0);
    assert_eval_eq("IntegralTableCheck`RealLineQ[-3/(32 Sqrt[-4 + x^2]) + 1/(8 x^2 Sqrt[-4 + x^2]) "
                   "- 3/64 ArcTan[Sqrt[x^2 - 4]/2], 1/(x^3 (x^2 - 4)^(3/2)), x]", "True", 0);
}

/* The CRC rule recursion is bounded inside the table (Integrate`CRCRec): a
 * deep but finite reduction still closes. */
static void test_crctable_recursion_bound(void) {
    assert_eval_eq("Head[Integrate[Sin[x]^31, x, Method -> \"CRCTable\"]] =!= Integrate", "True", 0);
    assert_eval_eq("Head[Integrate[Sec[x]^25, x, Method -> \"CRCTable\"]] =!= Integrate", "True", 0);
    assert_eval_eq("Integrate`CRCDepth", "0", 0);
    /* past the bound a recursive call gives up: the lookup is a decline */
    assert_eval_eq("Quiet[Block[{Integrate`CRCDepth = 256}, "
                   "Catch[Integrate`CRCRec[x^2, x], \"Integrate`CRCDepth\"]]]", "$Failed", 0);
}

static void test_arctanh_real_branch(void) {
    /* Radical antiderivatives that a substitution integrator would express
     * with ArcTanh[g], |g| > 1 on the real axis, must be repaired to the
     * derivative-identical, real-valued ArcCoth[g] (intsimp_finalize).  Before
     * the repair, Integrate[Sqrt[x + Sqrt[x]], x] evaluated at x = 2 returned
     * 2.68952 - I Pi/8 because ArcTanh[Sqrt[1 + Sqrt[x]]/x^(1/4)] sits on its
     * branch cut for every x > 0.
     *
     * We assert (a) the antiderivative is real on x > 0, and (b) the
     * derivative still matches the integrand.  The derivative check guards
     * correctness independent of the surd form; the imaginary-part check
     * guards the real-branch selection. */
    assert_eval_eq(
        "Abs[Im[N[Integrate[Sqrt[x + Sqrt[x]], x] /. x -> 2]]] < 0.000001",
        "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[Sqrt[x + Sqrt[x]], x], x] - Sqrt[x + Sqrt[x]])"
        " /. x -> 2.3]] < 0.000001", "True", 0);
    /* Sibling case: 1/(x Sqrt[x + 1]) -> -2 ArcCoth[Sqrt[1 + x]] (real). */
    assert_eval_eq(
        "Abs[Im[N[Integrate[1/(x Sqrt[x + 1]), x] /. x -> 3]]] < 0.000001",
        "True", 0);
    /* Non-radical ArcTanh must be left intact (gate is radical-only). */
    assert_eval_eq("Integrate[1/(1 - x^2), x]", "ArcTanh[x]", 0);
}

static void test_root_kernel_keeps_radicals(void) {
    /* Derivative-divides on a unit-root kernel (u = Sqrt[x]) must close the
     * substitution with x -> u^2 and PowerExpand so the antiderivative stays in
     * the integrand's OWN radical Sqrt[x + Sqrt[x]] rather than falling through
     * to the Eliminate/Solve search's x^(1/4) / Sqrt[1 + Sqrt[x]] form.
     *
     * The decisive, form-independent check is that the derivative simplifies
     * back to exactly the integrand (canonical printed form Sqrt[Sqrt[x] + x]);
     * we also pin a numeric derivative-back for the x^2-weighted sibling, which
     * exercises the (u^2)^(5/2) -> u^5 PowerExpand path. */
    assert_eval_eq(
        "D[Integrate[Sqrt[x + Sqrt[x]], x], x] // Simplify",
        "Sqrt[Sqrt[x] + x]", 0);
    assert_eval_eq(
        "D[Integrate[x^2 Sqrt[x + Sqrt[x]], x], x] // Simplify",
        "x^2 Sqrt[Sqrt[x] + x]", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[x^2 Sqrt[x + Sqrt[x]], x], x]"
        " - x^2 Sqrt[x + Sqrt[x]]) /. x -> 1.7]] < 0.000001", "True", 0);
    /* The result must not carry the foreign x^(1/4) generator. */
    assert_eval_eq(
        "FreeQ[Integrate[Sqrt[x + Sqrt[x]], x], x^(1/4)]", "True", 0);
}

static void test_crctable_secant_cosecant_powers(void) {
    /* Sec[a x]^n and Csc[a x]^n reduction rules (added 2026-07-16).  The CRC
     * table only carried the reciprocal-power forms 1/Cos[a x]^m and
     * 1/Sin[a x]^m, which never fire on the Sec / Csc heads — so
     * Integrate[Csc[x]^4, x, Method -> "CRCTable"] returned unevaluated even
     * though the hyperbolic Csch[x]^4 already reduced.
     *
     * The Csc recursion carries a + on its integral term (Csc^2 = 1 + Cot^2),
     * unlike the Csch analogue's - (Csch^2 = Coth^2 - 1); getting that sign
     * wrong leaves an extra -4/3 Csc^2 in the derivative.  We assert the
     * antiderivative differentiates back to the integrand for both even and
     * odd powers and for a nontrivial linear argument a x. */
    assert_eval_eq(
        "Simplify[D[Integrate[Sec[x]^4, x, Method -> \"CRCTable\"], x] - Sec[x]^4]",
        "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Sec[x]^5, x, Method -> \"CRCTable\"], x] - Sec[x]^5]",
        "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Sec[2 x]^4, x, Method -> \"CRCTable\"], x] - Sec[2 x]^4]",
        "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Csc[x]^4, x, Method -> \"CRCTable\"], x] - Csc[x]^4]",
        "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Csc[x]^7, x, Method -> \"CRCTable\"], x] - Csc[x]^7]",
        "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Csc[3 x]^5, x, Method -> \"CRCTable\"], x] - Csc[3 x]^5]",
        "0", 0);
}

static void test_crctable_trig_power_family(void) {
    /* Regression guard for the full trig / hyperbolic integer-power reduction
     * family (six circular + six hyperbolic).  Each must differentiate back to
     * the integrand across even and odd powers — a single {0,0,0,0,0} list per
     * head locks the whole family against future rule removals. */
    const char* heads[] = {"Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
                           "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"};
    char buf[256];
    for (size_t i = 0; i < sizeof(heads) / sizeof(heads[0]); i++) {
        snprintf(buf, sizeof(buf),
            "Table[Simplify[D[Integrate[%s[x]^n, x, Method -> \"CRCTable\"], x] "
            "- %s[x]^n], {n, 2, 6}]", heads[i], heads[i]);
        assert_eval_eq(buf, "{0, 0, 0, 0, 0}", 0);
    }
}

static void test_crctable_hyperbolic_products(void) {
    /* Sinh^m Cosh^n products (added 2026-07-16).  The CRC table's Formula 547
     * reduction bottomed out on single-Cosh / single-Sinh factors that had no
     * base rule, and only bound a bare argument x — so Sinh[x]^4 Cosh[x]^3 and
     * every a != 1 case returned unevaluated.  Verified by diff-back for even
     * and odd Cosh powers and for a nontrivial argument. */
    const char* cases[] = {
        "Sinh[x]^4 Cosh[x]^3", "Sinh[x]^3 Cosh[x]^4", "Sinh[x] Cosh[x]",
        "Sinh[x]^5 Cosh[x]", "Sinh[x] Cosh[x]^5", "Sinh[2 x]^4 Cosh[2 x]^3",
    };
    char buf[256];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[%s, x, Method -> \"CRCTable\"], x] - (%s)]",
            cases[i], cases[i]);
        assert_eval_eq(buf, "0", 0);
    }
}

static void test_crctable_reciprocal_head_products(void) {
    /* Reciprocal-head products.  Mathilda canonicalises 1/Sin -> Csc,
     * 1/Cos -> Sec, 1/Sinh -> Csch, 1/Cosh -> Sech, so the CRC
     * 1/(Sin^m Cos^n) and 1/(Sinh^m Cosh^n) rules never matched an evaluated
     * integrand (Csc[x]^4 Sec[x]^3 failed in BOTH circular and hyperbolic).
     * The head-keyed reductions close them; verified by diff-back. */
    const char* cases[] = {
        "Csc[x]^4 Sec[x]^3", "Csc[x] Sec[x]", "Csc[x] Sec[x]^4",
        "Csc[2 x]^3 Sec[2 x]^2",
        "Csch[x]^4 Sech[x]^3", "Csch[x] Sech[x]", "Csch[x] Sech[x]^4",
        "Csch[2 x]^4 Sech[2 x]^3",
    };
    char buf[256];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[%s, x, Method -> \"CRCTable\"], x] - (%s)]",
            cases[i], cases[i]);
        assert_eval_eq(buf, "0", 0);
    }
}

static void test_crctable_exp_hyperbolic(void) {
    /* E^(a x) Sinh^n / Cosh^n (added 2026-07-16).  Unlike the circular
     * E^(a x) Sin^n / Cos^n reductions (denominator a^2 + n^2 b^2, never zero),
     * the hyperbolic denominator a^2 - n^2 b^2 vanishes at the resonance
     * a = n b — exactly the E^x Cosh[x] case (a = b = 1), which carries a
     * secular x/2 term.  The Cosh recursion also flips sign relative to Sinh
     * (cosh^2 = 1 + sinh^2 vs sinh^2 = cosh^2 - 1).  Diff-back over n = 1..5,
     * covering the resonant a = b base and non-resonant a != b. */
    char buf[256];
    for (int n = 1; n <= 5; n++) {
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[Exp[x] Cosh[x]^%d, x, Method -> \"CRCTable\"], x] "
            "- Exp[x] Cosh[x]^%d]", n, n);
        assert_eval_eq(buf, "0", 0);
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[Exp[x] Sinh[x]^%d, x, Method -> \"CRCTable\"], x] "
            "- Exp[x] Sinh[x]^%d]", n, n);
        assert_eval_eq(buf, "0", 0);
    }
    /* Non-resonant argument (a=2, b=3): denominator never hits zero for n<=5. */
    assert_eval_eq(
        "Simplify[D[Integrate[Exp[2 x] Cosh[3 x]^3, x, Method -> \"CRCTable\"], x] "
        "- Exp[2 x] Cosh[3 x]^3]", "0", 0);
}

static void test_crctable_hyperbolic_argument_generality(void) {
    /* The single-function hyperbolic bases were generalised from bare x to
     * argument a x; without this every a != 1 reduction that bottomed out on a
     * base (e.g. Sech[2 x]^3 -> ... -> Integrate[Sech[2 x]]) failed to close. */
    const char* heads[] = {"Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"};
    char buf[256];
    for (size_t i = 0; i < sizeof(heads) / sizeof(heads[0]); i++) {
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[%s[2 x]^3, x, Method -> \"CRCTable\"], x] "
            "- %s[2 x]^3]", heads[i], heads[i]);
        assert_eval_eq(buf, "0", 0);
    }
}

static void test_crctable_mixed_tan_sec_families(void) {
    /* Tan^m Sec^n / Cot^m Csc^n and hyperbolic Tanh^m Sech^n / Coth^m Csch^n
     * (added 2026-07-16).  These are the canonical forms Mathilda folds the
     * Formula 307/308 quotients into (Cos^2/Sin^3 -> Cot^2 Csc, Sin^2/Cos^3 ->
     * Sec Tan^2), so the quotient rules never matched.  The n = 1 (single
     * Sec/Csc) case — including Sec Tan and Csc Cot, which the circular CRC
     * tables omit — is covered via an optional exponent.  Full 4x4 diff-back. */
    const char* fams[][2] = {
        {"Tan", "Sec"}, {"Cot", "Csc"}, {"Tanh", "Sech"}, {"Coth", "Csch"},
    };
    char buf[256];
    for (size_t f = 0; f < sizeof(fams) / sizeof(fams[0]); f++) {
        snprintf(buf, sizeof(buf),
            "Flatten[Table[Simplify[D[Integrate[%s[x]^m %s[x]^n, x, "
            "Method -> \"CRCTable\"], x] - %s[x]^m %s[x]^n], {m, 1, 4}, {n, 1, 4}]]",
            fams[f][0], fams[f][1], fams[f][0], fams[f][1]);
        assert_eval_eq(buf,
            "{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}", 0);
    }
    /* The quotient input forms (which canonicalise into the above) and Sec Tan. */
    assert_eval_eq(
        "Simplify[D[Integrate[Cos[x]^2/Sin[x]^3, x, Method -> \"CRCTable\"], x] "
        "- Cos[x]^2/Sin[x]^3]", "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Sinh[x]^2/Cosh[x]^3, x, Method -> \"CRCTable\"], x] "
        "- Sinh[x]^2/Cosh[x]^3]", "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Sec[x] Tan[x], x, Method -> \"CRCTable\"], x] "
        "- Sec[x] Tan[x]]", "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[Csc[2 x] Cot[2 x], x, Method -> \"CRCTable\"], x] "
        "- Csc[2 x] Cot[2 x]]", "0", 0);
}

static void test_crctable_polynomial_hyperbolic(void) {
    /* Polynomial x hyperbolic (added 2026-07-16): x^n Sinh/Cosh (generalised
     * from bare x to a x), x Sinh^m / x Cosh^m (Formula 381-386 analogues), and
     * x Csch^n / x Sech^n = x/Sinh^n, x/Cosh^n (Formula 410-413 analogues, keyed
     * on the canonical Csch/Sech heads).  All diff-back to the integrand.
     *
     * (Sinh[a x]/x^m -> SinhIntegral is intentionally NOT added: SinhIntegral /
     * CoshIntegral carry no derivative rule yet, so such results are neither
     * verifiable nor differentiable — a separate special-function task.) */
    char buf[256];
    for (int k = 1; k <= 4; k++) {
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[x^%d Sinh[2 x], x, Method -> \"CRCTable\"], x] "
            "- x^%d Sinh[2 x]]", k, k);
        assert_eval_eq(buf, "0", 0);
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[x^%d Cosh[3 x], x, Method -> \"CRCTable\"], x] "
            "- x^%d Cosh[3 x]]", k, k);
        assert_eval_eq(buf, "0", 0);
    }
    const char* powcases[] = {
        "x Sinh[a x]^2", "x^2 Sinh[a x]^2", "x Sinh[a x]^3",
        "x Cosh[a x]^2", "x^2 Cosh[a x]^2", "x Cosh[a x]^3",
    };
    for (size_t i = 0; i < sizeof(powcases) / sizeof(powcases[0]); i++) {
        snprintf(buf, sizeof(buf),
            "Simplify[D[Integrate[%s, x, Method -> \"CRCTable\"], x] - (%s)]",
            powcases[i], powcases[i]);
        assert_eval_eq(buf, "0", 0);
    }
    /* x/hyperbolic^n and x/trig^n (even n; keyed on canonical Csch/Sech/Csc/Sec). */
    const char* recips[] = {"Csch", "Sech", "Csc", "Sec"};
    for (size_t i = 0; i < sizeof(recips) / sizeof(recips[0]); i++) {
        snprintf(buf, sizeof(buf),
            "Flatten[Table[Simplify[D[Integrate[x %s[x]^n, x, Method -> "
            "\"CRCTable\"], x] - x %s[x]^n], {n, 2, 6, 2}]]", recips[i], recips[i]);
        assert_eval_eq(buf, "{0, 0, 0}", 0);
    }
    /* The reciprocal input forms that canonicalise into the above. */
    assert_eval_eq(
        "Simplify[D[Integrate[x/Sinh[x]^2, x, Method -> \"CRCTable\"], x] "
        "- x/Sinh[x]^2]", "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate[x/Cosh[2 x]^4, x, Method -> \"CRCTable\"], x] "
        "- x/Cosh[2 x]^4]", "0", 0);
}

static void test_impulse_machine_shift(void) {
    assert_eval_eq("Integrate[DiracDelta[x - 0.5], {x, 0, 1}]", "1", 0);
    assert_eval_eq("Integrate[DiracDelta[x - 1/2], {x, 0, 1}]", "1", 0);
    assert_eval_eq("Integrate[x DiracDelta[2 x - 1.0], {x, 0, 1}]", "0.25", 0);
    assert_eval_eq("Integrate[DiracDelta[x - 1.5], {x, 0, 1}]", "0", 0);
    assert_eval_eq("Integrate[DiracDelta[x^2 - 0.25], {x, 0, 1}]", "1.0", 0);
    assert_eval_eq("Integrate[Sin[t - x] DiracDelta[x - 2.5], {x, 0, t}, Assumptions -> t > 0]",
                   "HeavisideTheta[-2.5 + t] Sin[-2.5 + t]", 0);
}

/* Linearity distributes a product over a sum factor (try_linearity).  Integrate
 * is linear, so c (g + h) integrates term-by-term; without this the un-distributed
 * product Times[E^{-9x}, Plus[...]] of exponentials took the exponential-
 * substitution path and returned a slow, branch-WRONG antiderivative — a spurious
 * (-1)^(1/d) factor for symbolic/funcapp coefficients (reported 2026-09-09:
 * Integrate[E^(-9x)(a E^(2x) - b E^(2x)), x] -> -(1/7(a-b))/(E^(2x))^(7/2)).  All
 * cases must diff-back to the integrand. */
static void test_linearity_distributes_product(void) {
    /* the reported case: symbolic coefficients */
    assert_eval_eq(
        "Simplify[D[Integrate[E^(-9 x) (a E^(2 x) - b E^(2 x)), x], x] "
        "- E^(-9 x) (a E^(2 x) - b E^(2 x))]", "0", 0);
    /* funcapp coefficients: the branch-WRONG (-1)^(1/9) case */
    assert_eval_eq(
        "Simplify[D[Integrate[E^(-9 x) (f[1] E^(2 x) - f[2] E^(2 x)), x], x] "
        "- E^(-9 x) (f[1] E^(2 x) - f[2] E^(2 x))]", "0", 0);
    /* anti-overfit: a different exponent spread and a three-term sum */
    assert_eval_eq(
        "Simplify[D[Integrate[E^(-5 x) (a E^(x) + b E^(3 x) - E^(4 x)), x], x] "
        "- E^(-5 x) (a E^(x) + b E^(3 x) - E^(4 x))]", "0", 0);
}

/* A step factor with a linear argument integrates to the CONTINUOUS
 * antiderivative (G(x) - G(x0)) UnitStep[...] -- also for a symbolic breakpoint,
 * which no other stage handles -- and an impulse sifts to g(x0)/|c|
 * HeavisideTheta[x - x0].  Forms match the reference system's. */
static void test_step_and_impulse_indefinite(void) {
    assert_eval_eq("Integrate[UnitStep[x], x]", "x UnitStep[x]", 0);
    assert_eval_eq("Integrate[E^s UnitStep[s - a], s]", "(-E^a + E^s) UnitStep[-a + s]", 0);
    assert_eval_eq("Integrate[E^x UnitStep[x - 2], x]", "(-E^2 + E^x) UnitStep[-2 + x]", 0);
    assert_eval_eq("Integrate[HeavisideTheta[x - a] Sin[x], x]",
                   "(Cos[a] - Cos[x]) HeavisideTheta[-a + x]", 0);
    /* decreasing step (negative slope): still continuous across x0 */
    assert_eval_eq("Integrate[x UnitStep[a - x], x]", "(-1/2 a^2 + 1/2 x^2) UnitStep[a - x]", 0);
    assert_eval_eq("Integrate[x UnitStep[2 x - a], x]", "(-1/8 a^2 + 1/2 x^2) UnitStep[-a + 2 x]", 0);
    /* nested steps recurse */
    assert_eval_eq("Integrate[UnitStep[x - a] UnitStep[x - b], x]",
                   "UnitStep[-a + x] (-(a - b) UnitStep[a - b] + (-b + x) UnitStep[-b + x])", 0);
    /* impulses */
    assert_eval_eq("Integrate[E^s DiracDelta[s - a], s]", "E^a HeavisideTheta[-a + s]", 0);
    assert_eval_eq("Integrate[x DiracDelta[3 - x], x]", "3 HeavisideTheta[-3 + x]", 0);
    assert_eval_eq("Integrate[Cos[x] DiracDelta[2 x - a], x]",
                   "1/2 Cos[1/2 a] HeavisideTheta[-1/2 a + x]", 0);
    /* a pulse (sum of steps) factor expands and closes term by term */
    assert_eval_eq("Integrate[x (UnitStep[x - 1] - UnitStep[x - 2]), x]",
                   "(2 - 1/2 x^2) UnitStep[-2 + x] + (-1/2 + 1/2 x^2) UnitStep[-1 + x]", 0);
    /* declines: symbolic slope, product of impulses, singular at the breakpoint */
    assert_eval_eq("Head[Integrate[x UnitStep[b x - a], x]]", "Integrate", 0);
    assert_eval_eq("Head[Integrate[DiracDelta[x - a] DiracDelta[x - b], x]]", "Integrate", 0);
    assert_eval_eq("Head[Integrate[UnitStep[x]/x, x]]", "Integrate", 0);
}

/* An x-free constant multiple integrates as c Integrate[g, x], whatever its
 * shape.  Integrate[(-1)^(3/4) Sqrt[Pi]/(Sqrt[2] Sqrt[a]) Cos[x] Sin[x] Cosh[a x], x]
 * took ~4.7 s and returned unevaluated with a FALSE Integrate::nonelem: the
 * base-field Risch DE took PolynomialGCD[1, Sqrt[2] Sqrt[a]], which came back
 * unevaluated (two generalized-variable radicals), computed with the unevaluated
 * head as a polynomial, and read the garbage as a "no solution" certificate.
 * Fixed three ways, each pinned here: PolynomialGCD abstracts generalized
 * variables; a Risch certificate reached through an unevaluated polynomial
 * primitive is demoted to undecided; and the cascade splits a non-rational
 * x-free factor off before any stage sees it.  Every answer must diff back. */
/* CRC Formula 493, Int x^m Log[x + Sqrt[x^2 + a]], divides by m + 1: at m = -1 it
 * returned Indeterminate (the integral is not elementary; 260 two-rand-20). */
static void test_crctable_formula493_m_minus_one(void) {
    assert_eval_eq("FreeQ[Integrate[Log[x + Sqrt[1 + x^2]]/x, x, Method -> \"CRCTable\"], Indeterminate]", "True", 0);
    assert_eval_eq("Head[Quiet[Integrate[((1 + x^2) Log[x + Sqrt[1 + x^2]])/x, x]]]", "Integrate", 0);
    assert_eval_eq("Simplify[D[Integrate[x^2 Log[x + Sqrt[1 + x^2]], x, Method -> \"CRCTable\"], x] - x^2 Log[x + Sqrt[1 + x^2]]]", "0", 0);
}

static void test_constant_factor_split(void) {
    const char* cases[] = {
        "(-1)^(3/4) Sqrt[Pi]/(Sqrt[2] Sqrt[a]) Cos[x] Sin[x] Cosh[a x]",
        "-(I (-1)^(3/4) Sqrt[Pi] Cos[x] Sin[x] Sinh[a x])/(Sqrt[2] Sqrt[a])",
        "(-1)^(3/4)/Sqrt[2] Sin[x]",
        "Sqrt[a] Sqrt[b] Log[c] x E^x",
        "(-1)^(1/3) Sqrt[a] Sqrt[b] E^(a x) Cos[x]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
            "With[{f = %s}, With[{r = Check[Integrate[f, x], $Failed]}, "
            "r =!= $Failed && FreeQ[r, Integrate] && "
            "Chop[N[(D[r, x] - f) /. {a -> 7/10, b -> 3/5, c -> 2, x -> 13/10}]] === 0]]",
            cases[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* fast: the repro was ~4.7 s before the fix, ~0.03 s after */
    double t = elapsed_seconds(
        "Integrate[(-1)^(3/4) Sqrt[Pi]/(Sqrt[2] Sqrt[b] Sqrt[a]) Cos[x] Sin[x] Cosh[a x], x]");
    ASSERT(t < 2.0);
    /* the layout of a split constant over a sum is unchanged (distributed) */
    assert_eval_eq("Integrate[a x Sin[x], x]", "-a x Cos[x] + a Sin[x]", 0);
    /* the decision procedure no longer certifies it non-elementary */
    assert_eval_eq("Risch`ElementaryIntegralQ["
                   "(-1)^(3/4) Sqrt[Pi]/(Sqrt[2] Sqrt[a]) Cos[x] Sin[x] Cosh[a x], x]",
                   "True", 0);
    /* PolynomialGCD over generalized variables (formerly unevaluated) */
    assert_eval_eq("PolynomialGCD[1, Sqrt[2] Sqrt[a]]", "1", 0);
    assert_eval_eq("PolynomialGCD[1, Sqrt[a] Log[b]]", "1", 0);
    assert_eval_eq("PolynomialGCD[Sqrt[2] Sqrt[a] x, Sqrt[2] Sqrt[a] x^2]", "Sqrt[a] x", 0);  /* Sqrt[2] is a unit */
    assert_eval_eq("PolynomialGCD[1 + x, Sqrt[a] Sqrt[b] (1 + x)]", "1 + x", 0);
}


/* A pinned method stays inside its own algorithm: Integrate[f, x, Method ->
 * "X"] for Trager, Bertrand, Bronstein, GeneralisedGoursat and Roach never
 * hands a sub-problem to the Automatic cascade.  Integrate`PinnedCascadeCount[]
 * counts Automatic Integrate frames entered while a pinned method runs; every
 * case below made one or two before (a rational part, Bronstein's kernel
 * substitutions, Roach's integration by parts) and makes none now, with the
 * same answers. */
static void run_src(const char* src) {
    Expr* p = parse_expression(src);
    Expr* r = evaluate(p);
    expr_free(p);
    if (r) expr_free(r);
}

/* `call` answers (an antiderivative of Integrate`pcF, checked by PossibleZeroQ
 * on its derivative) without entering the Automatic cascade. */
static void pinned_case(const char* call) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{c0 = Integrate`PinnedCascadeCount[], r}, r = %s; "
             "{FreeQ[r, Integrate] && PossibleZeroQ[D[r, x] - Integrate`pcF], "
             "Integrate`PinnedCascadeCount[] - c0}]", call);
    assert_eval_eq(buf, "{True, 0}", 0);
}

static void test_pinned_method_stays_in_method(void) {
    assert_eval_eq("Integrate`PinnedMethodQ[]", "False", 0);
    /* the integrand rides in Integrate`pcF so the check differentiates it */
    run_src("Integrate`pcF = x/Sqrt[x^4 + 1] + 1/(x^2 + 1)");
    pinned_case("Integrate[Integrate`pcF, x, Method -> \"Trager\"]");
    run_src("Integrate`pcF = 1/(x^3 + 1)");
    pinned_case("Integrate[Integrate`pcF, x, Method -> \"Trager\"]");
    run_src("Integrate`pcF = 1/(x^2 + 1) + D[(x^3 + 3 x)/Sqrt[x^5 + 1], x]");
    pinned_case("Integrate[Integrate`pcF, x, Method -> \"Bertrand\"]");
    run_src("Integrate`pcF = Sqrt[1 + Log[x]]/x");
    pinned_case("Integrate[Integrate`pcF, x, Method -> \"Bronstein\"]");
    run_src("Integrate`pcF = E^x Sqrt[1 + E^x]");
    pinned_case("Integrate[Integrate`pcF, x, Method -> \"Bronstein\"]");
    run_src("Integrate`pcF = Sec[x]^2 Sqrt[Tan[x]]");
    pinned_case("Integrate[Integrate`pcF, x, Method -> \"Bronstein\"]");
    run_src("Integrate`pcF = (x^4 + 1)/Sqrt[x^3 - 1] + x/(x^2 + 1)");
    /* a partial answer: the remainder is certified non-elementary and kept
     * Inactive, never handed to the cascade */
    assert_eval_eq("Module[{c0 = Integrate`PinnedCascadeCount[], r}, "
                   "r = Integrate[Integrate`pcF, x, Method -> \"GeneralisedGoursat\"]; "
                   "{!FreeQ[r, Inactive[Integrate]], Integrate`PinnedCascadeCount[] - c0}]",
                   "{True, 0}", 0);
    /* Roach's definite integration by parts now finds v by Roach's own
     * indefinite method; this one stays unevaluated as before */
    assert_eval_eq("Module[{c0 = Integrate`PinnedCascadeCount[]}, "
                   "Integrate[ArcTan[x]/x^2, {x, 1, Infinity}, Method -> \"Roach\"]; "
                   "Integrate`PinnedCascadeCount[] - c0]", "0", 0);
    /* Automatic is untouched, and a pinned method's own Automatic recursion
     * (DerivativeDivides integrating its substituted integrand) is counted */
    assert_eval_eq("Module[{c0 = Integrate`PinnedCascadeCount[]}, "
                   "Integrate[x/Sqrt[x^4 + 1] + 1/(x^2 + 1), x]; "
                   "Integrate`PinnedCascadeCount[] - c0]", "0", 0);
    assert_eval_eq("Module[{c0 = Integrate`PinnedCascadeCount[]}, "
                   "Integrate[2 x Cos[x^2], x, Method -> \"DerivativeDivides\"]; "
                   "Integrate`PinnedCascadeCount[] - c0 > 0]", "True", 0);
    /* the flag does not outlive the call, nor a TimeConstrained timeout */
    assert_eval_eq("Integrate`PinnedMethodQ[]", "False", 0);
    run_src("TimeConstrained[Integrate[Sqrt[x^7 + x + 1] Log[x]^3, x, Method -> \"Bronstein\"], 0.05]");
    assert_eval_eq("Integrate`PinnedMethodQ[]", "False", 0);
}

/* Issue #191: N of an Integrate the evaluator has settled (left unevaluated:
 * no closed form, and no numerical value with a symbolic limit) numericalises
 * its arguments and does not run the integrator again.  Before, it re-ran the
 * whole cascade on the numericalised integrand -- E^Cos[K] as
 * 2.718281828459045^Cos[K], which Integrate rationalises into a different and
 * much harder problem: 69 s, to return the call unchanged. */
static void test_n_settled_integral_not_reintegrated(void) {
    /* structural: an UpValue counts the evaluations of the Integrate call;
     * N adds none (it added one before the fix: {1, 2}) */
    run_src("Integrate`n191c = 0; "
            "Integrate`n191g /: Integrate[Integrate`n191g[x_], {x_, a_, b_}] := "
            "(Integrate`n191c++; Null /; False)");
    assert_eval_eq("{Integrate`n191c = 0; Integrate[Integrate`n191g[x], {x, 0, t}]; Integrate`n191c, "
                   "Integrate`n191c = 0; N[Integrate[Integrate`n191g[x], {x, 0, t}]]; Integrate`n191c}",
                   "{1, 1}", 0);
    /* the issue's inputs: the same result as before, in a fraction of the time
     * (0.4-1 s measured; 69 s and 10.7 s before) */
    assert_eval_eq("MatchQ[TimeConstrained[N[Integrate[E^Cos[K] - 1/2, {K, 0, t}]], 15, $Aborted], "
                   "HoldPattern[Integrate[-0.5 + b_Real^Cos[K], {K, 0.0, t}]] /; b == N[E]]", "True", 0);
    assert_eval_eq("MatchQ[TimeConstrained[N[Integrate[Exp[Cos[x]], {x, 0, t}]], 15, $Aborted], "
                   "HoldPattern[Integrate[b_Real^Cos[x], {x, 0.0, t}]] /; b == N[E]]", "True", 0);
    /* the numericalised integral still evaluates once its limit is a number */
    assert_eval_eq("Abs[N[N[Integrate[Exp[Cos[x]], {x, 0, t}]] /. t -> 1] - "
                   "NIntegrate[Exp[Cos[x]], {x, 0, 1}]] < 10^-8", "True", 0);
    /* an Integrate the evaluator never tried (held) carries no certificate */
    assert_eval_eq("ReleaseHold[N[Hold[Integrate[x, {x, 0, t}]]]] === t^2/2", "True", 0);
    /* the exact-form fail-memo is looked up, never recorded, by the inexact
     * path: an inexact failure must not decide a later exact call */
    assert_eval_eq("(Integrate[2.0^x, x]; Integrate[2^x, x]) === 2^x/Log[2]", "True", 0);
    assert_eval_eq("MatchQ[Quiet[{Integrate[-1/2 + E^Cos[x], x], Integrate[-0.5 + E^Cos[x], x]}], "
                   "HoldPattern[{Integrate[-1/2 + E^Cos[x], x], Integrate[-0.5 + E^Cos[x], x]}]]", "True", 0);
}

/* A non-elementary integral carrying an option the Method parser does not
 * own (GenerateConditions, PrincipalValue, Assumptions) ends with its own
 * Integrate::nonelem and nothing else.  GenerateConditions is stripped and the
 * call evaluated without it; when that declined, the original call (option
 * included) used to fall through to the Method parser, which took
 * GenerateConditions -> v for a bad Method value and emitted a spurious
 * Integrate::method -- so Check[..., {Integrate::method}] fired.  The declined
 * stripped call is now the whole attempt: the cascade is not run again. */
/* The package-backed method symbols (v0.7402): each runs its stage alone and
 * agrees with the pinned Method, and a decline leaves it unevaluated. */
/* Definite-integration review 2026-12-30, campaign F5: the dispatcher's
 * messages, options and assumptions. */
static void test_defint_review_f5(void) {
    /* W9: a declined stage's warnings do not stand beside the answer, so
     * Check[] takes the value branch */
    assert_eval_eq("Check[Integrate[Sech[x]^2, {x, -Infinity, Infinity}], \"FAILED\"]", "2", 0);
    /* 2 Log[1 + Sqrt[2]], in whichever spelling the inner stage leaves */
    assert_eval_eq("With[{v = Check[Integrate[1/Sqrt[x^2 + y^2], {x, 0, 1}, {y, 0, 1}], \"FAILED\"]},"
                   " FreeQ[v, Integrate] && Abs[N[v - 2 Log[1 + Sqrt[2]], 30]] < 10^-25]", "True", 0);
    assert_eval_eq("Check[Integrate[(1 - x^a)/(1 - x), {x, 0, 1}, Assumptions -> a > -1], \"FAILED\"]",
                   "EulerGamma + PolyGamma[0, 1 + a]", 0);
    /* a declined call keeps its own Integrate::idiv, and only that */
    assert_eval_eq("Check[Integrate[E^(I x), {x, 0, Infinity}], \"msg\", {Greater::nord}]",
                   "Integrate[E^(I x), {x, 0, Infinity}]", 0);
    assert_eval_eq("Check[Integrate[1/x, {x, -1, 1}], \"msg\", {Integrate::idiv}]", "\"msg\"", 0);
    assert_eval_eq("Quiet[Check[Integrate[1/x, {x, -1, 1}], \"msg\"]]", "\"msg\"", 0);
    assert_eval_eq("Check[Quiet[Integrate[1/x, {x, -1, 1}]]; \"ok\", \"msg\"]", "\"ok\"", 0);
    /* W10: an assumption on the bound variable is about another symbol */
    assert_eval_eq("Integrate[Abs[x], {x, -1, 1}, Assumptions -> x > 0]", "1", 0);
    assert_eval_eq("Integrate[Sign[x], {x, -1, 2}, Assumptions -> x < 0]", "1", 0);
    assert_eval_eq("Assuming[x > 0, Integrate[Abs[x], {x, -1, 1}]]", "1", 0);
    assert_eval_eq("Block[{$Assumptions = x < 0}, Integrate[Sqrt[x^2], {x, -2, 1}]]", "5/2", 0);
    assert_eval_eq("Integrate[x^p, {x, 0, 1}, Assumptions -> x > 0 && p > -1]", "1/(1 + p)", 0);
    /* the option loop: optx / nonopt / method, each unevaluated */
    assert_eval_eq("Check[Integrate[x, {x, 0, 1}, Foo -> 1], \"msg\", {Integrate::optx}]", "\"msg\"", 0);
    assert_eval_eq("Quiet[Integrate[x, {x, 0, 1}, Foo -> 1]]", "Integrate[x, {x, 0, 1}, Foo -> 1]", 0);
    assert_eval_eq("Check[Integrate[x, x, Foo -> 1], \"msg\", {Integrate::optx}]", "\"msg\"", 0);
    assert_eval_eq("Check[Integrate[x, {x, 0, 1}, 5], \"msg\", {Integrate::nonopt}]", "\"msg\"", 0);
    assert_eval_eq("Check[Integrate[x, {x, 0, 1}, Method -> \"Foo\"], \"msg\", {Integrate::method}]",
                   "\"msg\"", 0);
    assert_eval_eq("Integrate[x, {x, 0, 1}, GeneratedParameters -> C]", "1/2", 0);
    assert_eval_eq("Options[Integrate]",
                   "{Assumptions :> $Assumptions, GenerateConditions -> Automatic, "
                   "GeneratedParameters -> None, PrincipalValue -> False, Method -> Automatic, "
                   "TimeConstraint -> 3}", 0);
    /* contradictory assumptions: Integrate::cas (::fas for False), unevaluated */
    assert_eval_eq("Quiet[Integrate[E^(-a x), {x, 0, Infinity}, Assumptions -> a > 0 && a < 0]]",
                   "Integrate[E^(-a x), {x, 0, Infinity}, Assumptions -> a > 0 && a < 0]", 0);
    assert_eval_eq("Check[Integrate[x^p, {x, 0, 1}, Assumptions -> p > 1 && p < 0], \"msg\", "
                   "{Integrate::cas}]", "\"msg\"", 0);
    assert_eval_eq("Check[Assuming[a > 1 && a < 0, Integrate[E^(-a x), {x, 0, Infinity}]], \"msg\", "
                   "{Integrate::cas}]", "\"msg\"", 0);
    assert_eval_eq("Check[Integrate[E^(-a x), {x, 0, Infinity}, Assumptions -> False], \"msg\", "
                   "{Integrate::fas}]", "\"msg\"", 0);
    assert_eval_eq("Integrate[E^(-a x), {x, 0, Infinity}, Assumptions -> a > 0]", "1/a", 0);
    /* an assumption no longer loses the assumption-free answer (E236) */
    assert_eval_eq("Integrate[Sqrt[x], {x, 0, b}, Assumptions -> b < 0]", "(-2/3*I) (-b)^(3/2)", 0);
    /* a limit that is no number (I27, I28): never Integrate::idiv */
    assert_eval_eq("Integrate[x, {x, 0, Indeterminate}]", "Indeterminate", 0);
    assert_eval_eq("Check[Integrate[1/(1 + x^2), {x, 0, ComplexInfinity}], \"msg\"]",
                   "Integrate[1/(1 + x^2), {x, 0, ComplexInfinity}]", 0);
    /* regions (F24, F25, F26) */
    assert_eval_eq("Integrate[1, {x, y} \\[Element] ImplicitRegion[x^2 + y^2 <= 1, {x, y}]]", "Pi", 0);
    assert_eval_eq("Integrate[1, {x, y} \\[Element] Disk[]]", "Pi", 0);
    assert_eval_eq("Integrate[x y, {x, y} \\[Element] Rectangle[{0, 0}, {1, 2}]]", "1", 0);
    assert_eval_eq("Integrate[x^2 + y^2, {x, y} \\[Element] Disk[{0, 0}, 2]]", "8 Pi", 0);
    assert_eval_eq("Integrate[f[x], {x, y} \\[Element] Disk[]]",
                   "Integrate[f[x], Element[{x, y}, Disk[]]]", 0);
}

/* Issue #280: on a real range Re / Im / Conjugate / Arg / Abs / Sign of the
 * variable are refined under the range fact; a complex line is left alone. */
static void test_real_range_refine(void) {
    assert_eval_eq("Integrate[E^(2 Re[y]), {y, 0, 5}]", "-1/2 + 1/2 E^10", 0);
    assert_eval_eq("Integrate[Re[y], {y, 0, 5}]", "25/2", 0);
    assert_eval_eq("Integrate[Sin[Re[y]] + Im[y] + Conjugate[y]^2 + Abs[y], {y, -1, 5}]",
                   "55 + 2 Sin[2] Sin[3]", 0);
    assert_eval_eq("Integrate[E^(2 Re[y]), {y, 0, t}, Assumptions -> t > 0]", "-1/2 + 1/2 E^(2 t)", 0);
    assert_eval_eq("Integrate[Arg[y], {y, -2, -1}]", "Pi", 0);
    assert_eval_eq("Head[Integrate[E^(2 Re[y]), {y, 0, I}]]", "Integrate", 0);
}

static void test_package_method_symbols(void) {
    assert_eval_eq("Integrate`PolyLogLadder[Log[1 + x]/x, x] === "
                   "Integrate[Log[1 + x]/x, x, Method -> \"PolyLogLadder\"]", "True", 0);
    assert_eval_eq("Integrate`Holonomic[x BesselJ[0, x], x]", "x BesselJ[1, x]", 0);
    assert_eval_eq("Integrate`BesselHypergeometric[BesselJ[0, x]^2, x]",
                   "x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2]", 0);
    assert_eval_eq("Integrate`MeijerConvolution[Exp[-x] BesselJ[0, x], {x, 0, Infinity}]",
                   "1/Sqrt[2]", 0);
    assert_eval_eq("Integrate`MeijerConvolution[BesselK[0, x] Cos[b x], {x, 0, Infinity}, "
                   "Assumptions -> b > 0]", "Pi/(2 Sqrt[1 + b^2])", 0);
    assert_eval_eq("Integrate`Roach[BesselJ[0, x] Exp[-x], {x, 0, Infinity}]", "1/Sqrt[2]", 0);
    assert_eval_eq("Integrate`Roach[x^2 BesselJ[0, x], x] === "
                   "Integrate[x^2 BesselJ[0, x], x, Method -> \"Roach\"]", "True", 0);
    assert_eval_eq("Integrate`GRTable[x Exp[x], x]", "E^x (-1 + x)", 0);
    assert_eval_eq("Integrate`GRTable[Log[x]/(1 + x^2), {x, 0, Infinity}]", "0", 0);
    /* declines: unevaluated, under the method's own head */
    assert_eval_eq("Head[Integrate`Holonomic[Exp[x^2], x]]", "Integrate`Holonomic", 0);
    assert_eval_eq("Head[Integrate`MeijerConvolution[Exp[-x] BesselJ[0, x], {x, 0, 1}]]",
                   "Integrate`MeijerConvolution", 0);
    assert_eval_eq("Head[Integrate`Roach[f, {x, 0}]]", "Integrate`Roach", 0);
}

/* Every Method name Integrate accepts is documented: it appears in
 * Integrate::usage, and each method (a name with its aliases, one
 * `if ... return METHOD_*;` of method_from_string) has an Integrate`<Name>
 * symbol with a usage string.  Read from the source, so a method added later
 * without its documentation fails here (18 were missing at v0.7401). */
static void test_every_method_documented(void) {
    const char* paths[] = { "../../src/calculus/integrate.c", "../src/calculus/integrate.c",
                            "src/calculus/integrate.c", NULL };
    FILE* fp = NULL;
    for (int i = 0; paths[i] && !fp; i++) fp = fopen(paths[i], "rb");
    ASSERT(fp != NULL);
    fseek(fp, 0, SEEK_END);
    long len = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char* src = malloc((size_t)len + 1);
    ASSERT(src != NULL && fread(src, 1, (size_t)len, fp) == (size_t)len);
    src[len] = '\0';
    fclose(fp);
    char* p = strstr(src, "static IntegrateMethod method_from_string(");
    ASSERT(p != NULL);
    char* end = strstr(p, "\n}\n");
    ASSERT(end != NULL);
    *end = '\0';
    int methods = 0, names = 0;
    char group[1024];
    group[0] = '\0';
    for (char* q = p; *q; ) {
        char* sc = strstr(q, "strcmp(s, \"");
        char* rt = strstr(q, "return METHOD_");
        if (sc && (!rt || sc < rt)) {
            /* a name of the current group */
            char* nm = sc + strlen("strcmp(s, \"");
            char* ne = strchr(nm, '"');
            ASSERT(ne != NULL);
            char name[128];
            size_t n = (size_t)(ne - nm);
            ASSERT(n < sizeof name);
            memcpy(name, nm, n); name[n] = '\0';
            char in[512];
            snprintf(in, sizeof in, "StringContainsQ[Integrate::usage, \"\\\"%s\\\"\"]", name);
            if (strcmp(name, "Automatic") != 0) assert_eval_eq(in, "True", 0);
            if (strlen(group) + n + 8 < sizeof group) {
                strcat(group, group[0] ? ", \"" : "\"");
                strcat(group, name);
                strcat(group, "\"");
            }
            names++;
            q = ne + 1;
        } else if (rt) {
            /* the group closes: one of its names has a documented symbol */
            if (group[0] && strstr(group, "\"Automatic\"") == NULL) {
                char in[1536];
                snprintf(in, sizeof in,
                         "AnyTrue[{%s}, MemberQ[Names[\"Integrate`*\"], \"Integrate`\" <> #] && "
                         "StringQ[ToExpression[\"Integrate`\" <> # <> \"::usage\"]] &]", group);
                assert_eval_eq(in, "True", 0);
            }
            if (group[0]) methods++;
            group[0] = '\0';
            q = rt + strlen("return METHOD_");
        } else {
            break;
        }
    }
    free(src);
    printf("  %d Method names (%d methods) documented\n", names, methods);
    ASSERT(methods >= 40);
}

static void test_extra_options_no_spurious_method_message(void) {
    static const char* const calls[] = {
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\", GenerateConditions -> False]",
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\", GenerateConditions -> True]",
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> {\"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"}, "
            "GenerateConditions -> False]",
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\", Assumptions -> x > 0]",
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\", PrincipalValue -> True]",
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\", PrincipalValue -> True, "
            "GenerateConditions -> False, Assumptions -> a > 0]" };
    char in[640];
    for (size_t i = 0; i < sizeof(calls) / sizeof(calls[0]); i++) {
        /* Integrate::method does not fire, and the call stays as written */
        snprintf(in, sizeof in, "With[{r = Check[%s, \"msg\", {Integrate::method}]}, "
                 "Head[r] === Integrate && Length[r] >= 3]", calls[i]);
        assert_eval_eq(in, "True", 0);
        /* the only message is the certificate (Integrate::nonelem) */
        snprintf(in, sizeof in, "Check[Quiet[%s, {Integrate::nonelem}]; \"ok\", \"msg\"]", calls[i]);
        assert_eval_eq(in, "\"ok\"", 0);
    }
    /* an elementary answer: no message at all */
    assert_eval_eq("Check[Integrate[x^2, x, GenerateConditions -> True, PrincipalValue -> False], \"msg\"]",
                   "1/3 x^3", 0);
    /* a genuinely bad Method value is still reported */
    assert_eval_eq("Check[Integrate[x, x, Method -> \"Bogus\", GenerateConditions -> False], \"msg\", "
                   "{Integrate::method}]", "\"msg\"", 0);
}

void test_integrate_dispatch(void) {
    symtab_init();
    core_init();

    TEST(test_cascade_rational);
    TEST(test_cascade_risch);
    TEST(test_method_strict_rational);
    TEST(test_method_invalid);
    TEST(test_crctable_termination);
    TEST(test_crctable_reciprocal_sqrt_branch);
    TEST(test_crctable_negative_components);
    TEST(test_crctable_recursion_bound);
    TEST(test_crctable_secant_cosecant_powers);
    TEST(test_crctable_trig_power_family);
    TEST(test_crctable_hyperbolic_products);
    TEST(test_crctable_reciprocal_head_products);
    TEST(test_crctable_exp_hyperbolic);
    TEST(test_crctable_hyperbolic_argument_generality);
    TEST(test_crctable_mixed_tan_sec_families);
    TEST(test_crctable_polynomial_hyperbolic);
    TEST(test_arctanh_real_branch);
    TEST(test_root_kernel_keeps_radicals);
    TEST(test_linearity_distributes_product);
    TEST(test_impulse_machine_shift);
    TEST(test_step_and_impulse_indefinite);
    TEST(test_definite_only_methods_on_indefinite);
    TEST(test_exp_log_recombination);
    TEST(test_like_kernels_merged);
    TEST(test_constant_factor_split);
    TEST(test_crctable_formula493_m_minus_one);
    TEST(test_pinned_method_stays_in_method);
    TEST(test_n_settled_integral_not_reintegrated);
    TEST(test_extra_options_no_spurious_method_message);
    TEST(test_package_method_symbols);
    TEST(test_real_range_refine);
    TEST(test_defint_review_f5);
    TEST(test_every_method_documented);

    printf("All Integrate dispatch tests passed!\n");
}

int main(void) {
    test_integrate_dispatch();
    return 0;
}
