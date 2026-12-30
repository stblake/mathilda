/* test_integrate_branch_jumps.c -- definite integrals of algebraic functions
 * across branch points of the integrand (TRAGER_ADVERSARIAL_R4 R4-B04).
 *
 * At a branch point p of f (a real zero or pole of a radicand) the principal
 * branches of f's radicals change: Sqrt[x] Sqrt[x - 1] is real on (-3, 0),
 * imaginary on (0, 1) and real on (1, 3).  The antiderivative F is one on each
 * piece, but its terms can jump at p, so the integral is the sum over the
 * pieces of F(p_{i+1}-) - F(p_i+), complex parts included.  The Newton-Leibniz
 * driver (src/calculus/integrate_newton_leibniz.c) takes the jumps at the
 * branch points out of F(b) - F(a) with exact one-sided values
 * (nl_side_value), and the jumps elsewhere with the exact per-term values of
 * nl_jump_corrected, for every method; its NIntegrate cross-check is split at
 * the branch points.
 *
 * Each value is asserted against NIntegrate at 32 digits, split at the branch
 * points, to 10^-12, and must be an exact closed form. */
#include "trager_test_utils.h"

/* Integrate[f, {x, a, b}(, Method -> m)] is an exact value equal to
 * NIntegrate[f, {x, a, pts..., b}] within 10^-12 (pts = the interior branch
 * points, written into `spec` as "a, p1, ..., b"). */
static void def_ok(const char* f, const char* a, const char* b, const char* spec,
                   const char* m, const char* file, int line) {
    char opt[64] = "";
    if (m) snprintf(opt, sizeof opt, ", Method -> \"%s\"", m);
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{v = Integrate[%s, {x, %s, %s}%s], n},"
             " n = NIntegrate[%s, {x, %s}, WorkingPrecision -> 32, PrecisionGoal -> 20,"
             "   MaxRecursion -> 30];"
             " FreeQ[v, Integrate] && FreeQ[v, _Real] && NumberQ[N[v, 32]] &&"
             " Abs[N[v, 32] - n] < 10^-12]",
             f, a, b, opt, f, spec);
    tr_eq(buf, "True", file, line);
}
#define DEF_OK(f, a, b, spec) def_ok((f), (a), (b), (spec), NULL, __FILE__, __LINE__)
#define DEF_OK_M(f, a, b, spec, m) def_ok((f), (a), (b), (spec), (m), __FILE__, __LINE__)

int main(void) {
    tr_init();

    /* The cuts of the special functions (review 2026-12-30, W1): an
     * antiderivative in Ei, ArcSin, ArcSinh, a fractional power or PolyLog of a
     * complex argument crosses that function's cut inside the range, and is
     * taken there by its exact one-sided values. */
    DEF_OK("E^(-I x)/(x - I)", "-1", "2", "-1, 0, 2");
    DEF_OK("E^x/(x - I)", "-1", "1", "-1, 0, 1");
    DEF_OK("E^(-2 I x)/(x + I/2)", "-4", "1", "-4, 0, 1");
    DEF_OK("1/Sqrt[1 - (x + I)^2]", "-2", "2", "-2, 0, 2");
    DEF_OK("1/Sqrt[(x + 2 I)^2 + 1]", "-3", "3", "-3, 0, 3");
    DEF_OK("(x + I)^(1/3)", "-2", "2", "-2, 0, 2");
    DEF_OK("Log[2 - x + I/4]/(x - 3/2 - I/4)", "0", "3", "0, 2, 3");

    /* (a) f complex on (0, 1), real elsewhere; F jumps at both branch points
     * (2 I Pi at 0 from its ArcTanh, Sqrt[-1/2 + 1/Sqrt[2]] Pi at 1 from its
     * ArcTan, an ArcTan argument through -I Infinity on the cut) and at
     * x = Sqrt[2] - 1 inside (0, 1) (an ArcTanh argument through infinity).
     * -1.10646478048673713... + 0.31002528589649336... I */
    DEF_OK("Sqrt[x] Sqrt[x - 1]/(x^2 + 1)", "-3", "3", "-3, 0, 1, 3");
    TR_TRUE("Abs[N[Integrate[Sqrt[x] Sqrt[x - 1]/(x^2 + 1), {x, -3, 3}]] - "
            "(-1.1064647804867371 + 0.3100252858964934 I)] < 10^-12");

    /* (b) f complex on (-1, 0) and real on (0, 1), an integrable 1/Sqrt[x]
     * singularity at 0 and a branch point at the endpoint -1.  F(b) - F(a+)
     * was right; the cross-check refused it because NIntegrate over [-1, 1]
     * unsplit is accurate to 1% only. 0.98591097482699... + 0.92015118451061... I */
    DEF_OK("Sqrt[1 + 1/x]/(x + 2)", "-1", "1", "-1, 0, 1");

    /* (c) pinned Trager: the one-sided Limit at the branch point -1 (from
     * above) ran past 60 s; the one-sided values are now taken node by node.
     * -0.24645048028046102... - 1.30452699699830880... I */
    DEF_OK_M("Sqrt[x - Sqrt[x^2 - 1]]/x", "-3", "-1/2", "-3, -1, -1/2", "Trager");

    /* (d) pinned Trager: a jump of 3 (x - Sqrt[x^2 - 1])^(1/3) at the branch
     * point -1 (its radicand reaches the cut from below on one side, on it on
     * the other) is algebraic, not c Pi k, so the numeric jump scan refused it;
     * -1 is now a branch point whose jump is exact.
     * -1.55270940716682230... - 1.36115910452133850... I */
    DEF_OK_M("(x - Sqrt[x^2 - 1])^(1/3)/x", "-4", "-1/2", "-4, -1, -1/2", "Trager");

    /* (c) and (d) under Automatic, which answered before */
    DEF_OK("Sqrt[x - Sqrt[x^2 - 1]]/x", "-3", "-1/2", "-3, -1, -1/2");
    DEF_OK("(x - Sqrt[x^2 - 1])^(1/3)/x", "-4", "-1/2", "-4, -1, -1/2");

    /* fixed before (v0.7334): two branch points, a jump of -2 Pi I between them.
     * -0.134881467469221 - Pi I */
    DEF_OK("1/((x - 1)^(2/3) x^(1/3))", "-2", "3", "-2, 0, 1, 3");
    TR_TRUE("Abs[N[Integrate[1/((x - 1)^(2/3) x^(1/3)), {x, -2, 3}]] - "
            "(-0.1348814674692206 - Pi I)] < 10^-12");
    /* fixed before: divergent at the pole -1/2, Integrate::idiv and unevaluated */
    TR_TRUE("Check[Integrate[Sqrt[x^3]/(x + 1/2), {x, -3, 2}]; False, True, Integrate::idiv]");
    TR_TRUE("MatchQ[Quiet[Integrate[Sqrt[x^3]/(x + 1/2), {x, -3, 2}]], _Integrate]");

    /* neighbours: a branch point with no jump, and a jump at an endpoint */
    DEF_OK("Sqrt[x]/(x^2 + 4)", "-2", "2", "-2, 0, 2");
    DEF_OK("Sqrt[x - 1]/(x + 2)", "-1", "3", "-1, 1, 3");

    printf("integrate_branch_jumps_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
