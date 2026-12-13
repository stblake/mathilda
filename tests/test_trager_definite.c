/* test_trager_definite.c -- definite integrals through a pinned Trager method
 * (fix C17).
 *
 * Integrate[f, {x, a, b}, Method -> "Trager"] is Newton-Leibniz on Trager's
 * antiderivative F.  F is exact on the curve, but its ArcTan and Log terms can
 * jump on the real line (an ArcTan[u] term where u has a pole, a Log term where
 * its argument crosses the negative axis), so F(b) - F(a) is wrong across
 * such a point and the driver's NIntegrate cross-check refused it: the value
 * stayed unevaluated.  The driver now takes the jumps out exactly
 * (nl_jump_corrected, src/calculus/integrate_newton_leibniz.c): located
 * numerically, valued exactly as c Pi k (k a Gaussian integer) per term.
 *
 * Each value is asserted against NIntegrate at 32 digits to 10^-15, and must be
 * an exact closed form (no Integrate, no inexact number). */
#include "trager_test_utils.h"

/* Integrate[f, {x, a, b}, Method -> m] is an exact value equal to the
 * reference integral of `ref` (f itself, or f with Surd written by Abs/Sign
 * for NIntegrate) within 10^-15. */
static void def_ok(const char* f, const char* ref, const char* a, const char* b,
                   const char* m, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{v = Integrate[%s, {x, %s, %s}, Method -> \"%s\"], n},"
             " n = NIntegrate[%s, {x, %s, %s}, WorkingPrecision -> 32, PrecisionGoal -> 20,"
             "   MaxRecursion -> 30];"
             " FreeQ[v, Integrate] && FreeQ[v, _Real] && NumberQ[N[v, 32]] &&"
             " Abs[N[v, 32] - n] < 10^-15]",
             f, a, b, m, ref, a, b);
    tr_eq(buf, "True", file, line);
}
#define DEF_OK(f, a, b) def_ok((f), (f), (a), (b), "Trager", __FILE__, __LINE__)
#define DEF_OK_REF(f, ref, a, b) def_ok((f), (ref), (a), (b), "Trager", __FILE__, __LINE__)

int main(void) {
    tr_init();

    /* The review's example: a branch point at 0 inside the interval, x^(1/3)
     * complex (principal) on [-1, 0), and an ArcTan term of F that jumps on the
     * real line -- at x = (Sqrt[3] - 1)^(3/2) = 0.626... at v0.7090, and at the
     * branch point 0 itself (ArcTan[1/Sqrt[3] - 2/(Sqrt[3] x^(2/3))], a grid
     * node where F has no value) since the continuity repair of v0.7096.  The
     * value is complex. */
    DEF_OK("x^(1/3)/(1 + x^2)", "-1", "1");
    TR_TRUE("Im[N[Integrate[x^(1/3)/(1 + x^2), {x, -1, 1}, Method -> \"Trager\"]]] > 0.48");
    /* the Trager answer of x^(1/3)/(1 + x) jumped at x = 2.549... at v0.7090
     * (continuous since v0.7096): the value either way */
    DEF_OK("x^(1/3)/(1 + x)", "0", "5");
    DEF_OK("x^(1/3)/(1 + x)", "1", "7");
    /* no jump inside: the value is F(b) - F(a) as before */
    DEF_OK("x^(1/3)/(1 + x)", "0", "2");
    /* a RootSum answer: its Log terms jump root by root, and the jump is
     * exact in the Root objects (here -I Pi Root[2 + 2 #^3 + #^6 &, 6]) */
    DEF_OK("(1 + x)^(1/3)/(1 + x^2)", "-2", "3");
    /* Kauers' log part goes through the same driver */
    def_ok("x^(1/3)/(1 + x)", "x^(1/3)/(1 + x)", "0", "5", "TragerKauers", __FILE__, __LINE__);

    /* The real root (fix C12): real values on both sides of 0. */
    DEF_OK_REF("Surd[x, 3]/(1 + x^2)", "Sign[x] Abs[x]^(1/3)/(1 + x^2)", "-1", "2");
    TR_TRUE("Integrate[Surd[x, 3]/(1 + x^2), {x, -1, 1}, Method -> \"Trager\"] == 0");
    /* a branch point inside, where Surd changes sign and the integrand has an
     * integrable singularity (x = -1): located on the principal reading, the
     * antiderivative taken there by its one-sided limits, each computed on the
     * radical that equals Surd on that side (nl_surd_side_form) -- since
     * v0.7096 the second answer's ArcTan jumps exactly there.  The first has an
     * ArcTan jump at -2^(1/3) in a term whose constant factor multiplies a sum
     * (distributed before the jump is valued). */
    DEF_OK_REF("1/(x Surd[x^3 + 1, 3])", "1/(x Sign[x^3 + 1] Abs[x^3 + 1]^(1/3))", "-3", "-1/2");
    DEF_OK_REF("1/Surd[x^3 + 1, 3]", "1/(Sign[x^3 + 1] Abs[x^3 + 1]^(1/3))", "-4", "2");

    printf("trager_definite_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
