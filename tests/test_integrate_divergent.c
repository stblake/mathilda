/* test_integrate_divergent.c
 *
 * An ordinary (non-principal-value) definite integral whose integrand has a
 * NON-INTEGRABLE pole inside the closed interval DIVERGES and must be left
 * UNEVALUATED -- never reduced to a spurious finite value.  The regression that
 * motivated these tests was Integrate[1/x, {x, -1, 1}] returning 0: several
 * "trick" stages (King reflection, origin symmetry, differentiation under the
 * integral sign, and the Newton-Leibniz telescoping) applied an identity valid
 * only for a convergent integrand without first checking integrability at the
 * interval's poles, so the odd pole's two infinite one-sided pieces cancelled to
 * the Cauchy principal value (0) even though PrincipalValue -> True was NOT given.
 *
 * The guards live in:
 *   - integrate_king.c          (king_interior_pole)
 *   - integrate_symmetry.c      (pole_at_center)
 *   - integrate_newton_leibniz.c(nl_nonintegrable_at, interior + endpoint)
 *   - integrate_diffunderint.c  (finite_interior_pole)
 * with the integrability test Limit[(x - p) f, x -> p] != 0 (a pole of order >= 1).
 *
 * What must STILL work, and is tested here:
 *   - convergent integrals (including odd -> 0 and even -> 2*half by symmetry),
 *   - integrable endpoint singularities (Log[x], 1/Sqrt[x]) and removable ones
 *     (Sin[x]/x),
 *   - the genuine Cauchy principal value under PrincipalValue -> True.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <string.h>

/* True if e contains an Integrate head anywhere -- i.e. the integral was left
 * unevaluated rather than reduced to a value. */
static bool has_integrate_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL &&
        strcmp(e->data.function.head->data.symbol.name, "Integrate") == 0)
        return true;
    if (has_integrate_head(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_integrate_head(e->data.function.args[i])) return true;
    return false;
}

/* The integral must stay UNEVALUATED (divergent, no PrincipalValue): the result
 * still carries an Integrate head and is free of a spurious finite value. */
static void check_unevaluated(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    bool uneval = has_integrate_head(r);
    if (!uneval) {
        char* s = expr_to_string(r);
        fprintf(stderr, "FAIL: %s\n  expected: unevaluated (divergent)\n  actual:   %s\n",
                input, s);
        free(s);
    }
    ASSERT(uneval);
    expr_free(p);
    expr_free(r);
}

/* The integral must reduce to exactly `expected` (canonical print form). */
static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

/* -------------------------------------------------------------------------
 * Non-integrable pole strictly inside the interval -> divergent -> unevaluated.
 * ---------------------------------------------------------------------- */
static void test_divergent_interior_pole(void) {
    check_unevaluated("Integrate[1/x, {x, -1, 1}]");          /* the motivating bug */
    check_unevaluated("Integrate[1/x^3, {x, -1, 1}]");        /* odd order-3 pole */
    check_unevaluated("Integrate[1/x^2, {x, -1, 1}]");        /* even order-2 pole */
    check_unevaluated("Integrate[1/x, {x, -2, 3}]");          /* non-symmetric interval */
    check_unevaluated("Integrate[1/(x - 1/2), {x, 0, 1}]");   /* off-centre simple pole */
    check_unevaluated("Integrate[1/(x^2 - 1), {x, 0, 2}]");   /* pole at an interior x = 1 */
}

/* -------------------------------------------------------------------------
 * Non-integrable pole AT a finite endpoint -> divergent -> unevaluated.
 * ---------------------------------------------------------------------- */
static void test_divergent_boundary_pole(void) {
    check_unevaluated("Integrate[1/x, {x, 0, 1}]");           /* boundary pole at 0 */
    check_unevaluated("Integrate[Tan[x], {x, 0, Pi}]");       /* Tan pole at Pi/2 */
}

/* -------------------------------------------------------------------------
 * Convergent integrals are unaffected -- including odd -> 0 and even reductions.
 * ---------------------------------------------------------------------- */
static void test_convergent_unaffected(void) {
    check_eq("Integrate[x^2, {x, -1, 1}]", "2/3");            /* even, no pole */
    check_eq("Integrate[x^3, {x, -2, 2}]", "0");              /* odd, no pole -> 0 */
    check_eq("Integrate[1/(x^2 + 1), {x, -1, 1}]", "1/2 Pi"); /* even, no REAL pole */
    check_eq("Integrate[x/(x^2 + 1), {x, -1, 1}]", "0");      /* odd, no REAL pole -> 0 */
}

/* -------------------------------------------------------------------------
 * Integrable / removable singularities still evaluate (the guard uses the
 * integrability test Limit[(x-p) f] = 0, not mere denominator vanishing).
 * ---------------------------------------------------------------------- */
static void test_integrable_singularity(void) {
    check_eq("Integrate[Log[x], {x, 0, 1}]", "-1");           /* Log singular, integrable */
    check_eq("Integrate[1/Sqrt[x], {x, 0, 1}]", "2");         /* x^(-1/2), integrable */
    /* Sin[x]/x has a removable singularity at 0; value 2 SinIntegral[1]. */
    check_eq("Chop[N[Integrate[Sin[x]/x, {x, -1, 1}] - 2 SinIntegral[1]]]", "0");
}

/* -------------------------------------------------------------------------
 * The genuine Cauchy principal value is still returned under PrincipalValue.
 * ---------------------------------------------------------------------- */
static void test_principal_value_still_works(void) {
    check_eq("Integrate[1/x, {x, -1, 1}, PrincipalValue -> True]", "0");
    check_eq("Integrate[1/(x - 1), {x, 0, 3}, PrincipalValue -> True]", "Log[2]");
}


/* -------------------------------------------------------------------------
 * The shared convergence certificate (src/calculus/integrate_converge.c):
 * local orders at the finite endpoints and interior singularities, and the
 * algebraic / exponential / oscillatory behaviour at Infinity.
 * ---------------------------------------------------------------------- */
static void test_convergence_certificate(void) {
    /* at 0: Sin[x]/x^3 ~ x^-2 diverges; Sin[x]/x is regular */
    check_eq("Integrate`ConvergenceCertificate[Sin[x]/x^3, {x, 0, Infinity}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Sin[x]/x, {x, 0, Infinity}]", "True");
    /* at Infinity: a surviving mean term (Sin^2) diverges, a zero-mean one
     * (Sin^3) converges conditionally */
    check_eq("Integrate`ConvergenceCertificate[Sin[x]^2/x, {x, 1, Infinity}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Sin[x]^3/x, {x, 1, Infinity}]", "True");
    /* Hankel asymptotics: J0 J1 has no mean term (phases differ by Pi/2), J0^2 has */
    check_eq("Integrate`ConvergenceCertificate[BesselJ[0, x] BesselJ[1, x], {x, 0, Infinity}]", "True");
    check_eq("Integrate`ConvergenceCertificate[BesselJ[0, x]^2, {x, 0, Infinity}]", "False");
    /* phase of degree 2: E^(I x^2) converges, x E^(I x^2) does not */
    check_eq("Integrate`ConvergenceCertificate[E^(I x^2), {x, 0, Infinity}]", "True");
    check_eq("Integrate`ConvergenceCertificate[x E^(I x^2), {x, 0, Infinity}]", "False");
    /* logarithmic boundary cases */
    check_eq("Integrate`ConvergenceCertificate[1/(x Log[x]^2), {x, 2, Infinity}]", "True");
    check_eq("Integrate`ConvergenceCertificate[1/(x Log[x]), {x, 2, Infinity}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Log[x]/(1 + x), {x, 0, Infinity}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Log[x]/(1 + x)^2, {x, 0, Infinity}]", "True");
    /* interior singularities: a pole of Tan, a simple pole, Cos^-1 at Pi/2 */
    check_eq("Integrate`ConvergenceCertificate[Tan[x], {x, 0, 2}]", "False");
    check_eq("Integrate`ConvergenceCertificate[1/(x^2 - 1), {x, 0, 2}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Cos[x]/Sin[x]^(3/2), {x, 0, Pi}]", "False");
    /* symbolic exponents and rates become conditions */
    check_eq("Integrate`ConvergenceCertificate[Sin[x]^a Cos[x], {x, 0, Pi}]", "Re[a] > -1");
    check_eq("Integrate`ConvergenceCertificate[E^(-x) BesselJ[nu, x], {x, 0, Infinity}]",
             "Re[nu] > -1");
    check_eq("Integrate`ConvergenceCertificate[E^(-x) BesselJ[-7/5, x], {x, 0, Infinity}]",
             "False");
    check_eq("Integrate`ConvergenceCertificate[E^(-a x), {x, 0, Infinity}]", "Re[a] > 0");
    check_eq("Integrate`ConvergenceCertificate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, "
             "Assumptions -> a < 0]", "False");
    check_eq("Integrate`ConvergenceCertificate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, "
             "Assumptions -> a > 0]", "Re[b] > 0");
}

/* -------------------------------------------------------------------------
 * Closed-form definite methods return an analytic continuation, which is
 * finite also where the integral diverges.  Each now proves convergence with
 * the certificate first; a divergent integral is left unevaluated (idiv).
 * ---------------------------------------------------------------------- */
static void test_closed_form_methods_prove_convergence(void) {
    /* SinPowerMonomial (also the Mellin pre-pass): divergent at 0 */
    check_unevaluated("Integrate[Sin[x]/x^3, {x, 0, Infinity}]");
    check_unevaluated("Integrate[Sin[x]^2/x^4, {x, 0, Infinity}]");
    check_unevaluated("Integrate[Sin[x]^3/x^5, {x, 0, Infinity}, Method -> \"SinPowerMonomial\"]");
    check_unevaluated("Integrate[Sin[x]^2/x, {x, 0, Infinity}, Method -> \"SinPowerMonomial\"]");
    check_eq("Integrate[Sin[x]^3/x^3, {x, 0, Infinity}]", "3/8 Pi");
    check_eq("Integrate[Sin[x]^2/x^2, {x, 0, Infinity}, Method -> \"SinPowerMonomial\"]", "1/2 Pi");
    /* RationalLog: R must decay like x^-2 */
    check_unevaluated("Integrate[Log[x]/(x + 1), {x, 0, Infinity}]");
    check_unevaluated("Integrate[Log[x]^2/(x + 1), {x, 0, Infinity}, Method -> \"RationalLog\"]");
    check_unevaluated("Integrate[x Log[x]/((x + 1) (x + 2)), {x, 0, Infinity}]");
    check_unevaluated("Integrate[Log[x]/(x + 2), {x, 0, Infinity}, Method -> \"Mellin\"]");
    check_eq("Integrate[Log[x]/((x + 1) (x + 2)), {x, 0, Infinity}]", "1/2 Log[2]^2");
    /* TrigPower: the odd-Cos symmetry needs each half to converge */
    check_unevaluated("Integrate[Sin[x]^(-3/2) Cos[x], {x, 0, Pi}]");
    check_unevaluated("Integrate[Sin[x]^(-3/2) Cos[x], {x, 0, Pi}, Method -> \"TrigPower\"]");
    check_eq("Integrate[Sin[x]^a Cos[x], {x, 0, Pi}, Method -> \"TrigPower\"]",
             "ConditionalExpression[0, Re[a] > -1]");
    check_eq("Integrate[Sin[x]^(1/2) Cos[x], {x, 0, Pi}]", "0");
    /* IntegralRepresentation (Laplace-Bessel): J_nu ~ x^nu at 0 */
    check_unevaluated("Integrate[Exp[-x] BesselJ[-7/5, x], {x, 0, Infinity}]");
    check_unevaluated("Integrate[Exp[-x] BesselJ[-7/5, x], {x, 0, Infinity}, "
                      "Method -> \"IntegralRepresentation\"]");
}

/* -------------------------------------------------------------------------
 * A method that proves divergence stops the cascade: Beta knows the strip
 * Re[a] > 0 is excluded under a < 0, so the later stages no longer grind
 * (67 s before) and Integrate::idiv is reported.
 * ---------------------------------------------------------------------- */
static void test_divergence_stops_cascade(void) {
    check_eq("Module[{t = AbsoluteTiming[Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, "
             "Assumptions -> a < 0]]}, {t[[1]] < 10, FreeQ[t[[2]], Integrate]}]",
             "{True, False}");
    check_eq("Module[{t = AbsoluteTiming[Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, "
             "Assumptions -> b < -1]]}, {t[[1]] < 10, FreeQ[t[[2]], Integrate]}]",
             "{True, False}");
    /* the convergent strip still closes */
    check_eq("Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, Assumptions -> a > 0 && b > 0]",
             "Beta[a, b]");
}

/* The one certificate (integrate_converge.c), after the merge of the
 * absolute-integrability certificate Symmetry and King used: its limit
 * fallback where a point has no order (the essential 0 of E^(1/x), Sin[1/x]),
 * the pole detector that sees poles inside a head's argument and in a
 * non-polynomial denominator, one-sided endpoints, and the conditional
 * convergence of an oscillating tail -- one verdict for every caller. */
static void test_merged_certificate(void) {
    check_eq("Integrate`ConvergenceCertificate[E^(1/x) x, {x, -1, 1}]", "False");
    check_eq("Integrate`ConvergenceCertificate[E^(1/x) x, {x, -1, 0}]", "True");
    check_eq("Integrate`ConvergenceCertificate[E^(1/x) x, {x, 0, 1}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Sin[1/x], {x, 0, 1}]", "True");
    check_eq("Integrate`ConvergenceCertificate[1/(1 - 2 Cos[x]), {x, 0, 2}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Tan[x], {x, -2, 2}]", "False");
    check_eq("Integrate`ConvergenceCertificate[Tan[x]^3, {x, -1, 1}]", "True");
    check_eq("Integrate`ConvergenceCertificate[Sin[x]/x, {x, 0, Infinity}]", "True");
    check_eq("Integrate`ConvergenceCertificate[Sin[x]^2/x, {x, 1, Infinity}]", "False");
    check_eq("Integrate`ConvergenceCertificate[x^a, {x, 0, 1}]", "Re[a] > -1");
    check_eq("Integrate`ConvergenceCertificate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}]", "True");
    /* every caller acts on the same verdict */
    check_unevaluated("Integrate[E^(1/x) x, {x, -1, 1}]");
    check_unevaluated("Integrate[Tan[x], {x, -2, 2}, Method -> \"King\"]");
    check_unevaluated("Integrate[Tan[x], {x, -2, 2}, Method -> \"Symmetry\"]");
    check_unevaluated("Integrate[x Sin[x^2], {x, -Infinity, Infinity}]");
    check_unevaluated("Integrate[1/(1 - 2 Cos[x]), {x, 0, 2}]");
    check_eq("Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}]", "0");
    check_eq("Integrate[Sin[x]/Sqrt[Abs[x]], {x, -1, 1}]", "0");
    check_eq("Integrate[x/(1 + x^4) Sin[x]^2, {x, -Infinity, Infinity}]", "0");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_divergent_interior_pole);
    TEST(test_divergent_boundary_pole);
    TEST(test_convergent_unaffected);
    TEST(test_integrable_singularity);
    TEST(test_principal_value_still_works);
    TEST(test_convergence_certificate);
    TEST(test_closed_form_methods_prove_convergence);
    TEST(test_divergence_stops_cascade);
    TEST(test_merged_certificate);

    printf("All integrate_divergent tests passed.\n");
    return 0;
}
