/* Tests for ParallelMixed`ParallelIntegrateSpecial -- the PUBLIC entry of the
 * special-function stage of the parallel integrator
 * (src/internal/ParallelMixedSpecial.m, builtin_pm_integrate_special in
 * src/calculus/integrate.c) -- and for the soundness rules it shares with
 * Integrate`ParallelMixedSpecial and Method -> "ParallelMixedSpecial":
 *
 *   - a cold session: the first call loads the package itself;
 *   - "Details" -> True: the keys, the kernel data, no Private` symbol, and
 *     Answer == Elementary + Total[Terms];
 *   - every special-function family of the book session (Ei, li, Erfi, Erfc,
 *     Gamma[1/3, .], Si, EllipticF, EllipticE, a tangent tower), each answer
 *     checked by PossibleZeroQ[D[F, x] - f];
 *   - the declines: an answer holding Inactive[Integrate], an unverified pair,
 *     a "partial" answer that is the whole integrand; the integration variable
 *     of an inactive integral read back through a kernel substitution;
 *   - EllipticPi (third kind) on a cubic radicand modelled as a Legendre
 *     quartic, checked by PossibleZeroQ AND numerically at real points;
 *   - prompt declines of the formerly 45 s third-kind attempts.
 *
 * A residual test on its own would let a decline pass (D of an unevaluated
 * integral is the integrand), so every residual is paired with a head guard.
 * Assertions are ASSERT_MSG (hard exit), not libc assert. */
#define _POSIX_C_SOURCE 200809L

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "parse failed: %s", input);
    Expr* r = evaluate(e);
    expr_free(e);
    char* s = expr_to_string(r);
    expr_free(r);
    return s;
}

static void assert_true_msg(const char* input, const char* what) {
    char* s = eval_str(input);
    ASSERT_MSG(strcmp(s, "True") == 0, "%s: expected True, got %s", what, s);
    free(s);
}

static void run(const char* input) {
    char* s = eval_str(input);
    free(s);
}

/* The public entry answers f, the answer holds `head` (a special function, or
 * None for an elementary answer), and PossibleZeroQ[D[F, x] - f]. */
static void assert_family(const char* f, const char* head) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "Module[{F = ParallelMixed`ParallelIntegrateSpecial[%s, x]},"
        " ! ListQ[F] && FreeQ[F, ParallelMixed`ParallelIntegrateSpecial] &&"
        " FreeQ[F, Inactive] &&"
        " If[%s === None, FreeQ[F, ExpIntegralEi | LogIntegral | Erf | Erfc | Erfi | Gamma |"
        "   SinIntegral | CosIntegral | EllipticF | EllipticE | EllipticPi], ! FreeQ[F, %s]] &&"
        " PossibleZeroQ[D[F, x] - (%s)]]", f, head, head, f);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "True") == 0,
               "ParallelIntegrateSpecial(%s): expected a verified answer with %s, got %s",
               f, head, s);
    free(s);
}

/* d/dx F - f vanishes numerically at several real points (complex values
 * allowed where the radicand is negative). */
static void assert_numeric(const char* var, const char* f) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "AllTrue[{1/3, 3/2, 5, -7/3, 21/10}, "
        " Abs[Quiet[N[(D[%s, x] - (%s)) /. x -> #, 30]]] < 10^-15 &]", var, f);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "True") == 0, "numeric check of %s failed: %s", f, s);
    free(s);
}

/* ------------------------------------------------------------------ tests */

/* MUST RUN FIRST: in a fresh session the package is not loaded; the public
 * symbol is a C builtin that loads it on the first call. */
static void test_cold_session(void) {
    assert_true_msg("! MemberQ[Names[\"ParallelMixed`Private`*\"], \"ParallelMixed`Private`IntegrateSurfaceSpecial\"]",
                    "the package is not loaded before the first call");
    assert_true_msg("ParallelMixed`ParallelIntegrateSpecial[E^x Log[x], x] === "
                    "-ExpIntegralEi[x] + E^x Log[x]",
                    "the first call in a fresh session answers");
    assert_true_msg("MemberQ[Names[\"ParallelMixed`*\"], \"ParallelIntegrateSpecial\"]",
                    "ParallelIntegrateSpecial is a public ParallelMixed` symbol");
    /* not a variable, or a non-option trailing argument: unevaluated */
    assert_true_msg("Head[ParallelMixed`ParallelIntegrateSpecial[E^x/x, 3]] === "
                    "ParallelMixed`ParallelIntegrateSpecial",
                    "a non-symbol variable leaves the call unevaluated");
    assert_true_msg("Head[ParallelMixed`ParallelIntegrateSpecial[E^x/x, x, 7]] === "
                    "ParallelMixed`ParallelIntegrateSpecial",
                    "a non-option argument leaves the call unevaluated");
}

static const char* const k_private_free =
    "With[{ss = Cases[d, _Symbol, {0, Infinity}, Heads -> True]}, Length[ss] > 3 && "
    "AllTrue[ss, ! StringStartsQ[Context[#], \"ParallelMixed`Private`\"] &]]";

static void test_details_gamma(void) {
    run("d = ParallelMixed`ParallelIntegrateSpecial[E^x Log[x], x, \"Details\" -> True]");
    assert_true_msg("AssociationQ[d] && Sort[Keys[d]] === Sort[{\"Answer\", \"Additive\", "
                    "\"Elementary\", \"Terms\", \"Kernels\", \"Certificate\", \"Independence\", "
                    "\"Necessity\"}]", "Details keys");
    assert_true_msg("d[\"Answer\"] === -ExpIntegralEi[x] + E^x Log[x] && "
                    "d[\"Elementary\"] === E^x Log[x] && d[\"Terms\"] === {-ExpIntegralEi[x]} && "
                    "d[\"Additive\"] === False", "Details answer, elementary part and terms");
    assert_true_msg("With[{k = First[d[\"Kernels\"]]}, k[\"Kind\"] === \"Gamma\" && k[\"s\"] === 0 && "
                    "k[\"v\"] === x && k[\"omega\"] === E^x/x && k[\"Coefficient\"] === -1 && "
                    "k[\"Function\"] === ExpIntegralEi]", "the Ei kernel datum: s, v, omega, function");
    assert_true_msg("First[d[\"Certificate\"]] === \"not elementary\" && "
                    "First[d[\"Independence\"]] === True && StringQ[d[\"Necessity\"]]",
                    "certificate and independence data");
    assert_true_msg(k_private_free, "no Private` symbol in the Details values");
    assert_true_msg("FreeQ[d, _Real]", "no timing in the Details values");

    /* Gamma[1/3, .]: the parts are given in the answer's own branch */
    run("d = ParallelMixed`ParallelIntegrateSpecial[E^(x^3), x, \"Details\" -> True]");
    assert_true_msg("With[{k = First[d[\"Kernels\"]]}, k[\"Kind\"] === \"Gamma\" && k[\"s\"] === 1/3 && "
                    "k[\"v\"] === x^3 && k[\"Function\"] === Gamma]",
                    "the Gamma[1/3, .] kernel datum");
    assert_true_msg("PossibleZeroQ[d[\"Answer\"] - d[\"Elementary\"] - Total[d[\"Terms\"]]]",
                    "Answer == Elementary + Total[Terms] for E^(x^3)");
    assert_true_msg(k_private_free, "no Private` symbol (E^(x^3))");

    /* an elementary answer: no kernel */
    run("d = ParallelMixed`ParallelIntegrateSpecial[x E^x, x, \"Details\" -> True]");
    assert_true_msg("d[\"Kernels\"] === {} && d[\"Terms\"] === {} && "
                    "PossibleZeroQ[D[d[\"Answer\"], x] - x E^x]", "an elementary Details record");
}

static void test_details_elliptic(void) {
    run("d = ParallelMixed`ParallelIntegrateSpecial[Sqrt[1 - x^4], x, \"Details\" -> True]");
    assert_true_msg("With[{k = First[d[\"Kernels\"]]}, k[\"Kind\"] === \"Elliptic\" && "
                    "k[\"Generator\"] === x && k[\"Radicand\"] === 1 - x^4 && k[\"Function\"] === EllipticF]",
                    "the first-kind elliptic kernel datum");
    assert_true_msg("PossibleZeroQ[d[\"Answer\"] - d[\"Elementary\"] - Total[d[\"Terms\"]]] && "
                    "! FreeQ[d[\"Elementary\"], x]", "elementary part of Sqrt[1 - x^4]");
    run("d = ParallelMixed`ParallelIntegrateSpecial[1/((x - 2) Sqrt[x^3 - x]), x, \"Details\" -> True]");
    assert_true_msg("With[{k = First[d[\"Kernels\"]]}, k[\"Kind\"] === \"EllipticThirdKind\" && "
                    "k[\"Function\"] === EllipticPi && k[\"Generator\"] === Sqrt[x] && "
                    "k[\"Pole\"] === -2 + x]", "the third-kind kernel datum");
    assert_true_msg("PossibleZeroQ[d[\"Answer\"] - d[\"Elementary\"] - Total[d[\"Terms\"]]]",
                    "Answer == Elementary + Total[Terms] for the third kind");
    assert_true_msg(k_private_free, "no Private` symbol (third kind)");
}

/* every family of the special.m book session */
static void test_families(void) {
    assert_family("E^x Log[x]", "ExpIntegralEi");
    assert_family("Log[Log[x]]", "LogIntegral");
    assert_family("Sqrt[x] E^x", "Erfi");
    assert_family("E^(-x^2)", "Erfc");
    assert_family("E^(x^3)", "Gamma");
    assert_family("Sin[x]/x", "SinIntegral");
    assert_family("(2 x^2 + 1) E^(x^2)", "None");
    assert_family("1/Sqrt[1 - x^4]", "EllipticF");
    assert_family("Sqrt[1 - x^4]", "EllipticF");
    assert_family("Sqrt[(1 - 2 x^2)/(1 - x^2)]", "EllipticE");
    assert_family("1/((1 + x^2) Sqrt[1 - x^4])", "EllipticE");
    assert_family("Sqrt[Cos[x]]", "EllipticE");
    assert_family("1/((x - 2) Sqrt[1 + x^3])", "EllipticF");
    /* the kernels tried and declined: a failure list naming them */
    assert_true_msg("With[{r = ParallelMixed`ParallelIntegrateSpecial[E^(x^2) Log[x], x]}, "
                    "ListQ[r] && First[r] === \"failed\"]",
                    "E^(x^2) Log[x] declines with the kernel record");
}

/* G4: never a success that is not one */
static void test_declines(void) {
    /* a kernel with no closed form (a quartic that is not Legendre's):
     * Inactive[Integrate] is a decline on every surface */
    const char* f = "1/((x - 2) Sqrt[x^4 + 2])";
    char buf[1024];
    snprintf(buf, sizeof(buf), "With[{r = ParallelMixed`ParallelIntegrateSpecial[%s, x]}, "
             "ListQ[r] && First[r] === \"failed\"]", f);
    assert_true_msg(buf, "public entry: an inactive kernel integral is a failure");
    snprintf(buf, sizeof(buf), "With[{r = Integrate`ParallelMixedSpecial[%s, x]}, "
             "ListQ[r] && First[r] === \"failed\"]", f);
    assert_true_msg(buf, "qualified symbol: an inactive kernel integral is a failure");
    snprintf(buf, sizeof(buf), "Head[Integrate[%s, x, Method -> \"ParallelMixedSpecial\"]] === Integrate", f);
    assert_true_msg(buf, "Method -> stays unevaluated on an inactive kernel integral");
    assert_true_msg("Head[Integrate[1/((2 + x^2) Sqrt[1 + x^4]), x, Method -> \"ParallelMixedSpecial\"]] "
                    "=== Integrate", "no Inactive[Integrate] success under Method ->");

    /* the explicit partial mode returns a genuine partial answer ... */
    assert_true_msg("With[{r = ParallelMixed`ParallelIntegrateSpecial[Log[x]/(x + 1) + 1/x, x, "
                    "\"Partial\" -> True]}, ! ListQ[r] && ! FreeQ[r, Inactive[Integrate]] && "
                    "(r /. Inactive[Integrate][__] -> 0) =!= 0]",
                    "Partial -> True returns I + Inactive[Integrate][r, x]");
    /* ... and without it, a partial answer is a failure */
    assert_true_msg("With[{r = ParallelMixed`ParallelIntegrateSpecial[Log[x]/(x + 1) + 1/x, x]}, "
                    "ListQ[r] && StringQ[First[r]]]",
                    "without Partial a partial answer is a status list");
    /* a "partial" answer that is the whole integrand left inactive */
    assert_true_msg("With[{r = ParallelMixed`ParallelIntegrateSpecial[Log[x]/(x + 1), x, "
                    "\"Partial\" -> True]}, ListQ[r] && First[r] === \"failed\"]",
                    "no partial progress is a failure");
    /* an unverified candidate is a failure, not a {answer, False} pair */
    assert_true_msg("Integrate`ParallelMixedSpecial[x^2/Sqrt[x^3 - x], x] === {\"failed\", "
                    "\"the candidate antiderivative did not differentiate back to the integrand\"}",
                    "qualified symbol: the unverified pair is a failure");
    assert_true_msg("With[{r = ParallelMixed`ParallelIntegrateSpecial[x^2/Sqrt[x^3 - x], x]}, "
                    "ListQ[r] && First[r] === \"failed\"]",
                    "public entry: the unverified pair is a failure");
    /* the qualified symbol never shows a pair */
    assert_true_msg("With[{r = Integrate`ParallelMixedSpecial[1/((x - 2) Sqrt[x^3 - x]), x]}, "
                    "! ListQ[r] && ! FreeQ[r, EllipticPi]]",
                    "the formerly unverified pair is now a verified EllipticPi answer");
}

/* the integration variable of an integral the image leaves inactive is x */
static void test_kernel_substitution_inactive(void) {
    run("LoadModule[\"mixed/ParallelMixed.m\"]");
    const char* fs[] = { "Sqrt[E^x + 1]", "Sqrt[Sin[x]]", "Sqrt[Cos[x]]", "Tan[Sqrt[x]]",
                         "Sqrt[Log[x]]", "Sqrt[ArcTan[x]]" };
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        char buf[1024];
        snprintf(buf, sizeof(buf),
            "With[{ks = ParallelMixed`Private`KernelSubstitution[%s, x]}, ListQ[ks] && "
            " With[{r = ks[[3]][Inactive[Integrate][ks[[1]], ks[[2]]]]}, "
            "  MatchQ[r, Inactive[Integrate][_, x]] && PossibleZeroQ[r[[1]] - (%s)]]]",
            fs[i], fs[i]);
        assert_true_msg(buf, fs[i]);
    }
}

/* G5: Legendre's third kind */
static void test_elliptic_pi(void) {
    const char* f1 = "1/((x - 2) Sqrt[x^3 - x])";
    run("F1 = ParallelMixed`ParallelIntegrateSpecial[1/((x - 2) Sqrt[x^3 - x]), x]");
    assert_true_msg("! ListQ[F1] && ! FreeQ[F1, EllipticPi] && FreeQ[F1, Inactive] && "
                    "PossibleZeroQ[D[F1, x] - 1/((x - 2) Sqrt[x^3 - x])]",
                    "1/((x - 2) Sqrt[x^3 - x]) -> EllipticPi, PossibleZeroQ");
    assert_numeric("F1", f1);
    /* the same through Method -> */
    assert_true_msg("! FreeQ[Integrate[1/((x - 2) Sqrt[x^3 - x]), x, Method -> \"ParallelMixedSpecial\"], "
                    "EllipticPi]", "Method -> \"ParallelMixedSpecial\" gives the EllipticPi answer");

    /* a Legendre quartic, odd pole: EllipticPi plus an elementary part */
    const char* f2 = "1/((x - 3) Sqrt[1 - x^4])";
    run("F2 = ParallelMixed`ParallelIntegrateSpecial[1/((x - 3) Sqrt[1 - x^4]), x]");
    assert_true_msg("! ListQ[F2] && ! FreeQ[F2, EllipticPi] && "
                    "PossibleZeroQ[D[F2, x] - 1/((x - 3) Sqrt[1 - x^4])]",
                    "1/((x - 3) Sqrt[1 - x^4]) -> EllipticPi + elementary");
    assert_numeric("F2", f2);

    /* the biquadratic Legendre form (1 - x^2)(1 - k x^2) */
    const char* f3 = "1/((1 + x^2) Sqrt[(1 - x^2) (1 - 4 x^2)])";
    run("F3 = ParallelMixed`ParallelIntegrateSpecial[1/((1 + x^2) Sqrt[(1 - x^2) (1 - 4 x^2)]), x]");
    assert_true_msg("! ListQ[F3] && ! FreeQ[F3, EllipticPi] && "
                    "PossibleZeroQ[D[F3, x] - 1/((1 + x^2) Sqrt[(1 - x^2) (1 - 4 x^2)])]",
                    "biquadratic Legendre quartic -> EllipticPi");
    assert_numeric("F3", f3);

    /* a cubic pencil with its own third-kind kernel (no quartic model) */
    const char* f4 = "1/((x - 1) Sqrt[x^3 + 2])";
    run("F4 = ParallelMixed`ParallelIntegrateSpecial[1/((x - 1) Sqrt[x^3 + 2]), x]");
    assert_true_msg("! ListQ[F4] && ! FreeQ[F4, EllipticPi] && "
                    "PossibleZeroQ[D[F4, x] - 1/((x - 1) Sqrt[x^3 + 2])]",
                    "1/((x - 1) Sqrt[x^3 + 2]) -> EllipticPi on the cubic");
    assert_numeric("F4", f4);
}

/* the third-kind attempts that ran 45 s now decline promptly */
static void test_prompt_declines(void) {
    assert_true_msg("With[{t = Timing[ParallelMixed`ParallelIntegrateSpecial["
                    "1/((1 + 3 x^2) Sqrt[(1 - x^2) (1 - 2 x^2)]), x]]}, "
                    "t[[1]] < 15 && (ListQ[t[[2]]] || ! FreeQ[t[[2]], EllipticPi])]",
                    "1/((1 + 3 x^2) Sqrt[(1 - x^2)(1 - 2 x^2)]) is prompt");
    assert_true_msg("With[{t = Timing[ParallelMixed`ParallelIntegrateSpecial["
                    "1/((x - 2) Sqrt[x^3 + x + 1]), x]]}, "
                    "t[[1]] < 15 && (ListQ[t[[2]]] || ! FreeQ[t[[2]], EllipticPi])]",
                    "1/((x - 2) Sqrt[x^3 + x + 1]) is prompt");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();

    TEST(test_cold_session);              /* first: it is about the lazy load */
    TEST(test_details_gamma);
    TEST(test_details_elliptic);
    TEST(test_families);
    TEST(test_declines);
    TEST(test_kernel_substitution_inactive);
    TEST(test_elliptic_pi);
    TEST(test_prompt_declines);

    printf("All ParallelMixed`ParallelIntegrateSpecial tests passed!\n");
    return 0;
}
