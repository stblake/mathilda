/* test_integrate_cascade_trager_bronstein.c -- the Trager and Bronstein stages
 * of the Automatic Integrate cascade (BRONSTEIN_PLAN.md Phase 8).
 *
 *   Integrate`CascadeGateQ["Trager" | "Bronstein", f, x]   the structural gates
 *   $TragerCascadeBudget / $BronsteinCascadeBudget         the budgets
 *
 * The gates are tested directly on accept/reject integrands; the cascade then
 * closes Trager-only and Bronstein integrands with plain Integrate[f, x]; a
 * certificate announces Integrate::nonelem once and leaves the integral
 * unevaluated (or to the special-function stage); a budget expiry declines and
 * the cascade continues.
 */
#include "bronstein_test_utils.h"
#include "symtab.h"

static const char* const trager_accept[] = {
    "1/(x Sqrt[1 - x^3])", "(x^4 + 1)^(-1/4)", "Sqrt[x^3 + 1]/x", "1/Sqrt[x^2 + 1]",
    "x^(1/3)/(1 + x)", "(x + 1)^(2/3) x", "1/((x - 1) Sqrt[x^3 + 1])", "Sqrt[x] + x^(1/3)",
    "1/(x^2 Sqrt[x^4 - 1])", "(2 x^3 + 3)^(1/3)/(5 x^6 + 7)^(1/3)", "Sqrt[(x + 1)/(x - 1)]",
    "x/(1 + x^2)^(3/2)", "1/(1 + Sqrt[x])", "(x^2 + x)^(1/4)/x", "1/Sqrt[x^3 - x]",
    /* symbolic parameters: admitted at the Trager stage by default (Phase 4.4
       step 6, Integrate`$CascadeParameters names "Trager") */
    "1/((x - a) Sqrt[x^2 + 1])", "1/Sqrt[x^3 + a]", NULL };
static const char* const trager_reject[] = {
    "x^2 + 1", "1/(x^2 + 1)", "Log[x] Sqrt[x]", "Sin[x] Sqrt[x]", "Sqrt[2] x^(1/2)",
    "E^x Sqrt[x]", "Sqrt[x + Log[x]]", "1.5 Sqrt[x]", "x^Pi", "Sqrt[x]^Sqrt[2]",
    "ArcTan[Sqrt[x]]", "Sqrt[2] + x", "Pi Sqrt[x]", NULL };
static const char* const bronstein_accept[] = {
    "Sqrt[x + Log[x]]", "(x + E^x)^(1/3)", "Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x])",
    "1/(x Sqrt[Log[x]^2 + 1])", "E^x/Sqrt[E^(2 x) + 1]", "1/Sqrt[E^x + 1]",
    "Log[x] Sqrt[Log[x] + x]", "Sqrt[Log[x]]", "E^x Sqrt[1 + E^x]", "1/Sqrt[E^(x^2) + x]",
    "Sqrt[Log[Log[x]]]", "x Sqrt[E^x - 1]", "(Log[x] + 1)^(2/3)/x", "Sqrt[E^x + Log[x]]",
    "E^(2 x)/Sqrt[1 - E^(2 x)]",
    /* Shape B: a radical of x with a Log/Exp kernel (v0.6527-28) */
    "Log[x] Sqrt[x^2 + 1]", "E^x/Sqrt[x^2 + 1]", "Log[x + Sqrt[x^3 + 1]]", "E^(x Sqrt[x^3 + 1])/x",
    "Sqrt[x] E^x", NULL };
static const char* const bronstein_reject[] = {
    "Sqrt[x]", "Log[x]", "E^x", "Sqrt[2] Log[x]", "Log[2] Sqrt[x]",
    "Sin[x] Sqrt[Log[x]]", "Sqrt[Log[x]] + Tan[x]", "Sqrt[2] Sqrt[Log[x]]",
    "Erf[x] Sqrt[Log[x]]", "1.5 Sqrt[Log[x]]", "Sqrt[Log[x]]^Sqrt[3]", NULL };

static void test_gates(void) {
    char buf[512];
    for (int i = 0; trager_accept[i]; i++) {
        snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"Trager\", %s, x]", trager_accept[i]);
        BR_TRUE(buf);
    }
    for (int i = 0; trager_reject[i]; i++) {
        snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"Trager\", %s, x]", trager_reject[i]);
        BR_FALSE(buf);
    }
    for (int i = 0; bronstein_accept[i]; i++) {
        snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"Bronstein\", %s, x]", bronstein_accept[i]);
        BR_TRUE(buf);
    }
    for (int i = 0; bronstein_reject[i]; i++) {
        snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"Bronstein\", %s, x]", bronstein_reject[i]);
        BR_FALSE(buf);
    }
    BR_EQ("Head[Integrate`CascadeGateQ[\"Other\", Sqrt[x], x]]", "Integrate`CascadeGateQ");
    BR_EQ("Head[Integrate`CascadeGateQ[\"Trager\", Sqrt[x], 2]]", "Integrate`CascadeGateQ");
    BR_TRUE("MemberQ[Attributes[Integrate`CascadeGateQ], Protected]");
    br_assertions++;
    if (!symtab_get_docstring("Integrate`CascadeGateQ") || !symtab_get_docstring("$TragerCascadeBudget") ||
        !symtab_get_docstring("$BronsteinCascadeBudget")) {
        fprintf(stderr, "FAIL: a cascade symbol has no docstring\n");
        exit(1);
    }
    BR_EQ("{$TragerCascadeBudget, $BronsteinCascadeBudget}", "{10, 10}");
    /* symbolic parameters: admitted at the stages Integrate`$CascadeParameters
       names (Phase 4.4 step 6: default {"Trager"}); Pi stays out of Trager's
       gate, a Constant is in Bronstein's */
    BR_EQ("Integrate`$CascadeParameters", "{\"Trager\", \"BronsteinGeneral\"}");
    /* the general Bronstein stage takes a parameter by default, the early one does not */
    BR_TRUE("Integrate`CascadeGateQ[\"BronsteinGeneral\", Sqrt[a + Sqrt[Log[x]]], x]");
    BR_FALSE("Integrate`CascadeGateQ[\"Bronstein\", Sqrt[a + Log[x]]/x, x]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = {\"Trager\"}}, Integrate`CascadeGateQ[\"BronsteinGeneral\", Sqrt[a + Sqrt[Log[x]]], x]]");
    BR_EQ("Check[Integrate[E^x Sqrt[a + x^2], x]; {}, Integrate`$LastCascadeStage, Integrate::nonelem]", "\"BronsteinGeneral (certificate)\"");
    BR_TRUE("Module[{F = Integrate[(-2 + (2 + a) x)^(1/3) Log[3 + 2 x], x]}, FreeQ[F, Integrate] &&"
            " Abs[N[(D[F, x] - (-2 + (2 + a) x)^(1/3) Log[3 + 2 x]) /. {a -> 1/7, x -> 23/10}, 30]] < 10^-15]");
    BR_TRUE("Integrate`CascadeGateQ[\"Trager\", 1/Sqrt[x^3 + a], x]");
    BR_FALSE("Integrate`CascadeGateQ[\"Bronstein\", Sqrt[a + Log[x]]/x, x]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = False}, Integrate`CascadeGateQ[\"Trager\", 1/Sqrt[x^3 + a], x]]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = True}, Integrate`CascadeGateQ[\"Trager\", 1/Sqrt[x^3 + a], x]]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = True}, Integrate`CascadeGateQ[\"Trager\", 1/((x - a) Sqrt[x^2 + b]), x]]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = True}, Integrate`CascadeGateQ[\"Trager\", Pi Sqrt[x], x]]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = True}, Integrate`CascadeGateQ[\"Trager\", Sin Sqrt[x], x]]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = True}, Integrate`CascadeGateQ[\"Bronstein\", Sqrt[a + Log[x]]/x, x]]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = True}, Integrate`CascadeGateQ[\"Bronstein\", Sqrt[a + Log[x]] + Sin[x], x]]");
    BR_TRUE("Integrate`CascadeGateQ[\"Bronstein\", Pi Sqrt[x + Log[x]], x]");
    /* a list of stage names admits the parameters at those stages only */
    BR_TRUE("Block[{Integrate`$CascadeParameters = {\"Trager\"}}, Integrate`CascadeGateQ[\"Trager\", 1/Sqrt[x^3 + a], x]]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = {\"Trager\"}}, Integrate`CascadeGateQ[\"Bronstein\", Sqrt[a + Log[x]]/x, x]]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = {\"Bronstein\"}}, Integrate`CascadeGateQ[\"Bronstein\", Sqrt[a + Log[x]]/x, x]]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = {\"Bronstein\"}}, Integrate`CascadeGateQ[\"Trager\", 1/Sqrt[x^3 + a], x]]");
    BR_FALSE("Block[{Integrate`$CascadeParameters = {}}, Integrate`CascadeGateQ[\"Trager\", 1/Sqrt[x^3 + a], x]]");
    br_assertions++;
    if (!symtab_get_docstring("Integrate`$CascadeParameters")) {
        fprintf(stderr, "FAIL: Integrate`$CascadeParameters has no docstring\n");
        exit(1);
    }
}

/* Plain Integrate now closes the Trager-only and Bronstein integrands. */
static void test_cascade_closes(void) {
    BR_ANTIDERIV("1/(x Sqrt[1 - x^3])", "Automatic");
    BR_ANTIDERIV("(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]])", "Automatic");
    BR_ANTIDERIV("1/(x Sqrt[Log[x]^2 + 1])", "Automatic");
    BR_ANTIDERIV("(3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3))", "Automatic");
    BR_ANTIDERIV("(((3 x + 1) Log[x] - x^3 + x^2) Sqrt[x + Log[x]] - (2 x^2 - x - 1) Log[x] - 2 x^3 + x^2 + x)/"
                 "(x Log[x]^2 - (x^3 - 2 x^2) Log[x] - x^4 + x^3)", "Automatic");
    BR_EQ("Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x]", "-2/Sqrt[x + Log[x]]");
}

/* A certificate: Integrate::nonelem once; no elementary-only stage runs after it,
 * the integral stays unevaluated (no special-function form exists here). */
static void test_cascade_certificates(void) {
    BR_EQ("Check[Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x], \"msg\"]", "\"msg\"");
    BR_EQ("Quiet[Head[Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]]]", "Integrate");
    /* Trager certifies it non-elementary; the special-function stage still
     * runs and answers with its (verified) elliptic form */
    /* (the cascade HOLDS Integrate::nonelem and drops it when a later stage
     * answers, so a special-function answer comes without the message) */
    BR_EQ("Check[Integrate[5/((x - 3) Sqrt[x^3 - 2]), x]; \"ok\", \"msg\"]", "\"ok\"");
    BR_TRUE("Quiet[FreeQ[Integrate[5/((x - 3) Sqrt[x^3 - 2]), x], Integrate]]");
    /* a certified non-elementary integral still reaches the special-function
     * stage: Sqrt[Log[x]] has an Erfi form */
    BR_TRUE("Quiet[FreeQ[Integrate[Sqrt[Log[x]], x], Integrate]]");
}

/* FriCAS comparison C1: the cascade loses what its methods find.
 * C1.1 -- ParallelMixedSpecial returned Inactive[Integrate][f, x] (no progress
 *         at all) as a "complete" answer and hid Trager's certificate (35
 *         algebraic integrands of benchmark 256).
 * C1.2 -- a large tower integrand reaches the Risch stage before Linearity and
 *         DerivativeDivides grind (early probe), and a speculative Linearity
 *         split runs its pieces without the special-function tail; a Risch
 *         certificate skips the elementary-only PMT/Goursat stages. */
static void test_cascade_keeps_method_results(void) {
    /* A binomial Chebychev certifies non-elementary closes in its 2F1
     * (v0.6763, integrate_chebychev_hypergeometric): the held nonelem message
     * is dropped, as for Sqrt[Log[x]] -> Erfi.  Before, Roach's route to the
     * same 2F1 ran out of its budget, so the answer depended on machine speed. */
    BR_EQ("Check[Integrate[x^3/Sqrt[2 + x^6], x], \"msg\", {Integrate::nonelem}]",
          "(x^4 Hypergeometric2F1[1/2, 2/3, 5/3, -1/2 x^6])/(4 Sqrt[2])");
    BR_TRUE("With[{F = Quiet[Integrate[1/Sqrt[-1 + x^6], x]]}, FreeQ[F, Integrate] && "
            "AllTrue[{3/10, -7/10, 13/10, -2}, Abs[N[(D[F, x] - 1/Sqrt[-1 + x^6]) /. x -> #, 20]] < 10^-12 &]]");
    BR_TRUE("Quiet[FreeQ[Integrate[x^3/Sqrt[2 + x^6], x], Inactive]]");
    /* 55 s in Linearity before (elementary; Risch closes it in 10 ms) */
    BR_TRUE("TimeConstrained[With[{f = (-2 (1 + E^x) Log[E^x + x] Log[1 + Tanh[x]^2])/(E^x + x) - "
            "(2 Log[E^x + x]^2 Sech[x]^2 Tanh[x])/(1 + Tanh[x]^2)}, With[{F = Integrate[f, x]}, "
            "FreeQ[F, Integrate] && Abs[N[(D[F, x] - f) /. x -> 13/10, 20]] < 10^-10]], 20, False]");
    /* 55 s in a speculative Linearity split before (non-elementary); since v0.6691 LogByParts
     * closes it with a verified PolyLog answer (FriCAS's form too; 259 tan-rand-5, Campaign D7) */
    BR_TRUE("TimeConstrained[With[{f = x Log[Tan[x]] Tan[x] (1 + Tan[x]^2)}, With[{F = Integrate[f, x]}, "
            "!FreeQ[F, PolyLog] && FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]], 20, False]");
}

/* C4: Linearity distributes a sum factor before TrigReduce -- the TrigReduce
 * route gave a 47156-leaf Weierstrass answer for Tan[1 + x] (-I + Tan[1 + x]). */
static void test_linearity_distributes_first(void) {
    BR_TRUE("With[{f = Tan[1 + x] (-I + Tan[1 + x])}, With[{F = Integrate[f, x]}, "
            "LeafCount[F] < 40 && Abs[N[(D[F, x] - f) /. x -> 1/3, 20]] < 10^-12]]");
    BR_TRUE("TimeConstrained[Quiet[Integrate[Log[x] Tan[1 + x] (-I + Tan[1 + x]), x]]; True, 10, False]");
}

/* With the parameters admitted the Automatic cascade closes a parametric
 * Bronstein integrand; by default (Trager only) the Trager one. */
static void test_cascade_parameters(void) {
    BR_TRUE("With[{F = Integrate[1/((x - a) Sqrt[x^2 + 1]), x]},"
            " FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - 1/((x - a) Sqrt[x^2 + 1])]]");
    /* not elementary over Q(a): certified by the default cascade */
    /* (1/Sqrt[x^3 + a] is certified too, but the special-function stage then
     * answers with a verified HypergeometricPFQ form and the held message
     * drops; this one has no such form) */
    BR_EQ("Check[Integrate[1/((x - 2) Sqrt[x^3 + a]), x]; \"ok\", \"msg\", {Integrate::nonelem}]", "\"msg\"");
    /* a parametric Kummer piece inside ParallelMixedTower: its own integrator
     * first (3 s), so the compact three-log answer of the parameter-free run
     * comes back, not Trager's 257-leaf RootSum rendering (benchmark 258, cM-2-197) */
    BR_TRUE("With[{F = Integrate[2/(2 + a + E^(2 x))^(1/3), x]}, FreeQ[F, Integrate] && LeafCount[F] <= 130 &&"
            " PossibleZeroQ[D[F, x] - 2/(2 + a + E^(2 x))^(1/3)]]");
    /* ParallelMixed's log combine over Q(params): gathered by argument when
     * smaller; without parameters the identity */
    BR_TRUE("ParallelMixed`Private`pmtParamLogCombine[a Log[1 + x]/(2 + a) + 2 Log[1 + x]/(2 + a) + Log[x], x] === Log[x] + Log[1 + x]");
    BR_TRUE("ParallelMixed`Private`pmtParamLogCombine[Log[1 + x] + Log[1 + x], x] === 2 Log[1 + x]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = True}, With[{F = Integrate[Sqrt[a + Log[x]]/x, x]},"
            " FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - Sqrt[a + Log[x]]/x]]]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = True}, With[{F = Integrate[1/((x - a) Sqrt[x^2 + 1]), x]},"
            " FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - 1/((x - a) Sqrt[x^2 + 1])]]]");
}

/* A budget expiry declines: the cascade continues to the later stages. */
static void test_budgets(void) {
    /* a timeout inside a NESTED Integrate (the DerivativeDivides candidate bound)
     * once left the cascade depth raised for the session, silencing every later
     * Integrate::nonelem: the depth is now restored across the unwind */
    br_run("TimeConstrained[Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]) + Sqrt[Sin[x]]/(Sin[x]^2 + 1), x], 1/2, 0]; True");
    BR_EQ("Check[Integrate[Sqrt[Log[x]]/(1 + Log[x]), x], \"msg\"]", "\"msg\"");
    BR_EQ("Block[{$TragerCascadeBudget = 1/1000}, Head[Integrate[1/(x Sqrt[1 - x^3]), x]]] =!= Hold", "True");
    BR_TRUE("Block[{$BronsteinCascadeBudget = 1/1000},"
            " Module[{F = Integrate[1/(x Sqrt[Log[x]^2 + 1]), x]},"
            "  FreeQ[F, Integrate] || Head[F] === Integrate]]");
    BR_TRUE("Block[{$BronsteinCascadeBudget = Infinity},"
            " PossibleZeroQ[D[Integrate[1/(x Sqrt[Log[x]]), x], x] - 1/(x Sqrt[Log[x]])]]");
    /* An expired budget is not the last word: when no later elementary stage
     * closes the integrand, Trager is resumed with no budget (benchmark 263
     * cA-312-12: Trager decides it in ~7 s, and the cascade returned it
     * unevaluated whenever that took over the 10 s budget). */
    BR_TRUE("Block[{$TragerCascadeBudget = 1}, With[{f = (-2 + 2 x^6)^(5/6)/(1 + x^6)},"
            " With[{F = Integrate[f, x]}, FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]]]");
}

/* v0.6691: Linearity's special answers for elementary integrands go to the Risch
 * decision; stage 15c ExpRewrite (hyperbolic integrands in exponentials, c Log[g]
 * by parts with V = x); Erf/Erfi of an imaginary multiple. */
static void test_special_answers(void) {
    /* elementary by construction: no special head in the answer (260 one-elem-30, two-elem-45) */
    BR_TRUE("With[{f = -E^(2 x + x^2) - E^(2 x + x^2) x (2 + 2 x)}, With[{F = Integrate[f, x]}, "
            "FreeQ[F, Erf | Erfi] && PossibleZeroQ[D[F, x] - f]]]");
    BR_TRUE("With[{f = E^(x + x^2) + 1/(1 + x) + E^(x + x^2) x (1 + 2 x)}, With[{F = Integrate[f, x]}, "
            "FreeQ[F, Erf | Erfi] && PossibleZeroQ[D[F, x] - f]]]");
    /* a genuinely special sum keeps its special answer */
    BR_TRUE("!FreeQ[Integrate[E^(x^2) + 1/x, x], Erfi]");
    /* 15c: Erf, Ei and PolyLog answers FriCAS gives (259 tanh-rand-32, lim-rand-10, tan-rand-11) */
    BR_TRUE("With[{f = x^2 Tanh[x^2]/(1 + Tanh[x^2])}, With[{F = Integrate[f, x]}, !FreeQ[F, Erf] && PossibleZeroQ[D[F, x] - f]]]");
    BR_TRUE("With[{f = Log[1 + x]/(1 + Coth[x])}, With[{F = Integrate[f, x]}, !FreeQ[F, ExpIntegralEi] && PossibleZeroQ[D[F, x] - f]]]");
    BR_TRUE("With[{f = Log[Tan[x]/x]}, With[{F = Integrate[f, x]}, !FreeQ[F, PolyLog] && PossibleZeroQ[D[F, x] - f]]]");
    /* the imaginary-argument rules */
    BR_EQ("{Erf[I x], Erfi[I x], Erf[-I x], Erf[2 I]}", "{I Erfi[x], I Erf[x], -I Erfi[x], I Erfi[2]}");
    BR_TRUE("Head[Erf[(1 + I) x]] === Erf");
    /* stage 02's rationality probe ran Together on a transcendental integrand for the whole budget
     * (259 tan-elem-26: a 60 s timeout; RischTranscendental closes it in 0.1 s) */
    BR_TRUE("TimeConstrained[With[{f = -2*Csc[1 + x]^2*Log[1 + Tan[1 + x]^2] - (E^Tan[1 + x]^2*x*Log[x]*Sec[1 + x]^2)/(1 + Tan[1 + x])^2 + E^Tan[1 + x]^2/(1 + Tan[1 + x]) + (E^Tan[1 + x]^2*Log[x])/(1 + Tan[1 + x]) + (2*E^Tan[1 + x]^2*x*Log[x]*Sec[1 + x]^2*Tan[1 + x])/(1 + Tan[1 + x]) + (4*Sec[1 + x]^2)/(1 + Tan[1 + x]^2)}, With[{F = Integrate[f, x]}, "
            "FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]], 20, False]");
    /* the Meijer-G route keeps no additive constant */
    BR_EQ("Integrate[E^(-1/Log[x])/(x Log[x]^(3/2)), x]", "-Sqrt[Pi] Erf[1/Sqrt[Log[x]]]");
}

/* The nested-radical stage (try_trager_nested, just before ParallelMixedTower):
 * Trager through the unnesting pre-pass on what the earlier stages left open,
 * ParallelMixedTower offered a short budget to beat its answer.  The early
 * Trager stage still keeps nested radicals out. */
static void test_nested_stage(void) {
    BR_FALSE("Integrate`CascadeGateQ[\"Trager\", Sqrt[2 x^2 + Sqrt[4 x^4 + 3]], x]");
    /* unevaluated before the stage (a conic in x^2 under a square root) */
    BR_ANTIDERIV("Sqrt[2 x^2 + Sqrt[4 x^4 + 3]]", "Automatic");
    BR_ANTIDERIV("1/((4 x^4 + 3) Sqrt[Sqrt[4 x^4 + 3] - 2 x^2])", "Automatic");
    /* a radical constant beside the nested radical (Trager's constant field):
       ParallelMixedTower ground for 30 s and more on it */
    BR_TRUE("TimeConstrained[With[{f = (Sqrt[2] x^3 - Sqrt[2 x^6 - 1])^(1/3)}, With[{F = Integrate[f, x]}, "
            "FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]], 60, False]");
    /* ParallelMixedTower's smaller answer is kept: 66 leaves, against 262 for
       Trager's own form of the same antiderivative */
    BR_TRUE("LeafCount[Integrate[Sqrt[1 + Sqrt[1 + x^2]], x]] <= 66");
    /* the earlier stages keep their answers: DerivativeDivides closes this one */
    BR_EQ("Integrate[1/Sqrt[x + Sqrt[x]], x]",
          "2 (Sqrt[Sqrt[x] + x] - 1/2 Log[1 + 2 Sqrt[x] + 2 Sqrt[Sqrt[x] + x]])");
    /* a certificate after unnesting: (x + Sqrt[x])^(1/3) is not elementary */
    BR_EQ("Check[Integrate[(x + Sqrt[x])^(1/3), x], \"msg\"]", "\"msg\"");
}

/* The nested-radical stage's expiry defers, as the early stage's does
 * (cascade order PMT): ParallelMixedTower's probe, then Trager resumed with no budget,
 * then ParallelMixedTower in full.  Trager answers this one in 10.6 s, just
 * past its 10 s budget; the expiry used to be a decline, ParallelMixedTower's
 * full run (45 s to fail) came next, and the cascade timed out at 40 s.  Now
 * about 30 s on a quiet machine; the bound leaves room for a loaded one, and
 * the verification runs outside it. */
static void test_nested_stage_expiry(void) {
    BR_TRUE("With[{f = x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])},"
            " With[{F = TimeConstrained[Integrate[f, x], 120, $Aborted]},"
            "  FreeQ[F, Integrate | $Aborted] && PossibleZeroQ[D[F, x] - f]]]");
}

/* The stage order must not move answers between stages: a fixed set answered
 * by the early stages, ParallelMixedTower, Trager and the nested-radical
 * stage, with the leaf counts they had before the expiry deferral. */
static void test_stage_order_fixed_answers(void) {
    static const char* const cases[][2] = {
        { "Sqrt[Tan[x]]", "96" },                    /* ParallelMixedTower (SplitSpecials) */
        { "x Log[x] Sqrt[1 + x]", "62" },   /* 71 before the canonical logands (R4-E05: -8/15 ArcTanh[1/Sqrt[1 + x]]) */
        { "E^x Sqrt[1 + E^x]", "13" },
        { "x/(1 + x^4)^(1/3)", "22" },               /* the special-function tail */
        { "Sqrt[1 + Sqrt[1 + x^2]]", "54" },         /* nested stage, ParallelMixedTower's probe */
        { "Sqrt[2 x^2 + Sqrt[4 x^4 + 3]]", "66" },   /* nested stage, Trager (70 before the continuity repair of RootSumPresent.m) */
        { "1/Sqrt[x + Sqrt[x]]", "41" },             /* DerivativeDivides */
        { "1/(x Sqrt[1 - x^3])", "25" },             /* ArcTanh[2 Sqrt[1 - x^3]/(x^3 - 2)]/3, real for x < 1 (16 leaves before v0.7338, complex for x < 0) */
    };
    char buf[512];
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        snprintf(buf, sizeof buf,
                 "With[{f = %s}, With[{F = Integrate[f, x]}, If[FreeQ[F, Integrate] && "
                 "PossibleZeroQ[D[F, x] - f], LeafCount[F], F]]]", cases[i][0]);
        BR_EQ(buf, cases[i][1]);
    }
}

/* Adversarial B03: an algebraic constant (Sqrt[3], I) kept the integrand out
 * of every Trager stage of the cascade, and Automatic returned it unevaluated
 * with no message although Method -> "Trager" answers in under a second.  The
 * early stage still keeps constants out (trager_reject above); stage "18b"
 * takes them after every other stage that answers, so it displaces no answer. */
static void test_algebraic_constant_stage(void) {
    static const char* const fs[] = {
        "Together[D[Log[1 - 2 Sqrt[x^3 - 2 x^2]] + Sqrt[3]/2 Log[3 + x - 2 Sqrt[x^3 - 2 x^2]], x]]",
        "Together[D[I Log[x + Sqrt[x^3 + 2]] + Sqrt[x^3 + 2]/x, x]]", NULL };
    char buf[1024];
    for (int i = 0; fs[i]; i++) {
        snprintf(buf, sizeof buf,
                 "TimeConstrained[With[{f = %s}, With[{F = Integrate[f, x]}, "
                 "FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]], 120, False]", fs[i]);
        BR_TRUE(buf);
    }
    /* the early gates are unchanged */
    BR_FALSE("Integrate`CascadeGateQ[\"Trager\", I Sqrt[x^3 + 1], x]");
    BR_FALSE("Integrate`CascadeGateQ[\"Bertrand\", Sqrt[3]/Sqrt[x^3 + 1], x]");
}

/* Adversarial B06: an ArcTan kept beside a RootSum was not continuity-repaired
 * (RootSumPresent.m), so the cascade's answer (GeneralisedGunther's, held
 * against Trager's) jumped by Pi/(8 Sqrt[14]) at the zero of
 * 1 + 21 x + 39 x^2 + 51 x^3 on the real domain of f, where f is smooth. */
static void test_arctan_beside_rootsum_repaired(void) {
    BR_TRUE("TimeConstrained[Module[{f = -((48492 + 81/x^10 + 882/x^9 + 5589/x^8 + 25272/x^7 + 75890/x^6"
            " + 148716/x^5 + 192669/x^4 + 194108/x^3 + 192471/x^2 + 146598/x)/((-89280 + 672/x^10 + 3984/x^9"
            " + 5616/x^8 - 60864/x^7 - 411648/x^6 - 1209888/x^5 - 2036992/x^4 - 2092240/x^3 - 1301136/x^2"
            " - 466464/x)*Sqrt[-9 - x^(-3) - 3/x^2 - 3/x]*x^2)), F, a = -17/60},"
            " F = Integrate[f, x];"
            " FreeQ[F, Integrate] && AllTrue[{-6/100, -1/20, -3/100}, Function[t,"
            "  Abs[N[(F /. x -> t) - (F /. x -> a), 30] - NIntegrate[f, {x, a, t}, WorkingPrecision -> 30]] < 10^-12]]],"
            " 180, False]");
}

#include <string.h>
#include <time.h>

/* Built once and registered as several ctest groups (tests/CMakeLists.txt, as
 * the trager_param_round3 suites are), so that each stays well under
 * test_utils.h's 120 s alarm in a parallel run: the whole suite took 110 s
 * alone at load 15 and timed out in the full tier.  `all` (no argument) runs
 * every group.  Each function prints its CPU time on stderr. */
#define CT_GROUP(grp, fn) do { if (all || strcmp(g, (grp)) == 0) { clock_t c0_ = clock(); fn(); \
    fprintf(stderr, "  %-40s %6.2f s\n", #fn, (double)(clock() - c0_) / CLOCKS_PER_SEC); } } while (0)

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    br_init();
    CT_GROUP("gates", test_gates);
    CT_GROUP("gates", test_cascade_closes);
    CT_GROUP("gates", test_cascade_certificates);
    CT_GROUP("gates", test_cascade_keeps_method_results);
    CT_GROUP("gates", test_linearity_distributes_first);
    CT_GROUP("gates", test_cascade_parameters);
    CT_GROUP("gates", test_budgets);
    CT_GROUP("gates", test_special_answers);
    /* CPU seconds alone (2026-12-13): gates 9, stages 14.5, expiry 42,
     * constants 10; the whole suite 75 CPU s, 110 s elapsed at load 15 */
    CT_GROUP("stages", test_nested_stage);
    CT_GROUP("stages", test_stage_order_fixed_answers);
    CT_GROUP("stages", test_algebraic_constant_stage);
    CT_GROUP("expiry", test_nested_stage_expiry);
    CT_GROUP("constants", test_arctan_beside_rootsum_repaired);
    BR_DONE("integrate_cascade_trager_bronstein_tests");
    return 0;
}
