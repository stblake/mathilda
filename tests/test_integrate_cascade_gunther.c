/* test_integrate_cascade_gunther.c -- the GeneralisedGunther stage ("08a+") of
 * the Automatic Integrate cascade, just before Trager.
 *
 *   Integrate`CascadeGateQ["GeneralisedGunther", f, x]   the structural gate
 *   $GuntherCascadeBudget                                 the budget (2 CPU s)
 *
 * Checked: a non-radical integrand never reaches the stage (the package is not
 * even loaded); an integrand on which Trager runs out of budget is answered
 * fast under plain Integrate[f, x]; an integrand GeneralisedGunther declines
 * still reaches Trager and gets the answer it got before the stage existed; an
 * expired budget is a decline, not the end of the cascade.
 */
#include "bronstein_test_utils.h"
#include "symtab.h"

static const char* const gate_accept[] = {
    "1/((2 + x^3)^(1/3) (1 + x^6))", "(x - 1)/((x + 2) Sqrt[x^3 - 1])", "x^(1/3)/(1 + Sqrt[x])",
    "Sqrt[(x + 1)/(x - 1)]", "(x^4 + 1)^(-1/4)", "x/(1 + x^2)^(3/2)", "(x^5 + x + 1)^(2/7)/x", NULL };
static const char* const gate_reject[] = {
    /* no radical, not algebraic, or an algebraic constant */
    "x^2 + 1", "1/(x^2 + 1)", "Sin[x]^2", "E^x Sqrt[x]", "Log[x] Sqrt[x^2 + 1]", "Sqrt[2] x^(1/2)",
    "1.5 Sqrt[x]", "x^Pi",
    /* two radicands, or nested radicals: Trager's (or the nested stage's) */
    "Sqrt[x] + Sqrt[x + 1]", "Sqrt[x^2 + 1] (x + 1)^(1/3)", "Sqrt[1 + Sqrt[x]]",
    /* a symbolic parameter: only when $CascadeParameters names the stage */
    "1/Sqrt[x^3 + a]", NULL };

/* Non-radical integrands skip the stage: first, so that the package is still
 * unloaded -- the gate is structural and costs no load. */
static void test_skips_without_load(void) {
    br_run("Integrate[Sin[x]^2, x]; Integrate[x^2 E^x, x]; Integrate[1/(x^4 + 1), x];"
           " Integrate[Sqrt[x] + Sqrt[x + 1], x]; Integrate[Log[x] Sqrt[x], x]");
    BR_EQ("Length[DownValues[GeneralisedGunther`GuntherIntegrate]]", "0");
}

static void test_gate(void) {
    char buf[512];
    for (int i = 0; gate_accept[i]; i++) {
        snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"GeneralisedGunther\", %s, x]", gate_accept[i]);
        BR_TRUE(buf);
    }
    for (int i = 0; gate_reject[i]; i++) {
        snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"GeneralisedGunther\", %s, x]", gate_reject[i]);
        BR_FALSE(buf);
    }
    BR_TRUE("Block[{Integrate`$CascadeParameters = {\"GeneralisedGunther\"}},"
            " Integrate`CascadeGateQ[\"GeneralisedGunther\", 1/Sqrt[x^3 + a], x]]");
    BR_TRUE("Block[{Integrate`$CascadeParameters = True},"
            " Integrate`CascadeGateQ[\"GeneralisedGunther\", 1/Sqrt[x^3 + a], x]]");
    BR_EQ("$GuntherCascadeBudget", "2");
    br_assertions++;
    if (!symtab_get_docstring("$GuntherCascadeBudget")) {
        fprintf(stderr, "FAIL: $GuntherCascadeBudget has no docstring\n");
        exit(1);
    }
}

/* Benchmark 265 G-welz-welz-020: Trager runs out of its 30 s there; before
 * the stage the Automatic cascade took 11.7 s on it (Trager's 10 s budget,
 * then a later stage); GeneralisedGunther answers in about 0.2 s, real.
 * (G-unit-unit-020, the first choice, is answered as fast but keeps a
 * RootSum, so the stage now holds it and lets Trager try for a real form.) */
static void test_answers_fast(void) {
    BR_TRUE("With[{f = (x^7 (2 + x^3)^(4/3))/(1 + x^3)}, With[{t = Timing[Integrate[f, x]]},"
            " t[[1]] < 5 && FreeQ[t[[2]], Integrate | RootSum] && PossibleZeroQ[D[t[[2]], x] - f]]]");
}

/* A sum of two pullbacks with shared poles: GeneralisedGunther declines in
 * ~0.1 s and the cascade goes on to Trager, which gives the answer the cascade
 * gave before the stage existed -- up to its first ArcTan, which the continuity
 * repair now writes on the parameter t = x/(1 + x^3)^(1/3) (fix C04):
 * ArcTan[(1 + 2^(2/3) t)/Sqrt[3]], 187 leaves where the rotation it chose
 * before had 216; both continuous on x > -1. */
static void test_decline_reaches_trager(void) {
    const char* f = "-(x^2 + 1)/((x^3 + 2) (x^3 + 1)^(1/3))";
    char buf[2048];
    snprintf(buf, sizeof buf, "Integrate`CascadeGateQ[\"GeneralisedGunther\", %s, x]", f);
    BR_TRUE(buf);
    snprintf(buf, sizeof buf, "Integrate`GeneralisedGunther[%s, x]", f);
    BR_EQ(buf, "$Failed");
    /* correct, no larger than the 187-leaf form, and continuous on x > -1
     * (no step between samples beyond what the integrand allows).  Since
     * v0.7311 the ArcTanh term is presented as an equal Log (177 leaves). */
    snprintf(buf, sizeof buf,
             "With[{g = Integrate[%s, x], f = %s},"
             " LeafCount[g] <= 187 && FreeQ[g, Integrate | RootSum] &&"
             " Max[Table[Abs[N[(D[g, x] - f) /. x -> p, 30]], {p, {2/7, 5/3 + I/4, -3/7 + I}}]] < 10^-20 &&"
             " Max[Abs[Differences[N[g /. x -> # & /@ Range[-99/100, 10, 1/50], 20]]]] < 0.13]", f, f);
    BR_TRUE(buf);
}

/* A real answer beats a RootSum: GeneralisedGunther's answer to FriCAS corpus
 * evensub-005 kept a RootSum of degree 4 (61 leaves), so it was only held and
 * Trager's real ArcTan + ArcTanh (79 leaves) returned.  Its residue polynomial
 * has complex roots in #^2, which the shared presentation now writes in real
 * radicals by half angles (RootSumPresent.m, adversarial C06): Gunther's own
 * answer is real, ArcTan[(1 + x^2)/Sqrt[1 + x^4]]/2 - ArcTanh[...]/(2 Sqrt[3]),
 * 53 leaves.  With Trager's budget (nearly) gone the cascade still answers. */
static void test_real_beats_rootsum(void) {
    const char* f = "x/((x^4 + x^2 + 1) Sqrt[x^4 + 1])";
    char buf[1024];
    snprintf(buf, sizeof buf, "With[{F = Integrate`GeneralisedGunther[%s, x]}, FreeQ[F, RootSum | Complex] &&"
             " PossibleZeroQ[D[F, x] - (%s)] && LeafCount[F] < 70]", f, f);
    BR_TRUE(buf);
    snprintf(buf, sizeof buf,
             "With[{F = Integrate[%s, x]}, FreeQ[F, RootSum | Integrate] && !FreeQ[F, ArcTan] &&"
             " PossibleZeroQ[D[F, x] - (%s)]]", f, f);
    BR_TRUE(buf);
    snprintf(buf, sizeof buf,
             "Block[{$TragerCascadeBudget = 1/10^6}, With[{F = Integrate[%s, x]},"
             " FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - (%s)]]]", f, f);
    BR_TRUE(buf);
}

/* An expired budget declines and the cascade continues: the answer is still
 * found (by Trager or a later stage), never left unevaluated. */
static void test_budget_expiry_continues(void) {
    BR_TRUE("Block[{$GuntherCascadeBudget = 1/10^6}, With[{f = (x - 1)/((x + 2) Sqrt[x^3 - 1])},"
            " With[{F = Integrate[f, x]}, FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]]]");
}

int main(void) {
    br_init();
    test_skips_without_load();
    test_gate();
    test_answers_fast();
    test_decline_reaches_trager();
    test_real_beats_rootsum();
    test_budget_expiry_continues();
    BR_DONE("integrate_cascade_gunther_tests");
    return 0;
}
