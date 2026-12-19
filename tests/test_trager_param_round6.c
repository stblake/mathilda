/* test_trager_param_round6.c
 *
 * Trager over Q(params), round 6 (docs/notes/TRAGER_PARAMETERS.md, section
 * 33): the three blockers to full support of integrands over
 * Q(theta)(params)(x), one ctest group each:
 *
 *   "constants" (A)  certificates with algebraic constants beside parameters
 *                    on GENERAL curves: Theorem GC' (ConstPoint.m,
 *                    generalConstPointCertificate) at a good point
 *                    (p0, theta) over Q(theta), and the trace certificate
 *                    over Q(constants) (Lemma T0, generalTraceCertificate);
 *   "locus"     (B)  the constants in canonical form before they become
 *                    parameters (constCanonicalForm): section 27.5's
 *                    integrand answered; a genuine special locus still
 *                    declines, never certified;
 *   "speed"     (C)  the nr/gp families over Q(params).
 *
 * Load-independent: no assertion on time; leaf counts only with a margin
 * above the measured value.  Answers are checked by PossibleZeroQ and
 * numerically at random complex points and parameter values (r6Num).
 */
#include "trager_test_utils.h"

#include <string.h>
#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        /* {seconds, LeafCount, verified, result} of the pinned worker */
        "r6Run[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[f, x]];"
        "  {t, LeafCount[r], !ListQ[r] && FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        /* a NonElementary verdict that holds at the constants' values */
        "r6GC[f_] := Module[{r = Integrate`Trager[f, x]},"
        "  MatchQ[r, {\"not elementary\", s_String /; StringContainsQ[s, \"Theorem GC\"]}]]; "
        "r6Num[f_, F_] := Module[{ps = Complement[Cases[{f}, s_Symbol /; Context[s] =!= \"System`\", Infinity], {x}], d = D[F, x] - f},"
        "  AllTrue[Range[3], Function[k, Module[{pt = Append[Thread[ps -> (Table[(13 i + 7 k)/(5 + i + k), {i, Length[ps]}])],"
        "      x -> (11 k + 3)/(7 + k) + I (2 k + 1)/(3 + k)]}, Abs[N[d /. pt, 30]] < 10^-15]]]]; "
        "True");
    free(r);
}

/* ---- A. certificates with constants on general curves ------------------- */

static void test_constants(void) {
    /* the canonical case of section 32.3: a decline before round 6 */
    TR_TRUE("r6GC[1/((x - b) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])]");
    /* the content of Dn in z vanishes at s = Sqrt[2]: its primitive part */
    TR_TRUE("r6GC[1/((x - b) Sqrt[x + Sqrt[2] Sqrt[x^3 + 1]])]");
    /* the trace certificate over Q(constants) (Lemma T0), no parameter:
     * the Q-basis construction over the splitting field before */
    TR_TRUE("MatchQ[Integrate`Trager[1/((x - 4) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]]), x],"
            " {\"not elementary\", s_String /; StringContainsQ[s, \"trace functional\"]}]");
    /* answers are unchanged */
    TR_TRUE("Module[{f = D[Log[x + Sqrt[Sqrt[2] + Sqrt[x^3 + b]]], x], r}, r = r6Run[f]; r[[3]] && r6Num[f, r[[4]]]]");
    /* the switch: the former decline, never a certificate */
    TR_TRUE("Module[{r}, tragerOption[\"ConstPointGeneral\"] = False;"
            " r = Integrate`Trager[1/((x - b) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]]), x];"
            " tragerOption[\"ConstPointGeneral\"] = True;"
            " MatchQ[r, {\"implementation incomplete\", _}]]");
    /* the hook is off outside tragerConstantsAsParameters' second run */
    TR_TRUE("Block[{tragerConstPoint = None}, !generalConstPointActiveQ[<|\"genus\" -> 3|>]]");
}

/* the slower half of group A, its own process (the per-process alarm) */
static void test_constants2(void) {
    /* a cubic constant: the denominator over Q(2^(1/3)) is a norm */
    TR_TRUE("r6GC[1/((x - b) Sqrt[2^(1/3) + Sqrt[x^3 + 1]])]");
    /* kind (i): a pole at infinity at the point and over Q(p, s) */
    TR_TRUE("r6GC[1/(x^2 Sqrt[Sqrt[2] + Sqrt[x^3 + b]])]");
}

/* ---- B. constants in canonical form; the special locus ------------------ */

static void test_locus(void) {
    /* section 27.5: the coefficient 1/(Sqrt[2] - 1) - 1 - Sqrt[2] is 0, the
     * integral is elementary; it declined before round 6 */
    TR_TRUE("Module[{f = b/(x Sqrt[x^3 + (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 + b^2]), r},"
            " r = r6Run[f]; r[[3]] && r[[2]] <= 60 && r6Num[f, r[[4]]]]");
    /* the canonical form itself: the same function, without the constant */
    TR_TRUE("Module[{f = b/(x Sqrt[x^3 + (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 + b^2]), g},"
            " g = constCanonicalForm[f, x];"
            " FreeQ[g, Sqrt[2]] && Abs[N[(g - f) /. {x -> 37/17 + I/3, b -> 5/3}, 40]] < 10^-30]");
    /* a zero constant factor in front of a non-elementary general-curve piece */
    TR_TRUE("Module[{f = (1/(Sqrt[2] - 1) - 1 - Sqrt[2])/((x - b) Sqrt[Sqrt[3] + Sqrt[x^3 + 1]]) +"
            " D[Log[x + Sqrt[x^3 + b]], x], r}, r = r6Run[f]; r[[3]]]");
    /* nothing to do: f itself (no constant, or nothing smaller) */
    TR_TRUE("constCanonicalForm[1/((x - b) Sqrt[x^3 + Sqrt[2]]), x] === 1/((x - b) Sqrt[x^3 + Sqrt[2]])");
    TR_TRUE("constCanonicalForm[1/((x - b) Sqrt[x^3 + 1]), x] === 1/((x - b) Sqrt[x^3 + 1])");
    /* a GENUINE special locus: (0, b) has order 3 on y^2 = x^3 + 2 x^2 +
     * 2 Sqrt[2] b x + b^2 (A = C^2/(4 b^2) at s = Sqrt[2]), not for generic s.
     * Never a NonElementary */
    TR_TRUE("!MatchQ[Integrate`Trager[b/(x Sqrt[x^3 + 2 x^2 + 2 Sqrt[2] b x + b^2]), x], {\"not elementary\", _}]");
    /* the switch */
    TR_TRUE("Module[{r}, tragerOption[\"ConstantsCanonical\"] = False;"
            " r = Integrate`Trager[b/(x Sqrt[x^3 + (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 + b^2]), x];"
            " tragerOption[\"ConstantsCanonical\"] = True; ListQ[r] && !MatchQ[r, {\"not elementary\", _}]]");
}

/* ---- C. speed of the nr/gp families ------------------------------------- */

static void test_speed(void) {
    /* section 32.3 item 4: over 300 s in the general engine over Q(a); now
     * the integrand's own logarithms (kummerOwnLogandCombination), proved */
    TR_TRUE("Module[{f = 2 D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x] + D[Log[Sqrt[a + Sqrt[x^3 + 1]] - x^2], x], r},"
            " r = r6Run[f]; r[[3]] && r[[2]] <= 60 && r6Num[f, r[[4]]]]");
    TR_TRUE("Module[{f = D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x] - 3 D[Log[1 + x Sqrt[a + Sqrt[x^3 + 1]]], x]/2, r},"
            " r = r6Run[f]; r[[3]] && r[[2]] <= 60 && r6Num[f, r[[4]]]]");
    /* the screen itself: the coefficients found, and nothing when f is not
     * such a combination (a non-elementary integrand) */
    TR_TRUE("Block[{tragerParams = {a}}, With[{L1 = x + Sqrt[a + Sqrt[x^3 + 1]], L2 = 1 + x Sqrt[x^3 + a]},"
            " kummerOwnLogand[2 D[L1, x]/L1 - D[L2, x]/(3 L2), None, x] === 2 Log[L1] - Log[L2]/3]]");
    TR_TRUE("Block[{tragerParams = {a}}, kummerOwnLogand[1/(x + Sqrt[a + Sqrt[x^3 + 1]]) + 1/(x - Sqrt[x^3 + a]), None, x] === None]");
    /* the general engine's answers are unchanged where the screen declines */
    TR_TRUE("Module[{r = r6Run[D[x Sqrt[a + Sqrt[x^3 + 1]], x]]}, r[[3]] && r[[2]] <= 40]");
    TR_TRUE("MatchQ[Integrate`Trager[1/((x - 2) Sqrt[a + Sqrt[x^3 + 1]]), x], {\"not elementary\", _}]");
}

#define T6_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-34s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* four groups, one ctest each (the alarm of test_utils.h is per process) */
/* M9: the direct TragerIntegrate entry outside Integrate gets the general
 * engine (as Integrate`Trager at the prompt does: R4-C05), and a decline
 * reason says why the engine gave no answer only when that is true; the
 * certificate on a general curve with constants names Theorem GC'. */
static void test_m9(void) {
    TR_TRUE("Integrate`InsideQ[] === False");
    TR_TRUE("Trager`TragerIntegrate[1/((x - 2) Sqrt[2 + Sqrt[x^3 + 1]]), x] === Integrate`Trager[1/((x - 2) Sqrt[2 + Sqrt[x^3 + 1]]), x] &&"
            " First[Trager`TragerIntegrate[1/((x - 2) Sqrt[2 + Sqrt[x^3 + 1]]), x]] === \"not elementary\"");
    TR_TRUE("MatchQ[Trager`TragerIntegrate[1/((x - b) Sqrt[a + Sqrt[x^3 + 1]]), x, \"Trager\"], {\"not elementary\", _String}]");
    /* the engine off: the reason says so, and how to turn it on */
    TR_TRUE("MatchQ[Block[{Trager`$GeneralCurves = False}, Trager`TragerIntegrate[1/((x - 2) Sqrt[2 + Sqrt[x^3 + 1]]), x]],"
            " {\"implementation incomplete\", s_String /; StringContainsQ[s, \"nested radicals\"] &&"
            "   StringContainsQ[s, \"general-curve engine is off\"] && !StringContainsQ[s, \"does not take symbolic parameters\"]}]");
    TR_TRUE("MatchQ[Block[{Trager`$GeneralCurves = False}, Trager`TragerIntegrate[1/((x - b) Sqrt[a + Sqrt[x^3 + 1]]), x]],"
            " {\"implementation incomplete\", s_String /; StringContainsQ[s, \"over Q(parameters)\"] &&"
            "   StringContainsQ[s, \"general-curve engine is off\"] && !StringContainsQ[s, \"does not take symbolic parameters\"]}]");
    TR_TRUE("MatchQ[Block[{Trager`$GeneralCurves = False}, Trager`TragerIntegrate[1/(x (x^3 + a)^(1/3) Sqrt[x + 1]), x]],"
            " {\"implementation incomplete\", s_String /; StringContainsQ[s, \"radical compositum\"] &&"
            "   StringContainsQ[s, \"general-curve engine is off\"]}]");
    /* Theorem GC' on the general curve, GC on the radical one */
    TR_TRUE("MatchQ[Trager`TragerIntegrate[1/((x - b) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]]), x],"
            " {\"not elementary\", s_String /; StringContainsQ[s, \"(Theorem GC')\"]}]");
    TR_TRUE("MatchQ[Integrate`Trager[1/((x - b) Sqrt[x^3 + Sqrt[2]]), x], {\"not elementary\", s_String /; StringContainsQ[s, \"(Theorem GC)\"]}]");
}

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    if (all || strcmp(g, "constants") == 0) T6_TIMED(test_constants);
    if (all || strcmp(g, "constants2") == 0) T6_TIMED(test_constants2);
    if (all || strcmp(g, "locus") == 0) T6_TIMED(test_locus);
    if (all || strcmp(g, "speed") == 0) T6_TIMED(test_speed);
    if (all || strcmp(g, "m9") == 0) T6_TIMED(test_m9);
    printf("trager_param_round6 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
