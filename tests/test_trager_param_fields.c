/* test_trager_param_fields.c
 *
 * Trager over Q(params), round 2 (docs/notes/TRAGER_PARAMETERS.md, sections
 * 9-12):
 *
 *   - residue fields Q(p)[t]/(mu) whose minimal polynomial involves the
 *     parameters (Q(a)[t]/(t^6 - a)) in the FLINT ffield ring
 *     (ff_fnx_ctx_init_param), and inverses modulo mu by the adjugate
 *     (fnAdjugateInverse).  The degree-6 radical (x^2 + b)/x (x^4 + a)^(1/6)
 *     timed out at 60 s; it is certified in seconds.
 *     tragerOption["NativeParamExtension"] / ["AdjugateInverse"] -> False
 *     restore the former routes, and differentials compare them;
 *   - composita over Q(params) with a radical sum in the denominator: the
 *     denominator cleared in the Kummer ring (KummerRationalize) and the
 *     Kummer split taken over one radical each, with a screen for the
 *     certificate of one piece (tragerOption["KummerRationalize"]);
 *   - an answer over Q(kappa), kappa^2 = a, mapped back through RootSums
 *     with their bodies evaluated (no (Sqrt[a])^2 left);
 *   - GenerateConditions -> True on an indefinite integral with parameters:
 *     ConditionalExpression[F, c_1 != 0 && ...] with the exceptional locus of
 *     Trager`GenericConditions (Theorem C).
 * Fixtures carry time and LeafCount bounds.
 */
#include "trager_test_utils.h"

#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        /* {seconds, LeafCount, verified, result} under Method -> "Trager" */
        "tfRun[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate[f, x, Method -> \"Trager\"]];"
        "  {t, LeafCount[r], FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        "tfRaw[f_] := Integrate`Trager[f, x]; "
        "tfTimed[e_] := AbsoluteTiming[e]; SetAttributes[tfTimed, HoldAll]; "
        /* the nested example, defined first so that its parameters are Global`
         * symbols (a later first use of c resolves through Trager`Private`) */
        "tfNr7F = Sqrt[b - a x^2 + c x Sqrt[a x^2 - b]]/(b + a x^2)^2; "
        "True");
    free(r);
}

static void test_param_extension_kernels(void) {
    /* division with remainder over Q(a)[t]/(t^6 - a): the kernel answers
     * (it declined every mu with a parameter before) and the identity holds */
    TR_TRUE("Module[{F = fieldFn[{a}, {t, t^6 - a, None}], A, B, qr},"
            " A = kc[F, (x^3 + t x + a)^5 (x - t^2)]; B = kc[F, (x^2 + a t x + 1)^2];"
            " qr = FLINT`PolynomialQuotientRemainder[A, B, x, Sequence @@ nativeOpts[F]];"
            " ListQ[qr] && kc[F, qr[[1]] B + qr[[2]] - A] === 0 && Exponent[qr[[2]], x] < 4]");
    /* the gcd over Q(a)[t]/(t^3 - a t - 1) and Q(a, b)[t]/(t^3 + a/(b + 1) t - b),
     * against the package route */
    TR_TRUE("Module[{F = fieldFn[{a}, {t, t^3 - a t - 1, None}], p, q, g1, g2},"
            " p = Expand[(x - t) (x^2 + a x + t^2) (x + 1)]; q = Expand[(x - t) (x^2 + a x + t^2) (x - a)];"
            " g1 = kGCD[F, p, q, x];"
            " tragerOption[\"NativeParamExtension\"] = False; g2 = kGCD[F, p, q, x];"
            " tragerOption[\"NativeParamExtension\"] = True;"
            " kc[F, g1 - g2] === 0 && Exponent[g1, x] === 3]");
    TR_TRUE("Module[{F = fieldFn[{a, b}, {t, t^3 + a/(b + 1) t - b, None}]},"
            " kGCD[F, Expand[(x - t)^2 (x + b t)], Expand[(x - t) (x - a)], x] === x - t]");
    TR_TRUE("Module[{F = fieldFn[{a}, {t, t^3 - a t - 1, None}], r = Expand[(x - a) (x - t^2)], p, eg},"
            " p = Expand[(x - t) (x^2 + a x + t^2) (x + 1)]; eg = kExtGCD[F, p, r, x];"
            " eg[[1]] === 1 && kc[F, eg[[2]] p + eg[[3]] r - 1] === 0]");
    /* the ring declines a rational root (degree 1): the package route */
    TR_TRUE("Head[FLINT`PolynomialQuotientRemainder[x^2 + t, x + a, x, \"Parameters\" -> {a}, Extension -> {t, t - a}]]"
            " === FLINT`PolynomialQuotientRemainder");
}

static void test_adjugate_inverse(void) {
    /* den c = d mod mu, d free of t */
    TR_TRUE("Module[{mu = t^3 - t^2 + 4 a t/(4 + 27 a) - a^2/(4 + 27 a), den = 1 + a t + (a^2 - 1) t^2, r},"
            " r = fnAdjugateInverse[den, mu, t];"
            " FreeQ[r[[2]], t] && Together[PolynomialRemainder[Together[den r[[1]] - r[[2]]],"
            "   Numerator[Together[mu]], t]] === 0]");
    TR_TRUE("fnAdjugateInverse[t - 2, t^2 - 4, t] === None");
    /* the field arithmetic is the same either way */
    TR_TRUE("Module[{F = fieldFn[{a}, {t, t^3 - a t - 1, None}], e1, e2},"
            " e1 = kc[F, (x + 1)/(1 + a t^2)];"
            " tragerOption[\"AdjugateInverse\"] = False; e2 = kc[F, (x + 1)/(1 + a t^2)];"
            " tragerOption[\"AdjugateInverse\"] = True; e1 === e2]");
}

static void test_degree6_radicals(void) {
    /* n5-03: TIMEOUT (60 s) at v0.7070 */
    TR_TRUE("Module[{t, r}, {t, r} = tfTimed[tfRaw[(x^2 + 1)/x (x^4 + a)^(1/6)]];"
            " t < 30 && MatchQ[r, {\"not elementary\", _}]]");
    TR_TRUE("Module[{t, r}, {t, r} = tfTimed[tfRaw[(x^2 + b)/x (x^4 + a)^(1/6)]];"
            " t < 30 && MatchQ[r, {\"not elementary\", _}]]");
    /* the baseline keeps its verdict */
    TR_TRUE("MatchQ[tfRaw[(x^2 + 1)/x (x^4 + 2)^(1/6)], {\"not elementary\", _}]");
    /* a cubic residue polynomial over Q(a): 10 s per inverse before */
    TR_TRUE("Module[{r = tfRun[x^(5/2)/(a^2 + 2 a x + x^2 - x^3)]}, r[[3]] && r[[1]] < 10 && r[[2]] <= 400]");
    TR_TRUE("Module[{r = tfRun[x^2 (a + x)^(1/3)/(a^2 + 2 a x + x^2 - x^3)]}, r[[3]] && r[[1]] < 30 && r[[2]] <= 900]");
}

static void test_kummer_rationalize(void) {
    /* the identity: the rewritten integrand is the integrand */
    TR_TRUE("Module[{f = 1/(Sqrt[x] + (x + a)^(1/3)), g},"
            " g = KummerRationalize[f, x];"
            " FreeQ[Denominator[g], Power[_, _Rational]] &&"
            " PossibleZeroQ[g - f]]");
    TR_TRUE("Module[{f = (1 + x)^(1/3)/(Sqrt[x] + a)}, PossibleZeroQ[KummerRationalize[f, x] - f]]");
    TR_TRUE("KummerRationalize[1/(Sqrt[x] + 1), x] === None");
    TR_TRUE("Module[{f = Sqrt[x]/(x + 1) + (x + a)^(1/3)}, KummerRationalize[f, x] === f]");
    /* gc-04: a compositum over Q(a, b), declined at v0.7070 */
    TR_TRUE("Module[{r = tfRun[1/(Sqrt[x + a] + Sqrt[x - b])]}, r[[3]] && r[[1]] < 5 && r[[2]] <= 80]");
    TR_TRUE("Module[{r = tfRun[1/(Sqrt[x + a] + Sqrt[x - 1])]}, r[[3]] && r[[1]] < 5 && r[[2]] <= 80]");
    /* gc-03, gc-05, gc-10: one piece alone in its class is not elementary */
    TR_TRUE("Module[{t, r}, {t, r} = tfTimed[tfRaw[1/(Sqrt[x] + (x + a)^(1/3))]];"
            " t < 30 && MatchQ[r, {\"not elementary\", s_String /; StringContainsQ[s, \"Kummer\"]}]]");
    TR_TRUE("Module[{t, r}, {t, r} = tfTimed[tfRaw[Sqrt[x]/(1 + (x + a)^(1/3))]];"
            " t < 10 && MatchQ[r, {\"not elementary\", _}]]");
    TR_TRUE("Module[{t, r}, {t, r} = tfTimed[tfRaw[(1 + x)^(1/3)/(Sqrt[x] + a)]];"
            " t < 10 && MatchQ[r, {\"not elementary\", _}]]");
    /* the baselines agree (gc-03's base a = 0 is the special x^(1/6)) */
    TR_TRUE("MatchQ[tfRaw[Sqrt[x]/(1 + (x + 1)^(1/3))], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[tfRaw[(1 + x)^(1/3)/(Sqrt[x] + 1)], {\"not elementary\", _}]");
    /* the former route: the general-curve engine over Q(params) answers it
     * (round 3); without its basis over Q(params) the decline names the reason */
    TR_TRUE("Module[{r, f = 1/(Sqrt[x + a] + Sqrt[x - b])}, tragerOption[\"KummerRationalize\"] = False;"
            " r = tfRaw[f]; tragerOption[\"KummerRationalize\"] = True;"
            " !ListQ[r] && TrueQ[PossibleZeroQ[D[r, x] - f]]]");
    TR_TRUE("Module[{r}, tragerOption[\"KummerRationalize\"] = False; tragerOption[\"ParamIntegralBasis\"] = False;"
            " r = tfRaw[1/(Sqrt[x + a] + Sqrt[x - b])];"
            " tragerOption[\"KummerRationalize\"] = True; tragerOption[\"ParamIntegralBasis\"] = True;"
            " MatchQ[r, {\"implementation incomplete\","
            "  s_String /; StringContainsQ[s, \"general-curve engine does not take symbolic parameters\"]}]]");
    /* over Q the general engine keeps the compositum (no rationalisation) */
    TR_TRUE("tragerLogRoutes = {}; Module[{r = tfRun[1/(Sqrt[x + 1] + Sqrt[x - 2])]},"
            " r[[3]] && !MemberQ[tragerLogRoutes, \"KummerRationalize\"]]");
}

static void test_kappa_back_map(void) {
    /* nr-07: the answer over Q(kappa), kappa^2 = a, mapped back; no
     * (Sqrt[a])^k left unevaluated in a RootSum (leaf 1211 -> 1027) */
    TR_TRUE("tfNr7 = tfRun[tfNr7F]; tfNr7[[3]]");
    TR_TRUE("tfNr7[[1]] < 60");
    /* round 3: its biquadratic RootSums over Q(params) are written out --
     * real, verified and larger (1027 -> about 1800; the user's rule) */
    TR_TRUE("tfNr7[[2]] <= 2200 && FreeQ[tfNr7[[4]], RootSum]");
    TR_TRUE("FreeQ[tfNr7[[4]], Power[Power[a, 1/2], _Integer]]");
    TR_TRUE("Unnest`ReplaceThroughRootSums[RootSum[k^2 #^2 - k^4 &, Log[x - k^3 #] # &], {k -> Sqrt[a]}] ==="
            " RootSum[-a^2 + a #^2 &, Log[x - a^(3/2) #] # &]");
}

static void test_condition_atoms(void) {
    /* Definition 14.2.1: u, 1 + u^2 for ArcTan, 1 - u^2 for ArcTanh; no
     * condition from a constant term */
    TR_TRUE("GenericConditions[1/x, ArcTan[a] Log[x], x] === {a, 1 + a^2}");
    TR_TRUE("Sort[GenericConditions[1/x, ArcTanh[a] Log[x], x]] === Sort[{a, -1 + a, 1 + a}]");
    TR_TRUE("GenericConditions[1/(2 x + a + 1), Log[2 x + a + 1]/2, x] === {}");
    /* the second review's three answers: a = 1, a = 4, a^2 + 1 = 0 were missed */
    TR_TRUE("With[{F = ArcTanh[(x + a)/(x + 1)]}, GenericConditions[D[F, x], F, x] === {-1 + a}]");
    TR_TRUE("With[{F = Log[Sqrt[a x] - 2 Sqrt[x]]}, Sort[GenericConditions[D[F, x], F, x]] === Sort[{a, -4 + a}]]");
    TR_TRUE("With[{F = ArcTan[(a x - 1)/(x + a)]}, Sort[GenericConditions[D[F, x], F, x]] === Sort[{a, 1 + a^2}]]");
}

static void test_generic_conditions(void) {
    /* the exceptional locus */
    TR_TRUE("GenericConditions[1/(a + x^3)^(1/3), Integrate[1/(a + x^3)^(1/3), x, Method -> \"Trager\"], x] === {a}");
    TR_TRUE("GenericConditions[1/(x^2 + 1), ArcTan[x], x] === {}");
    /* a pole of a coefficient and a branch point */
    TR_TRUE("Module[{f = 1/((x - 1) Sqrt[x^2 + a])}, MemberQ[GenericConditions[f, Integrate[f, x], x], 1 + a]]");
    /* out of scope: a nested radical */
    TR_TRUE("GenericConditions[Sqrt[x + Sqrt[x^2 + a]], Integrate[Sqrt[x + Sqrt[x^2 + a]], x], x] === None");
    /* GenerateConditions -> True wraps an indefinite answer */
    TR_TRUE("MatchQ[Integrate[1/(a + x^3)^(1/3), x, Method -> \"Trager\", GenerateConditions -> True],"
            " ConditionalExpression[_, a != 0]]");
    TR_TRUE("MatchQ[Integrate[1/Sqrt[x^2 + a], x, GenerateConditions -> True], ConditionalExpression[_, a != 0]]");
    /* no parameters, or the default: the answer as it is */
    TR_TRUE("Integrate[1/(x^2 + 1), x, GenerateConditions -> True] === ArcTan[x]");
    TR_TRUE("FreeQ[Integrate[1/(a + x^3)^(1/3), x, Method -> \"Trager\"], ConditionalExpression]");
    /* every special value the round-1 audit found the generic answer singular
     * or wrong at violates the conditions (here: three of them) */
    TR_TRUE("Module[{f = 1/(a + x^3)^(1/3)}, MemberQ[Together[GenericConditions[f,"
            " Integrate[f, x, Method -> \"Trager\"], x] /. a -> 0], 0]]");
    TR_TRUE("Module[{f = x/((x^2 + a) Sqrt[x^4 + 1]), cs}, cs = GenericConditions[f, Integrate[f, x], x];"
            " MemberQ[Together[cs /. a -> 0], 0] && !MemberQ[Together[cs /. a -> 3], 0]]");
    /* adversarial B04: a numeric radical (Sqrt[3]) is no radical of the
     * parameters.  It was counted as one, the answer had "two" constant
     * radicals, GenericConditions returned None and GenerateConditions -> True
     * gave the answer unconditioned -- undefined at a = 1 and a = 0 */
    TR_TRUE("GenericConditions[1/((x^3 + a) (x^3 + 1)^(1/3)),"
            " Sqrt[3] Sqrt[a] ArcTan[x/(1 + x^3)^(1/3)]/(a - 1), x] === {a, -1 + a}");
    TR_TRUE("MatchQ[Integrate[1/((x^3 + a) (x^3 + 1)^(1/3)), x, Method -> \"Trager\", GenerateConditions -> True],"
            " ConditionalExpression[_, a != 0 && -1 + a != 0 && -8 + 9 a != 0 && 8 - 27 a + 27 a^2 != 0]]");
    TR_TRUE("MatchQ[Integrate[(x^2 + a)^(1/3)/x, x, Method -> \"Trager\", GenerateConditions -> True],"
            " ConditionalExpression[_, a != 0]]");
    TR_TRUE("Module[{r = Integrate[x/((x^2 + a) (x^2 + 1)^(1/3)), x, Method -> \"Trager\", GenerateConditions -> True]},"
            " Head[r] === ConditionalExpression && !FreeQ[r[[2]], -1 + a] && !FreeQ[r[[2]], a != 0]]");
    /* Theorem C repaired (M9): (E3) on a gcd-free base of the radicands'
     * numerators AND denominators.  A radicand that is not squarefree has
     * discriminant 0 (the collision a = b was dropped), and numerator-only
     * resultants missed two radicands sharing a numerator */
    TR_TRUE("Module[{f = 1/((x - a)^2 (x - b))^(1/3)}, MemberQ[GenericConditions[f, Integrate[f, x, Method -> \"Trager\"], x], a - b]]");
    TR_TRUE("Module[{f = Sqrt[x/(x - a)] + Sqrt[x/(x - b)]}, Sort[GenericConditions[f, Integrate[f, x, Method -> \"Trager\"], x]] === Sort[{a, b, a - b}]]");
    TR_TRUE("MatchQ[Integrate[Sqrt[x/(x - a)] + Sqrt[x/(x - b)], x, GenerateConditions -> True],"
            " ConditionalExpression[_, c_ /; !FreeQ[c, a - b != 0]]]");
    TR_TRUE("Sort[condGcdFreeBase[{(x - a)^2 (x - b), x (x - a), x^2 - b^2}, x]] === Sort[{x, a - x, b + x, b - x}]");
    /* the multiplicities stay apart (squarefree decomposition, not part) */
    TR_TRUE("Sort[condGcdFreeBase[{x^2 (x - 1)^3 (x - 2), (x - 1) (x - 3)}, x]] === Sort[{x, -1 + x, -2 + x, -3 + x}]");
    /* radicals of the parameters (chapter 15 defect 5).  The even quartic's
     * presented answer holds Sqrt[a] and two radicals nested over it,
     * Sqrt[1/(2 a^(3/2) - a)] and Sqrt[-1/(a + 2 a^(3/2))]: out of Theorem C's
     * scope, GenericConditions was None and GenerateConditions -> True returned
     * the bare answer.  With a = kappa^2 the two are flat over Q(kappa) and
     * independent (exponents 1 on 2 kappa - 1 and on 2 kappa + 1), so the proof
     * of SI II ch14:thm:locus applies to them: the locus is that of the
     * RootSum form, a = 0 and a = 1/4 (the quartic Z^4 + Z^2 + a degenerates) */
    TR_TRUE("Module[{f = 1/((x^2 + x + a) Sqrt[x])}, Sort[GenericConditions[f, Integrate[f, x, Method -> \"Trager\"], x]] === Sort[{a, -1 + 4 a}]]");
    TR_TRUE("MatchQ[Integrate[1/((x^2 + x + a) Sqrt[x]), x, Method -> \"Trager\", GenerateConditions -> True],"
            " ConditionalExpression[_, a != 0 && -1 + 4 a != 0]]");
    TR_TRUE("condIndependentQ[{{1/(2 k^3 - k^2), 2}, {-1/(k^2 + 2 k^3), 2}}, {k}]");
    /* dependent: Sqrt[c] beside Sqrt[1/c], and Sqrt[a^2] */
    TR_TRUE("!condIndependentQ[{{1 + a, 2}, {1/(1 + a), 2}}, {a}] && !condIndependentQ[{{a^2, 2}}, {a}]");
    TR_TRUE("GenericConditions[1/x, Sqrt[1 + a] Sqrt[1/(1 + a)] Log[x], x] === None");
    /* two radicals of the parameter, now in scope: Sqrt[a] and Sqrt[16 - 4 a] */
    TR_TRUE("MatchQ[Integrate[1/(x^2 + Sqrt[a] x + 1), x, GenerateConditions -> True],"
            " ConditionalExpression[_, c_ /; !FreeQ[c, -4 + a != 0] && !FreeQ[c, a != 0]]]");
    /* a constant atom holding a radical of a parameter is read by its norm:
     * Log[x]/(Sqrt[a] - 1) has a pole at a = 1, which the content over the
     * radical's name (1) missed */
    TR_TRUE("MemberQ[GenericConditions[1/x, Log[x]/(Sqrt[a] - 1), x], -1 + a]");
    TR_TRUE("MemberQ[GenericConditions[1/x, Log[x]/(Sqrt[1 + a] - 1), x], a]");
    /* the radical-free denominator of f is the NORM of its denominator over
     * the radicals, not the denominator with the radicals set to 1.  For
     * D[Log[x + Sqrt[a] + Sqrt[x^3 + 1]], x] (SI II session ch14/kappa) the old
     * form gave 1 + kappa + x: the unexplained a^2 - 3 a + 9 (its resultant
     * with x^3 + 1), and a^2 + a + 1 missing.  The true pole polynomial is
     * (kappa + x)^2 - x^3 - 1; its resultant with x^3 + 1 is
     * -(kappa - 1)^2 (kappa^2 + kappa + 1)^2, normed a - 1 and a^2 + a + 1; its
     * discriminant in x, normed, is the quartic (E3: the pole stays simple) */
    TR_TRUE("Module[{f = D[Log[x + Sqrt[a] + Sqrt[x^3 + 1]], x]},"
            " Sort[GenericConditions[f, Integrate[f, x, Method -> \"Trager\"], x]] ==="
            " Sort[{a, -1 + a, 1 + a + a^2, 529 - 3780 a + 4446 a^2 - 2932 a^3 + 729 a^4}]]");
    /* outside the scope the request is not silently dropped: the answer comes
     * with Integrate::gencond */
    TR_TRUE("Check[Integrate[Sqrt[x + Sqrt[x^2 + a]], x, GenerateConditions -> True], \"msg\", Integrate::gencond] === \"msg\"");
    TR_TRUE("Check[Integrate[1/Sqrt[x^2 + a], x, GenerateConditions -> True], \"msg\"] =!= \"msg\"");
}

#define TF_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-32s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TF_TIMED(test_param_extension_kernels);
    TF_TIMED(test_adjugate_inverse);
    TF_TIMED(test_kummer_rationalize);
    TF_TIMED(test_kappa_back_map);
    TF_TIMED(test_generic_conditions);
    TF_TIMED(test_condition_atoms);
    TF_TIMED(test_degree6_radicals);
    printf("trager_param_fields: %d assertions passed\n", tr_assertions);
    return 0;
}
