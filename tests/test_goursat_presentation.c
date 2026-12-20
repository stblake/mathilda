/* test_goursat_presentation.c
 *
 * The presentation pass of Integrate's Method -> "GeneralisedGoursat"
 * (src/internal/goursat/Present.m): RootSums over polynomials of degree <= 2
 * in #^k -- quadratics, binomials a #^n + b, biquadratics -- written as the
 * explicit sum over their roots, put in real form, and combined by the radical
 * engine's presentation pass (trager/LogToArcTan.m: conjugate pairs as
 * ArcTanh, logarithms combined), each candidate kept only when the package's
 * own verifier (formal derivative on y^n = R, PossibleZeroQ) accepts it.
 *
 * Every answer is checked independently by PossibleZeroQ[D[F, x] - f].
 * The explicit roots and the ranking live in src/internal/algebraic/
 * RootSumPresent.m, shared with the radical engine's presentation pass:
 * binomials and quadratics over Q(params) with one formal radical, and the
 * Trager answers over binomials (test_trager_binomials).
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "ggRun[f_] := Integrate`GeneralisedGoursat[f, x]; "
        "ggOK[f_, r_] := FreeQ[r, Integrate | $Failed] && TrueQ[PossibleZeroQ[D[r, x] - f]]; "
        "ggReal[r_] := FreeQ[r, RootSum | Complex]; ggRun[x/Sqrt[x^3 + 1]]; "
        "LoadModule[\"trager/Trager.m\"]; LoadModule[\"algebraic/RootSumPresent.m\"]; True");
    free(r);
}

/* the explicit roots of the families the pass expands */
static void test_explicit_roots(void) {
    TR_TRUE("Sort[RootSumPresent`ExplicitRoots[z^4 - 12, z]] ==="
            " Sort[{12^(1/4), -12^(1/4), I 12^(1/4), -I 12^(1/4)}]");
    TR_TRUE("Sort[RootSumPresent`ExplicitRoots[z^2 + 3, z]] === Sort[{I Sqrt[3], -I Sqrt[3]}]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^3 - 2, z]},"
            " Length[rs] === 3 && AllTrue[rs, PossibleZeroQ[#^3 - 2] &] && FreeQ[rs, Cos | Sin]]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^4 - 6 z^2 + 7, z]},"
            " Length[rs] === 4 && AllTrue[rs, PossibleZeroQ[#^4 - 6 #^2 + 7] &]]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^6 + 1/12, z]},"
            " Length[rs] === 6 && AllTrue[rs, PossibleZeroQ[#^6 + 1/12] &]]");
    /* a cubic that is not a binomial: Cardano's roots (review R3 D09; it had none) */
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^3 - z - 1, z]},"
            " Length[rs] === 3 && Max[Abs[N[rs^3 - rs - 1, 30]]] < 10^-25]");
    /* a symbolic parameter: a binomial gets one formal radical; a
     * biquadratic is written +-Sqrt[(-c2 +- s)/(2 c4)], s^2 its discriminant
     * (Trager parameters round 3: any choice of the square roots gives the
     * root set, so no sign is assumed); the switch leaves it alone */
    TR_TRUE("Sort[RootSumPresent`ExplicitRoots[z^4 - a, z]] === Sort[{a^(1/4), -a^(1/4), I a^(1/4), -I a^(1/4)}]");
    TR_TRUE("With[{e = RootSumPresent`ExplicitRootSum[RootSum[#^4 - 2 a #^2 + b &, # Log[u - #] &]]},"
            " FreeQ[e, RootSum] && Count[e, _Log, {0, Infinity}] === 4]");
    TR_TRUE("With[{r = RootSum[#^4 - 2 a #^2 + b &, # Log[u - #] &]},"
            " Block[{RootSumPresent`Private`$ParamBiquadratic = False}, RootSumPresent`ExplicitRootSum[r] === r]]");
    /* the half-angle unit roots: z^8 = -1/16 has eight roots in radicals,
     * written with one formal radical s, s^2 = 1/2, inside the pass */
    TR_TRUE("With[{rs = Block[{RootSumPresent`Private`$radicals = {}, RootSumPresent`Private`$formal = True},"
            " {RootSumPresent`ExplicitRoots[z^8 + 1/16, z], RootSumPresent`Private`$radicals}]},"
            " Length[rs[[1]]] === 8 && FreeQ[rs[[1]], Cos | Sin] && rs[[2, 1, 2 ;; 3]] === {1/2, 2} &&"
            " AllTrue[rs[[1]] /. (#[[1]] -> #[[2]]^(1/#[[3]]) & /@ rs[[2]]), PossibleZeroQ[#^8 + 1/16] &]]");
}

/* the motivating example: RootSum[-12 + #^4, #/24 Log[Sqrt[3 x + x^3]/x - #]]
 * is 12^(1/4)/12 (ArcTan[12^(1/4) x/y] - ArcTanh[12^(1/4) x/y]) */
static void test_quartic_binomial(void) {
    TR_TRUE("With[{f = (x/(x^2 - 3))/Sqrt[x^3 + 3 x]}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && FreeQ[r, Log]]]");
    TR_TRUE("Integrate`GeneralisedGoursat[(x/(x^2 - 3))/Sqrt[x^3 + 3 x], x] ==="
            " (ArcTan[Sqrt[2] 3^(1/4) x/Sqrt[3 x + x^3]] - ArcTanh[Sqrt[2] 3^(1/4) x/Sqrt[3 x + x^3]])/(2 Sqrt[2] 3^(3/4))");
    /* the former form, with the pass off */
    TR_TRUE("Block[{}, GeneralisedGoursat`Private`presentQ[] := False;"
            " With[{r = Integrate`GeneralisedGoursat[(x/(x^2 - 3))/Sqrt[x^3 + 3 x], x]},"
            " GeneralisedGoursat`Private`presentQ[] := True; Head[r] === RootSum]]");
}

/* a biquadratic with nested-radical roots, denested: one ArcTan, in the
 * orientation without a pole on the real line (ArcTan[Sqrt[4 - 5 x^2 + x^4]/x]
 * jumped by Pi at x = 0, where the integrand is smooth) */
static void test_biquadratic(void) {
    TR_TRUE("Integrate`GeneralisedGoursat[(2 + x^2)/((-2 + x^2) Sqrt[4 - 5 x^2 + x^4]), x] ==="
            " -ArcTan[x/Sqrt[4 - 5 x^2 + x^4]]");
}

/* a cube-root family: the real root gives a logarithm, the complex pair an
 * ArcTan with Sqrt[3] */
static void test_cubic_binomial(void) {
    TR_TRUE("With[{f = 1/(x (x^3 - 1)^(1/3))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && !FreeQ[r, ArcTan] && !FreeQ[r, Log]]]");
}

/* a square-root pair +-Sqrt[d]: ArcTanh, no logarithms */
static void test_quadratic(void) {
    TR_TRUE("With[{f = (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && FreeQ[r, Log]]]");
}

/* every presented answer verifies; one that cannot be improved is unchanged */
static void test_verified_or_kept(void) {
    TR_TRUE("AllTrue[{1/(x Sqrt[x^4 - 1]), (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]),"
            " x/((x^2 - 3) Sqrt[x^3 + 3 x]), 1/(x (x^4 + 1)^(1/4)), 1/(x (x^3 - 1)^(1/3))},"
            " ggOK[#, ggRun[#]] &]");
    /* a certificate's partial answer is presented too, and f = D[partial] + residual */
    TR_TRUE("With[{f = 1/(x^2 (x^3 - 1)^(1/3)) + 1/(x (x^3 - 1)^(1/3))}, With[{r = ggRun[f]},"
            " MatchQ[r, {\"not elementary\", _, _}] && FreeQ[r[[2]], RootSum | Complex] &&"
            " TrueQ[PossibleZeroQ[D[r[[2]], x] + r[[3]] - f]]]]");
}


/* RootSums over binomials #^k - C(params) with symbolic parameters: one
 * formal radical c = C^(1/k), no sign assumed.  The user's example: an
 * algebraic part plus one ArcTan and one ArcTanh in c ((b - a)/b)^(1/4)
 * (spelled (b - a)^(1/4)/b^(1/4), the smaller verified form). */
static void test_parametric_binomial(void) {
    TR_TRUE("With[{f = 1/((x^4 + b)^2 (x^4 + a)^(1/4))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && FreeQ[r, Log] && LeafCount[r] <= 120]]");
    /* through the Automatic cascade too.  Since v0.7070 Trager answers this
     * integrand over Q(a, b), and since its answer is presented real the
     * cascade takes it (leaf ~280: Trager's ArcTan of the double angle, where
     * GeneralisedGoursat's reduction gives ArcTan[c x/(a + x^4)^(1/4)], 116).
     * v0.7073 (parameters round 2): leaf 326, real and verified.  Kept by
     * the user's rule: a larger real answer is fine; the bound only guards
     * against a blow-up, not against growth. */
    TR_TRUE("With[{f = 1/((x^4 + b)^2 (x^4 + a)^(1/4))}, With[{r = Integrate[f, x]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 500]]");
    /* the (x^4 + b)^1 denominator: no algebraic part, one ArcTan + one ArcTanh */
    TR_TRUE("With[{f = 1/((x^4 + b) (x^4 + a)^(1/4))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && LeafCount[r] <= 80]]");
    /* a square-root radicand with parameters: real and verified */
    TR_TRUE("With[{f = (x^3 + 2 b)/(x (x^3 - b) Sqrt[x^3 + a])}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 71]]");
    /* the numeric specialisation a = 1, b = 2 is real and agrees with the
     * parametric answer up to a constant */
    TR_TRUE("With[{f = 1/((x^4 + b)^2 (x^4 + a)^(1/4))}, With[{rp = ggRun[f], rn = ggRun[f /. {a -> 1, b -> 2}]},"
            " ggReal[rn] && ggOK[f /. {a -> 1, b -> 2}, rn] &&"
            " TrueQ[PossibleZeroQ[D[(rp /. {a -> 1, b -> 2}) - rn, x]]]]]");
    /* a parametric biquadratic is not expanded (it would need the sign of its
     * discriminant): the answer keeps its RootSum and still verifies */
    TR_TRUE("With[{f = x/((x^4 + b) Sqrt[x^4 + a])}, With[{r = ggRun[f]},"
            " r === $Failed || ggOK[f, r]]]");
}

/* the same pass on the radical engine's answers (trager/LogToArcTan.m,
 * presentLogs): binomials #^4 + 1 and #^8 + 1/16, the roots over one formal
 * radical (s^2 = 1/2 for the 16th roots of unity scaled by 2^(-1/2)) */
static void test_trager_binomials(void) {
    TR_TRUE("With[{f = (x^2 - x + 2)/(x^2 (x^2 - 1)^(1/4))}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 90]]");
    /* the #^8 + 1/16 family: two ArcTanh and, since the continuity repair,
     * four ArcTans -- the former pair ArcTan[c x y/(x^2 - Sqrt[1 + x^3])]
     * jumped where x^2 = Sqrt[1 + x^3] (x ~ -0.819, 1.380); each is now a
     * sum of two ArcTans whose arguments have no pole on x > -1 */
    TR_TRUE("With[{f = ((x^3 + 4) (x^4 + x^3 + 1))/((x^8 + x^6 + 2 x^3 + 1) (x^3 + 1)^(1/4))},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTanh[_], {0, Infinity}] === 2 &&"
            " RootSumPresent`RealJumps[f, r, x] === {} && LeafCount[r] <= 450 &&"
            " AllTrue[{-0.8191725, 1.3802776}, Abs[N[(r /. x -> # + 10^-7) - (r /. x -> # - 10^-7)]] < 10^-4 &]]]");
}

/* The user's rule (2026-12-11): a larger result is fine if it avoids a root
 * sum and is real and continuous.  A verified fully real form is taken
 * whatever its size (RootSumPresent`BetterQ), and the ArcTans of every
 * presented answer are repaired where they jump on the real domain of the
 * integrand (RootSumPresent`ContinuityRepair: rotations, Rioboo, half angles
 * over the radical tower; every repair verified again).  RealJumps is a
 * numeric diagnostic; the jumps are also checked independently, by the value
 * of the answer on either side of the former jump points. */
static void test_real_continuous(void) {
    /* the trinomial #^8 + 216 #^4 - 3888 (#^4 = 36 (-3 +- 2 Sqrt[3])): a
     * RootSum through v0.7067 (its real form, 1472 leaves, was over the size
     * limit); now real, over (2 Sqrt[3] - 3)^(1/4) and (2 Sqrt[3] + 3)^(1/4).
     * 1316 leaves at v0.7116, deterministic since the RealJumps memo is scoped
     * to one presentation (it straddled 1300 with the session-wide memo).
     * Its jumps are SI II example E1 (notes/SI2_EXAMPLES.md in the SI II repository): eight, at
     * +-1.0008, +-1.0066, +-1.946, +-8.750, one ArcTan winding all the way
     * round on x > 1.  Since the pinned cuts (RootSumPresent`pinnedCuts) none:
     * each winding summand is a two-argument ArcTan rotated so that its cut
     * is crossed once, at a rational point, with a UnitStep there.  1973-2665
     * leaves measured (which repaired form the cuts start from depends on the
     * repair's CPU budget), so the bound is 4000; the continuity is checked
     * independently: across +-10^-4 of each former jump point (given to 8
     * digits; a jump there is >= 0.0588, the integrand's change < 10^-4) and
     * across +-10^-7 of each step inside the domain.  The steps at the
     * branch points +-1 (SI II ch15) make the value there the one-sided limit
     * from inside (from the left at -1, the right at 1). */
    TR_TRUE("With[{f = (x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4)}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 4000 &&"
            " !FreeQ[r, (-3 + 2 Sqrt[3])^(1/4)] && !FreeQ[r, (3 + 2 Sqrt[3])^(1/4)] &&"
            " RootSumPresent`RealJumps[f, r, x] === {} &&"
            " AllTrue[{-8.7496277, -1.9463506, -1.0065959, -1.0008342, 1.0008342, 1.0065959, 1.9463506, 8.7496277},"
            "   With[{c = Rationalize[#, 0]}, Abs[N[(r /. x -> c + 10^-4) - (r /. x -> c - 10^-4), 30]] < 5 10^-3] &] &&"
            " AllTrue[Select[Cases[r, UnitStep[a_] :> (x /. First[Solve[a == 0, x]]), {0, Infinity}], Abs[#] > 1 &],"
            "   Abs[N[(r /. x -> # + 10^-7) - (r /. x -> # - 10^-7), 30]] < 10^-4 &] &&"
            " Abs[N[(r /. x -> -1) - (r /. x -> -1 - 10^-30), 30]] < 10^-6 && Abs[N[(r /. x -> 1) - (r /. x -> 1 + 10^-30), 30]] < 10^-6]]");
    /* (3 - x^2)/((1 - x^2) (x^4 - 6 x^2 + 1)^(1/4)), the sibling of Euler's
     * integral: ArcTan[8 x y/(-1 - 8 x^2 + x^4 + (3 + x^2) y^2)]/2 jumped by
     * Pi/2 at x = +-0.330, +-2.478, where its denominator vanishes on the
     * domain x^4 - 6 x^2 + 1 >= 0; the half angle over the tower
     * (P^2 + Q^2 = ((x^2 - 1)(x^2 - 3 + y^2))^2) is continuous */
    TR_TRUE("With[{f = (3 - x^2)/((1 - x^2) (x^4 - 6 x^2 + 1)^(1/4)), t0 = TimeUsed[]},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " TimeUsed[] - t0 < 15 && ggOK[f, r] && ggReal[r] && LeafCount[r] <= 160 &&"
            " RootSumPresent`RealJumps[f, r, x] === {} &&"
            " AllTrue[{-2.4775713, -0.3301371, 0.3301371, 2.4775713},"
            "   Abs[N[(r /. x -> # + 10^-7) - (r /. x -> # - 10^-7)]] < 10^-4 &]]]");
    /* the former form jumps there (the diagnostic sees all four) */
    TR_TRUE("Length[RootSumPresent`RealJumps[(3 - x^2)/((1 - x^2) (x^4 - 6 x^2 + 1)^(1/4)),"
            " ArcTan[(8 x (1 - 6 x^2 + x^4)^(1/4))/(-1 - 8 x^2 + x^4 + (3 + x^2) Sqrt[1 - 6 x^2 + x^4])]/2, x]] === 4");
    /* (x^2 - x + 2)/(x^2 (x^2 - 1)^(1/4)): ArcTan[Sqrt[2] y/(Sqrt[x^2 - 1] - 1)]
     * jumped at x = +-Sqrt[2]; the reciprocal orientation has its pole at
     * the ends x = +-1 of the domain only.  The same size. */
    TR_TRUE("With[{f = (x^2 - x + 2)/(x^2 (x^2 - 1)^(1/4))}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 90 && RootSumPresent`RealJumps[f, r, x] === {} &&"
            " Abs[N[(r /. x -> Sqrt[2] + 10^-7) - (r /. x -> Sqrt[2] - 10^-7)]] < 10^-4]]");
    /* x/((x^2 - 3) Sqrt[x^3 + 3 x]) has no jump and is unchanged */
    TR_TRUE("With[{f = x/((x^2 - 3) Sqrt[x^3 + 3 x])}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 90 && RootSumPresent`RealJumps[f, r, x] === {}]]");
    /* a nested radical whose residues are the square roots of the roots of a
     * quartic over Q that splits over Q(Sqrt[2]) (over Q(zeta_8) with I): the
     * RootSum over z^8 + 3852 z^6 + ... + 5854453430792 (leaf 353) is now a
     * real form (RootSumPresent`Private`abelianRoots) */
    TR_TRUE("With[{f = Sqrt[Sqrt[Sqrt[x^2 + 1] + x] + 1]/((x^2 + 1)^2 Sqrt[x^2 + 1]), t0 = TimeUsed[]},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " TimeUsed[] - t0 < 30 && ggOK[f, r] && ggReal[r] && LeafCount[r] <= 3000]]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^8 + 3852 z^6 + 4467020 z^4 - 583635440 z^2 + 5854453430792, z]},"
            " Length[rs] === 8 && AllTrue[rs, Abs[Quiet[N[#^8 + 3852 #^6 + 4467020 #^4 - 583635440 #^2 + 5854453430792, 80]]] < 10^-20 &]]");
    /* a parametric binomial RootSum over 729 b^4 #^3 - a^6: the perfect cubes
     * a^6/(729 b^3) are taken out of C = a^6/(729 b^4) before the formal
     * radical (powerContent), which is then (1/b)^(1/3) alone */
    TR_TRUE("With[{f = x^3 (b x^3 - a)^(2/3)}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 200]]");
    TR_TRUE("RootSumPresent`Private`powerContent[a^6/(729 b^4), 3] === {a^2/(9 b), 1/b}");
    /* no size cap on a repair (the user, 2026-12-11): x^3/(x^3 + 2)^(1/3)
     * jumped at x = -1 (leaf 126); its continuous form has ~1200 leaves.
     * 1/((4 x^4 + 3) Sqrt[Sqrt[4 x^4 + 3] - 2 x^2]) jumped at x = 0; the
     * reciprocal orientation, kept uncollected (its radical is written over
     * 1/(2 x^2 + Sqrt[3 + 4 x^4]), not over a generator's radicand) */
    TR_TRUE("With[{f = x^3/(x^3 + 2)^(1/3)}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && RootSumPresent`RealJumps[f, r, x] === {} &&"
            " Abs[N[(r /. x -> -1 + 10^-7) - (r /. x -> -1 - 10^-7)]] < 10^-4]]");
    TR_TRUE("With[{f = 1/((4 x^4 + 3) Sqrt[Sqrt[4 x^4 + 3] - 2 x^2])}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && RootSumPresent`RealJumps[f, r, x] === {} && LeafCount[r] <= 60 &&"
            " Abs[N[(r /. x -> 10^-7) - (r /. x -> -10^-7)]] < 10^-4]]");
    /* BetterQ: a fully real form replaces a RootSum whatever its size */
    TR_TRUE("RootSumPresent`BetterQ[Sum[ArcTan[x^k], {k, 1, 200}], RootSum[#^3 - 2 &, Log[x - #] &]]");
}

/* The jump detector behind the repair (adversarial fixes B, v0.7079).  Each
 * claim is checked against NIntegrate across the former jump at 20 digits,
 * independently of RealJumps.  jumpOK[f, F, a, b]: F(b) - F(a) (real part:
 * a principal Log of a negative real carries an imaginary constant) equals
 * the integral of f over [a, b]. */
static void test_jump_detector(void) {
    char* r = tr_eval("jumpOK[f_, F_, a_, b_] := Abs[Re[N[(F /. x -> b) - (F /. x -> a), 20]] -"
                      " NIntegrate[f, {x, a, b}, WorkingPrecision -> 30, MaxRecursion -> 40]] < 10^-12; True");
    free(r);
    /* B02: the pole x = 0 and the zeros +-1/100 (+-1/1000) of the argument
     * fell between two of the 241 fixed sample points and cancelled in the
     * sign test; the critical points (real roots of the norms of numerator
     * and denominator) are now bracketed exactly.  The reciprocal has its
     * poles at the zeros, where f = -2 10^6 on a peak of width ~10^-6 (a
     * smooth f, no longer mistaken for a singular one by a bound on |f|). */
    TR_TRUE("With[{f = Together[D[ArcTan[x Sqrt[x^4 + 1]/(10^6 x^2 - 1)], x]]},"
            " Length[RootSumPresent`RealJumps[f, ArcTan[(1 - 10^6 x^2)/(x Sqrt[1 + x^4])], x]] === 1 &&"
            " Length[RootSumPresent`RealJumps[f, ArcTan[x Sqrt[1 + x^4]/(10^6 x^2 - 1)], x]] === 2]");
    TR_TRUE("AllTrue[{10^4, 10^6}, Function[k, With[{f = Together[D[ArcTan[x Sqrt[x^4 + 1]/(k x^2 - 1)], x]]},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && RootSumPresent`RealJumps[f, r, x] === {} && jumpOK[f, r, -1, 1]]]]]");
    /* B11: 1/(x^(1/3) (1 + x)^(2/3)) is real on x < -1 (principal cube
     * roots).  Trager's ArcTan argument is real there too, but evaluated
     * with an imaginary rounding error that grows near its pole, so the
     * bisection lost the jump of Sqrt[3] Pi/2 between -1.06 and -1.05; the
     * detector now follows Re[a] across the branch cut of ArcTan and
     * measures the jump of the term itself. */
    TR_TRUE("With[{f = 1/(x^(1/3) (1 + x)^(2/3))}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && RootSumPresent`RealJumps[f, r, x] === {} && jumpOK[f, r, -6, -101/100] &&"
            " jumpOK[f, r, 1/2, 4]]]");
    TR_TRUE("Length[RootSumPresent`RealJumps[1/(x^(1/3) (1 + x)^(2/3)), ArcTan[(Sqrt[3] x^(1/3) (8 + 9 x))/"
            "((-4 - 3 x) x^(1/3) + (-8 - 12 x) (1 + x)^(1/3) + 6 x^(2/3) (1 + x)^(2/3))], x]] === 1");
    /* a constant that is itself a sum, times a sum of ArcTans: the summands
     * were not distributed, so the jump was never measured (GeneralisedGunther
     * on Gunther corpus id 127 jumped by 1.379 at x = 3.31) */
    TR_TRUE("With[{F = (2^(1/6) + 2^(2/3)) (ArcTan[x Sqrt[1 + x^3]/(x - 1)] - ArcTan[x])},"
            " With[{j = RootSumPresent`RealJumps[Together[D[F, x]], F, x]},"
            " Length[j] === 1 && Abs[j[[1, 1]] - 1] < 10^-6 && Abs[Abs[j[[1, 2]]] - N[(2^(1/6) + 2^(2/3)) Pi]] < 10^-6]]");
    /* B10: GeneralisedGunther's real answer for a Moebius image of corpus
     * id 205 jumped by Pi/(2^(1/3) Sqrt[3]) at x = 1.  The repair found the
     * continuous Rioboo form but mis-measured one of its pieces (a jump that
     * the other pieces cancel), so it was rejected; repaired now, and the
     * repaired form verifies. */
    TR_TRUE("With[{d = Get[\"tests/data/gunther_b10_jump.m\"]}, With[{f = d[[1]], F = d[[2]]},"
            " With[{r = RootSumPresent`ContinuityRepair[f, F, x]},"
            " Length[RootSumPresent`RealJumps[f, F, x]] === 1 && r[[2]] === {} &&"
            " TrueQ[Trager`Private`antiderivativeQ[f, r[[1]], x]] && jumpOK[f, r[[1]], 3/10, 3]]]]");
    /* B06 residual (overnight 1): a jump next to an end of the real domain
     * of f.  The grid's neighbour across it lies off the domain (x = 0.001
     * for the pole -0.0045 beside the branch point 0; nothing between 0.9999
     * and 1 for the pole 1 - 10^-5), so the grid alone never saw these; the
     * exact critical points of v0.7081 bracket them.  Trager's answers are
     * continuous up to the edge. */
    TR_TRUE("With[{G = ArcTan[Sqrt[-x^3 - x^4]/(x + 9/2000)]}, With[{f = Together[D[G, x]]},"
            " Length[RootSumPresent`RealJumps[f, G, x]] === 1 &&"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]}, ggOK[f, r] && ggReal[r] &&"
            " RootSumPresent`RealJumps[f, r, x] === {} && jumpOK[f, r, -1/100, -1/1000] && jumpOK[f, r, -1/2, -10^-6]]]]");
    TR_TRUE("With[{G = ArcTan[Sqrt[x (1 - x)]/(x - 1 + 1/10^5)]}, With[{f = Together[D[G, x]]},"
            " Length[RootSumPresent`RealJumps[f, G, x]] === 1 &&"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]}, ggOK[f, r] && ggReal[r] &&"
            " RootSumPresent`RealJumps[f, r, x] === {} && jumpOK[f, r, 1/2, 1 - 10^-6]]]]");
    /* the B06 integrand (Moebius image of benchmark-265
     * G-s2026-sqrt-order3-015) on intervals approaching its pole at 0 */
    TR_TRUE("With[{f = -((48492 + 81/x^10 + 882/x^9 + 5589/x^8 + 25272/x^7 + 75890/x^6 + 148716/x^5 +"
            " 192669/x^4 + 194108/x^3 + 192471/x^2 + 146598/x)/((-89280 + 672/x^10 + 3984/x^9 + 5616/x^8 -"
            " 60864/x^7 - 411648/x^6 - 1209888/x^5 - 2036992/x^4 - 2092240/x^3 - 1301136/x^2 - 466464/x)*"
            " Sqrt[-9 - x^(-3) - 3/x^2 - 3/x]*x^2))}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && AllTrue[{-1/200, -1/1000, -10^-5}, jumpOK[f, r, -1/50, #] &]]]");
}

/* Overnight 3 (adversarial S1): constants the real form could not split, and
 * roots of unity with no radical form. */
static void test_complex_constants(void) {
    /* a radical of a number that is not real is its real part plus I times
     * its imaginary part before the real form treats radicals as real atoms:
     * Sqrt[(10 + I Sqrt[21])/2] = (Sqrt[21] + I)/2; (-2)^(1/3) by RootReduce */
    TR_TRUE("With[{c = Sqrt[(10 + I Sqrt[21])/2]}, With[{s = Trager`Private`complexSplit[c]},"
            " FreeQ[s, Complex] && PossibleZeroQ[s[[1]] + I s[[2]] - c] && Im[N[s[[1]]]] == 0 && Im[N[s[[2]]]] == 0]]");
    TR_TRUE("With[{s = Trager`Private`complexSplit[(-2)^(1/3) x + 1]},"
            " FreeQ[s, Complex] && PossibleZeroQ[s[[1]] + I s[[2]] - ((-2)^(1/3) x + 1)]]");
    /* cos(2 Pi/7) has no real radical form: the root of unity as Root objects */
    TR_TRUE("With[{u = RootSumPresent`Private`unitRoot[2/7]}, FreeQ[u, Cos | Sin] && !FreeQ[u, Root] &&"
            " PossibleZeroQ[u - Exp[2 Pi I/7]]]");
    /* Gunther corpus id 206, Method -> "Bertrand": its answer was in complex-Log
     * form over Sqrt[(-5/4 + I Sqrt[3/2])/2] and jumped by 5.44 at x ~ -1; now
     * real (203 leaves) and continuous there */
    TR_TRUE("With[{f = ((24 x^13 + 276 x^12 + 1083 x^11 + 2523 x^10 + 4065 x^9 + 5205 x^8 + 5616 x^7 + 5616 x^6"
            " + 5220 x^5 + 3768 x^4 + 2115 x^3 + 513 x^2 + 894 x + 252)/(12 x^14 + 96 x^13 + 360 x^12 + 816 x^11"
            " + 1288 x^10 + 1668 x^9 + 2086 x^8 + 2718 x^7 + 2748 x^6 + 2302 x^5 + 1616 x^4 + 1692 x^3 + 876 x^2"
            " + 288 x + 54)) (x^4 + x^3 + x^2 + 2)^(-1/2)}, With[{r = Integrate[f, x, Method -> \"Bertrand\"]},"
            " ggOK[f, r] && ggReal[r] && jumpOK[f, r, -3/2, -1/2]]]");
    /* a candidate bringing Root constants F does not have is taken only when
     * continuous (the #^7 - C families: 10^4 leaves, repair rarely succeeds);
     * the repair is stubbed to leave the jump of B01's ArcTan */
    TR_TRUE("Module[{J = ArcTan[x Sqrt[1 + x^3]/(x - 1)], f, F0 = RootSum[#^3 - # - 1 &, Log[x - #] &], st},"
            " f = Together[D[J, x]];"
            " st[c_] := Block[{RootSumPresent`BoundedCandidates, RootSumPresent`Private`continuousForm},"
            "  RootSumPresent`BoundedCandidates[___] := {c};"
            "  RootSumPresent`Private`continuousForm[g_, G_, ___] := {G, {{1., N[Pi]}}};"
            "  RootSumPresent`PresentRootSums[f, F0, x, Function[H, PossibleZeroQ[D[H, x] - f]]]];"
            " st[J + Root[#^3 - # - 1 &, 1]] === F0 && st[J] === J]");
}

/* logarithms over an imaginary quadratic field: two of the three involutions
 * of x/Sqrt[x^4 + 10 x^2 - 96 x - 71] are over Q(I Sqrt[2]), and the second
 * level of a cube root works over Q(I Sqrt[3]).  The reduction writes c Log[A
 * + I B] outside any RootSum, which the presentation never put in real form
 * (its real form ran only on what it expanded out of a RootSum): 596 and 397
 * leaves, complex.  Now the real form (candidate C), and the logarithm
 * families merged in the function field (candidate D, ggMergeLogFamilies): the
 * four ArcTanh of coefficients 1/2, 1/4, 1/8, 1/8 are one logarithm of a unit,
 * the answer of the Trager and Bertrand methods */
static void test_imaginary_quadratic_constants(void) {
    TR_TRUE("With[{f = x/Sqrt[x^4 + 10 x^2 - 96 x - 71]}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 100 && Trager`RealJumps[f, r, x] === {}]]");
    TR_TRUE("With[{f = (x^6 - 2 x^3 + 4)/((x^3 - 4) (x^3 - 2)^(2/3) (x^3 - 1))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 260 && Trager`RealJumps[f, r, x] === {}]]");
    /* the merge itself: (y - x)(y + x) = 1 on y^2 = x^2 + 1, so
     * Log[x + y]/2 - Log[y - x]/2 = Log[(x + y)^2]/2 = Log[x + y] */
    TR_TRUE("With[{r = GeneralisedGoursat`Private`ggMergeLogFamilies[1/Sqrt[x^2 + 1],"
            " Log[x + Sqrt[x^2 + 1]]/2 - Log[Sqrt[x^2 + 1] - x]/2, x]},"
            " Count[r, _Log, {0, Infinity}] === 1 && PossibleZeroQ[r - Log[x + Sqrt[1 + x^2]]]]");
    /* a single logarithm, or a complex coefficient, is left alone */
    TR_TRUE("GeneralisedGoursat`Private`ggMergeLogFamilies[1/Sqrt[x^2 + 1], Log[x + Sqrt[x^2 + 1]], x] ==="
            " Log[x + Sqrt[x^2 + 1]]");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-24s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TC_TIMED(test_explicit_roots);
    TC_TIMED(test_quartic_binomial);
    TC_TIMED(test_biquadratic);
    TC_TIMED(test_cubic_binomial);
    TC_TIMED(test_quadratic);
    TC_TIMED(test_verified_or_kept);
    TC_TIMED(test_parametric_binomial);
    TC_TIMED(test_trager_binomials);
    TC_TIMED(test_real_continuous);
    TC_TIMED(test_jump_detector);
    TC_TIMED(test_complex_constants);
    TC_TIMED(test_imaginary_quadratic_constants);
    printf("goursat_presentation: %d assertions passed\n", tr_assertions);
    return 0;
}
