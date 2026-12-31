/* test_bronstein_phase4.c -- Phase 4 of the Bronstein completion campaign
 * (BRONSTEIN_PLAN.md, "Phase 4 design"): constant fields.
 *
 *  - 4.1, the constant field Q(i) with a literal I: the front end
 *    (brGaussianRationalQ, brConstantField, BronsteinScope / brScopeBody),
 *    factorisation over Q(i) (tragerFactorList under tragerConstantI),
 *    constant-field coefficient tests (constantFieldNumberQ), residue fields
 *    that contain i (residueField, fieldSubI, brFieldOver), and the refusal
 *    of primes p != 1 mod 4 (goodPrime) once I has an image mod p (4.1b);
 *  - the Q(i) battery: answers verified, certificates checked by hand
 *    (FriCAS reports "implementation incomplete" on Sqrt[Log[x] + I]).
 *  - 4.1b: I modulo p = 1 mod 4 (gfSqrtMinusOne, gfMod, goodPrime's consistent
 *    root), Gaussian residue polynomials (gaussianRootObjects), a Gaussian
 *    kappa at the special places (brGammaForm), the identity check over a
 *    residue field containing i;
 *  - 4.2: the trigonometric front end (brTrigFrontEnd, brTrigPresentation).
 */
#include "bronstein_test_utils.h"

static void test_qi_primitives(void) {
    BR_FALSE("tragerConstantI");
    BR_EQ("Length[tragerFactorList[z^2 + 1]]", "2");                         /* over Q: irreducible */
    BR_EQ("Block[{tragerConstantI = True}, Length[tragerFactorList[z^2 + 1]]]", "3");   /* over Q(i): splits */
    BR_EQ("Block[{tragerConstantI = True}, Length[tragerFactorList[z^2 - 2]]]", "2");   /* sqrt 2 not in Q(i) */
    BR_FALSE("constantFieldNumberQ[I/2]");
    BR_TRUE("Block[{tragerConstantI = True}, constantFieldNumberQ[1/2 - 3 I]]");
    BR_FALSE("Block[{tragerConstantI = True}, constantFieldNumberQ[Sqrt[2]]]");
    BR_TRUE("Block[{tragerConstantI = True}, rationalPolyQ[x^2 + I x - 1/2, x]]");
    /* an absolute residue field that contains i, I written in its generator */
    br_run("rfI = Block[{tragerConstantI = True}, residueField[z^2 - 2, z, tt]]; True");
    BR_TRUE("KeyExistsQ[rfI[\"F\"], \"I\"]");
    BR_EQ("kc[rfI[\"F\"], (rfI[\"F\"][\"I\"])^2 + 1]", "0");                  /* rep^2 = -1 in the field */
    BR_EQ("kc[rfI[\"F\"], I^2 + 1]", "0");
    BR_TRUE("kc[rfI[\"F\"], I] === kc[rfI[\"F\"], rfI[\"F\"][\"I\"]]");       /* fieldSubI */
    BR_TRUE("fieldSubI[fieldQ[], 2 + 3 I] === 2 + 3 I");
    BR_TRUE("KeyExistsQ[brFieldOver[{x}, rfI[\"F\"]], \"I\"]");
    BR_TRUE("brFieldOver[{x}, fieldQ[]] === fieldFn[{x}]");
    /* over Q(i) only primes p = 1 mod 4 are good (a degree-1 prime of Z[i]) */
    BR_EQ("Block[{tragerConstantI = True}, goodPrime[<|\"B\" -> <|\"x\" -> x, \"m\" -> 2, \"G\" -> x^3 + I|>|>, 7]]", "None");
    BR_EQ("Block[{tragerConstantI = True}, goodPrime[<|\"B\" -> <|\"x\" -> x, \"m\" -> 2, \"G\" -> x^3 + I|>|>, 3]]", "None");
}

static void test_qi_scope(void) {
    BR_EQ("BronsteinScope[Sqrt[x + I], x]", "\"InScope\"");
    BR_EQ("brScopeBody[Sqrt[Log[x]] E^(I x), x]", "\"InScope\"");
    BR_EQ("brConstantField[E^(I x) Sqrt[1 + E^(I x)]]", "\"QI\"");
}

static void test_qi_battery(void) {
    BR_ANTIDERIV("Sqrt[x + I]/x", "Bronstein");                              /* FriCAS agrees */
    BR_ANTIDERIV("D[Sqrt[x + I] Log[x], x]", "Bronstein");
    BR_ANTIDERIV("I Sqrt[Log[x]]/x", "Bronstein");
    BR_ANTIDERIV("E^(I x) Sqrt[1 + E^(I x)]", "Bronstein");
    BR_ANTIDERIV("Sqrt[1 + E^(I x)]", "Bronstein");
    BR_ANTIDERIV("D[Log[E^(I x) + Sqrt[1 + E^(2 I x)]], x]", "Bronstein");
    BR_ANTIDERIV("D[Sqrt[Log[x] + I] Log[x], x]", "Bronstein");
    BR_ANTIDERIV("1/Sqrt[E^(2 I x) + 1]", "Bronstein");
    BR_ANTIDERIV("(1 + I) Sqrt[x]/(x^2 + I)", "Bronstein");
    /* Int E^u Sqrt[u + I] du: b' + b (1 + 1/(2 (u + I))) = 1 has no rational b */
    BR_EQ("BronsteinIntegrate[Sqrt[Log[x] + I], x][[1]]", "\"not elementary\"");
}

/* C3.2: several independent square roots, split into Galois eigencomponents
 * (brKummerSplit); a component's certificate is one for the whole, the
 * components' answers add up. */
static void test_kummer_split(void) {
    BR_EQ("BronsteinIntegrate[E^x Sqrt[x] + Sqrt[1 + x] Log[x], x][[1]]", "\"not elementary\"");
    BR_EQ("BronsteinIntegrate[E^x/Sqrt[1 + x^3] + Log[x]/Sqrt[2 + x^4], x][[1]]", "\"not elementary\"");
    BR_TRUE("With[{f = D[Sqrt[x] Log[x] + Sqrt[1 + x^2] E^x, x]}, With[{F = BronsteinIntegrate[f, x]}, "
            "!ListQ[F] && Abs[N[(D[F, x] - f) /. x -> 13/10, 20]] < 10^-10]]");
    /* dependent radicals (Sqrt[4 x] = 2 Sqrt[x]) are not split */
    BR_TRUE("brKummerSplit[Sqrt[x] E^x + Sqrt[4 x] Log[x], x] === None");
    /* the components: one per Galois character, in the user's radicals */
    BR_TRUE("Sort[brKummerSplit[Sqrt[x] E^x + Sqrt[1 + x] Log[x], x]] === Sort[{E^x Sqrt[x], Sqrt[1 + x] Log[x]}]");
    BR_TRUE("Together[Total[brKummerSplit[(Sqrt[x] + Sqrt[1 + x])^2 E^x, x]] - (Sqrt[x] + Sqrt[1 + x])^2 E^x] === 0");
    /* the Kummer group: independent square roots give 2^m, dependent ones fewer */
    BR_EQ("brKummerOrder[{{x, 1/2}, {1 + x, 1/2}}, {x}]", "4");
    BR_EQ("brKummerOrder[{{x, 1/2}, {4 x, 1/2}}, {x}]", "2");
    BR_TRUE("brKummerSplitIntegrate[Sqrt[x] + Sqrt[1 + x], x] =!= None");
    BR_TRUE("brKummerSplitIntegrate[Sqrt[x] E^x, x] === None");
}

/* Campaign D1: terms over different radicals, integrated group by group
 * (brSupportSplitIntegrate). A group with a radical inside a kernel is out of
 * the single tower's reach (Phase 5) but each group alone is decided; one
 * certified group with the rest elementary certifies the whole. */
static void test_support_split(void) {
    /* 256 bbottomp-2-5: E^x/Sqrt[1 + x^2] (certified) + an elementary group over Sqrt[2 + x^2] */
    BR_EQ("BronsteinIntegrate[E^x/Sqrt[1 + x^2] + (x Log[x] + Sqrt[2 + x^2] Log[x + Sqrt[2 + x^2]])/(x Sqrt[2 + x^2]), x][[1]]",
          "\"not elementary\"");
    BR_EQ("BronsteinIntegrate[Log[x]/Sqrt[1 + x^2] + (x Log[x] + Sqrt[2 + x^2] Log[x + Sqrt[2 + x^2]])/(x Sqrt[2 + x^2]), x][[1]]",
          "\"not elementary\"");
    /* every group elementary: the sum, verified */
    BR_TRUE("With[{f = D[Log[x] Log[x + Sqrt[2 + x^2]] + E^x Sqrt[1 + x^3], x]}, With[{F = BronsteinIntegrate[f, x]}, "
            "!ListQ[F] && Abs[N[(D[F, x] - f) /. x -> 13/10, 20]] < 10^-10]]");
    /* two non-elementary groups: undecided by the split (D2), never a certificate;
     * the general engine takes the sum as a whole */
    BR_EQ("BronsteinIntegrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x][[1]]", "\"not elementary\"");
    BR_EQ("Block[{Bronstein`$GeneralCurves = False}, BronsteinIntegrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x]]",
          "{\"implementation incomplete\", \"several non-elementary support groups\"}");
    /* the groups: shared radicals join, at any depth; radical-free terms one group */
    BR_EQ("Length[brSupportGroups[{E^x Sqrt[x], Log[x + Sqrt[x]], Sqrt[1 + x], x, Log[x]}, x]]", "3");
    BR_EQ("Length[brSupportGroups[{Sqrt[x], Sqrt[1 + x], Sqrt[x] Sqrt[1 + x]}, x]]", "1");
    BR_EQ("Length[brSupportGroups[{E^x, Log[x]}, x]]", "1");
    BR_TRUE("brSupportSplitIntegrate[E^x/Sqrt[1 + x^2], x] === None");
    BR_TRUE("brSupportSplitBy[E^x Sqrt[x], {E^x Sqrt[x]}, x, False] === None");
    /* D2: a square root outside every kernel, independent of the others, splits f
     * into its two Galois components (E8 over the field of everything else) */
    BR_EQ("BronsteinIntegrate[E^x/Sqrt[1 + x^2] + Log[x + Sqrt[2 + x^2]]/x, x][[1]]", "\"not elementary\"");
    BR_EQ("brFreeRadicalSplitIntegrate[E^x/Sqrt[x] + Log[x + Sqrt[2 + x^2]]/x, x][[1]]", "\"not elementary\"");
    BR_TRUE("brFreeRadicalSplitIntegrate[E^x/Sqrt[1 + x^2] + Log[x + Sqrt[1 + x^2]]/x, x] === None");   /* inside a kernel */
    BR_TRUE("brFreeRadicalSplitIntegrate[E^x/Sqrt[x] + Sqrt[4 x] Log[x + Sqrt[2 + x^2]], x] === None"); /* dependent */
    BR_TRUE("brFreeRadicalSplitIntegrate[Sqrt[x] (1 + x)^x + Log[x + Sqrt[2 + x^2]], x] === None");     /* a hidden kernel */
    /* another radical in the denominators: the parts were not separated, and the split called itself without end */
    BR_TRUE("With[{e = brTogetherRadicals[1/(x - zY Sqrt[1 + x]) + 1/(x + zY Sqrt[1 + x])]}, Head[e] =!= Plus && PossibleZeroQ[e - 2 x/(x^2 - zY^2 (1 + x))]]");
    BR_EQ("brTogetherRadicals[1/Sqrt[x + Sqrt[x]] + Sqrt[x]]", "(1 + Sqrt[x] Sqrt[Sqrt[x] + x])/Sqrt[Sqrt[x] + x]");
    BR_TRUE("Module[{n = 0}, Block[{BronsteinIntegrate}, BronsteinIntegrate[g_, _] := (n++; {\"implementation incomplete\", \"\"});"
            " brFreeRadicalSplitIntegrate[D[Log[x + Sqrt[x + Sqrt[E^x + 1]]], x], x]]; n <= 2]");
    BR_TRUE("brFreeRadicalSplitIntegrate[E^x Sqrt[x], x] === None");                                     /* one radical */
    BR_TRUE("With[{f = D[Sqrt[x] E^x + Log[x] Log[x + Sqrt[2 + x^2]], x]}, With[{F = brFreeRadicalSplitOne[f, x, x]}, "
            "F =!= None && !ListQ[F] && Abs[N[(D[F, x] - f) /. x -> 13/10, 20]] < 10^-10]]");
    BR_TRUE("brFreeRadicalSplitOne[Sqrt[x] E^x Log[x + Sqrt[2 + x^2]], x, x] === None");                 /* one component */
    /* two non-elementary groups that add up to an elementary one are merged:
     * E^Sqrt[1 + x^3] + D[x Log[x + Sqrt[3 + x^3]]] (256 bcurvep-1-9), whose
     * partition by kernels separates the algebraic term from Log[x + Sqrt[3 + x^3]] */
    BR_EQ("BronsteinIntegrate[E^Sqrt[1 + x^3] + D[x Log[x + Sqrt[3 + x^3]], x], x][[1]]", "\"not elementary\"");
    /* an inner Quiet[Integrate`RischTranscendental[g, u]] (the genus-0 change of
     * variable) must not leave a held Integrate::nonelem past its Quiet: here f
     * is undecided (two non-elementary groups), so Integrate::nonelem must not
     * fire at all; only Integrate::incomplete does */
    BR_EQ("Block[{Bronstein`$GeneralCurves = False}, Check[Integrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x, Method -> \"Bronstein\"]; \"none\", "
          "\"nonelem\", {Integrate::nonelem}]]", "\"none\"");
    BR_EQ("Block[{Bronstein`$GeneralCurves = False}, Quiet[Check[Integrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x, Method -> \"Bronstein\"]; \"none\", "
          "\"incomplete\", {Integrate::incomplete}]]]", "\"incomplete\"");
    /* and a certified integrand still names the user's integrand, once */
    BR_EQ("Check[Integrate[Log[x + Sqrt[2 + x^2]]/x, x, Method -> \"Bronstein\"]; \"none\", \"nonelem\", {Integrate::nonelem}]",
          "\"nonelem\"");
    BR_EQ("brSupportSplitBy[E^x/Sqrt[x] + Sqrt[1 + x], {E^x/Sqrt[x], Sqrt[1 + x]}, x, False][[1]]", "\"not elementary\"");
    /* the partition by kernels: one radical, an exponential of a radical argument
     * beside a logarithm (256 bcurvep-1-6); each group is one curve monomial */
    BR_EQ("Length[brSupportGroups[{E^(x Sqrt[1 + x^3])/x, Sqrt[1 + x^3] Log[x], Sqrt[1 + x^3]}, x, True]]", "3");
    BR_EQ("BronsteinIntegrate[(2 E^(x Sqrt[1 + x^3]) x + 5 E^(x Sqrt[1 + x^3]) x^4 - 2 E^(x Sqrt[1 + x^3]) Sqrt[1 + x^3]"
          " + 2 x^2 (1 + x^3) Log[x])/(2 x^2 Sqrt[1 + x^3]), x][[1]]", "\"not elementary\"");
}

int main(void) {
    br_init();
    test_qi_primitives();
    test_qi_scope();
    test_qi_battery();
    test_kummer_split();
    test_support_split();
    BR_DONE("bronstein_phase4_tests");
    return 0;
}
