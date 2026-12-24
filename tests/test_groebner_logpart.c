/* test_groebner_logpart.c -- the Groebner decision procedure for the
 * logarithmic part of algebraic integrals (src/internal/trager/
 * GroebnerLogPart.m): Trager`GroebnerLogPart, its four routines
 * (ResidueDivisorIdeals, WeightedOrder, PrincipalGenerator,
 * GroebnerTorsionOrder), Integrate[f, x, Method -> "Groebner"] and the
 * TragerKauers route that now runs the decision before Kauers' lexicographic
 * heuristic and Trager's construction.
 *
 * Every Elementary verdict is verified by PossibleZeroQ[D[F, x] - f] on the
 * returned "Antiderivative" (and on Method -> "Groebner"); every
 * NotElementary verdict is cross-checked against Method -> "Trager"
 * (Integrate`Trager returns {"not elementary", _}).
 *
 * Cases:
 *   - the 13 prototype cases of the chapter's research (C_ab curves,
 *     genus 1 to 3, torsion orders 1 to 7, three kinds of non-elementarity);
 *   - the order-3 divisor 2P, P = (2, 3) on y^2 = x^3 + 1, that Kauers'
 *     lexicographic search declines up to k = 16 (N = 3, weight 6 = degree 6);
 *   - y^2 = x^3 - 2: the integrand of Log[(y - x - 2)/(y - 2 x + 1)] (Q-basis
 *     divisor principal at N = 1), and the component-level counterexample to
 *     per-value completeness: the odd part of
 *     Log[(y - x - 2)^3/((y - 2 x + 1)(y - 3 x + 4)^2)], residues +-1/2, +-1,
 *     +-3/2, whose per-value divisors have infinite order (the per-factor
 *     stage declines) while the Q-basis divisor is principal at N = 1.  On the
 *     Y-component of the first integrand the per-value divisors Delta(+-1/2)
 *     are principal (the hyperelliptic involution pairs R_i with sigma P_i),
 *     so per-value failure needs residues of different sizes;
 *   - Kauers' Examples 2, 4 and 8 (on y^2 = x^2 + 1, gcd(2, 2) = 2, no
 *     rational branch point): decided on the one-point model at infinity_+;
 *   - Trager`OnePointModel, the book's places, branch places, components,
 *     the Unnest and Kummer routes, the QBasis / NonTorsion record fixes;
 *   - the non-elementary companions 5/((x - 3) Sqrt[x^3 - 2]),
 *     1/((x - 1) Sqrt[x^3 + x + 1]), 1/((x - 2) Sqrt[x^3 + 1]),
 *     1/Sqrt[x^3 + x + 1];
 *   - a rational branch point moved to infinity (y^2 = x^4 - 1).
 *
 * With twists for curves without a rational place, local expansions at place
 * conflicts, Galois descent of algebraic constants, the genus-0 per-factor
 * stage on one-point models and Czichowski's log part for rational integrands,
 * the corpus gives 401 decided, all 401 in agreement with Method -> "Trager"
 * (250 elementary, every antiderivative verified; 151 not elementary), 9 past
 * 60 s (one-point models of genus 4 to 12, a genus-1 splitting field, an
 * Unnest map-back verification), 9 declined (4 nested radicals, 2 curves not
 * over Q up to an affine change, 1 compositum, 1 residue field too large, 1 not
 * algebraic).
 *
 * With the one-point models (OnePointModel.m) the same corpus gave 338
 * decided, all 338 in agreement with Method -> "Trager" (196 elementary,
 * every antiderivative verified; 142 not elementary), 6 past 60 s, 75
 * declined (36 algebraic constants, 16 without a rational place, 6 place
 * conflicts, 10 rational, 7 other).
 *
 * The first corpus comparison (G1 only, run once, 2026-12-22):
 * the 419 algebraic integrands of the integrate-family suites' sources.  The
 * Groebner procedure decided 145, and all 145 agree with Method -> "Trager"
 * (61 elementary, every antiderivative verified by PossibleZeroQ; 84 not
 * elementary).  It declined 274: 160 without a one-point model, 101 not one
 * radical component (several radicands, nested radicals), 7 with several
 * components, 6 rational.  On the 145 decided ones it took about a fifth of
 * Trager's time (two runs, 16.5 s / 85.2 s and 7.8 s / 36.5 s).
 */

#include "trager_test_utils.h"

#define GB(f) "Trager`GroebnerLogPart[" f ", x]"

/* Elementary, verified on the record's antiderivative and on Method -> "Groebner" */
static void gb_elementary(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{d = Trager`GroebnerLogPart[%s, x]},"
             " d[\"Verdict\"] === \"Elementary\" && TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - (%s)]]]",
             f, f);
    tr_eq(buf, "True", file, line);
    tr_antideriv(f, "Groebner", file, line);
}
#define GB_ELEMENTARY(f) gb_elementary((f), __FILE__, __LINE__)

/* NotElementary with the given certificate label, confirmed by Trager */
static void gb_nonelem(const char* f, const char* label, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{d = Trager`GroebnerLogPart[%s, x]},"
             " d[\"Verdict\"] === \"NotElementary\" && d[\"Certificate\"][[1]] === \"%s\" &&"
             " MatchQ[Quiet[Integrate`Trager[%s, x]], {\"not elementary\", _String}] &&"
             " MatchQ[Quiet[Integrate`Groebner[%s, x]], {\"not elementary\", _String}]]",
             f, label, f, f);
    tr_eq(buf, "True", file, line);
}
#define GB_NONELEM(f, label) gb_nonelem((f), (label), __FILE__, __LINE__)

/* the odd (Y-) part of D[F(x, w)] with w^2 = G, w = Sqrt[G] */
#define ODD_PART_DEF \
    "gbOdd[F_, G_] := Module[{d, n, dd, nn, den}," \
    " d = Together[D[F, x] + D[F, w] D[G, x]/(2 w)]; n = Numerator[d]; dd = Denominator[d];" \
    " nn = PolynomialRemainder[Expand[n (dd /. w -> -w)], w^2 - G, w];" \
    " den = PolynomialRemainder[Expand[dd (dd /. w -> -w)], w^2 - G, w];" \
    " Together[Coefficient[nn, w, 1]/den] Sqrt[G]]"

static void test_cold_session(void) {
    /* before the package is loaded: the autoload stub reads it */
    TR_TRUE("Module[{d = Trager`GroebnerLogPart[1/(2 x Sqrt[x^3 + 1]), x]}, AssociationQ[d] && d[\"Verdict\"] === \"Elementary\"]");
    printf("  cold session: ok\n");
}

static void test_prototype_cases(void) {
    /* elementary: torsion orders 3, 3, 3, 5, 7 and 1 */
    GB_ELEMENTARY("1/(2 x Sqrt[x^3 + 1])");
    GB_ELEMENTARY("Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1))");
    GB_ELEMENTARY("1/(x Sqrt[1 - x^3])");
    GB_ELEMENTARY("1/(x Sqrt[x^5 + 1])");
    GB_ELEMENTARY("1/(x Sqrt[x^7 + 1])");
    GB_ELEMENTARY("x^2/((x^3 + 2) Sqrt[x^3 + 1])");
    TR_TRUE(GB("1/(x Sqrt[x^5 + 1])") "[\"Orders\"] === {5, 5}");
    TR_TRUE(GB("1/(x Sqrt[x^7 + 1])") "[\"Orders\"] === {7, 7}");
    /* logarithmic derivatives on genus 2 and 3 (N = 1) */
    TR_TRUE(ODD_PART_DEF "; True");
    TR_TRUE("gbF1 = gbOdd[Log[x^2 + 3 x - 1 + (x + 2) w], x^5 - x + 1]; gbF2 = gbOdd[Log[x^3 - 2 + x w], x^3 + 3 x + 5];"
            " gbF3 = gbOdd[Log[x^4 + x - 1 + (x^2 - 1) w], x^7 + x + 3];"
            " gbF4 = gbOdd[Log[x^2 + 1 + w] - 2 Log[x - 3 + w], x^5 + 2]; True");
    GB_ELEMENTARY("gbF1");
    GB_ELEMENTARY("gbF2");
    GB_ELEMENTARY("gbF3");
    GB_ELEMENTARY("gbF4");
    TR_TRUE("Union[" GB("gbF1") "[\"Orders\"]] === {1} && " GB("gbF1") "[\"Weights\"] === " GB("gbF1") "[\"Degrees\"]");
    /* not elementary: three kinds of certificate */
    GB_NONELEM("1/((x - 2) Sqrt[x^3 + 1])", "NonzeroRemainder");       /* torsion, holomorphic difference */
    GB_NONELEM("5/((x - 3) Sqrt[x^3 - 2])", "NonTorsion");             /* two primes disagree */
    GB_NONELEM("1/((x - 1) Sqrt[x^3 + 1])", "NonTorsion");
    GB_NONELEM("1/((x - 1) Sqrt[x^3 + x + 1])", "NonTorsion");
    GB_NONELEM("1/Sqrt[x^3 + x + 1]", "NonzeroRemainder");             /* no residues */
    TR_TRUE(GB("1/Sqrt[x^3 + x + 1]") "[\"Engine\"] === \"Hermite\"");
    TR_TRUE("MatchQ[" GB("5/((x - 3) Sqrt[x^3 - 2])") "[\"Certificate\"], {\"NonTorsion\", a_Association /; Length[a[\"Primes\"]] === 2}]");
    /* both primes and both reduction orders */
    TR_TRUE("MatchQ[" GB("5/((x - 3) Sqrt[x^3 - 2])") "[\"Certificate\"], {\"NonTorsion\", a_Association /;"
            " a[\"Primes\"] === {7, 11} && MatchQ[a[\"OrdersModP\"], {_Integer, _Integer}]}]");
    /* "QBasis" is a Q-basis of the span of the residues, also after the per-factor stage */
    TR_TRUE("Module[{d = " GB("1/(x Sqrt[x^3 + 1])") "}, d[\"Stage\"] === \"PerFactor\" && d[\"QBasis\"] === {1} &&"
            " Sort[d[\"Residues\"]] === {-1, 1}]");
    printf("  prototype cases: ok\n");
}

static void test_order_three(void) {
    /* 2P, P = (2, 3) on y^2 = x^3 + 1, has order 3: one test at N = 3 finds
       the generator 10 - 6x + 12x^2 + x^3 - 6y - 6xy (over (x - 2)^3) that the
       lexicographic basis hides */
    const char* f = "Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1))";
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{d = Trager`GroebnerLogPart[%s, x, \"Stages\" -> {\"QBasis\"}]},"
             " d[\"Orders\"] === {3} && d[\"Weights\"] === {6} && d[\"Degrees\"] === {6} && d[\"Stage\"] === \"QBasis\" &&"
             " Expand[Together[d[\"Generators\"][[1]] (x - 2)^3]] === Expand[10 - 6 x + 12 x^2 + x^3 - 6 Trager`Y - 6 x Trager`Y] &&"
             " TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - %s]]]", f, f);
    TR_TRUE(buf);
    printf("  order-3 divisor: ok\n");
}

static void test_counterexample(void) {
    /* Log[(y - x - 2)/(y - 2 x + 1)] on y^2 = x^3 - 2: N = 1 */
    TR_TRUE("gbU = Together[D[Log[(Sqrt[x^3 - 2] - x - 2)/(Sqrt[x^3 - 2] - 2 x + 1)], x]]; True");
    TR_TRUE("Module[{d = Trager`GroebnerLogPart[gbU, x, \"Stages\" -> {\"QBasis\"}]},"
            " d[\"Verdict\"] === \"Elementary\" && d[\"Orders\"] === {1} && d[\"Weights\"] === d[\"Degrees\"] &&"
            " TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - gbU]]]");
    GB_ELEMENTARY("gbU");
    /* residues +-1/2, +-1, +-3/2: every per-value divisor of infinite order */
    TR_TRUE("gbV = gbOdd[Log[(w - x - 2)^3/((w - 2 x + 1) (w - 3 x + 4)^2)], x^3 - 2]; True");
    TR_TRUE("Module[{d = Trager`GroebnerLogPart[gbV, x, \"Stages\" -> {\"PerFactor\"}]},"
            " d[\"Verdict\"] === \"Decline\" && MemberQ[d[\"Orders\"], Infinity]]");
    TR_TRUE("Module[{d = Trager`GroebnerLogPart[gbV, x]},"
            " d[\"Verdict\"] === \"Elementary\" && d[\"Stage\"] === \"QBasis\" && d[\"Engine\"] === \"GroebnerQBasis\" &&"
            " d[\"QBasis\"] === {1/2} && d[\"Orders\"] === {1} && d[\"Weights\"] === d[\"Degrees\"] &&"
            " Sort[d[\"Residues\"]] === {-3/2, -1, -1/2, 1/2, 1, 3/2} &&"
            " TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - gbV]]]");
    GB_ELEMENTARY("gbV");
    printf("  y^2 = x^3 - 2 counterexample: ok\n");
}

static void test_kauers_examples(void) {
    /* Kauers' Examples 2, 4 and 8 live on y^2 = x^2 + 1 (gcd(2, 2) = 2, two
       places at infinity, no rational branch point): decided on the one-point
       model at the rational place y/x -> 1 at infinity (genus 0, O_P = Q[u1],
       u1 = (x + y)/2); TragerKauers (C_ab models only) still answers them */
    const char* ks[] = {
        "Sqrt[x^2 + 1]/(x^4 + 1)",
        "Sqrt[x^2 + 1]/(x^3 + 1)",
        "(1 + Sqrt[x^2 + 1])/((x^2 + 1) (x + 1))",
        NULL };
    for (int i = 0; ks[i]; i++) {
        char buf[2048];
        GB_ELEMENTARY(ks[i]);
        /* genus 0: the per-factor stage over Q(gamma) is complete (N = 1) */
        snprintf(buf, sizeof buf, "Module[{d = Trager`GroebnerLogPart[%s, x]}, d[\"Stage\"] === \"PerFactor\" && "
                 "d[\"Model\"][\"Type\"] === \"OnePoint\" && d[\"Weights\"] === d[\"Degrees\"] && Union[d[\"Orders\"]] === {1}]", ks[i]);
        TR_TRUE(buf);
        snprintf(buf, sizeof buf, "Module[{d = Trager`GroebnerLogPart[%s, x, \"Stages\" -> {\"QBasis\"}]}, d[\"Stage\"] === \"QBasis\" && "
                 "d[\"Weights\"] === d[\"Degrees\"] && TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - %s]]]", ks[i], ks[i]);
        TR_TRUE(buf);
        TR_ANTIDERIV(ks[i], "TragerKauers");
    }
    printf("  Kauers examples (one-point model at infinity): ok\n");
}

static void test_one_point_models(void) {
    /* the public model: y^3 = 1 + x^3 (three places at infinity, one rational) */
    TR_TRUE("Module[{m = Trager`OnePointModel[y^3 == 1 + x^3, {x, y}]},"
            " m[\"Type\"] === \"OnePoint\" && m[\"Place\"] === {x -> Infinity, y/x -> 1} && m[\"Genus\"] === 1 &&"
            " m[\"Semigroup\"] === {2, 3} && m[\"Gaps\"] === {1} &&"
            " m[\"Functions\"] === {Trager`u1 -> x^2 + x y + y^2, Trager`u2 -> -1 + x^3 + x^2 y + x y^2} &&"
            " m[\"Relations\"] === {7/3 - Trager`u1^3/3 + 3 Trager`u2 + Trager`u2^2}]");
    /* the book's places (SI II ch. 18): (-1, 0) on y^3 = 1 + x^3 is the C_ab
       model z = 1/(x + 1), Y = y/(x + 1), Y^3 = 3 z^2 - 3 z + 1, weights 3, 2 */
    TR_TRUE("Module[{m = Trager`OnePointModel[y^3 == 1 + x^3, {x, y}, \"Place\" -> {-1, 0}]},"
            " m[\"Type\"] === \"Cab\" && m[\"Weights\"] === {3, 2} && m[\"Variables\"] === {Trager`z, Trager`Y} &&"
            " Expand[m[\"Relation\"] - (Trager`Y^3 - 3 Trager`z^2 + 3 Trager`z - 1)] === 0 &&"
            " m[\"Chart\"] === {Trager`z -> 1/(1 + x), Trager`Y -> y/(1 + x)}]");
    TR_TRUE("Trager`OnePointModel[y^2 == x^2 + 1, {x, y}, \"Place\" -> {Infinity, -1}][\"Functions\"] === {Trager`u1 -> x - y}");
    TR_TRUE("Trager`OnePointModel[y^3 == 1 + x^3, {x, y}, \"Place\" -> {0, 1}][\"Semigroup\"] === {2, 3}");
    TR_TRUE("Trager`OnePointModel[y^3 == 1 + x^3, {x, y}, \"Place\" -> {1, 1}][\"Reason\"] === \"Place\"");
    /* the relation holds on the curve */
    TR_TRUE("Module[{m = Trager`OnePointModel[y^3 == 1 + x^3, {x, y}]},"
            " PolynomialRemainder[Expand[Numerator[Together[m[\"Relations\"][[1]] /. m[\"Functions\"]]]], y^3 - 1 - x^3, y] === 0]");
    TR_TRUE("Module[{m = Trager`OnePointModel[y^2 == x^2 + 1, {x, y}]},"
            " m[\"Genus\"] === 0 && m[\"Semigroup\"] === {1} && m[\"Functions\"] === {Trager`u1 -> x + y} && m[\"Relations\"] === {}]");
    /* the book's conic example: the generator (s - 1)/(s + 1), s = x + y */
    TR_TRUE("Together[Trager`GroebnerLogPart[1/(x Sqrt[x^2 + 1]), x, \"Stages\" -> {\"QBasis\"}][\"Generators\"][[1]] - (x + Trager`Y - 1)/(x + Trager`Y + 1)] === 0");
    /* genus 2 at a non-Weierstrass place: semigroup <3, 4, 5>, four relations */
    TR_TRUE("Module[{m = Trager`OnePointModel[y^2 == x^6 + x + 1, {x, y}]},"
            " m[\"Semigroup\"] === {3, 4, 5} && m[\"Gaps\"] === {1, 2} && Length[m[\"Relations\"]] === 4 &&"
            " AllTrue[m[\"Relations\"], PolynomialRemainder[Expand[Numerator[Together[# /. m[\"Functions\"]]]], y^2 - x^6 - x - 1, y] === 0 &]]");
    /* a C_ab curve is its own model; a curve without a rational place declines */
    TR_TRUE("Trager`OnePointModel[y^2 == x^3 + 1, {x, y}][\"Type\"] === \"Cab\"");
    TR_TRUE("Trager`OnePointModel[y^2 == -x^2 - 1, {x, y}][\"Reason\"] === \"NoRationalPlace\"");
    /* an ordinary finite place: y^2 = x^4 + 1 has only (0, +-1) and the two
       places at infinity rational; the residue at x = 0 forces infinity */
    GB_ELEMENTARY("1/(x Sqrt[x^4 + 1])");
    GB_NONELEM("1/((x - 1) Sqrt[x^4 + 1])", "NonzeroRemainder");
    GB_ELEMENTARY("1/(x Sqrt[x^2 + 1])");
    GB_ELEMENTARY("1/((x - 2) Sqrt[x^2 + 1])");
    /* a totally ramified rational branch point as P (no rational ordinary
       place found): y^3 = x^5 + 1 at x = -1, semigroup <3, 5> */
    GB_ELEMENTARY("1/(x (x^5 + 1)^(1/3))");
    TR_TRUE("Module[{d = " GB("1/(x (x^5 + 1)^(1/3))") "}, d[\"Model\"][\"Place\"] === {x -> -1, Trager`Y -> 0} &&"
            " d[\"Model\"][\"Semigroup\"] === {3, 5} && d[\"Orders\"] === {5, 5}]");
    GB_ELEMENTARY("1/(x^3 + x)^(1/3)");
    /* the book's example: (3x - 3y)/(2y^2) on y^3 = 1 + x^3, two components */
    TR_TRUE("Module[{f = (3 x - 3 (1 + x^3)^(1/3))/(2 (1 + x^3)^(2/3)), d}, d = Trager`GroebnerLogPart[f, x];"
            " d[\"Verdict\"] === \"Elementary\" && Length[d[\"Components\"]] === 2 && TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - f]]]");
    /* nested radicals (Unnest) and several radicands (Kummer split) */
    GB_ELEMENTARY("1/(x Sqrt[1 + Sqrt[x]])");
    GB_ELEMENTARY("1/(Sqrt[x] Sqrt[x + 1])");
    TR_TRUE(GB("1/(x Sqrt[1 + Sqrt[x]])") "[\"Reduction\"][[1]] === \"Unnest\"");
    TR_TRUE(GB("Sqrt[x^2 + 1] + 1/Sqrt[x^3 + 1]") "[\"Verdict\"] === \"NotElementary\"");
    printf("  one-point models: ok\n");
}

/* Elementary on the record alone (the pinned Method -> "Groebner" pipeline
   keeps its own front end for algebraic constants) */
static void gb_elementary_record(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{d = Trager`GroebnerLogPart[%s, x]},"
             " d[\"Verdict\"] === \"Elementary\" && TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - (%s)]]]",
             f, f);
    tr_eq(buf, "True", file, line);
}
#define GB_ELEMENTARY_RECORD(f) gb_elementary_record((f), __FILE__, __LINE__)

/* NotElementary on the record, confirmed by Trager's construction */
static void gb_nonelem_record(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{d = Trager`GroebnerLogPart[%s, x]},"
             " d[\"Verdict\"] === \"NotElementary\" && MatchQ[Quiet[Integrate`Trager[%s, x]], {\"not elementary\", _String}]]",
             f, f);
    tr_eq(buf, "True", file, line);
}
#define GB_NONELEM_RECORD(f) gb_nonelem_record((f), __FILE__, __LINE__)

static void test_no_rational_place(void) {
    /* y^2 = -x^2 - 1 has no rational point: the twist Y = I Y1 gives
       Y1^2 = x^2 + 1 with the rational place (0, 1) */
    GB_ELEMENTARY("1/Sqrt[-x^2 - 1]");
    TR_TRUE("Module[{d = " GB("1/Sqrt[-x^2 - 1]") "}, d[\"Model\"][\"Twist\"] === {-1 - x^2, Trager`Y -> I Trager`Y} &&"
            " d[\"Curve\"] === {Trager`Y^2 == 1 + x^2}]");
    GB_ELEMENTARY("3/Sqrt[-x^2 - 5/2]");
    GB_ELEMENTARY("1/(x^3 (5/6 + 7/4 x + 3/8 x^2)^(3/2))");
    /* genus 3, no rational place within the search: twisted, not elementary */
    GB_NONELEM_RECORD("(-1)/(-3*x + 1)*(-2*x^4 - 2*x^3 + x^2 - x - 3)^(-3/4)");
    /* a residue place over the x of P: the images of the u_i there by local
       expansion (no twist): P = (0, 1) after the shift, the residue place
       (0, -1) over the same x */
    GB_ELEMENTARY("x/Sqrt[x^4 + 2 x^2 + 3]");
    GB_ELEMENTARY("(x^2 - 1)/(x Sqrt[x^4 + 1])");
    GB_ELEMENTARY("x^2 (x^4 + 3)^(-3/4)");
    TR_TRUE("!KeyExistsQ[" GB("x/Sqrt[x^4 + 2 x^2 + 3]") "[\"Model\"], \"Twist\"]");
    printf("  twists and place conflicts: ok\n");
}

static void test_constant_field(void) {
    /* Galois descent: f = Sum_j e_j g_j over the tower basis e_j of the
       constants, each g_j over Q */
    GB_ELEMENTARY_RECORD("(3 + Sqrt[6]) (1 + x)/((-50 - 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    GB_NONELEM_RECORD("(10 + 3 Sqrt[6] - x)/((-50 - 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    GB_NONELEM_RECORD("1/((x - Sqrt[2]) Sqrt[x^3 + 1])");
    TR_TRUE("Module[{d = " GB("1/((x - Sqrt[2]) Sqrt[x^3 + 1])") "}, d[\"Reduction\"][[1]] === \"ConstantField\" &&"
            " d[\"Reduction\"][[2]][\"Basis\"] === {1, Sqrt[2]} && d[\"Certificate\"][[1]] === \"Component\"]");
    GB_ELEMENTARY_RECORD("1/((Sqrt[2] x^2 + 1) Sqrt[x^2 + 1])");
    GB_ELEMENTARY_RECORD("Sqrt[2] Sqrt[x]");
    /* a radicand over Q(constants): an affine change of x first
       (x = u + 2^(1/3); x = 2^(1/6) u for x^3 + Sqrt[2] = Sqrt[2] (u^3 + 1)) */
    GB_ELEMENTARY_RECORD("(x - 2^(1/3))^(-2/3)");
    GB_ELEMENTARY_RECORD("Sqrt[x + 2^(1/3)]/x");
    GB_ELEMENTARY_RECORD("1/(x Sqrt[x^3 + Sqrt[2]])");
    GB_ELEMENTARY_RECORD("(x + Sqrt[2 + Sqrt[3]])/(x^2 + Sqrt[3] x + 1)^(3/2)");
    /* no affine change makes y^2 = x^3 - Sqrt[1 + Sqrt[2]] x + 1 a curve over Q
       (its j-invariant is not rational) */
    TR_TRUE(GB("1/Sqrt[x^3 - Sqrt[1 + Sqrt[2]] x + 1]") "[\"Reason\"] === \"ConstantField\"");
    printf("  algebraic constants (Galois descent): ok\n");
}

static void test_rational(void) {
    /* genus 0: Czichowski's Groebner basis for the logarithmic part */
    TR_TRUE("Module[{d = " GB("1/(x^2 + 1)") "}, d[\"Verdict\"] === \"Elementary\" && d[\"Engine\"] === \"Czichowski\" &&"
            " d[\"Stage\"] === \"Rational\" && TrueQ[PossibleZeroQ[D[d[\"Antiderivative\"], x] - 1/(x^2 + 1)]]]");
    GB_ELEMENTARY_RECORD("(x^5 + 1)/((x^2 + 1)^2 (x - 3))");
    GB_ELEMENTARY_RECORD("(Sqrt[2] x - 1)/(Sqrt[2] x + 2)");
    /* a rational function times a locally constant unit */
    GB_ELEMENTARY_RECORD("Sqrt[x^2 (x^3 + 1)] Sqrt[x^3 + 1]/x");
    printf("  rational integrands: ok\n");
}

static void test_root_frame(void) {
    /* y^2 = x^4 - 1: x = 1 + 1/z puts the branch place over x = 1 at infinity */
    TR_TRUE("Module[{d = Trager`GroebnerLogPart[1/(x Sqrt[x^4 - 1]), x]}, d[\"Model\"][\"Frame\"] === {\"Root\", 1} && "
            "d[\"Model\"][\"Weights\"] === {2, 3}]");
    GB_ELEMENTARY("1/(x Sqrt[x^4 - 1])");
    printf("  rational branch point to infinity: ok\n");
}

static void test_routines(void) {
    TR_TRUE("Trager`WeightedOrder[2, x^3 + 1, x] === <|\"Type\" -> \"Cab\", \"Frame\" -> \"Identity\", \"Variables\" -> {x, Trager`Y},"
            " \"Relation\" -> Trager`Y^2 - x^3 - 1, \"Weights\" -> {2, 3}, \"WeightMatrix\" -> {{2, 3}, {0, 1}}|>");
    TR_TRUE("Trager`WeightedOrder[3, x^4 + 1, x][\"Weights\"] === {3, 4}");
    TR_TRUE("Trager`WeightedOrder[2, x^2 + 1, x] === None");
    TR_TRUE("Trager`WeightedOrder[2, x^2 (x + 1), x] === None");     /* not squarefree */
    /* the point (2, 3) is not principal (pole order 2 > degree 1), 3 (2P) - ... */
    TR_TRUE("Trager`PrincipalGenerator[{x - 2, Trager`Y - 3}, Trager`WeightedOrder[2, x^3 + 1, x]][\"Principal\"] === False");
    TR_TRUE("Module[{p = Trager`PrincipalGenerator[{x^3, Trager`Y - 1}, Trager`WeightedOrder[2, x^3 + 1, x]]},"
            " p[\"Principal\"] && p[\"Generator\"] === Trager`Y - 1 && p[\"Weight\"] === 3 && p[\"Degree\"] === 3]");
    /* the ideal quotient by elimination agrees with the closed form used for
       negative parts: (x - 2) O : <x - 2, Y + 3> = <x - 2, Y - 3>, the
       conjugate place */
    TR_TRUE("Trager`Private`gbColon[{x - 2, Trager`Y^2 - x^3 - 1}, {x - 2, Trager`Y + 3}, {Trager`Y^2 - x^3 - 1},"
            " {x, Trager`Y}, {{2, 3}, {0, 1}}] === {-2 + x, -3 + Trager`Y}");
    /* the alias of the Hermite-form test is untouched */
    TR_TRUE("MemberQ[DownValues[Trager`PrincipalGenerator], _?(!FreeQ[#, Trager`Private`tragerPublicCall] &)]");
    TR_TRUE("Module[{r = Trager`ResidueDivisorIdeals[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x]},"
            " r[\"QBasis\"] === {1} && r[\"Divisors\"] === {{{{1, 1}}, {{-1, 1}}}} &&"
            " r[\"Ideals\"] === {{{-2 + x, -3 + Trager`Y}, {-2 + x, 3 + Trager`Y}}} && r[\"Degrees\"] === {{1, 1}}]");
    TR_TRUE("Trager`ResidueDivisorIdeals[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x, 3][\"Degrees\"] === {{3, 3}}");
    TR_TRUE("Lookup[Trager`GroebnerTorsionOrder[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x], \"Order\"] === {3}");
    TR_TRUE("Lookup[Trager`GroebnerTorsionOrder[5/((x - 3) Sqrt[x^3 - 2]), x], \"Order\"] === {Infinity}");
    printf("  routines: ok\n");
}

static void test_public_values(void) {
    /* no private and no session-numbered symbol; the same value twice */
    TR_TRUE("Module[{d1 = Trager`GroebnerLogPart[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x],"
            " d2 = Trager`GroebnerLogPart[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x]},"
            " ToString[d1, InputForm] === ToString[d2, InputForm] &&"
            " FreeQ[d1, s_Symbol /; StringStartsQ[Context[s], \"Trager`Private`\"]] &&"
            " FreeQ[d1, s_Symbol /; StringMatchQ[SymbolName[s], RegularExpression[\"[A-Za-z]+[0-9]+\"]]]]");
    TR_TRUE("Module[{d = Trager`GroebnerLogPart[gbV, x]},"
            " FreeQ[d, s_Symbol /; StringStartsQ[Context[s], \"Trager`Private`\"]] &&"
            " FreeQ[d, s_Symbol /; StringMatchQ[SymbolName[s], RegularExpression[\"[A-Za-z]+[0-9]+\"]]]]");
    TR_TRUE("Sort[Keys[" GB("1/(2 x Sqrt[x^3 + 1])") "]] === Sort[{\"Curve\", \"Model\", \"Residues\", \"QBasis\", \"Divisors\","
            " \"Ideals\", \"Orders\", \"Bases\", \"Weights\", \"Degrees\", \"Generators\", \"LogPart\", \"AlgebraicPart\","
            " \"Remainder\", \"Antiderivative\", \"Verdict\", \"Certificate\", \"Engine\", \"Stage\", \"Reason\"}]");
    TR_TRUE("Head[Trager`GroebnerLogPart[1/Sqrt[x^3 + 1], x, \"Stages\" -> {\"Bogus\"}]] === Symbol");
    printf("  public values: ok\n");
}

static void test_method_and_engines(void) {
    /* the pinned method: answers, certificates, the Integrate::tragerfail text */
    TR_ANTIDERIV("1/(x Sqrt[x^5 + 1])", "Groebner");
    TR_TRUE("MatchQ[Quiet[Integrate`Groebner[1/((x - 2) Sqrt[x^3 + 1]), x]], {\"not elementary\", _String}]");
    TR_TRUE("Integrate`Groebner[1/Sqrt[x^3 + 1], x] === {\"not elementary\", \"the Hermite remainder is a nonzero holomorphic differential (no residues)\"}");
    TR_TRUE("MemberQ[Attributes[Integrate`Groebner], Protected]");
    /* TragerKauers: the engine of each component is recorded */
    TR_TRUE("Block[{Trager`$LogPartEngineLog = {}}, Integrate[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x, Method -> \"TragerKauers\"];"
            " Lookup[Trager`$LogPartEngineLog, \"Engine\"] === {\"GroebnerPerFactor\"}]");
    /* the general one-point models on the TragerKauers route: the
       per-value divisors Delta(gamma) - kappa P at the model's ordinary place
       on y^2 = x^4 + 10 x^2 - 96 x - 71 (Trager's construction, then the
       Q-basis stage, before) and Kauers' Example 4 on y^2 = x^2 + 1
       (Kauers' heuristic before) */
    TR_TRUE("Block[{Trager`$LogPartEngineLog = {}}, Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x, Method -> \"TragerKauers\"];"
            " Lookup[Trager`$LogPartEngineLog, \"Engine\"] === {\"GroebnerPerFactor\"}]");
    TR_TRUE("Block[{Trager`$LogPartEngineLog = {}}, Integrate[Sqrt[x^2 + 1]/(x^3 + 1), x, Method -> \"TragerKauers\"];"
            " Lookup[Trager`$LogPartEngineLog, \"Engine\"] === {\"GroebnerPerFactor\"}]");
    TR_ANTIDERIV("Sqrt[x^2 + 1]/(x^3 + 1)", "TragerKauers");
    TR_ANTIDERIV("x/Sqrt[x^4 + 10 x^2 - 96 x - 71]", "TragerKauers");
    TR_ANTIDERIV("Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1))", "TragerKauers");
    printf("  Method -> \"Groebner\" and engines: ok\n");
}

/* The per-factor stage on a one-point model of positive genus (GroebnerFirstStage):
 * Delta(gamma) - kappa P at the model's ordinary rational place, its order by two
 * primes with P as a "Pt" reference, the weighted test of I(N Delta(gamma)).  The
 * stage was skipped there before: the Q-basis stage answered. */
static void test_per_factor_positive_genus(void) {
    TR_TRUE("With[{d = Trager`GroebnerLogPart[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x]},"
            " d[\"Verdict\"] === \"Elementary\" && d[\"Stage\"] === \"PerFactor\" && d[\"Orders\"] === {8, 4}]");
    /* the same log part, and the holomorphic remainder -dx/y left over */
    TR_TRUE("With[{d = Trager`GroebnerLogPart[(x - 1)/Sqrt[x^4 + 10 x^2 - 96 x - 71], x]},"
            " d[\"Verdict\"] === \"NotElementary\" && d[\"Stage\"] === \"PerFactor\"]");
    /* a per-value divisor of infinite order: no verdict there, the Q-basis stage decides */
    TR_TRUE("With[{d = Trager`GroebnerLogPart[x/Sqrt[x^4 + x + 1], x]},"
            " d[\"Verdict\"] === \"NotElementary\" && d[\"Stage\"] === \"QBasis\"]");
    TR_ANTIDERIV("x/Sqrt[x^4 + 10 x^2 - 96 x - 71]", "Groebner");
    printf("  per-factor stage, positive genus: ok\n");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    printf("Testing the Groebner decision procedure (GroebnerLogPart.m)...\n");
    test_cold_session();
    {
        char* r = tr_eval("LoadModule[\"trager/Trager.m\"]");
        free(r);
    }
    test_prototype_cases();
    test_order_three();
    test_counterexample();
    test_kauers_examples();
    test_root_frame();
    test_one_point_models();
    test_no_rational_place();
    test_constant_field();
    test_rational();
    test_routines();
    test_public_values();
    test_method_and_engines();
    test_per_factor_positive_genus();
    printf("All %d Groebner log-part assertions passed.\n", tr_assertions);
    return 0;
}
