/* test_trager_schultz2015.c
 *
 * Fixtures from two papers on Trager's algorithm, run through the public
 * surface (Integrate[..., Method -> "Trager"], the Trager` curve functions):
 *
 *   [S] D. Schultz, "Trager's algorithm for integration of algebraic functions
 *       revisited", unpublished manuscript, undated (PDF of 2016-12-07);
 *       notes in docs/notes/SCHULTZ_2015_NOTES.md.
 *   [C] T. Combot, "Elementary integration of superelliptic integrals",
 *       ISSAC '21, 99-106; notes in docs/notes/COMBOT_2021_NOTES.md.
 *
 * Only correctness is asserted, never the form of an answer: an elementary
 * verdict must come with an antiderivative whose derivative minus the
 * integrand is PossibleZeroQ, and a nonelementary one must leave Integrate
 * unevaluated with Trager`$LastOutcome["Class"] === "NonElementary".  Each
 * verdict is the paper's, checked against its own derivation:
 *   [S] Ex. 6.1   x^3 y + x + y^3 = 0: genus 3, invariants of the normal basis;
 *   [S] Ex. 6.2   Integrate[Sqrt[x (x+5)(x-4)(x-3)]] = algebraic + second
 *                 kind + 6 log(...) + 35 first kind: NOT elementary;
 *   [S] Ex. 6.3   (2x^2 - x)/Sqrt[x^6 + 6 (x-1)^3]: orders 24 mod 11, 39 mod 13;
 *   [S] p.2       the order-29 integral (Leprevost's curve): elementary;
 *   [S] (3.5)     residues +-2 Sqrt[2], +-Sqrt[2]: Q-relation, elementary;
 *   [S] p.7       (x + 1 + Sqrt[x^2+x])/(x^2+x) (printed without the 1/(x^2+x));
 *   [S] (7.2)     Integrate[y] on (y^2 - x)(y^3 - x) = 0: a function algebra,
 *                 which Mathilda declines (reducible curve) -- integrated per
 *                 component instead;
 *   [C] I1-I5     I1, I2 (cube roots), I4 not torsion; I3 torsion of order 15
 *                 but not elementary; I5 torsion of order 29, elementary.
 *
 * One group per process (the 120 s alarm of tests/test_utils.h).
 */
#include "trager_test_utils.h"

/* Elementary: Integrate[f, x, Method -> "Trager"] has no Integrate left and
 * PossibleZeroQ[D[F, x] - f] holds (the project's verifier, no numeric
 * fallback). */
static void s_elem(const char* f, const char* file, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "With[{sf = %s}, Module[{sF = Integrate[sf, x, Method -> \"Trager\"]},"
             " FreeQ[sF, Integrate] && TrueQ[PossibleZeroQ[D[sF, x] - sf]]]]",
             f);
    tr_eq(buf, "True", file, line);
}
#define S_ELEM(f) s_elem((f), __FILE__, __LINE__)

/* Nonelementary: a decision, not a decline. */
static void s_nonelem(const char* f, const char* file, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "MatchQ[Quiet[Integrate[%s, x, Method -> \"Trager\"]], _Integrate] &&"
             " Trager`$LastOutcome[\"Class\"] === \"NonElementary\"",
             f);
    tr_eq(buf, "True", file, line);
}
#define S_NONELEM(f) s_nonelem((f), __FILE__, __LINE__)

/* Evaluate a setup statement, discarding its value. */
static void s_run(const char* in) { free(tr_eval(in)); }

/* [S] Ex. 6.1: x^3 y + x + y^3 = 0, normal basis 1, y, y^2 with delta = (0, 2, 3)
 * at x = infinity, c = 1, genus 3 by (4.5).  Our record sits on the shifted
 * model (infinity moved to an ordinary fibre), where the invariants of (4.5)
 * are the same: #{delta_i = 0} = c = 1 and Sum delta_i = n + c (g - 1) = 5. */
static void test_ex61(void) {
    s_run("sF61 = x^3 y + x + y^3;"
            "sB61 = Trager`GeneralCurve[Trager`ShiftedCurve[sF61, y, x,"
            "  Trager`GeneralShiftPoint[sF61, y, x, 1], z], y, z]; True");
    TR_TRUE("sB61[\"m\"] === 3 && sB61[\"genus\"] === 3 && sB61[\"dimL1\"] === 1");
    TR_TRUE("Count[sB61[\"delta\"], 0] === 1 && Total[sB61[\"delta\"]] === 3 + 1 (3 - 1)");
    TR_TRUE("AlgebraicCurveGenus[sF61, {x, y}] === 3");
    /* the branch points: one r = 3 place over x = 0 and an r = 2 place over each
     * root of 4 x^7 + 27 (printed "4x^3 + 27" on p.22; its own D_1, D_2 matrices
     * carry x^7 + 27/4, and Riemann-Hurwitz needs seven: 2g - 2 = -6 + 2 + 7 + 1) */
    TR_TRUE("Discriminant[sF61, y] === Expand[-x^2 (4 x^7 + 27)]");
}

/* [S] Ex. 6.2.  The paper's decomposition, checked as identities:
 *   y = d((2x-1) y/6) - (49/6) (x^2-x) y/d + (18x+5) y/d,
 *   (18x+5) y/d = 6 dlog(x^3 + 2x^2 - 15x - 18 + (x+3) y) + 35 y/d,
 * with d = x(x+5)(x-4)(x-3), y/d dx the first-kind and (x^2-x) y/d dx the
 * second-kind basis differential.  Both remainders are nonzero, so neither
 * Integrate[y] nor Integrate[(18x+5) y/d] is elementary; removing the 35 y/d
 * leaves 6 log(...), which is. */
static void test_ex62(void) {
    s_run("sy = Sqrt[x (x + 5) (x - 4) (x - 3)]; sd = x (x + 5) (x - 4) (x - 3); True");
    TR_TRUE("PossibleZeroQ[sy - D[(2 x - 1) sy/6, x] + 49/6 (x^2 - x) sy/sd - (18 x + 5) sy/sd]");
    TR_TRUE("PossibleZeroQ[D[6 Log[x^3 + 2 x^2 - 15 x - 18 + (x + 3) sy], x] + 35 sy/sd - (18 x + 5) sy/sd]");
    S_NONELEM("Sqrt[x (x + 5) (x - 4) (x - 3)]");
    S_NONELEM("(18 x + 5) Sqrt[x (x + 5) (x - 4) (x - 3)]/(x (x + 5) (x - 4) (x - 3))");
    S_ELEM("(18 x - 30) Sqrt[x (x + 5) (x - 4) (x - 3)]/(x (x + 5) (x - 4) (x - 3))");
}

/* [S] Ex. 6.3: the class A/B has order 24 mod 11 and 39 mod 13, and
 * 24 * 11^a = 39 * 13^b has no solution. */
static void test_ex63(void) {
    S_NONELEM("(2 x^2 - x)/Sqrt[x^6 + 6 (x - 1)^3]");
}

/* [S] p.2/p.4: order 29 on y^2 = x^6 + 4x^5 + 6x^4 - 12x^3 + 33x^2 - 16x
 * (Leprevost).  Also the paper's logand, with its x^21 coefficient corrected
 * from the printed 4500490 to 45004902: p^2 - q^2 F = 2^54 (the Pell equation
 * behind the order-29 class). */
static void test_order29(void) {
    S_ELEM("(29 x^2 + 18 x - 3)/Sqrt[x^6 + 4 x^5 + 6 x^4 - 12 x^3 + 33 x^2 - 16 x]");
    s_run("sP29 = x^29 + 40x^28 + 776x^27 + 9648x^26 + 85820x^25 + 578480x^24 + 3058536x^23"
            " + 12979632x^22 + sc21 x^21 + 129708992x^20 + 317208072x^19 + 675607056x^18"
            " + 1288213884x^17 + 2238714832x^16 + 3548250712x^15 + 5097069328x^14"
            " + 6677210721x^13 + 8106250392x^12 + 9056612528x^11 + 8991685504x^10"
            " + 7944578304x^9 + 6614046720x^8 + 4834279424x^7 + 2374631424x^6"
            " + 916848640x^5 + 638582784x^4 - 279969792x^3 - 528482304x^2 + 150994944x - 134217728;"
            "sQ26 = x^26 + 38x^25 + 699x^24 + 8220x^23 + 68953x^22 + 436794x^21 + 2161755x^20"
            " + 8550024x^19 + 27506475x^18 + 73265978x^17 + 165196041x^16 + 324386076x^15"
            " + 570906027x^14 + 914354726x^13 + 1326830817x^12 + 1731692416x^11"
            " + 2055647184x^10 + 2257532160x^9 + 2246693120x^8 + 1939619840x^7"
            " + 1494073344x^6 + 1097859072x^5 + 640024576x^4 + 207618048x^3"
            " + 95420416x^2 + 50331648x - 50331648; True");
    TR_TRUE("Expand[(sP29^2 - sQ26^2 (x^6 + 4 x^5 + 6 x^4 - 12 x^3 + 33 x^2 - 16 x)) /. sc21 -> 45004902] === 2^54");
    TR_TRUE("Exponent[Expand[(sP29^2 - sQ26^2 (x^6 + 4 x^5 + 6 x^4 - 12 x^3 + 33 x^2 - 16 x)) /. sc21 -> 4500490], x] === 50");
}

/* [S] (3.5) on y^2 = x^3 + 1: neither A1/B1 nor A2/B2 is torsion, A1^2 A2/(B1^2 B2)
 * is.  The paper's answer verifies, and so does ours. */
static void test_eq35(void) {
    TR_TRUE("With[{sy = Sqrt[x^3 + 1]}, PossibleZeroQ["
            " D[Sqrt[2] Log[(Sqrt[2] (x - 2) - (2 x - 3) sy)/(Sqrt[2] (x - 2) + (2 x - 3) sy)], x]"
            " - 2 (3 x^3 - 10 x^2 + 4 x + 2)/((2 x - 1) (x^3 - 2 x^2 + 1) sy)]]");
    S_ELEM("2 (3 x^3 - 10 x^2 + 4 x + 2)/((2 x - 1) (x^3 - 2 x^2 + 1) Sqrt[x^3 + 1])");
}

/* [S] p.7: a residue at a branch place.  The printed integrand
 * (x + Sqrt[x^2 + x])/(x^2 + x) is not the derivative of 2 log(x + Sqrt[x^2 + x]);
 * (x + 1 + Sqrt[x^2 + x])/(x^2 + x) is. */
static void test_p7(void) {
    TR_TRUE("PossibleZeroQ[D[2 Log[x + Sqrt[x^2 + x]], x] - (x + 1 + Sqrt[x^2 + x])/(x^2 + x)]");
    TR_TRUE("!PossibleZeroQ[D[2 Log[x + Sqrt[x^2 + x]], x] - (x + Sqrt[x^2 + x])/(x^2 + x)]");
    S_ELEM("(x + 1 + Sqrt[x^2 + x])/(x^2 + x)");
}

/* [S] (7.1)-(7.2): Integrate[y] on the function algebra (y^2 - x)(y^3 - x) = 0.
 * Mathilda integrates on fields only: TragerIntegrateCurve declines a reducible
 * curve, naming the factors, and integrates on each component; the paper's
 * idempotent recombination (7.2) is an identity modulo the curve. */
static void test_eq72(void) {
    s_run("sF72 = (y^2 - x) (y^3 - x);"
            "sOnCurve[F_, G_, f_] := With[{d = Together[D[G, x] - D[G, y] D[F, x]/D[F, y] - f]},"
            "  PolynomialRemainder[Expand[Numerator[d]], F, y] === 0]; True");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[y, {sF72, y}, x], {\"failed\", s_String /; StringContainsQ[s, \"reducible\"]}]");
    TR_TRUE("With[{G = Trager`TragerIntegrateCurve[y, {y^2 - x, y}, x]}, !ListQ[G] && sOnCurve[y^2 - x, G, y]]");
    TR_TRUE("With[{G = Trager`TragerIntegrateCurve[y, {y^3 - x, y}, x]}, !ListQ[G] && sOnCurve[y^3 - x, G, y]]");
    TR_TRUE("sOnCurve[sF72, (9 x^2 y + x^2 - x y^3 - 8 x y - y^4)/(12 (x - 1)), y]");
}

/* [C] I1-I5.  I2 is the trace integral of I1 over K = Q(xi_3); its divisor has
 * orders 2 and 19 mod 13 and 19.  I3: D3 = P - (-P) with P of order 15 on
 * y^2 = x^3 + 5x^2 - 40x + 80 over Q(Sqrt[5]), a torsion integral whose
 * first-kind remainder is nonzero.  I4: D4 = (1, 3) - (1, -3) on y^2 = x^3 + 8,
 * not torsion.  I5: order 29 (primes 3, 5, checked with 11), elementary. */
static void test_combot(void) {
    S_NONELEM("535423/((x^4 - 8 x^3 + 236 x^2 - 880 x + 12964) (x - 15) (x^2 + 118)^(1/3))");
    S_NONELEM("(21823 x^4 + 87520 x^3 - 5730141 x^2 + 38373568 x - 1393249530)/"
              "(8 (x^4 - 8 x^3 + 236 x^2 - 880 x + 12964) (x - 15) (x^2 + 118)^(1/3))");
    S_NONELEM("8 (7 Sqrt[5] - 15)/((x - 20 + 8 Sqrt[5]) Sqrt[x^3 + 5 x^2 - 40 x + 80])");
    S_NONELEM("3/((x - 1) Sqrt[x^3 + 8])");
}

static void test_combot_i5(void) {
    S_ELEM("(5 x^3 + 267 x^2 + 2688 x - 10240)/(29 (x^2 + 40 x + 512)"
           " Sqrt[x^5 + 113 x^4 + 4864 x^3 + 102400 x^2 + 1048576 x + 4194304])");
}

#define S_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    S_GROUP("ex61", test_ex61);
    S_GROUP("ex62", test_ex62);
    S_GROUP("ex63", test_ex63);
    S_GROUP("order29", test_order29);
    S_GROUP("eq35", test_eq35);
    S_GROUP("p7", test_p7);
    S_GROUP("eq72", test_eq72);
    S_GROUP("combot", test_combot);
    S_GROUP("combot_i5", test_combot_i5);
    printf("trager_schultz2015 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
