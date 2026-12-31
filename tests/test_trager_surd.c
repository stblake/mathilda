/* test_trager_surd.c -- the real root Surd[u, n] under Method -> "Trager"
 * (fix C12).
 *
 * Surd[u, n] is algebraic (y^n = u) but it is the real root, not the principal
 * one: for odd n and u < 0 it is -(-u)^(1/n).  Trager's pipeline writes it as
 * the principal radical u^(1/n) -- the same element of the function field --
 * integrates, and maps the answer back to Surd (surdIntegrate, Validate.m).
 * Every answer here is checked three ways:
 *   - Surd survives in the answer (it was mapped back, not left principal);
 *   - PossibleZeroQ[D[F, x] - f] with Surd read as the principal radical (the
 *     identity in the function field);
 *   - numerically on the real line with Surd's own values, at points where the
 *     radicand is negative as well as positive (the branch the user asked for).
 * A certificate of non-elementarity holds for the same function field, so it
 * is kept as it is.  The other methods the Automatic cascade reaches decline
 * Surd (never a wrong answer).
 */
#include "trager_test_utils.h"

/* The real-line check: D[F, x] - f at rational points, both signs of the
 * radicand, 30 digits. */
static void surd_ok(const char* f, const char* method, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{F = Integrate[%s, x, Method -> \"%s\"], d, pts, v},"
             " d = D[F, x] - (%s);"
             " pts = {-37/10, -17/10, -3/7, -1/5, 1/5, 4/7, 13/10, 41/10};"
             " v = Quiet[Table[N[d /. x -> t, 30], {t, pts}]];"
             " FreeQ[F, Integrate] && !FreeQ[F, Surd] &&"
             " TrueQ[PossibleZeroQ[d /. Surd[u_, n_Integer] :> u^(1/n)]] &&"
             " Count[v, _?NumberQ] >= 4 &&"
             " AllTrue[Select[v, NumberQ], Abs[#] < 10^-20 &]]",
             f, method, f);
    tr_eq(buf, "True", file, line);
}
#define SURD_OK(f, m) surd_ok((f), (m), __FILE__, __LINE__)

int main(void) {
    tr_init();

    /* The two inputs of the review: both were Integrate::tragerclass ("not an
     * algebraic function"). */
    SURD_OK("1/(x Surd[x^3 + 1, 3])", "Trager");
    SURD_OK("D[Log[x + Surd[x^3 + 2, 3]], x]", "Trager");
    /* one logarithm in the Surd (its spelling is the presentation pass's:
     * 1/3 Log[-2 - 2 x^3 - 3 x^2 S - 3 x S^2] at v0.7090, Log[x + S] since) */
    TR_TRUE("MatchQ[Integrate[D[Log[x + Surd[x^3 + 2, 3]], x], x, Method -> \"Trager\"],"
            " c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, Surd]]");

    /* The radicand changes sign on the real line (x, x^3 - 1, x^3 + 1). */
    SURD_OK("Surd[x, 3]/(1 + x^2)", "Trager");
    SURD_OK("1/Surd[x^3 - 1, 3]", "Trager");
    SURD_OK("1/(1 + Surd[x, 3])", "Trager");
    SURD_OK("x^2 Surd[x^3 + 1, 3]", "Trager");
    /* a positive rational content: Surd[2 x, 3] = 2^(1/3) Surd[x, 3] */
    SURD_OK("Surd[2 x, 3]/(1 + x)", "Trager");
    /* beside a principal radical, which stays principal */
    SURD_OK("Surd[x, 3] + Sqrt[x]", "Trager");
    TR_EQ("Integrate[Surd[x, 3] + Sqrt[x], x, Method -> \"Trager\"]",
          "2/3 x^(3/2) + 3/4 Surd[x, 3]^4");
    /* Kauers' log part as well */
    SURD_OK("1/(x Surd[x^3 + 1, 3])", "TragerKauers");

    /* Certificates: the same function field as the principal radical. */
    TR_TRUE("MatchQ[Trager`TragerIntegrate[1/((x - 2) Surd[x^3 + 1, 3]), x, \"Trager\"], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[Trager`TragerIntegrate[x/Surd[x^4 + 1, 4], x, \"Trager\"], {\"not elementary\", _}]");

    /* The mapping back is complete or the route declines: an answer still
     * holding a power of the radicand that is not a power of the Surd is
     * refused (surdMapBack). */
    TR_EQ("surdMapBack[(-1 - x^3)^(1/3), {Surd[1 + x^3, 3]}, {}, x]", "None");
    TR_EQ("surdMapBack[(8 + 8 x^3)^(2/3), {Surd[1 + x^3, 3]}, {}, x]", "4 Surd[1 + x^3, 3]^2");
    TR_EQ("surdMapBack[(1 + x^3)^(-1/3) + Sqrt[x], {Surd[1 + x^3, 3]}, {x}, x]",
          "Sqrt[x] + 1/Surd[1 + x^3, 3]");

    /* The other integrators the Automatic cascade reaches decline Surd: no
     * wrong answer. */
    /* (Bronstein hands an algebraic integrand to Trager: right on both sides of x = -1) */
    TR_TRUE("Module[{f = 1/(x Surd[x^3 + 1, 3]), F}, F = Integrate[f, x, Method -> \"Bronstein\"]; FreeQ[F, Integrate] &&"
            " AllTrue[{2, -3, -1/2, 1/3}, Function[p, Abs[N[(D[F, x] - f) /. x -> p, 30]] < 10^-20]]]");
    TR_TRUE("!FreeQ[Integrate[1/(x Surd[x^3 + 1, 3]), x, Method -> \"Bertrand\"], Integrate]");
    TR_TRUE("!FreeQ[Integrate[1/(x Surd[x^3 + 1, 3]), x, Method -> \"GeneralisedGunther\"], Integrate]");
    TR_TRUE("!FreeQ[Integrate[1/(x Surd[x^3 + 1, 3]), x, Method -> \"GeneralisedGoursat\"], Integrate]");

    printf("trager_surd_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
