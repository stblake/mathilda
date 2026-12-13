/* test_trager_high_index_stress.c
 *
 * The full sweep behind test_trager_high_index (adversarial finding C03):
 * (x + 1)^(1/n)/x for every n = 2 .. 30, and ((x + 1)^2 + 1)^(1/k)/(x + 1)
 * for k = 2 .. 20, with (x^2 + 1)^(1/50)/x and 1/(x (x^24 + 1)^(1/24)).  At
 * v0.7090 the first family timed out (60 s) for
 * n = 10, 12, 14, 16 .. 24, 26, 28 .. 30 -- the cliff followed the divisors of
 * n (cyclotomic factors pairing up as q(Z), q(-Z)), not n -- and the second for
 * every k tried.  Each answer must arrive within 30 s of CPU time and verify
 * exactly (PossibleZeroQ) and numerically to 25 digits at three complex
 * points.  Nightly by its name (about 3 minutes of CPU).
 */
#include "trager_test_utils.h"

int main(void) {
    alarm(0);                              /* nightly: no 120 s unit watchdog */
    tr_init();
    char* r = tr_eval(
        "c03Check[f_] := Module[{F = Internal`CPUTimeConstrained[Integrate[f, x, Method -> \"Trager\"], 30, $Failed], d},"
        "  If[F === $Failed || !FreeQ[F, Integrate], Return[False, Module]];"
        "  d = D[F, x] - f;"
        "  TrueQ[PossibleZeroQ[d]] &&"
        "  AllTrue[{37/100 + 71/100 I, -13/10 + 4/10 I, 21/10 - 9/10 I},"
        "    TrueQ[Quiet[Abs[N[d /. x -> #, 40]]] < 10^-25] &]]; True");
    free(r);
    /* one assertion per case, so a failure names it */
    char buf[256];
    for (int n = 2; n <= 30; n++) {
        snprintf(buf, sizeof buf, "c03Check[(x + 1)^(1/%d)/x]", n);
        TR_TRUE(buf);
    }
    for (int k = 2; k <= 20; k++) {
        snprintf(buf, sizeof buf, "c03Check[((x + 1)^2 + 1)^(1/%d)/(x + 1)]", k);
        TR_TRUE(buf);
    }
    /* the review's other reduced cases (u = x^k first) */
    TR_TRUE("c03Check[(x^2 + 1)^(1/50)/x]");
    TR_TRUE("c03Check[1/(x (x^24 + 1)^(1/24))]");
    printf("trager_high_index_stress: %d assertions passed\n", tr_assertions);
    return 0;
}
