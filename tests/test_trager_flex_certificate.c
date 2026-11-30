/* test_trager_flex_certificate.c -- Trager's "nonzero holomorphic
 * differential" certificate on an elliptic curve whose residue divisors are
 * 3-torsion (flex points), over Q and over the constant field Q(Sqrt[6]).
 *
 * On y^2 = R = x^3 - 30 x - 56 the 3-division polynomial is
 *     3 (x^2 - 4 x - 50) (x^2 + 4 x + 6),
 * so every point over a root of D = x^2 - 4 x - 50 (x = 2 +- 3 Sqrt[6]) or of
 * x^2 + 4 x + 6 is a flex.  At a flex P = (a, y(a)) the tangent L meets the
 * curve three times, u = (y - L)/(y + L) has div(u) = 3 P+ - 3 P-, and
 *     du/u = 3 y(a) dx/((x - a) y) + lambda dx/y,  lambda = R'(a)/(2 y(a)).
 * Hence for a numerator n(x) with residues A_r = n(r)/D'(r) of n/D,
 *     n dx/(D y) = Sum_r A_r/(3 y(r)) du_r/u_r + c dx/y,
 *     c = -(1/6) Sum_r A_r R'(r)/R(r),
 * and the integral is elementary iff c = 0 (a nonzero first-kind differential
 * has no elementary integral).  c is linear in n; over D = x^2 - 4 x - 50 its
 * kernel is K (x + 1).
 *
 * The reported integrand (10 + 3 Sqrt[6] - x)/(D y) has
 * c = -(33 + 9 Sqrt[6])/162 != 0: it is NOT elementary, and Trager's
 * certificate is correct.  test_flex_proof checks that decomposition exactly
 * (PossibleZeroQ), independently of the package, so the certificate is pinned
 * by a proof and not merely by the package's own verdict; the elementary
 * companions (c = 0, with constants in Q and Q(Sqrt[6])) must come back as
 * verified antiderivatives.
 */

#include "trager_test_utils.h"

/* Integrate[f, x, Method -> "Trager"] is an antiderivative verified by
 * PossibleZeroQ alone. */
static void tf_antideriv(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{tfF = Integrate[%s, x, Method -> \"Trager\"]},"
             " FreeQ[tfF, Integrate] && TrueQ[PossibleZeroQ[D[tfF, x] - (%s)]]]",
             f, f);
    tr_eq(buf, "True", file, line);
}
#define TF_ANTIDERIV(f) tf_antideriv((f), __FILE__, __LINE__)

/* TragerIntegrate[f, x] is a "not elementary" certificate. */
static void tf_nonelem(const char* f, const char* file, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf, "First[TragerIntegrate[%s, x]] === \"not elementary\"", f);
    tr_eq(buf, "True", file, line);
}
#define TF_NONELEM(f) tf_nonelem((f), __FILE__, __LINE__)

#define TF_F0 "(10 + 3 Sqrt[6] - x)/((-50 - 4 x + x^2) Sqrt[-56 - 30 x + x^3])"

/* The decomposition f0 = d(log part) + c dx/y with c != 0, exactly. */
static void test_flex_proof(void) {
    /* the denominator's roots are 3-torsion x-coordinates */
    TR_TRUE("PolynomialRemainder[3 x^4 - 180 x^2 - 672 x - 900, x^2 - 4 x - 50, x] === 0");
    TR_TRUE("Module[{R = x^3 - 30 x - 56, y, a = 2 + 3 Sqrt[6], b = 2 - 3 Sqrt[6], ya, yb, la, lb,"
            " La, Lb, A = 4/(3 Sqrt[6]), B, logp, c},"
            " y = Sqrt[R]; B = -1 - A;"
            " ya = Sqrt[R /. x -> a]; yb = Sqrt[R /. x -> b];"
            " la = (D[R, x] /. x -> a)/(2 ya); lb = (D[R, x] /. x -> b)/(2 yb);"
            " La = ya + la (x - a); Lb = yb + lb (x - b);"
            " logp = A/(3 ya) Log[(y - La)/(y + La)] + B/(3 yb) Log[(y - Lb)/(y + Lb)];"
            " c = -(33 + 9 Sqrt[6])/162;"
            " TrueQ[PossibleZeroQ[" TF_F0 " - D[logp, x] - c/y]] &&"
            " RootReduce[c + (A la/ya + B lb/yb)/3] === 0]");
}

static void test_certificates(void) {
    /* the reported integrand: correctly certified (c = -(33 + 9 Sqrt[6])/162) */
    TF_NONELEM(TF_F0);
    /* c != 0 over Q */
    TF_NONELEM("1/((-50 - 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    TF_NONELEM("(1 + x)/((6 + 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    TF_NONELEM("(1 + x)/((4 + 2 x + x^2) Sqrt[-2 + x^3])");
}

static void test_elementary(void) {
    /* c = 0: the kernel of c over each 3-torsion quadratic */
    TF_ANTIDERIV("(1 + x)/((-50 - 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    TF_ANTIDERIV("(5/2 + x)/((6 + 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    TF_ANTIDERIV("x/((4 + 2 x + x^2) Sqrt[-2 + x^3])");
    /* constants in Q(Sqrt[6]) */
    TF_ANTIDERIV("(3 + Sqrt[6]) (1 + x)/((-50 - 4 x + x^2) Sqrt[-56 - 30 x + x^3])");
    /* the reported integrand less its first-kind part: elementary */
    TF_ANTIDERIV(TF_F0 " + (33 + 9 Sqrt[6])/(162 Sqrt[-56 - 30 x + x^3])");
}

int main(void) {
    tr_init();
    test_flex_proof();
    test_certificates();
    test_elementary();
    printf("trager_flex_certificate_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
