/* Mathilda -- JacobiZeta[phi, m], Jacobi's zeta function
 *
 *     Z(phi | m) = E(phi | m) - E(m) F(phi | m) / K(m),
 *
 * in the PARAMETER convention m = k^2 of the Legendre forms (elliptic.h).  Z is
 * odd and pi-periodic in phi, and vanishes at phi = 0, at m = 0, and at
 * phi = Pi/2 for m < 1.
 *
 * Exact values: JacobiZeta[0, m] = JacobiZeta[phi, 0] = 0.  Everything else
 * exact stays symbolic.
 *
 * Numerics.  One machine helper, sf_machine_jacobi_zeta, serves the scalar
 * builtin, the packed / NDArray binary kernel and Compile[] (src/ndkernels.c),
 * so the surfaces agree bit for bit.  The defining difference cancels: near
 * phi = 0 both terms are ~phi and Z ~ phi (1 - E/K) ~ phi m / 2, so for a
 * small m the difference keeps log2(2/m) bits fewer.  For 0 < m <= 1/2 the
 * helper therefore sums Jacobi's nome series (DLMF 22.16.32 with 22.2.2),
 *     Z = (2 Pi / K) Sum_{n>=1} q^n / (1 - q^(2n)) Sin(2 n v),
 *     q = exp(-Pi K(1 - m) / K(m)) <= e^-Pi,   v = Pi F(phi | m) / (2 K(m)),
 * which has no cancellation (q from its series in lambda, below); for
 * 1/2 < m < 1 (E/K < 0.73: at most a factor 3.7) and m < 0 the difference
 * itself, declining when its two terms cancel by more than 4x; m = 1 is
 * Sin(phi) for |phi| <= Pi/2.  The elliptic pieces
 * are the machine Carlson kernels the Legendre forms use.  A decline, a
 * complex argument or m > 1 takes arb on the precision ladder (E, K, F and
 * E(phi|m) in ball arithmetic, which absorbs the cancellation).
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "jacobizeta.h"

#include <math.h>
#include <stdbool.h>

#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "numeric.h"
#include "symtab.h"
#include "flint_num_bridge.h"
#include "sf_scalar.h"
#include "elliptic.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

bool sf_machine_jacobi_zeta(double phi, double m, double* out) {
    if (!isfinite(phi) || !isfinite(m)) return false;
    if (phi == 0.0 || m == 0.0) { *out = 0.0; return true; }
    if (m > 1.0) return false;
    if (m == 1.0) {
        if (!(fabs(phi) <= 0.5 * M_PI)) return false;
        *out = sin(phi);
        return true;
    }
    double K, F;
    if (!elliptic_machine_k(m, &K) || !elliptic_machine_f(phi, m, &F)) return false;
    double v;
    if (m > 0.0 && m <= 0.5) {
        /* The nome from lambda = (1 - sqrt k')/(2 (1 + sqrt k')), k' = sqrt(1-m),
         * formed without cancellation as m / (2 (1 + k') (1 + sqrt k')^2), and
         * q = lambda + 2 lambda^5 + 15 lambda^9 + 150 lambda^13 + 1707 lambda^17
         * + 20910 lambda^21 (DLMF 19.5.5's series; lambda <= 0.0433 here, so
         * the next term is below 2^-90).  exp(-Pi K(1-m)/K(m)) instead would
         * inherit the rounding of 1 - m through K's logarithmic singularity:
         * 10^8 ulp at m = 10^-8. */
        double kp = sqrt(1.0 - m), skp = sqrt(kp);
        double lam = m / (2.0 * (1.0 + kp) * (1.0 + skp) * (1.0 + skp));
        double l4 = lam * lam * lam * lam;
        double q = lam * (1.0 + l4 * (2.0 + l4 * (15.0 + l4 * (150.0 + l4 * (1707.0 + l4 * 20910.0)))));
        double w = M_PI * F / (2.0 * K);
        double s = 0.0, qn = 1.0;
        for (int n = 1; n <= 60; n++) {
            qn *= q;
            double q2n = qn * qn;
            double t = qn / (1.0 - q2n) * sin(2.0 * n * w);
            s += t;
            if (qn < 1e-18) break;
        }
        v = 2.0 * M_PI / K * s;
    } else {
        double E, Ei;
        if (!elliptic_machine_e_complete(m, &E) || !elliptic_machine_e_inc(phi, m, &Ei))
            return false;
        double t = E * F / K;
        v = Ei - t;
        if (fabs(Ei) + fabs(t) > 4.0 * fabs(v)) return false;   /* cancelled */
    }
    if (!isfinite(v)) return false;
    *out = v;
    return true;
}

static bool jz_is_zero(const Expr* e) {
    return (e->type == EXPR_INTEGER && e->data.integer == 0);
}

Expr* builtin_jacobizeta(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr** a = res->data.function.args;
    SFMachineArgs ma;
    if (sf_machine_scalar_args(res, &ma) && !ma.any_complex) {
        double v;
        if (sf_machine_jacobi_zeta(ma.re[0], ma.re[1], &v)) return expr_new_real(v);
    }
    if (jz_is_zero(a[0]) || jz_is_zero(a[1])) return expr_new_integer(0);
    if (flint_num_call_inexact(res))
        return flint_num_for_call(flint_num_jacobi_zeta(a[0], a[1]), res);
    return NULL;
}

void jacobizeta_init(void) {
    symtab_add_builtin("JacobiZeta", builtin_jacobizeta);
    symtab_get_def("JacobiZeta")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_docstring("JacobiZeta",
        "JacobiZeta[phi, m]\n\tJacobi's zeta function Z(phi | m) = EllipticE[phi, m] -\n"
        "\tEllipticE[m] EllipticF[phi, m] / EllipticK[m], parameter m = k^2.");
}
