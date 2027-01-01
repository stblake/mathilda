/* Mathilda -- the Anger function J_nu(z) and the Weber function E_nu(z), and
 * their associated functions J_nu^mu(z), E_nu^mu(z).
 *
 *   AngerJ[nu, z]      J_nu(z) = (1/Pi) Int_0^Pi Cos[nu t - z Sin[t]] dt
 *   WeberE[nu, z]      E_nu(z) = (1/Pi) Int_0^Pi Sin[nu t - z Sin[t]] dt
 *   AngerJ[nu, mu, z]  (2^mu/Pi) Int_0^Pi Sin[t]^mu Cos[nu t - z Sin[t]] dt
 *   WeberE[nu, mu, z]  (2^mu/Pi) Int_0^Pi Sin[t]^mu Sin[nu t - z Sin[t]] dt
 * (Re mu > -1; elsewhere the continuation in mu by the power series, singular
 * at the negative integers mu). Checked numerically against the integrals
 * (mpmath quad, 30 digits): AngerJ[0.3, 0.4, 2.] = 0.4817819382489887,
 * WeberE[0.3, 0.4, 2.] = -0.7449879315909063, AngerJ[0.3, 0.4, 2.+1.I],
 * AngerJ[0.3, 0.4, -2.] and (by continuation) AngerJ[0.3, -1.4, 2.].
 *
 * Exact reductions (each checked against the integral definition at 30 digits
 * in tests/test_struvel_anger_kelvin.c):
 *   AngerJ[n, z]   = BesselJ[n, z]                       integer n
 *   AngerJ[nu, 0]  = Sinc[nu Pi]
 *   WeberE[n, z]   = (1/Pi) Sum_{k=0}^{Floor[(n-1)/2]} Gamma[k+1/2] (z/2)^(n-2k-1)
 *                    / Gamma[n+1/2-k] - StruveH[n, z]      n >= 0 (DLMF 11.10.15)
 *   WeberE[-n, z]  = (-1)^n WeberE[n, z]                   (t -> Pi - t in the integral)
 *   WeberE[nu, 0]  = nu Pi Sinc[nu Pi/2]^2 / 2              (= (1 - Cos[nu Pi])/(nu Pi))
 *
 *   AngerJ[nu, 0, z] = AngerJ[nu, z]
 *   AngerJ[nu, mu, 0] = Cos[nu Pi/2] Gamma[1+mu] / (Gamma[1+(mu-nu)/2] Gamma[1+(mu+nu)/2])
 *   WeberE[nu, mu, 0] = Sin[nu Pi/2] Gamma[1+mu] / (Gamma[1+(mu-nu)/2] Gamma[1+(mu+nu)/2])
 *
 * Numerics: machine arguments through sf_machine_anger_weber (real z: the
 * series for small |z|, J_nu / -Y_nu plus a Gauss-Legendre Laplace integral
 * beyond) and sf_machine_anger_weber_c (complex z: the series, then the
 * Laplace form with a turning phase); the associated functions through
 * sf_machine_anger_weber3(_c) (the series; |z| <= 40). Arbitrary precision,
 * and whatever a machine kernel declines, through arb: two regularized 1F2's
 * (2F3's for the associated functions), or the Hankel-type expansion for a
 * large real z (flint_num_anger_weber, flint_num_anger_weber3). The machine
 * helpers are shared bit for bit with the NDArray / packed kernels and
 * Compile[].
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "angerweber.h"
#include "sym_names.h"

#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "common.h"
#include "numeric.h"             /* expr_is_numeric_quantity */
#include "flint_num_bridge.h"
#include "sf_machine.h"
#include "sf_dispatch2.h"
#include "sf_machine_angerkelvin.h"
#include "arithmetic.h"           /* is_complex, make_complex */

#include <gmp.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }
static Expr* mk_fn2(const char* name, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(name), (Expr*[]){ a, b }, 2);
}
static Expr* aw_eval(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

static Expr* aw_arb(const Expr* nu, const Expr* z, int which) {
    return flint_num_anger_weber(nu, z, which);
}

/* E_n(z), n >= 0, as the DLMF 11.10.15 polynomial minus StruveH[n, z]. The
 * coefficient of z^(n-2k-1)/Pi is Gamma(k+1/2)/(Gamma(n-k+1/2) 2^(n-2k-1))
 * = 2 / Prod_{j=k}^{n-k-1} (2j+1), built from the top k down so each product
 * extends the previous by (2k+1)(2n-2k-1). */
/* Largest integer order expanded to the polynomial form: the expansion has
 * n/2 terms with coefficients of O(n log n) bits, so WeberE[10^12, x] ran the
 * product loop until killed.  Past the cap the call stays symbolic, as
 * LegendreP does past LEG_POLY_CAP (same value). */
#define WEBER_POLY_CAP 2000

static Expr* weber_integer(const mpz_t n_mpz, const Expr* z) {
    if (mpz_cmp_ui(n_mpz, WEBER_POLY_CAP) > 0) return NULL;
    long n = mpz_get_si(n_mpz);
    Expr* struve = mk_fn2("StruveH", expr_bigint_normalize(expr_new_bigint_from_mpz(n_mpz)), expr_copy((Expr*)z));
    if (n == 0) return aw_eval(mk_fn2("Times", mk_int(-1), struve));
    long kmax = (n - 1) / 2;
    Expr** t = malloc(sizeof(Expr*) * (size_t)(kmax + 2));
    if (!t) { expr_free(struve); return NULL; }
    mpz_t P;
    mpz_init_set_ui(P, 1);
    for (long j = kmax; j <= n - kmax - 1; j++) mpz_mul_ui(P, P, (unsigned long)(2 * j + 1));
    for (long k = kmax; k >= 0; k--) {
        if (k < kmax) {
            mpz_mul_ui(P, P, (unsigned long)(2 * k + 1));
            mpz_mul_ui(P, P, (unsigned long)(2 * n - 2 * k - 1));
        }
        t[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
            mk_int(2),
            mk_fn2("Power", expr_bigint_normalize(expr_new_bigint_from_mpz(P)), mk_int(-1)),
            mk_fn2("Power", expr_new_symbol(SYM_Pi), mk_int(-1)),
            /* the constant term (n odd, k = (n-1)/2) is 1, never z^0: at an
             * exact z = 0 that would be 0^0 (audit WeberE#1) */
            n - 2 * k - 1 == 0 ? mk_int(1)
                : mk_fn2("Power", expr_copy((Expr*)z), mk_int(n - 2 * k - 1)) }, 4);
    }
    mpz_clear(P);
    t[kmax + 1] = mk_fn2("Times", mk_int(-1), struve);
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), t, (size_t)(kmax + 2));
    free(t);
    return aw_eval(sum);
}

/* A machine number's (re, im) parts: a machine/exact real or a Complex of
 * them. */
static bool aw_parts(const Expr* e, double* re, double* im) {
    if (common_machine_real_value(e, re)) { *im = 0.0; return true; }
    Expr *r, *i;
    if (is_complex((Expr*)e, &r, &i) && common_machine_real_value(r, re)
            && common_machine_real_value(i, im)) return true;
    return false;
}

/* True when the arguments ask for a machine answer: some inexact leaf, and
 * the least precise one is a machine number (53 bits). */
static bool aw_machine(const Expr* const* a, int n) {
    long outb = 0;
    for (int i = 0; i < n; i++) {
        long b = numeric_min_inexact_bits(a[i]);
        if (b > 0 && (outb == 0 || b < outb)) outb = b;
    }
    return outb > 0 && outb <= 53;
}

static Expr* aw_cplx_result(double rr, double ri) {
    return make_complex(expr_new_real(rr), expr_new_real(ri));
}

/* AngerJ[nu, mu, z] / WeberE[nu, mu, z]. */
static Expr* anger_weber3(Expr* res, int which) {
    Expr* nu = res->data.function.args[0];
    Expr* mu = res->data.function.args[1];
    Expr* z  = res->data.function.args[2];
    const Expr* a3[3] = { nu, mu, z };
    bool inexact = false, numeric = true;
    for (int i = 0; i < 3; i++) {
        if (numeric_min_inexact_bits(a3[i]) > 0) inexact = true;
        if (!expr_is_numeric_quantity(a3[i])) numeric = false;
    }
    if (inexact && numeric) {
        if (aw_machine(a3, 3)) {
            double nr, ni, mr, mi, zr, zi, rr, ri;
            if (aw_parts(nu, &nr, &ni) && aw_parts(mu, &mr, &mi) && aw_parts(z, &zr, &zi)) {
                double tmp;
                bool real = common_machine_real_value(nu, &tmp) && common_machine_real_value(mu, &tmp)
                         && common_machine_real_value(z, &tmp);
                if (real) {
                    if (sf_machine_anger_weber3(which, nr, mr, zr, &rr)) return expr_new_real(rr);
                } else if (sf_machine_anger_weber3_c(which, nr, ni, mr, mi, zr, zi, &rr, &ri)) {
                    return aw_cplx_result(rr, ri);
                }
            }
            Expr* v = flint_num_anger_weber3(nu, mu, z, which);
            return v ? numeric_lower_mpfr_to_machine(v) : NULL;
        }
        return flint_num_anger_weber3(nu, mu, z, which);
    }
    if (sf2_exact_zero(mu))                   /* AngerJ[nu, 0, z] = AngerJ[nu, z] */
        return aw_eval(mk_fn2(which ? "WeberE" : "AngerJ", expr_copy(nu), expr_copy(z)));
    if (sf2_exact_zero(z)) {
        /* the m = 0 term: {Cos, Sin}[nu Pi/2] Gamma[1+mu] / (Gamma[1+(mu-nu)/2] Gamma[1+(mu+nu)/2]) */
        Expr* half = expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){ mk_int(1), mk_int(2) }, 2);
        Expr* ph = mk_fn2("Times", expr_copy(half),
                          mk_fn2("Times", expr_copy(nu), expr_new_symbol(SYM_Pi)));
        Expr* tr = expr_new_function(expr_new_symbol(which ? SYM_Sin : SYM_Cos), (Expr*[]){ ph }, 1);
        Expr* g1 = expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){
            mk_fn2("Plus", mk_int(1), expr_copy(mu)) }, 1);
        Expr* gd1 = expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){
            mk_fn2("Plus", mk_int(1), mk_fn2("Times", expr_copy(half),
                mk_fn2("Plus", expr_copy(mu), mk_fn2("Times", mk_int(-1), expr_copy(nu))))) }, 1);
        Expr* gd2 = expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){
            mk_fn2("Plus", mk_int(1), mk_fn2("Times", half,
                mk_fn2("Plus", expr_copy(mu), expr_copy(nu)))) }, 1);
        return aw_eval(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
            tr, g1, mk_fn2("Power", gd1, mk_int(-1)), mk_fn2("Power", gd2, mk_int(-1)) }, 4));
    }
    return NULL;
}

static Expr* anger_weber(Expr* res, int which) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count == 3) return anger_weber3(res, which);
    if (res->data.function.arg_count != 2) return NULL;
    Expr* nu = res->data.function.args[0];
    Expr* z  = res->data.function.args[1];


    /* A machine complex argument: the double re/im kernel, the one the
     * complex NDArray / packed buffers and Compile[] call (sf2_numeric knows
     * only the real kernel and would go to arb). */
    const Expr* a2[2] = { nu, z };
    double nr, ni, zr, zi;
    double tmp;
    if (aw_machine(a2, 2) && aw_parts(nu, &nr, &ni) && aw_parts(z, &zr, &zi)
            && (!common_machine_real_value(z, &tmp) || !common_machine_real_value(nu, &tmp))) {
        double rr, ri;
        if (sf_machine_anger_weber_c(which, nr, ni, zr, zi, &rr, &ri)) return aw_cplx_result(rr, ri);
    }

    bool handled;
    Expr* v = sf2_numeric(nu, z, which, sf_machine_anger_weber, aw_arb, &handled);
    if (handled) return v;

    if (sf2_exact_integer(nu)) {
        if (which == 0)                       /* AngerJ[n, z] = BesselJ[n, z] */
            return aw_eval(mk_fn2("BesselJ", expr_copy(nu), expr_copy(z)));
        mpz_t n;
        mpz_init(n);
        expr_to_mpz(nu, n);
        bool neg = mpz_sgn(n) < 0, odd = mpz_odd_p(n);
        mpz_abs(n, n);
        Expr* e = weber_integer(n, z);
        mpz_clear(n);
        if (e && neg && odd) e = aw_eval(mk_fn2("Times", mk_int(-1), e));
        return e;
    }
    if (sf2_exact_zero(z)) {
        /* An exact numeric order (nonzero; 0 is an integer, handled above):
         * the elementary values Sin[nu Pi]/(nu Pi) and (1 - Cos[nu Pi])/(nu Pi),
         * which evaluate (AngerJ[1/2, 0] = 2/Pi); Sinc stays for a symbolic nu. */
        if (expr_is_numeric_quantity(nu)) {
            Expr* inv = mk_fn2("Power", mk_fn2("Times", expr_copy(nu), expr_new_symbol(SYM_Pi)),
                               mk_int(-1));
            Expr* npi = mk_fn2("Times", expr_copy(nu), expr_new_symbol(SYM_Pi));
            Expr* top = which == 0
                ? expr_new_function(expr_new_symbol(SYM_Sin), (Expr*[]){ npi }, 1)
                : mk_fn2("Plus", mk_int(1), mk_fn2("Times", mk_int(-1),
                      expr_new_function(expr_new_symbol(SYM_Cos), (Expr*[]){ npi }, 1)));
            return aw_eval(mk_fn2("Times", top, inv));
        }
        Expr* npi = mk_fn2("Times", expr_copy(nu), expr_new_symbol(SYM_Pi));
        if (which == 0)                       /* AngerJ[nu, 0] = Sinc[nu Pi] */
            return aw_eval(expr_new_function(expr_new_symbol(SYM_Sinc), (Expr*[]){ npi }, 1));
        /* WeberE[nu, 0] = nu Pi Sinc[nu Pi/2]^2 / 2 */
        Expr* half = mk_fn2("Times", mk_fn2("Rational", mk_int(1), mk_int(2)), expr_copy(npi));
        Expr* sinc = expr_new_function(expr_new_symbol(SYM_Sinc), (Expr*[]){ half }, 1);
        return aw_eval(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
            mk_fn2("Rational", mk_int(1), mk_int(2)), npi,
            mk_fn2("Power", sinc, mk_int(2)) }, 3));
    }
    return NULL;
}

Expr* builtin_angerj(Expr* res) { return anger_weber(res, 0); }
Expr* builtin_webere(Expr* res) { return anger_weber(res, 1); }

void angerweber_init(void) {
    symtab_add_builtin("AngerJ", builtin_angerj);
    symtab_get_def("AngerJ")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_docstring("AngerJ",
        "AngerJ[nu, z] or AngerJ[nu, mu, z]\n"
        "The Anger function J_nu(z) = (1/Pi) Integrate[Cos[nu t - z Sin[t]], {t, 0, Pi}],\n"
        "and the associated Anger function (2^mu/Pi) Integrate[Sin[t]^mu Cos[nu t - z Sin[t]],\n"
        "{t, 0, Pi}] (continued in mu; singular at negative integer mu).\n"
        "An integer order gives BesselJ[n, z]; AngerJ[nu, 0] = Sinc[nu Pi]; AngerJ[nu, 0, z] = AngerJ[nu, z].\n"
        "Machine, arbitrary-precision and complex arguments; fast paths over packed\n"
        "arrays and in Compile[]. D[AngerJ[nu, z], z] = (AngerJ[nu-1, z] - AngerJ[nu+1, z])/2.");
    symtab_add_builtin("WeberE", builtin_webere);
    symtab_get_def("WeberE")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_docstring("WeberE",
        "WeberE[nu, z] or WeberE[nu, mu, z]\n"
        "The Weber function E_nu(z) = (1/Pi) Integrate[Sin[nu t - z Sin[t]], {t, 0, Pi}],\n"
        "and the associated Weber function (2^mu/Pi) Integrate[Sin[t]^mu Sin[nu t - z Sin[t]],\n"
        "{t, 0, Pi}] (continued in mu; singular at negative integer mu).\n"
        "An integer order reduces to a polynomial minus StruveH[n, z] (WeberE[0, z] =\n"
        "-StruveH[0, z], WeberE[-n, z] = (-1)^n WeberE[n, z]); WeberE[nu, 0] =\n"
        "nu Pi Sinc[nu Pi/2]^2/2. Machine, arbitrary-precision and complex arguments;\n"
        "fast paths over packed arrays and in Compile[].\n"
        "D[WeberE[nu, z], z] = (WeberE[nu-1, z] - WeberE[nu+1, z])/2.");
}
