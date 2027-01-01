/* Mathilda -- the Kelvin functions ber, bei, ker, kei.
 *
 *   KelvinBer[nu, z] + I KelvinBei[nu, z] = BesselJ[nu, z Exp[3 Pi I/4]]
 *   KelvinKer[nu, z] + I KelvinKei[nu, z] = Exp[-nu Pi I/2] BesselK[nu, z Exp[Pi I/4]]
 * for z > 0 (DLMF 10.61.1-2), continued analytically with the only branch cut
 * along the negative real axis. The one-argument forms are order 0 and
 * evaluate to it: KelvinBer[z] -> KelvinBer[0, z].
 *
 * Exact reductions:
 *   head[-n, z] = (-1)^n head[n, z]          integer n > 0 (DLMF 10.61.6)
 *   KelvinBer[0, 0] = 1, KelvinBer[nu, 0] = 0 (nu > 0), KelvinBei[nu, 0] = 0 (nu >= 0)
 *   KelvinKer[0, 0] = Infinity, KelvinKei[0, 0] = -Pi/4,
 *   KelvinKer[1, 0] = KelvinKei[1, 0] = ComplexInfinity
 *
 * Numerics: machine real arguments through sf_machine_kelvin (the shared complex
 * Bessel kernels at the rotated argument); arbitrary precision and complex
 * arguments through arb (flint_num_kelvin). Both shared with NDArray / Compile[].
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "kelvin.h"
#include "sym_names.h"

#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "common.h"
#include "flint_num_bridge.h"
#include "sf_machine.h"
#include "sf_dispatch2.h"
#include "numeric.h"           /* numeric_min_inexact_bits */
#include <string.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif

#include <gmp.h>
#include <math.h>
#include <stdbool.h>

static const char* const KELVIN_NAME[4] = { "KelvinBer", "KelvinBei", "KelvinKer", "KelvinKei" };

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }
static Expr* mk_fn2(const char* name, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(name), (Expr*[]){ a, b }, 2);
}
static Expr* kv_eval(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* A machine or arbitrary-precision zero. */
static bool kelvin_inexact_zero(const Expr* z) {
    if (z->type == EXPR_REAL) return z->data.real == 0.0;
#ifdef USE_MPFR
    if (z->type == EXPR_MPFR) return mpfr_zero_p(z->data.mpfr) != 0;
#endif
    return false;
}

/* True when e is the exact Rational p/q. */
static bool kelvin_is_rational(const Expr* e, int64_t p, int64_t q) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Rational) return false;
    const Expr* a = e->data.function.args[0];
    const Expr* b = e->data.function.args[1];
    return a->type == EXPR_INTEGER && b->type == EXPR_INTEGER
        && a->data.integer == p && b->data.integer == q;
}

/* A real numeric order's value (exact, machine or MPFR). */
static bool kelvin_order_value(const Expr* nu, double* out) {
#ifdef USE_MPFR
    if (nu->type == EXPR_MPFR) { *out = mpfr_get_d(nu->data.mpfr, MPFR_RNDN); return true; }
#endif
    return common_machine_real_value(nu, out);
}

/* The value at z = 0 for a real numeric order, exact (or Infinity /
 * ComplexInfinity); NULL for a non-numeric order. From the ascending series
 * (DLMF 10.61.3-4 and the I_{+-nu} / logarithmic forms of ker, kei): the
 * terms (x/2)^(-+nu+2k) with a negative power diverge unless their phase
 * factor vanishes. At an order nu the leading phase is cos / sin(3 nu pi/4)
 * (ber/bei, nu < 0) or cos / sin(3 nu pi/4) of the (x/2)^-nu term of ker/kei
 * (nu > 0); when it vanishes the next term is (x/2)^(2 - |nu|) and a second
 * zero cannot follow, so:
 *   ber: 1 at nu = 0, 0 for nu > 0 or an integer nu, 0 at nu = -2/3; else ComplexInfinity
 *   bei: 0 for nu >= 0 or an integer nu, 0 at nu = -4/3;            else ComplexInfinity
 *   ker: Infinity at nu = 0, 1/2 at nu = +-2, 0 at nu = 2/3;         else ComplexInfinity
 *   kei: -Pi/4 at nu = 0, 0 at nu = 4/3;                             else ComplexInfinity
 * (ker_nu + i kei_nu at -nu is e^{i nu pi} times its value at nu, so a negative
 * non-integer order diverges in both.) Checked against mpmath at x = 1e-6,
 * 1e-12 (the special thirds included; ber_{-2} = ber_2 is entire and 0 at 0). */
static Expr* kelvin_at_zero(int which, const Expr* nu) {
    double v;
    if (!kelvin_order_value(nu, &v) || !isfinite(v)) return NULL;
    bool integer = v == floor(v);
    switch (which) {
    case 0:
        if (v == 0.0) return mk_int(1);
        if (v > 0.0 || integer || kelvin_is_rational(nu, -2, 3)) return mk_int(0);
        break;
    case 1:
        if (v >= 0.0 || integer || kelvin_is_rational(nu, -4, 3)) return mk_int(0);
        break;
    case 2:
        if (v == 0.0) return expr_new_symbol(SYM_Infinity);
        if (fabs(v) == 2.0) return mk_fn2("Rational", mk_int(1), mk_int(2));
        if (kelvin_is_rational(nu, 2, 3)) return mk_int(0);
        break;
    default:
        if (v == 0.0)
            return kv_eval(mk_fn2("Times", mk_fn2("Rational", mk_int(-1), mk_int(4)),
                                  expr_new_symbol(SYM_Pi)));
        if (kelvin_is_rational(nu, 4, 3)) return mk_int(0);
        break;
    }
    return expr_new_symbol(SYM_ComplexInfinity);
}

static Expr* kelvin(Expr* res, int which) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc == 1)                                /* head[z] -> head[0, z] */
        return mk_fn2(KELVIN_NAME[which], mk_int(0), expr_copy(res->data.function.args[0]));
    if (argc != 2) return NULL;
    Expr* nu = res->data.function.args[0];
    Expr* z  = res->data.function.args[1];

    /* ker_0 has a logarithmic singularity at 0: Infinity at a machine 0. too
     * (the kernels decline there, and arb's non-finite ball would leave it
     * unevaluated). */
    if (which == 2 && z->type == EXPR_REAL && z->data.real == 0.0) {
        double nuv;
        if (common_machine_real_value(nu, &nuv) && nuv == 0.0)
            return expr_new_symbol(SYM_Infinity);
    }
    bool handled;
    Expr* v = sf2_numeric(nu, z, which, sf_machine_kelvin, flint_num_kelvin, &handled);
    if (handled && (v || !(kelvin_inexact_zero(z) || sf2_exact_zero(z)))) return v;
    if (handled) {
        /* A zero the kernels decline (an order the machine helper does not
         * reflect, or arb's non-finite ball at a log/pole): the value at an
         * exact 0, given z's precision -- KelvinBei[-2, 0.] = 0.,
         * KelvinKei[0, 0.`20] = -Pi/4 to 20 digits, KelvinKei[1, 0.] =
         * ComplexInfinity, KelvinKer[0.5, 0.] = ComplexInfinity (KelvinBei#1,
         * KelvinKei#1, review #14). */
        Expr* ex = kelvin_at_zero(which, nu);
        if (!ex) return NULL;
        if (ex->type == EXPR_INTEGER && ex->data.integer == 0) {
            expr_free(ex);
            return kelvin_inexact_zero(z) ? expr_copy(z) : expr_new_real(0.0);
        }
        if (ex->type == EXPR_SYMBOL) return ex;        /* Infinity, ComplexInfinity */
        const Expr* pa[2] = { nu, z };
        long bits = 0;
        for (int i = 0; i < 2; i++) {
            long b = numeric_min_inexact_bits(pa[i]);
            if (b > 0 && (bits == 0 || b < bits)) bits = b;
        }
        Expr* d = bits > 53 ? expr_new_real(numeric_bits_to_digits(bits))
                            : expr_new_symbol(SYM_MachinePrecision);
        return kv_eval(mk_fn2("N", ex, d));
    }

    if (sf2_exact_integer(nu)) {
        mpz_t n;
        mpz_init(n);
        expr_to_mpz(nu, n);
        if (mpz_sgn(n) < 0) {                     /* head[-n, z] = (-1)^n head[n, z] */
            bool odd = mpz_odd_p(n);
            mpz_neg(n, n);
            Expr* pos = mk_fn2(KELVIN_NAME[which],
                               expr_bigint_normalize(expr_new_bigint_from_mpz(n)),
                               expr_copy(z));
            mpz_clear(n);
            return kv_eval(odd ? mk_fn2("Times", mk_int(-1), pos) : pos);
        }
        mpz_clear(n);
    }
    if (sf2_exact_zero(z)) return kelvin_at_zero(which, nu);
    return NULL;
}

Expr* builtin_kelvinber(Expr* res) { return kelvin(res, 0); }
Expr* builtin_kelvinbei(Expr* res) { return kelvin(res, 1); }
Expr* builtin_kelvinker(Expr* res) { return kelvin(res, 2); }
Expr* builtin_kelvinkei(Expr* res) { return kelvin(res, 3); }

void kelvin_init(void) {
    /* Literal names: the audit tools (tools/numeric_coverage.py and friends)
     * read the registry out of symtab_add_builtin("...") call sites. */
    symtab_add_builtin("KelvinBer", builtin_kelvinber);
    symtab_add_builtin("KelvinBei", builtin_kelvinbei);
    symtab_add_builtin("KelvinKer", builtin_kelvinker);
    symtab_add_builtin("KelvinKei", builtin_kelvinkei);
    static const char* const DOC[4] = {
        "KelvinBer[z] or KelvinBer[nu, z]\n"
        "The Kelvin function ber_nu(z): KelvinBer[nu, x] + I KelvinBei[nu, x] =\n"
        "BesselJ[nu, x Exp[3 Pi I/4]] for x > 0, continued analytically (cut along the\n"
        "negative real axis). KelvinBer[z] = KelvinBer[0, z]; KelvinBer[-n, z] =\n"
        "(-1)^n KelvinBer[n, z]. Machine, arbitrary-precision and complex arguments;\n"
        "fast paths over packed arrays and in Compile[].",
        "KelvinBei[z] or KelvinBei[nu, z]\n"
        "The Kelvin function bei_nu(z): KelvinBer[nu, x] + I KelvinBei[nu, x] =\n"
        "BesselJ[nu, x Exp[3 Pi I/4]] for x > 0, continued analytically (cut along the\n"
        "negative real axis). KelvinBei[z] = KelvinBei[0, z]; KelvinBei[-n, z] =\n"
        "(-1)^n KelvinBei[n, z]. Machine, arbitrary-precision and complex arguments;\n"
        "fast paths over packed arrays and in Compile[].",
        "KelvinKer[z] or KelvinKer[nu, z]\n"
        "The Kelvin function ker_nu(z): KelvinKer[nu, x] + I KelvinKei[nu, x] =\n"
        "Exp[-nu Pi I/2] BesselK[nu, x Exp[Pi I/4]] for x > 0, continued analytically\n"
        "(cut along the negative real axis). KelvinKer[z] = KelvinKer[0, z];\n"
        "KelvinKer[-n, z] = (-1)^n KelvinKer[n, z]. Machine, arbitrary-precision and\n"
        "complex arguments; fast paths over packed arrays and in Compile[].",
        "KelvinKei[z] or KelvinKei[nu, z]\n"
        "The Kelvin function kei_nu(z): KelvinKer[nu, x] + I KelvinKei[nu, x] =\n"
        "Exp[-nu Pi I/2] BesselK[nu, x Exp[Pi I/4]] for x > 0, continued analytically\n"
        "(cut along the negative real axis). KelvinKei[z] = KelvinKei[0, z];\n"
        "KelvinKei[-n, z] = (-1)^n KelvinKei[n, z]; KelvinKei[0, 0] = -Pi/4. Machine,\n"
        "arbitrary-precision and complex arguments; fast paths over packed arrays and\n"
        "in Compile[]." };
    for (int i = 0; i < 4; i++) {
        symtab_get_def(KELVIN_NAME[i])->attributes |=
            (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
        symtab_set_docstring(KELVIN_NAME[i], DOC[i]);
    }
}
