/* Mathilda — Precision / Accuracy introspection and coercion.
 *
 * See precision.h for the module overview.
 *
 * Precision semantics:
 *   - Exact leaves (Integer, BigInt, Rational, symbols with no numeric
 *     value) → Infinity.
 *   - EXPR_REAL                                                 → MachinePrecision.
 *   - EXPR_MPFR (Phase 2)                                       → numeric_bits_to_digits(width):
 *     the precision, which is the width less the guard bits (numeric.h).
 *   - Complex[a, b]                                             → min(Precision[a], Precision[b]).
 *   - Compound f[...] (generic)                                 → min of component precisions.
 *
 * Accuracy semantics (Mathematica-compatible):
 *     accuracy = precision − log10(|x|)          (for x ≠ 0)
 *   Exact values (Integer, BigInt, Rational, symbolic constants) → Infinity.
 *   Inexact zeros are finite:
 *     - Machine 0.0 → MachinePrecision − log10(DBL_MIN) ≈ 323.607.
 *     - MPFR 0 of precision p (numeric_bits_to_digits) → p digits (matches
 *       Accuracy[0``p] = p).
 */

#include "precision.h"
#include "checked_alloc.h"  /* mth_bigint_bits_ok, mth_nomem_abort */
#include "linkedlist.h"
#include "rationalize.h"

#include "arithmetic.h"
#include "ndarray.h"   /* ndt_get / ndt_is_complex for NDArray accuracy */
#include "attr.h"
#include "numeric.h"
#include "symtab.h"
#include "sym_names.h"
#include "sparse/sparse.h"

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */

#ifdef USE_MPFR
#include <mpfr.h>
#endif


/* Sentinel doubles for the symbolic "precision" values. */
static Expr* make_infinity(void)         { return expr_new_symbol(SYM_Infinity); }
static Expr* make_machineprecision(void) { return expr_new_symbol(SYM_MachinePrecision); }

/* ------------------------------------------------------------------------
 *  Forward-declared helpers
 * ---------------------------------------------------------------------- */
static Expr* precision_of(const Expr* e);

/* True when an arbitrary-precision zero occurs in e (Lists and calls only). */
static bool precision_has_mpfr_zero(const Expr* e) {
#ifdef USE_MPFR
    if (!e) return false;
    if (e->type == EXPR_MPFR) return mpfr_zero_p(e->data.mpfr) != 0;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        if (precision_has_mpfr_zero(e->data.function.args[i])) return true;
#else
    (void)e;
#endif
    return false;
}
static Expr* accuracy_of(const Expr* e);

/* True if an Expr is the symbol `Infinity` (not -Infinity, not ComplexInfinity). */
static bool expr_is_positive_infinity(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

/* Given two precision results (each Infinity, MachinePrecision, or a
 * Real), return the smaller. Used for combining component precisions. */
static Expr* precision_min(Expr* a, Expr* b) {
    if (expr_is_positive_infinity(a)) { expr_free(a); return b; }
    if (expr_is_positive_infinity(b)) { expr_free(b); return a; }
    /* MachinePrecision < any explicit MPFR digits > machine: we approximate
     * MachinePrecision as the constant ≈15.95 for the purpose of this
     * comparison, but keep the symbolic form in the return. */
    double da = (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_MachinePrecision)
                ? NUMERIC_MACHINE_PRECISION_DIGITS
                : (a->type == EXPR_REAL ? a->data.real
                                        : (a->type == EXPR_INTEGER ? (double)a->data.integer : 0.0));
    double db = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_MachinePrecision)
                ? NUMERIC_MACHINE_PRECISION_DIGITS
                : (b->type == EXPR_REAL ? b->data.real
                                        : (b->type == EXPR_INTEGER ? (double)b->data.integer : 0.0));
    if (da <= db) { expr_free(b); return a; }
    expr_free(a); return b;
}

/* min over the background and the stored values of a SparseArray of
 * f(value): the precision / accuracy of the array it represents. */
static Expr* sparse_min_of(const Expr* e, Expr* (*f)(const Expr*)) {
    const SparseArray* sa = sp_of(e);
    Expr* best = f(sa->bg);
    for (int64_t k = 0; k < sa->pat->nnz; ++k) {
        Expr* v = sp_value_expr(sa, k);
        best = precision_min(best, f(v));
        expr_free(v);
    }
    return best;
}

/* ------------------------------------------------------------------------
 *  precision_of — internal
 * ---------------------------------------------------------------------- */
static Expr* precision_of(const Expr* e) {
    if (!e) return make_infinity();

    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
        case EXPR_STRING:
            return make_infinity();
        case EXPR_REAL:
            return make_machineprecision();
#ifdef USE_MPFR
        case EXPR_MPFR: {
            /* C9b (numeric-tower review): a 53-bit value is machine precision
             * -- the boundary policy's extended-range machine number
             * (Exp[1000.], 1.*^400) -- and reports MachinePrecision, as a
             * machine Real does. */
            if (mpfr_get_prec(e->data.mpfr) == 53) return make_machineprecision();
            /* An arbitrary-precision zero has no significant digit (its
             * digits are all accuracy -- Accuracy[0``10] = 10.): it imposes no
             * precision on an expression it is part of, and on its own it is
             * precision 0. (builtin_precision; audit Precision#1). */
            if (mpfr_zero_p(e->data.mpfr)) return make_infinity();
            /* the precision, not the mantissa width (numeric.h: guard bits) */
            double digits = numeric_bits_to_digits((long)mpfr_get_prec(e->data.mpfr));
            return expr_new_real(digits);
        }
#endif
        case EXPR_SYMBOL:
            /* Numeric constants (Pi, E, …) are exact when left symbolic. */
            return make_infinity();
        case EXPR_NDARRAY:
            /* A float/complex buffer holds machine numbers; an int64 or bool
             * buffer holds exact Integers / True / False. */
            if (e->data.ndarray.dtype == NDT_INT64 || e->data.ndarray.dtype == NDT_BOOL)
                return make_infinity();
            return make_machineprecision();
        case EXPR_COMPILED:
        case EXPR_PVEC:
            /* Opaque object; carries no numeric value → exact. */
            return make_infinity();
        case EXPR_LINKEDLIST: {
            /* The List it stands for: the minimum over the elements -- O(1)
             * for typed storage (machine Integers are exact, machine Reals
             * and Complexes machine precision). */
            const LinkedList* ll = e->data.llist;
            LLKind k = ll_kind(ll);
            if (ll_length(ll) == 0 || k == LL_I64) return make_infinity();
            if (k == LL_REAL || k == LL_CPLX) return make_machineprecision();
            Expr* best = make_infinity();
            for (int64_t i = 0; i < ll_length(ll); ++i)
                best = precision_min(best, precision_of(ll_peek_boxed(ll, i)));
            return best;
        }
        case EXPR_SPARSE:
            /* Precision of the array it represents. */
            return sparse_min_of(e, precision_of);
        case EXPR_FUNCTION: {
            /* Rational is exact; Complex reduces to min of parts;
             * anything else — conservatively take the min across parts. */
            if (is_rational((Expr*)e, NULL, NULL)) return make_infinity();
            Expr *re, *im;
            if (is_complex((Expr*)e, &re, &im)) {
                /* an arbitrary-precision zero part (0``30 + 0.707`30 I) carries
                 * only accuracy: the other part's precision is the number's */
                return precision_min(precision_of(re), precision_of(im));
            }
            Expr* best = make_infinity();
            for (size_t i = 0; i < e->data.function.arg_count; ++i) {
                best = precision_min(best, precision_of(e->data.function.args[i]));
            }
            return best;
        }
    }
    return make_infinity();
}

/* ------------------------------------------------------------------------
 *  accuracy_of — internal
 *
 *  accuracy = precision − log10(|x|), computed pointwise. Compound
 *  structures take the min over components.
 * ---------------------------------------------------------------------- */
/* log10|x| of a real number atom, valid at any magnitude: a BigInt or an
 * MPFR is split as m 2^e (*_get_d_2exp, |m| in [0.5, 1)), so log10|x| =
 * log10|m| + e log10(2). mpfr_get_d / mpz_get_d overflowed to inf or
 * underflowed to 0 outside the double range, so Accuracy[N[10^-400, 20]] was
 * 20 (it is 420) and Accuracy[N[10^500, 20]] was Overflow[] (numeric-tower
 * review D3). A rational of any width is log10|n| - log10|d|. 0 for a zero
 * (callers treat zeros separately) and for anything else. */
static double mpz_log10_abs(const mpz_t z) {
    if (mpz_sgn(z) == 0) return 0.0;
    signed long ex;
    double m = mpz_get_d_2exp(&ex, z);
    return log10(fabs(m)) + (double)ex * 0.30102999566398119521;
}

static double expr_log10_abs(const Expr* e) {
    if (!e) return 0.0;
    if (e->type == EXPR_INTEGER) {
        int64_t v = e->data.integer;
        if (v == 0) return 0.0;
        return log10(fabs((double)v));     /* no -v: INT64_MIN has no negation */
    }
    if (e->type == EXPR_REAL) {
        double v = fabs(e->data.real);
        if (v == 0.0) return 0.0;
        return log10(v);
    }
    if (e->type == EXPR_BIGINT) return mpz_log10_abs(e->data.bigint);
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        if (!mpfr_regular_p(e->data.mpfr)) return 0.0;
        long ex;
        double m = mpfr_get_d_2exp(&ex, e->data.mpfr, MPFR_RNDN);
        return log10(fabs(m)) + (double)ex * 0.30102999566398119521;
    }
#endif
    if (is_rational_like(e) && e->type == EXPR_FUNCTION) {
        mpz_t n, d;
        expr_to_mpz(e->data.function.args[0], n);   /* initialises n, d */
        expr_to_mpz(e->data.function.args[1], d);
        double r = (mpz_sgn(n) == 0) ? 0.0 : mpz_log10_abs(n) - mpz_log10_abs(d);
        mpz_clear(n); mpz_clear(d);
        return r;
    }
    return 0.0;
}

/* log10 of the magnitude of a numeric VALUE for SetAccuracy: a number atom
 * directly; a Complex by its larger part (|z| within a factor sqrt 2); a
 * symbolic numeric quantity (Pi 10^50) from its machine-precision value --
 * expr_log10_abs gave such a value 0, so SetAccuracy[Pi 10^50, 10] carried
 * 10 digits instead of ~60 (numeric-tower review D4). The machine value is
 * enough: it fixes the working precision, not the result's digits. */
static double value_log10_abs(const Expr* value) {
    Expr *re, *im;
    if (is_complex((Expr*)value, &re, &im)) {
        double a = expr_log10_abs(re), b = expr_log10_abs(im);
        bool za = expr_numeric_sign(re) == 0, zb = expr_numeric_sign(im) == 0;
        return za ? b : zb ? a : (a > b ? a : b);
    }
    if (value->type == EXPR_INTEGER || value->type == EXPR_BIGINT
        || value->type == EXPR_REAL
#ifdef USE_MPFR
        || value->type == EXPR_MPFR
#endif
        || is_rational_like(value))
        return expr_log10_abs(value);
    /* Anything else -- a numeric constant (Pi), an exact expression -- by
     * its machine value. */
    if (!expr_is_numeric_quantity(value)) return 0.0;
    Expr* approx = numericalize(value, numeric_machine_spec());
    if (!approx) return 0.0;
    double r = 0.0;
    if (approx->type == EXPR_REAL
#ifdef USE_MPFR
        || approx->type == EXPR_MPFR
#endif
        ) r = expr_log10_abs(approx);
    else if (is_complex(approx, &re, &im)) r = value_log10_abs(approx);
    expr_free(approx);
    return r;
}

/* Accuracy of an inexact zero. Mathematica treats approximate zeros as
 * having the largest accuracy that the representation can resolve:
 *   - Machine 0.0     → MachinePrecision + (-log10($MinMachineNumber))
 *                       = 53/log2(10) + (-log10(DBL_MIN)) ≈ 323.607.
 *   - MPFR 0 @ p bits → p / log2(10) digits, matching Accuracy[0``p] = p. */
static double accuracy_of_machine_zero(void) {
    return NUMERIC_MACHINE_PRECISION_DIGITS - log10(DBL_MIN);
}

static Expr* accuracy_of(const Expr* e) {
    if (!e) return make_infinity();

    /* Exact zero (Integer / BigInt 0, Rational 0/n) → Infinity.
     * Inexact zero (machine 0.0, MPFR 0) falls through to the per-type
     * finite-accuracy formulas below. */
    if (e->type == EXPR_INTEGER && e->data.integer == 0) return make_infinity();
    if (e->type == EXPR_BIGINT  && mpz_sgn(e->data.bigint) == 0) return make_infinity();

    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
        case EXPR_STRING:
        case EXPR_SYMBOL:
            return make_infinity();
        case EXPR_REAL:
            if (e->data.real == 0.0) return expr_new_real(accuracy_of_machine_zero());
            return expr_new_real(NUMERIC_MACHINE_PRECISION_DIGITS - expr_log10_abs(e));
#ifdef USE_MPFR
        case EXPR_MPFR: {
            double prec_digits = numeric_bits_to_digits((long)mpfr_get_prec(e->data.mpfr));
            if (mpfr_zero_p(e->data.mpfr)) return expr_new_real(prec_digits);
            return expr_new_real(prec_digits - expr_log10_abs(e));
        }
#endif
        case EXPR_COMPILED:
        case EXPR_PVEC:
            /* Opaque object; carries no numeric value → exact (infinite accuracy). */
            return make_infinity();
        case EXPR_LINKEDLIST: {
            /* The List it stands for: the minimum over the elements. */
            const LinkedList* ll = e->data.llist;
            if (ll_kind(ll) == LL_I64) return make_infinity();
            Expr* best = make_infinity();
            for (int64_t i = 0; i < ll_length(ll); ++i) {
                bool own;
                Expr* el = ll_elem_view(ll, i, &own);
                best = precision_min(best, accuracy_of(el));
                ll_elem_done(el, own);
            }
            return best;
        }
        case EXPR_SPARSE:
            return sparse_min_of(e, accuracy_of);
        case EXPR_NDARRAY: {
            /* Machine-precision doubles: minimum accuracy across all entries,
             * matching the per-component minimum taken for lists. */
            if (e->data.ndarray.dtype == NDT_INT64 || e->data.ndarray.dtype == NDT_BOOL)
                return make_infinity();   /* exact entries */
            size_t n = 1;
            for (int i = 0; i < e->data.ndarray.rank; ++i) {
                n *= (size_t)e->data.ndarray.dims[i];
            }
            Expr* best = make_infinity();
            NDType dt = e->data.ndarray.dtype;
            for (size_t i = 0; i < n; ++i) {
                double re, im;
                ndt_get(e->data.ndarray.data, i, dt, &re, &im);
                /* Take the per-component minimum accuracy so a complex entry is
                 * treated like Complex[re, im] would be as a list element. */
                int comps = ndt_is_complex(dt) ? 2 : 1;
                double parts[2] = { re, im };
                for (int c = 0; c < comps; ++c) {
                    double v = parts[c];
                    double acc = (v == 0.0)
                        ? accuracy_of_machine_zero()
                        : NUMERIC_MACHINE_PRECISION_DIGITS - log10(fabs(v));
                    best = precision_min(best, expr_new_real(acc));
                }
            }
            return best;
        }
        case EXPR_FUNCTION: {
            /* Exact rationals with numerator 0 are exact zero → Infinity;
             * otherwise rationals are exact and also → Infinity. */
            if (is_rational((Expr*)e, NULL, NULL)) return make_infinity();
            Expr *re, *im;
            if (is_complex((Expr*)e, &re, &im)) {
                return precision_min(accuracy_of(re), accuracy_of(im));
            }
            Expr* best = make_infinity();
            for (size_t i = 0; i < e->data.function.arg_count; ++i) {
                best = precision_min(best, accuracy_of(e->data.function.args[i]));
            }
            return best;
        }
    }
    return make_infinity();
}

/* ------------------------------------------------------------------------
 *  Builtins
 * ---------------------------------------------------------------------- */
Expr* builtin_precision(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    /* Only arbitrary-precision zeros (or nothing inexact but them): every
     * digit is accuracy, so the precision is 0. -- Precision[0``10] and
     * Precision[1.`20 - 1.`20] (audit Precision#1). Beside a nonzero number a
     * zero imposes nothing: Precision[{0``30, 1.`30}] is 30. */
    Expr* r = precision_of(res->data.function.args[0]);
    if (expr_is_positive_infinity(r) && precision_has_mpfr_zero(res->data.function.args[0])) {
        expr_free(r);
        return expr_new_real(0.0);
    }
    return r;
}

Expr* builtin_accuracy(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return accuracy_of(res->data.function.args[0]);
}

/* Parse the precision/accuracy argument n of SetPrecision/SetAccuracy into
 * a NumericSpec (or None for MachinePrecision). Returns true on success. */
static bool parse_prec_arg(const Expr* n, NumericSpec* out_spec) {
    if (n->type == EXPR_SYMBOL && n->data.symbol.name == SYM_MachinePrecision) {
        *out_spec = numeric_machine_spec();
        return true;
    }
    int64_t rn, rd;
    double digits = 0.0;
    if (n->type == EXPR_INTEGER) digits = (double)n->data.integer;
    else if (n->type == EXPR_REAL) digits = n->data.real;
    else if (is_rational((Expr*)n, &rn, &rd)) digits = (double)rn / (double)rd;
#ifdef USE_MPFR
    /* An arbitrary-precision number as the precision (N[20, 30]): its value. */
    else if (n->type == EXPR_MPFR) digits = mpfr_get_d(n->data.mpfr, MPFR_RNDN);
#endif
    else return false;
    if (!(digits > 0.0)) {
        /* A non-positive precision was left unevaluated in silence
         * (numeric-tower review D7); say why. Through the funnel, so Quiet
         * and Check see it. The call stays unevaluated. */
        mth_message("SetPrecision", "precbd",
                    "Requested precision %g is not a positive real number.", digits);
        return false;
    }
    digits = numeric_bound_requested_precision("SetPrecision", digits);   /* $Min/$MaxPrecision */

#ifdef USE_MPFR
    out_spec->mode = NUMERIC_MODE_MPFR;
    out_spec->bits = numeric_digits_to_bits(digits);
    return true;
#else
    static bool warned = false;
    if (!warned) {
        mth_message("SetPrecision", "prec", "arbitrary precision unavailable (USE_MPFR=0); using machine precision.");
        warned = true;
    }
    *out_spec = numeric_machine_spec();
    return true;
#endif
}

Expr* builtin_set_precision(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    /* Infinite precision: the exact value of every approximate number
     * (0.1 -> 3602879701896397/36028797018963968), exact parts untouched.
     * Until v0.6179 this was treated as MachinePrecision: SetPrecision[0.1,
     * Infinity] stayed 0.1, and SetPrecision[Pi, Infinity] became 3.14159. */
    if (expr_is_positive_infinity(res->data.function.args[1]))
        return internal_exact_value(res->data.function.args[0]);
    NumericSpec spec;
    if (!parse_prec_arg(res->data.function.args[1], &spec)) return NULL;
    /* A width no memory can hold even once is General::nomem up front (as in
     * N), not a GMP allocation failure that ends the whole evaluation. */
    if (spec.mode != NUMERIC_MODE_MACHINE && !mth_bigint_bits_ok((double)spec.bits))
        return mth_nomem_abort();
    return numericalize(res->data.function.args[0], spec);
}

Expr* builtin_set_accuracy(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;

    /* Convert accuracy argument into a precision spec via the expression's
     * magnitude, then drive numericalize. This isn't Mathematica's *exact*
     * significance-arithmetic semantics but it's the standard "accuracy n
     * means n digits after the decimal point" approximation.
     *
     * The precision in digits is: n + log10(|x|). */
    const Expr* value = res->data.function.args[0];
    const Expr* n     = res->data.function.args[1];

    /* Infinite accuracy is infinite precision: the exact values. */
    if (expr_is_positive_infinity(n)) return internal_exact_value(value);

    int64_t rn, rd;
    double target_acc = 0.0;
    if (n->type == EXPR_INTEGER) target_acc = (double)n->data.integer;
    else if (n->type == EXPR_REAL) target_acc = n->data.real;
    else if (is_rational((Expr*)n, &rn, &rd)) target_acc = (double)rn / (double)rd;
    else if (n->type == EXPR_SYMBOL && n->data.symbol.name == SYM_MachinePrecision) {
        NumericSpec s = numeric_machine_spec();
        return numericalize(value, s);
    }
    else return NULL;

    /* A non-positive accuracy is meaningful while the precision it implies,
     * a + log10|x|, is positive (SetAccuracy[12345.6, -2] keeps ~2 digits). */
    if (target_acc <= 0.0 && !(expr_is_numeric_quantity(value) &&
                               target_acc + value_log10_abs(value) > 0.0))
        return NULL;

    /* A compound that is not itself a number (f[1000.5, 0.001], x + 1.5):
     * accuracy n is given to EACH number in it, at that number's own
     * magnitude -- one precision for the whole expression gave 1000.5 and
     * 0.001 accuracies 17 and 23. */
    if (value->type == EXPR_FUNCTION && !expr_is_numeric_quantity(value)) {
        size_t na = value->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * (na ? na : 1));
        if (!a) return NULL;
        for (size_t i = 0; i < na; i++)
            a[i] = expr_new_function(expr_new_symbol(SYM_SetAccuracy),
                (Expr*[]){ expr_copy(value->data.function.args[i]), expr_copy((Expr*)n) }, 2);
        Expr* r = expr_new_function(expr_copy(value->data.function.head), a, na);
        free(a);
        return r;
    }

    double log10_abs = value_log10_abs(value);
    double digits = target_acc + log10_abs;
#ifdef USE_MPFR
    /* Accuracy a on a value below 10^-a leaves no significant digit: the
     * value IS 0 to that accuracy -- 0``a (an MPFR zero whose width encodes
     * the accuracy). It used to be clamped to one digit, i.e. accuracy
     * 1 - log10|x| (SetAccuracy[Pi/10^50, 10] had accuracy 51). */
    if (digits <= 0.0 && expr_is_numeric_quantity(value)
        && !is_complex((Expr*)value, NULL, NULL)) {
        Expr* z = expr_new_mpfr_bits(numeric_digits_to_bits(target_acc));
        if (z) { mpfr_set_zero(z->data.mpfr, 1); return z; }
    }
#endif
    /* Round the digit count UP: precision is held in whole bits and reported
     * snapped to whole digits, so 10.497 digits came back as 10 and
     * Accuracy[SetAccuracy[Pi, 10]] read 9.50 -- less than requested. */
    digits = ceil(digits);
    if (digits < 1.0) digits = 1.0;

    NumericSpec spec;
#ifdef USE_MPFR
    spec.mode = NUMERIC_MODE_MPFR;
    spec.bits = numeric_digits_to_bits(digits);
#else
    spec = numeric_machine_spec();
#endif
    return numericalize(value, spec);
}

/* ------------------------------------------------------------------------
 *  Registration
 * ---------------------------------------------------------------------- */
void precision_init(void) {
    symtab_add_builtin("Precision",    builtin_precision);
    symtab_add_builtin("Accuracy",     builtin_accuracy);
    symtab_add_builtin("SetPrecision", builtin_set_precision);
    symtab_add_builtin("SetAccuracy",  builtin_set_accuracy);

    /* Not Listable: Precision / Accuracy of a list (any expression) is ONE
     * number, the minimum over its numeric parts, so Precision[N[m, 30]] of a
     * matrix is 30., not a matrix of 30.s. */
    symtab_get_def("Precision")   ->attributes |= ATTR_PROTECTED;
    symtab_get_def("Accuracy")    ->attributes |= ATTR_PROTECTED;
    symtab_get_def("SetPrecision")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    symtab_get_def("SetAccuracy") ->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;

    symtab_set_docstring("Precision",
        "Precision[x]\n"
        "\tReturns the number of decimal digits of precision in x.\n"
        "\tExact numbers return Infinity; machine-precision reals return\n"
        "\tthe symbol MachinePrecision; MPFR values return their declared\n"
        "\tprecision in decimal digits. For a list, matrix or any compound\n"
        "\texpression, the minimum precision of its numbers (one scalar).");
    symtab_set_docstring("Accuracy",
        "Accuracy[x]\n"
        "\tReturns the number of digits of accuracy in x — equal to\n"
        "\tPrecision[x] − Log10[Abs[x]]. Exact numbers (including exact 0)\n"
        "\treturn Infinity. Inexact zeros are finite: machine 0. returns\n"
        "\t≈ 323.607; MPFR 0 of precision p returns p digits. For a list,\n"
        "\tmatrix or any compound expression, the minimum accuracy of its\n"
        "\tnumbers (one scalar).");
    symtab_set_docstring("SetPrecision",
        "SetPrecision[x, n]\n"
        "\tReturns an expression equivalent to x with numeric values\n"
        "\tre-rounded or promoted to n decimal digits of precision.\n"
        "\tSetPrecision[x, Infinity] replaces each approximate number by\n"
        "\tits exact rational value. Requires a USE_MPFR build for\n"
        "\tn > MachinePrecision.");
    symtab_set_docstring("SetAccuracy",
        "SetAccuracy[x, n]\n"
        "\tReturns an expression equivalent to x with numeric values\n"
        "\tre-rounded or promoted to n decimal digits of accuracy;\n"
        "\tSetAccuracy[x, Infinity] gives exact values.\n"
        "\tRequires a USE_MPFR build for high-accuracy outputs.");
}
