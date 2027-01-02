/*
 * piecewise.c
 * 
 * Implementation of Mathilda piecewise mathematical functions:
 * Floor, Ceiling, Round, IntegerPart, FractionalPart.
 * Suitable for numeric manipulation, automatically threading over lists.
 */

#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include "piecewise.h"
#include "ndstruct.h"
#include "ndarray.h"
#include "symtab.h"
#include "eval.h"
#include "arithmetic.h"
#include "interval.h"
#include "complex.h"
#include "numeric.h"
#include "sym_names.h"
#include "zero_test.h"
#include "core.h"        /* numeric_certified_real_sign */
#include "comparisons.h" /* comparisons_real_constant_sign */
#include "message.h"
#include "print.h"
#include "common.h"
#include "sf_scalar.h"   /* sf_machine_scalar_args: the machine-call gate */

void piecewise_init(void) {
    symtab_add_builtin("Floor", builtin_floor);
    symtab_add_builtin("Ceiling", builtin_ceiling);
    symtab_add_builtin("Round", builtin_round);
    symtab_add_builtin("IntegerPart", builtin_integerpart);
    symtab_add_builtin("FractionalPart", builtin_fractionalpart);
    symtab_add_builtin("UnitStep", builtin_unitstep);
    symtab_add_builtin("Ramp", builtin_ramp);
    symtab_add_builtin("UnitBox", builtin_unitbox);
    symtab_add_builtin("UnitTriangle", builtin_unittriangle);
    symtab_add_builtin("HeavisideLambda", builtin_heavisidelambda);
    symtab_add_builtin("HeavisidePi", builtin_heavisidepi);
    symtab_add_builtin("Unitize", builtin_unitize);

    const char* funcs[] = {"Floor", "Ceiling", "Round", "IntegerPart", "FractionalPart", NULL};
    for (int i = 0; funcs[i] != NULL; i++) {
        symtab_get_def(funcs[i])->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    }

    /* UnitStep: Listable threads over lists, NumericFunction marks it for N,
     * Orderless because UnitStep[x1,...,xn] is symmetric in its arguments. */
    symtab_get_def("UnitStep")->attributes |=
        (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE | ATTR_ORDERLESS);

    /* Ramp: Listable, NumericFunction, Protected -- Mathematica's attribute
     * set exactly. NOT Orderless: Ramp is unary. */
    symtab_get_def("Ramp")->attributes |=
        (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);

    /* UnitBox: Listable, NumericFunction, Orderless, Protected -- matching
     * Mathematica's attribute set. Orderless because UnitBox is conceptually
     * variadic (the multidimensional box, UnitBox[x, y, ...]) whose arguments
     * commute; the single-argument case this builtin evaluates is unaffected by
     * the sort. Does not thread through Interval (see builtin_unitbox doc
     * comment); no pack.c AWARE entry yet (unmeasured, deferred). */
    symtab_get_def("UnitBox")->attributes |=
        (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE | ATTR_ORDERLESS);

    /* The triangle and the open box: Listable, NumericFunction (numeric at
     * numeric arguments, so NumericQ / N / NIntegrate see them as functions),
     * Orderless (the multi-argument forms are products of the one-argument
     * ones, symmetric in their arguments), Protected. */
    const char* tri[] = { "UnitTriangle", "HeavisideLambda", "HeavisidePi", NULL };
    for (int i = 0; tri[i] != NULL; i++)
        symtab_get_def(tri[i])->attributes |=
            (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE | ATTR_ORDERLESS);

    /* Unitize: Listable and Protected only. Not NumericFunction -- its value
     * is a 0/1 indicator decided exactly (Unitize[Pi] is the exact Integer 1),
     * not a numeric function of its argument -- and not Orderless (the two
     * arguments are a value and a threshold). */
    symtab_get_def("Unitize")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
}

enum { OP_FLOOR, OP_CEILING, OP_ROUND, OP_INTPART, OP_FRACPART };

static const char* op_head_name(int op) {
    switch (op) {
        case OP_FLOOR:   return "Floor";
        case OP_CEILING: return "Ceiling";
        case OP_ROUND:   return "Round";
        case OP_INTPART: return "IntegerPart";
        default:         return NULL;
    }
}

/* Return OP_FLOOR/OP_CEILING/OP_ROUND when `e` is a 1-arg call to one of
 * those heads, or -1 otherwise. Used to detect nested integer-valued
 * forms so the outer rounding becomes a no-op. */
static int classify_int_valued_head(Expr* e) {
    if (e->type != EXPR_FUNCTION) return -1;
    if (e->data.function.arg_count != 1) return -1;
    Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return -1;
    if (h->data.symbol.name == SYM_Floor)   return OP_FLOOR;
    if (h->data.symbol.name == SYM_Ceiling) return OP_CEILING;
    if (h->data.symbol.name == SYM_Round)   return OP_ROUND;
    return -1;
}

/*
 * round_half_even:
 * Rounds numbers of the form x.5 toward the nearest even integer.
 */
static double round_half_even(double x) {
    double f = floor(x);
    double r = x - f;
    if (r < 0.5) return f;
    if (r > 0.5) return f + 1.0;
    // Exactly 0.5
    if (fmod(fabs(f), 2.0) == 0.0) return f;
    return f + 1.0;
}

static bool is_infinity(Expr* e) {
    return e->type == EXPR_SYMBOL && (e->data.symbol.name == SYM_Infinity || e->data.symbol.name == SYM_ComplexInfinity);
}

static bool is_minus_infinity(Expr* e) {
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 && 
        e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == SYM_Times) {
        Expr* a1 = e->data.function.args[0];
        Expr* a2 = e->data.function.args[1];
        if (a1->type == EXPR_INTEGER && a1->data.integer == -1 && is_infinity(a2)) return true;
        if (a2->type == EXPR_INTEGER && a2->data.integer == -1 && is_infinity(a1)) return true;
    }
    return false;
}

#ifdef USE_MPFR
/* Resolve Floor/Ceiling/Round/IntegerPart of an *exact* real numeric
 * quantity (e.g. 10000000 3^(2/3), 25000000000000000000 Pi) that the leaf
 * branches cannot handle. Defined below; forward-declared so do_piecewise_1
 * can fall back to it. */
static Expr* do_piecewise_numeric_exact(Expr* x, int op);
#endif

/*
 * do_piecewise_1:
 * Applies the piecewise operation to a single numeric argument.
 */
static Expr* do_piecewise_1(Expr* x, int op) {
    if (is_infinity(x) || is_minus_infinity(x)) {
        if (op == OP_FRACPART) return expr_new_integer(0);
        return expr_copy(x);
    }

    if (x->type == EXPR_INTEGER) {
        if (op == OP_FRACPART) return expr_new_integer(0);
        return expr_copy(x);
    }

    /* GMP BigInt: integer-valued for all five ops. */
    if (x->type == EXPR_BIGINT) {
        if (op == OP_FRACPART) return expr_new_integer(0);
        return expr_copy(x);
    }
    
    if (x->type == EXPR_REAL) {
        double v = x->data.real;
        double res = 0.0;
        if (op == OP_FLOOR) res = floor(v);
        else if (op == OP_CEILING) res = ceil(v);
        else if (op == OP_ROUND) res = round_half_even(v);
        else if (op == OP_INTPART) res = trunc(v);
        else if (op == OP_FRACPART) return expr_new_real(v - trunc(v));

        if (isnan(res)) return NULL;
        /* |res| >= 2^63 does not fit int64_t: the cast was undefined and gave
         * -2^63 (Floor[5.*^19] was -9223372036854775808).  An integer-valued
         * double converts to mpz exactly. */
        if (res >= -9223372036854775808.0 && res < 9223372036854775808.0)
            return expr_new_integer((int64_t)res);
        if (isinf(res)) return NULL;
        mpz_t z;
        mpz_init(z);
        mpz_set_d(z, res);
        Expr* big = expr_bigint_normalize(expr_new_bigint_from_mpz(z));
        mpz_clear(z);
        return big;
    }

#ifdef USE_MPFR
    if (x->type == EXPR_MPFR) {
        mpfr_prec_t prec = mpfr_get_prec(x->data.mpfr);
        if (op == OP_FRACPART) {
            /* FractionalPart preserves precision. Result = x - trunc(x). */
            mpfr_t tmp;
            mpfr_init2(tmp, prec);
            mpfr_trunc(tmp, x->data.mpfr);
            Expr* result = expr_new_mpfr_bits(prec);
            mpfr_sub(result->data.mpfr, x->data.mpfr, tmp, MPFR_RNDN);
            mpfr_clear(tmp);
            return result;
        }
        /* Floor/Ceiling/Round/IntegerPart all produce an exact integer.
         * Route through mpz_t so arbitrarily large MPFR values do not
         * silently truncate when they overflow int64_t. */
        mpfr_t r;
        mpfr_init2(r, prec);
        if (op == OP_FLOOR)        mpfr_floor(r, x->data.mpfr);
        else if (op == OP_CEILING) mpfr_ceil(r, x->data.mpfr);
        else if (op == OP_ROUND)   mpfr_rint(r, x->data.mpfr, MPFR_RNDN);
        else /* OP_INTPART */      mpfr_trunc(r, x->data.mpfr);
        mpz_t z;
        mpz_init(z);
        mpfr_get_z(z, r, MPFR_RNDN);
        Expr* result = expr_bigint_normalize(expr_new_bigint_from_mpz(z));
        mpz_clear(z);
        mpfr_clear(r);
        return result;
    }
#endif
    
    int64_t n, d;
    /* Exact int64 quotient and remainder. Going through (double)n / d was
     * wrong once |n| > 2^53: Floor[(2^63 - 1)/2^37] gave 2^26, not 2^26 - 1,
     * and Ceiling[(2^54 + 1)/4] lost its + 1. A non-positive denominator
     * (only a structural Rational) falls through to the mpz branch below. */
    if (is_rational(x, &n, &d) && d > 0) {
        int64_t q = n / d, r = n % d;       /* trunc; r has the sign of n */
        if (op == OP_FRACPART) return make_rational(r, d);
        if (op == OP_FLOOR)        q -= (r < 0);
        else if (op == OP_CEILING) q += (r > 0);
        else if (op == OP_ROUND && r != 0) {
            /* Half to even: compare 2|r| with d (|r| < d <= 2^63 - 1, so
             * 2|r| fits in a uint64). */
            uint64_t twice = 2 * (r < 0 ? -(uint64_t)r : (uint64_t)r);
            if (twice > (uint64_t)d || (twice == (uint64_t)d && (q & 1)))
                q += (r < 0) ? -1 : 1;
        }
        return expr_new_integer(q);
    }

    /* Rational[BigInt, _] / Rational[_, BigInt] / Rational[BigInt, BigInt] —
     * the int64-only is_rational() refuses to extract these, so do exact
     * mpz arithmetic. */
    if (x->type == EXPR_FUNCTION
        && x->data.function.head->type == EXPR_SYMBOL
        && x->data.function.head->data.symbol.name == SYM_Rational
        && x->data.function.arg_count == 2
        && expr_is_integer_like(x->data.function.args[0])
        && expr_is_integer_like(x->data.function.args[1])) {
        mpz_t num, den;
        expr_to_mpz(x->data.function.args[0], num);
        expr_to_mpz(x->data.function.args[1], den);
        if (mpz_sgn(den) == 0) {
            mpz_clears(num, den, NULL);
            return NULL;
        }
        /* Canonical Rationals carry a positive denominator, but tolerate
         * a structural Rational[*, -k] reaching here from a builder. */
        if (mpz_sgn(den) < 0) {
            mpz_neg(num, num);
            mpz_neg(den, den);
        }
        if (op == OP_FRACPART) {
            mpz_t int_num, frac_num;
            mpz_inits(int_num, frac_num, NULL);
            mpz_tdiv_q(int_num, num, den);      /* int_num = trunc(num/den) */
            mpz_mul(int_num, int_num, den);
            mpz_sub(frac_num, num, int_num);    /* frac_num = num - trunc*den */
            Expr* num_e = expr_bigint_normalize(expr_new_bigint_from_mpz(frac_num));
            Expr* den_e = expr_bigint_normalize(expr_new_bigint_from_mpz(den));
            Expr* args[2] = { num_e, den_e };
            mpz_clears(num, den, int_num, frac_num, NULL);
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Rational), args, 2));
        }
        mpz_t q;
        mpz_init(q);
        if (op == OP_FLOOR)        mpz_fdiv_q(q, num, den);
        else if (op == OP_CEILING) mpz_cdiv_q(q, num, den);
        else if (op == OP_INTPART) mpz_tdiv_q(q, num, den);
        else /* OP_ROUND, banker's */ {
            /* Round half to even. floor((2*num + den) / (2*den)) gives
             * round-half-up; correct it when the residue is exactly half. */
            mpz_t two_num, two_den, two_num_plus_den, rem, half_den;
            mpz_inits(two_num, two_den, two_num_plus_den, rem, half_den, NULL);
            mpz_mul_ui(two_num, num, 2);
            mpz_mul_ui(two_den, den, 2);
            mpz_add(two_num_plus_den, two_num, den);
            mpz_fdiv_qr(q, rem, two_num_plus_den, two_den);
            /* Tie case: rem == 0 means the input was exactly q + 1/2; force
             * q to even. */
            if (mpz_sgn(rem) == 0 && mpz_odd_p(q)) {
                /* Round toward the nearest even by subtracting 1 when q is odd
                 * and positive (or adding 1 when q is odd and negative). The
                 * floor-based formula systematically biases away from zero on
                 * the half-step, so the adjustment is -1 for even-but-odd-q
                 * always: this brings q toward the even neighbour. */
                mpz_sub_ui(q, q, 1);
            }
            mpz_clears(two_num, two_den, two_num_plus_den, rem, half_den, NULL);
        }
        Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(q));
        mpz_clears(num, den, q, NULL);
        return out;
    }
    
    Expr *re, *im;
    if (is_complex(x, &re, &im)) {
        Expr* re_res = do_piecewise_1(re, op);
        Expr* im_res = do_piecewise_1(im, op);
        if (re_res && im_res) {
            Expr* combined = make_complex(re_res, im_res);
            return combined;
        }
        if (re_res) expr_free(re_res);
        if (im_res) expr_free(im_res);
    }

    /* Symbolic simplifications for Floor/Ceiling/Round only.
     * Any concrete numeric input has already been resolved above. */
    if (op == OP_FLOOR || op == OP_CEILING || op == OP_ROUND) {
        /* Idempotency / composition:
         *   Floor[Floor[y]]    -> Floor[y]
         *   Ceiling[Ceiling[y]]-> Ceiling[y]
         *   Round[Round[y]]    -> Round[y]
         *   Floor[Ceiling[y]]  -> Ceiling[y]
         *   Floor[Round[y]]    -> Round[y]
         *   Ceiling[Floor[y]]  -> Floor[y]
         *   Ceiling[Round[y]]  -> Round[y]
         *   Round[Floor[y]]    -> Floor[y]
         *   Round[Ceiling[y]]  -> Ceiling[y]
         * In every case the inner result is an integer, so the outer
         * rounding is a no-op and the inner expression is the answer. */
        if (classify_int_valued_head(x) >= 0) {
            return expr_copy(x);
        }

        /* Sign extraction:
         *   Floor[-y]   -> -Ceiling[y]
         *   Ceiling[-y] -> -Floor[y]
         *   Round[-y]   -> -Round[y]
         * Triggered by any superficially negative argument (Times[-c, ...],
         * Complex[neg, ...] that wasn't fully resolved above, etc.). */
        if (expr_is_superficially_negative(x)) {
            int swapped_op = (op == OP_FLOOR) ? OP_CEILING
                          : (op == OP_CEILING) ? OP_FLOOR
                          : OP_ROUND;
            Expr* neg_args[2] = { expr_new_integer(-1), expr_copy(x) };
            Expr* pos = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2));
            Expr* inner_args[1] = { pos };
            Expr* inner = expr_new_function(expr_new_symbol(op_head_name(swapped_op)), inner_args, 1);
            Expr* outer_args[2] = { expr_new_integer(-1), inner };
            return expr_new_function(expr_new_symbol(SYM_Times), outer_args, 2);
        }
    }

#ifdef USE_MPFR
    /* Exact real numeric argument that no leaf branch resolved (e.g.
     * Round[10000000 3^(2/3)], Floor[25000000000000000000 Pi]). Certify
     * the result by high-precision numeric evaluation. */
    if (op == OP_FRACPART) {
        /* FractionalPart[x] = x - IntegerPart[x], kept exact (matches
         * Mathematica: FractionalPart[10000000 3^(2/3)] stays symbolic as
         * 10000000 3^(2/3) - 20800838). */
        Expr* ip = do_piecewise_numeric_exact(x, OP_INTPART);
        if (ip) {
            Expr* neg_args[2] = { expr_new_integer(-1), ip };
            Expr* neg_ip = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
            Expr* sum_args[2] = { expr_copy(x), neg_ip };
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), sum_args, 2));
        }
        return NULL;
    }
    {
        Expr* r = do_piecewise_numeric_exact(x, op);
        if (r) return r;
    }
#endif

    /* An exact NON-REAL numeric quantity (Sqrt[2] + I Pi, Sqrt[-2]): the
     * operation acts on the real and imaginary parts, as for a Complex
     * literal above -- IntegerPart[Sqrt[2] + I Pi] is 1 + 3 I.  Re / Im
     * give the parts exactly; each must come back a certified real
     * constant, so a part they cannot split leaves the call alone. */
    if (expr_is_numeric_quantity(x) && !is_complex(x, NULL, NULL)) {
        Expr* rp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Re),
                                                   (Expr*[]){ expr_copy(x) }, 1));
        Expr* ip = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im),
                                                   (Expr*[]){ expr_copy(x) }, 1));
        int sr, si;
        Expr* out = NULL;
        if (comparisons_real_constant_sign(rp, &sr) &&
            comparisons_real_constant_sign(ip, &si) && si != 0) {
            Expr* r1 = do_piecewise_1(rp, op);
            Expr* r2 = do_piecewise_1(ip, op);
            if (r1 && r2) {
                Expr* it = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ make_complex(expr_new_integer(0), expr_new_integer(1)), r2 }, 2);
                out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                                      (Expr*[]){ r1, it }, 2));
            } else {
                if (r1) expr_free(r1);
                if (r2) expr_free(r2);
            }
        }
        expr_free(rp); expr_free(ip);
        if (out) return out;
    }

    return NULL;
}

#ifdef USE_MPFR
/*
 * do_piecewise_numeric_exact:
 *   Floor/Ceiling/Round/IntegerPart of an exact real numeric quantity the
 *   leaf branches above could not resolve. We numericalize `x` to MPFR at
 *   increasing precision and apply the operation, accepting the result only
 *   once two successive precisions agree on the integer — an interval-style
 *   certification that guards against a value sitting arbitrarily close to a
 *   rounding boundary. Returns NULL (leaving the call unevaluated, never
 *   wrong) when `x` is not a pure real number or convergence is not reached
 *   within the precision cap.
 */
static Expr* do_piecewise_numeric_exact(Expr* x, int op) {
    const long max_prec = 1L << 16;   /* ~19,700 decimal digits */
    Expr* prev = NULL;                /* previous iteration's integer result */
    for (long prec = 256; prec <= max_prec; prec *= 2) {
        NumericSpec spec;
        spec.mode = NUMERIC_MODE_MPFR;
        spec.bits = prec;
        Expr* approx = numericalize(x, spec);
        /* Must collapse to a number: a pure real, or a Complex[re, im] whose
         * parts are real numbers (Floor[Pi + I E], Ceiling[I Sqrt[2]]) --
         * the operation acts on the two parts separately, and the
         * two-precision agreement below certifies both at once. Anything
         * still symbolic means `x` is not numeric and we leave it alone. */
        Expr *are = NULL, *aim = NULL;
        bool is_real_num = approx && (approx->type == EXPR_MPFR
                        || approx->type == EXPR_REAL
                        || approx->type == EXPR_INTEGER
                        || approx->type == EXPR_BIGINT);
        bool is_cpx_num = approx && !is_real_num
                        && is_complex(approx, &are, &aim);
        if (!is_real_num && !is_cpx_num) {
            if (approx) expr_free(approx);
            break;
        }
        Expr* cur = do_piecewise_1(approx, op);   /* MPFR/real/complex -> exact */
        expr_free(approx);
        if (!cur) break;
        if (prev && expr_eq(prev, cur)) {
            expr_free(prev);
            return cur;
        }
        if (prev) expr_free(prev);
        prev = cur;
    }
    if (prev) expr_free(prev);
    return NULL;
}
#endif

static Expr* make_divide(Expr* num, Expr* den) {
    Expr* pow_args[2] = { expr_copy(den), expr_new_integer(-1) };
    Expr* inv = expr_new_function(expr_new_symbol(SYM_Power), pow_args, 2);
    Expr* times_args[2] = { expr_copy(num), inv };
    return expr_new_function(expr_new_symbol(SYM_Times), times_args, 2);
}

static Expr* do_piecewise(Expr* res, int op, const char* name, bool allow_2_args) {
    if (res->type != EXPR_FUNCTION) return NULL;
    
    if (res->data.function.arg_count == 1) {
        return do_piecewise_1(res->data.function.args[0], op);
    } else if (allow_2_args && res->data.function.arg_count == 2) {
        Expr* x = res->data.function.args[0];
        Expr* a = res->data.function.args[1];
        
        Expr* div = make_divide(x, a);
        Expr* func_args[1] = { div }; // div ownership passes to function
        Expr* func = expr_new_function(expr_new_symbol(name), func_args, 1);
        
        Expr* times_args[2] = { expr_copy(a), func };
        return expr_new_function(expr_new_symbol(SYM_Times), times_args, 2);
    }
    
    return NULL;
}

/* ====================================================================== */
/* UnitStep                                                               */
/* ====================================================================== */

/* Sign class of a single UnitStep argument. UnitStep[x] is 1 for x >= 0
 * (the value at 0 is 1) and 0 for x < 0. */
enum { USTEP_UNKNOWN = -1, USTEP_NEG = 0, USTEP_NONNEG = 1 };

/* Real sign of a concrete numeric expression: returns -1, 0 or +1, or the
 * sentinel -2 when `a` is not a pure real number (symbolic, complex with a
 * non-zero imaginary part, etc.). Mirrors builtin_sign's leaf logic but is
 * self-contained so it can also classify the results of numericalize(). */
static int ustep_real_sign(Expr* a) {
    switch (a->type) {
        case EXPR_INTEGER: return a->data.integer < 0 ? -1 : a->data.integer > 0 ? 1 : 0;
        case EXPR_BIGINT:  return mpz_sgn(a->data.bigint);
        case EXPR_REAL:    return a->data.real < 0.0 ? -1 : a->data.real > 0.0 ? 1 : 0;
#ifdef USE_MPFR
        case EXPR_MPFR:    return mpfr_zero_p(a->data.mpfr) ? 0 : mpfr_sgn(a->data.mpfr);
#endif
        default: break;
    }
    int64_t n, d;
    if (is_rational(a, &n, &d)) {
        if (n == 0) return 0;
        return ((n < 0) ^ (d < 0)) ? -1 : 1;   /* canonical d > 0, but be safe */
    }
    /* Exact GMP rational the int64 is_rational() refuses to extract. */
    if (a->type == EXPR_FUNCTION
        && a->data.function.head->type == EXPR_SYMBOL
        && a->data.function.head->data.symbol.name == SYM_Rational
        && a->data.function.arg_count == 2
        && expr_is_integer_like(a->data.function.args[0])
        && expr_is_integer_like(a->data.function.args[1])) {
        mpz_t num, den;
        expr_to_mpz(a->data.function.args[0], num);
        expr_to_mpz(a->data.function.args[1], den);
        int s = mpz_sgn(num) * mpz_sgn(den);
        mpz_clears(num, den, NULL);
        return s;
    }
    return -2;
}

/* True only for the (positive) real point at infinity. ComplexInfinity and
 * DirectedInfinity are NOT real and must not classify as non-negative. */
static bool ustep_is_pos_infinity(Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

/* Certify the sign of a real numeric quantity (Pi, Sqrt[2], 3^(2/3), ...)
 * that no leaf branch resolved, with the certified sign Positive / Negative
 * use (numeric_certified_real_sign, core.c): a rigorous ball evaluation, else
 * an MPFR-resolved order or the exact zero test.  Returns the USTEP_* class,
 * or USTEP_UNKNOWN when `x` is not a real number or its sign is not proven:
 * we never guess.  Accepting a sign once two MPFR precisions agreed took the
 * rounding noise of an exact zero for a sign -- UnitStep[Sqrt[5 + 2 Sqrt[6]]
 * - Sqrt[2] - Sqrt[3]] was 0 (UnitStep#1 of the 2026-11 audit); the exact
 * zero now classifies NONNEG (UnitStep[0] = 1). */
static int ustep_certify(Expr* x) {
    int s;
    if (numeric_certified_real_sign(x, &s) != 1) return USTEP_UNKNOWN;
    return s < 0 ? USTEP_NEG : USTEP_NONNEG;
}

/* Classify one UnitStep argument as NEG (< 0), NONNEG (>= 0) or UNKNOWN. */
static int ustep_class(Expr* x) {
    if (ustep_is_pos_infinity(x)) return USTEP_NONNEG;
    if (is_minus_infinity(x))     return USTEP_NEG;

    int s = ustep_real_sign(x);
    if (s != -2) return s < 0 ? USTEP_NEG : USTEP_NONNEG;   /* s == 0 -> NONNEG */

    /* A genuine complex value (non-zero imaginary part) is not real, so
     * UnitStep has no defined value -- leave it unknown. */
    Expr *re, *im;
    if (is_complex(x, &re, &im)) {
        (void)re;
        if (ustep_real_sign(im) != 0) return USTEP_UNKNOWN;
        /* Imaginary part is exactly zero -> classify by the real part. */
        int rs = ustep_real_sign(re);
        if (rs != -2) return rs < 0 ? USTEP_NEG : USTEP_NONNEG;
    }

    /* Exact symbolic real (Pi, Sqrt[2], ...): certify numerically. */
    return ustep_certify(x);
}

/*
 * UnitStep[x1, ..., xn]:
 *   - UnitStep[]                 -> 1.
 *   - any argument < 0           -> 0.
 *   - all arguments >= 0         -> 1.
 *   - otherwise drop the proven-non-negative arguments (they contribute a
 *     factor of 1) and leave UnitStep over the unresolved ones; if nothing
 *     can be dropped the call is returned unevaluated (NULL).
 * The result is always exact (an integer 0 or 1) when fully determined.
 */
Expr* builtin_unitstep(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n == 0) return expr_new_integer(1);          /* UnitStep[] is 1 */

    Expr** args = res->data.function.args;
    int* cls = malloc(sizeof(int) * n);
    if (!cls) return NULL;

    for (size_t i = 0; i < n; i++) {
        cls[i] = ustep_class(args[i]);
        if (cls[i] == USTEP_NEG) {                   /* one negative -> 0 */
            free(cls);
            return expr_new_integer(0);
        }
    }

    /* No argument is negative. Drop the proven-non-negative ones. */
    size_t keep = 0;
    bool any_dropped = false;
    for (size_t i = 0; i < n; i++) {
        if (cls[i] == USTEP_NONNEG) any_dropped = true;
        else                        keep++;
    }
    if (keep == 0) { free(cls); return expr_new_integer(1); }  /* all >= 0 */
    if (!any_dropped) { free(cls); return NULL; }              /* nothing resolved */

    /* Some args resolved, some unknown: return UnitStep over the remainder. */
    Expr** new_args = malloc(sizeof(Expr*) * keep);
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        if (cls[i] != USTEP_NONNEG) new_args[k++] = expr_copy(args[i]);
    }
    free(cls);
    Expr* out = expr_new_function(expr_new_symbol(SYM_UnitStep), new_args, keep);
    free(new_args);
    return out;
}

/*
 * Ramp[x] -- the positive part, max(x, 0). This is the standard spelling of a
 * rectified linear unit, and until it existed the only way to write one here
 * was `x UnitStep[x]`: two passes over the data, and a mixed Real/Integer
 * product.
 *
 * The zero returned for a negative argument carries the ARGUMENT's exactness,
 * which is what makes a uniform buffer answer legal: Ramp[-1.] is 0. and
 * Ramp[-3] is the exact 0, so a Real vector maps to a Real vector and an
 * integer vector to an integer one. (Clip does not have this property -- an
 * exact bound beside Real data answers with mixed heads -- which is why Clip
 * needs a gate on its bounds and Ramp needs none.)
 *
 * A genuine complex argument, or one whose sign cannot be decided, is left
 * unevaluated; ustep_class already draws both of those lines.
 */
Expr* builtin_ramp(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1) return NULL;

    Expr* x = res->data.function.args[0];
    int cls = ustep_class(x);
    if (cls == USTEP_UNKNOWN) return NULL;
    if (cls == USTEP_NONNEG) return expr_copy(x);

    /* Negative: zero, at the argument's own precision. */
    if (x->type == EXPR_REAL) return expr_new_real(0.0);
#ifdef USE_MPFR
    if (x->type == EXPR_MPFR) return expr_new_mpfr_bits(mpfr_get_prec(x->data.mpfr));
#endif
    return expr_new_integer(0);
}

/*
 * UnitBox[x] -- the rectangular pulse: 1 for -1/2 <= x <= 1/2, 0 otherwise.
 * Reuses ustep_class() twice on the shifted arguments x + 1/2 and 1/2 - x
 * (each a UnitStep-shaped one-sided test) rather than adding a new
 * classifier: x is in range iff neither shifted argument is negative. The
 * boundary is closed at both ends, matching UnitStep[0] = 1.
 *
 * UnitBox does NOT thread over an Interval argument: the interval machinery
 * (interval_apply_function / the general derivative-sign certifier in
 * interval.c) only encloses monotone functions, and UnitBox (a two-sided box)
 * isn't one, so it stays symbolic. UnitStep, Ramp, Round and IntegerPart DO
 * thread now -- each is non-decreasing, so endpoint threading is a rigorous
 * enclosure -- via bespoke rows in interval_apply_function reached through the
 * evaluator's Interval hook.
 *
 * Accepted cost: two expression allocations plus two evaluate() calls per
 * element (UnitBox is Listable), where Ramp's model does neither -- traded
 * for reusing ustep_class's certification logic instead of duplicating it.
 * Unmeasured and deliberately deferred, same as the missing pack.c AWARE
 * entry below; revisit only if a packed/large-list UnitBox workload appears.
 *
 * The result is always the exact integer 0 or 1 when determined; a
 * non-real argument, or one whose sign can't be certified on either side,
 * is left unevaluated.
 */
/* A kernel declined this call over a buffer (three or more factors, or a jump
 * point): the head is Listable, so answer on the elements.  A factor test on
 * the buffer itself would read it as one number.  NULL: no buffer argument. */
static Expr* product_over_buffer(const Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    for (size_t i = 0; i < res->data.function.arg_count; i++)
        if (is_ndarray(res->data.function.args[i]))
            return ndstruct_delist_repack(res, res->data.function.args[i]);
    return NULL;
}

static Expr* product_of_factors(Expr* res, Expr* (*factor)(Expr*));
/* One factor of UnitBox: 1 inside the closed box [-1/2, 1/2], 0 outside, NULL
 * when undecided.  A machine Real goes to unitbox_machine_r. */
static Expr* unitbox_factor(Expr* x);

/* The closed box on machine numbers (the ND kernels' arms and the scalar fold):
 * an exact Integer 0/1; NaN declines.  Two arguments: the product. */
bool unitbox_machine_r(double x, int64_t* out) {
    if (isnan(x)) return false;
    *out = (x >= -0.5 && x <= 0.5) ? 1 : 0;           /* UnitBox[1/2] = 1 */
    return true;
}
bool unitbox_machine_i(int64_t x, int64_t* out) { *out = (x == 0) ? 1 : 0; return true; }
bool unitbox2_machine_r(double x, double y, int64_t* out) {
    int64_t a, b;
    if (!unitbox_machine_r(x, &a) || !unitbox_machine_r(y, &b)) return false;
    *out = a * b;
    return true;
}
bool unitbox2_machine_i(int64_t x, int64_t y, int64_t* out) {
    *out = (x == 0 && y == 0) ? 1 : 0;
    return true;
}

/* UnitBox[x1, ..., xn] = UnitBox[x1] ... UnitBox[xn], the multidimensional box
 * (UnitTriangle's product form): a machine-real call folds unitbox_machine_r,
 * which is what the binary kernel computes; otherwise a zero factor decides
 * and every factor must be known.  UnitBox[] stays unevaluated. */
Expr* builtin_unitbox(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    Expr* over = product_over_buffer(res);
    if (over) return over;
    size_t n = res->data.function.arg_count;
    if (n == 0) return NULL;
    if (n == 1) return unitbox_factor(res->data.function.args[0]);
    SFMachineArgs ma;
    if (sf_machine_scalar_args(res, &ma) && !ma.any_complex) {
        int64_t v;
        bool all = true;
        for (int i = 0; i < ma.n; i++) {
            if (!unitbox_machine_r(ma.re[i], &v)) { all = false; continue; }
            if (v == 0) return expr_new_integer(0);
        }
        if (all) return expr_new_integer(1);
    }
    return product_of_factors(res, unitbox_factor);
}

static Expr* unitbox_factor(Expr* x) {

    Expr* half_args[2] = { expr_new_integer(1), expr_new_integer(2) };
    Expr* half = expr_new_function(expr_new_symbol(SYM_Rational), half_args, 2);

    Expr* lower_args[2] = { expr_copy(x), expr_copy(half) };
    Expr* lower = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), lower_args, 2));
    int lower_cls = ustep_class(lower);
    expr_free(lower);

    if (lower_cls == USTEP_NEG) { expr_free(half); return expr_new_integer(0); }

    Expr* neg_x_args[2] = { expr_new_integer(-1), expr_copy(x) };
    Expr* neg_x = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), neg_x_args, 2));
    Expr* upper_args[2] = { neg_x, half };
    Expr* upper = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), upper_args, 2));
    int upper_cls = ustep_class(upper);
    expr_free(upper);

    if (upper_cls == USTEP_NEG) return expr_new_integer(0);
    if (lower_cls == USTEP_NONNEG && upper_cls == USTEP_NONNEG) return expr_new_integer(1);
    return NULL;
}

/* ====================================================================== */
/* UnitTriangle / HeavisideLambda / HeavisidePi                           */
/* ====================================================================== */

/* The machine helpers (declared in piecewise.h): the kernels the packed /
 * NDArray surfaces run (src/ndkernels.c) and what the scalar builtins call for
 * a machine Real, so a scalar, a List, a packed List and an NDArray agree bit
 * for bit.  NaN declines. */
bool unittriangle_machine_r(double x, double* out) {
    if (isnan(x)) return false;
    double v = 1.0 - fabs(x);
    *out = v > 0.0 ? v : 0.0;
    return true;
}
/* The open box: 1 inside |x| < 1/2, 0 outside; the two jump points are where
 * the distribution has no value, so |x| == 1/2 declines (the call is left
 * unevaluated, as for the exact 1/2). */
bool heavisidepi_machine_r(double x, int64_t* out) {
    if (isnan(x)) return false;
    double ax = fabs(x);
    if (ax == 0.5) return false;
    *out = ax < 0.5 ? 1 : 0;
    return true;
}
bool heavisidepi_machine_i(int64_t x, int64_t* out) {
    *out = (x == 0) ? 1 : 0;
    return true;
}

/* The two-argument forms H[x, y] = H[x] H[y], for the packed / NDArray binary
 * kernels (src/ndkernels.c) and Compile[]; the scalar builtins fold the same
 * one-argument helpers over a machine call (machine_product below), so every
 * surface agrees bit for bit. */
bool unittriangle2_machine_r(double x, double y, double* out) {
    double a, b;
    if (!unittriangle_machine_r(x, &a) || !unittriangle_machine_r(y, &b)) return false;
    *out = a * b;
    return true;
}
/* A factor at a jump point has no value, but a zero factor still decides the
 * product: HeavisidePi[0.5, 2.] is 0. */
bool heavisidepi2_machine_r(double x, double y, int64_t* out) {
    int64_t a, b;
    bool oa = heavisidepi_machine_r(x, &a), ob = heavisidepi_machine_r(y, &b);
    if (oa && ob) { *out = a * b; return true; }
    if ((oa && a == 0) || (ob && b == 0)) { *out = 0; return true; }
    return false;
}
bool heavisidepi2_machine_i(int64_t x, int64_t y, int64_t* out) {
    *out = (x == 0 && y == 0) ? 1 : 0;
    return true;
}
/* HeavisideTheta (src/internal/distributions.m holds its symbolic rules): 1 for
 * x > 0, 0 for x < 0, and NO value at 0 (0., -0. and the exact 0 alike): the
 * helper declines there, as heavisidepi_machine_r does at +-1/2, so the buffer
 * goes to the List path and Compile[] (KERN_RI / KERN2_RI / KERN2_II) back to
 * the interpreter, which leaves that call unevaluated.  NaN declines.  The
 * multivariate H[x, y]: 0 when either is negative (a zero factor decides the
 * product even when the other sits on the jump), 1 when both are positive,
 * no value otherwise. */
bool heavisidetheta_machine_r(double x, int64_t* out) {
    if (isnan(x) || x == 0.0) return false;
    *out = x > 0.0 ? 1 : 0;
    return true;
}
bool heavisidetheta_machine_i(int64_t x, int64_t* out) {
    if (x == 0) return false;
    *out = x > 0 ? 1 : 0;
    return true;
}
bool heavisidetheta2_machine_r(double x, double y, int64_t* out) {
    if (isnan(x) || isnan(y)) return false;
    if (x < 0.0 || y < 0.0) { *out = 0; return true; }
    if (x == 0.0 || y == 0.0) return false;
    *out = 1;
    return true;
}
bool heavisidetheta2_machine_i(int64_t x, int64_t y, int64_t* out) {
    if (x < 0 || y < 0) { *out = 0; return true; }
    if (x == 0 || y == 0) return false;
    *out = 1;
    return true;
}

/* A machine-real call (every argument a machine Real or an exact number, at
 * least one Real; none complex) folds the one-argument helper over the
 * arguments in double, which is exactly what the binary kernels compute.  NULL
 * when the call is not machine-real, or (HeavisidePi) a factor sits on a jump
 * and no other factor is zero. */
static Expr* machine_product(Expr* res, bool narrowing) {
    SFMachineArgs ma;
    if (!sf_machine_scalar_args(res, &ma) || ma.any_complex) return NULL;
    if (!narrowing) {
        double acc = 1.0, v;
        for (int i = 0; i < ma.n; i++) {
            if (!unittriangle_machine_r(ma.re[i], &v)) return NULL;
            acc = i == 0 ? v : acc * v;
        }
        return expr_new_real(acc);
    }
    int64_t v;
    bool undecided = false;
    for (int i = 0; i < ma.n; i++) {
        if (!heavisidepi_machine_r(ma.re[i], &v)) { undecided = true; continue; }
        if (v == 0) return expr_new_integer(0);
    }
    return undecided ? NULL : expr_new_integer(1);
}

/* One factor of UnitTriangle: Ramp[1 - Abs[x]] for a real x whose sign
 * ustep_class can decide (a complex or undecidable x is left alone).  Owned
 * value, or NULL. */
static Expr* unittriangle_factor(Expr* x) {
    if (x->type == EXPR_REAL) {
        double v;
        return unittriangle_machine_r(x->data.real, &v) ? expr_new_real(v) : NULL;
    }
    if (ustep_class(x) == USTEP_UNKNOWN) return NULL;          /* not a decided real */
    Expr* abs_args[1] = { expr_copy(x) };
    Expr* neg_args[2] = { expr_new_integer(-1),
                          expr_new_function(expr_new_symbol(SYM_Abs), abs_args, 1) };
    Expr* d_args[2] = { expr_new_integer(1),
                        expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2) };
    Expr* r_args[1] = { expr_new_function(expr_new_symbol(SYM_Plus), d_args, 2) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_Ramp), r_args, 1);
    Expr* v = evaluate(call);
    expr_free(call);
    if (v && v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
        v->data.function.head->data.symbol.name == SYM_Ramp) {
        expr_free(v);
        return NULL;
    }
    return v;
}

/* One factor of HeavisidePi: 1 when |x| < 1/2, 0 when |x| > 1/2, NULL at the
 * jump points or when the sign of x +- 1/2 cannot be decided. */
static Expr* heavisidepi_factor(Expr* x) {
    if (x->type == EXPR_REAL) {
        int64_t v;
        return heavisidepi_machine_r(x->data.real, &v) ? expr_new_integer(v) : NULL;
    }
    Expr* half_args[2] = { expr_new_integer(1), expr_new_integer(2) };
    Expr* half = expr_new_function(expr_new_symbol(SYM_Rational), half_args, 2);
    /* lower = x + 1/2, upper = 1/2 - x; and their negatives for strictness */
    Expr* la[2] = { expr_copy(x), expr_copy(half) };
    Expr* lower = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), la, 2));
    Expr* nx[2] = { expr_new_integer(-1), expr_copy(x) };
    Expr* ua[2] = { expr_new_function(expr_new_symbol(SYM_Times), nx, 2), half };
    Expr* upper = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ua, 2));
    Expr* out = NULL;
    int lc = lower ? ustep_class(lower) : USTEP_UNKNOWN;
    int uc = upper ? ustep_class(upper) : USTEP_UNKNOWN;
    if (lc == USTEP_NEG || uc == USTEP_NEG) {
        out = expr_new_integer(0);
    } else if (lc == USTEP_NONNEG && uc == USTEP_NONNEG) {
        /* both >= 0: inside iff neither is 0, i.e. both negatives are < 0 */
        Expr* nl[2] = { expr_new_integer(-1), expr_copy(lower) };
        Expr* nu[2] = { expr_new_integer(-1), expr_copy(upper) };
        Expr* ml = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), nl, 2));
        Expr* mu = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), nu, 2));
        if (ml && mu && ustep_class(ml) == USTEP_NEG && ustep_class(mu) == USTEP_NEG)
            out = expr_new_integer(1);
        if (ml) expr_free(ml);
        if (mu) expr_free(mu);
    }
    if (lower) expr_free(lower);
    if (upper) expr_free(upper);
    return out;
}

static bool is_zero_number(const Expr* e) {
    return (e->type == EXPR_INTEGER && e->data.integer == 0) ||
           (e->type == EXPR_REAL && e->data.real == 0.0);
}

/* H[x1, ..., xn] = H[x1] ... H[xn]: a zero factor decides the product (0 at
 * the zero's own exactness); otherwise every factor must be known. */
static Expr* product_of_factors(Expr* res, Expr* (*factor)(Expr*)) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n == 0) return NULL;
    Expr** v = calloc(n, sizeof(Expr*));
    bool all = true;
    Expr* zero = NULL;
    for (size_t i = 0; i < n && !zero; i++) {
        v[i] = factor(res->data.function.args[i]);
        if (!v[i]) all = false;
        else if (is_zero_number(v[i])) { zero = v[i]; v[i] = NULL; }
    }
    Expr* out = NULL;
    if (zero) out = zero;
    else if (all) {
        if (n == 1) { out = v[0]; v[0] = NULL; }
        else {
            Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), v, n);
            for (size_t i = 0; i < n; i++) v[i] = NULL;   /* adopted */
            out = evaluate(prod);
            expr_free(prod);
        }
    }
    for (size_t i = 0; i < n; i++) if (v[i]) expr_free(v[i]);
    free(v);
    return out;
}

/*
 * UnitTriangle[x] -- the triangle pulse Max[0, 1 - Abs[x]]: 1 at 0, falling
 * linearly to 0 at x = +-1 and 0 outside.  HeavisideLambda[x] is the same
 * function (the distribution is continuous, so it has a value everywhere).
 * The value carries the argument's exactness (UnitTriangle[1/2] is 1/2,
 * UnitTriangle[0.25] is 0.75, UnitTriangle[2.] is 0.); a non-real or
 * undecidable argument is left unevaluated.  The multi-argument forms are the
 * products of the one-argument ones.
 */
Expr* builtin_unittriangle(Expr* res) {
    Expr* over = product_over_buffer(res);
    if (over) return over;
    Expr* m = machine_product(res, false);
    return m ? m : product_of_factors(res, unittriangle_factor);
}
Expr* builtin_heavisidelambda(Expr* res) { return builtin_unittriangle(res); }

/*
 * HeavisidePi[x] -- the open rectangular pulse: 1 for |x| < 1/2, 0 for
 * |x| > 1/2, and no value at the jump points x = +-1/2 (left unevaluated, for
 * an exact 1/2 and a machine 0.5 alike; UnitBox is the closed box that is 1
 * there).  Always the exact Integer 0 or 1; multi-argument forms are products.
 */
Expr* builtin_heavisidepi(Expr* res) {
    Expr* over = product_over_buffer(res);
    if (over) return over;
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count > 0) {
        Expr* m = machine_product(res, true);
        if (m) return m;
    }
    return product_of_factors(res, heavisidepi_factor);
}

/* Floor / Ceiling thread through intervals (monotone non-decreasing). */
static Expr* piecewise_interval(Expr* res, const char* name) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1 &&
        is_interval(res->data.function.args[0]))
        return interval_apply_function(name, res->data.function.args[0]);
    return NULL;
}
Expr* builtin_floor(Expr* res) {
    Expr* iv = piecewise_interval(res, "Floor"); if (iv) return iv;
    return do_piecewise(res, OP_FLOOR, "Floor", true);
}
Expr* builtin_ceiling(Expr* res) {
    Expr* iv = piecewise_interval(res, "Ceiling"); if (iv) return iv;
    return do_piecewise(res, OP_CEILING, "Ceiling", true);
}
Expr* builtin_round(Expr* res) { return do_piecewise(res, OP_ROUND, "Round", true); }
Expr* builtin_integerpart(Expr* res) { return do_piecewise(res, OP_INTPART, "IntegerPart", false); }
Expr* builtin_fractionalpart(Expr* res) { return do_piecewise(res, OP_FRACPART, "FractionalPart", false); }


/* ====================================================================== */
/* Unitize                                                                */
/* ====================================================================== */

/* The machine helpers (declared in piecewise.h). These are the kernels the
 * packed / NDArray surfaces run (src/ndkernels.c registers them directly) and
 * what the scalar builtin below calls for machine arguments, so a machine
 * scalar, an unpacked List, a packed List and an NDArray agree bit for bit. */
bool unitize_machine_r(double x, int64_t* out) {
    if (isnan(x)) return false;
    *out = (x != 0.0) ? 1 : 0;                      /* -0. == 0. -> 0 */
    return true;
}
bool unitize_machine_i(int64_t x, int64_t* out) {
    *out = (x != 0) ? 1 : 0;
    return true;
}
bool unitize_machine_tol_r(double x, double dx, int64_t* out) {
    if (isnan(x) || !(dx > 0.0) || isinf(dx)) return false;
    *out = (fabs(x) >= dx) ? 1 : 0;                 /* 0 iff |x| < dx */
    return true;
}
bool unitize_machine_tol_i(int64_t x, int64_t dx, int64_t* out) {
    if (dx <= 0) return false;
    *out = (x >= dx || x <= -dx) ? 1 : 0;           /* no Abs: INT64_MIN safe */
    return true;
}

/* An infinite quantity -- Infinity, -Infinity, ComplexInfinity or any
 * DirectedInfinity[...] -- is a non-zero of unbounded magnitude. */
static bool unitize_is_infinite(Expr* e) {
    if (is_infinity(e) || is_minus_infinity(e)) return true;
    return e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_DirectedInfinity;
}

/* Zero class of a single Unitize argument: 1 = zero, 0 = non-zero,
 * -1 = cannot decide (symbolic, Indeterminate, NaN, or a numeric quantity the
 * zero test leaves unknown). */
static int unitize_zero_class(Expr* x) {
    if (x->type == EXPR_SYMBOL && x->data.symbol.name == SYM_Indeterminate) return -1;
    if (unitize_is_infinite(x)) return 0;
    if (x->type == EXPR_REAL && isnan(x->data.real)) return -1;
#ifdef USE_MPFR
    if (x->type == EXPR_MPFR && mpfr_nan_p(x->data.mpfr)) return -1;
#endif
    int s = ustep_real_sign(x);                     /* real number leaves */
    if (s != -2) return s == 0 ? 1 : 0;
    Expr *re, *im;
    if (is_complex(x, &re, &im)) {
        int zr = unitize_zero_class(re), zi = unitize_zero_class(im);
        if (zr == 0 || zi == 0) return 0;           /* either part non-zero */
        if (zr == 1 && zi == 1) return 1;
        return -1;
    }
    /* A closed-form numeric quantity (Pi, Sqrt[2] + Sqrt[3] - ..., ...): the
     * same exact-or-numerically-certified zero test Equal uses on numeric
     * constants. An undecided test leaves the call unevaluated. */
    if (expr_is_numeric_quantity(x)) {
        ZeroTestResult zt = zero_test_decide(x);
        if (zt == ZERO_TEST_TRUE)  return 1;
        if (zt == ZERO_TEST_FALSE) return 0;
    }
    return -1;
}

/* Is `e` a machine number the shared helpers take directly? */
static bool unitize_is_machine(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_REAL;
}
static double unitize_as_double(const Expr* e) {
    return e->type == EXPR_INTEGER ? (double)e->data.integer : e->data.real;
}

/* Classify the threshold of Unitize[x, dx]: 1 = certified positive real,
 * 0 = not positive (Unitize::post has been issued), -1 = undecided or not a
 * finite real (symbolic, Infinity, complex) -- left unevaluated silently. */
static int unitize_threshold_class(Expr* dx) {
    if (dx->type == EXPR_REAL && isnan(dx->data.real)) return -1;
    int s = ustep_real_sign(dx);
    if (s == -2) {
        if (unitize_is_infinite(dx)) return -1;
        if (!expr_is_numeric_quantity(dx)) return -1;
        Expr *re, *im;
        if (is_complex(dx, &re, &im)) return -1;
        int c = ustep_class(dx);                    /* certified exact sign */
        if (c == USTEP_UNKNOWN) return -1;
        s = (c == USTEP_NEG) ? -1 : 1;
    }
    if (s > 0) return 1;
    char* shown = expr_to_string(dx);
    mth_message("Unitize", "post", "The threshold %s should be positive.",
                shown ? shown : "");
    free(shown);
    return 0;
}

/*
 * Unitize[x]     -> 0 if x is zero, 1 if x is any other number.
 * Unitize[x, dx] -> 0 if Abs[x] < dx, else 1 (dx a positive real).
 *
 * The answer is always the exact Integer 0 or 1, whatever the argument's
 * precision: Unitize[{1., 0.}] is {1, 0}. Machine Integer / Real arguments go
 * straight to the shared helpers above (the same ones the packed and NDArray
 * kernels run). Exact and arbitrary-precision numbers are decided exactly; a
 * closed-form numeric quantity through zero_test_decide (one argument) or
 * the certified sign of Abs[x] - dx (two arguments). Anything undecidable --
 * a symbol, Indeterminate, a threshold that is not a finite positive real --
 * is left unevaluated; a non-positive numeric threshold issues
 * Unitize::post first.
 */
Expr* builtin_unitize(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n < 1 || n > 2) return builtin_arg_error("Unitize", n, 1, 2);
    Expr* x = res->data.function.args[0];
    int64_t r;

    if (n == 1) {
        if (x->type == EXPR_INTEGER) {
            unitize_machine_i(x->data.integer, &r);
            return expr_new_integer(r);
        }
        if (x->type == EXPR_REAL) {
            if (!unitize_machine_r(x->data.real, &r)) return NULL;
            return expr_new_integer(r);
        }
        int z = unitize_zero_class(x);
        if (z < 0) return NULL;
        return expr_new_integer(z ? 0 : 1);
    }

    Expr* dx = res->data.function.args[1];
    if (unitize_threshold_class(dx) != 1) return NULL;

    /* Machine fast path: the shared helpers, exact int64 when both are
     * Integers, double otherwise (as the packed float64 arm reads them). */
    if (unitize_is_machine(x) && unitize_is_machine(dx)) {
        bool ok = (x->type == EXPR_INTEGER && dx->type == EXPR_INTEGER)
            ? unitize_machine_tol_i(x->data.integer, dx->data.integer, &r)
            : unitize_machine_tol_r(unitize_as_double(x), unitize_as_double(dx), &r);
        return ok ? expr_new_integer(r) : NULL;
    }

    if (x->type == EXPR_SYMBOL && x->data.symbol.name == SYM_Indeterminate) return NULL;
    if (unitize_is_infinite(x)) return expr_new_integer(1);   /* finite dx */
    if (!expr_is_numeric_quantity(x)) return NULL;

    /* General numeric case: the certified sign of Abs[x] - dx. Exact operands
     * stay exact (Unitize[-3, 3] is 1, Unitize[Pi, 4] is 0); a difference the
     * sign certification cannot separate from 0 is resolved by the zero test,
     * where a zero means Abs[x] == dx, i.e. 1. */
    Expr* abs_args[1] = { expr_copy(x) };
    Expr* neg_args[2] = { expr_new_integer(-1), expr_copy(dx) };
    Expr* diff_args[2] = {
        expr_new_function(expr_new_symbol(SYM_Abs), abs_args, 1),
        expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_Plus), diff_args, 2);
    Expr* d = evaluate(call);
    expr_free(call);
    int cls = ustep_class(d);
    if (cls == USTEP_UNKNOWN && expr_is_numeric_quantity(d)
        && zero_test_decide(d) == ZERO_TEST_TRUE)
        cls = USTEP_NONNEG;
    expr_free(d);
    if (cls == USTEP_NEG)    return expr_new_integer(0);
    if (cls == USTEP_NONNEG) return expr_new_integer(1);
    return NULL;
}
