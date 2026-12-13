#include "infinity_rules.h"   /* infinity_direction */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <complex.h>
#include "logexp.h"
#include "mth_machine_elem.h"   /* the one machine elementary function (scalar/ND/VM) */
#include "symtab.h"
#include "eval.h"
#include "arithmetic.h"
#include "interval.h"
#include "complex.h"
#include "numeric.h"
#include "numeric_complex.h"
#include "sym_names.h"
#include "common.h"
#include "mth_machine_log.h"

/*
 * logexp_init:
 * Initializes the logarithmic and exponential built-in functions in Mathilda.
 * Adds the 'Log' and 'Exp' C functions to the symbol table and protects the constant 'E'.
 */
void logexp_init(void) {
    symtab_add_builtin("Log", builtin_log);
    symtab_add_builtin("Exp", builtin_exp);
    symtab_add_builtin(SYM_Log10, builtin_log10);
    symtab_add_builtin(SYM_Log2, builtin_log2);
    symtab_get_def("E")->attributes |= ATTR_PROTECTED;
}

/*
 * get_approx:
 * Attempts to extract a numeric approximation (double complex) from a given expression.
 * Handles EXPR_REAL, EXPR_INTEGER, Rational[n, d], and Complex[re, im] formats.
 * Returns true if a valid numeric approximation could be extracted, storing it in *out.
 */
static bool get_approx(Expr* e, double complex* out, bool* is_inexact) {
    if (is_inexact) *is_inexact = true;
    if (e->type == EXPR_REAL) {
        *out = mth_cmplx(e->data.real, 0.0);   /* keeps -0. (G7) */
        return true;
    }
    
    Expr* re; Expr* im;
    // Check if the expression is a complex number representation
    if (is_complex(e, &re, &im)) {
        bool has_real = false;
        double r = 0.0, i = 0.0;
        int64_t n, d;
        
        // Extract real part
        if (re->type == EXPR_REAL) { r = re->data.real; has_real = true; }
        else if (re->type == EXPR_INTEGER) r = (double)re->data.integer;
        else if (is_rational(re, &n, &d)) r = (double)n / d;
        else return false;
        
        // Extract imaginary part
        if (im->type == EXPR_REAL) { i = im->data.real; has_real = true; }
        else if (im->type == EXPR_INTEGER) i = (double)im->data.integer;
        else if (is_rational(im, &n, &d)) i = (double)n / d;
        else return false;
        
        if (has_real) {
            *out = mth_cmplx(r, i);
            return true;
        }
    }
    return false;
}

/*
 * is_infinity:
 * Checks if the given expression represents the symbol 'Infinity'.
 */
static bool is_infinity(Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

/*
 * is_minus_infinity:
 * Checks if the given expression represents '-Infinity',
 * which is represented internally as Times[-1, Infinity].
 */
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

/*
 * make_minus_infinity:
 * Constructs and returns a new expression representing '-Infinity'.
 */
static Expr* make_minus_infinity() {
    Expr* args[2] = { expr_new_integer(-1), expr_new_symbol(SYM_Infinity) };
    return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
}

/* True when e is a concrete real numeric value (int, bigint, rational, real).
 * Used to guard Log[E^k] -> k and Log[b, b^k] -> k: on the principal branch
 * these identities hold for any real k, but for complex k the result can
 * differ from k by 2 pi i / Log[b]. Restricting k to real numerics keeps us
 * safe without a full assumption system. */
static bool is_real_numeric_expr(Expr* e) {
    if (e->type == EXPR_INTEGER) return true;
    if (e->type == EXPR_BIGINT)  return true;
    if (e->type == EXPR_REAL)    return true;
    int64_t n, d;
    if (is_rational(e, &n, &d)) return true;
    return false;
}

static bool is_power_call(Expr* e);

/* True when e is an exact numeric quantity (Pi, E, Sqrt[2] Pi, E^E, ...)
 * whose imaginary part evaluates to exactly 0: then Log[E^e] = e on the
 * principal branch (Log[E^E] = E, Log[E^Pi] = Pi), like a real number. Im of
 * an exact constant expression is decided symbolically, not by sampling. */
static bool is_exact_real_constant(Expr* e) {
    if (e->type != EXPR_SYMBOL && e->type != EXPR_FUNCTION) return false;
    if (!expr_is_numeric_quantity(e) || arg_is_inexact(e)) return false;
    Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im),
                                               (Expr*[]){ expr_copy(e) }, 1));
    bool real = im && im->type == EXPR_INTEGER && im->data.integer == 0;
    if (im) expr_free(im);
    return real;
}

/* True when e is a positive constant factor of the kind a negative real
 * argument of Log is built from: a positive rational, E, Pi, the positive
 * named constants, or a positive rational power of one of them
 * (Sqrt[2], Pi^(1/3), E^2). Structural, so nothing is sampled. */
static bool is_positive_constant_factor(Expr* e) {
    int64_t n, d;
    if (e->type == EXPR_INTEGER) return e->data.integer > 0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) > 0;
    if (is_rational(e, &n, &d))  return n > 0;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        return s == SYM_E || s == SYM_Pi || s == SYM_EulerGamma || s == SYM_Catalan ||
               s == SYM_GoldenRatio || s == SYM_Glaisher || s == SYM_Khinchin ||
               s == SYM_Degree;
    }
    if (is_power_call(e)) {
        Expr* ex = e->data.function.args[1];
        return is_positive_constant_factor(e->data.function.args[0]) &&
               (ex->type == EXPR_INTEGER || is_rational(ex, &n, &d));
    }
    return false;
}

/* True when e is known to be strictly positive: a positive numeric value or
 * a symbol whose value is intrinsically positive (E, Pi). Used to guard
 * Log[b, b^k] -> k so we don't cross a branch cut. */
static bool is_positive_known(Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer > 0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) > 0;
    if (e->type == EXPR_REAL)    return e->data.real > 0.0;
    int64_t n, d;
    if (is_rational(e, &n, &d)) return n > 0;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        if (s == SYM_E)  return true;
        if (s == SYM_Pi) return true;
    }
    return false;
}

/* True when e has the shape Power[_, _] (a two-argument Power call). */
static bool is_power_call(Expr* e) {
    return e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Power &&
           e->data.function.arg_count == 2;
}

/* Numerator and denominator of an exact rational (Integer, BigInt or
 * Rational[n, d] with integer-like parts) into n, d (d > 0). */
static bool exact_rational_parts(const Expr* e, mpz_t n, mpz_t d) {
    if (expr_is_integer_like(e)) {
        expr_set_mpz(e, n);
        mpz_set_ui(d, 1);
        return true;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2
        && expr_is_integer_like(e->data.function.args[0])
        && expr_is_integer_like(e->data.function.args[1])) {
        expr_set_mpz(e->data.function.args[0], n);
        expr_set_mpz(e->data.function.args[1], d);
        return mpz_sgn(d) > 0;
    }
    return false;
}

/* Reduce the positive rational n/d (in place) to its primitive root: the
 * rational rho, not itself a perfect power, with n/d = rho^m. Returns m. Only
 * prime root orders need trying -- a composite one is a sequence of primes --
 * and none beyond the bit length of the larger part. */
static unsigned long primitive_rational_root(mpz_t n, mpz_t d) {
    unsigned long m = 1;
    mpz_t rn, rd;
    mpz_inits(rn, rd, NULL);
    bool again = true;
    while (again) {
        again = false;
        if (!mpz_perfect_power_p(n) || !mpz_perfect_power_p(d)) break;
        size_t bits = mpz_sizeinbase(mpz_cmp(n, d) > 0 ? n : d, 2);
        for (unsigned long p = 2; p <= bits; p++) {
            bool prime = true;
            for (unsigned long q = 2; q * q <= p; q++) if (p % q == 0) { prime = false; break; }
            if (!prime) continue;
            if (mpz_root(rn, n, p) && mpz_root(rd, d, p)) {
                mpz_set(n, rn); mpz_set(d, rd);
                m *= p;
                again = true;
                break;
            }
        }
    }
    mpz_clears(rn, rd, NULL);
    return m;
}

/* Log[b, z] for exact positive rationals b != 1 and z that are integer powers
 * of one common rational: b = rho^m and z = rho^(+-k), giving +-k/m. NULL when
 * they are not (Log[2, 3]) or either is not a positive exact rational. */
static Expr* log_exact_rational_power(const Expr* b, const Expr* z) {
    mpz_t bn, bd, zn, zd;
    mpz_inits(bn, bd, zn, zd, NULL);
    Expr* out = NULL;
    if (exact_rational_parts(b, bn, bd) && exact_rational_parts(z, zn, zd)
        && mpz_sgn(bn) > 0 && mpz_sgn(zn) > 0 && mpz_cmp(bn, bd) != 0) {
        if (mpz_cmp(zn, zd) == 0) {
            out = expr_new_integer(0);                 /* Log[b, 1] = 0 */
        } else {
            unsigned long mb = primitive_rational_root(bn, bd);
            unsigned long mz = primitive_rational_root(zn, zd);
            int sign = 0;
            if (mpz_cmp(bn, zn) == 0 && mpz_cmp(bd, zd) == 0) sign = 1;
            else if (mpz_cmp(bn, zd) == 0 && mpz_cmp(bd, zn) == 0) sign = -1;
            if (sign) {
                Expr* pw[2] = { expr_new_integer((int64_t)mb), expr_new_integer(-1) };
                Expr* tm[2] = { expr_new_integer(sign * (int64_t)mz),
                                expr_new_function(expr_new_symbol(SYM_Power), pw, 2) };
                out = expr_new_function(expr_new_symbol(SYM_Times), tm, 2);
            }
        }
    }
    mpz_clears(bn, bd, zn, zd, NULL);
    return out;
}

/*
 * builtin_log:
 * Implements the evaluation logic for the 'Log' function.
 * Supports Log[z] (natural logarithm) and Log[b, z] (base-b logarithm).
 */
Expr* builtin_log(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;

    // Wrong arity: emit Mathematica's `Log::argt` diagnostic and leave
    // the call unevaluated. Log accepts 1 (natural log) or 2 (base-b log).
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 2)
        return builtin_arg_error("Log", argc, 1, 2);

    // Log[z] - Natural logarithm
    if (argc == 1) {
        Expr* z = res->data.function.args[0];

        if (is_interval(z)) { Expr* r = interval_apply_function("Log", z); if (r) return r; }

        // Log[ComplexInfinity] = Infinity (|Log z| ~ Log|z|); Log[Indeterminate]
        // = Indeterminate.
        if (z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_ComplexInfinity)
            return expr_new_symbol(SYM_Infinity);
        if (z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_Indeterminate)
            return expr_new_symbol(SYM_Indeterminate);

        // Exact evaluations for special constants
        if (z->type == EXPR_INTEGER && z->data.integer == 0) {
            Expr* ret = make_minus_infinity(); // Log[0] = -Infinity
            return ret;
        }
        // Inexact zero: direction is ambiguous in floating point, so the
        // limit is Indeterminate (matches Mathematica's Log[0.] behaviour).
        // Catches both +0.0 and -0.0 by IEEE 754 equality.
        if (z->type == EXPR_REAL && z->data.real == 0.0) {
            return expr_new_symbol(SYM_Indeterminate);
        }
#ifdef USE_MPFR
        /* An arbitrary-precision zero (0``10) is the same fuzzy zero: its
         * logarithm is undetermined, not an overflow (audit Log#6). */
        if (z->type == EXPR_MPFR && mpfr_zero_p(z->data.mpfr))
            return expr_new_symbol(SYM_Indeterminate);
#endif
        if (z->type == EXPR_INTEGER && z->data.integer == 1) {
            Expr* ret = expr_new_integer(0); // Log[1] = 0
            return ret;
        }

        // Log[1/n] = -Log[n] for an integer n > 1 (Log#4), as in the reference;
        // Log[2/3] stays.
        if (head_is(z, SYM_Rational) && z->data.function.arg_count == 2) {
            Expr* num = z->data.function.args[0];
            Expr* den = z->data.function.args[1];
            if (num->type == EXPR_INTEGER && num->data.integer == 1 &&
                ((den->type == EXPR_INTEGER && den->data.integer > 1) ||
                 (den->type == EXPR_BIGINT && mpz_sgn(den->data.bigint) > 0))) {
                Expr* lg = expr_new_function(expr_new_symbol(SYM_Log),
                                             (Expr*[]){ expr_copy(den) }, 1);
                return expr_new_function(expr_new_symbol(SYM_Times),
                                         (Expr*[]){ expr_new_integer(-1), lg }, 2);
            }
        }

        // Negative integer: Log[n] = I*Pi + Log[-n] for n < 0
        if ((z->type == EXPR_INTEGER && z->data.integer < 0) ||
            (z->type == EXPR_BIGINT && mpz_sgn(z->data.bigint) < 0)) {
            Expr* neg_z;
            if (z->type == EXPR_INTEGER) {
                if (z->data.integer == INT64_MIN) {
                    mpz_t tmp;
                    mth_mpz_init_set_i64(tmp, z->data.integer);
                    mpz_neg(tmp, tmp);
                    neg_z = expr_new_bigint_from_mpz(tmp);
                    mpz_clear(tmp);
                } else {
                    neg_z = expr_new_integer(-z->data.integer);
                }
            } else {
                mpz_t tmp;
                mpz_init(tmp);
                mpz_neg(tmp, z->data.bigint);
                neg_z = expr_new_bigint_from_mpz(tmp);
                mpz_clear(tmp);
                neg_z = expr_bigint_normalize(neg_z);
            }
            Expr* log_args[1] = { neg_z };
            Expr* log_neg = expr_new_function(expr_new_symbol(SYM_Log), log_args, 1);
            Expr* times_args[2] = { expr_new_symbol(SYM_I), expr_new_symbol(SYM_Pi) };
            Expr* i_pi = expr_new_function(expr_new_symbol(SYM_Times), times_args, 2);
            Expr* plus_args[2] = { i_pi, log_neg };
            return expr_new_function(expr_new_symbol(SYM_Plus), plus_args, 2);
        }

        // Negative exact real constant: Log[-c] = I Pi + Log[c] for a negative
        // rational (Log[-2/3]) or a negative rational times positive constant
        // factors (Log[-E] = 1 + I Pi, Log[-Pi], Log[-Sqrt[2]]), as for a
        // negative integer above.
        {
            int64_t qn, qd;
            Expr* pos = NULL;
            if (head_is(z, SYM_Rational) && is_rational(z, &qn, &qd) && qn < 0) {
                pos = make_rational(-qn, qd);
            } else if (head_is(z, SYM_Times) && z->data.function.arg_count >= 2) {
                Expr* c0 = z->data.function.args[0];
                bool neg = (c0->type == EXPR_INTEGER && c0->data.integer < 0 &&
                            c0->data.integer != INT64_MIN) ||
                           (head_is(c0, SYM_Rational) && is_rational(c0, &qn, &qd) && qn < 0);
                for (size_t i = 1; neg && i < z->data.function.arg_count; i++)
                    if (!is_positive_constant_factor(z->data.function.args[i])) neg = false;
                if (neg) {
                    pos = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1), expr_copy(z) }, 2);
                }
            }
            if (pos) {
                Expr* i_pi = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_symbol(SYM_I), expr_new_symbol(SYM_Pi) }, 2);
                Expr* lg = expr_new_function(expr_new_symbol(SYM_Log), (Expr*[]){ pos }, 1);
                return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ i_pi, lg }, 2);
            }
        }

        // Pure imaginary exact argument: Log[Complex[0, b]] with b an exact
        // real numeric. On the principal branch arg(b I) = +Pi/2 for b > 0 and
        // -Pi/2 for b < 0, so
        //   Log[b I] = Log[|b|] +/- (I Pi)/2.
        // Restricting b to exact real numerics keeps us on the principal
        // branch (inexact imaginaries fall through to the clog path below) and
        // matches Mathematica: Log[I] = (I Pi)/2, Log[-3 I] = -((I Pi)/2)+Log[3].
        {
            Expr *cre, *cim;
            if (is_complex(z, &cre, &cim) &&
                cre->type == EXPR_INTEGER && cre->data.integer == 0 &&
                is_real_numeric_expr(cim)) {
                bool positive = is_positive_known(cim);
                // Magnitude Log[|b|]. For b < 0 wrap Times[-1, b]; the evaluator
                // folds it to a positive numeric before recursing into Log.
                Expr* mag_arg;
                if (positive) {
                    mag_arg = expr_copy(cim);
                } else {
                    Expr* neg_args[2] = { expr_new_integer(-1), expr_copy(cim) };
                    mag_arg = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
                }
                Expr* log_arg[1] = { mag_arg };
                Expr* log_mag = expr_new_function(expr_new_symbol(SYM_Log), log_arg, 1);
                // +/- (I Pi)/2 = Times[Rational[+/-1, 2], I, Pi].
                Expr* half = make_rational(positive ? 1 : -1, 2);
                Expr* ipi_args[3] = { half, expr_new_symbol(SYM_I), expr_new_symbol(SYM_Pi) };
                Expr* ipi = expr_new_function(expr_new_symbol(SYM_Times), ipi_args, 3);
                Expr* plus_args[2] = { log_mag, ipi };
                return expr_new_function(expr_new_symbol(SYM_Plus), plus_args, 2);
            }
        }

        if (is_infinity(z)) {
            Expr* ret = expr_new_symbol(SYM_Infinity); // Log[Infinity] = Infinity
            return ret;
        }
        if (z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_E) {
            Expr* ret = expr_new_integer(1); // Log[E] = 1
            return ret;
        }

        // Log[E^k] -> k for real numeric k (int, bigint, rational, real).
        // E > 0 puts us on the principal branch; restricting k to real
        // numerics avoids the branch-cut mismatch that can occur for
        // complex k.
        if (is_power_call(z)) {
            Expr* pbase = z->data.function.args[0];
            Expr* pexp  = z->data.function.args[1];
            if (pbase->type == EXPR_SYMBOL &&
                pbase->data.symbol.name == SYM_E &&
                (is_real_numeric_expr(pexp) || is_exact_real_constant(pexp))) {
                return expr_copy(pexp);
            }
            /* Log[E^k] -> k for an exact complex k = a + b I on the
             * principal strip -Pi < b <= Pi (Log[E^(1 + I)] = 1 + I,
             * Log[E^(-3 I)] = -3 I); an exact rational b is never +-Pi, so
             * a margin around 3.14159 decides it (audit Log#3). */
            Expr *kre, *kim;
            if (pbase->type == EXPR_SYMBOL && pbase->data.symbol.name == SYM_E &&
                is_complex(pexp, &kre, &kim) &&
                is_rational_like(kre) && is_rational_like(kim)) {
                double bv;
                if (numeric_machine_value(kim, &bv) && fabs(bv) < 3.14159)
                    return expr_copy(pexp);
            }
            /* Log[(-1)^q] = I Pi q for an exact rational -1 < q <= 1:
             * (-1)^q is E^(I Pi q) on the principal branch, so
             * Log[(-1)^(1/3)] = I Pi/3 (audit Log#3). */
            int64_t qn, qd;
            if (pbase->type == EXPR_INTEGER && pbase->data.integer == -1 &&
                is_rational(pexp, &qn, &qd) && qd > 0 && qn > -qd && qn <= qd) {
                Expr* ta[3] = { expr_copy(pexp),
                                make_complex(expr_new_integer(0), expr_new_integer(1)),
                                expr_new_symbol(SYM_Pi) };
                return expr_new_function(expr_new_symbol(SYM_Times), ta, 3);
            }
        }

#ifdef USE_MPFR
        if (numeric_expr_is_mpfr(z)) {
            /* Real MPFR path: positive real input goes through mpfr_log
             * directly for an EXPR_MPFR result. */
            long bits = numeric_combined_bits(z, NULL, 0);
            mpfr_t rr, ii;
            mpfr_init2(rr, bits); mpfr_init2(ii, bits);
            bool ok = get_approx_mpfr(z, rr, ii, NULL);
            if (ok && mpfr_zero_p(ii) && mpfr_sgn(rr) > 0) {
                /* correctly rounded, through arb when it is faster (mpfr_log
                 * is an AGM: ~10 us at 300 bits where arb_log takes ~1 us) */
                mpfr_clear(rr); mpfr_clear(ii);
                Expr* lr = numeric_mpfr_apply_unary(z, 0, (MpfrUnaryOp)mpfr_log);
                if (lr) return lr;
                mpfr_init2(rr, bits); mpfr_init2(ii, bits);
            }
            mpfr_clear(rr); mpfr_clear(ii);
            /* Complex MPFR path: negative real MPFR, or Complex with an
             * MPFR component. Goes through log(|z|) + I arg(z) at the
             * working precision via the helper. The helper handles the
             * zero-input case by producing -Infinity-style MPFR output
             * — but the symbolic Log[0] = ComplexInfinity path above
             * has already filtered exact-zero inputs. */
            Expr* r = numeric_mpfr_apply_complex_unary(z, 0, mpfr_complex_log);
            if (r) return r;
        }
#endif
        // Approximate numerical evaluation
        double complex c;
        bool inexact = false;
    if (get_approx(z, &c, &inexact) && inexact) {
            /* The shared machine helper: a positive real takes libm log,
             * exactly as the ND kernel and the Compile[] VM do (glibc's
             * clog(x + 0 I) rounds differently from log(x)). */
            double complex s = mth_log_machine_z(c);
            // Return real result if output is purely real, otherwise return complex
            Expr* ret = NULL;
            if (cimag(c) == 0.0 && creal(c) > 0.0) ret = expr_new_real(creal(s));
            else ret = make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
            return ret;
        }
    } 
    // Log[b, z] - Logarithm to base b
    else if (argc == 2) {
        Expr* b = res->data.function.args[0];
        Expr* z = res->data.function.args[1];

        // Inexact zero argument: Log[b, 0.] = Indeterminate, matching the
        // 1-arg float-zero case. Direction is ambiguous in floating point.
        if (z->type == EXPR_REAL && z->data.real == 0.0) {
            return expr_new_symbol(SYM_Indeterminate);
        }
#ifdef USE_MPFR
        if (z->type == EXPR_MPFR && mpfr_zero_p(z->data.mpfr))
            return expr_new_symbol(SYM_Indeterminate);
#endif
        // Exact integer zero argument with a real-positive base b != 1:
        //   Log[b, 0] = Log[0] / Log[b] = -Infinity / Log[b].
        // For b > 1 (Log[b] > 0) the directed limit is -Infinity;
        // for 0 < b < 1 (Log[b] < 0) it is +Infinity. Other bases
        // (b <= 0, b == 1, symbolic) fall through to the default rewrite.
        if (z->type == EXPR_INTEGER && z->data.integer == 0) {
            int sgn = 0;   /* -1: 0<b<1, 0: unknown/skip, +1: b>1 */
            if (b->type == EXPR_INTEGER) {
                if (b->data.integer > 1) sgn = +1;
            } else if (b->type == EXPR_BIGINT) {
                /* Bigints are always |n| > INT64_MAX, so positive means > 1. */
                if (mpz_sgn(b->data.bigint) > 0) sgn = +1;
            } else if (b->type == EXPR_REAL) {
                if (b->data.real > 1.0) sgn = +1;
                else if (b->data.real > 0.0 && b->data.real < 1.0) sgn = -1;
            } else if (b->type == EXPR_SYMBOL) {
                /* E (~2.718) and Pi (~3.14) are both > 1. */
                if (b->data.symbol.name == SYM_E || b->data.symbol.name == SYM_Pi) sgn = +1;
            } else {
                int64_t n, d;
                if (is_rational(b, &n, &d)) {
                    /* Denominator d is always positive in canonical form. */
                    if (n > d) sgn = +1;
                    else if (n > 0 && n < d) sgn = -1;
                }
            }
            if (sgn == +1) return make_minus_infinity();
            if (sgn == -1) return expr_new_symbol(SYM_Infinity);
            /* else fall through to the default rewrite */
        }

        // Log[b, b] = 1 -- for an exact or symbolic b only. An inexact number
        // is computed like any other argument pair (log(b)/log(b) is 1.), so
        // Log[1.*^308, 1.*^308] is the machine 1. every buffer and Compile[]
        // surface gives, not the exact 1 (numeric-tower review G9).
        /* Not at b = 0 or b = 1, where it is Log[0]/Log[0] or 0/0 --
         * Indeterminate, through the rewrite below (audit Log#2). */
        if (expr_eq(b, z) && !arg_is_inexact(z) &&
            !(z->type == EXPR_INTEGER && (z->data.integer == 0 || z->data.integer == 1))) {
            Expr* ret = expr_new_integer(1);
            return ret;
        }

        // Log[b, b^k] -> k when b is known positive (positive numeric or
        // a symbol like E, Pi) and k is a real numeric. Same branch-cut
        // reasoning as Log[E^k]: the identity holds for all real k but
        // can fail on the principal branch for complex k.
        if (is_power_call(z)) {
            Expr* pbase = z->data.function.args[0];
            Expr* pexp  = z->data.function.args[1];
            if (expr_eq(pbase, b) &&
                is_positive_known(b) &&
                is_real_numeric_expr(pexp)) {
                return expr_copy(pexp);
            }
        }

        // Exact rational results when b and z are powers of one common
        // positive rational: Log[2, 8] = 3, Log[10, 1/100] = -2,
        // Log[4, 8] = 3/2, Log[1/2, 8] = -3, Log[10, 10^30] = 30.
        {
            Expr* k = log_exact_rational_power(b, z);
            if (k) return k;
        }

        // A positive machine real in a numeric base is the double quotient
        // log(z)/log(b), as the reference computes it
        // (Log[10, 0.0081967...] = -2.086359830674748, Log[2, z] is not
        // log2): the symbolic rewrite below numericalises Log[z] Log[b]^-1
        // and rounds one ulp away.
        if (z->type == EXPR_REAL && z->data.real > 0.0
            && ((b->type == EXPR_INTEGER && b->data.integer > 1)
                || (b->type == EXPR_REAL && b->data.real > 0.0 && b->data.real != 1.0))) {
            double lb = log(b->type == EXPR_INTEGER ? (double)b->data.integer : b->data.real);
            return expr_new_real(log(z->data.real) / lb);
        }

        // Default rewrite: Log[b, z] -> Log[z] / Log[b]
        Expr* num_args[1] = { expr_copy(z) };
        Expr* den_args[1] = { expr_copy(b) };
        Expr* num = expr_new_function(expr_new_symbol(SYM_Log), num_args, 1);
        Expr* den = expr_new_function(expr_new_symbol(SYM_Log), den_args, 1);

        Expr* pow_args[2] = { den, expr_new_integer(-1) };
        Expr* inv_den = expr_new_function(expr_new_symbol(SYM_Power), pow_args, 2);

        Expr* times_args[2] = { num, inv_den };
        Expr* ret = expr_new_function(expr_new_symbol(SYM_Times), times_args, 2);
        return ret;
    }

    // Remains unevaluated if it doesn't match above rules
    return NULL;
}

/*
 * builtin_exp:
 * Implements the evaluation logic for the 'Exp' function.
 */
Expr* logexp_mpfr_exp(const Expr* z) {
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(z)) {
        /* Real MPFR path first: pure real input takes mpfr_exp directly
         * and returns EXPR_MPFR. */
        Expr* r = numeric_mpfr_apply_unary(z, 0, mpfr_exp);
        if (r) return r;
        /* Otherwise complex MPFR: Complex[MPFR, MPFR] (or a real with
         * inexact imag component) goes through the complex helper,
         * which uses exp(a)(cos(b) + i sin(b)) at the working
         * precision and collapses on zero-imag-out. */
        return numeric_mpfr_apply_complex_unary(z, 0, mpfr_complex_exp);
    }
#else
    (void)z;
#endif
    return NULL;
}

Expr* builtin_exp(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Exp", res->data.function.arg_count, 1, 1);
    Expr* z = res->data.function.args[0];

    if (is_interval(z)) { Expr* r = interval_apply_function("Exp", z); if (r) return r; }

    // Exact evaluations for special constants
    if (z->type == EXPR_INTEGER && z->data.integer == 0) {
        Expr* ret = expr_new_integer(1); // Exp[0] = 1
        return ret;
    }
    if (is_minus_infinity(z)) {
        Expr* ret = expr_new_integer(0); // Exp[-Infinity] = 0
        return ret;
    }
    if (is_infinity(z)) {
        Expr* ret = expr_new_symbol(SYM_Infinity); // Exp[Infinity] = Infinity
        return ret;
    }

    // Exact evaluation of Exp[I * q * Pi] using Euler's formula (e^{i x} = Cos[x] + I Sin[x])
    // The argument z may be internally structured as Times[Complex[0, q], Pi]
    if (z->type == EXPR_FUNCTION && z->data.function.head->data.symbol.name == SYM_Times) {
        bool has_pi = false;
        Expr* im_coeff = NULL;

        // Scan the arguments of Times to identify a pure imaginary coefficient and Pi
        for (size_t i = 0; i < z->data.function.arg_count; i++) {
            Expr* arg = z->data.function.args[i];
            if (arg->type == EXPR_SYMBOL && arg->data.symbol.name == SYM_Pi) {
                has_pi = true;
            } else {
                Expr *re, *im;
                if (is_complex(arg, &re, &im)) {
                    // We only rewrite if the complex number is purely imaginary (real part == 0)
                    if (re->type == EXPR_INTEGER && re->data.integer == 0) {
                        im_coeff = im;
                    }
                }
            }
        }

        // If we found Pi and exactly one pure imaginary coefficient (total args = 2)
        if (has_pi && im_coeff && z->data.function.arg_count == 2) {
            int64_t n, d;
            // Only perform expansion if the coefficient is rational or integer (e.g. q * Pi)
            if (im_coeff->type == EXPR_INTEGER || im_coeff->type == EXPR_BIGINT ||
                is_rational(im_coeff, &n, &d)) {
                // Canonicalize Exp[I q Pi] -> (-1)^q (matching Mathematica).
                // Power[-1, q] already reduces the special cases itself:
                // (-1)^1 = -1, (-1)^(1/2) = I, (-1)^2 = 1, etc., while
                // leaving non-reducible roots like (-1)^(1/5) intact rather
                // than over-eagerly expanding into trig radicals.
                Expr* pow_args[2] = { expr_new_integer(-1), expr_copy(im_coeff) };
                Expr* ret = expr_new_function(expr_new_symbol(SYM_Power), pow_args, 2);
                return ret;
            }
        }
    }

    {
        Expr* r = logexp_mpfr_exp(z);
        if (r) return r;
    }
    // Approximate numerical evaluation
    double complex c;
    bool inexact = false;
    if (get_approx(z, &c, &inexact) && inexact) {
        double complex s = mth_exp_machine_z(c);   /* exp for real c (G4) */
        // Return real result if output is purely real, otherwise return complex.
        // A pure-real Exp[x] that over/underflows the double range (Exp[800.],
        // Exp[-800.]) promotes to an extended-exponent MPFR real.
        if (cimag(c) == 0.0) return numeric_machine_real_or_promote(creal(s), creal(c), res);
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }

    // Remains unevaluated if it doesn't match above rules
    return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_new_symbol(SYM_E), expr_copy(z)}, 2);
}

/*
 * Log10[z] and Log2[z]: fixed-base logarithms, defined -- as in Mathematica --
 * as Log[10, z] and Log[2, z].
 *
 *   Log10[100]  -> 2         (exact, via Log[b, z]'s exact power detection)
 *   Log10[x]    -> Log[x]/Log[10]
 *   Log10[2.]   -> 0.30103
 *   Log10[-1.]  -> 0. + 1.36438 I
 *
 * A positive machine real is answered with libm's log10 / log2 directly rather
 * than as log(z)/log(b): the quotient of two rounded logarithms is off by an
 * ulp at exact powers (log(1000.)/log(10.) is 2.9999999999999996), whereas
 * log10(1000.) is exactly 3. Everything else -- exact, symbolic, complex,
 * arbitrary precision, zero and the negative axis -- is Log[b, z]'s business,
 * so the two spellings cannot disagree.
 *
 * Two shortcuts ahead of Log[b, z]: an exact power of the base, b^k or b^-k
 * (Log2[2^1000] -> 1000 in a bit scan, where Log[b, z]'s general power
 * detection cost ~0.2 ms), and the limits Infinity / ComplexInfinity ->
 * Infinity and Indeterminate -> Indeterminate, which the quotient form would
 * leave as Infinity/Log[2].
 */

/* k when the exact positive integer `z` (Integer or BigInt) is base^k, k >= 0;
 * -1 otherwise. base is 2 or 10. */
static int64_t fixed_base_exponent(const Expr* z, int64_t base) {
    if (z->type == EXPR_INTEGER) {
        int64_t u = z->data.integer, k = 0;
        if (u <= 0) return -1;
        while (u % base == 0) { u /= base; k++; }
        return u == 1 ? k : -1;
    }
    if (z->type != EXPR_BIGINT || mpz_sgn(z->data.bigint) <= 0) return -1;
    const mpz_srcptr v = z->data.bigint;
    mp_bitcnt_t tz = mpz_scan1(v, 0);                  /* trailing zero bits */
    if (base == 2) return mpz_popcount(v) == 1 ? (int64_t)tz : -1;
    /* 10^k = 2^k 5^k: k is the trailing-zero count, then one comparison. */
    mpz_t p;
    mpz_init(p);
    mpz_ui_pow_ui(p, 10, (unsigned long)tz);
    int64_t k = mpz_cmp(p, v) == 0 ? (int64_t)tz : -1;
    mpz_clear(p);
    return k;
}

static Expr* fixed_base_log(Expr* res, const char* name, int64_t base,
                            double (*machine)(double)) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 1) return builtin_arg_error(name, argc, 1, 1);
    Expr* z = res->data.function.args[0];
    if (z->type == EXPR_REAL && z->data.real > 0.0 && isfinite(z->data.real))
        return expr_new_real(machine(z->data.real));
    /* A negative machine real, or a machine complex: the kernel's own form,
     * clog(z) / ln b (mth_logb_fixed_machine_z), so the surfaces agree bit for
     * bit (numeric-tower review G4). Zero and non-finite parts are left to
     * the exact rules below. */
    {
        double zr = 0.0, zi = 0.0;
        bool mach = false;
        Expr *cre, *cim;
        if (z->type == EXPR_REAL && z->data.real < 0.0) { zr = z->data.real; mach = true; }
        else if (is_complex(z, &cre, &cim) && cre->type == EXPR_REAL && cim->type == EXPR_REAL) {
            zr = cre->data.real; zi = cim->data.real; mach = true;
        }
        if (mach && isfinite(zr) && isfinite(zi)) {
            double complex w = mth_logb_fixed_machine_z(zr, zi, machine,
                                                        base == 2 ? MTH_LN2 : MTH_LN10);
            if (isfinite(creal(w)) && isfinite(cimag(w)))
                return make_complex(expr_new_real(creal(w)), expr_new_real(cimag(w)));
        }
    }
    if (z->type == EXPR_SYMBOL) {
        const char* nm = z->data.symbol.name;
        if (nm == SYM_Infinity || nm == SYM_ComplexInfinity) return expr_new_symbol(SYM_Infinity);
        if (nm == SYM_Indeterminate) return expr_new_symbol(SYM_Indeterminate);
    }
    /* |log z| grows like log|z| in every direction: Log10[-Infinity] and
     * Log2[I Infinity] are Infinity (audit Log10#1, Log2#1). */
    if (infinity_direction(z, NULL) != INF_DIR_NONE) return expr_new_symbol(SYM_Infinity);
#ifdef USE_MPFR
    /* an arbitrary-precision zero, like 0.: no determined value (Log10#3) */
    if (z->type == EXPR_MPFR && mpfr_zero_p(z->data.mpfr)) return expr_new_symbol(SYM_Indeterminate);
#endif
    {
        int64_t k = fixed_base_exponent(z, base);
        if (k >= 0) return expr_new_integer(k);
        /* 1/base^k: Rational[1, d]. */
        if (z->type == EXPR_FUNCTION && z->data.function.arg_count == 2 &&
            z->data.function.head->type == EXPR_SYMBOL &&
            z->data.function.head->data.symbol.name == SYM_Rational &&
            z->data.function.args[0]->type == EXPR_INTEGER &&
            z->data.function.args[0]->data.integer == 1) {
            k = fixed_base_exponent(z->data.function.args[1], base);
            if (k >= 0) return expr_new_integer(-k);
        }
    }
    Expr* args[2] = { expr_new_integer(base), expr_copy(z) };
    return expr_new_function(expr_new_symbol(SYM_Log), args, 2);
}

Expr* builtin_log10(Expr* res) { return fixed_base_log(res, "Log10", 10, log10); }
Expr* builtin_log2(Expr* res)  { return fixed_base_log(res, "Log2", 2, log2); }
