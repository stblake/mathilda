#include "checked_int.h"
#include "radcanon.h"
#include "eval.h"
#include "power.h"
#include "arithmetic.h"
#include "interval.h"
#include "times.h"
#include "numeric.h"
#include "logexp.h"
#include "common.h"
#include "sym_names.h"
#include "facint.h"     /* facint_u64_factor: radicand factorisation */
#include "trig_canon.h"
#include "internal.h"
#include "series.h"
#include "ndarray.h"
#include "symtab.h"
#include "flint_qqbar.h"
#include "message.h"           /* mth_message: General::ovfl */
#include "mth_machine_pow.h"   /* mth_pow_machine / mth_powi_machine_c: the one machine Power */
#include "core.h"              /* numeric_certified_real_sign */
#include "print.h"             /* expr_to_string */
#include "checked_alloc.h"     /* mth_alloc_ok: a power past physical memory */
#include <math.h>
#include <complex.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include <stdint.h>
#include <limits.h>
#include <gmp.h>

/* See src/mth_machine_pow.h: libm csqrt, the one machine complex square root
 * (Compile's SQRT_C calls it too). */
void mth_csqrt_machine(double x, double y, double* re, double* im) {
    double complex z = x + y * I;
    double complex r = csqrt(z);
    *re = creal(r);
    *im = cimag(r);
}

static bool is_real_number(Expr* e);

/* Strict-positive constant predicate. Returns true for positive integer/
 * rational/real, Pi, E, and Power[B, r] where B is one of those and r is a
 * real NUMBER (covers Sqrt[2], Pi^2, E^(1/3), etc. as factors). Used by the
 * rational-exponent Times-base distribution to gate when the base may be
 * cleanly split into "imaginary part" and "positive part" pieces.  A symbolic
 * exponent is not real: E^a is positive only for real a, and for a = 3 I it
 * lies in the second quadrant, so Sqrt[I E^a] is not (-1)^(1/4) Sqrt[E^a]
 * (the two differ in sign there). */
static bool is_known_positive_pwr(Expr* e) {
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
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        return is_real_number(e->data.function.args[1]) &&
               is_known_positive_pwr(e->data.function.args[0]);
    }
    return false;
}

/* Strictly positive *numeric* constant: positive integer, positive bigint,
 * positive real, or Rational with positive numerator. Excludes Pi/E and
 * Power[...] (unlike is_known_positive_pwr) so the mixed-Times-base split
 * pulls out only a genuine numeric coefficient c>0, leaving symbolic and
 * irrational factors inside the residual. (c*w)^s = c^s w^s holds for ALL
 * complex w when c>0 is real (Arg(c)=0 crosses no branch cut). */
static bool is_positive_numeric(Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer > 0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) > 0;
    if (e->type == EXPR_REAL)    return e->data.real > 0.0;
    int64_t n, d;
    if (is_rational(e, &n, &d)) return n > 0;
    return false;
}

/* Real-valued numeric-constant predicate: true for explicit real numbers
 * (integer, bigint, machine real, MPFR real) and exact rationals. Symbolic
 * expressions return false, so this gates branch-cut-sensitive rewrites that
 * are only sound when an exponent is provably real. */
static bool is_real_number(Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
        e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    int64_t n, d;
    return is_rational(e, &n, &d);
}

/* True iff e is a non-integer rational p/q (q>1) with |p|<q, i.e. |e|<1.
 * For such an inner exponent r, (B^r)^s = B^(r s) holds on principal branches
 * for ANY complex B: |r|<1 keeps r*Arg(B) within (-pi,pi], so the inner power
 * never crosses a branch cut and the exponents merge soundly regardless of the
 * sign of B or the value of s. */
static bool inner_exp_abs_lt_one(Expr* e) {
    int64_t n, d;
    if (!is_rational(e, &n, &d) || d <= 1) return false;
    return (n < 0 ? -n : n) < d;
}

static int64_t ipow(int64_t base, int64_t exp, bool* overflow) {
    if (exp < 0) return 0;
    if (exp == 0) return 1;
    if (base == 0) return 0;
    if (base == 1) return 1;
    if (base == -1) return (exp % 2 == 0) ? 1 : -1;

    /* Square-and-multiply in checked int64 arithmetic (portable C99, no
     * 128-bit extension).  Any overflow -- of the running product or of a
     * squaring that is still needed -- routes to the bigint path. */
    int64_t res = 1;
    int64_t b = base;
    while (exp > 0) {
        if (exp % 2 == 1) {
            if (ci_mul_i64(res, b, &res)) {
                *overflow = true;
                return 0;
            }
        }
        exp /= 2;
        if (exp > 0) {
            if (ci_mul_i64(b, b, &b)) {
                *overflow = true;
                return 0;
            }
        }
    }
    return res;
}

/* Split |n| into ascending distinct prime factors. Parallel arrays
 * primes[] / exps[] get the factorisation; *count is the number of distinct
 * primes. Returns false when more than max_primes distinct factors appear --
 * the caller treats this as "give up, leave the input alone".
 *
 * The word-size factoriser does the work (facint_u64_factor: a prime table,
 * then rho / SQUFOF / micro-ECM on the cofactor).  Trial division by every
 * integer up to 10^5 followed by a FactorInteger round trip for the residue
 * cost 1.7 ms per 46-bit radicand, and a Fermat loop calls Sqrt once a step. */
static bool power_factor_int64(int64_t n,
                               int64_t* primes, int64_t* exps,
                               int max_primes, int* count) {
    *count = 0;
    uint64_t u = n < 0 ? (uint64_t)0 - (uint64_t)n : (uint64_t)n;
    if (u <= 1) return true;
    uint64_t p[64];
    int64_t e[64];
    int k = facint_u64_factor(u, p, e);
    if (k > max_primes) return false;
    for (int i = 0; i < k; i++) {
        if (p[i] > (uint64_t)INT64_MAX) return false;
        primes[i] = (int64_t)p[i];
        exps[i] = e[i];
    }
    *count = k;
    return true;
}

/* Largest m with m^k | n, plus the k-th-power-free residue r = n / m^k.
 * Derived from the factorisation rather than by its own trial-division
 * loop, so it inherits the fast residue path above. */
static void factor_out_kth_power(int64_t n, int64_t k, int64_t* out_m, int64_t* out_r) {
    enum { KTH_MAX_P = 64 };
    int64_t primes[KTH_MAX_P], exps[KTH_MAX_P];
    int np = 0;

    *out_m = 1;
    *out_r = n;
    if (n <= 1 || k < 1) return;
    if (!power_factor_int64(n, primes, exps, KTH_MAX_P, &np)) return;

    int64_t m = 1, r = n;
    for (int i = 0; i < np; ++i) {
        int64_t take = exps[i] / k;          /* p^take moves to the coefficient */
        for (int64_t j = 0; j < take; ++j) {
            if (m > INT64_MAX / primes[i]) return;   /* leave n unreduced */
            m *= primes[i];
            for (int64_t t = 0; t < k; ++t) r /= primes[i];
        }
    }
    *out_m = m;
    *out_r = r;
}

/* Canonicalise Power[r, b_rem/q] for positive integer r, integer
 * b_rem > 0 and integer q > 1 by splitting r into its prime
 * factorisation and grouping primes by effective exponent.
 *
 * Algorithm: factor r = ∏ p_i^a_i. For each prime, compute
 *   num_i = a_i * b_rem,   int_i = num_i / q,   d_i = num_i mod q
 * (0 <= d_i < q). The coefficient absorbs ∏ p_i^int_i; the radical
 * part groups primes by their reduced (d_i/q) fraction and emits one
 * Power[base_group, d_i/q] per group, where base_group is the product
 * of primes in that group.
 *
 * Triggers only when splitting strictly adds information --
 * i.e. some int_i != 0 (a perfect q-th power inside r contributes a
 * rational coefficient) or the reduced (d_i, q) fractions are not all
 * identical (the input r^(b_rem/q) compactly hides differing per-prime
 * exponents). For uniform exponents with no integer part (e.g.
 * 6^(1/3), 30^(1/3)), returns NULL so the caller keeps the unsplit
 * Power[r, b_rem/q] form -- matching Mathematica's preference for
 * the shorter representation when no information is gained.
 *
 * Examples:
 *   r=18, b_rem=1, q=3 -> 2^(1/3) * 3^(2/3)
 *   r=12, b_rem=1, q=3 -> 2^(2/3) * 3^(1/3)
 *   r=60, b_rem=1, q=3 -> 2^(2/3) * 15^(1/3)   (3,5 share eff 1/3)
 *   r=50, b_rem=2, q=3 -> 5 * 2^(2/3) * 5^(1/3) (5^(4/3) splits int*)
 *   r=6,  b_rem=1, q=3 -> NULL                  (all effs equal)
 *   r=30, b_rem=1, q=3 -> NULL                  (all effs equal)
 *
 * A negative b_rem is the reciprocal of the split for |b_rem| (r > 0, so
 * r^(-s) = prod p_i^(-e_i s) with every factor real and positive):
 * trunc and the fractional part both change sign, so the coefficient
 * inverts and every group exponent negates, the form 1/r^(|b_rem|/q)
 * already takes:
 *   r=12, b_rem=-1, q=3 -> 2^(-2/3) * 3^(-1/3)
 *   r=72, b_rem=-3, q=4 -> 1/12 * 2^(-1/4) * 3^(-1/2)
 * The caller passes a positive base only; a negative one keeps its
 * Power[-r, b_rem/q] residue. */
static Expr* power_split_residue(int64_t r, int64_t b_rem, int64_t q) {
    if (r <= 1 || b_rem == 0 || b_rem == INT64_MIN || q <= 1) return NULL;
    bool recip = b_rem < 0;
    if (recip) b_rem = -b_rem;
    enum { MAX_P = 20 };
    int64_t primes[MAX_P], exps[MAX_P];
    int npr = 0;
    if (!power_factor_int64(r, primes, exps, MAX_P, &npr)) return NULL;
    if (npr <= 1) return NULL;

    int64_t int_part[MAX_P], eff_num[MAX_P], eff_den[MAX_P];
    for (int i = 0; i < npr; i++) {
        int64_t num;
        if (ci_mul_i64(exps[i], b_rem, &num)) return NULL;
        int_part[i] = num / q;
        int64_t rem = num - int_part[i] * q;
        if (rem == 0) {
            eff_num[i] = 0;
            eff_den[i] = 1;
        } else {
            int64_t g = gcd(rem, q);
            eff_num[i] = rem / g;
            eff_den[i] = q / g;
        }
    }

    bool any_int = false, uniform_eff = true;
    for (int i = 0; i < npr; i++) {
        if (int_part[i] != 0) any_int = true;
        if (eff_num[i] != eff_num[0] || eff_den[i] != eff_den[0]) uniform_eff = false;
    }
    if (!any_int && uniform_eff) return NULL;

    /* Coefficient = ∏ p_i^int_part[i] in GMP for bigint promotion. */
    mpz_t coeff_z;
    mpz_init_set_ui(coeff_z, 1);
    for (int i = 0; i < npr; i++) {
        if (int_part[i] > 0) {
            mpz_t t; mth_mpz_init_set_i64(t, primes[i]);
            mpz_pow_ui(t, t, (unsigned long)int_part[i]);
            mpz_mul(coeff_z, coeff_z, t);
            mpz_clear(t);
        }
    }

    Expr** out = malloc(sizeof(Expr*) * (npr + 1));
    int out_count = 0;
    if (mpz_cmp_ui(coeff_z, 1) != 0) {
        if (recip) {
            mpz_t one; mpz_init_set_ui(one, 1);
            out[out_count++] = make_rational_mpz(one, coeff_z);
            mpz_clear(one);
        } else {
            out[out_count++] = expr_bigint_normalize(expr_new_bigint_from_mpz(coeff_z));
        }
    }
    mpz_clear(coeff_z);

    bool used[MAX_P] = {false};
    for (int i = 0; i < npr; i++) {
        if (used[i]) continue;
        used[i] = true;
        if (eff_num[i] == 0) continue;
        mpz_t base_z;
        mth_mpz_init_set_i64(base_z, primes[i]);
        for (int j = i + 1; j < npr; j++) {
            if (!used[j] && eff_num[j] == eff_num[i] && eff_den[j] == eff_den[i]) {
                mth_mpz_mul_i64(base_z, base_z, primes[j]);
                used[j] = true;
            }
        }
        Expr* base_e = expr_bigint_normalize(expr_new_bigint_from_mpz(base_z));
        mpz_clear(base_z);
        Expr* exp_e = make_rational(recip ? -eff_num[i] : eff_num[i], eff_den[i]);
        out[out_count++] = expr_new_function(expr_new_symbol(SYM_Power),
                                             (Expr*[]){base_e, exp_e}, 2);
    }

    if (out_count == 0) { free(out); return expr_new_integer(1); }
    if (out_count == 1) { Expr* r_ = out[0]; free(out); return r_; }
    Expr* result = expr_new_function(expr_new_symbol(SYM_Times), out, out_count);
    free(out);
    return result;
}

/* (-r)^(p/q) for an exact r = m/d > 0 and a NEGATIVE exponent p/q (q > 1):
 * the principal branch has arg(-r) = Pi = arg(-1), so
 *     (-r)^s = e^(s (Log r + I Pi)) = (-1)^s r^s     for every real s,
 * and the two factors evaluate to their own canonical forms: (-1)^s takes its
 * integer part out ((-1)^(-2/3) = -(-1)^(1/3)) and r^s extracts its perfect
 * powers; Times then merges the sign onto the radical group with the same
 * exponent, as it does for a positive exponent.
 *   (-4/9)^(-2/3) -> -(-1)^(1/3) 3/2 (3/2)^(1/3) = -3/2 (-3/2)^(1/3)
 *   (-16)^(-1/4)  -> -(-1)^(3/4)/2
 * A positive exponent keeps radcanon's direct construction (its integer part
 * is (n/d)^k, sign included); this is the negative-exponent half of the same
 * identity.  Returns the evaluated product. */
static Expr* power_negbase_negexp(int64_t m, int64_t d, int64_t p, int64_t q) {
    Expr* sgn = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_new_integer(-1), make_rational(p, q) }, 2);
    Expr* mag = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ make_rational(m, d), make_rational(p, q) }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ sgn, mag }, 2));
}

/* Power[n/d, p/q] (int64 n, d with d >= 1 and gcd 1; q > 1) in the
 * canonical radical form of radcanon.c: n and d are factored (as the
 * integer path below does, trial division then FactorInteger), every prime
 * contributes prime^(+-multiplicity p/q), and the product is canonicalised.
 *   (25/12)^(1/3)  -> 5^(2/3)/(2^(2/3) 3^(1/3)), merged: (5/2)^(2/3)/3^(1/3)
 *   (2/3)^(5/3)    -> 2/3 (2/3)^(2/3)          (integer part out)
 *   (3/2)^(-1/2)   -> Sqrt[2/3]                (a mixed group takes |f|)
 *   (4/9)^(1/3)    -> (2/3)^(2/3)
 *   (-12)^(1/3)    -> (-3)^(1/3) 2^(2/3)       (the sign goes onto the
 *   (-25/12)^(1/3) -> (-1/3)^(1/3) (5/2)^(2/3)  group with exponent 1/3)
 * A negative base takes part with p > 0: its integer part comes out whole
 * ((-2/3)^(5/3) = -2/3 (-2/3)^(2/3), since (-b)^(k + f) = (-b)^k (-b)^f
 * for an integer k) and the rest carries the sign, for even roots too
 * ((-12)^(1/4) = (-3)^(1/4) Sqrt[2], (-16)^(1/4) = 2 (-1)^(1/4)); a square
 * root is I^p (n/d)^(p/2), and a negative exponent is (-1)^(p/q) |n/d|^(p/q)
 * (power_negbase_negexp).  Returns the evaluated
 * result; NULL with *stays when Power[n/d, p/q] is already canonical, NULL
 * alone when this does not apply. */
static bool int_power_representable(const mpz_t b, uint64_t e);
static Expr* int_power_overflow(void);

static Expr* power_radcanon(int64_t n, int64_t d, int64_t p, int64_t q, bool* stays) {
    *stays = false;
    if (q <= 1 || d <= 0 || n == 0 || n == INT64_MIN) return NULL;
    if (n < 0 && q == 2) {
        /* (-r)^(p/2) = I^p r^(p/2) for r > 0 and any integer p (principal
         * branch: arg(-r) = Pi); p is odd */
        if (n == -1 && d == 1) return NULL;
        int64_t pm = ((p % 4) + 4) % 4;
        Expr* ip = make_complex(expr_new_integer(0), expr_new_integer(pm == 1 ? 1 : -1));
        Expr* mag = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ make_rational(-n, d), make_rational(p, q) }, 2);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ ip, mag }, 2));
    }
    if (n == -1 && d == 1) return NULL;
    if (n < 0 && p < 0) return power_negbase_negexp(-n, d, p, q);
    if (n == 1 && d == 1) return NULL;
    enum { RC_MAX_P = 64 };
    int64_t pr[RC_MAX_P], ex[RC_MAX_P];
    int np;
    mpq_t e, coef_re, coef_im, t;
    mpq_inits(e, coef_re, coef_im, t, NULL);
    mpq_set_si(e, p, (unsigned long)q);
    mpq_canonicalize(e);
    mpq_set_ui(coef_re, 1, 1);
    if (n < 0 && p >= q) {
        /* (n/d)^k out, k = floor(p/q) */
        int64_t k = p / q;
        mpz_t a, b;
        mth_mpz_init_set_i64(a, n);
        mth_mpz_init_set_i64(b, d);
        /* (n/d)^k for a user k: (-12)^(3000000000001/3) asked mpz_pow_ui for
         * a 10^12-th power and GMP killed the process.  Past what can be held
         * the whole power overflows, as an integer power does. */
        if (!int_power_representable(a, (uint64_t)k) || !int_power_representable(b, (uint64_t)k)) {
            mpz_clear(a); mpz_clear(b);
            mpq_clears(e, coef_re, coef_im, t, NULL);
            return int_power_overflow();
        }
        mpz_pow_ui(a, a, (unsigned long)k);
        mpz_pow_ui(b, b, (unsigned long)k);
        mpq_set_num(coef_re, a);
        mpq_set_den(coef_re, b);
        mpq_canonicalize(coef_re);
        mpz_clear(a); mpz_clear(b);
        mpq_set_si(t, k, 1);
        mpq_sub(e, e, t);
    }
    RcAtoms at;
    rc_atoms_init(&at);
    mpz_t v;
    mpz_init(v);
    for (int side = 0; side < 2; side++) {
        int64_t m = side == 0 ? (n < 0 ? -n : n) : d;
        if (m <= 1) continue;
        if (power_factor_int64(m, pr, ex, RC_MAX_P, &np)) {
            for (int i = 0; i < np; i++) {
                mth_mpz_set_i64(v, pr[i]);
                mpq_set_si(t, ex[i], 1);
                mpq_mul(t, t, e);
                if (side) mpq_neg(t, t);
                rc_atoms_add(&at, v, t);
            }
        } else {
            mth_mpz_set_i64(v, m);
            mpq_set(t, e);
            if (side) mpq_neg(t, t);
            rc_atoms_add(&at, v, t);
        }
    }
    Expr** F = NULL;
    size_t nf = rc_canonical(&at, coef_re, coef_im, n < 0 ? (const mpq_t*)&e : NULL, &F);
    rc_atoms_clear(&at);
    mpz_clear(v);
    mpq_clears(e, coef_re, coef_im, t, NULL);

    Expr* self = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ make_rational(n, d), make_rational(p, q) }, 2);
    bool same = nf == 1 && expr_eq(F[0], self);
    expr_free(self);
    if (same) {
        expr_free(F[0]);
        free(F);
        *stays = true;
        return NULL;
    }
    Expr* r = nf == 0 ? expr_new_integer(1)
            : nf == 1 ? F[0]
            : expr_new_function(expr_new_symbol(SYM_Times), F, nf);
    free(F);
    return eval_and_free(r);
}

/* Returns true when Power[f, p/q] is guaranteed to evaluate to a pure
 * rational coefficient with no remaining q-th-power radical. Used to
 * gate distribution of Power[Times[positives], p/q]: we distribute only
 * when at least one factor cleanly extracts to a rational (the
 * remaining radicals on other factors then rejoin canonically). This
 * matches Mathematica's behaviour for Sqrt[4 Pi] -> 2 Sqrt[Pi] (4 is a
 * perfect square) while leaving (4 Pi)^(2/3) alone (4 has no cube
 * factor). The predicate intentionally rejects Power[B, E] factors --
 * even though composition always works, distributing on Power-only
 * factors with no clean rational extraction would split forms like
 * Sqrt[2^a 3^a] into Sqrt[2^a] Sqrt[3^a], which is neither shorter nor
 * more canonical. */
static bool factor_fully_reduces_under_q(Expr* f, int64_t q) {
    if (f->type == EXPR_INTEGER) {
        int64_t n = f->data.integer;
        if (n <= 0) return false;
        if (n == 1) return true;
        int64_t m, r;
        factor_out_kth_power(n, q, &m, &r);
        return (r == 1);
    }
    int64_t n, d;
    if (is_rational(f, &n, &d)) {
        if (n <= 0) return false;
        int64_t m, r;
        factor_out_kth_power(n, q, &m, &r);
        if (r != 1) return false;
        factor_out_kth_power(d, q, &m, &r);
        return (r == 1);
    }
    return false;
}

/* Companion gate for Power[positive_base, p'/q'] factors inside
 * Power[Times[positives], p_out/q_out].  Triggers distribution when
 * composing the outer exponent with the inner exponent introduces no
 * new radical complexity, i.e. the composed exponent's reduced
 * denominator is at most q' (the inner radical's denominator).
 *
 * Composed exponent = (p' * p_out) / (q' * q_out).  After gcd
 * reduction the denominator is (q' * q_out) / gcd(|p' * p_out|,
 * q' * q_out).  Bounded above by q' iff q_out divides |p' * p_out|.
 *
 * Examples (assuming positive base):
 *   Sqrt[Power[2, -2/3]]   -> q_out=2, p_out=1, p'=-2, q'=3
 *     |p' * p_out| = 2, 2 mod 2 = 0 -> composes (-> Power[2, -1/3])
 *   Sqrt[Power[3, 1/2]]    -> q_out=2, p_out=1, p'=1,  q'=2
 *     |p' * p_out| = 1, 1 mod 2 = 1 -> rejects (would introduce 4th root)
 *
 * This lets `Sqrt[k/2^(2/3)]` distribute for any positive `k` (e.g.
 * `k = 1/3` or `k = Pi`), via the clean composition of the Power
 * factor, while preserving Mathematica-faithful behaviour of leaving
 * `Sqrt[2 Sqrt[3]]` and `Sqrt[2 Pi]` alone. */
static bool power_factor_composes_cleanly(Expr* f,
                                          int64_t p_out, int64_t q_out) {
    if (f->type != EXPR_FUNCTION) return false;
    if (!f->data.function.head
        || f->data.function.head->type != EXPR_SYMBOL
        || f->data.function.head->data.symbol.name != SYM_Power
        || f->data.function.arg_count != 2) return false;
    Expr* b = f->data.function.args[0];
    Expr* e = f->data.function.args[1];
    if (!is_known_positive_pwr(b)) return false;
    int64_t pi, qi;
    if (!is_rational(e, &pi, &qi)) return false;
    if (qi <= 1) return false;
    int64_t abs_p  = pi < 0 ? -pi : pi;
    int64_t abs_po = p_out < 0 ? -p_out : p_out;
    /* Overflow-safe |p' * p_out|; bail to false on overflow. */
    if (abs_p != 0 && abs_po != 0 && abs_po > INT64_MAX / abs_p) return false;
    int64_t prod = abs_p * abs_po;
    return q_out > 0 && (prod % q_out == 0);
}

/* Given positive n_in > 1, decide whether n_in = b^k for some integer
 * b >= 2 and k >= 2. On true, fills b_out with the smallest such b
 * (equivalently the largest such k) and *k_out with that k.
 *
 * Algorithm: mpz_perfect_power_p gives the fast yes/no, then we
 * iteratively factor a prime out of the exponent by checking
 * mpz_root for small primes. Each successful iteration shrinks
 * mpz_sizeinbase(cur, 2) by a factor of >= p, so total work is
 * O(log(n) * log^2(n)) bit operations -- well below the cost of
 * the radical extraction below. Restricted to positive n: negative
 * perfect powers (like -8 = (-2)^3) are NOT unified because
 * (-n)^(p/q) ≠ ((-n)^(1/k))^(kp/q) in general on the principal branch
 * (e.g., (-8)^(1/6) is not (-2)^(1/2)).
 *
 * The prime table covers k_total up to 127 in a single factor; for
 * inputs requiring larger primes (mpz_perfect_power_p says yes but
 * none of these primes works) the function returns whatever k_total
 * was accumulated, which may be less than maximal. This is sound but
 * occasionally suboptimal; in practice every k_total reachable from
 * a 64-bit base is well below 64. */
static bool find_min_perfect_base(const mpz_t n_in, mpz_t b_out, int64_t* k_out) {
    if (mpz_sgn(n_in) <= 0) return false;
    if (mpz_cmp_ui(n_in, 1) <= 0) return false;
    /* GMP's mpz_perfect_power_p allocates working scratch (partly via alloca on
     * the C stack) proportional to the operand size.  A pathologically large
     * radicand — e.g. one produced while expanding a high-degree corpus
     * integrand carrying large coefficients — can overflow the stack inside
     * GMP and crash the process.  No realistic radical simplification needs a
     * base this large, so decline the perfect-power reduction above a generous
     * bit-size cap (the radical is simply left unreduced). */
    if (mpz_sizeinbase(n_in, 2) > 200000) return false;
    if (!mpz_perfect_power_p(n_in)) return false;

    static const unsigned long primes[] = {
        2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
        101,103,107,109,113,127
    };
    const size_t n_primes = sizeof(primes) / sizeof(primes[0]);

    mpz_t cur, root;
    mpz_init_set(cur, n_in);
    mpz_init(root);
    int64_t k_total = 1;

    bool reduced = true;
    while (reduced) {
        reduced = false;
        for (size_t i = 0; i < n_primes; i++) {
            unsigned long p = primes[i];
            /* If cur < 2^p then cur cannot be a p-th power of an int >= 2. */
            if (mpz_sizeinbase(cur, 2) <= p) break;
            if (mpz_root(root, cur, p)) {
                /* Guard against k_total overflow (only triggered by absurdly
                 * large exponents -- for safety, stop and return current). */
                if (k_total > INT64_MAX / (int64_t)p) break;
                mpz_set(cur, root);
                k_total *= (int64_t)p;
                reduced = true;
                break;
            }
        }
    }

    bool found = (k_total >= 2);
    if (found) { mpz_set(b_out, cur); *k_out = k_total; }
    mpz_clear(cur);
    mpz_clear(root);
    return found;
}

/* True when |b|^e is representable as an mpz: GMP holds at most INT_MAX limbs
 * and takes the exponent as an unsigned long (32 bits on LLP64 Windows); past
 * either bound mpz_pow_ui aborts the process ("gmp: overflow in mpz type").
 * |b| <= 1 is always representable (0, +-1 to any power). Same bound as
 * BitShiftLeft's bitshift_count_representable. */
static bool int_power_representable(const mpz_t b, uint64_t e) {
    if (mpz_cmpabs_ui(b, 1) <= 0) return true;
    if (e > (uint64_t)ULONG_MAX) return false;
    uint64_t bits = (uint64_t)mpz_sizeinbase(b, 2);
    uint64_t cap = (uint64_t)INT_MAX * GMP_NUMB_BITS;
    if (e > cap / bits) return false;
    /* Representable in GMP's format is not the same as computable: a power
     * whose limbs exceed the machine's physical memory (mth_alloc_ok) can
     * only thrash, so it overflows too.  e * bits <= cap: no wrap. */
    return mth_alloc_ok((int64_t)((e * (bits - 1)) / 8 + 1), 1, NULL);
}

/* General::ovfl and Overflow[]: an exact integer power past GMP's range. */
static Expr* int_power_overflow(void) {
    mth_message("General", "ovfl", "Overflow occurred in computation.");
    return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
}

/* General::unfl and Underflow[] (-Underflow[] when `neg`): the reciprocal of
 * such a power, a nonzero magnitude below every representable one. It was
 * Overflow[] -- 2^(-2^40) the same as 2^(2^40) -- or left unevaluated for a
 * BigInt exponent. Signed as the D5 decision signs Underflow[]. */
static Expr* int_power_underflow(bool neg) {
    mth_message("General", "unfl", "Underflow occurred in computation.");
    Expr* u = expr_new_function(expr_new_symbol(SYM_Underflow), NULL, 0);
    if (!neg) return u;
    Expr* a[2] = { expr_new_integer(-1), u };
    return expr_new_function(expr_new_symbol(SYM_Times), a, 2);
}

/* |base|^|exp| with base's sign carried when exp is odd, as a normalised
 * Integer/BigInt -- or, for exp < 0, the canonical reciprocal (denominator
 * positive: (-3)^-41 is -1/3^41, never Rational[1, -3^41]). Overflow[] past
 * the representable range. */
/* A real number leaf (Integer, BigInt, Rational of any width, Real, MPFR) as
 * a correctly rounded double for the machine-complex Power fallback; 0 for
 * anything else (the old reading's default). */
static double power_machine_part(const Expr* e) {
    double v;
    if (numeric_machine_value(e, &v)) return v;
#ifdef USE_MPFR
    if (e && e->type == EXPR_MPFR) return mpfr_get_d(e->data.mpfr, MPFR_RNDN);
#endif
    return 0.0;
}

#ifdef USE_MPFR   /* its one caller is MPFR-only; unused otherwise (-Werror) */
/* A machine Real, or a Complex with a machine Real part: the operand that
 * makes a Power machine precision under contagion. */
static bool power_has_machine_real(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
    Expr *re, *im;
    return is_complex((Expr*)e, &re, &im)
        && (re->type == EXPR_REAL || im->type == EXPR_REAL);
}
#endif

#ifdef USE_MPFR
/* Contagion of one Power operand (consumed) to machine precision: a machine
 * Real when the value fits a normal double, else -- a real MPFR outside the
 * double range -- the same value rounded to 53 bits. Sets *changed when it
 * altered anything. Non-MPFR operands pass through. */
static Expr* power_operand_to_machine(Expr* e, bool* changed) {
    if (!numeric_expr_is_mpfr(e)) return e;
    e = numeric_lower_mpfr_to_machine(e);
    if (!numeric_expr_is_mpfr(e)) { *changed = true; return e; }
    if (e->type == EXPR_MPFR && mpfr_get_prec(e->data.mpfr) > DBL_MANT_DIG) {
        Expr* m = expr_new_mpfr_bits(DBL_MANT_DIG);
        if (m) {
            mpfr_set(m->data.mpfr, e->data.mpfr, MPFR_RNDN);
            expr_free(e);
            *changed = true;
            return m;
        }
    }
    return e;
}
#endif

static Expr* bigint_pow(const Expr* base, int64_t exp) {
    mpz_t b, r;
    expr_to_mpz(base, b);
    uint64_t mag = exp < 0 ? (uint64_t)0 - (uint64_t)exp : (uint64_t)exp;
    if (!int_power_representable(b, mag)) {
        bool neg = mpz_sgn(b) < 0 && (mag & 1u);
        mpz_clear(b);
        return exp < 0 ? int_power_underflow(neg) : int_power_overflow();
    }
    mpz_init(r);
    mpz_pow_ui(r, b, (unsigned long)mag);
    mpz_clear(b);
    Expr* result;
    if (exp < 0) {
        mpz_t one;
        mpz_init_set_ui(one, 1);
        result = make_rational_mpz(one, r);   /* NULL only for 0^-n */
        mpz_clear(one);
    } else {
        result = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
    }
    mpz_clear(r);
    return result;
}

Expr* make_power(Expr* base, Expr* exp) {
    Expr* args[2] = { base, exp };
    return expr_new_function(expr_new_symbol(SYM_Power), args, 2);
}

static bool is_head_call(Expr* e, const char* sym, size_t argc) {
    return head_is(e, sym) && e->data.function.arg_count == argc;
}

/* Cancel Log inside a Power exponent:
 *   Exp[c Log[a]]                  -> a^c                   (base == E)
 *   Power[base, c Log[base, a]]    -> a^c                   (general)
 *
 * Internally Log[b, a] is represented as Log[a] * Log[b]^(-1), so case 2
 * reduces to matching Log[a] * Power[Log[base], -1] among the exponent's
 * Times-factors. We require exactly one Log[a] factor and, when base != E,
 * exactly one matching Power[Log[base], -1] factor; the remaining factors
 * become the coefficient c in the rewritten Power[a, c]. */
static Expr* simplify_exp_log(Expr* base, Expr* exp) {
    bool exp_is_times = exp->type == EXPR_FUNCTION &&
                        exp->data.function.head->type == EXPR_SYMBOL &&
                        exp->data.function.head->data.symbol.name == SYM_Times;
    size_t nf = exp_is_times ? exp->data.function.arg_count : 1;
    Expr** factors = exp_is_times ? exp->data.function.args : &exp;

    bool base_is_E = (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E);

    int log_idx = -1;
    Expr* a = NULL;
    for (size_t i = 0; i < nf; i++) {
        if (!is_head_call(factors[i], SYM_Log, 1)) continue;
        log_idx = (int)i;
        a = factors[i]->data.function.args[0];
        break;
    }
    if (log_idx < 0) return NULL;

    int inv_log_idx = -1;
    if (!base_is_E) {
        for (size_t i = 0; i < nf; i++) {
            if ((int)i == log_idx) continue;
            Expr* f = factors[i];
            if (!is_head_call(f, SYM_Power, 2)) continue;
            Expr* ib = f->data.function.args[0];
            Expr* ie = f->data.function.args[1];
            if (!(ie->type == EXPR_INTEGER && ie->data.integer == -1)) continue;
            if (!is_head_call(ib, SYM_Log, 1)) continue;
            if (!expr_eq(ib->data.function.args[0], base)) continue;
            inv_log_idx = (int)i;
            break;
        }
        if (inv_log_idx < 0) return NULL;
    }

    Expr* coeff;
    if (!exp_is_times) {
        coeff = expr_new_integer(1);
    } else {
        Expr** rest = malloc(sizeof(Expr*) * nf);
        size_t kept = 0;
        for (size_t i = 0; i < nf; i++) {
            if ((int)i == log_idx) continue;
            if ((int)i == inv_log_idx) continue;
            rest[kept++] = expr_copy(factors[i]);
        }
        if (kept == 0) {
            free(rest);
            coeff = expr_new_integer(1);
        } else if (kept == 1) {
            coeff = rest[0];
            free(rest);
        } else {
            coeff = expr_new_function(expr_new_symbol(SYM_Times), rest, kept);
            free(rest);
        }
    }

    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_copy(a), coeff }, 2));
}

/* Exp#3: E^(c1 Log[a1] + ... + rest) -> a1^c1 ... E^rest, for the sum terms
 * that are Log[a] or (exact rational) * Log[a] with a an exact number:
 * E^(Log[2] + Log[3]) = 6 and E^(2 + Log[3]) = 3 E^2, as in the reference.
 * Only base E: 2^(x + Log[3]) has no such split.  NULL when no term splits. */
static Expr* split_exp_log_sum(Expr* base, Expr* exp) {
    if (!(base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E)) return NULL;
    if (!head_is(exp, SYM_Plus)) return NULL;
    size_t n = exp->data.function.arg_count;
    Expr** factors = malloc(sizeof(Expr*) * (n + 1));
    Expr** rest = malloc(sizeof(Expr*) * n);
    size_t nf = 0, nr = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* t = exp->data.function.args[i];
        Expr* lg = NULL;
        Expr* c = NULL;
        int64_t rn, rd;
        if (is_head_call(t, SYM_Log, 1)) lg = t;
        else if (is_head_call(t, SYM_Times, 2) && is_rational(t->data.function.args[0], &rn, &rd)
                 && is_head_call(t->data.function.args[1], SYM_Log, 1)) {
            c = t->data.function.args[0];
            lg = t->data.function.args[1];
        }
        /* Only a Log of an exact number splits off: a symbolic one would undo
         * the exp-log normal form E^(g Log[f]) the limit and integration
         * engines build (Gruntz's rewrite of f^g), and they cycle. */
        if (lg && !(expr_is_numeric_quantity(lg->data.function.args[0]) &&
                    !arg_is_inexact(lg->data.function.args[0])))
            lg = NULL;
        if (lg) {
            Expr* a = expr_copy(lg->data.function.args[0]);
            factors[nf++] = c ? make_power(a, expr_copy(c)) : a;
        } else {
            rest[nr++] = expr_copy(t);
        }
    }
    if (nf == 0) {
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(rest);
        free(factors);
        return NULL;
    }
    Expr* rexp = nr == 1 ? rest[0] : expr_new_function(expr_new_symbol(SYM_Plus), rest, nr);
    free(rest);
    factors[nf++] = make_power(expr_new_symbol(SYM_E), rexp);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
    free(factors);
    return eval_and_free(prod);
}

/* Decode a scalar exponent Expr into a (re, im) pair for the NDArray power fast
 * path: Integer/Real/BigInt/Rational/MPFR → real, Complex[re, im] with numeric
 * parts → complex. A rational exponent decodes to its machine-precision value
 * (an NDArray is a machine-float buffer, so there is no exactness to preserve):
 * this is what routes Sqrt[NDArray] = NDArray^(1/2) and NDArray^(p/q) through
 * the C power loop instead of the generic Power that renames x^(1/2) → Sqrt[x].
 * Returns false for anything symbolic, which falls through to symbolic Power. */
bool power_scalar_components(const Expr* e, double* re, double* im) {
    int64_t rn, rd;
    *im = 0.0;
    if (e->type == EXPR_INTEGER) { *re = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *re = e->data.real; return true; }
    if (e->type == EXPR_BIGINT)  { *re = numeric_mpz_to_double(e->data.bigint); return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true; }
#endif
    if (is_rational(e, &rn, &rd)) { *re = (double)rn / (double)rd; return true; }
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        double ar, br;
        if ((a->type == EXPR_INTEGER ? (ar = (double)a->data.integer, true)
             : a->type == EXPR_REAL  ? (ar = a->data.real, true) : false) &&
            (b->type == EXPR_INTEGER ? (br = (double)b->data.integer, true)
             : b->type == EXPR_REAL  ? (br = b->data.real, true) : false)) {
            *re = ar; *im = br; return true;
        }
    }
    return false;
}

/* Exact numerator and denominator of an Integer, BigInt or Rational base
 * (num/den reduced, den > 0); false for anything else. Initialises num/den
 * only on success. */
static bool power_exact_rational_parts(const Expr* b, mpz_t num, mpz_t den) {
    if (b->type == EXPR_INTEGER || b->type == EXPR_BIGINT) {
        expr_to_mpz(b, num);
        mpz_init_set_ui(den, 1);
        return true;
    }
    if (b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL &&
        b->data.function.head->data.symbol.name == SYM_Rational &&
        b->data.function.arg_count == 2 &&
        expr_is_integer_like(b->data.function.args[0]) &&
        expr_is_integer_like(b->data.function.args[1])) {
        expr_to_mpz(b->data.function.args[0], num);
        expr_to_mpz(b->data.function.args[1], den);
        return true;
    }
    return false;
}

/* Times[k, rest] for an exact rational k, unevaluated (the caller evaluates
 * the whole result). rest is borrowed. */
static Expr* power_scaled_exponent(const mpz_t kn, const mpz_t kd, Expr* rest) {
    Expr* k = make_rational_mpz(kn, kd);
    return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ k, expr_copy(rest) }, 2);
}

/* An exact rational base under a symbolic exponent, in the reference's normal
 * forms. FeynCalc's Feynman parametrisation compares against these (4^(-D/2)
 * must meet 2^(-D) in the same sum). With e symbolic (not an explicit number;
 * Pi and Sqrt[2] count as symbolic) and c = p/q, q > 1:
 *
 *   (1/n)^e         -> n^(-e)                 (1/4)^(2 - 2 e) = 4^(-2 + 2 e)
 *   (a/b)^(-r)      -> (b/a)^r      for a < b (2/3)^(-x) = (3/2)^x; (4/3)^(-x) stays
 *   b^(c r)         -> R^(p r)      when R = b^(1/q) is exact (8^(2x/3) = 2^(2x),
 *                                   (2^70)^(x/2) = 34359738368^x); R < 1 flips
 *                                   to (1/R)^(-p r)
 *   b^(c r)         -> R^(K c r)    when b = R^K with every prime to the same
 *                                   power K (64^(x/4) = 2^(3x/2), 1000^(x/2) =
 *                                   10^(3x/2)); R < 1 flips likewise
 *   b^(c r)         -> prod p^(k c r) otherwise, with p^(k c) written (p^m)^r
 *                                   when k c = m is an integer (12^(D/2) =
 *                                   2^D 3^(D/2), 72^(x/2) = 2^(3x/2) 3^x);
 *                                   Times then merges equal exponents
 *   (-b)^(c r)      -> I^(p r) b^(c r)        for q = 2 ((-3)^(x/2) = I^x 3^(x/2),
 *                                   (-1)^(x/2) = I^x), and (-1)^(c r) b'
 *                                   for q > 2 only when b^(c r) itself
 *                                   rewrites ((-8)^(x/3) = (-1)^(x/3) 2^x,
 *                                   (-6)^(x/3) stays)
 *
 * A squarefree b (every prime to the first power: 6^(x/2), (2/3)^(x/2)) and
 * an integer c (4^(2x)) stay. Every identity holds on the principal branch
 * because the bases are positive reals ((-1)^z = I^(2z) is principal too).
 * Returns NULL when nothing applies. The result is unevaluated. */
static Expr* power_rational_base_symbolic_exp(Expr* base, Expr* exp) {
    if (expr_is_numeric_like(exp)) return NULL;
    if (exp->type == EXPR_SYMBOL &&
        (exp->data.symbol.name == SYM_Infinity || exp->data.symbol.name == SYM_ComplexInfinity ||
         exp->data.symbol.name == SYM_Indeterminate))
        return NULL;
    if (head_is(exp, SYM_DirectedInfinity) || head_is(exp, SYM_Complex)) return NULL;

    mpz_t num, den;
    if (!power_exact_rational_parts(base, num, den)) return NULL;
    Expr* out = NULL;
    int sgn = mpz_sgn(num);
    if (sgn == 0) { mpz_clear(num); mpz_clear(den); return NULL; }

    /* The exponent's rational coefficient p/q (q > 1) and the rest. */
    int64_t cp = 0, cq = 1;
    const Expr* c0 = NULL;
    Expr* rest = NULL;
    if (head_is(exp, SYM_Times) && exp->data.function.arg_count >= 2) {
        c0 = exp->data.function.args[0];
        if (is_rational(c0, &cp, &cq) && (cq > 1 || cp == -1)) {
            size_t n = exp->data.function.arg_count;
            if (n == 2) rest = expr_copy(exp->data.function.args[1]);
            else {
                Expr** ra = malloc(sizeof(Expr*) * (n - 1));
                for (size_t i = 1; i < n; i++) ra[i - 1] = expr_copy(exp->data.function.args[i]);
                rest = expr_new_function(expr_new_symbol(SYM_Times), ra, n - 1);
                free(ra);
            }
        } else {
            cp = 0; cq = 1;
        }
    }

    if (sgn > 0 && mpz_cmp_ui(num, 1) == 0 && mpz_cmp_ui(den, 1) > 0) {
        /* (1/n)^e -> n^(-e) */
        Expr* ne = expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){ expr_new_integer(-1), expr_copy(exp) }, 2);
        out = expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ expr_bigint_normalize(expr_new_bigint_from_mpz(den)), ne }, 2);
        goto done;
    }
    if (!rest) goto done;

    if (sgn > 0 && cq == 1) {
        /* cp == -1: (a/b)^(-r) -> (b/a)^r for a < b. */
        if (mpz_cmp(num, den) < 0)
            out = expr_new_function(expr_new_symbol(SYM_Power),
                                    (Expr*[]){ make_rational_mpz(den, num), expr_copy(rest) }, 2);
        goto done;
    }
    if (cq == 1) goto done;

    if (sgn < 0) {
        /* Split off (-1)^(c r). */
        mpz_t pn;
        mpz_init(pn);
        mpz_neg(pn, num);
        Expr* pos = make_rational_mpz(pn, den);
        mpz_clear(pn);
        Expr* pos_rw = power_rational_base_symbolic_exp(pos, exp);
        Expr* sign_part = NULL;
        if (cq == 2) {
            Expr* pe = expr_new_function(expr_new_symbol(SYM_Times),
                                         (Expr*[]){ expr_new_integer(cp), expr_copy(rest) }, 2);
            sign_part = expr_new_function(expr_new_symbol(SYM_Power),
                                          (Expr*[]){ expr_new_symbol(SYM_I), pe }, 2);
        } else if (pos_rw) {
            sign_part = expr_new_function(expr_new_symbol(SYM_Power),
                                          (Expr*[]){ expr_new_integer(-1), expr_copy(exp) }, 2);
        }
        if (sign_part) {
            Expr* mag = pos_rw ? pos_rw
                               : expr_new_function(expr_new_symbol(SYM_Power),
                                                   (Expr*[]){ expr_copy(pos), expr_copy(exp) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ sign_part, mag }, 2);
        } else if (pos_rw) {
            expr_free(pos_rw);
        }
        expr_free(pos);
        goto done;
    }
    if (mpz_cmp_ui(num, 1) == 0 && mpz_cmp_ui(den, 1) == 0) goto done;

    {
        /* Exact q-th root R of num/den. */
        mpz_t rn, rd, kn, kd;
        mpz_inits(rn, rd, kn, kd, NULL);
        /* mpz_root takes an `unsigned long` (32 bits on LLP64).  An index past
         * it has no exact root of num/den != 1 (that needs num or den >= 2^cq),
         * so such a cq is simply "not exact" rather than truncated. */
        if (mth_u64_fits_ulong((uint64_t)cq)
            && mpz_root(rn, num, (unsigned long)cq) && mpz_root(rd, den, (unsigned long)cq)) {
            bool flip = mpz_cmp(rn, rd) < 0;
            mth_mpz_set_i64(kn, flip ? -cp : cp);
            mpz_set_ui(kd, 1);
            Expr* rb = flip ? make_rational_mpz(rd, rn) : make_rational_mpz(rn, rd);
            out = expr_new_function(expr_new_symbol(SYM_Power),
                                    (Expr*[]){ rb, power_scaled_exponent(kn, kd, rest) }, 2);
            mpz_clears(rn, rd, kn, kd, NULL);
            goto done;
        }
        mpz_clears(rn, rd, kn, kd, NULL);
    }

    if (mpz_fits_slong_p(num) && mpz_fits_slong_p(den)) {
        enum { MAXP = 64 };
        int64_t pr[2 * MAXP], ex[2 * MAXP];
        int nn = 0, nd = 0;
        if (!power_factor_int64((int64_t)mpz_get_si(num), pr, ex, MAXP, &nn) ||
            !power_factor_int64((int64_t)mpz_get_si(den), pr + nn, ex + nn, MAXP, &nd))
            goto done;
        int np = nn + nd;
        for (int i = nn; i < np; i++) ex[i] = -ex[i];
        int64_t K = 0;
        bool same = true, squarefree = true;
        for (int i = 0; i < np; i++) {
            int64_t a = ex[i] < 0 ? -ex[i] : ex[i];
            if (a != 1) squarefree = false;
            if (i > 0 && a != K) same = false;
            K = a;
        }
        if (np == 0 || squarefree) goto done;

        mpz_t rn, rd, kn, kd, pz;
        mpz_inits(rn, rd, kn, kd, pz, NULL);
        if (same) {
            /* num/den = R^K, R = prod p^(sign k). */
            mpz_set_ui(rn, 1);
            mpz_set_ui(rd, 1);
            for (int i = 0; i < np; i++) mth_mpz_mul_i64(ex[i] > 0 ? rn : rd, ex[i] > 0 ? rn : rd, pr[i]);
            bool flip = mpz_cmp(rn, rd) < 0;
            mth_mpz_set_i64(kn, flip ? -K * cp : K * cp);
            mth_mpz_set_i64(kd, cq);
            Expr* rb = flip ? make_rational_mpz(rd, rn) : make_rational_mpz(rn, rd);
            out = expr_new_function(expr_new_symbol(SYM_Power),
                                    (Expr*[]){ rb, power_scaled_exponent(kn, kd, rest) }, 2);
        } else {
            Expr** fs = malloc(sizeof(Expr*) * (size_t)np);
            for (int i = 0; i < np; i++) {
                /* m = k c = k p / q */
                mth_mpz_set_i64(kn, ex[i]);
                mth_mpz_mul_i64(kn, kn, cp);
                mth_mpz_set_i64(kd, cq);
                mpz_gcd(pz, kn, kd);
                mpz_divexact(kn, kn, pz);
                mpz_divexact(kd, kd, pz);
                mth_mpz_set_i64(pz, pr[i]);
                if (mpz_cmp_ui(kd, 1) == 0 && mpz_cmpabs_ui(kn, 64) <= 0) {
                    /* (p^|m|)^(sign(m) r); a larger |m| keeps p^(m r) */
                    int s = mpz_sgn(kn);
                    mpz_abs(kn, kn);
                    mpz_pow_ui(pz, pz, mpz_get_ui(kn));
                    mpz_set_si(kn, s);
                }
                fs[i] = expr_new_function(expr_new_symbol(SYM_Power),
                                          (Expr*[]){ expr_bigint_normalize(expr_new_bigint_from_mpz(pz)),
                                                     power_scaled_exponent(kn, kd, rest) }, 2);
            }
            out = expr_new_function(expr_new_symbol(SYM_Times), fs, (size_t)np);
            free(fs);
        }
        mpz_clears(rn, rd, kn, kd, pz, NULL);
    }

done:
    if (rest) expr_free(rest);
    mpz_clear(num);
    mpz_clear(den);
    return out;
}

/* Integer base to a machine-integer exponent e != 0: the exact power, a
 * BigInt on overflow, or (e < 0) the reciprocal Rational.  NULL only when the
 * bignum power fails or e == 0 (left to the caller's 0^0 / x^0 handling). */
static Expr* power_int_int(const Expr* base, int64_t e) {
    int64_t b = base->data.integer;
    if (e > 0) {
        bool overflow = false;
        int64_t res_val = ipow(b, e, &overflow);
        if (overflow) return bigint_pow(base, e);
        return expr_new_integer(res_val);
    }
    if (e < 0) {
        bool overflow = false;
        int64_t res_val = ipow(b, -e, &overflow);
        if (overflow) return bigint_pow(base, e);   /* canonical reciprocal */
        return make_rational(1, res_val);
    }
    return NULL;
}

/* A machine Rational (or Integer) base to a machine-integer exponent e != 0,
 * in int64 arithmetic; NULL on overflow (the bignum path below takes it). */
static Expr* power_rational_int(const Expr* base, int64_t e) {
    int64_t bn, bd;
    if (!is_rational(base, &bn, &bd) || e == 0) return NULL;
    bool overflow = false;
    if (e > 0) {
        int64_t res_n = ipow(bn, e, &overflow);
        int64_t res_d = ipow(bd, e, &overflow);
        if (!overflow) return make_rational(res_n, res_d);
    } else {
        int64_t res_n = ipow(bn, -e, &overflow);
        int64_t res_d = ipow(bd, -e, &overflow);
        if (!overflow) return make_rational(res_d, res_n);
    }
    return NULL;
}

/* b^Infinity (pos) or b^-Infinity (!pos) for a finite numeric base b that is
 * not the literal 0 or 1 (those, and infinite bases, are handled by the
 * preprocessing table in builtin_power).  b^-Infinity is (1/b)^Infinity, so
 * the answer turns on the CERTIFIED sign of |b| - 1 (flipped for -Infinity):
 *   |b| < 1  -> 0
 *   |b| > 1  -> Infinity for a positive real b, ComplexInfinity otherwise
 *   |b| = 1  -> Indeterminate (Infinity::indet): (-1)^Infinity, I^Infinity
 * NULL (unevaluated) for a symbolic base or a sign that cannot be proven.
 * Power#1 of the 2026-11 audit: 2^Infinity, E^-Infinity, ... stayed
 * unevaluated. */
static Expr* power_finite_base_infinity(Expr* base, bool pos) {
    if (!expr_is_numeric_quantity(base)) return NULL;
    int sb;
    int kb = numeric_certified_real_sign(base, &sb);   /* 1 real, 0 non-real */
    if (kb < 0 || (kb == 1 && sb == 0)) return NULL;
    Expr* absb = eval_and_free(expr_new_function(expr_new_symbol(SYM_Abs),
                                                 (Expr*[]){ expr_copy(base) }, 1));
    Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                              (Expr*[]){ absb, expr_new_integer(-1) }, 2));
    int sd;
    int kd = numeric_certified_real_sign(d, &sd);
    expr_free(d);
    if (kd != 1) return NULL;
    if (!pos) sd = -sd;
    if (sd < 0) return expr_new_integer(0);
    if (sd > 0) return expr_new_symbol(kb == 1 && sb > 0 ? SYM_Infinity : SYM_ComplexInfinity);
    char* sbase = expr_to_string(base);
    bool atom = sbase != NULL;                       /* parenthesise unless alphanumeric */
    for (const char* q = sbase; q && *q && atom; q++)
        atom = (*q >= '0' && *q <= '9') || (*q >= 'a' && *q <= 'z') || (*q >= 'A' && *q <= 'Z');
    mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
            atom ? "Indeterminate expression %s^%s encountered."
                 : "Indeterminate expression (%s)^%s encountered.", sbase ? sbase : "?",
            pos ? "Infinity" : "-Infinity");
    free(sbase);
    return expr_new_symbol(SYM_Indeterminate);
}

/* The principal square root of the Gaussian integer re + im I when it is a
 * Gaussian integer itself, else NULL.  im != 0.  See builtin_power. */
static Expr* power_gaussian_sqrt(Expr* re, Expr* im) {
    mpz_t a, b, n2, n, t, x, y;
    mpz_inits(a, b, n2, n, t, x, y, NULL);
    Expr* out = NULL;
    expr_to_mpz(re, a);
    expr_to_mpz(im, b);
    if (mpz_sgn(b) == 0) goto done;
    mpz_mul(n2, a, a);
    mpz_addmul(n2, b, b);
    if (!mpz_perfect_square_p(n2)) goto done;
    mpz_sqrt(n, n2);
    mpz_add(t, n, a);                       /* N + a = 2 x^2 */
    if (!mpz_even_p(t)) goto done;
    mpz_divexact_ui(t, t, 2);
    if (!mpz_perfect_square_p(t)) goto done;
    mpz_sqrt(x, t);
    mpz_sub(t, n, a);                       /* N - a = 2 y^2 */
    mpz_divexact_ui(t, t, 2);
    if (!mpz_perfect_square_p(t)) goto done;
    mpz_sqrt(y, t);
    if (mpz_sgn(b) < 0) mpz_neg(y, y);
    out = make_complex(expr_bigint_normalize(expr_new_bigint_from_mpz(x)),
                       expr_bigint_normalize(expr_new_bigint_from_mpz(y)));
    out = eval_and_free(out);
done:
    mpz_clears(a, b, n2, n, t, x, y, NULL);
    return out;
}

/* A half-integer with a big-integer numerator, Rational[big, 2]. */
static bool power_big_half(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Rational &&
           e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_BIGINT &&
           e->data.function.args[1]->type == EXPR_INTEGER &&
           e->data.function.args[1]->data.integer == 2;
}

Expr* builtin_power(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;

    size_t n_args = res->data.function.arg_count;
    if (n_args == 0) return expr_new_integer(1);   /* Power[] is the empty product of exponents: 1 */
    if (n_args == 1) return expr_copy(res->data.function.args[0]);

    if (n_args > 2) {
        Expr** sub_args = malloc(sizeof(Expr*) * (n_args - 1));
        for (size_t i = 0; i < n_args - 1; i++) {
            sub_args[i] = expr_copy(res->data.function.args[i+1]);
        }
        Expr* sub_power = expr_new_function(expr_new_symbol(SYM_Power), sub_args, n_args - 1);
        free(sub_args);
        
        Expr* final_args[2] = { expr_copy(res->data.function.args[0]), sub_power };
        return expr_new_function(expr_new_symbol(SYM_Power), final_args, 2);
    }

    if (n_args == 1) return NULL;

    Expr* base = res->data.function.args[0];
    Expr* exp = res->data.function.args[1];

    /* Surd[x, n]^(k n) = x^k: the real n-th root raised to a multiple of its
     * index is the radicand's power wherever Surd is defined (CubeRoot[x]^3
     * = x, CubeRoot#4). */
    if (base->type == EXPR_FUNCTION && base->data.function.arg_count == 2 &&
        exp->type == EXPR_INTEGER &&
        base->data.function.head->type == EXPR_SYMBOL &&
        base->data.function.head->data.symbol.name == SYM_Surd) {
        const Expr* idx = base->data.function.args[1];
        if (idx->type == EXPR_INTEGER && idx->data.integer >= 2 &&
            exp->data.integer % idx->data.integer == 0) {
            int64_t k = exp->data.integer / idx->data.integer;
            if (k == 1) return expr_copy(base->data.function.args[0]);
            Expr* pa[2] = { expr_copy(base->data.function.args[0]), expr_new_integer(k) };
            return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
        }
    }
    /* Underflow[]^k / Overflow[]^-k (numeric.c): one pointer test unless the
     * base is a zero-argument call. */
    if (base->type == EXPR_FUNCTION && base->data.function.arg_count == 0) {
        Expr* u = numeric_underflow_power(base, exp);
        if (u) return u;
    }
    /* b^(+-Underflow[]) (numeric.c): only when the exponent is a surrogate. */
    if (exp->type == EXPR_FUNCTION && exp->data.function.arg_count <= 2) {
        Expr* u = numeric_power_underflow_exponent(base, exp);
        if (u) return u;
    }

    /* Exact number to a machine-integer power, ahead of the ~40 shape tests
     * below, none of which can act on it: an integer or machine Rational base
     * (neither 0 nor 1) to an integer exponent other than 0 and 1 is computed
     * by exactly the blocks further down (the integer / rational-base cases),
     * which this calls directly.  1/(i + j - 1), (i/5)^2 and every literal
     * 1/k a Table body parses to Power[k, -1] land here. */
    if (exp->type == EXPR_INTEGER && exp->data.integer != 0 && exp->data.integer != 1) {
        if (base->type == EXPR_INTEGER && base->data.integer != 0 && base->data.integer != 1) {
            Expr* r = power_int_int(base, exp->data.integer);
            if (r) return r;
        } else if (base->type == EXPR_FUNCTION && base->data.function.arg_count == 2 &&
                   base->data.function.head->type == EXPR_SYMBOL &&
                   base->data.function.head->data.symbol.name == SYM_Rational &&
                   base->data.function.args[0]->type == EXPR_INTEGER &&
                   base->data.function.args[1]->type == EXPR_INTEGER &&
                   base->data.function.args[0]->data.integer != 0) {
            Expr* r = power_rational_int(base, exp->data.integer);
            if (r) return r;
        }
    }

    /* E^z for an MPFR z is exp(z), through the kernel Exp[z] uses.  Left to
     * the generic path, the call declines and is retried with E numericalized
     * to z's precision, i.e. computed as N[E, p]^z: the rounding error of E
     * (relative 2^-p) is multiplied by z, so the result is off by a few ulps
     * from the correctly rounded exp(z) -- and not equal to Exp[z], nor to the
     * compiled MPFR code, which lowers E^z as exp(z). */
    if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E) {
        Expr* r = logexp_mpfr_exp(exp);
        if (r) return r;
    }

    /* E^x for a machine x is Exp[x]: Exp's machine helper (mth_exp_machine_z,
     * shared with its buffer kernel and the Compile[] VM), with its overflow
     * promotion to MPFR.  Left to the generic path it was pow(e, x), whose
     * error grows like |x| eps (E^700. was 3.7e-14 off) -- and then the
     * scalar, the plain List, a packed array whose kernel declined on one
     * overflowing lane, and Compile's interpreter fallback all disagreed with
     * Exp[x] and with the packed result. */
    if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E) {
        bool machine = exp->type == EXPR_REAL;
        if (!machine && head_is(exp, SYM_Complex) && exp->data.function.arg_count == 2) {
            const Expr* re = exp->data.function.args[0];
            const Expr* im = exp->data.function.args[1];
            machine = (re->type == EXPR_REAL || im->type == EXPR_REAL) &&
                      (re->type == EXPR_REAL || re->type == EXPR_INTEGER) &&
                      (im->type == EXPR_REAL || im->type == EXPR_INTEGER);
        }
        if (machine)
            return expr_new_function(expr_new_symbol(SYM_Exp), (Expr*[]){ expr_copy(exp) }, 1);
    }

    /* E^(I q Pi) with q an integer or half-integer: +-1 or +-I, as Exp[] and
     * Mathematica give (E^(I Pi) = -1, E^(-I Pi/2) = -I).  Exp[] already did
     * this, but the identical Power[E, ..] -- the form every antiderivative
     * written with E^(..) produces, and a polylogarithm ladder evaluated at
     * x = Pi/2 -- stayed unevaluated.  Other rational q stay symbolic, matching
     * Mathematica (E^(I Pi/4) is not rewritten). */
    if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E &&
        exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
        exp->data.function.head->data.symbol.name == SYM_Times &&
        exp->data.function.arg_count == 2) {
        Expr *a0 = exp->data.function.args[0], *a1 = exp->data.function.args[1];
        Expr* c = (a1->type == EXPR_SYMBOL && a1->data.symbol.name == SYM_Pi) ? a0 :
                  (a0->type == EXPR_SYMBOL && a0->data.symbol.name == SYM_Pi) ? a1 : NULL;
        Expr *re, *im;
        int64_t qn, qd;
        if (c && is_complex(c, &re, &im) && re->type == EXPR_INTEGER && re->data.integer == 0 &&
            (im->type == EXPR_INTEGER || im->type == EXPR_BIGINT ||
             (is_rational(im, &qn, &qd) && qd == 2) || power_big_half(im))) {
            /* (a big integer multiple too: E^(I Pi 10^20) is 1) */
            Expr* pow_args[2] = { expr_new_integer(-1), expr_copy(im) };
            return expr_new_function(expr_new_symbol(SYM_Power), pow_args, 2);
        }
    }

    /* (-1)^(p/q) with a big-integer numerator: (-1)^(p/q) = E^(I Pi p/q) has
     * period 2 in p/q, so p reduces mod 2q to the int64 range, where the
     * canonicalisation below takes over ((-1)^(200000000000000000001/2) =
     * I, as E^(I Pi (10^20 + 1/2)) must be). */
    if (base->type == EXPR_INTEGER && base->data.integer == -1 &&
        exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
        exp->data.function.head->data.symbol.name == SYM_Rational &&
        exp->data.function.arg_count == 2 &&
        exp->data.function.args[0]->type == EXPR_BIGINT &&
        exp->data.function.args[1]->type == EXPR_INTEGER &&
        exp->data.function.args[1]->data.integer > 1 &&
        exp->data.function.args[1]->data.integer < (INT64_C(1) << 61)) {
        int64_t q = exp->data.function.args[1]->data.integer;
        mpz_t r;
        mpz_init(r);
        mpz_fdiv_r_ui(r, exp->data.function.args[0]->data.bigint, (unsigned long)(2 * q));
        int64_t pr = (int64_t)mpz_get_ui(r);                 /* 0 <= pr < 2q */
        mpz_clear(r);
        return expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_new_integer(-1), make_rational(pr, q) }, 2);
    }

    /* E^(x + I q Pi), q an integer or half-integer: the same unit factored
     * out of a sum, (-1)^q E^x (E^(1 + I Pi) = -E, E^(x + I Pi/2) = I E^x),
     * as the reference evaluates it. Other q leave the sum alone. */
    if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E &&
        exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
        exp->data.function.head->data.symbol.name == SYM_Plus &&
        exp->data.function.arg_count >= 2) {
        size_t na = exp->data.function.arg_count, at = na;
        Expr* q = NULL;
        for (size_t i = 0; i < na && at == na; i++) {
            Expr* t = exp->data.function.args[i];
            if (!(t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
                  t->data.function.head->data.symbol.name == SYM_Times &&
                  t->data.function.arg_count == 2)) continue;
            Expr *a0 = t->data.function.args[0], *a1 = t->data.function.args[1];
            Expr* c = (a1->type == EXPR_SYMBOL && a1->data.symbol.name == SYM_Pi) ? a0 :
                      (a0->type == EXPR_SYMBOL && a0->data.symbol.name == SYM_Pi) ? a1 : NULL;
            Expr *re, *im;
            int64_t qn, qd;
            if (c && is_complex(c, &re, &im) && re->type == EXPR_INTEGER &&
                re->data.integer == 0 &&
                (im->type == EXPR_INTEGER || im->type == EXPR_BIGINT ||
                 (is_rational(im, &qn, &qd) && qd == 2) || power_big_half(im))) {
                at = i; q = im;
            }
        }
        if (q) {
            Expr** rest = (Expr**)malloc(sizeof(Expr*) * (na - 1));
            size_t k = 0;
            for (size_t i = 0; i < na; i++)
                if (i != at) rest[k++] = expr_copy(exp->data.function.args[i]);
            Expr* x = (k == 1) ? rest[0]
                               : expr_new_function(expr_new_symbol(SYM_Plus), rest, k);
            free(rest);
            Expr* unit = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_integer(-1), expr_copy(q) }, 2);
            Expr* ex = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_symbol(SYM_E), x }, 2);
            return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ unit, ex }, 2);
        }
    }

    /* AlgebraicNumber^integer: number-field power (negative exponents invert in
     * the field). Fractional exponents (Sqrt etc.) are left symbolic, matching
     * WL — those do not auto-reduce over an AlgebraicNumber. */
    if (exp->type == EXPR_INTEGER &&
        base->type == EXPR_FUNCTION && base->data.function.head &&
        base->data.function.head->type == EXPR_SYMBOL &&
        base->data.function.head->data.symbol.name == SYM_AlgebraicNumber &&
        base->data.function.arg_count == 2) {
        Expr* r = flint_qqbar_algnum_pow(base, (long)exp->data.integer);
        if (r) return r;
    }

    /* Interval base: integer powers are handled by the interval kernel (even/odd
     * and straddling-zero logic, reciprocal for negative n). Non-integer or
     * interval exponents stay symbolic in this phase. */
    if (is_interval(base) && is_interval(exp)) {
        /* Interval^Interval (strictly-positive base interval); else symbolic. */
        return interval_power_interval(base, exp);
    }
    if (is_interval(base)) {
        if (exp->type == EXPR_INTEGER) return interval_power_int(base, exp->data.integer);
        /* Non-integer real exponent, either sign: increasing for p > 0 over a
         * non-negative interval (the parser's Sqrt -> Power[., 1/2]), decreasing
         * for p < 0 over a strictly positive one (a derivative's 1/Sqrt[...],
         * which is Power[., -1/2]). Other cases stay symbolic. */
        return interval_power_real_exp(base, exp);
    }
    if (is_interval(exp)) {
        /* scalar^Interval for a positive scalar base; else symbolic. */
        return interval_scalar_pow_interval(base, exp);
    }

    /* NDArray fast path: elementwise A^B (same shape) or A^scalar. Uses raw
     * C-level complex power over the flat buffer; promotes the result dtype to
     * complex when a real base with a non-integer exponent leaves the real axis
     * (e.g. (-1.0)^0.5). A mixed NDArray/symbolic case falls through. */
    if (is_ndarray(base)) {
        if (is_ndarray(exp)) {
            Expr* fast = ndarray_elementwise_power(base, exp);
            if (fast) return fast;
            if (ndarray_take_degenerate()) return ndarray_delist_and_reeval(res);   /* S4 */
            Expr* pair[2] = { base, exp };
            if (ndarray_warn_shape_mismatch(pair, 2, "raised to a power"))
                return NULL;
        } else {
            double er, ei;
            if (power_scalar_components(exp, &er, &ei)) {
                Expr* fast = ndarray_scalar_power(base, er, ei);
                if (fast) return fast;
                if (ndarray_take_degenerate()) return ndarray_delist_and_reeval(res);   /* S4 */
            }
        }
    } else if (is_ndarray(exp)) {
        /* E^array is Exp[array]: Exp's own buffer kernel, not E numericalised
         * into a scalar base -- which no branch here accepted, so E^packed
         * threaded element by element through the interpreter (~70x slower
         * than Exp) and a visible NDArray stayed unevaluated. */
        if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E) {
            SymbolDef* ed = symtab_lookup(SYM_Exp);
            if (ed && ed->ndarray_unary_kernel) {
                Expr* fast = ndarray_map_unary(exp, (const NDUnaryKernel*)ed->ndarray_unary_kernel);
                if (fast) return fast;
            }
        }
        double br, bi;
        if (power_scalar_components(base, &br, &bi)) {
            Expr* fast = ndarray_base_scalar_power(br, bi, exp);
            if (fast) return fast;
            if (ndarray_take_degenerate()) return ndarray_delist_and_reeval(res);   /* S4 */
        }
    }
    /* An integer buffer whose exact power is a Rational or a radical: the List
     * path builds it. Must come before the symbolic warning below, which would
     * otherwise leave Range[300]^(1/2) unevaluated. */
    if (is_ndarray(base) || is_ndarray(exp)) {
        Expr* retry = ndarray_int64_delist_retry(res);
        if (retry) return retry;
        /* A real or complex buffer the kernel declined (0^0 is Indeterminate,
         * which a buffer cannot hold): an invisible packed List answers as the
         * plain List does. Without this the identity x^0 -> 1 below took the
         * whole buffer for x, and {0., 1.}^0 came back as 1. */
        if ((is_packed_list(base) || is_packed_list(exp)) &&
            !(is_ndarray(base) && !is_packed_list(base)) &&
            !(is_ndarray(exp) && !is_packed_list(exp)))
            return ndarray_delist_and_reeval(res);
    }

    /* NDArray combined with a symbolic base or exponent (NDArray^n): purely
     * numeric, so it can't be raised elementwise. An invisible packed List
     * threads instead -- see the matching note in src/plus.c -- and only a
     * visible NDArray[...] warns and falls through to leave the power
     * unevaluated. Same-shape / scalar cases returned above. */
    if (is_ndarray(base) || is_ndarray(exp)) {
        Expr* symretry = ndarray_symbolic_delist_retry(res);
        if (symretry) return symretry;
        Expr* cretry = ndarray_numeric_constant_retry(res);   /* NDArray^Pi */
        if (cretry) return cretry;
        Expr* nd_pair[2] = { base, exp };
        ndarray_warn_symbolic(nd_pair, 2, "raised to a power");
    }

    /* Infinity / Indeterminate preprocessing.
     *
     * Mathematica semantics for Power (selected):
     *   Indeterminate ^ x, x ^ Indeterminate          -> Indeterminate
     *   1 ^ Infinity, 1 ^ -Infinity, 1 ^ ComplexInfinity -> Indeterminate (msg)
     *   Infinity ^ 0, (-Infinity) ^ 0, ComplexInfinity ^ 0 -> Indeterminate (msg)
     *   0 ^ Infinity                                   -> 0
     *   0 ^ -Infinity                                  -> ComplexInfinity (msg)
     *   0 ^ ComplexInfinity                            -> Indeterminate (msg)
     *   Infinity ^ Infinity                            -> ComplexInfinity
     *   Infinity ^ -Infinity                           -> 0
     *   Infinity ^ n   (n numeric, n > 0)              -> Infinity
     *   Infinity ^ n   (n numeric, n < 0)              -> 0
     *   ComplexInfinity ^ n (n numeric, n > 0)         -> ComplexInfinity
     *   ComplexInfinity ^ n (n numeric, n < 0)         -> 0
     *
     * Note: 0^positive and 0^negative for ordinary exponents are still handled
     * by the existing logic below; only the infinity-flavoured cases are
     * intercepted here.
     */
    {
        bool b_indet = is_indeterminate_sym(base);
        bool e_indet = is_indeterminate_sym(exp);
        if (b_indet || e_indet) return expr_new_symbol(SYM_Indeterminate);

        bool b_inf  = is_infinity_sym(base);
        bool b_ninf = is_neg_infinity_form(base);
        bool b_cinf = is_complex_infinity_sym(base);
        bool e_inf  = is_infinity_sym(exp);
        bool e_ninf = is_neg_infinity_form(exp);
        bool e_cinf = is_complex_infinity_sym(exp);

        bool base_is_one  = (base->type == EXPR_INTEGER && base->data.integer == 1);
        bool base_is_zero_lit = (base->type == EXPR_INTEGER && base->data.integer == 0) ||
                                (base->type == EXPR_REAL && base->data.real == 0.0) ||
                                (base->type == EXPR_BIGINT && mpz_sgn(base->data.bigint) == 0);
        bool exp_is_zero_lit  = (exp->type == EXPR_INTEGER && exp->data.integer == 0) ||
                                (exp->type == EXPR_REAL && exp->data.real == 0.0) ||
                                (exp->type == EXPR_BIGINT && mpz_sgn(exp->data.bigint) == 0);

        bool base_is_inf = b_inf || b_ninf || b_cinf;
        bool exp_is_inf  = e_inf || e_ninf || e_cinf;

        if (base_is_one && exp_is_inf) {
            const char* what = e_inf ? "Infinity" : (e_ninf ? "-Infinity" : "ComplexInfinity");
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression 1^%s encountered.", what);
            return expr_new_symbol(SYM_Indeterminate);
        }

        if (base_is_inf && exp_is_zero_lit) {
            const char* what = b_inf ? "Infinity" : (b_ninf ? "-Infinity" : "ComplexInfinity");
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression %s^0 encountered.", what);
            return expr_new_symbol(SYM_Indeterminate);
        }

        if (base_is_zero_lit && e_cinf) {
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression 0^ComplexInfinity encountered.");
            return expr_new_symbol(SYM_Indeterminate);
        }

        if (base_is_zero_lit && e_inf) {
            return expr_new_integer(0);
        }

        if (base_is_zero_lit && e_ninf) {
            mth_message_gated(g_arith_warnings_muted, "Power", "infy",
                    "Infinite expression 1/0 encountered.");
            return expr_new_symbol(SYM_ComplexInfinity);
        }

        if (b_inf) {
            if (e_inf)  return expr_new_symbol(SYM_ComplexInfinity);
            if (e_ninf) return expr_new_integer(0);
            if (e_cinf) return expr_new_symbol(SYM_Indeterminate);
            int es = expr_numeric_sign(exp);
            if (es > 0) return expr_new_symbol(SYM_Infinity);
            if (es < 0) return expr_new_integer(0);
        }

        /* (-Infinity)^Infinity: the modulus grows without bound while the
         * phase y Pi winds, so the limit is ComplexInfinity; the reciprocal
         * (-Infinity)^-Infinity tends to 0. */
        if (b_ninf) {
            if (e_inf)  return expr_new_symbol(SYM_ComplexInfinity);
            if (e_ninf) return expr_new_integer(0);
        }

        /* An infinite base to a complex power a + b I (b != 0):
         * |r^(a + b I)| = r^a while the phase b Log[r] winds forever, so it
         * is ComplexInfinity for a > 0, 0 for a < 0, and for a == 0 it stays
         * on the unit circle without converging -- Indeterminate
         * (Infinity^I). The same reading as 0^(I b) below. */
        if (base_is_inf) {
            Expr *ere, *eim;
            if (is_complex(exp, &ere, &eim)) {
                int rs = expr_numeric_sign(ere);
                if (rs > 0) return expr_new_symbol(SYM_ComplexInfinity);
                if (rs < 0) return expr_new_integer(0);
                if ((ere->type == EXPR_INTEGER && ere->data.integer == 0) ||
                    (ere->type == EXPR_REAL && ere->data.real == 0.0)) {
                    char* bs = expr_to_string(base);
                    char* es = expr_to_string(exp);
                    mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                            "Indeterminate expression %s^%s encountered.",
                            bs ? bs : "", es ? es : "");
                    free(bs); free(es);
                    return expr_new_symbol(SYM_Indeterminate);
                }
            }
        }

        if (b_cinf) {
            if (e_inf)  return expr_new_symbol(SYM_ComplexInfinity);
            if (e_ninf) return expr_new_integer(0);
            int es = expr_numeric_sign(exp);
            if (es > 0) return expr_new_symbol(SYM_ComplexInfinity);
            if (es < 0) return expr_new_integer(0);
        }

        if ((e_inf || e_ninf) && !base_is_inf && !base_is_zero_lit) {
            Expr* r = power_finite_base_infinity(base, e_inf);
            if (r) return r;
        }
    }

    /* 0^0 is indeterminate. Check before the generic Power[_,0] -> 1
     * identity below so the special case wins. Catches integer 0, real 0.0,
     * and Power[0, 0.0] / Power[0.0, 0] mixed forms. */
    {
        bool b_zero_lit = (base->type == EXPR_INTEGER && base->data.integer == 0)
                       || (base->type == EXPR_REAL    && base->data.real == 0.0);
        bool e_zero_lit = (exp->type == EXPR_INTEGER && exp->data.integer == 0)
                       || (exp->type == EXPR_REAL    && exp->data.real == 0.0);
        if (b_zero_lit && e_zero_lit) {
            mth_message_gated(g_arith_warnings_muted, "Power", "indet",
                    "Indeterminate expression 0^0 encountered.");
            return expr_new_symbol(SYM_Indeterminate);
        }
        /* 0^(I b), b real and nonzero: |z^(I b)| = E^(-b Arg[z]) and the
         * phase b Log|z| winds forever as z -> 0, so there is no limit
         * (audit Power#4). A zero real part of any precision. */
        Expr *ere, *eim;
        if (b_zero_lit && is_complex(exp, &ere, &eim) &&
            ((ere->type == EXPR_INTEGER && ere->data.integer == 0) ||
             (ere->type == EXPR_REAL && ere->data.real == 0.0))) {
            char* es = expr_to_string(exp);
            mth_message_gated(g_arith_warnings_muted, "Power", "indet",
                    "Indeterminate expression 0^%s encountered.", es ? es : "");
            free(es);
            return expr_new_symbol(SYM_Indeterminate);
        }
    }

    if (exp->type == EXPR_INTEGER && exp->data.integer == 0) {
        /* A machine base keeps its inexactness: 2.5^0 is 1., as is a machine
         * complex base (whose 1. + 0. I collapses to 1.); an exact or
         * arbitrary-precision base gives the exact 1. */
        bool machine = base->type == EXPR_REAL ||
            (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL &&
             base->data.function.head->data.symbol.name == SYM_Complex &&
             base->data.function.arg_count == 2 &&
             base->data.function.args[0]->type == EXPR_REAL &&
             base->data.function.args[1]->type == EXPR_REAL);
        return machine ? expr_new_real(1.0) : expr_new_integer(1);
    }
    if (exp->type == EXPR_INTEGER && exp->data.integer == 1) return expr_copy(base);
    if (base->type == EXPR_INTEGER && base->data.integer == 1) {
        /* 1^x is the exact 1 for an exact x, but an inexact exponent makes the
         * answer inexact, as for any other base: 1^2. is 1. (not 1), and a
         * machine complex exponent gives 1. too (its 1. + 0. I collapses). An
         * arbitrary-precision exponent falls through to the numeric power,
         * which keeps its precision. */
        if (exp->type == EXPR_REAL) return expr_new_real(1.0);
        bool cplx_machine = exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
            exp->data.function.head->data.symbol.name == SYM_Complex &&
            exp->data.function.arg_count == 2 &&
            (exp->data.function.args[0]->type == EXPR_REAL || exp->data.function.args[1]->type == EXPR_REAL);
        if (cplx_machine) return expr_new_real(1.0);
#ifdef USE_MPFR
        bool cplx_mpfr = exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
            exp->data.function.head->data.symbol.name == SYM_Complex &&
            exp->data.function.arg_count == 2 &&
            (exp->data.function.args[0]->type == EXPR_MPFR || exp->data.function.args[1]->type == EXPR_MPFR);
        if (exp->type != EXPR_MPFR && !cplx_mpfr) return expr_new_integer(1);
#else
        return expr_new_integer(1);
#endif
    }

    /* SeriesData arithmetic: a power series base raised to a power, or an
     * ordinary base raised to a series exponent (e.g. 2^series). NULL leaves
     * the Power symbolic. */
    if (is_series_data(base) || is_series_data(exp)) {
        Expr* r = series_power(base, exp);
        if (r) return r;
    }

    {
        Expr* rw = power_rational_base_symbolic_exp(base, exp);
        if (rw) return rw;
    }

    bool base_is_zero = false;
    if (base->type == EXPR_INTEGER && base->data.integer == 0) base_is_zero = true;
    if (base->type == EXPR_REAL && base->data.real == 0.0) base_is_zero = true;

    bool exp_is_negative = false;
    bool exp_is_positive = false;
    if (exp->type == EXPR_INTEGER) {
        if (exp->data.integer < 0) exp_is_negative = true;
        else if (exp->data.integer > 0) exp_is_positive = true;
    }
    if (exp->type == EXPR_REAL) {
        if (exp->data.real < 0.0) exp_is_negative = true;
        else if (exp->data.real > 0.0) exp_is_positive = true;
    }
#ifdef USE_MPFR
    /* An arbitrary-precision zero to a negative power is the same pole
     * (mpfr_pow answered with an infinity, printed as Overflow[]). Its
     * positive powers stay with the MPFR path, which keeps the accuracy. */
    const bool base_is_mpfr_zero = base->type == EXPR_MPFR && mpfr_zero_p(base->data.mpfr);
    if (exp->type == EXPR_MPFR) {
        if (mpfr_sgn(exp->data.mpfr) < 0) exp_is_negative = true;
        else if (mpfr_sgn(exp->data.mpfr) > 0) exp_is_positive = true;
    }
#else
    const bool base_is_mpfr_zero = false;
#endif
    int64_t rn, rd;
    if (is_rational(exp, &rn, &rd)) {
        if (rn < 0) exp_is_negative = true;
        else if (rn > 0) exp_is_positive = true;
    } else if (exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
               exp->data.function.head->data.symbol.name == SYM_Rational &&
               exp->data.function.arg_count == 2) {
        /* A bignum rational exponent: its numerator's sign (0^(1/10^20) is 0,
         * as Surd[0, 10^20] needs -- Surd#4). */
        const Expr* num = exp->data.function.args[0];
        int sg = num->type == EXPR_INTEGER ? (num->data.integer > 0) - (num->data.integer < 0)
               : num->type == EXPR_BIGINT ? mpz_sgn(num->data.bigint) : 0;
        if (sg < 0) exp_is_negative = true;
        else if (sg > 0) exp_is_positive = true;
    }

    /* Any other numeric exponent decides 0^e by the sign of its real part,
     * when that sign is certified: 0^(2 + I) and 0^(Pi - 3) are 0,
     * 0^(-2 + I) and 0^(3 - Pi) are ComplexInfinity, 0^(I b) is
     * Indeterminate (handled above for a literal).  An undecided sign keeps
     * the power, which Times then treats as possibly infinite. */
    if (base_is_zero && base->type == EXPR_INTEGER && !exp_is_negative && !exp_is_positive
        && !arg_is_inexact(exp) && expr_is_numeric_quantity(exp)) {
        Expr *cre = NULL, *cim = NULL;
        Expr* re_part = is_complex(exp, &cre, &cim) ? expr_copy(cre)
            : eval_and_free(expr_new_function(expr_new_symbol(SYM_Re),
                                              (Expr*[]){ expr_copy(exp) }, 1));
        int sg = 0;
        int kind = numeric_certified_real_sign(re_part, &sg);
        expr_free(re_part);
        if (kind == 1 && sg > 0) exp_is_positive = true;
        else if (kind == 1 && sg < 0) exp_is_negative = true;
        else if (kind == 1) {
            char* es = expr_to_string(exp);
            mth_message_gated(g_arith_warnings_muted, "Power", "indet",
                    "Indeterminate expression 0^%s encountered.", es ? es : "");
            free(es);
            return expr_new_symbol(SYM_Indeterminate);
        }
    }

    if ((base_is_zero || base_is_mpfr_zero) && exp_is_negative) {
        mth_message_gated(g_arith_warnings_muted, "Power", "infy",
                "Infinite expression 1/0 encountered.");
        return expr_new_symbol(SYM_ComplexInfinity);
    }
    /* 0^positive -> 0 (includes 0^(1/2) = Sqrt[0] = 0, 0^0.5 = 0, etc.).
     * Preserves the base's numeric type: real 0.0 for real exponents or a
     * real-base zero, integer 0 otherwise. */
    if (base_is_zero && exp_is_positive) {
        if (base->type == EXPR_REAL || exp->type == EXPR_REAL) return expr_new_real(0.0);
        return expr_new_integer(0);
    }

    Expr *re_b = NULL, *im_b = NULL, *re_e = NULL, *im_e = NULL;
    bool base_comp = is_complex(base, &re_b, &im_b);
    bool exp_comp = is_complex(exp, &re_e, &im_e);

    /* Symbolic principal-value evaluation for Power[Complex[0, ±1], n/2]
     * (n in {±1, ±3} after mod-4 reduction).  Without these, Mathilda
     * leaves Sqrt[I], Sqrt[-I], (I)^(3/2), (-I)^(3/2) as opaque held
     * Powers, which propagate through intrat output as
     *   Log[Sqrt[I] + x] / (I)^(3/2)
     * and downstream Simplify cannot canonicalise.  The principal
     * values are
     *   Sqrt[I]      = (1 + I) / Sqrt[2]
     *   Sqrt[-I]     = (1 - I) / Sqrt[2]
     *   (I)^(3/2)    = (-1 + I) / Sqrt[2]
     *   (-I)^(3/2)   = (-1 - I) / Sqrt[2]
     * (taking the standard principal branch arg = atan2(im, re)). */
    if (base_comp && !exp_comp
        && re_b->type == EXPR_INTEGER && re_b->data.integer == 0
        && im_b->type == EXPR_INTEGER
        && (im_b->data.integer == 1 || im_b->data.integer == -1)) {
        int64_t en = 0, ed = 1;
        bool exp_is_rational =
            (exp->type == EXPR_INTEGER) ? (en = exp->data.integer, ed = 1, true)
            : is_rational(exp, &en, &ed);
        if (exp_is_rational && ed == 2 && im_b->data.integer == 1) {
            /* I^(n/2) = e^(i Pi n/4), so n is reduced mod 8 (NOT mod 4: the
             * period of I^(n/2) in n is 8, and a mod-4 reduction made
             * I^(5/2) = I^(1/2) and I^(-9/2) = I^(3/2), both off by a sign
             * -- which silently corrupted every product of fractional I
             * powers, e.g. the Hankel split of BesselJ[7/4, x] BesselJ[3/4, x]
             * inside NIntegrate).  Odd n: n = 1: (1+I)/Sqrt[2]; 3: (-1+I)/Sqrt[2];
             * 5: (-1-I)/Sqrt[2]; 7 (= -1): (1-I)/Sqrt[2].  Even n folds to
             * I^(n/2) = (I^n)^(1/1) which the integer path already
             * handles. */
            int64_t r = ((en % 8) + 8) % 8;  /* normalise to {0, ..., 7} */
            if (r & 1) {
                Expr* sgn_re = expr_new_integer((r == 1 || r == 7) ? 1 : -1);
                Expr* sgn_im = expr_new_integer((r == 1 || r == 3) ? 1 : -1);
                Expr* sqrt2_inv = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){expr_new_integer(2),
                              expr_new_function(expr_new_symbol(SYM_Rational),
                                  (Expr*[]){expr_new_integer(-1),
                                            expr_new_integer(2)}, 2)}, 2);
                sqrt2_inv = eval_and_free(sqrt2_inv);
                Expr* z = make_complex(sgn_re, sgn_im);
                return eval_and_free(internal_times(
                    (Expr*[]){z, sqrt2_inv}, 2));
            }
        }
        if (exp_is_rational && ed == 2 && im_b->data.integer == -1) {
            /* (-I)^(n/2) = e^(-i Pi n/4) = conjugate(I^(n/2)) — mirrors the
             * I case (n mod 8) with the imaginary sign flipped. */
            int64_t r = ((en % 8) + 8) % 8;
            if (r & 1) {
                Expr* sgn_re = expr_new_integer((r == 1 || r == 7) ? 1 : -1);
                Expr* sgn_im = expr_new_integer((r == 1 || r == 3) ? -1 : 1);
                Expr* sqrt2_inv = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){expr_new_integer(2),
                              expr_new_function(expr_new_symbol(SYM_Rational),
                                  (Expr*[]){expr_new_integer(-1),
                                            expr_new_integer(2)}, 2)}, 2);
                sqrt2_inv = eval_and_free(sqrt2_inv);
                Expr* z = make_complex(sgn_re, sgn_im);
                return eval_and_free(internal_times(
                    (Expr*[]){z, sqrt2_inv}, 2));
            }
        }
    }

    /* A Gaussian-integer perfect square: (a + b I)^(n/2) with a + b I =
     * (x + y I)^2 is (x + y I)^n, so Sqrt[3 + 4 I] is 2 + I and Sqrt[2 I] is
     * 1 + I.  The principal root has x > 0 (b != 0, so the root is never on
     * the imaginary axis): x^2 = (N + a)/2, y^2 = (N - a)/2 with N = |a + b I|,
     * and sign(y) = sign(b).  All in GMP; declines unless N, x and y are all
     * integers. */
    if (base_comp && !exp_comp && expr_is_integer_like(re_b) && expr_is_integer_like(im_b)) {
        int64_t en = 0, ed = 1;
        if (is_rational(exp, &en, &ed) && ed == 2) {
            Expr* root = power_gaussian_sqrt(re_b, im_b);
            if (root) {
                if (en == 1) return root;
                return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ root, expr_new_integer(en) }, 2));
            }
        }
    }

    if (base_comp || exp_comp ||
        base->type == EXPR_REAL || exp->type == EXPR_REAL ||
        base->type == EXPR_BIGINT || exp->type == EXPR_BIGINT
#ifdef USE_MPFR
        || base->type == EXPR_MPFR || exp->type == EXPR_MPFR
#endif
        ) {
        bool base_num = expr_is_numeric_like(base) || base_comp;
        bool exp_num  = expr_is_numeric_like(exp)  || exp_comp;

        if (base_num && exp_num) {
#ifdef USE_MPFR
            /* Machine contagion, as in Plus / Times: an MPFR operand meeting a
             * machine real is lowered to machine precision first --
             * N[Pi, 30]^1.5 and 1.5^N[Pi, 30] kept 30 digits. Only the MPFR
             * operands are touched (an exact exponent stays exact); one whose
             * value lies outside the double range becomes a 53-bit MPFR. The
             * rewrite happens only when it changes something, so it cannot
             * loop: the second pass finds machine precision already. */
            if ((numeric_expr_is_mpfr(base) || numeric_expr_is_mpfr(exp))
                && (power_has_machine_real(base) || power_has_machine_real(exp))) {
                bool lowered = false;
                Expr* nb = power_operand_to_machine(expr_copy(base), &lowered);
                Expr* ne = power_operand_to_machine(expr_copy(exp), &lowered);
                if (lowered)
                    return expr_new_function(expr_new_symbol(SYM_Power),
                                             (Expr*[]){ nb, ne }, 2);
                expr_free(nb);
                expr_free(ne);
            }
            /* MPFR real-valued power: fast path when both sides are real
             * and at least one carries MPFR precision. */
            if (!base_comp && !exp_comp && numeric_any_mpfr(base, exp)) {
                /* Only take the real MPFR path when the result is real:
                 * base > 0 OR exponent is an integer. */
                Expr *b_re_check = base;
                bool base_nonneg = (b_re_check->type == EXPR_INTEGER && b_re_check->data.integer >= 0)
                                   || (b_re_check->type == EXPR_REAL && b_re_check->data.real >= 0.0)
                                   || (b_re_check->type == EXPR_BIGINT && mpz_sgn(b_re_check->data.bigint) >= 0)
                                   || (b_re_check->type == EXPR_MPFR && mpfr_sgn(b_re_check->data.mpfr) >= 0);
                int64_t en, ed;
                bool exp_is_int = (exp->type == EXPR_INTEGER || exp->type == EXPR_BIGINT
                                   || (is_rational(exp, &en, &ed) && ed == 1));
                if (base_nonneg || exp_is_int) {
                    Expr* r = numeric_mpfr_pow(base, exp, 0);
                    if (r) return r;
                }
            }
            /* MPFR complex-valued power: handles the cases that the real
             * MPFR path skipped — negative base with fractional exponent
             * (e.g. (-1)^(1/4)), complex base, or complex exponent
             * (e.g. E^(I Pi/4)). Without this the cpow fallback below
             * would coerce MPFR operands to zero and yield NaN. */
            if (numeric_any_mpfr(base, exp)) {
                Expr* r = numeric_mpfr_complex_pow(base, exp, 0);
                if (r) return r;
            }
#endif
            bool has_real = (base->type == EXPR_REAL || exp->type == EXPR_REAL ||
                            (base_comp && (re_b->type == EXPR_REAL || im_b->type == EXPR_REAL)) ||
                            (exp_comp && (re_e->type == EXPR_REAL || im_e->type == EXPR_REAL)));
#ifdef USE_MPFR
            if (!has_real) {
                /* Treat an MPFR operand as "real" for the double-complex
                 * fallback path too. */
                has_real = (base->type == EXPR_MPFR || exp->type == EXPR_MPFR);
            }
#endif
            if (has_real) {
                /* Correctly rounded parts (power_machine_part): the old
                 * inline mpz_get_d truncated, and a Rational[BigInt, BigInt]
                 * part read as 0. */
                double vbase_re = 0, vbase_im = 0, vexp_re = 0, vexp_im = 0;
                if (base_comp) {
                    vbase_re = power_machine_part(re_b);
                    vbase_im = power_machine_part(im_b);
                } else {
                    vbase_re = power_machine_part(base);
                }
                if (exp_comp) {
                    vexp_re = power_machine_part(re_e);
                    vexp_im = power_machine_part(im_e);
                } else {
                    vexp_re = power_machine_part(exp);
                }

                double complex z = vbase_re + vbase_im * I;
                double complex w = vexp_re + vexp_im * I;
                
                if (vbase_re < 0.0 && vbase_im == 0.0 && vexp_im == 0.0 && floor(vexp_re) != vexp_re) {
                    /* (-x)^y on the principal branch, via the shared machine
                     * helper so the packed / NDArray kernel (cpow_pair) gives
                     * the same bits. cos(y * pi) left Sqrt[-1.] at
                     * 6.1*^-17 + 1. I; mth_sincospi reduces y exactly. */
                    double p_re, p_im;
                    mth_neg_base_pow_machine(vbase_re, vexp_re, &p_re, &p_im);
                    Expr* c_re = expr_new_real(p_re);
                    Expr* c_im = expr_new_real(p_im);
                    Expr* comp = make_complex(c_re, c_im);
                    return comp;
                }

                /* Purely real operands whose result is provably real:
                 * non-negative base, or any base with an integer exponent.
                 * Compute with pow() directly. Routing these through cpow(z,w)
                 * below is numerically unstable for a negative base, since
                 * clog(-x) = log|x| + I*pi feeds a ~1e-16 rounding error into
                 * the imaginary part; scaled by a large magnitude it survives
                 * the cleanup threshold (e.g. 1/(-2.22e-16) -> ... - 0.55 I). */
                if (vbase_im == 0.0 && vexp_im == 0.0 &&
                    (vbase_re >= 0.0 || floor(vexp_re) == vexp_re)) {
                    /* 2.^2000 overflows a double, 2.^-2000 underflows to 0;
                     * promote a degenerate result to an extended-exponent real. */
                    return numeric_promote_result_if_degenerate(
                        expr_new_real(mth_pow_machine(vbase_re, vexp_re)), res);
                }

                /* A complex base under an integer exponent: the shared binary
                 * powering, so the scalar answer is the packed / NDArray /
                 * Compile[] one bit for bit (and I^2 is exactly -1, where cpow
                 * leaves a 1e-16 imaginary residue). No cleanup threshold: the
                 * imaginary part is real arithmetic, not cpow round-off. */
                if (vexp_im == 0.0 && floor(vexp_re) == vexp_re && fabs(vexp_re) <= 0x1p62) {
                    double r_re, r_im;
                    mth_powi_machine_c(vbase_re, vbase_im, (int64_t)vexp_re, &r_re, &r_im);
                    /* An overflowed square turns into inf*0 = NaN. Leave such
                     * a power to cpow below, whose infinity the caller already
                     * reports as Overflow[] (and NIntegrate's MPFR fallback
                     * picks up), instead of returning Indeterminate. */
                    if (isfinite(r_re) && isfinite(r_im)) {
                        if (r_im == 0.0) return expr_new_real(r_re);
                        return make_complex(expr_new_real(r_re), expr_new_real(r_im));
                    }
                }

                /* z^(1/2): csqrt, accurate at every magnitude (K2); cpow is
                 * exp(log(z)/2), whose error grows with |log |z||. No cleanup
                 * threshold: csqrt has no round-off residue to clean. */
                if (vexp_im == 0.0 && vexp_re == 0.5 && vbase_im != 0.0) {
                    double r_re, r_im;
                    mth_csqrt_machine(vbase_re, vbase_im, &r_re, &r_im);
                    return make_complex(expr_new_real(r_re), expr_new_real(r_im));
                }

                double complex result = cpow(z, w);
                double r_re = creal(result);
                double r_im = cimag(result);
                
                /* Only an exactly zero part is dropped. An absolute cutoff
                 * (|im| < 1e-14) is not scale-free: (1.*^-20 (1 + I))^0.7 lost
                 * an imaginary part of 0.5 |z|, and the buffer kernel and
                 * Compile, which have no cutoff, kept it. */
                if (r_im == 0.0) {
                    return expr_new_real(r_re);
                }
                
                Expr* c_re = expr_new_real(r_re);
                Expr* c_im = expr_new_real(r_im);
                Expr* comp = make_complex(c_re, c_im);
                return comp;
            }
        }
    }
    
    if (base_comp && exp->type == EXPR_INTEGER) {
        int64_t e = exp->data.integer;
        if (e < 0 && e > -1000) {
            // e < 0, compute (base^-e)^-1
            Expr* pos_pow = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), expr_new_integer(-e)}, 2);
            Expr* denom = evaluate(pos_pow);
            expr_free(pos_pow);
            
            // Now we have denom = a + b I. We need 1 / denom.
            // We can emit: Divide[1, denom], which is: Times[1, Power[denom, -1]] -> WAIT that loops!
            // No, we need to construct the conjugate division manually!
            Expr* re; Expr* im;
            if (is_complex(denom, &re, &im)) {
                // conj = a - b I
                Expr* conj = make_complex(expr_copy(re), expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_new_integer(-1), expr_copy(im)}, 2));
                // mag_sq = a^2 + b^2
                Expr* a2 = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(re), expr_new_integer(2)}, 2);
                Expr* b2 = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(im), expr_new_integer(2)}, 2);
                Expr* mag_sq = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){a2, b2}, 2);
                
                // Result = conj / mag_sq
                Expr* res_ast = expr_new_function(expr_new_symbol(SYM_Divide), (Expr*[]){conj, mag_sq}, 2);
                Expr* result = evaluate(res_ast);
                expr_free(res_ast);
                expr_free(denom);
                return result;
            } else {
                // If it evaluated to Real or Integer, just do Power[denom, -1] natively
                Expr* res_ast = expr_new_function(expr_new_symbol(SYM_Divide), (Expr*[]){expr_new_integer(1), expr_copy(denom)}, 2);
                Expr* result = evaluate(res_ast);
                expr_free(res_ast);
                expr_free(denom);
                return result;
            }
        }
        if (e >= 0 && e < 1000) { 
            Expr** prod_args = malloc(sizeof(Expr*) * (size_t)e);
            for(int64_t i=0; i<e; i++) prod_args[i] = expr_copy(base);
            Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), prod_args, (size_t)e);
            free(prod_args);
            return prod;
        }
    }

    /* Exact integer base to a BigInt exponent. An int64-sized (unnormalised)
     * BigInt exponent is an ordinary integer power. Otherwise |e| >= 2^63:
     * (+-1)^e is decided by parity ((-1)^(2^70) stayed unevaluated), 0^e is 0
     * for e > 0, and |b| >= 2 to a positive e is past every representable
     * integer -- the same General::ovfl / Overflow[] as bigint_pow's bound.
     * A negative huge exponent of |b| >= 2 (or 0) is left to the other rules. */
    /* (+-I)^e for a BigInt e: period 4, so the power is (+-I)^(e mod 4)
     * (numeric-tower review S1: I^(2^64 + 1) stayed unevaluated). An
     * int64-sized BigInt is an ordinary exponent and takes the paths below. */
    {
        Expr *ure, *uim;
        int64_t ev;
        if (exp->type == EXPR_BIGINT && !expr_mpz_get_int64(exp->data.bigint, &ev)
            && is_complex(base, &ure, &uim)
            && ure->type == EXPR_INTEGER && ure->data.integer == 0
            && uim->type == EXPR_INTEGER && (uim->data.integer == 1 || uim->data.integer == -1)) {
            unsigned long k = mpz_fdiv_ui(exp->data.bigint, 4);    /* e mod 4, in [0, 4) */
            if (uim->data.integer == -1) k = (4 - k) % 4;          /* (-I)^e = I^(-e) */
            switch (k) {
                case 0:  return expr_new_integer(1);
                case 2:  return expr_new_integer(-1);
                case 1:  return make_complex(expr_new_integer(0), expr_new_integer(1));
                default: return make_complex(expr_new_integer(0), expr_new_integer(-1));
            }
        }
    }

    if (expr_is_integer_like(base) && exp->type == EXPR_BIGINT) {
        int64_t ev;
        if (expr_mpz_get_int64(exp->data.bigint, &ev)) {
            if (ev == 0) return NULL;   /* 0^0 / x^0 handling lives elsewhere */
            return base->type == EXPR_INTEGER ? power_int_int(base, ev)
                                              : bigint_pow(base, ev);
        }
        int esgn = mpz_sgn(exp->data.bigint);
        mpz_t b;
        expr_to_mpz(base, b);
        Expr* out = NULL;
        if (mpz_cmp_si(b, 1) == 0) {
            out = expr_new_integer(1);
        } else if (mpz_cmp_si(b, -1) == 0) {
            out = expr_new_integer(mpz_odd_p(exp->data.bigint) ? -1 : 1);
        } else if (mpz_sgn(b) == 0) {
            out = esgn > 0 ? expr_new_integer(0) : NULL;
        } else if (esgn > 0) {
            out = int_power_overflow();
        } else {
            out = int_power_underflow(mpz_sgn(b) < 0 && mpz_odd_p(exp->data.bigint));
        }
        mpz_clear(b);
        if (out) return out;
    }

    if (base->type == EXPR_BIGINT && exp->type == EXPR_INTEGER) {
        int64_t e = exp->data.integer;
        if (e != 0) return bigint_pow(base, e);   /* e < 0: canonical reciprocal */
    }

    if (base->type == EXPR_INTEGER && exp->type == EXPR_INTEGER) {
        Expr* r = power_int_int(base, exp->data.integer);
        if (r || exp->data.integer != 0) return r;
    }

    if (is_rational(base, NULL, NULL) && exp->type == EXPR_INTEGER) {
        if (exp->data.integer == 0) return expr_new_integer(1);
        Expr* r = power_rational_int(base, exp->data.integer);
        if (r) return r;
    }
    int64_t bn, bd;

    /* Bigint-aware Rational-base / integer-exponent path.  Triggers
     * when the int64 is_rational above fails because either the
     * Rational components or the exponent are BigInt -- without this,
     * Power[Rational[bignum, bignum], -1] (a common shape produced by
     * symbolic and bignum-driven linear-algebra routines) was leaked
     * unsimplified as Times[..., Power[Rational[..,..],-1]], breaking
     * downstream is_zero_poly / Together-based simplification. */
    if (base->type == EXPR_FUNCTION &&
        base->data.function.head->type == EXPR_SYMBOL &&
        base->data.function.head->data.symbol.name == SYM_Rational &&
        base->data.function.arg_count == 2 &&
        expr_is_integer_like(base->data.function.args[0]) &&
        expr_is_integer_like(base->data.function.args[1]) &&
        (exp->type == EXPR_INTEGER || exp->type == EXPR_BIGINT)) {
        Expr* num_expr = base->data.function.args[0];
        Expr* den_expr = base->data.function.args[1];

        /* Exponent must fit in a long for mpz_pow_ui.  Out-of-range
         * |exponent| > 2^31 falls through to the symbolic path, which
         * is fine -- nobody asks for Power[Rational, 10^10] in
         * practice. */
        long e_abs = 0;
        bool e_neg = false;
        if (exp->type == EXPR_INTEGER) {
            int64_t ev = exp->data.integer;
            if (ev == 0) return expr_new_integer(1);
            e_neg = ev < 0;
            /* Magnitude as uint64: -INT64_MIN overflows int64 and slipped
             * under the cap below as a negative number. */
            uint64_t magnitude = e_neg ? (uint64_t)0 - (uint64_t)ev : (uint64_t)ev;
            if (magnitude > 1000000000) goto rational_bigint_giveup;
            e_abs = (long)magnitude;
        } else { /* EXPR_BIGINT */
            if (mpz_sgn(exp->data.bigint) == 0) return expr_new_integer(1);
            /* Same 1e9 cap as the machine-integer arm (an unnormalised small
             * BigInt may land here; a genuine one is past 2^63). Previously
             * any slong-fitting exponent went to an unbounded mpz_pow_ui. */
            if (mpz_cmpabs_ui(exp->data.bigint, 1000000000UL) > 0) goto rational_bigint_giveup;
            long ev = mpz_get_si(exp->data.bigint);
            e_neg = ev < 0;
            e_abs = e_neg ? -ev : ev;
        }

        mpz_t bnum, bden, rnum, rden;
        mpz_init(bnum); mpz_init(bden);
        expr_to_mpz(num_expr, bnum);
        expr_to_mpz(den_expr, bden);
        mpz_init(rnum); mpz_init(rden);
        /* gcd(n^e, d^e) = gcd(n, d)^e: a coprime (canonical) base has coprime
         * powers, so the reduction below -- a gcd of the two e-th powers, the
         * dominant cost of (i/n)^j for j in the tens -- is needed only when
         * the base itself was not reduced.  Testing the base is cheap. */
        bool base_coprime;
        {
            mpz_t g0; mpz_init(g0);
            mpz_gcd(g0, bnum, bden);
            base_coprime = mpz_cmp_ui(g0, 1) == 0;
            mpz_clear(g0);
        }
        if (!int_power_representable(bnum, (uint64_t)e_abs)
            || !int_power_representable(bden, (uint64_t)e_abs)) {
            /* The 1e9 exponent cap does not bound the RESULT: (2^1000/3)^(10^9)
             * needs 10^12 bits, and mpz_pow_ui would abort the process. Past
             * the range the magnitude is huge when |n/d| > 1 and e > 0 (or
             * both reversed), else tiny. */
            bool big = (mpz_cmpabs(bnum, bden) > 0) != e_neg;
            bool neg = mpz_sgn(bnum) < 0 && (e_abs & 1);
            mpz_clear(bnum); mpz_clear(bden); mpz_clear(rnum); mpz_clear(rden);
            return big ? int_power_overflow() : int_power_underflow(neg);
        }
        mpz_pow_ui(rnum, bnum, (unsigned long)e_abs);
        mpz_pow_ui(rden, bden, (unsigned long)e_abs);
        mpz_clear(bnum); mpz_clear(bden);

        /* Negative exponent flips numerator and denominator.  Restore
         * the canonical sign-on-numerator invariant make_rational
         * enforces:  denominator must be positive. */
        if (e_neg) {
            mpz_swap(rnum, rden);
        }
        if (mpz_sgn(rden) < 0) {
            mpz_neg(rnum, rnum);
            mpz_neg(rden, rden);
        }

        /* Cancel common factor. */
        if (!base_coprime) {
            mpz_t g; mpz_init(g);
            mpz_gcd(g, rnum, rden);
            if (mpz_cmp_ui(g, 1) != 0) {
                mpz_divexact(rnum, rnum, g);
                mpz_divexact(rden, rden, g);
            }
            mpz_clear(g);
        }

        /* If denominator is 1, return the plain (possibly demoted) integer. */
        if (mpz_cmp_ui(rden, 1) == 0) {
            Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(rnum));
            mpz_clear(rnum); mpz_clear(rden);
            return out;
        }

        Expr* num_out = expr_bigint_normalize(expr_new_bigint_from_mpz(rnum));
        Expr* den_out = expr_bigint_normalize(expr_new_bigint_from_mpz(rden));
        mpz_clear(rnum); mpz_clear(rden);
        Expr* r_args[2] = { num_out, den_out };
        return expr_new_function(expr_new_symbol(SYM_Rational), r_args, 2);

        rational_bigint_giveup:;
        /* Past the cap the power stays symbolic. A negative exponent moves to
         * the reciprocal base, (2/3)^(-N) -> (3/2)^N, the same normal form a
         * small exponent reaches by evaluation; the positive power then stays
         * put (it gives up here again), so there is no loop. */
        if ((exp->type == EXPR_INTEGER && exp->data.integer < 0)
            || (exp->type == EXPR_BIGINT && mpz_sgn(exp->data.bigint) < 0)) {
            mpz_t zn, zd, ze;
            expr_to_mpz(num_expr, zn);
            expr_to_mpz(den_expr, zd);
            expr_to_mpz(exp, ze);
            mpz_neg(ze, ze);
            Expr* inv = make_rational_mpz(zd, zn);   /* num != 0: a Rational */
            Expr* pos = expr_bigint_normalize(expr_new_bigint_from_mpz(ze));
            mpz_clear(zn); mpz_clear(zd); mpz_clear(ze);
            if (inv) return expr_new_function(expr_new_symbol(SYM_Power),
                                              (Expr*[]){ inv, pos }, 2);
            expr_free(pos);
        }
    }

    /* Rational-base, rational-exponent canonicalisation.
     *
     * The rule (power_radcanon, radcanon.c) for Power[n/d, p/q], q > 1:
     * factor n and d; each prime contributes prime^(t) with t = +-e p/q;
     * trunc(t) goes into the rational coefficient and the fraction
     * f = t - trunc(t) (|f| < 1, the sign of t) stays a radical; radicals
     * with the same |f| merge into one (P/N)^|f|, P from the primes with
     * f > 0 and N from those with f < 0.  So
     *   (4/9)^(2/3)  = 2^(4/3) 3^(-4/3)        -> 2/3 (2/3)^(1/3)
     *   (2/9)^(2/3)  = 2^(2/3) 3^(-4/3)        -> 2^(2/3)/(3 3^(1/3))
     *   (16/81)^(3/8) = 2^(3/2) 3^(-3/2)       -> 2/3 Sqrt[2/3]
     *   (4/9)^(1/3), Sqrt[2/3], (3/4)^(2/3)    -> stay as built.
     * A negative base: see power_radcanon / power_negbase_negexp.
     *
     * int64 parts take that route (the second block below).  A bigint part
     * goes to the first block, which, when there is no exact root, splits
     * (n/d)^(p/q) = n^(p/q) d^(-p/q) (d > 0, so this holds on the principal
     * branch) and lets the integer path extract each side: the same rule,
     * since a numerator and denominator share no prime.  The trailing trigger split is the int64 fallback for the
     * inputs power_radcanon does not take (it returns NULL without *stays).
     */
    /* A positive Rational base with a bigint part and an exact q-th root:
     * (1/10^30)^(1/3) = 1/10^10, (1/2^300)^(1/3) = 1/2^100 (CubeRoot#1 of
     * the 2026-11 audit; the int64 split below never sees a bigint part). */
    {
        int64_t pp_b, qq_b;
        if (base->type == EXPR_FUNCTION && base->data.function.arg_count == 2
            && base->data.function.head->type == EXPR_SYMBOL
            && base->data.function.head->data.symbol.name == SYM_Rational
            && (base->data.function.args[0]->type == EXPR_BIGINT
                || base->data.function.args[1]->type == EXPR_BIGINT)
            && is_rational(exp, &pp_b, &qq_b) && qq_b > 1 && qq_b <= 1000000) {
            mpz_t zn, zd, rn, rd;
            expr_to_mpz(base->data.function.args[0], zn);
            expr_to_mpz(base->data.function.args[1], zd);
            mpz_inits(rn, rd, NULL);
            Expr* out = NULL;
            if (mpz_sgn(zn) > 0 && mpz_sgn(zd) > 0
                && mpz_root(rn, zn, (unsigned long)qq_b)
                && mpz_root(rd, zd, (unsigned long)qq_b)) {
                Expr* rb = make_rational_mpz(rn, rd);
                out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){ rb, expr_new_integer(pp_b) }, 2));
            }
            /* No exact root: split as the machine case below does,
             * (n/d)^(p/q) = n^(p/q) d^(-p/q) (d > 0), when either side
             * simplifies or n is 1 -- Sqrt[1/(5 10^39)] is
             * 1/(50000000000000000000 Sqrt[2]), where it stayed a bare Sqrt of
             * the Rational (audit EuclideanDistance#5).  The integer pieces go
             * through the integer-base path, which extracts the q-th-power
             * factors of a bigint. */
            if (!out && mpz_sgn(zd) > 0 && mpz_sgn(zn) != 0) {
                Expr* np = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_copy(base->data.function.args[0]), expr_copy(exp) }, 2));
                Expr* dp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_copy(base->data.function.args[1]),
                               make_rational_neg(pp_b, qq_b) }, 2));
                bool n_bare = is_head_call(np, SYM_Power, 2)
                    && expr_eq(np->data.function.args[0], base->data.function.args[0]);
                bool d_bare = is_head_call(dp, SYM_Power, 2)
                    && expr_eq(dp->data.function.args[0], base->data.function.args[1]);
                if (mpz_cmp_ui(zn, 1) == 0 || !n_bare || !d_bare) {
                    out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ np, dp }, 2));
                } else {
                    expr_free(np); expr_free(dp);
                }
            }
            mpz_clears(zn, zd, rn, rd, NULL);
            if (out) return out;
        }
    }

    {
        int64_t pp_rb, qq_rb;
        if (is_rational(base, &bn, &bd) && bd > 1 &&
            is_rational(exp, &pp_rb, &qq_rb) && qq_rb > 1) {
            bool stays;
            Expr* rc = power_radcanon(bn, bd, pp_rb, qq_rb, &stays);
            if (rc) return rc;
            if (stays) return NULL;
            int64_t abs_bn = (bn < 0) ? -bn : bn;
            int64_t m_n_rb, r_n_rb, m_d_rb, r_d_rb;
            factor_out_kth_power(abs_bn, qq_rb, &m_n_rb, &r_n_rb);
            factor_out_kth_power(bd,     qq_rb, &m_d_rb, &r_d_rb);
            (void)r_n_rb; (void)r_d_rb;
            bool trigger = (abs_bn == 1) || (m_n_rb > 1) || (m_d_rb > 1);
            if (trigger) {
                Expr* num_pow = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_integer(bn), expr_copy(exp) }, 2);
                Expr* neg_exp = make_rational_neg(pp_rb, qq_rb);
                Expr* den_pow = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_integer(bd), neg_exp }, 2);
                Expr* result = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ num_pow, den_pow }, 2);
                return eval_and_free(result);
            }
        }
    }

    if (exp->type == EXPR_INTEGER && base->type == EXPR_FUNCTION && base->data.function.head->data.symbol.name == SYM_Times) {
        size_t bc = base->data.function.arg_count;
        Expr** new_args = malloc(sizeof(Expr*) * bc);
        int64_t en = exp->data.integer;
        for (size_t i = 0; i < bc; i++) {
            Expr* f = base->data.function.args[i];
            /* A machine-integer or machine-Rational factor (the coefficient
             * of (3 Pi)^-1) is raised here, exactly as the evaluator would
             * raise the Power[f, n] built otherwise -- one evaluation step
             * fewer per number. */
            Expr* fv = NULL;
            if (en != 0 && en != 1) {
                if (f->type == EXPR_INTEGER && f->data.integer != 0 && f->data.integer != 1)
                    fv = power_int_int(f, en);
                else if (f->type == EXPR_FUNCTION && f->data.function.arg_count == 2 &&
                         f->data.function.head->type == EXPR_SYMBOL &&
                         f->data.function.head->data.symbol.name == SYM_Rational &&
                         f->data.function.args[0]->type == EXPR_INTEGER &&
                         f->data.function.args[1]->type == EXPR_INTEGER &&
                         f->data.function.args[0]->data.integer != 0)
                    fv = power_rational_int(f, en);
            }
            if (fv) { new_args[i] = fv; continue; }
            Expr* p_args[2] = { expr_copy(f), expr_copy(exp) };
            new_args[i] = expr_new_function(expr_new_symbol(SYM_Power), p_args, 2);
        }
        Expr* result = expr_new_function(expr_new_symbol(SYM_Times), new_args, bc);
        free(new_args);
        return result;
    }

    /* Rational-exponent Times-base distribution for the pure-imaginary
     * case: Power[Times[..., Complex[0, k_i], ..., positive_factors],
     * p/q] -> Power[-1, k_sum * p / (2q)] * Power[positive_part, p/q].
     *
     * Triggers only when the base contains at least one factor of the
     * form Complex[0, k] (a pure imaginary) and EVERY other factor is
     * known strictly positive (positive integer/rational, Pi, E). Without
     * the positivity guard we would silently cross a branch cut for
     * Sqrt[I x] (x of unknown sign).
     *
     * Examples:
     *   (I Pi)^(1/2)    -> (-1)^(1/4) Sqrt[Pi]
     *   (-I Pi)^(1/2)   -> (-1)^(-1/4) Sqrt[Pi]   == (-1)^(7/4) Sqrt[Pi]
     *   Sqrt[I 2 Pi]    -> (-1)^(1/4) Sqrt[2 Pi]
     *   Sqrt[I x]       -> unevaluated (x sign unknown)
     */
    if (base->type == EXPR_FUNCTION &&
        base->data.function.head->type == EXPR_SYMBOL &&
        base->data.function.head->data.symbol.name == SYM_Times) {
        int64_t pp_d, qq_d;
        if (is_rational(exp, &pp_d, &qq_d) && qq_d > 1) {
            size_t bc = base->data.function.arg_count;
            int64_t imag_count = 0;       /* signed count of I units */
            bool ok = true;
            bool saw_imag = false;
            Expr** pos_factors = malloc(sizeof(Expr*) * bc);
            size_t pos_count = 0;
            mpz_t coef_num, coef_den;
            mpz_init_set_ui(coef_num, 1);
            mpz_init_set_ui(coef_den, 1);
            for (size_t i = 0; i < bc; i++) {
                Expr* f = base->data.function.args[i];
                Expr *re = NULL, *im = NULL;
                if (is_complex(f, &re, &im)) {
                    /* Pure imaginary requires re == 0. */
                    bool re_zero = (re->type == EXPR_INTEGER && re->data.integer == 0)
                                || (re->type == EXPR_REAL    && re->data.real == 0.0);
                    if (!re_zero) { ok = false; break; }
                    int64_t kn, kd;
                    if (im->type == EXPR_INTEGER) { kn = im->data.integer; kd = 1; }
                    else if (is_rational(im, &kn, &kd)) {}
                    else { ok = false; break; }
                    if (kn == 0) { ok = false; break; }
                    if (kn > 0) imag_count += 1;
                    else        { imag_count -= 1; kn = -kn; }
                    /* accumulate |k| into coefficient */
                    mpz_t tn, td;
                    mth_mpz_init_set_i64(tn, kn);
                    mth_mpz_init_set_i64(td, kd > 0 ? kd : -kd);
                    mpz_mul(coef_num, coef_num, tn);
                    mpz_mul(coef_den, coef_den, td);
                    mpz_clear(tn); mpz_clear(td);
                    saw_imag = true;
                } else {
                    bool pos = is_known_positive_pwr(f);
                    if (!pos) { ok = false; break; }
                    pos_factors[pos_count++] = expr_copy(f);
                }
            }
            if (ok && saw_imag) {
                /* coef_part = (coef_num / coef_den)^(p/q) */
                Expr* coef_part = NULL;
                if (mpz_cmp_ui(coef_num, 1) != 0 || mpz_cmp_ui(coef_den, 1) != 0) {
                    Expr* num_e = expr_bigint_normalize(expr_new_bigint_from_mpz(coef_num));
                    Expr* coef_base;
                    if (mpz_cmp_ui(coef_den, 1) == 0) {
                        coef_base = num_e;
                    } else {
                        Expr* den_e = expr_bigint_normalize(expr_new_bigint_from_mpz(coef_den));
                        coef_base = expr_new_function(expr_new_symbol(SYM_Rational),
                                                     (Expr*[]){num_e, den_e}, 2);
                    }
                    coef_part = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ coef_base, expr_copy(exp) }, 2);
                }
                /* pos_part = Power[Times[pos_factors...], p/q]. The
                 * recursive Power evaluator will further canonicalise
                 * (Pi^(1/2) -> Sqrt[Pi], etc.). */
                Expr* pos_part = NULL;
                if (pos_count == 1) {
                    pos_part = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ pos_factors[0], expr_copy(exp) }, 2);
                } else if (pos_count > 1) {
                    Expr* pos_times = expr_new_function(expr_new_symbol(SYM_Times),
                                                        pos_factors, pos_count);
                    pos_part = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ pos_times, expr_copy(exp) }, 2);
                } else {
                    free(pos_factors);
                    pos_factors = NULL;
                }
                /* sign_part = Power[-1, imag_count * p / (2 * q)]. The
                 * exponent is built as Rational[imag_count*pp_d, 2*qq_d]
                 * and reduced/normalised by make_rational. */
                Expr* sign_exp;
                {
                    /* careful with int64 overflow: imag_count * pp_d. */
                    int64_t top, bot;
                    if (!ci_mul_i64((int64_t)imag_count, (int64_t)pp_d, &top) &&
                        !ci_mul_i64(2, (int64_t)qq_d, &bot)) {
                        sign_exp = make_rational(top, bot);
                    } else {
                        /* overflow guard: bail */
                        if (pos_part) expr_free(pos_part);
                        if (coef_part) expr_free(coef_part);
                        if (pos_factors) {
                            for (size_t i = 0; i < pos_count; i++) expr_free(pos_factors[i]);
                            free(pos_factors);
                        }
                        mpz_clear(coef_num); mpz_clear(coef_den);
                        goto rat_imag_fallthrough;
                    }
                }
                Expr* sign_part = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_integer(-1), sign_exp }, 2);
                /* assemble Times[sign_part, coef_part?, pos_part?] */
                Expr* parts[3];
                size_t pcount = 0;
                parts[pcount++] = sign_part;
                if (coef_part) parts[pcount++] = coef_part;
                if (pos_part)  parts[pcount++] = pos_part;
                mpz_clear(coef_num); mpz_clear(coef_den);
                /* free pos_factors array (Expr* contents now owned by
                 * pos_times -> pos_part). */
                if (pos_factors) free(pos_factors);
                if (pcount == 1) return parts[0];
                Expr** result_args = malloc(sizeof(Expr*) * pcount);
                for (size_t i = 0; i < pcount; i++) result_args[i] = parts[i];
                Expr* result = expr_new_function(expr_new_symbol(SYM_Times),
                                                 result_args, pcount);
                free(result_args);
                return eval_and_free(result);
            }
            /* clean up the pos_factors copies if we bailed */
            for (size_t i = 0; i < pos_count; i++) expr_free(pos_factors[i]);
            free(pos_factors);
            mpz_clear(coef_num); mpz_clear(coef_den);
        }
    }
rat_imag_fallthrough: ;

    /* Power[Times[positive_factors], p/q] distribution.
     *
     * Distributes the outer Power over every Times factor when:
     *   (a) every factor is known positive (is_known_positive_pwr), and
     *   (b) at least one factor either:
     *       (i) is an integer or rational that PERFECTLY reduces to a
     *           rational coefficient under Power[_, p/q] (residue 1
     *           on both numerator and denominator), OR
     *       (ii) is a Power[positive, p'/q'] whose composition with
     *            the outer p/q introduces no new radical complexity
     *            (composed reduced denominator <= q'), per
     *            power_factor_composes_cleanly.
     *
     * The gating in (b) keeps Mathematica-faithful behaviour:
     *
     *   Sqrt[4 Pi]              -> 2 Sqrt[Pi]      (4 = 2^2, r=1)
     *   Sqrt[(1/9) 2^(-2/3)]    -> 1/3 * 2^(-1/3)  (9 = 3^2, r=1)
     *   (Pi/8)^(2/3)            -> Pi^(2/3) / 4    (8 = 2^3, r=1)
     *
     * vs. leaving (4 Pi)^(2/3) and Sqrt[2 Pi] alone (no factor has a
     * clean rational extraction). Pure-imaginary factors are handled
     * by the earlier rat_imag block, which fires before this one and
     * is gated on saw_imag; falling through here means no imaginary
     * factor is present.
     *
     * After distribution, each resulting Power[factor, p/q] is
     * re-evaluated. Power-typed factors hit the Power-of-Power
     * composition rule below (positive base lets exponents merge
     * without crossing a branch cut). Rational/integer factors hit
     * their dedicated paths. This is the canonical-form companion of
     * the rational-base distribution above: that one factors a single
     * Rational base; this one factors a Times of positives that
     * arises naturally as the output of a prior simplification (e.g.
     * Sqrt[(1/54)^(2/3)] after (1/54)^(2/3) reduces to
     * 1/9 * 2^(-2/3)).
     */
    if (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL
        && base->data.function.head->data.symbol.name == SYM_Times) {
        int64_t pp_pt, qq_pt;
        if (is_rational(exp, &pp_pt, &qq_pt) && qq_pt > 1) {
            size_t bc = base->data.function.arg_count;
            bool all_pos = true;
            bool has_full_reducer = false;
            for (size_t i = 0; i < bc; i++) {
                Expr* f = base->data.function.args[i];
                if (!is_known_positive_pwr(f)) { all_pos = false; break; }
                if (factor_fully_reduces_under_q(f, qq_pt)
                    || power_factor_composes_cleanly(f, pp_pt, qq_pt)) {
                    has_full_reducer = true;
                }
            }
            if (all_pos && has_full_reducer) {
                Expr** new_args = malloc(sizeof(Expr*) * bc);
                for (size_t i = 0; i < bc; i++) {
                    new_args[i] = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy(base->data.function.args[i]),
                                   expr_copy(exp) }, 2);
                }
                Expr* result = expr_new_function(expr_new_symbol(SYM_Times),
                                                 new_args, bc);
                free(new_args);
                return eval_and_free(result);
            }

            /* Mixed-factor fallback: pull a positive *numeric* coefficient out
             * of a Times base under a rational power. (c*w)^(p/q) =
             * c^(p/q) * w^(p/q) is valid for ALL complex w when c>0 is real, so
             * no positivity assumption on the symbolic residual w is needed.
             *
             * Gated to fire only when (a) there is a non-numeric/residual
             * factor (otherwise the all-positive branch above owns it), and
             * (b) at least one positive-numeric factor FULLY reduces under q
             * -- i.e. the split yields a genuine rational coefficient, not a
             * cosmetic radical. This keeps Sqrt[2 Pi], (4 Pi)^(2/3),
             * Sqrt[2 Sqrt[3]] nested (2,4 have no clean q-th root) while
             * reducing e.g. (1/27 a^-1)^(1/3) -> 1/3 (1/a)^(1/3) (27 = 3^3). */
            size_t pos_n = 0, rest_n = 0;
            bool coef_reduces = false;
            for (size_t i = 0; i < bc; i++) {
                Expr* f = base->data.function.args[i];
                if (is_positive_numeric(f)) {
                    pos_n++;
                    if (factor_fully_reduces_under_q(f, qq_pt)) coef_reduces = true;
                } else {
                    rest_n++;
                }
            }
            /* A negative exact coefficient c beside known-positive factors:
             * (c w)^(p/q) = (-1)^(p/q) ((-c) w)^(p/q) on the principal branch,
             * since c w and -1 have the same argument Pi.  So Sqrt[-Pi^2] is
             * I Pi and Sqrt[-4 Pi] is 2 I Sqrt[Pi], as in the reference (audit
             * MatrixExp#2: E^Sqrt[-Pi^2] was left in a matrix exponential). */
            {
                int64_t neg_i = -1;
                bool rest_pos = true;
                for (size_t i = 0; i < bc && rest_pos; i++) {
                    Expr* f = base->data.function.args[i];
                    bool neg = (f->type == EXPR_INTEGER && f->data.integer < 0) ||
                               (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                                f->data.function.head->data.symbol.name == SYM_Rational &&
                                f->data.function.args[0]->type == EXPR_INTEGER &&
                                f->data.function.args[0]->data.integer < 0);
                    if (neg && neg_i < 0) neg_i = (int64_t)i;
                    else if (!is_known_positive_pwr(f)) rest_pos = false;
                }
                if (neg_i >= 0 && rest_pos && bc >= 2) {
                    Expr** pa = malloc(sizeof(Expr*) * bc);
                    for (size_t i = 0; i < bc; i++) {
                        Expr* f = base->data.function.args[i];
                        pa[i] = (int64_t)i == neg_i
                            ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                  (Expr*[]){ expr_new_integer(-1), expr_copy(f) }, 2))
                            : expr_copy(f);
                    }
                    Expr* pos_base = expr_new_function(expr_new_symbol(SYM_Times), pa, bc);
                    free(pa);
                    Expr* sign_pow = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_new_integer(-1), expr_copy(exp) }, 2);
                    Expr* pos_pow = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ pos_base, expr_copy(exp) }, 2);
                    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ sign_pow, pos_pow }, 2));
                }
            }
            /* A negative exact coefficient c != -1 (one, among other factors):
             * (c w)^(p/q) = (-c)^(p/q) (-w)^(p/q), since -c is a positive real,
             * so Sqrt[-4 (1 - x^2)] is 2 Sqrt[-1 + x^2], as in the reference.
             * Under the same "fully reduces" gate as a positive coefficient. */
            if (pos_n == 0 && rest_n >= 2) {
                int64_t neg_i = -1;
                for (size_t i = 0; i < bc; i++) {
                    Expr* f = base->data.function.args[i];
                    bool neg = (f->type == EXPR_INTEGER && f->data.integer < -1) ||
                               (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                                f->data.function.head->data.symbol.name == SYM_Rational &&
                                f->data.function.args[0]->type == EXPR_INTEGER &&
                                f->data.function.args[0]->data.integer < 0);
                    if (neg) { neg_i = (int64_t)i; break; }
                }
                if (neg_i >= 0) {
                    Expr* c = base->data.function.args[neg_i];
                    Expr* mc = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ expr_new_integer(-1), expr_copy(c) }, 2));
                    if (is_positive_numeric(mc) && factor_fully_reduces_under_q(mc, qq_pt)) {
                        Expr** rest = malloc(sizeof(Expr*) * bc);
                        size_t ri = 0;
                        rest[ri++] = expr_new_integer(-1);
                        for (size_t i = 0; i < bc; i++)
                            if ((int64_t)i != neg_i) rest[ri++] = expr_copy(base->data.function.args[i]);
                        Expr* rest_base = expr_new_function(expr_new_symbol(SYM_Times), rest, ri);
                        free(rest);
                        Expr* coef_pow = expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ mc, expr_copy(exp) }, 2);
                        Expr* rest_pow = expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ rest_base, expr_copy(exp) }, 2);
                        Expr* result = expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ coef_pow, rest_pow }, 2);
                        return eval_and_free(result);
                    }
                    expr_free(mc);
                }
            }
            if (pos_n >= 1 && rest_n >= 1 && coef_reduces) {
                Expr** coef = malloc(sizeof(Expr*) * pos_n);
                Expr** rest = malloc(sizeof(Expr*) * rest_n);
                size_t ci = 0, ri = 0;
                for (size_t i = 0; i < bc; i++) {
                    Expr* f = base->data.function.args[i];
                    if (is_positive_numeric(f)) coef[ci++] = expr_copy(f);
                    else                        rest[ri++] = expr_copy(f);
                }
                Expr* coef_base = (pos_n == 1) ? coef[0]
                    : expr_new_function(expr_new_symbol(SYM_Times), coef, pos_n);
                Expr* rest_base = (rest_n == 1) ? rest[0]
                    : expr_new_function(expr_new_symbol(SYM_Times), rest, rest_n);
                free(coef);
                free(rest);
                Expr* coef_pow = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ coef_base, expr_copy(exp) }, 2);
                Expr* rest_pow = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ rest_base, expr_copy(exp) }, 2);
                Expr* result = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ coef_pow, rest_pow }, 2);
                return eval_and_free(result);
            }
        }
    }

    /* Power-of-Power composition: Power[Power[B, E_inner], exp] ->
     * Power[B, E_inner * exp].
     *
     * Sound when (a) exp is an integer (the identity holds for any B
     * since integer powers don't cross branch cuts), or (b) B is known
     * positive (the principal-branch identity (B^E_inner)^exp =
     * B^(E_inner * exp) holds without crossing branch cuts). Without
     * the positivity guard for non-integer exp we would silently break
     * Sqrt[(-1)^2] = 1 vs (-1)^(2 * 1/2) = -1.
     *
     * The positive-base extension is what reduces Sqrt[Power[2, -2/3]]
     * to Power[2, -1/3] -- needed for the inner radical that emerges
     * from Sqrt[(1/54)^(2/3)] after the rational-base distribution
     * splits it into 1/9 * Power[2, -2/3].
     */
    if (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL
        && base->data.function.head->data.symbol.name == SYM_Power
        && base->data.function.arg_count == 2) {
        Expr* inner_base = base->data.function.args[0];
        Expr* inner_exp  = base->data.function.args[1];
        /* (B^p)^q == B^(p q) is sound when (a) the outer exponent q is an
         * integer (integer powers cross no branch cut for any B), or (b) B is
         * positive AND the inner exponent p is real -- then B^p is a positive
         * real and (B^p)^q = B^(p q) holds for any q, or (c) the inner exponent
         * p is a non-integer rational with |p|<1 -- then for ANY complex B the
         * intermediate B^p has argument p*Arg(B) in (-pi,pi], so no branch cut
         * is crossed and the exponents merge for any q (e.g.
         * (z^(2/3))^(1/2) = z^(1/3), Sqrt[Sqrt[a]] = a^(1/4)). Without the "p
         * real" guard in (b), symbolic p collapses incorrectly: e.g. (E^x)^y
         * and (2^x)^y would fold to E^(x y) / 2^(x y), but x may be complex, so
         * they must stay unevaluated (matching Mathematica). */
        /* (d) B = Abs[u], a nonnegative real, and p, q both exact rationals:
         * (|u|^p)^q = |u|^(p q), so Sqrt[Abs[x]^2] = Abs[x] and
         * (Abs[x]^3)^(1/3) = Abs[x] -- which is what makes the 2-norm of a
         * one-element vector (and the Frobenius norm of a 1x1 matrix) Abs[x],
         * as in the reference. An inexact or irrational exponent
         * ((Abs[x]^2)^Pi, (Abs[x]^2.)^0.5) is left alone, also as there. */
        int64_t ap_, aq_, bp_, bq_;
        bool abs_rational = head_is(inner_base, SYM_Abs)
                         && inner_base->data.function.arg_count == 1
                         && is_rational(inner_exp, &ap_, &aq_)
                         && is_rational(exp, &bp_, &bq_);
        bool can_compose = (exp->type == EXPR_INTEGER)
                        || (is_known_positive_pwr(inner_base)
                            && is_real_number(inner_exp))
                        || inner_exp_abs_lt_one(inner_exp)
                        || abs_rational;
        /* (e) B a real numeric quantity of certified sign (Sqrt[2] - 1,
         * Log[2], a real Root[...]), p and q exact rationals: B > 0 is (b)
         * for a base is_known_positive_pwr cannot see, and for B < 0 with p
         * an even integer B^p = (-B)^p, so (B^p)^q = (-B)^(p q).  Without it
         * Sqrt[Root[#^3 - # - 1 &, 1]^2] stayed unevaluated (in the rational
         * integrator's ArcTan coefficients, Sqrt[Root[...]^-2]), and so did
         * Sqrt[(1 - Sqrt[2])^2].  The sign is certified (an exact closed form
         * is never signed from a rounded value); undecided leaves it alone. */
        Expr* neg_base = NULL;
        if (!can_compose && is_rational(inner_exp, &ap_, &aq_) && is_rational(exp, &bp_, &bq_)
            && expr_is_numeric_quantity(inner_base)) {
            int sb = 0;
            if (numeric_certified_real_sign(inner_base, &sb) == 1) {
                if (sb > 0) can_compose = true;
                else if (sb < 0 && aq_ == 1 && ap_ % 2 == 0) {
                    can_compose = true;
                    neg_base = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1), expr_copy(inner_base) }, 2));
                }
            }
        }
        if (can_compose) {
            Expr* t_args[2] = { expr_copy(inner_exp), expr_copy(exp) };
            Expr* new_exp = expr_new_function(expr_new_symbol(SYM_Times), t_args, 2);
            Expr* p_args[2] = { neg_base ? neg_base : expr_copy(inner_base), new_exp };
            return expr_new_function(expr_new_symbol(SYM_Power), p_args, 2);
        }
    }

    {
        Expr* simp = simplify_exp_log(base, exp);
        if (simp) return simp;
        simp = split_exp_log_sum(base, exp);
        if (simp) return simp;
    }

    /* Perfect-power base unification: Power[b^k, p/q] -> Power[b, k*p/q]
     * with k maximal (b smallest). Run before integer-part extraction so
     * the residue under the radical is always over the smallest possible
     * base. Examples:
     *   4^(2/3)   -> 2^(4/3) -> 2 * 2^(1/3)
     *   9^(1/3)   -> 3^(2/3)
     *   8^(5/3)   -> 2^5 = 32
     *   1024^(1/2) -> 2^5 = 32
     * Restricted to positive bases (negative perfect powers don't
     * commute with arbitrary p/q on the principal branch -- see
     * find_min_perfect_base for the full argument). */
    {
        int64_t pp_, qq_;
        /* Accept both EXPR_INTEGER (>= 4, the threshold below which
         * find_min_perfect_base cannot make progress: 0,1 are degenerate
         * and 2,3 are primes) and EXPR_BIGINT (always >= 4 here since any
         * BigInt that survived normalisation does not fit in int64). The
         * downstream find_min_perfect_base wants the full mpz_t, so the
         * conversion goes through expr_to_mpz uniformly. */
        bool base_is_pp_candidate =
            (base->type == EXPR_INTEGER && base->data.integer >= 4)
            || (base->type == EXPR_BIGINT && mpz_sgn(base->data.bigint) > 0);
        if (base_is_pp_candidate && is_rational(exp, &pp_, &qq_) && qq_ > 1) {
            mpz_t n_z, b_z;
            expr_to_mpz(base, n_z);
            mpz_init(b_z);
            int64_t k_total = 0;
            if (find_min_perfect_base(n_z, b_z, &k_total)) {
                /* New exponent = k_total * pp_ / qq_; check int64 overflow. */
                int64_t kp;
                if (!ci_mul_i64(k_total, (int64_t)pp_, &kp)) {
                    int64_t new_p = kp;
                    Expr* new_base_e;
                    if (mpz_fits_slong_p(b_z)) {
                        new_base_e = expr_new_integer((int64_t)mpz_get_si(b_z));
                    } else {
                        new_base_e = expr_bigint_normalize(expr_new_bigint_from_mpz(b_z));
                    }
                    /* make_rational reduces and collapses to integer when
                     * the gcd makes the denominator 1. */
                    Expr* new_exp_e = make_rational(new_p, qq_);
                    Expr* new_pow = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ new_base_e, new_exp_e }, 2);
                    mpz_clear(b_z);
                    mpz_clear(n_z);
                    /* Recurse via evaluate so the reduced expression flows
                     * through the integer-part extraction below. The new
                     * base is strictly smaller, so termination is guaranteed
                     * (it will not be a perfect power again). evaluate()
                     * copies its input; the caller must free new_pow.
                     * Per the BuiltinFunc convention, we do NOT free res. */
                    Expr* result = evaluate(new_pow);
                    expr_free(new_pow);
                    return result;
                }
            }
            mpz_clear(b_z);
            mpz_clear(n_z);
        }
    }

    /* Integer base, rational exponent p/q with q > 1.
     *
     * For positive base n, decompose n^(p/q) into an integer/rational
     * coefficient and a residual radical:
     *
     *   1. Integer-part extraction (only for p >= q; p < q including all
     *      negative p stays in the residual). Write p = a*q + b with
     *      0 <= b < q so n^(p/q) = n^a * n^(b/q).
     *   2. Perfect-q-th-power reduction. Write n = m^q * r with r free of
     *      q-th-power factors, so n^(b/q) = m^b * r^(b/q).
     *
     * Combined: n^(p/q) = (n^a * m^b) * r^(b/q).
     *
     * Negative b (when 0 < -p < q, i.e., we kept a=0 and b=p<0) yields a
     * rational coefficient n^a / m^|b| and a Power[r, b/q] residue with a
     * negative exponent — the surrounding Times canonicalizer fuses
     * those into a single Power if a same-base coefficient is present.
     *
     * We compute the coefficient in GMP to handle bigint promotion
     * automatically; the residue is at most a single Power node. No
     * recursive evaluator round-trips. */
    int64_t p, q;
    /* Negative BigInt base with even q == 2: route through the existing
     * Sqrt[-n] = I^p * Sqrt[|n|] identity by recursing on the positive
     * BigInt. The int64-only path below cannot fit |n| when it overflows;
     * this specialised branch is the BigInt equivalent of the q == 2
     * arm at the head of the EXPR_INTEGER block. */
    if (base->type == EXPR_BIGINT
        && mpz_sgn(base->data.bigint) < 0
        && is_rational(exp, &p, &q) && q == 2) {
        mpz_t pos;
        mpz_init(pos);
        mpz_neg(pos, base->data.bigint);
        Expr* pos_base = expr_bigint_normalize(expr_new_bigint_from_mpz(pos));
        mpz_clear(pos);

        int64_t pmod = ((p % 4) + 4) % 4;
        int i_sign = (pmod == 1) ? 1 : -1;
        Expr* i_val = expr_new_function(expr_new_symbol(SYM_Complex),
            (Expr*[]){expr_new_integer(0), expr_new_integer(i_sign)}, 2);
        Expr* pos_power_args[2] = { pos_base, expr_copy(exp) };
        Expr* pos_power = expr_new_function(expr_new_symbol(SYM_Power), pos_power_args, 2);
        Expr* rest = evaluate(pos_power);
        expr_free(pos_power);

        bool rest_is_one = (rest->type == EXPR_INTEGER && rest->data.integer == 1);
        if (rest_is_one) {
            expr_free(rest);
            return i_val;
        }
        Expr* t_args[2] = { i_val, rest };
        return expr_new_function(expr_new_symbol(SYM_Times), t_args, 2);
    }

    /* Positive BigInt base, exponent p/q (q > 1): pull the q-th-power part
     * found by trial division out of the radical, n^(p/q) = m^p r^(p/q) with
     * n = m^q r -- the int64 path's factor_out_kth_power, for a radicand past
     * int64 (Sqrt[2*10^40] is 10^20 Sqrt[2]). Trial division is bounded: a
     * q-th-power factor made of large primes stays under the radical, as for
     * an int64 radicand whose factorisation is out of reach. */
    if (base->type == EXPR_BIGINT && mpz_sgn(base->data.bigint) > 0
        && is_rational(exp, &p, &q) && q > 1 && q <= 64) {
        mpz_t r, m;
        mpz_init_set(r, base->data.bigint);
        mpz_init_set_ui(m, 1);
        for (unsigned long d = 2; d <= 10000; d += (d == 2 ? 1 : 2)) {
            if (!mpz_divisible_ui_p(r, d)) continue;
            unsigned long e = 0;
            while (mpz_divisible_ui_p(r, d)) { mpz_divexact_ui(r, r, d); e++; }
            /* d^(e mod q) stays in the residue; d^(e div q) moves to m. */
            for (unsigned long t = 0; t < e % (unsigned long)q; t++) mpz_mul_ui(r, r, d);
            for (unsigned long t = 0; t < e / (unsigned long)q; t++) mpz_mul_ui(m, m, d);
            if (mpz_cmp_ui(r, 1) == 0) break;
        }
        if (mpz_cmp_ui(m, 1) > 0) {
            Expr* m_e = expr_bigint_normalize(expr_new_bigint_from_mpz(m));
            Expr* r_e = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
            mpz_clear(r); mpz_clear(m);
            Expr* coef = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ m_e, expr_new_integer(p) }, 2);
            Expr* rad = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ r_e, expr_copy(exp) }, 2);
            return expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ coef, rad }, 2);
        }
        mpz_clear(r); mpz_clear(m);
    }

    if (base->type == EXPR_INTEGER && is_rational(exp, &p, &q) && q > 1) {
        int64_t n = base->data.integer;
        /* INT64_MIN = -2^63 has no int64 magnitude: every "-n" below would
         * overflow (Sqrt[-2^63] recursed on itself and crashed). On the
         * principal branch (-a)^r = (-1)^r a^r for real a > 0, so split off
         * the sign and let the evaluator finish both powers exactly:
         * (-2^63)^(p/q) = (-1)^(p/q) * 2^(63 p/q). */
        if (n == INT64_MIN) {
            Expr* e63 = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(63), expr_copy(exp) }, 2);
            Expr* sgn = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_integer(-1), expr_copy(exp) }, 2);
            Expr* mag = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_integer(2), e63 }, 2);
            return expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ sgn, mag }, 2);
        }
        /* A negative base, root above 2: the canonical radical form,
         * whose sign rides on the group with the same exponent
         * ((-12)^(1/3) = (-3)^(1/3) 2^(2/3), (-4)^(1/3) = (-1)^(1/3) 2^(2/3)). */
        if (n < -1 && p > 0 && q > 2) {
            bool stays;
            Expr* rc = power_radcanon(n, 1, p, q, &stays);
            if (rc) return rc;
            if (stays) return NULL;
        }
        bool n_negative = (n < 0);
        if (n_negative) {
            /* q==2: (-n)^(p/2) = I^p * |n|^(p/2) on the principal branch.
             * p is odd in canonical form (gcd(p, 2) = 1), so I^p reduces to
             *   p mod 4 == 1  ->  I
             *   p mod 4 == 3  ->  -I
             * (Negative p is normalised by ((p % 4) + 4) % 4.) Covers both
             * Sqrt[-n] = I Sqrt[n] (p == 1) and the higher-power cases like
             * (-1)^(3/2) = -I, (-12)^(3/2) = -24 I Sqrt[3]. */
            if (q == 2) {
                int64_t pmod = ((p % 4) + 4) % 4;
                int i_sign = (pmod == 1) ? 1 : -1;     /* p odd => pmod in {1,3} */
                Expr* i_val = expr_new_function(expr_new_symbol(SYM_Complex),
                    (Expr*[]){expr_new_integer(0), expr_new_integer(i_sign)}, 2);
                Expr* pos_base = expr_new_integer(-n);
                Expr* tmp_p_args[2] = { pos_base, expr_copy(exp) };
                Expr* tmp_power = expr_new_function(expr_new_symbol(SYM_Power), tmp_p_args, 2);
                Expr* rest = builtin_power(tmp_power);
                if (!rest) rest = tmp_power; else expr_free(tmp_power);
                bool rest_is_one = (rest->type == EXPR_INTEGER
                                    && rest->data.integer == 1);
                if (rest_is_one) {
                    expr_free(rest);
                    return i_val;
                }
                Expr* t_args[2] = { i_val, rest };
                return expr_new_function(expr_new_symbol(SYM_Times), t_args, 2);
            }
            /* Even q >= 4: for base == -1 we can still do integer-part
             * extraction -- (-1)^(p/q) = (-1)^a_int * (-1)^(b_rem/q) with
             * |b_rem| < q -- so e.g. (-1)^(5/4) -> -(-1)^(1/4). Another
             * negative base under a positive exponent went to the canonical
             * radical form above; under a negative exponent it is
             * (-1)^(p/q) |n|^(p/q) ((-16)^(-1/4) = -(-1)^(3/4)/2). */
            if (q % 2 == 0 && n != -1)
                return p < 0 ? power_negbase_negexp(-n, 1, p, q) : NULL;
            /* Odd q (any negative base), or base == -1 with even q: fall
             * through.  The transformation is
             *   (-n)^(p/q) = (-n)^a * (-n)^(b/q)        [where p = a*q + b]
             *              = (-1)^a * n^a * (-1)^(b/q) * n^(b/q)
             *              = (-1)^a * (m^b * n^a) * (-r)^(b/q)
             * which canonicalizes to a (signed) integer/rational coefficient
             * times Power[-r, b/q]. The sign comes from (-1)^a. */
        }
        int64_t abs_n = n_negative ? -n : n;

        int64_t a_int = 0;
        int64_t b_rem = p;
        if (n_negative) {
            /* Negative base: use FLOOR division so the residual exponent
             * b_rem/q lands in [0, 1), matching Mathematica's canonical
             * form for (-1)^r. The pulled-out (-1)^a_int becomes a sign
             * (or, via the q==2 arm above, an I) that merges into the
             * coefficient. Soundness: (-1)^(p/q) = (-1)^a_int *
             * (-1)^(b_rem/q) is exact for the principal branch e^{i pi x},
             * for any integer split p = a_int*q + b_rem. Runs even when
             * |p|<q so a negative residue like (-1)^(-1/5) is normalised:
             *   -1/5 -> a_int=-1, b_rem=4 -> -(-1)^(4/5).
             * C99 `/` truncates toward zero; correct downward when the
             * remainder is negative (q>0 here). */
            a_int = p / q;
            b_rem = p - a_int * q;
            if (b_rem < 0) { a_int -= 1; b_rem += q; }
        } else if (p >= q || p <= -q) {
            /* Positive base: write p = a_int*q + b_rem with |b_rem|<q and
             * b_rem same-sign as p (truncation toward zero). Skip when
             * |p|<q (no integer part to extract; the perfect-q-th-power
             * reduction below still runs). */
            a_int = p / q;
            b_rem = p - a_int * q;
        }

        int64_t m, r;
        factor_out_kth_power(abs_n, q, &m, &r);

        if (a_int != 0 || m > 1) {
            /* Build coeff = abs_n^a_int * m^b_rem in GMP, distributing each
             * factor to either numerator or denominator by its sign. Both
             * a_int and b_rem may be negative; the GCD reduction below
             * normalises into a canonical Rational[num, den] (or plain
             * integer when den==1). */
            /* Both powers have the exponent of the input (2^(2^40 + 1/2) has
             * a_int = 2^40): past GMP's range mpz_pow_ui aborted the process,
             * so they get bigint_pow's bound -- General::ovfl, Overflow[]. */
            {
                mpz_t chk; mth_mpz_init_set_i64(chk, abs_n);
                uint64_t ea = a_int > 0 ? (uint64_t)a_int : (uint64_t)0 - (uint64_t)a_int;
                uint64_t eb = b_rem > 0 ? (uint64_t)b_rem : (uint64_t)0 - (uint64_t)b_rem;
                bool ok = int_power_representable(chk, ea);
                if (ok && b_rem != 0 && m > 1) {
                    mth_mpz_set_i64(chk, m);
                    ok = int_power_representable(chk, eb);
                }
                mpz_clear(chk);
                /* a_int carries the exponent's sign (b_rem when a_int is 0);
                 * the sign or phase of a negative base is left out, as it
                 * is from Overflow[] */
                if (!ok) return (a_int != 0 ? a_int : b_rem) > 0 ? int_power_overflow()
                                                                 : int_power_underflow(false);
            }
            mpz_t num_z, den_z;
            mpz_init_set_ui(num_z, 1);
            mpz_init_set_ui(den_z, 1);
            if (a_int != 0) {
                mpz_t t; mth_mpz_init_set_i64(t, abs_n);
                mpz_pow_ui(t, t, (unsigned long)(a_int > 0 ? a_int : -a_int));
                if (a_int > 0) mpz_mul(num_z, num_z, t);
                else            mpz_mul(den_z, den_z, t);
                mpz_clear(t);
            }
            if (b_rem != 0 && m > 1) {
                mpz_t t; mth_mpz_init_set_i64(t, m);
                mpz_pow_ui(t, t, (unsigned long)(b_rem > 0 ? b_rem : -b_rem));
                if (b_rem > 0) mpz_mul(num_z, num_z, t);
                else            mpz_mul(den_z, den_z, t);
                mpz_clear(t);
            }
            mpz_t g_z; mpz_init(g_z);
            mpz_gcd(g_z, num_z, den_z);
            if (mpz_cmp_ui(g_z, 1) > 0) {
                mpz_divexact(num_z, num_z, g_z);
                mpz_divexact(den_z, den_z, g_z);
            }
            mpz_clear(g_z);

            Expr* coeff;
            if (mpz_cmp_ui(den_z, 1) == 0) {
                coeff = expr_bigint_normalize(expr_new_bigint_from_mpz(num_z));
            } else {
                Expr* num_e = expr_bigint_normalize(expr_new_bigint_from_mpz(num_z));
                Expr* den_e = expr_bigint_normalize(expr_new_bigint_from_mpz(den_z));
                coeff = expr_new_function(expr_new_symbol(SYM_Rational),
                                          (Expr*[]){num_e, den_e}, 2);
            }
            mpz_clear(num_z); mpz_clear(den_z);

            /* For negative n, integer-part a contributes (-1)^a to the
             * coefficient. Even a -> +; odd a -> negate. */
            if (n_negative && (a_int % 2 != 0)) {
                coeff = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), coeff }, 2);
                coeff = eval_and_free(coeff);
            }

            /* residue = Power[res_base, b_rem/q] where res_base is
             * +r for positive n and -r for negative n (the (-1)^(b/q)
             * factor merges with r^(b/q) into (-r)^(b/q)). When b_rem == 0
             * (only reachable if q == 1, excluded here) or res_base == 1
             * the residue is 1. For negative n with r == 1, res_base == -1
             * and we keep Power[-1, b/q] as the residue (Mathematica form
             * "(-1)^(b/q)"). */
            int64_t res_base = n_negative ? -r : r;
            Expr* residue;
            if (b_rem == 0 || res_base == 1) {
                residue = expr_new_integer(1);
            } else {
                /* p/q is in lowest terms by construction, so gcd(b_rem, q)
                 * divides gcd(p, q) = 1. make_rational still normalises. */
                Expr* new_exp = make_rational(b_rem, q);
                residue = expr_new_function(expr_new_symbol(SYM_Power),
                                            (Expr*[]){expr_new_integer(res_base), new_exp}, 2);
            }

            bool coeff_is_one = (coeff->type == EXPR_INTEGER && coeff->data.integer == 1);
            bool residue_is_one = (residue->type == EXPR_INTEGER && residue->data.integer == 1);
            if (residue_is_one) { expr_free(residue); return coeff; }
            if (coeff_is_one) { expr_free(coeff); return residue; }
            return expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){coeff, residue}, 2);
        }

        /* Heterogeneous-prime residue split. Reached when a_int == 0
         * AND m == 1, i.e. abs_n has no perfect q-th-power factor and
         * the exponent's |numerator| < q so no integer part to extract
         * -- the existing block above bails. If abs_n still factors
         * into multiple distinct primes with non-uniform per-prime
         * effective exponents (a_i * b_rem mod q), split into a
         * canonical product of distinct-prime powers. This is what
         * upgrades 18^(1/3) from unevaluated to 2^(1/3) * 3^(2/3),
         * 12^(1/3) to 2^(2/3) * 3^(1/3), etc. For uniform-exponent
         * residues like 6^(1/3) and 30^(1/3), power_split_residue
         * returns NULL and the input form survives.
         *
         * Restricted to a positive base (a negative b_rem splits as the
         * reciprocal: 12^(-1/3) = 2^(-2/3) 3^(-1/3), the form 1/12^(1/3)
         * takes); a negative base keeps its residue shape. The
         * variants of integer-extracted residues (e.g. inside the
         * 18^(5/3) = 18 * 18^(2/3) construction above) are picked up
         * on the recursive evaluator pass: Power[18, 2/3] re-enters
         * builtin_power and hits this same path. */
        if (!n_negative && b_rem != 0 && r > 1) {
            Expr* split = power_split_residue(r, b_rem, q);
            if (split) return split;
        }
    }

    /* Trig / hyperbolic reciprocal naming: Power[Cos[x], -k] -> Sec[x]^k, etc.
     * The parser collapses 1/Cos[x] to Power[Cos[x], -1] without going through
     * Times, so the Times-level canonicalizer never sees these solo cases. */
    if (exp->type == EXPR_INTEGER) {
        Expr* tc = trig_canon_power(base, exp->data.integer);
        if (tc) return tc;
    }

    return NULL;
}

Expr* builtin_sqrt(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Sqrt", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    /* Programmatic Sqrt[Interval[...]] (parser rewrites surface Sqrt to Power
     * before this point, so this covers only C-constructed calls). */
    if (is_interval(arg)) { Expr* r = interval_apply_function("Sqrt", arg); if (r) return r; }

    Expr* half = make_rational(1, 2);
    Expr* p_args[2] = { expr_copy(arg), half };
    return expr_new_function(expr_new_symbol(SYM_Power), p_args, 2);
}
