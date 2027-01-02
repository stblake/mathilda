/* Mathilda — numeric evaluation implementation.
 *
 * See numeric.h for the module-level overview and extensibility notes.
 *
 * This file implements `N[expr]` / `N[expr, prec]`. Phase 1 targets
 * machine-precision IEEE doubles; Phase 2 (gated behind USE_MPFR) adds
 * MPFR arbitrary precision. Phase-2 extension points are marked with
 * an inline "Phase 2" marker so the eventual additions are obvious.
 */

#include "numeric.h"
#include "interval.h"       /* N of an Interval rounds outward */
#include "infinity_rules.h"
#include "stack_guard.h"

#include "arithmetic.h"
#include "attr.h"
#include "eval.h"
#include "core.h"        /* tc_register_unwind_counter: NMemo depth */
#include "symtab.h"
#include "match.h"
#include "sym_names.h"
#include "sym_intern.h"   /* intern_symbol: the held-value registry */
#include "root_numeric.h"
#include "root.h"        /* rootsum_expand_over_roots: N over a RootSum */
#include "sparse/sparse.h"  /* N over a SparseArray */
#include "linkedlist.h"
#include "ndarray.h"    /* ndt_get_i / ndarray_to_nested_list: N over a packed
                         * integer buffer widens it to float64 in place. */

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "pack.h"      /* ndbuild_open: N[exact array] straight into a buffer */
#include "checked_alloc.h" /* mth_bigint_bits_ok, mth_nomem_abort: N[x, huge] */
#include "print.h"     /* expr_to_string: N::meprec text */
#include "stieltjesgamma.h" /* numeric_stieltjes_n: N of an NHoldFirst constant */
#include "flint_qqbar.h"  /* flint_qqbar_part_sign: the side of a branch cut */
#include "calculus/integrate_converge.h"  /* integrate_conv_certify: N of a divergent Integrate */
#include "flint_num_bridge.h"  /* flint_num_elliptic_inc_sided */
#if defined(USE_FLINT) && defined(USE_MPFR)
#include <flint/arb.h>   /* arb twins of the MPFR elementary functions */
#include <flint/arf.h>
#endif

/* M_PI and M_E are POSIX/GNU extensions, not part of C99. glibc hides them
 * under -std=c99, so provide portable fallbacks here. */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E  2.71828182845904523536
#endif

/* ------------------------------------------------------------------------
 *  Precision unit conversion
 *
 *  Mathematica talks about decimal digits of precision; MPFR talks about
 *  binary bits. The ratio is log2(10) ≈ 3.3219280948873626. We round up on
 *  conversion so the stored value always carries at least the requested
 *  information content.
 * ---------------------------------------------------------------------- */

static const double LOG2_10 = 3.3219280948873626;

/* See numeric.h: a w-bit mantissa carries w - NUMERIC_PREC_GUARD_BITS bits of
 * precision, except the reserved machine width DBL_MANT_DIG (no guard) and the
 * width one above it, which stands in for the precision that would land on 53. */
long numeric_precision_bits_width(long prec_bits) {
    if (prec_bits < 1) prec_bits = 1;
    long w = prec_bits + NUMERIC_PREC_GUARD_BITS;
    if (w == (long)DBL_MANT_DIG) w++;
    return w;
}

long numeric_width_precision_bits(long width) {
    if (width == (long)DBL_MANT_DIG) return (long)DBL_MANT_DIG;
    if (width == (long)DBL_MANT_DIG + 1) return (long)DBL_MANT_DIG - NUMERIC_PREC_GUARD_BITS;
    return width > NUMERIC_PREC_GUARD_BITS ? width - NUMERIC_PREC_GUARD_BITS : 1;
}

long numeric_digits_to_bits(double digits) {
    if (!(digits > 0.0)) return numeric_precision_bits_width(1);
    if (digits > 1e15) digits = 1e15;
    return numeric_precision_bits_width((long)ceil(digits * LOG2_10));
}

double numeric_bits_to_digits(long bits) {
    if (bits <= 0) return 0.0;
    double p = (double)numeric_width_precision_bits(bits) / LOG2_10;
    if (bits != (long)DBL_MANT_DIG) {
        /* the width N[x, d] gives for a whole d reads back as exactly d */
        long d = (long)floor(p + 1e-9);
        if (d >= 1 && numeric_digits_to_bits((double)d) == bits) return (double)d;
    }
    return p;
}

/* ------------------------------------------------------------------------
 *  Constants registry
 *
 *  To add a new named constant: append a row to `kConstants` below. The
 *  machine value is the double you want `N[Name]` to produce. The optional
 *  `mpfr_fill` callback (Phase 2) writes the constant at arbitrary
 *  precision; leave NULL if no MPFR implementation exists yet.
 *
 *  Passing through unevaluated symbols (Infinity, True, etc.) is handled
 *  by the default path in `numericalize` — they are simply not listed here.
 * ---------------------------------------------------------------------- */

#ifdef USE_MPFR
#include <mpfr.h>
#include "numeric_complex.h"   /* mpfr_complex_exp: N of E^(complex) */
typedef void (*NumericMpfrFill)(mpfr_t out, mpfr_prec_t bits);
#else
typedef void (*NumericMpfrFill)(void);  /* placeholder for ABI stability */
#endif

typedef struct {
    const char*      name;
    double           machine_value;
    NumericMpfrFill  mpfr_fill;     /* NULL if not implemented */
} NumericConstant;

/* Forward declarations for future MPFR fillers. Not implemented in Phase 1. */
/* Phase 2 */
#ifdef USE_MPFR
static void fill_mpfr_pi(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_e (mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_eulergamma(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_catalan(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_goldenratio(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_degree(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_machineprecision(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_goldenangle(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_glaisher(mpfr_t out, mpfr_prec_t bits);
static void fill_mpfr_khinchin(mpfr_t out, mpfr_prec_t bits);
#define MPFR_FILL(fn) fn
#else
#define MPFR_FILL(fn) NULL
#endif

static const NumericConstant kConstants[] = {
    { "Pi",          M_PI,                                       MPFR_FILL(fill_mpfr_pi)          },
    { "E",           M_E,                                        MPFR_FILL(fill_mpfr_e)           },
    { "EulerGamma",  0.5772156649015328606065120900824024310421, MPFR_FILL(fill_mpfr_eulergamma)  },
    { "Catalan",     0.9159655941772190150546035149323841107741, MPFR_FILL(fill_mpfr_catalan)     },
    { "GoldenRatio", 1.6180339887498948482045868343656381177203, MPFR_FILL(fill_mpfr_goldenratio) },
    { "Degree",      M_PI / 180.0,                               MPFR_FILL(fill_mpfr_degree)      },
    { "GoldenAngle", 2.3999632297286533222315555066336138531249, MPFR_FILL(fill_mpfr_goldenangle) },
    { "Glaisher",    1.2824271291006226368753425688697917277676, MPFR_FILL(fill_mpfr_glaisher)    },
    { "Khinchin",    2.6854520010653064453097148354817956938203, MPFR_FILL(fill_mpfr_khinchin)    },
    /* the digits of a machine number, 53 Log10[2]: a numeric constant, so
     * MachinePrecision < 17 and N[MachinePrecision] evaluate (Precision of a
     * machine-precision value is the symbol, numeric-tower review C9b) */
    { "MachinePrecision", 15.954589770191003346328161420398130612,  MPFR_FILL(fill_mpfr_machineprecision) },
};
static const size_t kConstantCount = sizeof(kConstants) / sizeof(kConstants[0]);

static const NumericConstant* find_constant(const char* name) {
    if (!name) return NULL;
    for (size_t i = 0; i < kConstantCount; ++i) {
        if (strcmp(kConstants[i].name, name) == 0) return &kConstants[i];
    }
    return NULL;
}

bool numeric_constant_machine_value(const char* name, double* out) {
    const NumericConstant* c = find_constant(name);
    if (!c) return false;
    if (out) *out = c->machine_value;
    return true;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------------
 *  MPFR propagation helpers used by Plus/Times/Power/trig/hyperbolic/log.
 *
 *  These keep each builtin's per-function code focused on the math; the
 *  precision arithmetic and type juggling is centralized here.
 * ---------------------------------------------------------------------- */

/* Max precision of the MPFR values contained in `e`, or 0 if `e` carries
 * none. Descends through Complex[...] so that e.g. Complex[3.14`50, 0]
 * contributes 50 digits. */
static long expr_max_mpfr_prec(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
    if (e->type == EXPR_FUNCTION) {
        Expr *re, *im;
        if (is_complex((Expr*)e, &re, &im)) {
            long a = expr_max_mpfr_prec(re);
            long b = expr_max_mpfr_prec(im);
            return a > b ? a : b;
        }
    }
    return 0;
}

long numeric_combined_bits(const Expr* a, const Expr* b, long default_bits) {
    long pa = expr_max_mpfr_prec(a);
    long pb = expr_max_mpfr_prec(b);
    long m  = pa > pb ? pa : pb;
    if (m <= 0) m = default_bits;
    if (m <= 0) m = 53;  /* safety floor: IEEE double precision */
    return m;
}

bool numeric_any_mpfr(const Expr* a, const Expr* b) {
    return expr_max_mpfr_prec(a) > 0 || expr_max_mpfr_prec(b) > 0;
}

/* Minimum precision among the inexact (Real/MPFR) leaves of `e`, descending
 * into Complex[...]; 0 if there is no inexact leaf. A machine Real counts as
 * 53 bits, an MPFR as its own precision; exact atoms impose no constraint. */
long numeric_min_inexact_bits(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return 53;
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
    if (e->type == EXPR_FUNCTION) {
        Expr *re, *im;
        if (is_complex((Expr*)e, &re, &im)) {
            long a = numeric_min_inexact_bits(re);
            long b = numeric_min_inexact_bits(im);
            if (a == 0) return b;          /* re exact: only im constrains */
            if (b == 0) return a;          /* im exact: only re constrains */
            return a < b ? a : b;          /* both inexact: tighter wins */
        }
    }
    return 0;                              /* exact atom: no constraint */
}

typedef int (*MpfrBinaryOp)(mpfr_t, const mpfr_t, const mpfr_t, mpfr_rnd_t);

/* An approximate zero carries only accuracy: the precision of its width IS
 * its accuracy in bits (Accuracy[0``a] = a; the width carries the guard bits
 * on top, numeric.h). When x + y
 * cancels exactly, the zero knows the sum only as well as the operands knew
 * their values, p - log2 max(|x|, |y|) bits below the units place -- not the
 * bare p bits it was computed with, which would make N[1/34, 30] -
 * N[1/34, 30] ~ 2^-100 uncertain where it is ~ 2^-105, and N[10^10, 30] -
 * N[10^10, 30] ~ 2^-100 where it is ~ 2^-67. Rounded down, so the accuracy
 * is never overstated. */
/* The precision in bits of a width, as a double for the accuracy formulas. */
static double width_prec(mpfr_prec_t w) {
    return (double)numeric_width_precision_bits((long)w);
}

/* Make `z` a zero of accuracy `acc` bits (stored at the width that carries
 * it), unless the accuracy is absurd. */
static void set_zero_accuracy(mpfr_t z, double acc) {
    if (acc < 1.0) acc = 1.0;
    if (acc > (double)MPFR_PREC_MAX / 4) return;
    mpfr_set_prec(z, (mpfr_prec_t)numeric_precision_bits_width((long)acc));
    mpfr_set_zero(z, +1);
}

static void cancelled_zero_accuracy(mpfr_t s, const mpfr_t x, const mpfr_t y) {
    if (!mpfr_zero_p(s) || (!mpfr_regular_p(x) && !mpfr_regular_p(y))) return;
    /* A 53-bit sum is a machine sum whose operands lie outside the double
     * range; its zero is the machine 0., which has no accuracy to scale
     * (Exp[1000.] - Exp[1000.] + 1/3 was 0.33 with one bit). */
    if (mpfr_get_prec(s) == 53) return;
    const mpfr_srcptr big = !mpfr_regular_p(y) ? x
                          : !mpfr_regular_p(x) ? y
                          : (mpfr_cmpabs(x, y) >= 0 ? x : y);
    long e;
    double m = mpfr_get_d_2exp(&e, big, MPFR_RNDN);
    set_zero_accuracy(s, floor(width_prec(mpfr_get_prec(s)) - ((double)e + log2(fabs(m)))));
}

/* The scaled accuracy of an approximate zero in a product or quotient. A
 * zero known to within 2^-a (a bits of accuracy, its bit precision) times a
 * nonzero y is known to within |y| 2^-a, so the product keeps a - log2|y|
 * bits; 0/y keeps a + log2|y|; 0 times 0 adds the two accuracies. The bits
 * the operation was computed with say nothing about a zero's uncertainty:
 * without this, 0``80 N[10^50, 100] stayed 0``80 (it is 0``30) and
 * 0``80 / 10^35 stayed 0``80 (it is 0``115). Rounded down, so never
 * overstated; `za`/`zb` are the operands as given (a zero's own bits). */
void numeric_scaled_zero_accuracy(mpfr_ptr out, const Expr* za, const Expr* zb,
                                  mpfr_srcptr x, mpfr_srcptr y, bool is_div) {
    if (!mpfr_zero_p(out) || mpfr_get_prec(out) == 53) return;   /* 53: machine */
    const bool x0 = za->type == EXPR_MPFR && mpfr_zero_p(za->data.mpfr);
    const bool y0 = zb->type == EXPR_MPFR && mpfr_zero_p(zb->data.mpfr);
    double acc;
    if (x0 && y0) {
        if (is_div) return;
        acc = width_prec(mpfr_get_prec(za->data.mpfr)) + width_prec(mpfr_get_prec(zb->data.mpfr));
    } else if (x0 && mpfr_regular_p(y)) {
        long e;
        double m = mpfr_get_d_2exp(&e, y, MPFR_RNDN);
        double l = (double)e + log2(fabs(m));
        acc = floor(width_prec(mpfr_get_prec(za->data.mpfr)) + (is_div ? l : -l));
    } else if (y0 && !is_div && mpfr_regular_p(x)) {
        long e;
        double m = mpfr_get_d_2exp(&e, x, MPFR_RNDN);
        acc = floor(width_prec(mpfr_get_prec(zb->data.mpfr)) - ((double)e + log2(fabs(m))));
    } else {
        return;
    }
    set_zero_accuracy(out, acc);
}

/* Generic MPFR binary dispatcher. Handles the common shape: extract real
 * MPFR operands from `a` and `b`, apply `op`, return a fresh EXPR_MPFR.
 * Returns NULL if either operand isn't a pure real (Complex → caller
 * handles separately). */
/* Worst cancellation seen by an MPFR addition / subtraction since the last
 * reset: the leading bits a sum lost (largest operand exponent minus the
 * result's; the whole precision for an exact zero from nonzero operands).
 * N[expr, p]'s adaptive precision re-evaluates only when this exceeded the
 * guard headroom -- the only way a guarded result can fall short of p digits
 * through arithmetic -- so an expression that does not cancel pays nothing. */
static long g_numeric_cancel_bits = 0;
/* The fewest bits any cancelling addition since the last reset kept: its
 * result's precision less the bits it lost, 0 for a cancellation to an exact
 * zero (which keeps nothing). N[expr, p] certifies a pass only when this is
 * at least p: an exact 0. from a cancellation agrees with every other one. */
static long g_numeric_cancel_left = LONG_MAX;
/* The deepest operand an MPFR addition since the last reset absorbed whole:
 * the exponent gap, in bits, between a sum's operands when the smaller lies
 * entirely below the result's precision (1/1000 - E^-1000 at 200 bits drops
 * an operand 1433 bits down).  When a pass then cancels to zero, the value
 * that vanished may be exactly such an absorbed part, and this is how much
 * precision it takes to see it -- N's next step uses it instead of only
 * doubling (see numericalize_top). */
static long g_numeric_absorb_bits = 0;

/* The worst amplification of an argument's rounding error by a function call
 * since the last reset, estimated in bits (note_conditioning): Sin[x] at
 * x = Exp[100.] multiplies the error of x by |x| ~ 2^144, and Log[x] at
 * x = 1 + 2^-144 the relative one by 2^144. No sum cancels in the first and
 * none loses a bit it had in the second, so the records above see neither;
 * N[Sin[Exp[100]], 20] and N[Log[1 + Exp[-100]], 20] came back with 20 digits,
 * wrong from the third. `pole`: such a call gave an infinity. */
static long g_numeric_cond_bits = 0;
static bool g_numeric_cond_pole = false;

static void note_cancellation(const mpfr_t x, const mpfr_t y, const mpfr_t s) {
    if (!mpfr_regular_p(x) && !mpfr_regular_p(y)) return;
    if (mpfr_regular_p(x) && mpfr_regular_p(y)) {
        long ex = (long)mpfr_get_exp(x), ey = (long)mpfr_get_exp(y);
        long gap = ex > ey ? ex - ey : ey - ex;
        if (gap > (long)mpfr_get_prec(s) && gap > g_numeric_absorb_bits)
            g_numeric_absorb_bits = gap;
    }
    long top = LONG_MIN;
    if (mpfr_regular_p(x)) top = (long)mpfr_get_exp(x);
    if (mpfr_regular_p(y) && (long)mpfr_get_exp(y) > top) top = (long)mpfr_get_exp(y);
    long lost = mpfr_zero_p(s) ? (long)mpfr_get_prec(s)
              : mpfr_regular_p(s) ? top - (long)mpfr_get_exp(s) : 0;
    if (lost > g_numeric_cancel_bits) g_numeric_cancel_bits = lost;
    if (lost > 0) {
        long left = mpfr_zero_p(s) ? 0 : (long)mpfr_get_prec(s) - lost;
        if (left < g_numeric_cancel_left) g_numeric_cancel_left = left;
    }
}

void numeric_note_cancellation_bits(long lost, long left) {
    if (lost > g_numeric_cancel_bits) g_numeric_cancel_bits = lost;
    if (lost > 0) {
        if (left < 0) left = 0;
        if (left < g_numeric_cancel_left) g_numeric_cancel_left = left;
    }
}

/* Numeric contagion for two operands: the width of a result is that of the
 * NARROWEST inexact one (a machine Real counts 53), 0 when both are exact.
 * numeric_combined_bits, the widest, is what the operands are read at. */
long numeric_contagion_bits(const Expr* a, const Expr* b) {
    long pa = numeric_min_inexact_bits(a), pb = numeric_min_inexact_bits(b);
    return pa == 0 ? pb : pb == 0 ? pa : pa < pb ? pa : pb;
}

/* `rbits` > 0 is the width of the result; 0 keeps the operands' `bits`. */
static Expr* mpfr_binop_to(const Expr* a, const Expr* b, long default_bits,
                           MpfrBinaryOp op, long rbits) {
    long bits = numeric_combined_bits(a, b, default_bits);
    /* An MPFR operand already at `bits` is read in place: copying it into a
     * temporary of the same precision is exact, so the result is unchanged,
     * and the interpreter's MPFR arithmetic (one binop per Plus / Times /
     * Power node) no longer pays four init2 + set + clear per operation. */
    const bool own_a = !(a->type == EXPR_MPFR && (long)mpfr_get_prec(a->data.mpfr) == bits);
    const bool own_b = !(b->type == EXPR_MPFR && (long)mpfr_get_prec(b->data.mpfr) == bits);
    mpfr_t ra, ia, rb, ib, out;
    mpfr_srcptr pa = own_a ? ra : a->data.mpfr;
    mpfr_srcptr pb = own_b ? rb : b->data.mpfr;
    if (own_a) {
        mpfr_init2(ra, bits); mpfr_init2(ia, bits);
        bool ok = get_approx_mpfr(a, ra, ia, NULL) && mpfr_zero_p(ia);
        mpfr_clear(ia);
        if (!ok) { mpfr_clear(ra); return NULL; }
    }
    if (own_b) {
        mpfr_init2(rb, bits); mpfr_init2(ib, bits);
        bool ok = get_approx_mpfr(b, rb, ib, NULL) && mpfr_zero_p(ib);
        mpfr_clear(ib);
        if (!ok) {
            mpfr_clear(rb);
            if (own_a) mpfr_clear(ra);
            return NULL;
        }
    }
    mpfr_init2(out, rbits > 0 ? rbits : bits);
    op(out, pa, pb, MPFR_RNDN);
    if (op == mpfr_add || op == mpfr_sub) {
        note_cancellation(pa, pb, out);
        cancelled_zero_accuracy(out, pa, pb);
    } else if (op == mpfr_mul || op == mpfr_div) {
        numeric_scaled_zero_accuracy(out, a, b, pa, pb, op == mpfr_div);
    }
    if (own_a) mpfr_clear(ra);
    if (own_b) mpfr_clear(rb);
    return expr_new_mpfr_move(out);
}

static Expr* mpfr_binop(const Expr* a, const Expr* b, long default_bits,
                        MpfrBinaryOp op) {
    return mpfr_binop_to(a, b, default_bits, op, 0);
}

Expr* numeric_mpfr_add(const Expr* a, const Expr* b, long default_bits) {
    return mpfr_binop(a, b, default_bits, mpfr_add);
}
Expr* numeric_mpfr_sub(const Expr* a, const Expr* b, long default_bits) {
    return mpfr_binop(a, b, default_bits, mpfr_sub);
}
Expr* numeric_mpfr_mul(const Expr* a, const Expr* b, long default_bits) {
    return mpfr_binop(a, b, default_bits, mpfr_mul);
}
Expr* numeric_mpfr_div(const Expr* a, const Expr* b, long default_bits) {
    return mpfr_binop(a, b, default_bits, mpfr_div);
}
/* x^y for real MPFR operands, the kernel behind real MPFR Power (interpreted
 * and compiled).  mpfr_pow is correctly rounded, and pays for it: before the
 * exp(y log x) it runs exactness and overflow probes, and its Ziv loop starts
 * from a precision it then often has to raise -- 2.6x the cost of the log and
 * exp it amounts to (102 us against 39 us for x^x^x at 397 bits).  For a
 * positive base and a non-integer exponent, exp(y log x) evaluated with
 * log2|y log x| + 24 guard bits is faithful to the target precision: the
 * relative error of t = y log x is ~2^-p' and becomes an absolute error |t|
 * 2^-p' in the exponent, i.e. the same relative error in exp(t).  Integer
 * exponents, non-positive bases, and the special values keep mpfr_pow (exact
 * cases, signs, and 0^y / Inf rules live there). */
int numeric_mpfr_pow_fast(mpfr_ptr rop, mpfr_srcptr x, mpfr_srcptr y,
                          mpfr_rnd_t rnd) {
    /* An integer exponent (every x^2 of a squared distance) is
     * mpfr_pow_si: correctly rounded like mpfr_pow -- so the same result --
     * without its general-exponent probes. */
    if (mpfr_regular_p(x) && mpfr_integer_p(y) && mpfr_fits_slong_p(y, MPFR_RNDN))
        return mpfr_pow_si(rop, x, mpfr_get_si(y, MPFR_RNDN), rnd);
    if (!mpfr_regular_p(x) || !mpfr_regular_p(y) || mpfr_sgn(x) <= 0
        || mpfr_integer_p(y) || mpfr_cmp_ui(x, 1) == 0)
        return mpfr_pow(rop, x, y, rnd);
    /* A half-integer exponent k/2 (Sqrt, 1/Sqrt[r2] in every Coulomb / Thomson
     * energy, (x^2 + y^2)^(3/2)) is a square root, not a log and an exp:
     * mpfr_sqrt / mpfr_rec_sqrt are correctly rounded and ~10x cheaper. For
     * |k| > 1 the root is taken with 8 + bits(|k|) guard bits and raised to k
     * (relative error |k| 2^-wp, below half an ulp of the target). */
    if (mpfr_get_exp(y) <= 7) {                       /* |y| < 64 */
        mpfr_t y2;
        mpfr_init2(y2, mpfr_get_prec(y) + 1);
        mpfr_mul_2ui(y2, y, 1, MPFR_RNDN);            /* exact */
        bool half = mpfr_integer_p(y2) != 0;
        long k = half ? mpfr_get_si(y2, MPFR_RNDN) : 0;
        mpfr_clear(y2);
        if (half) {                                   /* k odd: y is not an integer */
            if (k == 1) return mpfr_sqrt(rop, x, rnd);
            if (k == -1) return mpfr_rec_sqrt(rop, x, rnd);
            long ak = k < 0 ? -k : k, kb = 0;
            while (ak) { kb++; ak >>= 1; }
            mpfr_t s;
            mpfr_init2(s, mpfr_get_prec(rop) + (mpfr_prec_t)(8 + kb));
            if (k > 0) mpfr_sqrt(s, x, MPFR_RNDN);
            else       mpfr_rec_sqrt(s, x, MPFR_RNDN);
            int r = mpfr_pow_ui(rop, s, (unsigned long)(k < 0 ? -k : k), rnd);
            mpfr_clear(s);
            return r;
        }
    }
    /* |log x| <= (|exp(x)| + 1) ln 2, so log2|y log x| <= exp(y) + log2(|exp(x)|+1) */
    long ex = (long)mpfr_get_exp(x);
    long lx = 1;
    for (long v = (ex < 0 ? -ex : ex) + 1; v > 1; v >>= 1) lx++;
    long ey = (long)mpfr_get_exp(y);
    long guard = 24 + (ey > 0 ? ey : 0) + lx;
    mpfr_prec_t wp = mpfr_get_prec(rop) + (mpfr_prec_t)guard;
    mpfr_t t;
    mpfr_init2(t, wp);
    mpfr_log(t, x, MPFR_RNDN);
    mpfr_mul(t, t, y, MPFR_RNDN);
    int r = mpfr_exp(rop, t, rnd);
    mpfr_clear(t);
    return r;
}

Expr* numeric_mpfr_pow(const Expr* a, const Expr* b, long default_bits) {
    /* Plus and Times bring their operands to the narrowest width before they
     * get here; Power does not, and N[Pi, 10]^N[E, 30] kept 30 digits. */
    return mpfr_binop_to(a, b, default_bits, numeric_mpfr_pow_fast,
                         numeric_contagion_bits(a, b));
}

bool numeric_expr_is_mpfr(const Expr* e) {
    return expr_max_mpfr_prec(e) > 0;
}

#ifdef USE_FLINT
/* ---- elementary functions through arb, correctly rounded -------------------
 *
 * MPFR's elementary functions are correctly rounded but slow: at 1000 bits
 * mpfr_atan takes 27 us and mpfr_asin 33 us, where FLINT's arb_atan / arb_asin
 * take 3.8 / 4.9 us; sin, tan, sinh, tanh are 2-3x faster in arb from 200 to
 * 6000 bits.  N of a composition of elementary functions deep in a
 * cancellation spends essentially all its time in these calls.  arb returns a
 * ball [m - r, m + r] that contains the true value, so the value is kept only
 * when both ends of the ball round (to nearest, at the target precision) to the
 * same number -- which is then the correctly rounded value, bit for bit what
 * the MPFR function returns.  Otherwise (a value within the ball's width of a
 * rounding boundary: probability ~2^-30; a domain boundary; a result outside
 * the MPFR exponent range) the MPFR function decides. */
typedef void (*ArbUnaryFn)(arb_t, const arb_t, slong);

static ArbUnaryFn arb_twin_of(MpfrUnaryOp op) {
    if (op == (MpfrUnaryOp)mpfr_sin)   return arb_sin;
    if (op == (MpfrUnaryOp)mpfr_cos)   return arb_cos;
    if (op == (MpfrUnaryOp)mpfr_tan)   return arb_tan;
    if (op == (MpfrUnaryOp)mpfr_sinh)  return arb_sinh;
    if (op == (MpfrUnaryOp)mpfr_cosh)  return arb_cosh;
    if (op == (MpfrUnaryOp)mpfr_tanh)  return arb_tanh;
    if (op == (MpfrUnaryOp)mpfr_atan)  return arb_atan;
    if (op == (MpfrUnaryOp)mpfr_asin)  return arb_asin;
    if (op == (MpfrUnaryOp)mpfr_acos)  return arb_acos;
    if (op == (MpfrUnaryOp)mpfr_atanh) return arb_atanh;
    if (op == (MpfrUnaryOp)mpfr_asinh) return arb_asinh;
    if (op == (MpfrUnaryOp)mpfr_acosh) return arb_acosh;
    if (op == (MpfrUnaryOp)mpfr_cot)   return arb_cot;
    if (op == (MpfrUnaryOp)mpfr_sec)   return arb_sec;
    if (op == (MpfrUnaryOp)mpfr_csc)   return arb_csc;
    if (op == (MpfrUnaryOp)mpfr_coth)  return arb_coth;
    if (op == (MpfrUnaryOp)mpfr_sech)  return arb_sech;
    if (op == (MpfrUnaryOp)mpfr_csch)  return arb_csch;
    if (op == (MpfrUnaryOp)mpfr_exp)   return arb_exp;
    if (op == (MpfrUnaryOp)mpfr_log)   return arb_log;
    return NULL;
}

/* True when the finite arf `x` rounds into MPFR's current exponent range. */
static bool arf_fits_mpfr(const arf_t x) {
    if (arf_is_zero(x)) return true;
    if (!arf_is_finite(x)) return false;
    return arf_cmpabs_2exp_si(x, (slong)mpfr_get_emax() - 2) < 0
        && arf_cmpabs_2exp_si(x, (slong)mpfr_get_emin() + 2) > 0;
}

/* out = f(x) correctly rounded to nearest at out's precision, or false. */
static bool arb_unary_round(mpfr_t out, const mpfr_t x, ArbUnaryFn f) {
    if (!mpfr_number_p(x)) return false;
    mpfr_prec_t p = mpfr_get_prec(out);
    arb_t a, b;
    arf_t lo, hi;
    arb_init(a); arb_init(b);
    arf_init(lo); arf_init(hi);
    arf_set_mpfr(arb_midref(a), x);
    mag_zero(arb_radref(a));
    f(b, a, (slong)p + 32);
    bool ok = false;
    if (arb_is_finite(b)) {
        arf_set_mag(hi, arb_radref(b));
        arf_sub(lo, arb_midref(b), hi, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_add(hi, arb_midref(b), hi, ARF_PREC_EXACT, ARF_RND_DOWN);
        if (arf_fits_mpfr(lo) && arf_fits_mpfr(hi)) {
            mpfr_t rh;
            mpfr_init2(rh, p);
            arf_get_mpfr(out, lo, MPFR_RNDN);
            arf_get_mpfr(rh, hi, MPFR_RNDN);
            ok = mpfr_equal_p(out, rh) != 0;
            mpfr_clear(rh);
        }
    }
    arf_clear(lo); arf_clear(hi);
    arb_clear(a); arb_clear(b);
    return ok;
}
#endif

Expr* numeric_mpfr_apply_unary(const Expr* e, long default_bits, MpfrUnaryOp op) {
    long bits = numeric_combined_bits(e, NULL, default_bits);
    mpfr_t r, i, out;
    mpfr_init2(r, bits);
    mpfr_init2(i, bits);
    bool ok = get_approx_mpfr(e, r, i, NULL);
    if (!ok || !mpfr_zero_p(i)) {
        mpfr_clear(r); mpfr_clear(i);
        return NULL;
    }
    mpfr_init2(out, bits);
#ifdef USE_FLINT
    ArbUnaryFn twin = bits > 64 ? arb_twin_of(op) : NULL;
    if (!twin || !arb_unary_round(out, r, twin))
        op(out, r, MPFR_RNDN);
#else
    op(out, r, MPFR_RNDN);
#endif
    mpfr_clear(r); mpfr_clear(i);
    /* Domain failure (e.g. asin(2), acosh(0.5), log(-1)) — return NULL so
     * the caller can route through a complex-aware fallback rather than
     * propagating NaN into the symbolic result. */
    if (mpfr_nan_p(out)) {
        mpfr_clear(out);
        return NULL;
    }
    return expr_new_mpfr_move(out);
}

/* Complex power at MPFR precision via polar form.
 *
 * Writing base = a + b*I and exp = c + d*I, set r = |base| and theta = arg(base):
 *     base^exp = r^c * exp(-d*theta) * (cos(c*theta + d*ln(r))
 *                                       + I*sin(c*theta + d*ln(r)))
 *
 * This is the analytic continuation MPFR needs because there's no MPC linkage
 * in the build — without it, the cpow fallback in power.c silently coerces
 * MPFR operands to zero and produces NaN. See power.c (negative-base/complex-
 * exponent path) for the caller.
 *
 * Returns Complex[MPFR, MPFR], a pure MPFR when the imaginary part rounds to
 * zero, or NULL if either operand isn't an MPFR-promotable numeric value or
 * the base is zero (handled by the dedicated 0^x path elsewhere). */
/* True for an exact zero: Integer 0 (the exact part of Complex[0, y]). */
static bool is_exact_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* base^exp for a base on an axis -- a negative MPFR real, or Complex[0, y]
 * with an exact zero real part -- and an exact exponent n/2 that keeps the
 * result on an axis: base = |m| I^q exactly (q = 2 for a negative real, 1 or
 * 3 for +-I y), so base^(n/2) = |m|^(n/2) I^(q n/2) when q n is even (the
 * principal value: arg base = q Pi/2 lies in (-Pi, Pi]). The zero part is
 * exact, as it is in the base: the polar form computed it as cos(Pi/2)-size
 * noise (Sqrt[N[-2, 20]] had a real part 2.9*10^-21, Complex[0, 2.`20]^2 an
 * imaginary part 1.6*10^-20). NULL for any other shape. */
static Expr* mpfr_axial_pow(const Expr* base, const Expr* exp, long bits) {
    int64_t n2;                      /* the exponent times 2 */
    if (exp->type == EXPR_INTEGER) {
        if (exp->data.integer > INT64_MAX / 2 || exp->data.integer < INT64_MIN / 2) return NULL;
        n2 = 2 * exp->data.integer;
    } else {
        int64_t en, ed;
        if (!is_rational((Expr*)exp, &en, &ed) || ed != 2) return NULL;
        n2 = en;
    }
    const Expr* mag;                 /* the MPFR magnitude, signed */
    int q;
    Expr *re, *im;
    if (base->type == EXPR_MPFR && mpfr_sgn(base->data.mpfr) < 0) {
        mag = base; q = 2;
    } else if (is_complex((Expr*)base, &re, &im) && is_exact_zero(re)
               && im->type == EXPR_MPFR && mpfr_regular_p(im->data.mpfr)) {
        mag = im; q = mpfr_sgn(im->data.mpfr) > 0 ? 1 : 3;
    } else {
        return NULL;
    }
    if (((int64_t)q * n2) % 2 != 0) return NULL;      /* off the axes */
    /* k = (q n2 / 2) mod 4, from q n2 mod 8 (no overflow; q n2 is even) */
    int64_t k = (((int64_t)q * (n2 % 8)) % 8 + 8) % 8 / 2;
    long pb = (long)mpfr_get_prec(mag->data.mpfr);
    if (pb < bits) bits = pb;
    mpfr_t m, ex, v;
    mpfr_init2(m, bits); mpfr_init2(ex, 64); mpfr_init2(v, bits);
    mpfr_abs(m, mag->data.mpfr, MPFR_RNDN);
    mth_mpfr_set_i64(ex, n2, MPFR_RNDN);
    mpfr_div_2ui(ex, ex, 1, MPFR_RNDN);              /* n2 / 2, exact */
    mpfr_pow(v, m, ex, MPFR_RNDN);
    mpfr_clear(m); mpfr_clear(ex);
    if (!mpfr_number_p(v)) { mpfr_clear(v); return NULL; }
    if (k == 2 || k == 3) mpfr_neg(v, v, MPFR_RNDN);
    Expr* val = expr_new_mpfr_move(v);
    if (k == 0 || k == 2) return val;
    return make_complex(expr_new_integer(0), val);
}

/* (a + b I)^n for an integer n (|n| <= 2^30): binary powering by complex
 * multiplication, as the machine path (mth_powi_machine_c) does, with the
 * reciprocal for n < 0. The polar form exp(n log z) left cos-size noise in a
 * part that is exactly zero: (1.*^200 + 1.*^200 I)^2, promoted past the double
 * range, had a real part 1.2*10^384 where (a + a I)^2 = 2 a^2 I (numeric-tower
 * review S3). Computed with 16 guard bits, rounded once to `bits`. NULL for a
 * non-integer exponent. */
static Expr* mpfr_complex_powi(const Expr* base, const Expr* exp, long bits) {
    int64_t n;
    double ed;
    if (exp->type == EXPR_INTEGER) n = exp->data.integer;
    else if (exp->type == EXPR_REAL && (ed = exp->data.real, ed == floor(ed)) && fabs(ed) <= 0x1p30) n = (int64_t)ed;
    else if (exp->type == EXPR_MPFR && mpfr_integer_p(exp->data.mpfr)
             && mpfr_cmpabs_ui(exp->data.mpfr, 1UL << 30) <= 0) n = (int64_t)mpfr_get_si(exp->data.mpfr, MPFR_RNDN);
    else return NULL;
    if (n == 0 || n > (INT64_C(1) << 30) || n < -(INT64_C(1) << 30)) return NULL;
    long wb = bits + 16;
    mpfr_t br, bi, rr, ri, t1, t2;
    mpfr_inits2(wb, br, bi, rr, ri, t1, t2, (mpfr_ptr)0);
    if (!get_approx_mpfr(base, br, bi, NULL)) {
        mpfr_clears(br, bi, rr, ri, t1, t2, (mpfr_ptr)0);
        return NULL;
    }
    uint64_t m = n < 0 ? (uint64_t)(-n) : (uint64_t)n;
    mpfr_set_ui(rr, 1, MPFR_RNDN);
    mpfr_set_ui(ri, 0, MPFR_RNDN);
    while (m) {
        if (m & 1) {                              /* r *= b */
            mpfr_mul(t1, rr, br, MPFR_RNDN); mpfr_mul(t2, ri, bi, MPFR_RNDN);
            mpfr_sub(t1, t1, t2, MPFR_RNDN);      /* re */
            mpfr_mul(t2, rr, bi, MPFR_RNDN); mpfr_fma(ri, ri, br, t2, MPFR_RNDN);
            mpfr_set(rr, t1, MPFR_RNDN);
        }
        m >>= 1;
        if (m) {                                  /* b *= b */
            mpfr_mul(t1, br, br, MPFR_RNDN); mpfr_mul(t2, bi, bi, MPFR_RNDN);
            mpfr_sub(t1, t1, t2, MPFR_RNDN);
            mpfr_mul(bi, br, bi, MPFR_RNDN); mpfr_mul_2ui(bi, bi, 1, MPFR_RNDN);
            mpfr_set(br, t1, MPFR_RNDN);
        }
    }
    if (n < 0) {                                  /* 1/r = conj(r)/|r|^2 */
        mpfr_mul(t1, rr, rr, MPFR_RNDN); mpfr_fma(t1, ri, ri, t1, MPFR_RNDN);
        mpfr_div(rr, rr, t1, MPFR_RNDN);
        mpfr_div(ri, ri, t1, MPFR_RNDN); mpfr_neg(ri, ri, MPFR_RNDN);
    }
    bool fin = mpfr_number_p(rr) && mpfr_number_p(ri);
    Expr* re_e = fin ? expr_new_mpfr_bits(bits) : NULL;
    Expr* im_e = fin ? expr_new_mpfr_bits(bits) : NULL;
    if (re_e) mpfr_set(re_e->data.mpfr, rr, MPFR_RNDN);
    if (im_e) mpfr_set(im_e->data.mpfr, ri, MPFR_RNDN);
    mpfr_clears(br, bi, rr, ri, t1, t2, (mpfr_ptr)0);
    if (!fin) { expr_free(re_e); expr_free(im_e); return NULL; }
    if (mpfr_zero_p(im_e->data.mpfr)) { expr_free(im_e); return re_e; }
    return make_complex(re_e, im_e);
}

Expr* numeric_mpfr_imag_axis(const Expr* arg, const char* partner) {
    Expr *re, *im;
    if (!arg || !is_complex((Expr*)arg, &re, &im) || !is_exact_zero(re)
        || im->type != EXPR_MPFR || !mpfr_number_p(im->data.mpfr)) return NULL;
    Expr* g = eval_and_free(expr_new_function(expr_new_symbol(partner),
                                              (Expr*[]){ expr_copy(im) }, 1));
    if (!g) return NULL;
    if (g->type != EXPR_MPFR || !mpfr_number_p(g->data.mpfr)) { expr_free(g); return NULL; }
    return make_complex(expr_new_integer(0), g);
}

static Expr* mpfr_complex_pow_wide(const Expr* base, const Expr* exp,
                                   long default_bits);

/* Round an owned MPFR value, or the MPFR parts of a Complex, to `bits`. */
static Expr* mpfr_value_to_width(Expr* v, long bits) {
    Expr *re, *im;
    if (v->type == EXPR_MPFR) {
        if ((long)mpfr_get_prec(v->data.mpfr) <= bits) return v;
        Expr* n = expr_new_mpfr_bits((mpfr_prec_t)bits);
        mpfr_set(n->data.mpfr, v->data.mpfr, MPFR_RNDN);
        expr_free(v);
        return n;
    }
    if (!is_complex(v, &re, &im)) return v;
    Expr* nre = mpfr_value_to_width(expr_copy(re), bits);
    Expr* nim = mpfr_value_to_width(expr_copy(im), bits);
    expr_free(v);
    return make_complex(nre, nim);
}

/* The widest operand sets the working width, the narrowest the result's. */
Expr* numeric_mpfr_complex_pow(const Expr* base, const Expr* exp,
                               long default_bits) {
    Expr* r = mpfr_complex_pow_wide(base, exp, default_bits);
    long w = numeric_contagion_bits(base, exp);
    return r && w > 0 ? mpfr_value_to_width(r, w) : r;
}

static Expr* mpfr_complex_pow_wide(const Expr* base, const Expr* exp,
                                   long default_bits) {
    long bits = numeric_combined_bits(base, exp, default_bits);
    if (bits <= 0) bits = 53;
    {
        Expr* ax = mpfr_axial_pow(base, exp, bits);
        if (ax) return ax;
    }
    {
        Expr* ip = mpfr_complex_powi(base, exp, bits);
        if (ip) return ip;
    }

    mpfr_t a, b, c, d;
    mpfr_init2(a, bits); mpfr_init2(b, bits);
    mpfr_init2(c, bits); mpfr_init2(d, bits);
    bool ok = get_approx_mpfr(base, a, b, NULL)
           && get_approx_mpfr(exp,  c, d, NULL);
    if (!ok) {
        mpfr_clear(a); mpfr_clear(b);
        mpfr_clear(c); mpfr_clear(d);
        return NULL;
    }

    mpfr_t r, theta;
    mpfr_init2(r, bits);
    mpfr_init2(theta, bits);
    mpfr_hypot(r, a, b, MPFR_RNDN);

    if (mpfr_zero_p(r)) {
        mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); mpfr_clear(d);
        mpfr_clear(r); mpfr_clear(theta);
        return NULL;
    }

    mpfr_atan2(theta, b, a, MPFR_RNDN);  /* (-pi, pi] */

    mpfr_t ln_r, mag, angle, t1, t2;
    mpfr_init2(ln_r, bits); mpfr_init2(mag, bits); mpfr_init2(angle, bits);
    mpfr_init2(t1, bits);   mpfr_init2(t2, bits);

    mpfr_log(ln_r, r, MPFR_RNDN);

    /* mag = r^c * exp(-d*theta). For d == 0 the exp factor is exactly 1; we
     * still compute it generically — MPFR returns 1 with no precision loss. */
    mpfr_pow(t1, r, c, MPFR_RNDN);
    mpfr_mul(t2, d, theta, MPFR_RNDN);
    mpfr_neg(t2, t2, MPFR_RNDN);
    mpfr_exp(t2, t2, MPFR_RNDN);
    mpfr_mul(mag, t1, t2, MPFR_RNDN);

    /* angle = c*theta + d*ln(r). */
    mpfr_mul(t1, c, theta, MPFR_RNDN);
    mpfr_mul(t2, d, ln_r, MPFR_RNDN);
    mpfr_add(angle, t1, t2, MPFR_RNDN);

    Expr* re_expr = expr_new_mpfr_bits(bits);
    Expr* im_expr = expr_new_mpfr_bits(bits);
    mpfr_cos(t1, angle, MPFR_RNDN);
    mpfr_sin(t2, angle, MPFR_RNDN);
    mpfr_mul(re_expr->data.mpfr, mag, t1, MPFR_RNDN);
    mpfr_mul(im_expr->data.mpfr, mag, t2, MPFR_RNDN);

    bool im_is_zero = mpfr_zero_p(im_expr->data.mpfr);

    mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); mpfr_clear(d);
    mpfr_clear(r); mpfr_clear(theta);
    mpfr_clear(ln_r); mpfr_clear(mag); mpfr_clear(angle);
    mpfr_clear(t1); mpfr_clear(t2);

    if (im_is_zero) {
        expr_free(im_expr);
        return re_expr;
    }
    return make_complex(re_expr, im_expr);
}

bool numeric_constant_mpfr_value(const char* name, mpfr_t out, long bits) {
    const NumericConstant* c = find_constant(name);
    if (!c || !c->mpfr_fill) return false;
    c->mpfr_fill(out, bits);
    return true;
}

/* ------------------------------------------------------------------------
 *  get_approx_mpfr — shared helper for MPFR-aware per-function builtins.
 *
 *  Models the existing `get_approx` pattern (see e.g. trig.c:158) but
 *  fills MPFR reals instead of a double complex. Precision is inherited
 *  from the caller's already-initialized `re` / `im`.
 * ---------------------------------------------------------------------- */
bool get_approx_mpfr(const Expr* e, mpfr_t re, mpfr_t im, bool* is_inexact) {
    if (!e) return false;
    bool inexact_local = false;
    if (!is_inexact) is_inexact = &inexact_local;

    switch (e->type) {
        case EXPR_INTEGER:
            mth_mpfr_set_i64(re, e->data.integer, MPFR_RNDN);
            mpfr_set_zero(im, +1);
            return true;
        case EXPR_BIGINT:
            mpfr_set_z(re, e->data.bigint, MPFR_RNDN);
            mpfr_set_zero(im, +1);
            return true;
        case EXPR_REAL:
            mpfr_set_d(re, e->data.real, MPFR_RNDN);
            mpfr_set_zero(im, +1);
            *is_inexact = true;
            return true;
        case EXPR_MPFR:
            mpfr_set(re, e->data.mpfr, MPFR_RNDN);
            mpfr_set_zero(im, +1);
            *is_inexact = true;
            return true;
        case EXPR_FUNCTION: {
            int64_t n, d;
            if (is_rational((Expr*)e, &n, &d)) {
                mth_mpfr_set_i64(re, n, MPFR_RNDN);
                mth_mpfr_div_i64(re, re, d, MPFR_RNDN);
                mpfr_set_zero(im, +1);
                return true;
            }
            /* A Rational with a BigInt numerator or denominator: correctly
             * rounded through mpq.  This used to fall through to `false`, and
             * callers that take the conversion of an exact leaf for granted
             * (the fused MPFR Dot) then read an uninitialised NaN: the
             * Robbins polynomial v . x^Range[60], whose LinearSolve
             * coefficients have 1370-digit numerators, evaluated to
             * Indeterminate at every MPFR x, and FindRoot reported a
             * non-real f. */
            if (e->data.function.head->type == EXPR_SYMBOL
                && e->data.function.head->data.symbol.name == SYM_Rational
                && e->data.function.arg_count == 2
                && expr_is_integer_like(e->data.function.args[0])
                && expr_is_integer_like(e->data.function.args[1])) {
                mpq_t q;
                mpq_init(q);
                expr_to_mpz(e->data.function.args[0], mpq_numref(q));
                expr_to_mpz(e->data.function.args[1], mpq_denref(q));
                bool okq = mpz_sgn(mpq_denref(q)) != 0;
                if (okq) {
                    mpq_canonicalize(q);
                    mpfr_set_q(re, q, MPFR_RNDN);
                    mpfr_set_zero(im, +1);
                }
                mpq_clear(q);
                return okq;
            }
            Expr *rpart, *ipart;
            if (is_complex((Expr*)e, &rpart, &ipart)) {
                /* Allocate scratch MPFRs at the requested precision. */
                mpfr_prec_t p = mpfr_get_prec(re);
                mpfr_t scratch_r, scratch_i;
                mpfr_init2(scratch_r, p);
                mpfr_init2(scratch_i, p);
                bool ok_r = get_approx_mpfr(rpart, re, scratch_i, is_inexact);
                if (!ok_r || mpfr_zero_p(scratch_i) == 0) {
                    /* A nested Complex in the real component is rare; we
                     * don't try to simplify it here and return failure
                     * rather than producing a wrong answer. */
                    mpfr_clear(scratch_r);
                    mpfr_clear(scratch_i);
                    return false;
                }
                bool ok_i = get_approx_mpfr(ipart, im, scratch_r, is_inexact);
                mpfr_clear(scratch_r);
                mpfr_clear(scratch_i);
                return ok_i;
            }
            return false;
        }
        default:
            return false;
    }
}
#endif

/* ------------------------------------------------------------------------
 *  Hold-form detection
 *
 *  N preserves Hold / HoldForm / Unevaluated wrappers — their job is to
 *  block evaluation, and that applies to N just as it does to ordinary
 *  rewriting.
 * ---------------------------------------------------------------------- */
static bool is_hold_head(const Expr* head) {
    if (!head || head->type != EXPR_SYMBOL) return false;
    const char* s = head->data.symbol.name;
    return s == SYM_HoldForm
        || s == SYM_Hold
        || s == SYM_HoldComplete
        || s == SYM_HoldPattern
        || s == SYM_Unevaluated;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------------
 *  Machine-precision rendering of an MPFR value
 *
 *  A machine number in Mathematica carries a 53-bit mantissa but an
 *  *arbitrary* exponent, so N[1001!] is 4.0279e2570 rather than Infinity.
 *  An IEEE double cannot do that, so whenever the value would overflow to
 *  +/-inf or flush a nonzero value to zero we keep a DBL_MANT_DIG-bit MPFR
 *  instead: same mantissa, unlimited exponent range.
 *
 *  Shared by the EXPR_MPFR down-convert, the bigint / rational leaf escapes
 *  and the working-precision round-back so all four agree by construction.
 * ---------------------------------------------------------------------- */
/* Extended-range machine COMPLEX numbers produced so far (a Complex with a
 * 53-bit MPFR part outside the double range: the boundary policy's promotion of
 * a complex result, S3). Before S3 such a result was Overflow[]; PossibleZeroQ's
 * machine rung, which re-draws a sample point that overflowed, reads the count
 * before and after (numeric_extended_count) to keep doing so. A real
 * extended-range value predates S3 and is not counted: the zero test decides
 * those on its ordinary path. */
static uint64_t g_numeric_extended = 0;
uint64_t numeric_extended_count(void) { return g_numeric_extended; }

static bool is_extended_leaf(const Expr* p) {
    return p && p->type == EXPR_MPFR && mpfr_get_prec(p->data.mpfr) == 53 &&
           mpfr_number_p(p->data.mpfr) && !mpfr_zero_p(p->data.mpfr);
}

/* Count r if it is a Complex with an extended-range machine part. Returns r. */
Expr* numeric_note_extended(Expr* r) {
    if (!r) return r;
    Expr *re, *im;
    if (r->type == EXPR_FUNCTION && is_complex(r, &re, &im) &&
        (is_extended_leaf(re) || is_extended_leaf(im)))
        g_numeric_extended++;
    return r;
}

static Expr* mpfr_to_machine_impl(const mpfr_t v);
static Expr* mpfr_to_machine(const mpfr_t v) { return numeric_note_extended(mpfr_to_machine_impl(v)); }
static Expr* mpfr_to_machine_impl(const mpfr_t v) {
    double d = mpfr_get_d(v, MPFR_RNDN);
    /* ... and likewise below DBL_MIN: a subnormal double has fewer than 53
     * bits (1.*^-320 kept 4 digits), so it is not a machine number either --
     * machine numbers stop at $MinMachineNumber. */
    if (mpfr_number_p(v)
        && ((isinf(d) && !mpfr_inf_p(v)) || (d == 0.0 && !mpfr_zero_p(v))
            || numeric_machine_subnormal(d))) {
        Expr* r = expr_new_mpfr_bits(DBL_MANT_DIG);
        if (r) {
            mpfr_set(r->data.mpfr, v, MPFR_RNDN);
            return r;
        }
    }
    return expr_new_real(d);
}
#endif

/* ------------------------------------------------------------------------
 *  Leaf conversion
 *
 *  Turn a concrete numeric leaf into a `NumericMode`-appropriate value.
 *  Phase 1 always returns EXPR_REAL. Phase 2 will produce EXPR_MPFR when
 *  spec.mode == NUMERIC_MODE_MPFR.
 * ---------------------------------------------------------------------- */

/* See numeric.h.  GMP's mpz_get_d truncates toward zero; IEEE conversion
 * -- and therefore the decimal literal the user could have typed instead --
 * rounds to nearest.  Left alone, N[10^25, MachinePrecision] and 1.0*^25
 * name two different doubles, 2^31 apart.  Values that fit exactly need no
 * help; otherwise the top 53 bits are taken and rounded half to even from
 * the discarded bits, in GMP integers alone, so the result is the same with
 * and without MPFR.  m 2^s is exact in a double (m <= 2^53), so ldexp does
 * not round; past DBL_MAX it gives HUGE_VAL (mpz_get_d's value there is
 * system-dependent). */
double numeric_mpz_to_double(const mpz_t v) {
    size_t bits = mpz_sizeinbase(v, 2);
    if (mpz_sgn(v) == 0 || bits <= (size_t)DBL_MANT_DIG) return mpz_get_d(v);
    if (bits > (size_t)DBL_MAX_EXP + 1)
        return mpz_sgn(v) < 0 ? -HUGE_VAL : HUGE_VAL;
    mp_bitcnt_t s = (mp_bitcnt_t)(bits - DBL_MANT_DIG);
    mpz_t a, m;
    mpz_init(a);
    mpz_init(m);
    mpz_abs(a, v);
    mpz_tdiv_q_2exp(m, a, s);
    /* round bit = bit s-1; sticky = any lower bit set */
    if (mpz_tstbit(a, s - 1)) {
        bool sticky = mpz_scan1(a, 0) < s - 1;
        if (sticky || mpz_odd_p(m)) mpz_add_ui(m, m, 1);
    }
    double out = ldexp(mpz_get_d(m), (int)s);      /* exact, or inf */
    mpz_clear(a);
    mpz_clear(m);
    return mpz_sgn(v) < 0 ? -out : out;
}

static double mpz_to_double_rn(const mpz_t v) { return numeric_mpz_to_double(v); }

/* See numeric.h. */
double numeric_mpz_ratio_to_double(const mpz_t n, const mpz_t d) {
    mpq_t q;
    mpq_init(q);
    mpz_set(mpq_numref(q), n);
    mpz_set(mpq_denref(q), d);
    mpq_canonicalize(q);
    double out = numeric_mpq_to_double(q);
    mpq_clear(q);
    return out;
}

/* See numeric.h.  |q| = n/d is scaled by 2^-s so that the integer quotient
 * holds the double's significand: s = e - (DBL_MANT_DIG - 1) for
 * 2^e <= |q| < 2^(e+1), but never below the subnormal spacing exponent
 * DBL_MIN_EXP - DBL_MANT_DIG (-1074), so a subnormal keeps only the bits it
 * has.  The remainder decides the rounding (half to even), and
 * m 2^s is then exact in a double (m <= 2^53), so ldexp does not round. */
double numeric_mpq_to_double(const void* qv) {
    mpq_srcptr q = (mpq_srcptr)qv;
    int sgn = mpq_sgn(q);
    if (sgn == 0) return 0.0;
    mpz_t n, d, m, r;
    mpz_inits(n, d, m, r, NULL);
    mpz_abs(n, mpq_numref(q));
    mpz_set(d, mpq_denref(q));
    /* e = floor(log2(n/d)): n/d lies in [2^(e0-1), 2^(e0+1)) for
     * e0 = bits(n) - bits(d); one comparison picks the side. */
    long e = (long)mpz_sizeinbase(n, 2) - (long)mpz_sizeinbase(d, 2);
    mpz_set(m, d);
    if (e >= 0) mpz_mul_2exp(m, m, (mp_bitcnt_t)e);
    else        mpz_mul_2exp(r, n, (mp_bitcnt_t)(-e));
    if (e >= 0 ? (mpz_cmp(n, m) < 0) : (mpz_cmp(r, d) < 0)) e--;
    double out;
    if (e >= DBL_MAX_EXP) {
        out = HUGE_VAL;                               /* past DBL_MAX */
    } else {
        long s = e - (DBL_MANT_DIG - 1);
        const long smin = (long)DBL_MIN_EXP - DBL_MANT_DIG;   /* -1074 */
        if (s < smin) s = smin;
        /* m = round(n / (d 2^s)), half to even */
        if (s >= 0) { mpz_mul_2exp(d, d, (mp_bitcnt_t)s); }
        else        { mpz_mul_2exp(n, n, (mp_bitcnt_t)(-s)); }
        mpz_fdiv_qr(m, r, n, d);
        mpz_mul_2exp(r, r, 1);
        int c = mpz_cmp(r, d);
        if (c > 0 || (c == 0 && mpz_odd_p(m))) mpz_add_ui(m, m, 1);
        out = ldexp(mpz_get_d(m), (int)s);            /* exact, or inf */
    }
    mpz_clears(n, d, m, r, NULL);
    return sgn < 0 ? -out : out;
}

#ifdef USE_MPFR
static double mpq_to_double_rn(const mpq_t q) {
    return numeric_mpq_to_double(q);
}
#endif

static Expr* leaf_from_double(double v, NumericSpec spec) {
#ifdef USE_MPFR
    if (numeric_spec_is_mpfr(spec)) {
        return expr_new_mpfr_from_d(v, spec.bits);
    }
#else
    (void)spec;
#endif
    return expr_new_real(v);
}

static bool g_n_contagion;   /* defined below, with its contract */

static Expr* leaf_from_integer(int64_t v, NumericSpec spec) {
#ifdef USE_MPFR
    /* N[0, p] is the exact 0: a zero has no digits to approximate, so it
     * carries no precision, and an exact-zero part stays exact (N[{0, 1/3},
     * 20] is {0, 0.33...}, N[2 I, 20] is Complex[0, 2.`20]). Only N's own
     * capping mode: SetPrecision (plain MPFR mode) gives a zero a precision,
     * and machine N[0] is 0. as before. The exact operands of an
     * arbitrary-precision Plus/Times (inexact contagion, plain MPFR mode)
     * follow the same rule: 0 N[Pi, 20] is 0, Complex[0, 1] N[Pi, 20] is
     * Complex[0, 3.14...`20]. */
    if (v == 0 && (spec.mode == NUMERIC_MODE_MPFR_CAP
                   || (spec.mode == NUMERIC_MODE_MPFR && g_n_contagion)))
        return expr_new_integer(0);
    if (numeric_spec_is_mpfr(spec)) {
        /* long may be 32 bits on some platforms; use a path that carries
         * the full int64 range through the mpz_t bridge. */
        if (v >= (int64_t)LONG_MIN && v <= (int64_t)LONG_MAX) {
            return expr_new_mpfr_from_si((long)v, spec.bits);
        }
        mpz_t tmp;
        mpz_init_set_si(tmp, (long)(v >> 32));
        mpz_mul_2exp(tmp, tmp, 32);
        mpz_add_ui(tmp, tmp, (unsigned long)(v & 0xFFFFFFFFu));
        Expr* e = expr_new_mpfr_from_mpz(tmp, spec.bits);
        mpz_clear(tmp);
        return e;
    }
#endif
    return leaf_from_double((double)v, spec);
}

static Expr* leaf_from_bigint(const mpz_t v, NumericSpec spec) {
#ifdef USE_MPFR
    if (numeric_spec_is_mpfr(spec)) {
        return expr_new_mpfr_from_mpz(v, spec.bits);
    }
    /* Machine mode: a plain (double) conversion overflows to +/-inf once the
     * magnitude exceeds DBL_MAX (~1.8e308), e.g. N[1001!]. Mathematica's
     * machine-precision numbers carry an arbitrary exponent, so fall back to a
     * machine-precision (DBL_MANT_DIG-bit) MPFR real, which is finite for any
     * magnitude. We keep the IEEE double for in-range values so ordinary
     * machine arithmetic is unaffected. */
    {
        double d = mpz_to_double_rn(v);
        if (isinf(d)) {
            return expr_new_mpfr_from_mpz(v, DBL_MANT_DIG);
        }
        return leaf_from_double(d, spec);
    }
#else
    return leaf_from_double(mpz_to_double_rn(v), spec);
#endif
}

/* ------------------------------------------------------------------------
 *  Symbol numericalization
 *
 *  A recognized constant → its numeric value.
 *  Anything else (Infinity, True, user symbols) → a fresh copy.
 * ---------------------------------------------------------------------- */
static Expr* numericalize_rec(const Expr* e, NumericSpec spec);

/* Depth of N-value rewrites in progress (n_value below): a rule whose value
 * mentions its own tag again must not recurse without bound. */
static int g_n_value_depth = 0;
/* The precision (bits) the current top-level numericalization was ASKED for,
 * 0 outside one.  The pass itself may run at a raised working precision (the
 * plan in numericalize_top), but an N rule N[f[x_], p_] := ... must see the
 * requested p -- N[f[1], 20] bound p to 39 before. */
static long g_n_target_bits = 0;

/* The value an N rule gives the symbol or call `e` whose tag is `tag`, at the
 * working precision -- N[e] at machine precision, N[e, digits] otherwise -- then
 * numericalized itself (z2 /: N[z2] = 3/2 gives 1.5); NULL when no N rule of
 * tag applies.  This is how N[2 + z2] reaches z2's rule inside a sum, as in the
 * reference.  A rule written N[z2] = ... has no precision argument, so like the
 * reference's N-value for {MachinePrecision, MachinePrecision} it serves only
 * machine N. */
static Expr* n_value(const Expr* e, const char* tag, NumericSpec spec) {
    if (symtab_n_value_count == 0 || g_n_value_depth > 64) return NULL;
    Rule* rules = symtab_get_n_values(tag);
    if (!rules) return NULL;
    /* Machine N asks for N[e, {MachinePrecision, MachinePrecision}], the key
     * an N[e] = v rule is stored under; arbitrary precision for N[e, digits]. */
    Expr* call;
    if (spec.mode == NUMERIC_MODE_MACHINE) {
        Expr* mp = expr_new_function(expr_new_symbol(SYM_List),
                       (Expr*[]){ expr_new_symbol(SYM_MachinePrecision),
                                  expr_new_symbol(SYM_MachinePrecision) }, 2);
        Expr* a[2] = { expr_copy((Expr*)e), mp };
        call = expr_new_function(expr_new_symbol(SYM_N), a, 2);
    } else {
        long req_bits = g_n_target_bits > 0 && g_n_target_bits <= spec.bits ? g_n_target_bits : spec.bits;
        Expr* a[2] = { expr_copy((Expr*)e), expr_new_integer((int64_t)floor(numeric_bits_to_digits(req_bits) + 0.5)) };  /* the precision, not the guarded width */
        call = expr_new_function(expr_new_symbol(SYM_N), a, 2);
    }
    Expr* v = NULL;
    for (Rule* r = rules; r && !v; r = r->next) {
        MatchEnv* env = env_new();
        if (match(call, r->pattern, env)) v = replace_bindings(r->replacement, env);
        env_free(env);
    }
    expr_free(call);
    if (!v) return NULL;
    g_n_value_depth++;
    Expr* ev = evaluate(v);
    expr_free(v);
    Expr* out = numericalize_rec(ev, spec);
    expr_free(ev);
    g_n_value_depth--;
    return out;
}

static Expr* numericalize_symbol(const Expr* e, NumericSpec spec) {
    {
        Expr* nv = n_value(e, e->data.symbol.name, spec);
        if (nv) return nv;
    }
    const NumericConstant* c = find_constant(e->data.symbol.name);
    if (c) {
#ifdef USE_MPFR
        if (numeric_spec_is_mpfr(spec) && c->mpfr_fill) {
            mpfr_t tmp;
            mpfr_init2(tmp, spec.bits);
            c->mpfr_fill(tmp, spec.bits);
            return expr_new_mpfr_move(tmp);
        }
#endif
        return leaf_from_double(c->machine_value, spec);
    }
    return expr_copy((Expr*)e);
}

/* ------------------------------------------------------------------------
 *  Function numericalization
 *
 *  - Rational[n, d] and Complex[re, im] are handled directly for speed and
 *    to keep Complex[N[a], N[b]] structurally intact.
 *  - Hold-like heads pass through unchanged.
 *  - Everything else: numericalize each argument, rebuild, re-evaluate.
 *
 *  The re-evaluation step is critical — it is how Sin[1.0] actually
 *  invokes `csin`, how Plus[2.0, 3.0] collapses to 5.0, and how any future
 *  MPFR/GSL-aware per-function code gets reached.
 * ---------------------------------------------------------------------- */
/* Forward declaration — the recursion step is defined below. The public
 * `numericalize` (declared in numeric.h) is a thin wrapper around it that
 * picks the working precision and rounds the result back. */
static Expr* numericalize_rec(const Expr* e, NumericSpec spec);

/* > 0 while numericalizing inside an argument the enclosing head HOLDS (If's
 * branches, a Function body): the structure is numericalized but never
 * evaluated, so N[If[c, Print[a], b]] is If[c., Print[a], b.] and nothing
 * prints.  A counter, not a NumericSpec field: callers across the tree build
 * specs field by field, and a new field would be stack garbage there.  The
 * public numericalize() saves, zeroes and restores it, so a nested N and any
 * state an unwind left behind never leak into an unrelated call. */
static int g_n_held_depth = 0;

/* Inexact-contagion intent, set only while numeric_contagion_args
 * numericalizes the exact operands of a Plus / Times that has an inexact one:
 * then numericalize must NOT thread into the arguments of a non-numeric head
 * (`1.0 x[1]` stays `1.0 x[1]`, never `1.0 x[1.0]`); numeric heads (Plus,
 * Times, Power, Sin, ...) still recurse, so `1.0 + 2 x` -> `1. + 2. x`. Every
 * other entry -- explicit N[], and each internal caller -- runs with it off
 * (N[x[1]] == x[1.]), because the public numericalize() clears it. It used to
 * be a NumericSpec field, which callers that build their spec by hand left
 * uninitialised. */
static bool g_n_contagion = false;

/* True while numericalize runs on behalf of the N builtin itself (not an
 * internal caller, not inexact contagion): then a rational exponent of a
 * symbolic base is numericalized too, N[x^(1/2)] = x^0.5 as in the reference
 * (audit N#1), while 1.0 Sqrt[x] keeps its Sqrt. builtin_n raises
 * g_n_user_pending; the public numericalize() consumes it, and every nested
 * entry (an internal numericalize reached from an evaluation inside N, a
 * contagion pass) runs with it off. */
static bool g_n_user = false;
static bool g_n_user_pending = false;

/* ---- index-only heads: N's direct route (numeric_register_held_value) ----
 * A handful of heads (ZetaZero, AiryAiZero, ...) at most, so a linear scan by
 * interned name, reached only for a head with NHoldFirst. Written at init
 * only. */
#define N_HELD_MAX 16
static struct { const char* name; NumericHeldValueFn fn; } g_n_held[N_HELD_MAX];
static int g_n_held_count = 0;

void numeric_register_held_value(const char* name, NumericHeldValueFn fn) {
    const char* hn = intern_symbol(name);
    for (int i = 0; i < g_n_held_count; i++)
        if (g_n_held[i].name == hn) { g_n_held[i].fn = fn; return; }
    if (g_n_held_count >= N_HELD_MAX) {
        fprintf(stderr, "numeric_register_held_value: registry full (%s)\n", name);
        abort();
    }
    g_n_held[g_n_held_count].name = hn;
    g_n_held[g_n_held_count].fn = fn;
    g_n_held_count++;
}

/* ---- common subexpressions within one numericalization pass --------------
 *
 * N of a composition substitutes whole expressions for a variable, so the
 * same exact subtree recurs: f[g[x]] with a twelve-term g puts g's tree in
 * every one of f's twelve leaf positions, and each pass of N's adaptive
 * precision (at up to thousands of bits) re-evaluated every copy -- 468
 * elementary-function calls at the precision where 72 distinct ones are the
 * whole job.  A pass therefore memoizes the value of each call of a
 * NumericFunction head (Plus, Times, Power, Sin, ArcTan, ...: pure functions
 * of their numeric arguments, so evaluating a second identical copy can only
 * give the same value again) keyed by the subtree's structure, the spec and
 * the contagion mode.  The memo lives for one pass of numericalize_top --
 * a nested numericalize_top, which reads the pass's cancellation statistics,
 * gets its own -- so the statistics a hit skips were recorded by the first
 * evaluation in the same pass.
 *
 * The memos live in a static stack indexed by the pass nesting depth, not in
 * the pass's C frame: a TimeConstrained timeout (or a FLINT exception) unwinds
 * out of the middle of a pass by siglongjmp, skipping the teardown, and a
 * pointer to a memo in that dead frame would survive it -- the next numeric
 * call outside a pass (N's MPFR retry of a machine overflow) then read the
 * abandoned stack as a table and crashed.  The depth is a registered unwind
 * counter, so the jump puts it back to the enclosing pass's; the level the
 * unwound pass used still holds its entries, which are dropped when a pass
 * next opens that level. */
typedef struct {
    Expr* key;          /* owned copy (a refcount) of the exact subtree */
    Expr* val;          /* owned numericalized value */
    uint64_t h;
    long bits;
    int mode;
    bool contagion;
} NMemoEntry;

typedef struct {
    NMemoEntry* tab;    /* open addressing, cap a power of two */
    size_t cap, count;
    bool on;            /* this pass memoizes (an arbitrary-precision pass) */
} NMemo;

#define NMEMO_MAX_DEPTH 32   /* deeper passes run without a memo */
static NMemo g_nmemo_stack[NMEMO_MAX_DEPTH];
static int g_nmemo_depth = 0;    /* open passes; restored by a timeout unwind */

/* The innermost open pass's memo, or NULL when it does not memoize. */
static NMemo* nmemo_current(void) {
    int d = g_nmemo_depth;
    if (d <= 0 || d > NMEMO_MAX_DEPTH || !g_nmemo_stack[d - 1].on) return NULL;
    return &g_nmemo_stack[d - 1];
}

static bool nmemo_eligible(const Expr* e) {
    if (!nmemo_current() || g_n_held_depth > 0 || e->data.function.arg_count == 0) return false;
    const Expr* h = e->data.function.head;
    return h && h->type == EXPR_SYMBOL
        && (get_attributes(h->data.symbol.name) & ATTR_NUMERICFUNCTION);
}

/* Key equality for the memo: expr_eq, except that an inexact leaf must be the
 * SAME number, not merely an equal one.  expr_eq calls 0. and -0. equal (and
 * MPFR values of different precisions), but they are different inputs: a
 * signed zero picks the side of a branch cut (Sqrt[-1 + 0. I] is I,
 * Sqrt[-1 - 0. I] is -I), and an MPFR leaf's precision sets the precision N
 * keeps.  A machine pass memoizes sample points full of machine numbers, so
 * the key must not merge them. */
static bool nmemo_key_eq(const Expr* a, const Expr* b) {
    if (a == b) return true;
    if (!a || !b || a->type != b->type) return expr_eq((Expr*)a, (Expr*)b);
    switch (a->type) {
        case EXPR_REAL:
            if (isnan(a->data.real) || isnan(b->data.real))
                return isnan(a->data.real) && isnan(b->data.real);
            return a->data.real == b->data.real &&
                   signbit(a->data.real) == signbit(b->data.real);
#ifdef USE_MPFR
        case EXPR_MPFR:
            return mpfr_get_prec(a->data.mpfr) == mpfr_get_prec(b->data.mpfr) &&
                   mpfr_signbit(a->data.mpfr) == mpfr_signbit(b->data.mpfr) &&
                   expr_eq((Expr*)a, (Expr*)b);
#endif
        case EXPR_FUNCTION: {
            size_t n = a->data.function.arg_count;
            if (n != b->data.function.arg_count ||
                !nmemo_key_eq(a->data.function.head, b->data.function.head))
                return false;
            for (size_t i = 0; i < n; i++)
                if (!nmemo_key_eq(a->data.function.args[i], b->data.function.args[i]))
                    return false;
            return true;
        }
        default:
            return expr_eq((Expr*)a, (Expr*)b);
    }
}

static Expr* nmemo_find(const Expr* e, uint64_t h, NumericSpec spec) {
    NMemo* m = nmemo_current();
    if (!m->cap) return NULL;
    for (size_t i = (size_t)h & (m->cap - 1);; i = (i + 1) & (m->cap - 1)) {
        NMemoEntry* t = &m->tab[i];
        if (!t->key) return NULL;
        if (t->h == h && t->bits == spec.bits && t->mode == (int)spec.mode
            && t->contagion == g_n_contagion && nmemo_key_eq(t->key, e))
            return expr_copy(t->val);
    }
}

static void nmemo_put(const Expr* e, uint64_t h, NumericSpec spec, const Expr* val) {
    NMemo* m = nmemo_current();
    if (!val || !m) return;
    if (2 * (m->count + 1) > m->cap) {
        size_t nc = m->cap ? 2 * m->cap : 64;
        NMemoEntry* nt = (NMemoEntry*)calloc(nc, sizeof(NMemoEntry));
        if (!nt) return;
        for (size_t i = 0; i < m->cap; i++) {
            if (!m->tab[i].key) continue;
            size_t j = (size_t)m->tab[i].h & (nc - 1);
            while (nt[j].key) j = (j + 1) & (nc - 1);
            nt[j] = m->tab[i];
        }
        /* install before releasing: the table is reachable after an unwind */
        NMemoEntry* old = m->tab;
        m->tab = nt;
        m->cap = nc;
        free(old);
    }
    size_t j = (size_t)h & (m->cap - 1);
    while (m->tab[j].key) j = (j + 1) & (m->cap - 1);
    NMemoEntry* t = &m->tab[j];
    t->key = expr_copy((Expr*)e);
    t->val = expr_copy((Expr*)val);
    t->h = h;
    t->bits = spec.bits;
    t->mode = (int)spec.mode;
    t->contagion = g_n_contagion;
    m->count++;
}

static void nmemo_clear(NMemo* m) {
    for (size_t i = 0; i < m->cap; i++)
        if (m->tab[i].key) {
            Expr* k = m->tab[i].key;
            Expr* v = m->tab[i].val;
            m->tab[i].key = m->tab[i].val = NULL;
            expr_free(k); expr_free(v);
        }
    NMemoEntry* old = m->tab;
    m->tab = NULL;
    m->cap = m->count = 0;
    free(old);
}

/* Open a pass's memo level (memoizing iff `on`) / close it.  Opening clears
 * what an unwound pass left at the level. */
static void nmemo_push(bool on) {
    int d = g_nmemo_depth;
    if (d >= 0 && d < NMEMO_MAX_DEPTH) {
        nmemo_clear(&g_nmemo_stack[d]);
        g_nmemo_stack[d].on = on;
    }
    g_nmemo_depth = d + 1;
}

static void nmemo_pop(void) {
    int d = --g_nmemo_depth;
    if (d >= 0 && d < NMEMO_MAX_DEPTH) {
        g_nmemo_stack[d].on = false;
        nmemo_clear(&g_nmemo_stack[d]);
    }
}

static Expr* numericalize_function_uncached(const Expr* e, NumericSpec spec);
#ifdef USE_MPFR
static void note_conditioning(const Expr* e, Expr* const* na, const Expr* r);
#endif
static Expr* numericalize_pass(const Expr* e, NumericSpec spec);
static Expr* numericalize_pass_memo(const Expr* e, NumericSpec spec, bool memo);

static Expr* numericalize_function(const Expr* e, NumericSpec spec) {
    if (!nmemo_eligible(e)) return numericalize_function_uncached(e, spec);
    uint64_t h = expr_hash(e);
    Expr* hit = nmemo_find(e, h, spec);
    if (hit) return hit;
    Expr* r = numericalize_function_uncached(e, spec);
    nmemo_put(e, h, spec, r);
    return r;
}

/* ------------------------------------------------------------------------
 *  N of an unevaluated definite Sum / Product / Integrate
 *
 *  A Sum, Product or Integrate that stayed unevaluated (no closed form) with
 *  numeric limits is a number; N falls back to NSum / NProduct / NIntegrate
 *  on it, as the reference does.  Before this N[2 Sum[BesselJ[5/8 + 2 k + 1,
 *  7/4], {k, 0, Infinity}]] came back as 2.0 Sum[...], and
 *  N[Integrate[E^(-x^3 Sin[x]^2), {x, 0, 1}]] as an Integrate.
 * ---------------------------------------------------------------------- */

/* The body is a numeric function of the iterator variables `vars`: numbers,
 * numeric constants, the variables, and NumericFunction heads (or Rational /
 * Complex).  A free symbol (a parameter) keeps the call symbolic. */
static bool n_numeric_body(const Expr* e, const Expr* const* vars, size_t nv) {
    switch (e->type) {
    case EXPR_INTEGER: case EXPR_REAL: case EXPR_BIGINT:
#ifdef USE_MPFR
    case EXPR_MPFR:
#endif
        return true;
    case EXPR_SYMBOL: {
        for (size_t i = 0; i < nv; i++)
            if (vars[i]->data.symbol.name == e->data.symbol.name) return true;
        if (find_constant(e->data.symbol.name)) return true;
        return (get_attributes(e->data.symbol.name) & ATTR_CONSTANT) != 0;
    }
    case EXPR_FUNCTION: {
        const Expr* h = e->data.function.head;
        if (h->type != EXPR_SYMBOL) return false;
        const char* hn = h->data.symbol.name;
        if (hn != SYM_Rational && hn != SYM_Complex &&
            !(get_attributes(hn) & ATTR_NUMERICFUNCTION)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!n_numeric_body(e->data.function.args[i], vars, nv)) return false;
        return true;
    }
    default:
        return false;
    }
}

/* A limit N can hand to the numerical routine: a number or +-Infinity. */
static bool n_limit_ok(const Expr* lim, NumericSpec spec) {
    if (lim->type == EXPR_SYMBOL && lim->data.symbol.name == SYM_Infinity) return true;
    if (lim->type == EXPR_FUNCTION && lim->data.function.head->type == EXPR_SYMBOL) {
        const char* hn = lim->data.function.head->data.symbol.name;
        if (hn == SYM_DirectedInfinity) return true;
        if (hn == SYM_Times && lim->data.function.arg_count == 2
            && lim->data.function.args[1]->type == EXPR_SYMBOL
            && lim->data.function.args[1]->data.symbol.name == SYM_Infinity
            && expr_is_numeric_like(lim->data.function.args[0])) return true;
    }
    Expr* v = numericalize_rec(lim, spec);
    Expr *re, *im;
    bool ok = v && (expr_is_numeric_like(v) || is_complex(v, &re, &im));
    expr_free(v);
    return ok;
}

static Expr* n_definite_fallback(const Expr* e, NumericSpec spec) {
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return NULL;
    const char* hn = h->data.symbol.name;
    const char* nh = hn == SYM_Sum ? SYM_NSum : hn == SYM_Product ? SYM_NProduct
                   : hn == SYM_Integrate ? SYM_NIntegrate : NULL;
    size_t n = e->data.function.arg_count;
    if (!nh || n < 2 || n > 9) return NULL;
    const Expr* vars[8];
    for (size_t i = 1; i < n; i++) {
        const Expr* sp = e->data.function.args[i];
        if (sp->type != EXPR_FUNCTION || sp->data.function.head->type != EXPR_SYMBOL
            || sp->data.function.head->data.symbol.name != SYM_List
            || sp->data.function.arg_count != 3
            || sp->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
        vars[i - 1] = sp->data.function.args[0];
    }
    if (!n_numeric_body(e->data.function.args[0], vars, n - 1)) return NULL;
    /* The outermost iterator's limits must be numeric (inner ones may
     * depend on the outer variables; the numerical routine judges those). */
    {
        const Expr* sp = e->data.function.args[1];
        if (!n_limit_ok(sp->data.function.args[1], spec)
            || !n_limit_ok(sp->data.function.args[2], spec)) return NULL;
    }
    /* A one-dimensional Integrate whose divergence the convergence
     * certificate proves has no numerical value: NIntegrate's estimate of it
     * is a number all the same (N of the integral Integrate had just called
     * divergent gave 0.46116; TRAGER_ADVERSARIAL_R3 D12), so N leaves it. */
    if (hn == SYM_Integrate && n == 2) {
        const Expr* sp = e->data.function.args[1];
        if (expr_compare(sp->data.function.args[1], sp->data.function.args[2]) < 0 &&
            integrate_conv_certify(e->data.function.args[0], sp->data.function.args[0],
                                   sp->data.function.args[1], sp->data.function.args[2],
                                   NULL, NULL) == ICONV_DIVERGES)
            return NULL;
    }
    bool mp = spec.mode != NUMERIC_MODE_MACHINE;
    size_t na = n + (mp ? 1 : 0);
    Expr** a = malloc(na * sizeof(Expr*));
    if (!a) return NULL;
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(e->data.function.args[i]);
    if (mp) {
        a[n] = expr_new_function(expr_new_symbol(SYM_Rule),
                   (Expr*[]){ expr_new_symbol(SYM_WorkingPrecision),
                              expr_new_integer((int64_t)floor(numeric_bits_to_digits(spec.bits) + 0.5)) }, 2);
    }
    Expr* call = expr_new_function(expr_new_symbol(nh), a, na);
    free(a);
    Expr* v = eval_and_free(call);
    Expr *re, *im;
    if (v && (expr_is_numeric_like(v) || is_complex(v, &re, &im))) return v;
    expr_free(v);
    return NULL;
}

#ifdef USE_MPFR
/* A pass's cancellation record (g_numeric_cancel_bits / _left / absorb). */
typedef struct { long cancel, left, absorb; } NbcRec;
static bool nbc_is_cut_head(const Expr* h);
static NbcRec nbc_rec_take(void);
static void nbc_settle_args(const Expr* e, Expr** new_args, size_t n, NumericSpec spec,
                            NbcRec before, const NbcRec* per_arg);
static int nbc_ell_kind(const Expr* e);
static Expr* nbc_elliptic(const Expr* e, Expr* const* na, int kind, NumericSpec spec);
#endif

static Expr* numericalize_function_uncached(const Expr* e, NumericSpec spec) {
    /* An Integrate the evaluator has already settled (issue #191).  `e` is a
     * certified fixed point: the integrator ran on exactly this call and left it
     * unevaluated -- no closed form, and (n_definite_fallback, below) no
     * numerical value either, as a limit or a parameter is symbolic.  Its
     * numericalisation is that same object with numeric arguments, not a new
     * integration problem: re-running the cascade on N of the integrand asks
     * the exact question again with the constants spelled as decimals, which
     * Integrate rationalises into a different and harder problem
     * (E^Cos[x] -> (325368125/119696244)^Cos[x]: 0.4 s became 70 s) only to
     * return the call unchanged.  So the arguments are numericalised and the
     * rebuilt call is stamped final instead of evaluated.  Captured here, before
     * the argument numericalisation can move the evaluation clock.  An
     * Integrate that was never evaluated (built in C, or under a hold) carries
     * no certificate and is evaluated as before. */
    const bool settled_integral = g_n_held_depth == 0
        && e->data.function.head && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Integrate
        && eval_node_reusable(e);
    /* An N rule on the head (h /: N[h[x_]] := ...) gives the whole call's value. */
    if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL) {
        Expr* nv = n_value(e, e->data.function.head->data.symbol.name, spec);
        if (nv) return nv;
    }
    /* An unevaluated definite Sum / Product / Integrate: NSum / NProduct /
     * NIntegrate (n_definite_fallback). */
    if (g_n_held_depth == 0) {
        Expr* nf = n_definite_fallback(e, spec);
        if (nf) return nf;
    }
    /* Root[Function[p_in_slot1], k] → companion-matrix all-roots backend,
     * canonical sort, Newton refinement.  Runs first because Root is
     * HoldAll and we must NOT numericalize its arguments (Slot[1] and the
     * symbolic polynomial body would lose structure).  On NULL we fall
     * through to the generic rebuild, which preserves the original Root
     * call unchanged (the Root builtin itself returns NULL). */
    if (e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Root) {
        Expr* out = root_numericalize(e, spec);
        if (out) return out;
        /* Failed (e.g. non-integer coefficients, out-of-range k).  Don't
         * descend into the held body — return the Root call verbatim. */
        return expr_copy((Expr*)e);
    }

    /* RootSum[Function[p], Function[body]] → numericalise the explicit sum of
     * body over the roots of p.  RootSum is HoldAll and often has no closed
     * rational form (a Log logand, an (x + t) denominator), so N sums it
     * directly: expand to Plus[body[Root[p, k]], ...] and numericalise that,
     * reusing the Root numeric backend.  (docs/notes/MATHILDA_DIVERGENCES.md A12.) */
    if (e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_RootSum) {
        Expr* expanded = rootsum_expand_over_roots(e);
        if (expanded) {
            Expr* out = numericalize_rec(expanded, spec);
            expr_free(expanded);
            return out;
        }
    }

    /* AlgebraicNumber[theta, {c0..cm}] → numericalize sum ci theta^i.  Runs
     * before the generic rebuild because AlgebraicNumber is NHoldAll and
     * numericalize does NOT honour NHold: the generic path would numericalize
     * the generator and coefficient List in place and freeze the object (the
     * AlgebraicNumber builtin declines on a machine-Real generator). Building
     * the power sum and recursing reuses the Root/radical numeric backend, so
     * this carries N to any requested precision. */
    if (e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_AlgebraicNumber
        && e->data.function.arg_count == 2
        && e->data.function.args[1]->type == EXPR_FUNCTION
        && e->data.function.args[1]->data.function.head->type == EXPR_SYMBOL
        && e->data.function.args[1]->data.function.head->data.symbol.name == SYM_List) {
        const Expr* theta = e->data.function.args[0];
        const Expr* cl    = e->data.function.args[1];
        size_t m = cl->data.function.arg_count;
        Expr** terms = (Expr**)malloc((m ? m : 1) * sizeof(Expr*));
        size_t nt = 0;
        for (size_t i = 0; i < m; i++) {
            Expr* ci = expr_copy(cl->data.function.args[i]);
            Expr* term;
            if (i == 0) {
                term = ci;                       /* constant term */
            } else {
                Expr* pw = (i == 1)
                    ? expr_copy((Expr*)theta)
                    : expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){ expr_copy((Expr*)theta),
                                     expr_new_integer((int64_t)i) }, 2);
                term = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ ci, pw }, 2);
            }
            terms[nt++] = term;
        }
        Expr* poly = (nt == 0) ? expr_new_integer(0)
                   : (nt == 1) ? terms[0]
                   : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
        free(terms);
        Expr* out = numericalize_rec(poly, spec);
        expr_free(poly);
        return out;
    }

    /* Rational[n, d] → direct numeric quotient. Compute at full target
     * precision; a plain (double)n/d loses bits beyond 1e-15 and would
     * destroy the request for e.g. N[1/3, 40]. */
    int64_t rn, rd;
    if (is_rational((Expr*)e, &rn, &rd)) {
#ifdef USE_MPFR
        if (numeric_spec_is_mpfr(spec)) {
            Expr* r = expr_new_mpfr_bits(spec.bits);
            if (r) mth_mpfr_set_i64(r->data.mpfr, rn, MPFR_RNDN);
            if (r) mth_mpfr_div_i64(r->data.mpfr, r->data.mpfr, rd, MPFR_RNDN);
            return r;
        }
#endif
        /* One IEEE division is one correct rounding when both parts are
         * exact doubles (|.| <= 2^53); otherwise converting them first would
         * round twice. */
        const int64_t exact_max = INT64_C(1) << DBL_MANT_DIG;
        if (rn <= exact_max && rn >= -exact_max && rd <= exact_max && rd >= -exact_max)
            return leaf_from_double((double)rn / (double)rd, spec);
        mpq_t q;
        mpq_init(q);
        mpz_set_si(mpq_numref(q), 0);
        {
            /* int64 -> mpz without assuming long is 64 bits (LLP64) */
            mpz_t hi;
            mpz_init_set_si(hi, (long)(rn >> 32));
            mpz_mul_2exp(hi, hi, 32);
            mpz_add_ui(hi, hi, (unsigned long)(rn & 0xFFFFFFFFu));
            mpz_set(mpq_numref(q), hi);
            mpz_set_si(hi, (long)(rd >> 32));
            mpz_mul_2exp(hi, hi, 32);
            mpz_add_ui(hi, hi, (unsigned long)(rd & 0xFFFFFFFFu));
            mpz_set(mpq_denref(q), hi);
            mpz_clear(hi);
        }
        mpq_canonicalize(q);
        double dq = numeric_mpq_to_double(q);
        mpq_clear(q);
        return leaf_from_double(dq, spec);
    }

    /* Bigint-aware Rational[n, d] → direct numeric quotient. The int64 path
     * above only fires when both components fit int64; once a numerator or
     * denominator overflows into a BigInt, is_rational() reports false and the
     * generic rebuild below would numericalize each component independently and
     * leave a frozen Rational[Real, Real] (e.g. N[1/10^30] → 1.0/1.0e+30).
     * Compute the true quotient here instead, exactly like the int64 path. */
    if (e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2
        && expr_is_integer_like(e->data.function.args[0])
        && expr_is_integer_like(e->data.function.args[1])) {
        mpq_t q;
        /* No mpq_init: expr_to_mpz initialises its target itself, so
         * pre-initialising would allocate limbs and immediately leak them. */
        expr_to_mpz(e->data.function.args[0], mpq_numref(q));
        expr_to_mpz(e->data.function.args[1], mpq_denref(q));
        mpq_canonicalize(q);
#ifdef USE_MPFR
        if (numeric_spec_is_mpfr(spec)) {
            mpfr_t r;
            mpfr_init2(r, spec.bits);
            mpfr_set_q(r, q, MPFR_RNDN);
            mpq_clear(q);
            return expr_new_mpfr_move(r);
        }
        /* Machine mode: a plain double quotient overflows to +/-inf or
         * underflows to 0 once either component exceeds DBL_MAX (~1.8e308) —
         * e.g. N[10^400/3] or N[1/10^400]. Mathematica's machine-precision
         * numbers carry an arbitrary exponent, so fall back to a
         * machine-precision (DBL_MANT_DIG-bit) MPFR, which is finite and
         * nonzero for any in-range rational. In-range values keep the IEEE
         * double so ordinary machine arithmetic is unaffected. */
        double dq = mpq_to_double_rn(q);
        if (!isfinite(dq) || (dq == 0.0 && mpq_sgn(q) != 0)
            || numeric_machine_subnormal(dq)) {     /* N[10^-320]: < 53 bits */
            mpfr_t r;
            mpfr_init2(r, DBL_MANT_DIG);
            mpfr_set_q(r, q, MPFR_RNDN);
            mpq_clear(q);
            Expr* out = mpfr_to_machine(r);
            mpfr_clear(r);
            return out;
        }
        mpq_clear(q);
        return leaf_from_double(dq, spec);
#else
        double dq = numeric_mpq_to_double(q);
        mpq_clear(q);
        return leaf_from_double(dq, spec);
#endif
    }

    /* Complex[re, im] → numericalize components, rebuild via make_complex,
     * which normalizes (im == 0 → return the real component). */
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        Expr* nre = numericalize_rec(re, spec);
        Expr* nim = numericalize_rec(im, spec);
        return make_complex(nre, nim);
    }

    /* Hold-forms: return a plain deep copy. */
    if (is_hold_head(e->data.function.head)) {
        return expr_copy((Expr*)e);
    }

    /* Inexact contagion must not thread into the arguments of a non-numeric
     * head: `1.0 x[1]` stays `1.0 x[1]`, never `1.0 x[1.0]` (which would leave
     * an unbound x[1.0] and silently break, e.g., NMinimize's indexed-variable
     * substitution). A numeric head (Plus, Times, Power, Sin, ...) still
     * recurses below, so `1.0 + 2 x` → `1. + 2. x` and `1.0 + Sin[2]` numericalizes.
     * Explicit N[] runs with g_n_contagion off and keeps threading everywhere,
     * matching Mathematica's N[x[1]] == x[1.]. */
    if (g_n_contagion) {
        const Expr* h = e->data.function.head;
        bool numeric_head = h && h->type == EXPR_SYMBOL
            && (get_attributes(h->data.symbol.name) & ATTR_NUMERICFUNCTION);
        if (!numeric_head) return expr_copy((Expr*)e);
    }

    if (g_n_held_depth == 0 && is_interval(e)) return interval_numericalize(e, spec);

    /* StieltjesGamma[n] has nothing N could numericalize (its order is
     * NHoldFirst), so its value is asked for directly. */
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_StieltjesGamma) {
        Expr* r = numeric_stieltjes_n(e, spec);
        if (r) return r;
    }
    /* The same for the registered index-only heads (ZetaZero, AiryAiZero,
     * ...): see numeric_register_held_value. */
    if (g_n_held_count > 0 && e->data.function.head->type == EXPR_SYMBOL &&
        (get_attributes(e->data.function.head->data.symbol.name) & ATTR_NHOLDFIRST)) {
        const char* hn = e->data.function.head->data.symbol.name;
        for (int i = 0; i < g_n_held_count; i++) {
            if (g_n_held[i].name != hn) continue;
            Expr* r = g_n_held[i].fn(e, spec);
            if (r) return r;
            break;
        }
    }

#ifdef USE_MPFR
    /* E^y at arbitrary precision is exp(y), one correctly rounded call.  The
     * generic rebuild numericalized E itself (an exp(1)) and then evaluated
     * Power[e, y] as exp(y log e) -- three transcendental evaluations for
     * every Exp[..] N meets, at every precision of its adaptive climb.  An
     * approximate machine exponent, a complex one, or an exp outside the
     * MPFR range takes the generic path. */
    if (numeric_spec_is_mpfr(spec) && g_n_held_depth == 0
        && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == SYM_E) {
        Expr* y = numericalize_rec(e->data.function.args[1], spec);
        if (y && y->type == EXPR_MPFR && mpfr_number_p(y->data.mpfr)) {
            Expr* r = numeric_mpfr_apply_unary(y, 0, mpfr_exp);
            if (r && r->type == EXPR_MPFR && mpfr_number_p(r->data.mpfr)) {
                Expr* na[2] = { NULL, y };
                if (spec.mode == NUMERIC_MODE_MPFR_CAP) note_conditioning(e, na, r);
                expr_free(y);
                return r;
            }
            if (r) expr_free(r);
        }
        /* A complex exponent likewise: exp(a + b i) = e^a (cos b + i sin b),
         * where the generic exp(y log e) multiplied the rounding of log e by
         * |b|: N[Exp[I d], 30] for d the 100-digit integer value of 1.*^100
         * was 0.644 + 0.765 I, a wrong answer, where Cos[d] + I Sin[d] is
         * 0.925 - 0.381 I. */
        Expr *yre, *yim;
        if (y && is_complex(y, &yre, &yim) && numeric_expr_is_mpfr(y)) {
            Expr* r = numeric_mpfr_apply_complex_unary(y, 0, mpfr_complex_exp);
            Expr *rre, *rim;
            bool finite = r && ((r->type == EXPR_MPFR && mpfr_number_p(r->data.mpfr)) ||
                (is_complex(r, &rre, &rim) && rre->type == EXPR_MPFR && rim->type == EXPR_MPFR
                 && mpfr_number_p(rre->data.mpfr) && mpfr_number_p(rim->data.mpfr)));
            if (finite) {
                Expr* na[2] = { NULL, y };
                if (spec.mode == NUMERIC_MODE_MPFR_CAP) note_conditioning(e, na, r);
                expr_free(y);
                return r;
            }
            if (r) expr_free(r);
        }
        if (y) expr_free(y);
    }
#endif

    /* General function f[a, b, ...] — rebuild with numericalized args, then
     * feed the result to the evaluator to trigger any numeric fast paths in
     * the per-function builtins (e.g. trig.c's csin, power.c's cpow). */
    const size_t n = e->data.function.arg_count;
    Expr* new_head = numericalize_rec(e->data.function.head, spec);

    /* Power[base, exp] needs special handling for two cases:
     *   1. Integer/bigint exponent: preserve verbatim. Matches Mathematica —
     *      N[x^2] is x^2, not x^2.0 — and keeps polynomial structure intact.
     *   2. Symbolic base + rational exponent: preserve the rational exponent
     *      so Sqrt[x] stays Sqrt[x] under contagion (1.0 * Sqrt[x] should not
     *      become x^0.5) and in internal callers. N itself (g_n_user)
     *      numericalizes it: N[x^(1/2)] is x^0.5, as in the reference.
     *      Only when the base numericalizes to an actual number
     *      (e.g. Sqrt[2], Sqrt[Pi]) do we want the exponent demoted so the
     *      Power can collapse to a numeric value. */
    const bool is_power =
        (n == 2)
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power;
    const bool exp_is_int =
        is_power
        && (e->data.function.args[1]->type == EXPR_INTEGER
            || e->data.function.args[1]->type == EXPR_BIGINT);

    Expr** new_args = (Expr**)malloc(n * sizeof(Expr*));
    if (!new_args) {
        /* Out-of-memory: return an uncomputed copy rather than crash. */
        expr_free(new_head);
        return expr_copy((Expr*)e);
    }
    /* Integer-label arguments that N must leave exact. DirichletL[k, j, s]
     * labels a character by (k, j); Mathematica keeps them exact (NHoldAll
     * plus an N rule for s). Numericalizing them would give DirichletL[3., 2.,
     * 0.5`50], which is not a character label and stays unevaluated. */
    size_t n_label_held = 0;
    bool dirichlet_l = n == 3 && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_DirichletL;
    if (dirichlet_l)
        n_label_held = 2;
    /* SeriesData[x, x0, {c...}, nmin, nmax, den]: the order and denominator
     * fields are structural integers, not values.  N numericalises the
     * variable, the point and the coefficients and leaves nmin/nmax/den exact
     * (as the reference does); a SeriesData with 5.0 as its order is not a
     * series, and Normal / series arithmetic reject it. */
    bool series_data = n == 6 && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_SeriesData;
    /* NHoldFirst / NHoldRest: positions N leaves exact (StieltjesGamma's order,
     * Part's indices). DirichletL is NHoldAll yet numericalizes s, so its
     * labels are the explicit rule above. */
    uint32_t nhold = 0;
    if (!dirichlet_l && e->data.function.head->type == EXPR_SYMBOL)
        nhold = get_attributes(e->data.function.head->data.symbol.name) &
                (ATTR_NHOLDFIRST | ATTR_NHOLDREST);
    /* Evaluation-hold positions (If's branches, Function / Module bodies):
     * numericalized, but under no_eval, so a held Print never runs. */
    uint32_t ehold = 0;
    if (e->data.function.head->type == EXPR_SYMBOL)
        ehold = get_attributes(e->data.function.head->data.symbol.name) &
                (ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALLCOMPLETE);

    /* Numericalize args left-to-right. For Power, decide whether to preserve
     * the exponent based on the (already-computed) numericalized base. */
    bool preserve_power_exp = exp_is_int;
    /* Surd[x, n]: the root index is an integer by definition (Surd::int on
     * anything else). N keeps it exact, as the reference does and as it keeps
     * Power's integer exponent: N[Surd[x, 3], 30] is Surd[x, 3]. Numericalizing
     * it gave Surd[x, 3.`30] -- an invalid call that stays unevaluated and
     * emits Surd::int at every evaluation; inside a WorkingPrecision NIntegrate
     * (whose integrand is numericalized first) that was thousands of messages,
     * each printing a 60-digit argument, and ~half the run time. */
    const bool surd_index =
        n == 2 && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Surd
        && expr_is_integer_like(e->data.function.args[1]);
#ifdef USE_MPFR
    /* A branch-cut head keeps each argument's cancellation record apart, so
     * a component nbc_settle_args proves exactly zero takes its rounding
     * residue's cancellation with it (see nbc_settle_args). */
    const bool nbc_head = g_n_held_depth == 0 && n >= 1 && n <= 2
        && nbc_is_cut_head(e->data.function.head);
    NbcRec nbc_before = { 0, LONG_MAX, 0 };
    NbcRec nbc_arg[2] = { { 0, LONG_MAX, 0 }, { 0, LONG_MAX, 0 } };
    if (nbc_head) nbc_before = nbc_rec_take();
#endif
    /* An exact operand beside an Interval: its nearest inexact number is not its
     * value, so it joins as an enclosure (interval_numericalize_operand). */
    bool beside_interval = false;
    if (n >= 2 && g_n_held_depth == 0 && e->data.function.head->type == EXPR_SYMBOL) {
        const char* hn = e->data.function.head->data.symbol.name;
        if (hn == SYM_Plus || hn == SYM_Times || hn == SYM_Power)
            for (size_t i = 0; i < n && !beside_interval; i++)
                beside_interval = is_interval(e->data.function.args[i]);
    }
    for (size_t i = 0; i < n; ++i) {
        if (beside_interval) {
            new_args[i] = interval_numericalize_operand(e->data.function.args[i], spec);
            if (new_args[i]) continue;
        }
        if (i < n_label_held || (series_data && i >= 3) || (surd_index && i == 1) ||
            (i == 0 && (nhold & ATTR_NHOLDFIRST)) ||
            (i > 0 && (nhold & ATTR_NHOLDREST))) {
            new_args[i] = expr_copy(e->data.function.args[i]);
            continue;
        }
        if (is_power && i == 1) {
            /* By now new_args[0] holds the numericalized base. If the base
             * is still non-numeric, keep the exponent symbolic so e.g.
             * Power[x, 1/2] does not become Power[x, 0.5]. */
            if (!preserve_power_exp && !expr_is_numeric_like(new_args[0]) && !g_n_user) {
                preserve_power_exp = true;
            }
            if (preserve_power_exp) {
                new_args[i] = expr_copy(e->data.function.args[i]);
                continue;
            }
        }
        bool held = (ehold & ATTR_HOLDALLCOMPLETE) || (i == 0 && (ehold & ATTR_HOLDFIRST)) ||
                    (i > 0 && (ehold & ATTR_HOLDREST));
        if (held) g_n_held_depth++;
        new_args[i] = numericalize_rec(e->data.function.args[i], spec);
        if (held) g_n_held_depth--;
#ifdef USE_MPFR
        if (nbc_head) nbc_arg[i] = nbc_rec_take();
#endif
    }
#ifdef USE_MPFR
    /* An exact argument of a branch-cut head whose numerical value lies on
     * the cut with a noise-sized imaginary (or real) part: decide the side
     * exactly before the kernel picks it by rounding (nbc_settle_args). */
    if (nbc_head)
        nbc_settle_args(e, new_args, n, spec, nbc_before, nbc_arg);
    /* An incomplete elliptic integral whose y or p is on its cut: the side
     * decided exactly (nbc_elliptic). */
    if (g_n_held_depth == 0 && (n == 2 || n == 3)) {
        int ek = nbc_ell_kind(e);
        if (ek >= 0) {
            Expr* v = nbc_elliptic(e, new_args, ek, spec);
            if (v) {
                for (size_t i = 0; i < n; i++) expr_free(new_args[i]);
                free(new_args);
                expr_free(new_head);
                return v;
            }
        }
    }
#endif
    Expr* rebuilt = expr_new_function(new_head, new_args, n);
    free(new_args);  /* expr_new_function copies the pointer list. */
    if (g_n_held_depth > 0) return rebuilt;
    /* the settled Integrate (see settled_integral): final, not re-integrated */
    if (settled_integral) { eval_mark_fixed_point(rebuilt); return rebuilt; }

#ifdef USE_MPFR
    if (spec.mode == NUMERIC_MODE_MPFR_CAP) {     /* N[expr, p] only */
        Expr* v = evaluate(rebuilt);
        note_conditioning(e, rebuilt->data.function.args, v);
        expr_free(rebuilt);
        return v;
    }
#endif
    /* eval_and_free consumes `rebuilt` and returns a fresh evaluated Expr. */
    return eval_and_free(rebuilt);
}

/* ------------------------------------------------------------------------
 *  Recursive dispatch
 *
 *  This is the workhorse. It runs at the *working* precision chosen by
 *  numericalize() below, which is not necessarily the precision the caller
 *  asked for — see the "Working precision" section further down.
 * ---------------------------------------------------------------------- */
/* N over a SparseArray: every explicit value and the background, sharing the
 * pattern. At machine precision a typed value buffer converts directly. */
static Expr* numericalize_sparse_cb(const Expr* v, void* ctx) {
    return numericalize_rec(v, *(const NumericSpec*)ctx);
}

static Expr* numericalize_sparse(const Expr* e, NumericSpec spec) {
    /* Inexact contagion never reaches into a raw object. */
    if (g_n_contagion) return expr_copy((Expr*)e);
    Expr* r = sp_map_values(e, numericalize_sparse_cb, &spec, spec.mode == NUMERIC_MODE_MACHINE);
    return r ? r : expr_copy((Expr*)e);
}

/* ll_walk adapter: N of one LinkedList element. */
static Expr* numericalize_ll_elem(const Expr* el, void* ctx) {
    return numericalize_rec(el, *(const NumericSpec*)ctx);
}

/* N over a LinkedList: the List of its elements, read from the slots. A
 * machine-real or machine-complex list is already numeric (the list itself);
 * a machine-integer list becomes a machine-real list slot for slot, with the
 * packed int64 path's own (double) conversion; anything else is numericalised
 * element by element into a new LinkedList. */
static Expr* numericalize_linkedlist(const Expr* e, NumericSpec spec) {
    const LinkedList* ll = e->data.llist;
    LLKind k = ll_kind(ll);
    if (spec.mode == NUMERIC_MODE_MACHINE && (k == LL_REAL || k == LL_CPLX || k == LL_EMPTY))
        return expr_copy((Expr*)e);
    if (spec.mode == NUMERIC_MODE_MACHINE && k == LL_I64) {
        int64_t n = ll_length(ll);
        LinkedList* out = ll_new();
        ll_reserve_typed(out, LL_REAL, n);
        LLCursor ci, co;
        ll_cursor(&ci, ll, 0, n);
        ll_cursor(&co, out, 0, n);
        const void *p, *q;
        int di, dq;
        int64_t bi, bq, ki, kq = 0, tq = 0;
        while ((ki = ll_cursor_next(&ci, &p, &di, &bi)) > 0) {
            for (int64_t t = 0; t < ki; t++) {
                if (tq == kq) { kq = ll_cursor_next(&co, &q, &dq, &bq); tq = 0; }
                ((double*)q)[tq++] = (double)LL_SLOT(int64_t, p, di, t);
            }
        }
        return expr_new_linkedlist(out);
    }
    Expr* r = ll_walk(e, numericalize_ll_elem, &spec);
    return r ? r : expr_copy((Expr*)e);
}

static Expr* numericalize_rec(const Expr* e, NumericSpec spec) {
    if (!e) return NULL;
    /* N[Underflow[]] is a zero of the requested kind (the reference's 0.): a
     * value below every number's exponent range has no digits to report. */
    if (numeric_is_underflow_expr(e)) return leaf_from_integer(0, spec);
    switch (e->type) {
        case EXPR_SPARSE: return numericalize_sparse(e, spec);
        case EXPR_INTEGER: return leaf_from_integer(e->data.integer, spec);
        case EXPR_BIGINT:  return leaf_from_bigint(e->data.bigint, spec);
        case EXPR_REAL:
#ifdef USE_MPFR
            if (spec.mode == NUMERIC_MODE_MPFR) {
                /* Promote double to MPFR at the requested precision.
                 * The value is exact to 53 bits; bits beyond are zero.
                 * This matches Mathematica's "pad zero" promotion, which is
                 * what SetPrecision wants. N[x, p] uses NUMERIC_MODE_MPFR_CAP
                 * and deliberately falls through: a machine Real carries only
                 * ~15.95 digits and N must never manufacture precision it
                 * doesn't have, so it stays a machine Real (MachinePrecision). */
                return expr_new_mpfr_from_d(e->data.real, spec.bits);
            }
#endif
            return expr_new_real(e->data.real);
        case EXPR_STRING:  return expr_copy((Expr*)e);
        case EXPR_NDARRAY:
            /* A machine (real/complex) buffer is already numeric and passes
             * through. An INTEGER buffer still has to be numericalized: N of a
             * packed integer array must give a packed float64 array -- the same
             * machine reals the interpreter's N gives element by element -- not
             * the int64 buffer copied verbatim, and not an unpacked list of
             * boxed reals. Widen the whole buffer in one pass, inheriting the
             * source's presentation (a packed List stays a packed List; a
             * visible NDArray stays visible). This is what lets N claim
             * packed_int64_ok (src/pack.c): the transparency gate no longer
             * materialises N's integer argument, so control reaches here rather
             * than the element-by-element rebuild in numericalize_function. */
            if (e->data.ndarray.dtype == NDT_INT64) {
                if (spec.mode == NUMERIC_MODE_MACHINE) {
                    const int rank = e->data.ndarray.rank;
                    const int64_t* dims = e->data.ndarray.dims;
                    size_t sz = 1;
                    for (int i = 0; i < rank; i++) sz *= (size_t)dims[i];
                    double* out = (double*)malloc(sz * sizeof(double));
                    if (out) {
                        const void* in = e->data.ndarray.data;
                        /* Exact for |v| < 2^53; larger int64 values round to the
                         * nearest double -- which is exactly what N does to the
                         * same integer as a scalar, so the two surfaces agree. */
                        for (size_t i = 0; i < sz; i++)
                            out[i] = (double)ndt_get_i(in, i, NDT_INT64);
                        return expr_new_ndarray_like(e, rank, dims, out,
                                                     NDT_FLOAT64);
                    }
                    /* Out of memory: fall through to the verbatim copy. */
                } else {
                    /* Precision request N[arr, p]: MPFR is not a machine dtype,
                     * so there is no packed answer. Materialise and numericalize
                     * element by element -- exactly the path the gate used to
                     * force by materialising an int64 argument for a head
                     * without the int64 claim, so the answer is unchanged. */
                    Expr* nested = ndarray_to_nested_list(e);
                    Expr* r = numericalize_rec(nested, spec);
                    expr_free(nested);
                    return r;
                }
            }
            return expr_copy((Expr*)e); /* already machine-precision */
        case EXPR_COMPILED: return expr_copy((Expr*)e); /* opaque object; N[] is a no-op */
        case EXPR_LINKEDLIST: return numericalize_linkedlist(e, spec);
        case EXPR_PVEC: return expr_copy((Expr*)e);       /* opaque value; N[] is a no-op */
        case EXPR_SYMBOL:  return numericalize_symbol(e, spec);
        case EXPR_FUNCTION: return numericalize_function(e, spec);
#ifdef USE_MPFR
        case EXPR_MPFR:
            if (spec.mode == NUMERIC_MODE_MACHINE) {
                /* Down-convert an already-approximate arbitrary-precision value
                 * to a machine double. Mathematica's one-argument N[expr]
                 * targets machine precision even when expr is already inexact,
                 * so N[N[Pi, 100]] (i.e. N[Pi,100]//N) comes back at machine
                 * precision, not 100 digits. A specific precision is requested
                 * with the two-argument N[expr, p], which takes the MPFR branch
                 * below instead. A finite MPFR value can
                 * still exceed DBL_MAX (~1.8e308) — e.g. N[1.5 + 1001!], whose
                 * argument is already an MPFR ~4e2570 — or sit below DBL_MIN.
                 * mpfr_to_machine keeps those as a machine-precision
                 * (DBL_MANT_DIG-bit) MPFR, which has an arbitrary exponent. */
                return mpfr_to_machine(e->data.mpfr);
            }
            /* MPFR → MPFR. NUMERIC_MODE_MPFR sets the precision to exactly
             * spec.bits (SetPrecision pads up when the request exceeds the
             * value's current precision). NUMERIC_MODE_MPFR_CAP (the two-arg
             * N[x, p]) must never *increase* precision: cap the target at
             * min(existing, requested) so a 30-digit value stays 30 digits
             * under N[.., 50] but a 50-digit value still reduces under
             * N[.., 30]. */
            {
                /* An approximate zero has no precision, only accuracy (its
                 * bits), which N[x, p] does not change: N[0``80, 20] is
                 * 0``80, not a zero known only to 20 digits. */
                if (spec.mode == NUMERIC_MODE_MPFR_CAP && mpfr_zero_p(e->data.mpfr))
                    return expr_new_mpfr_copy(e->data.mpfr);
                long cur    = (long)mpfr_get_prec(e->data.mpfr);
                long target = spec.bits;
                if (spec.mode == NUMERIC_MODE_MPFR_CAP && cur < target) {
                    target = cur;
                }
                if (cur == target) {
                    return expr_new_mpfr_copy(e->data.mpfr);
                }
                Expr* r = expr_new_mpfr_bits(target);
                if (r) mpfr_set(r->data.mpfr, e->data.mpfr, MPFR_RNDN);
                return r;
            }
#endif
    }
    return expr_copy((Expr*)e);
}

/* ------------------------------------------------------------------------
 *  Working precision
 *
 *  `N` replaces leaves and re-evaluates, so the leaf conversion is the one
 *  step that must never be the thing that loses information. Rounding an
 *  exact leaf to a double first costs a relative 2^-53, and a function
 *  amplifies that by its condition number — for Sin/Cos/Tan that factor is
 *  |x|, so N[Sin[3141592653589793238]] used to answer -0.641653 instead of
 *  -0.446315: the double nearest that integer is 3141592653589793280, and
 *  the 42 discarded bits are exactly the ones the argument reduction needs.
 *  Sin[3141592653589793238.] was right only because the parser builds that
 *  literal as a 62-bit MPFR straight from its text.
 *
 *  So: scan the input, work out the precision at which no exact leaf is
 *  lossy, evaluate there, and round the result *once* at the end. Both
 *  quantities below are derived, not tuned:
 *
 *    exact integer (and dyadic rational)  needs its mantissa bit count, at
 *      which it is represented exactly and contributes no error at all;
 *
 *    every other exact rational  needs out_bits + ceil(log2|x|) + guard,
 *      since a relative 2^-W on an argument of size |x| shows up in the
 *      answer amplified by |x|.
 *
 *  The guard is headroom for cancellation *within* the expression, which is
 *  the general significance-arithmetic problem and not what this is solving;
 *  64 bits matches the existing convention in bessel.c and contfrac.c.
 * ---------------------------------------------------------------------- */

/* The whole working-precision scan below — ExactScan and its helpers
 * (i64_lossy_bits, mpz_lossy_bits, scan_rational, scan_exact_leaves) plus
 * numeric_plan_working_spec / numeric_round_result — exists only to drive the
 * arbitrary-precision retry path, which is compiled only when MPFR is present.
 * Without MPFR every leaf is a machine double and there is nothing to scan, so
 * the entire cluster is guarded; otherwise it is dead code that trips
 * -Werror=unused-function on the no-MPFR build. */
#ifdef USE_MPFR
#define NUMERIC_GUARD_BITS 64

typedef struct {
    /* Max mantissa width over exact leaves that ARE finitely representable
     * (integers, dyadic rationals). Working precision must reach this for
     * them to survive the conversion intact. */
    long finite_bits;
    /* Max ceil(log2|x|) over exact leaves that are NOT finitely
     * representable (ordinary rationals). Their conversion error is
     * amplified by |x|, so they need that many bits *on top of* the output
     * precision. Zero for |x| < 2, where the amplification is nil. */
    long amplify_bits;
    /* Max log2|n| over exact exponents of Power[b, n]: the base's relative
     * error times |n|. Applied to arbitrary-precision requests only, so a
     * machine N[b^n] keeps its machine evaluation. */
    long power_amplify_bits;
    bool has_call;         /* a real function application, not just a number */
    bool has_infinity;     /* Infinity / ComplexInfinity / DirectedInfinity */
    bool has_zero;         /* an exact or inexact zero leaf */
    int sum_depth;         /* Plus calls enclosing the leaf being scanned */
} ExactScan;

/* Mantissa bits an int64 needs to be an exact double, or 0 when it already
 * is one. Values below 2^DBL_MANT_DIG always are; above it, only those whose
 * low bits are zero (2^53 yes, 2^53+1 no — and today both answer with the
 * same Sin, which is the bug in miniature). */
static long i64_lossy_bits(int64_t v) {
    if (v == 0) return 0;
    uint64_t a = (v < 0) ? (uint64_t)(-(v + 1)) + 1u : (uint64_t)v;
    long bits = 0;
    for (uint64_t t = a; t; t >>= 1) bits++;
    if (bits <= DBL_MANT_DIG) return 0;
    if ((a & ((((uint64_t)1) << (bits - DBL_MANT_DIG)) - 1u)) == 0) return 0;
    return bits;
}

/* Same question for an arbitrary-size integer. mpz_get_d truncates toward
 * zero, so the round-trip through a double is an exact representability
 * test; an out-of-range magnitude short-circuits it. */
static long mpz_lossy_bits(const mpz_t v) {
    if (mpz_sgn(v) == 0) return 0;
    size_t bits = mpz_sizeinbase(v, 2);
    if (bits <= (size_t)DBL_MANT_DIG) return 0;
    double d = mpz_get_d(v);
    if (isfinite(d)) {
        mpz_t back;
        mpz_init(back);
        mpz_set_d(back, d);
        int exact = (mpz_cmp(back, v) == 0);
        mpz_clear(back);
        if (exact) return 0;
    }
    return (long)bits;
}

static void scan_exact_leaves(const Expr* e, ExactScan* s);

/* Rational[n, d] with integer-like components, of any size. Dyadic
 * denominators are finitely representable and go in the `finite_bits`
 * bucket; everything else lands in `amplify_bits`. */
static long u64_bitlen(uint64_t a) {
    long bits = 0;
    for (; a; a >>= 1) bits++;
    return bits;
}

static void scan_rational(const Expr* num, const Expr* den, ExactScan* s) {
    /* Machine-integer parts (every Rational of a Table of 1/(i + j - 1),
     * ((i - 1)/(n - 1))^k, ...): the same three answers without a single
     * GMP allocation -- the mpq path below cost ~1 us a leaf, more than
     * the conversion N then does. */
    if (num->type == EXPR_INTEGER && den->type == EXPR_INTEGER &&
        num->data.integer != INT64_MIN && den->data.integer > 0) {
        int64_t n = num->data.integer;
        if (n == 0) { s->has_zero = true; return; }
        uint64_t a = n < 0 ? (uint64_t)(-n) : (uint64_t)n;
        uint64_t b = (uint64_t)den->data.integer;
        uint64_t x = a, y = b;
        while (y) { uint64_t t = x % y; x = y; y = t; }
        a /= x; b /= x;                                   /* canonical */
        if (b == 1) {
            long l = i64_lossy_bits((int64_t)a);
            if (l > s->finite_bits) s->finite_bits = l;
            return;
        }
        /* a / 2^k is its own double exactly when a is */
        if ((b & (b - 1)) == 0 && i64_lossy_bits((int64_t)a) == 0) return;
        long mag = u64_bitlen(a) - u64_bitlen(b);
        if (mag > s->amplify_bits) s->amplify_bits = mag;
        return;
    }
    mpq_t q;
    /* expr_to_mpz *initialises* its target (mpz_init_set), so it must be
     * handed raw slots. An mpq_init first would allocate limbs that the
     * re-initialisation then leaks. */
    expr_to_mpz(num, mpq_numref(q));
    expr_to_mpz(den, mpq_denref(q));
    if (mpz_sgn(mpq_denref(q)) == 0) {   /* malformed Rational[n, 0] */
        mpq_clear(q);
        return;
    }
    if (mpq_sgn(q) == 0) {
        s->has_zero = true;
        mpq_clear(q);
        return;
    }
    mpq_canonicalize(q);

    if (mpz_cmp_ui(mpq_denref(q), 1) == 0) {
        long l = mpz_lossy_bits(mpq_numref(q));
        if (l > s->finite_bits) s->finite_bits = l;
        mpq_clear(q);
        return;
    }

    double d = mpq_get_d(q);
    if (isfinite(d) && d != 0.0) {
        mpq_t back;
        mpq_init(back);
        mpq_set_d(back, d);
        int exact = (mpq_equal(back, q) != 0);
        mpq_clear(back);
        if (exact) {                       /* dyadic: the double is the value */
            mpq_clear(q);
            return;
        }
    }
    long mag = (long)mpz_sizeinbase(mpq_numref(q), 2)
             - (long)mpz_sizeinbase(mpq_denref(q), 2);
    if (mag > s->amplify_bits) s->amplify_bits = mag;
    mpq_clear(q);
}

static void scan_exact_leaves(const Expr* e, ExactScan* s) {
    if (!e) return;
    MTH_STACK_CHECK();   /* read-only and recursive: the shared depth guard */
    switch (e->type) {
        case EXPR_INTEGER: {
            if (e->data.integer == 0) { s->has_zero = true; break; }
            long l = i64_lossy_bits(e->data.integer);
            if (l > s->finite_bits) s->finite_bits = l;
            break;
        }
        case EXPR_BIGINT: {
            long l = mpz_lossy_bits(e->data.bigint);
            if (l > s->finite_bits) s->finite_bits = l;
            break;
        }
        case EXPR_REAL:
            /* A machine Real *is* its own exact binary value; there is
             * nothing to recover. Sin[1.*^25] is libm's answer for that
             * double, and that is the correct, Mathematica-matching result. */
            if (e->data.real == 0.0) s->has_zero = true;
            break;
        case EXPR_SYMBOL:
            if (e->data.symbol.name == SYM_Infinity
                || e->data.symbol.name == SYM_ComplexInfinity
                || e->data.symbol.name == SYM_Indeterminate) {
                s->has_infinity = true;
            }
            break;
        case EXPR_FUNCTION: {
            const Expr* head = e->data.function.head;
            /* Hold-forms are returned verbatim; never look inside. */
            if (is_hold_head(head)) return;

            if (head && head->type == EXPR_SYMBOL) {
                const char* h = head->data.symbol.name;
                if (h == SYM_DirectedInfinity) { s->has_infinity = true; return; }
                if (h == SYM_Rational && e->data.function.arg_count == 2
                    && expr_is_integer_like(e->data.function.args[0])
                    && expr_is_integer_like(e->data.function.args[1])) {
                    scan_rational(e->data.function.args[0],
                                  e->data.function.args[1], s);
                    return;
                }
                if (h == SYM_Complex) {
                    /* A structural wrapper, like Rational — descend without
                     * claiming this is a function that amplifies error. */
                    for (size_t i = 0; i < e->data.function.arg_count; ++i)
                        scan_exact_leaves(e->data.function.args[i], s);
                    return;
                }
                /* Log of an exact integer n, |n| >= 2, is well conditioned: a
                 * relative error d in n moves Log[n] by d absolutely, and
                 * |Log[n]| >= Log[2], so n rounded to the working width costs
                 * at most 1.5 ulp of the answer. Asking for n's full mantissa
                 * instead made N[Log[999999!]] (LogGamma[10^6]) take its log
                 * at 18.5 million bits, 19 s for a machine number (issue
                 * #139). A rational is not exempt: Log[x] near x = 1 has
                 * condition 1/|Log[x]|, which its amplify bits must cover.
                 * Nor is a Log inside a sum: the sum may cancel, and
                 * Log[10^1000 + 1] - 1000 Log[10] (~10^-1000) needs the +1,
                 * i.e. the integer's full width, beyond what N's cancellation
                 * retry reaches. Times, Power and function calls around the
                 * Log keep its absolute error, so only Plus disqualifies. */
                if (h == SYM_Log && s->sum_depth == 0
                    && (e->data.function.arg_count == 1
                        || e->data.function.arg_count == 2)) {
                    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
                        const Expr* a = e->data.function.args[i];
                        bool big_int = a->type == EXPR_BIGINT
                            || (a->type == EXPR_INTEGER && a->data.integer != 0
                                && a->data.integer != 1 && a->data.integer != -1);
                        if (!big_int) scan_exact_leaves(a, s);
                    }
                    s->has_call = true;
                    return;
                }
                /* b^n with an exact exponent multiplies the relative error of
                 * b by |n|: (1 + 10^-40)^(10^40) at 98 working bits, where
                 * the base is rounded at 2^-98 and the exponent is 2^133,
                 * came back 6.27 instead of E. Such a power is left
                 * unevaluated only when n is huge, so its size is the
                 * amplification. */
                if (h == SYM_Power && e->data.function.arg_count == 2) {
                    const Expr* n = e->data.function.args[1];
                    long mag = 0;
                    if (expr_is_integer_like(n)) {
                        mpz_t z;
                        expr_to_mpz(n, z);
                        if (mpz_sgn(z) != 0) mag = (long)mpz_sizeinbase(z, 2);
                        mpz_clear(z);
                    } else if (n->type == EXPR_FUNCTION && n->data.function.head->type == EXPR_SYMBOL
                               && n->data.function.head->data.symbol.name == SYM_Rational
                               && n->data.function.arg_count == 2
                               && expr_is_integer_like(n->data.function.args[0])
                               && expr_is_integer_like(n->data.function.args[1])) {
                        mpz_t a, d;
                        expr_to_mpz(n->data.function.args[0], a);
                        expr_to_mpz(n->data.function.args[1], d);
                        if (mpz_sgn(a) != 0)
                            mag = (long)mpz_sizeinbase(a, 2) - (long)mpz_sizeinbase(d, 2);
                        mpz_clear(a);
                        mpz_clear(d);
                    }
                    if (mag > s->power_amplify_bits) s->power_amplify_bits = mag;
                }
            }
            s->has_call = true;
            scan_exact_leaves(head, s);
            bool is_sum = head && head->type == EXPR_SYMBOL
                       && head->data.symbol.name == SYM_Plus;
            if (is_sum) s->sum_depth++;
            for (size_t i = 0; i < e->data.function.arg_count; ++i)
                scan_exact_leaves(e->data.function.args[i], s);
            if (is_sum) s->sum_depth--;
            break;
        }
        default:
#ifdef USE_MPFR
            if (e->type == EXPR_MPFR) {
                if (mpfr_zero_p(e->data.mpfr)) s->has_zero = true;
            }
#endif
            break;
    }
}

/* Decide the working precision. Returns true (and fills *work) when the
 * evaluation must be raised, meaning the caller has to round the result
 * back down afterwards. */
static bool numeric_plan_working_spec(const ExactScan* s, NumericSpec spec,
                                      NumericSpec* work) {
    *work = spec;

    /* A bare number is already correctly rounded by the leaf conversion —
     * there is no function to amplify anything, so leave the fast path
     * untouched. */
    if (!s->has_call) return false;

    /* The precision the caller wants back, which is also the precision the
     * unraised evaluation would run at. */
    const long out_bits = numeric_spec_is_mpfr(spec) && spec.bits > 0
                        ? spec.bits : (long)DBL_MANT_DIG;

    long required = s->finite_bits;
    long amplify = s->amplify_bits;
    if (numeric_spec_is_mpfr(spec) && s->power_amplify_bits > amplify)
        amplify = s->power_amplify_bits;
    if (amplify > 0) {
        long amplified = out_bits + amplify + NUMERIC_GUARD_BITS;
        if (amplified > required) required = amplified;
    }

    /* An explicit N[expr, d] asks for d GOOD digits, and the amount a function
     * loses is invisible to the leaf scan above: it depends on the function's
     * CONDITIONING at the point, not on how the input is spelled. Measured, with
     * an exact rational input so no leaf was lossy and nothing was raised:
     *
     *   N[EllipticK[99999999999999999/10^17], 20]  ->  20.9581794072978496314
     *   true                                           20.958267651569278982883...
     *
     * -- six good digits of twenty, silently, because dK/dm ~ 1/(2(1-m)) ~ 2^56
     * there and the whole evaluation ran at exactly the 67 bits that 20 digits
     * asks for. Zeta at 1 + 10^-20 came back as 2^66 + 1 the same way. So give
     * every arbitrary-precision request the guard, not just the ones whose
     * LEAVES needed raising; `floor_bits` below is the headroom this scan
     * already intended for "cancellation within the expression", and a
     * conditioning loss is that same thing reached from the other side.
     *
     * Machine mode is deliberately excluded: 53 bits is all a double has, there
     * is no larger request to satisfy, and raising it would push every plain
     * N[Sin[0.5]] onto MPFR. The guard is 64 bits, so this fixes a loss of up to
     * ~19 digits and not an unbounded one -- a truly ill-conditioned point still
     * needs the caller to ask for more, exactly as $MaxExtraPrecision bounds the
     * same ladder elsewhere. */
    if (!numeric_spec_is_mpfr(spec) && required <= out_bits) return false;
    if (numeric_spec_is_mpfr(spec) && required <= out_bits
        && s->finite_bits <= 0 && amplify <= 0) {
        required = out_bits + NUMERIC_GUARD_BITS;
    }
    if (required <= out_bits) return false;   /* already precise enough */

    long floor_bits = out_bits + NUMERIC_GUARD_BITS;
    work->bits = required > floor_bits ? required : floor_bits;
    if (spec.mode == NUMERIC_MODE_MACHINE) {
        /* Plain MPFR, not MPFR_CAP: exact leaves must be produced at the
         * full working precision. A machine Real leaf is padded with zeros,
         * which is exactly right — its bit pattern is the value. */
        work->mode = NUMERIC_MODE_MPFR;
    }
    return true;
}

/* True when some EXPR_MPFR node would be changed by rounding to `out`. */
static bool numeric_needs_round(const Expr* e, NumericSpec out) {
    if (!e) return false;
    if (e->type == EXPR_MPFR) {
        if (out.mode == NUMERIC_MODE_MACHINE) return true;
        /* a zero's bits are its accuracy, which rounding to p digits of
         * precision does not touch (see numericalize's EXPR_MPFR branch) */
        if (mpfr_zero_p(e->data.mpfr)) return false;
        return out.bits > 0 && (long)mpfr_get_prec(e->data.mpfr) > out.bits;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (numeric_needs_round(e->data.function.head, out)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        if (numeric_needs_round(e->data.function.args[i], out)) return true;
    }
    return false;
}

/* Round a working-precision result down to what the caller asked for.
 * Rewrites EXPR_MPFR nodes only — structure, symbols and exact numbers pass
 * through, and nothing is re-evaluated. Consumes `e` and returns a value the
 * caller owns. Nodes are rebuilt rather than written through: expr_copy is a
 * refcount bump, so the tree may be shared. */
static Expr* numeric_round_result(Expr* e, NumericSpec out) {
    if (!e || !numeric_needs_round(e, out)) return e;
    if (is_interval(e)) {                   /* endpoints round outward */
        Expr* r = interval_numericalize(e, out);
        expr_free(e);
        return r;
    }

    if (e->type == EXPR_MPFR) {
        Expr* r;
        if (out.mode == NUMERIC_MODE_MACHINE) {
            r = mpfr_to_machine(e->data.mpfr);
        } else {
            r = expr_new_mpfr_bits(out.bits);
            if (r) mpfr_set(r->data.mpfr, e->data.mpfr, MPFR_RNDN);
        }
        if (!r) return e;
        expr_free(e);
        return r;
    }

    const size_t n = e->data.function.arg_count;
    Expr** args = n ? (Expr**)malloc(n * sizeof(Expr*)) : NULL;
    if (n && !args) return e;
    Expr* head = numeric_round_result(expr_copy(e->data.function.head), out);
    for (size_t i = 0; i < n; ++i) {
        args[i] = numeric_round_result(expr_copy(e->data.function.args[i]), out);
    }
    /* A machine complex number has two machine parts: the exact zero part an
     * arbitrary-precision kernel keeps (ArcCosh[x] = I ArcCos[x], |x| < 1)
     * is 0. once the other part is a machine Real, as machine N always gave. */
    if (out.mode == NUMERIC_MODE_MACHINE && n == 2 && head->type == EXPR_SYMBOL
        && head->data.symbol.name == SYM_Complex) {
        for (size_t i = 0; i < 2; ++i) {
            if (args[i]->type == EXPR_INTEGER && args[i]->data.integer == 0
                && args[1 - i]->type == EXPR_REAL) {
                expr_free(args[i]);
                args[i] = expr_new_real(0.0);
            }
        }
    }
    Expr* rebuilt = expr_new_function(head, args, n);
    free(args);
    if (!rebuilt) return e;
    expr_free(e);
    return rebuilt;
}

/* True when some EXPR_REAL in the tree is Inf or NaN. */
static bool expr_has_nonfinite_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return !isfinite(e->data.real);
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        if (expr_has_nonfinite_real(e->data.function.args[i])) return true;
    }
    return false;
}

/* True when some EXPR_REAL in the tree is an exact zero. */
static bool expr_has_zero_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return e->data.real == 0.0;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        if (expr_has_zero_real(e->data.function.args[i])) return true;
    }
    return false;
}

/* True when the tree carries an Overflow[] or Indeterminate. The evaluator's
 * inf/nan net converts a leaked machine overflow into one of these *during* the
 * machine-mode inner evaluation, so N[]'s own MPFR retry (which used to detect
 * the raw Inf/NaN) must recognise them as the same degeneracy signal. */
static bool expr_has_overflow_or_indeterminate(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Indeterminate;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Overflow) return true;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        if (expr_has_overflow_or_indeterminate(e->data.function.args[i])) return true;
    }
    return false;
}

/* True when the tree carries an Underflow[] (bare, or signed as -Underflow[]). */
static bool expr_has_underflow(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (numeric_is_underflow_expr(e)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        if (expr_has_underflow(e->data.function.args[i])) return true;
    }
    return false;
}

/* True when some MPFR leaf is finite and nonzero yet its magnitude is outside
 * the machine-double range — a value only an extended-exponent (promoted)
 * representation can hold (Exp[1000.] -> 1.97*10^434, Exp[-1000.] -> 1.9*10^-434).
 * This distinguishes a promoted overflow/underflow, which a machine-mode N[]
 * should recompute from the exact form for full accuracy, from an ordinary
 * in-range MPFR result (which it should leave alone). */
static bool expr_has_extended_range_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_MPFR) {
        if (mpfr_zero_p(e->data.mpfr) || mpfr_nan_p(e->data.mpfr) || mpfr_inf_p(e->data.mpfr))
            return false;
        double d = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        return !isfinite(d) || d == 0.0;   /* overflowed or underflowed a double */
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        if (expr_has_extended_range_real(e->data.function.args[i])) return true;
    return false;
}
#endif  /* USE_MPFR */

/* ------------------------------------------------------------------------
 *  inf / nan never escape a numeric result
 *
 *  A raw IEEE infinity or NaN is an artifact of the C math library, not a
 *  Mathilda value: Exp[800.] overflowing a double must never surface as
 *  `inf.0`, nor Binomial[2000., 1000.] as `nan`. The evaluator routes every
 *  NumericFunction result through numeric_sanitize_nonfinite() as a
 *  last-resort backstop, rewriting a leaked non-finite machine real into a
 *  genuine construct:
 *      +Inf -> Overflow[]      -Inf -> -Overflow[]      NaN -> Indeterminate
 *  The representable-overflow cases (Exp[800.] -> 2.7*10^347, ...) are promoted
 *  to an extended-exponent MPFR real upstream in each head's machine-real path,
 *  so this net only fires for magnitudes past even MPFR's exponent range, where
 *  Overflow[] is the correct answer (as it is in Mathematica). Always compiled:
 *  the "no inf/nan" invariant must hold with or without MPFR.
 * ---------------------------------------------------------------------- */

static Expr* make_overflow_expr(void) {
    return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
}

/* Cheap top-level test used to gate the rewrite: is `e` a machine real, or a
 * Complex of machine reals, carrying an Inf or NaN? The common finite path
 * pays only this type check. */
/* A single leaf carrying an Inf or NaN (machine or MPFR). */
static bool leaf_is_nonfinite(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return !isfinite(e->data.real);
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_nan_p(e->data.mpfr) || mpfr_inf_p(e->data.mpfr);
#endif
    return false;
}

bool numeric_result_has_nonfinite(const Expr* e) {
    if (!e) return false;
    if (leaf_is_nonfinite(e)) return true;
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        if (leaf_is_nonfinite(re) || leaf_is_nonfinite(im)) return true;
    }
    return false;
}

/* NaN? / (positive) Inf? for a single machine-or-MPFR leaf. */
static bool leaf_is_nan(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return isnan(e->data.real);
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_nan_p(e->data.mpfr) != 0;
#endif
    return false;
}
static bool leaf_is_neg_inf(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return isinf(e->data.real) && e->data.real < 0.0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_inf_p(e->data.mpfr) && mpfr_sgn(e->data.mpfr) < 0;
#endif
    return false;
}

/* Rewrite a leaked non-finite machine real into a Mathilda construct. Takes
 * ownership of `e` and returns the replacement (freeing `e`), or `e` unchanged
 * when it holds nothing non-finite — so it is safe to call unconditionally,
 * though the evaluator gates it on numeric_result_has_nonfinite() to keep the
 * hot path free. */
/* Build the construct a non-finite leaf collapses to. `nan` wins over sign. */
static Expr* nonfinite_construct(bool nan, bool neg) {
    if (nan) return expr_new_symbol(SYM_Indeterminate);
    /* Overflow[] is announced like Underflow[] (General::unfl), through the
     * funnel, so Check[] sees it: an MPFR overflow returned a silent Overflow[]
     * and Check[..., "fired"] could not tell (found by PARANOIA). */
    /* gated: an internal numeric probe (NIntegrate's sampling, the zero
     * tester) runs with the arithmetic warnings muted, and its overflow must
     * stay invisible to Check[] as well as silent (CLAUDE.md, message funnel) */
    /* An MPFR-promotion probe (promote_machine_call_impl) re-evaluates the
     * call at two precisions and decides the outcome itself: an overflow seen
     * inside it is announced once, by the result the probe hands back (one
     * Exp[10.^10] printed General::ovfl five times). Underflow defers the
     * same way. */
#ifdef USE_MPFR
    const bool deferred = numeric_unfl_deferred();
#else
    const bool deferred = false;
#endif
    mth_message_gated(g_arith_warnings_muted || deferred, "General", "ovfl",
                      "Overflow occurred in computation.");
    if (neg) {
        Expr* a[2] = { expr_new_integer(-1), make_overflow_expr() };
        /* -Overflow[]; Overflow[] has no sign, so Times absorbs the -1 and
         * this evaluates to Overflow[] (numeric_overflow_times below) */
        return expr_new_function(expr_new_symbol(SYM_Times), a, 2);
    }
    return make_overflow_expr();
}

Expr* numeric_sanitize_nonfinite(Expr* e) {
    if (!e) return e;
    if (leaf_is_nonfinite(e)) {
        Expr* r = nonfinite_construct(leaf_is_nan(e), leaf_is_neg_inf(e));
        expr_free(e);
        return r;
    }
    Expr *re, *im;
    if (is_complex(e, &re, &im)) {
        if (leaf_is_nonfinite(re) || leaf_is_nonfinite(im)) {
            /* A complex overflow has no meaningful sign; NaN anywhere -> Indeterminate. */
            Expr* r = nonfinite_construct(leaf_is_nan(re) || leaf_is_nan(im), false);
            expr_free(e);
            return r;
        }
    }
    return e;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------------
 *  L2: promote a degenerate machine-real call to an extended-exponent real
 *
 *  Every head with a machine-real fast path also has an MPFR path (N[f[exact]]
 *  promotes). When the machine path yields a degenerate double — Inf/NaN from
 *  overflow, or 0 from underflow — the fix is to recompute the SAME call with
 *  its machine-real arguments promoted to MPFR (whose exponent range is
 *  effectively unbounded) and present the result at machine precision. This is
 *  the single mechanism behind Gamma[256.] -> 3.35*10^504, Exp[800.], Sinh,
 *  Binomial, BernoulliB, ... : each head calls numeric_promote_machine_call()
 *  from its own (cold) degeneracy branch, where the arguments are still live.
 * ---------------------------------------------------------------------- */

/* Promote a machine-real leaf (EXPR_REAL, or a Complex of them) to an MPFR at
 * `bits`; copy any other atom unchanged. Sets *saw when a machine real was
 * actually promoted, so a call with nothing to promote can bail cheaply. */
static Expr* promote_leaf_to_mpfr(const Expr* e, mpfr_prec_t bits, bool* saw) {
    if (!e) return NULL;
    if (e->type == EXPR_REAL) {
        *saw = true;
        Expr* m = expr_new_mpfr_bits(bits);
        mpfr_set_d(m->data.mpfr, e->data.real, MPFR_RNDN);
        return m;
    }
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im) &&
        (re->type == EXPR_REAL || im->type == EXPR_REAL)) {
        return make_complex(promote_leaf_to_mpfr(re, bits, saw),
                            promote_leaf_to_mpfr(im, bits, saw));
    }
    /* Recurse into function arguments so machine reals inside List parameters
     * are promoted too (HypergeometricPFQ[{1.}, {2.}, 900.] -> all-MPFR). The
     * call is a numeric computation, so every real leaf is fair game. */
    if (e->type == EXPR_FUNCTION) {
        size_t n = e->data.function.arg_count;
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; ++i)
            a[i] = promote_leaf_to_mpfr(e->data.function.args[i], bits, saw);
        Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
        free(a);
        return out;
    }
    return expr_copy((Expr*)e);
}

/* Classify a numeric leaf: finite? and, when finite, a (signed) zero?
 * A symbolic / non-numeric result is reported as not finite. */
static bool numeric_leaf_is_finite(const Expr* e, bool* is_zero) {
    *is_zero = false;
    if (!e) return false;
    if (e->type == EXPR_REAL) { *is_zero = (e->data.real == 0.0); return isfinite(e->data.real); }
    if (e->type == EXPR_MPFR) {
        if (mpfr_nan_p(e->data.mpfr) || mpfr_inf_p(e->data.mpfr)) return false;
        *is_zero = (mpfr_zero_p(e->data.mpfr) != 0);
        return true;
    }
    if (e->type == EXPR_INTEGER) { *is_zero = (e->data.integer == 0); return true; }
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        bool zr, zi;
        bool fr = numeric_leaf_is_finite(re, &zr);
        bool fi = numeric_leaf_is_finite(im, &zi);
        *is_zero = zr && zi;
        return fr && fi;
    }
    return false;
}

/* Round an MPFR result (or the parts of a Complex) down to a machine 53-bit
 * mantissa in place: a value computed at a higher working precision is then
 * presented as a machine number (Precision ~ 15.95), matching N[f[exact]]. The
 * exponent is untouched, so an overflowing magnitude survives the round. */
static void round_leaf_to_machine(Expr* e) {
    if (!e) return;
    if (e->type == EXPR_MPFR) { mpfr_prec_round(e->data.mpfr, 53, MPFR_RNDN); return; }
    Expr *re, *im;
    if (is_complex(e, &re, &im)) { round_leaf_to_machine(re); round_leaf_to_machine(im); }
}

/* If a promoted pure-real MPFR value sits inside the normal machine-double range
 * (Binomial[1000., 500.] -> 2.7*10^299, whose tgamma ratio only overflowed as an
 * intermediate), hand it back as a machine Real so MachineNumberQ agrees with
 * Mathematica. A magnitude past DBL_MAX (Gamma[256.]) stays MPFR; one below
 * DBL_MIN (Exp[-800.] -> 3.7*10^-348) stays MPFR too, since a double would
 * re-underflow it to zero. Complex results are left as MPFR. */
static Expr* demote_to_machine_if_fits(Expr* r) {
    if (r && r->type == EXPR_MPFR && !mpfr_zero_p(r->data.mpfr)) {
        double d = mpfr_get_d(r->data.mpfr, MPFR_RNDN);
        /* normal double only (exact for a 53-bit source): the comment above
         * promised a sub-DBL_MIN value stays MPFR, but a subnormal passed the
         * old `d != 0.0` test and was demoted with its bits truncated. */
        if (isfinite(d) && d != 0.0 && !numeric_machine_subnormal(d)) {
            expr_free(r);
            return expr_new_real(d);
        }
    }
    return r;
}

/* Public: lower a (consumed) MPFR or Complex[MPFR|Real, MPFR|Real] value to
 * machine Reals when every part fits a normal double (a part that is exactly
 * zero is fine); otherwise return it unchanged -- the extended-exponent
 * convention for a machine call whose value lies outside the double range.
 * For heads that compute a machine-precision call through arb (53-bit MPFR
 * out). */
Expr* numeric_lower_mpfr_to_machine(Expr* r) {
    if (!r) return r;
    Expr *re, *im;
    bool cx = is_complex(r, &re, &im);
    if (!cx) { re = r; im = NULL; }
    Expr* parts[2] = { re, im };
    double d[2] = { 0.0, 0.0 };
    for (int i = 0; i < 2; i++) {
        Expr* p = parts[i];
        if (!p) continue;
        if (p->type == EXPR_REAL) { d[i] = p->data.real; continue; }
        if (p->type == EXPR_INTEGER && p->data.integer == 0) continue;
        if (p->type != EXPR_MPFR) return r;
        if (mpfr_zero_p(p->data.mpfr)) continue;
        d[i] = mpfr_get_d(p->data.mpfr, MPFR_RNDN);
        if (!isfinite(d[i]) || fabs(d[i]) < DBL_MIN) return r;
    }
    expr_free(r);
    if (!cx) return expr_new_real(d[0]);
    return make_complex(expr_new_real(d[0]), expr_new_real(d[1]));
}

/* E1 (numeric-tower review, decided 2026-11-17): a value at machine precision
 * -- a 53-bit MPFR, or a Complex whose MPFR parts are all 53-bit -- is a
 * machine number whenever it fits one. The boundary policy promotes an
 * out-of-range machine result to such a value (1.*^308 10. is 1.*10^309); once
 * the computation brings it back into [DBL_MIN, DBL_MAX] it is a double again,
 * so MachineNumberQ[(1.*^308 10.)/1.*^10] is True. Consumes r. */

static bool mpfr_part_is_machine_width(const Expr* p) {
    return p->type == EXPR_REAL || (p->type == EXPR_INTEGER && p->data.integer == 0) ||
           (p->type == EXPR_MPFR && mpfr_get_prec(p->data.mpfr) == 53);
}

Expr* numeric_demote_machine_precision(Expr* r) {
    if (!r) return r;
    if (r->type == EXPR_MPFR) {
        if (mpfr_get_prec(r->data.mpfr) != 53) return r;
        return numeric_lower_mpfr_to_machine(r);
    }
    Expr *re, *im;
    if (r->type != EXPR_FUNCTION || !is_complex(r, &re, &im)) return r;
    if (re->type != EXPR_MPFR && im->type != EXPR_MPFR) return r;
    if (!mpfr_part_is_machine_width(re) || !mpfr_part_is_machine_width(im)) return r;
    return numeric_lower_mpfr_to_machine(r);
}

/* E13 (issue #304): an arbitrary-precision argument below machine precision --
 * an MPFR narrower than 53 bits, 2.0`10 -- keeps its precision through a
 * numeric head, as it does through Sin or Gamma. Many special-function paths
 * clamp their working precision to 53 bits (the arb bridge's hc_gov_bits, the
 * series governors), so their answer came back as a 53-bit value that E1 then
 * demoted to a machine double: Precision[Hypergeometric2F1[1, 1, 2, 0.5`10]]
 * was MachinePrecision, as for about 85 heads (Bessel*, Zeta, Elliptic*,
 * Jacobi*, ...). Rather than retune each governor, the evaluator's net rounds
 * such a machine-precision result to the argument's width: the value was
 * computed with at least as many bits as it now carries.
 *
 * numeric_call_submachine_width returns that width -- the narrowest MPFR
 * width among the call's arguments (Complex parts and the elements of a List
 * argument included) when it is below 53 -- or 0: no such argument, or a machine Real among them (machine
 * contagion: 1.5 + 2.0`10 is a machine number, so the result stays machine).
 * It stops at the first machine Real, so a machine call pays one type test. */
static long submachine_leaf(const Expr* e, long w) {
    if (e->type == EXPR_REAL) return -1;
    if (e->type == EXPR_MPFR) {
        long b = (long)mpfr_get_prec(e->data.mpfr);
        return (b < 53 && (w == 0 || b < w)) ? b : w;
    }
    return w;
}

/* One argument: a number, a Complex of numbers, or -- one level only -- a
 * List of those (HypergeometricPFQ's and MeijerG's parameter lists, where a
 * machine 2. must still make the call machine precision). -1 on a machine
 * Real, else the running narrowest sub-53-bit width. */
static long submachine_arg(const Expr* a, long w, int depth) {
    if (a->type != EXPR_FUNCTION) return submachine_leaf(a, w);
    Expr *re, *im;
    if (is_complex((Expr*)a, &re, &im)) {
        if ((w = submachine_leaf(re, w)) < 0) return -1;
        return submachine_leaf(im, w);
    }
    if (depth == 0 && a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            if ((w = submachine_arg(a->data.function.args[i], w, 1)) < 0) return -1;
    }
    return w;
}

long numeric_call_submachine_width(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return 0;
    long w = 0;
    for (size_t i = 0; i < call->data.function.arg_count; i++)
        if ((w = submachine_arg(call->data.function.args[i], w, 0)) < 0) return 0;
    return w;
}

/* One machine-precision part (a double or a 53-bit MPFR) as a w-bit MPFR;
 * NULL for any other part, which leaves the result alone. */
static Expr* part_to_width(const Expr* p, long w) {
    Expr* r;
    if (p->type == EXPR_REAL) {
        if (!isfinite(p->data.real)) return NULL;
        r = expr_new_mpfr_bits((mpfr_prec_t)w);
        mpfr_set_d(r->data.mpfr, p->data.real, MPFR_RNDN);
        return r;
    }
    if (p->type == EXPR_MPFR && mpfr_get_prec(p->data.mpfr) == 53) {
        r = expr_new_mpfr_bits((mpfr_prec_t)w);
        mpfr_set(r->data.mpfr, p->data.mpfr, MPFR_RNDN);
        return r;
    }
    return NULL;
}

Expr* numeric_raise_to_submachine_width(Expr* r, long w) {
    if (!r || w <= 0) return r;
    if (r->type == EXPR_REAL || r->type == EXPR_MPFR) {
        Expr* n = part_to_width(r, w);
        if (!n) return r;
        expr_free(r);
        return n;
    }
    Expr *re, *im;
    if (r->type != EXPR_FUNCTION || !is_complex(r, &re, &im)) return r;
    if (re->type != EXPR_REAL && re->type != EXPR_MPFR) return r;
    if (im->type != EXPR_REAL && im->type != EXPR_MPFR) return r;
    Expr* nre = part_to_width(re, w);
    Expr* nim = nre ? part_to_width(im, w) : NULL;
    if (!nim) { if (nre) expr_free(nre); return r; }
    expr_free(r);
    return make_complex(nre, nim);
}

/* D5 (numeric-tower review, decided 2026-11-17): a result that is zero only
 * because MPFR's exponent range ran out underneath it is Underflow[] (signed
 * like the zero: -Underflow[]), with General::unfl, mirroring Overflow[] past
 * the top of the range. The caller has seen MPFR's underflow flag raised by
 * this call; a zero is a machine 0., an MPFR zero, or a Complex of zeros.
 * Anything else is returned unchanged. Consumes r. */
static bool leaf_is_zero_value(const Expr* e, int* neg) {
    if (e->type == EXPR_REAL) { *neg = signbit(e->data.real) != 0; return e->data.real == 0.0; }
    if (e->type == EXPR_MPFR) { *neg = mpfr_signbit(e->data.mpfr) != 0; return mpfr_zero_p(e->data.mpfr) != 0; }
    if (e->type == EXPR_INTEGER) { *neg = 0; return e->data.integer == 0; }
    return false;
}

Expr* numeric_underflow_if_zero(Expr* r) {
    if (!r) return r;
    int neg = 0, n2 = 0;
    bool zero = false;
    Expr *re, *im;
    if (r->type == EXPR_REAL || r->type == EXPR_MPFR) zero = leaf_is_zero_value(r, &neg) && r->type != EXPR_INTEGER;
    else if (r->type == EXPR_FUNCTION && is_complex(r, &re, &im) &&
             (re->type != EXPR_INTEGER || im->type != EXPR_INTEGER)) {
        zero = leaf_is_zero_value(re, &neg) && leaf_is_zero_value(im, &n2);
        neg = 0;                                   /* a complex zero has no sign */
    }
    if (!zero) return r;
    expr_free(r);
    /* gated like General::ovfl above: an internal numeric probe (a
     * FindMinimum / NMinimize trial point, NIntegrate's sampling) runs with
     * the arithmetic warnings muted, and its underflow is sampling noise --
     * Exp[b x] at a trial b = -600 printed General::unfl three times */
    mth_message_gated(g_arith_warnings_muted, "General", "unfl",
                      "Underflow occurred in computation.");
    Expr* u = expr_new_function(expr_new_symbol(SYM_Underflow), NULL, 0);
    if (!neg) return u;
    Expr* a[2] = { expr_new_integer(-1), u };
    return expr_new_function(expr_new_symbol(SYM_Times), a, 2);
}

#endif /* USE_MPFR -- the Underflow[] rules below are built in every build */

/* > 0 while a boundary probe (numeric_promote_machine_call, MPFR builds only)
 * evaluates: the evaluator then leaves an underflow to the probe
 * (numeric_unfl_deferred).  Defined in every build, as numeric_init registers
 * it as a TimeConstrained unwind counter; without MPFR it stays 0 and
 * numeric_unfl_deferred is the stub below. */
int g_numeric_unfl_defer = 0;

/* ---- Underflow[] in arithmetic (numeric-tower review, D5 follow-up) -------
 *
 * Underflow[] stands for a nonzero magnitude below MPFR's exponent range. D5
 * (v0.6604) made MPFR underflow produce it, mirroring Overflow[], but gave it no
 * arithmetic, so it lingered as a symbol: Exp[-10^10.] 3. was 3. Underflow[],
 * Underflow[] Underflow[] was Underflow[]^2, Underflow[] Overflow[] was
 * Overflow[]. The rules are the reference's (checked against it, 2026-11-19):
 *   Times  a machine (real / complex) factor makes the product that machine
 *          zero (3. Underflow[] = 0.); an exact or arbitrary-precision real
 *          factor leaves it Underflow[] (MPFR has the range to hold it), its
 *          sign kept as D5 decided (-3 Underflow[] = -Underflow[]); an exact 0
 *          gives 0; Underflow[]^k collapses to Underflow[]; with Overflow[] it
 *          is Indeterminate.
 *   Plus   an inexact numeric term absorbs it (1. + Underflow[] = 1.); with
 *          exact terms it stays (1 + Underflow[]); Underflow[] terms collapse.
 *   Power  Underflow[]^(exact > 0) = Underflow[], ^(exact < 0) = Overflow[],
 *          Overflow[]^(exact > 0) = Overflow[], ^(exact < 0) = Underflow[]; a machine exponent > 0 gives
 *          0. (Underflow[]^0.5), < 0 gives Overflow[].
 *   N      N[Underflow[]] is 0. (numericalize_rec).
 * Each hook returns NULL when the rule does not apply or the expression is
 * already in its reduced form, so the evaluator never cycles. */
static bool uf_head0(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 0
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}
bool numeric_is_underflow_expr(const Expr* e) { return uf_head0(e, SYM_Underflow); }
bool numeric_is_range_surrogate(const Expr* e) {
    return uf_head0(e, SYM_Underflow) || uf_head0(e, SYM_Overflow);
}
static bool uf_is_neg_underflow(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Times
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer == -1
        && uf_head0(e->data.function.args[1], SYM_Underflow);
}
static Expr* uf_new(void) { return expr_new_function(expr_new_symbol(SYM_Underflow), NULL, 0); }
static Expr* uf_signed(bool neg) {
    Expr* u = uf_new();
    if (!neg) return u;
    Expr* a[2] = { expr_new_integer(-1), u };
    return expr_new_function(expr_new_symbol(SYM_Times), a, 2);
}
/* A machine number: a Real, or a Complex with a Real part. */
static bool uf_machine_number(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
    Expr *re, *im;
    return is_complex((Expr*)e, &re, &im) && (re->type == EXPR_REAL || im->type == EXPR_REAL);
}
/* An inexact number of any kind (machine, MPFR, or a Complex of either). */
static bool uf_inexact_number(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    Expr *re, *im;
    if (!is_complex((Expr*)e, &re, &im)) return false;
    return re->type == EXPR_REAL || im->type == EXPR_REAL
#ifdef USE_MPFR
        || re->type == EXPR_MPFR || im->type == EXPR_MPFR
#endif
        ;
}
/* An exact or MPFR REAL number; *sign = -1, 0, +1. */
static bool uf_real_number_sign(const Expr* e, int* sign) {
    if (expr_is_integer_like((Expr*)e) || is_rational_like(e)) {
        *sign = expr_numeric_sign((Expr*)e); return true;
    }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR && mpfr_number_p(e->data.mpfr)) {
        *sign = mpfr_sgn(e->data.mpfr); return true;
    }
#endif
    return false;
}

Expr* numeric_underflow_times(const Expr* res) {
    size_t n = res->data.function.arg_count;
    size_t nu = 0;
    for (size_t i = 0; i < n; i++) if (uf_head0(res->data.function.args[i], SYM_Underflow)) nu++;
    if (nu == 0) return NULL;
    bool has_o = false, has_machine = false, exact_zero = false, neg = false;
    size_t nnum = 0; bool num_is_m1 = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = res->data.function.args[i];
        int sg;
        if (uf_head0(a, SYM_Overflow)) has_o = true;
        else if (uf_machine_number(a)) has_machine = true;
        else if (uf_real_number_sign(a, &sg)) {
            if (sg == 0) exact_zero = true;
            if (sg < 0) neg = !neg;
            nnum++;
            num_is_m1 = a->type == EXPR_INTEGER && a->data.integer == -1;
        }
    }
    if (has_o) return expr_new_symbol(SYM_Indeterminate);
    if (exact_zero) return expr_new_integer(0);
    Expr** out = malloc(sizeof(Expr*) * (n + 1));
    size_t k = 0;
    if (has_machine) {
        /* the product is that machine zero: 0. times the remaining factors */
        for (size_t i = 0; i < n; i++)
            if (!uf_head0(res->data.function.args[i], SYM_Underflow))
                out[k++] = expr_copy(res->data.function.args[i]);
        out[k++] = expr_new_real(0.0);
    } else {
        /* reduced form: one Underflow[], at most a single exact -1 */
        if (nu == 1 && (nnum == 0 || (nnum == 1 && num_is_m1))) { free(out); return NULL; }
        int sg;
        if (neg) out[k++] = expr_new_integer(-1);
        for (size_t i = 0; i < n; i++) {
            const Expr* a = res->data.function.args[i];
            if (uf_head0(a, SYM_Underflow) || uf_real_number_sign(a, &sg)) continue;
            out[k++] = expr_copy((Expr*)a);
        }
        out[k++] = uf_new();
    }
    Expr* r = (k == 1) ? out[0] : expr_new_function(expr_new_symbol(SYM_Times), out, k);
    free(out);
    return r;
}

Expr* numeric_underflow_plus(const Expr* res) {
    size_t n = res->data.function.arg_count;
    size_t nu = 0; bool any_pos = false, inexact = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = res->data.function.args[i];
        if (uf_head0(a, SYM_Underflow)) { nu++; any_pos = true; }
        else if (uf_is_neg_underflow(a)) nu++;
        else if (uf_inexact_number(a)) inexact = true;
    }
    if (nu == 0 || (nu == 1 && !inexact)) return NULL;
    Expr** out = malloc(sizeof(Expr*) * (n + 1));
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = res->data.function.args[i];
        if (uf_head0(a, SYM_Underflow) || uf_is_neg_underflow(a)) continue;
        out[k++] = expr_copy((Expr*)a);
    }
    if (!inexact) out[k++] = uf_signed(!any_pos);   /* the collapsed term */
    Expr* r = (k == 1) ? out[0] : expr_new_function(expr_new_symbol(SYM_Plus), out, k);
    free(out);
    return r;
}

Expr* numeric_underflow_power(const Expr* b, const Expr* e) {
    bool bu = uf_head0(b, SYM_Underflow), bo = uf_head0(b, SYM_Overflow);
    if (!bu && !bo) return NULL;
    int sg;
    if (uf_real_number_sign(e, &sg)) {
        if (sg == 0) return NULL;                 /* x^0: the ordinary rules */
        if (sg > 0) return bu ? uf_new() : make_overflow_expr();
        return bu ? make_overflow_expr() : uf_new();
    }
    /* A machine exponent: Underflow[]^0.5 is the machine 0., Underflow[]^-0.5
     * is Overflow[]; Overflow[]^0.5 is Overflow[] and Overflow[]^-0.5 the
     * machine 0. (the reciprocal of a magnitude past the range, at machine
     * precision; the reference's Overflow[] there is not the reciprocal). */
    if (e->type == EXPR_REAL && e->data.real != 0.0) {
        if (bu) return e->data.real > 0.0 ? expr_new_real(0.0) : make_overflow_expr();
        return e->data.real < 0.0 ? expr_new_real(0.0) : make_overflow_expr();
    }
    return NULL;
}

/* b^(+-Underflow[]) for an exact positive real b != 1 (E included):
 * 1 + Underflow[] when Log[b] > 0, 1 - Underflow[] when Log[b] < 0, the sign
 * flipped for -Underflow[]. The exponent's magnitude is below the least
 * positive number, so b^u - 1 ~ u Log[b] is too: E^Underflow[] is
 * 1 + Underflow[], as in the reference. A machine b gives the machine 1.
 * b^Overflow[] stays: Overflow[] has no sign, so it is past the range or
 * below it. NULL when the rule does not apply. */
Expr* numeric_power_underflow_exponent(const Expr* b, const Expr* e) {
    int es;
    if (uf_head0(e, SYM_Underflow)) es = 1;
    else if (uf_is_neg_underflow(e)) es = -1;
    else return NULL;
    if (b->type == EXPR_REAL) {
        if (!(b->data.real > 0.0) || !isfinite(b->data.real)) return NULL;
        return expr_new_real(1.0);
    }
    int bs;
    if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E) bs = 1;
    else if (expr_is_integer_like((Expr*)b) || is_rational_like(b)) {
        if (expr_numeric_sign((Expr*)b) <= 0) return NULL;
        mpq_t q; mpq_init(q);
        if (expr_is_integer_like((Expr*)b)) {
            mpz_t z; expr_to_mpz((Expr*)b, z); mpq_set_z(q, z); mpz_clear(z);
        } else {
            mpz_t n, d;
            expr_to_mpz(b->data.function.args[0], n);
            expr_to_mpz(b->data.function.args[1], d);
            mpq_set_num(q, n); mpq_set_den(q, d); mpq_canonicalize(q);
            mpz_clears(n, d, NULL);
        }
        int c = mpq_cmp_ui(q, 1, 1);
        mpq_clear(q);
        if (c == 0) return NULL;                     /* 1^u: the ordinary 1 */
        bs = c > 0 ? 1 : -1;
    } else return NULL;
    Expr* a[2] = { expr_new_integer(1), uf_signed(bs * es < 0) };
    return expr_new_function(expr_new_symbol(SYM_Plus), a, 2);
}

/* ---- Overflow[] in Times and Plus ---------------------------------------
 *
 * Overflow[] stands for a nonzero magnitude past MPFR's exponent range, with
 * no sign. Until this rule it absorbed EVERY factor and term, symbols
 * included: Overflow[] x was Overflow[], Overflow[] + x was Overflow[], and
 * Overflow[] 0 was Overflow[] where the product is the exact 0. The rules are
 * the reference's (checked against it, 2026-11-19):
 *   Times  a numeric factor (NumericQ: a number, Pi, Sin[2], I) is absorbed;
 *          a non-numeric one stays (Overflow[] x, Overflow[] Sin[x]); an exact
 *          0 gives 0; a machine 0. is absorbed like any number; Overflow[]^k
 *          collapses; an infinity or Indeterminate wins (Overflow[] Infinity
 *          is Infinity); with Underflow[] it is Indeterminate (the Underflow[]
 *          rule above, which runs first).
 *   Plus   a numeric term (or Underflow[]) is absorbed; a non-numeric one
 *          stays (Overflow[] + x); an infinity wins (Overflow[] + Infinity is
 *          Infinity); Overflow[] terms collapse (Overflow[] - Overflow[] is
 *          Overflow[], since -Overflow[] is Overflow[]).
 * Each hook returns NULL when the expression is already reduced (one
 * Overflow[] among non-numeric operands only), so the evaluator never
 * cycles; Times and Plus then treat Overflow[] as an ordinary operand. */
enum { OF_OVER, OF_UNDER, OF_INF, OF_ZERO, OF_NUM, OF_OTHER };
static int of_class(const Expr* a) {
    if (uf_head0(a, SYM_Overflow)) return OF_OVER;
    if (uf_head0(a, SYM_Underflow) || uf_is_neg_underflow(a)) return OF_UNDER;
    if (a->type == EXPR_SYMBOL &&
        (a->data.symbol.name == SYM_Indeterminate || a->data.symbol.name == SYM_ComplexInfinity
         || a->data.symbol.name == SYM_Infinity))
        return OF_INF;
    if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_DirectedInfinity)
        return OF_INF;
    if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_Times)   /* -Infinity */
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            if (of_class(a->data.function.args[i]) == OF_INF) return OF_INF;
    if (a->type == EXPR_INTEGER && a->data.integer == 0) return OF_ZERO;
    if (uf_inexact_number(a) || expr_is_numeric_quantity(a)) return OF_NUM;
    return OF_OTHER;
}

/* res's arguments of the classes in `keep` (a bit mask over 1 << OF_*), then
 * one Overflow[] when `with_o`, under `head`; a single survivor unwrapped. */
static Expr* of_rebuild(const Expr* res, unsigned keep, bool with_o, const char* head) {
    size_t n = res->data.function.arg_count, k = 0;
    Expr** out = malloc(sizeof(Expr*) * (n + 1));
    for (size_t i = 0; i < n; i++) {
        const Expr* a = res->data.function.args[i];
        if (keep & (1u << of_class(a))) out[k++] = expr_copy((Expr*)a);
    }
    if (with_o) out[k++] = make_overflow_expr();
    Expr* r = (k == 1) ? out[0] : expr_new_function(expr_new_symbol(head), out, k);
    free(out);
    return r;
}

/* Is any operand Overflow[] itself (the only thing of_class calls OF_OVER)?
 * The hooks below do nothing without one, and of_class's numeric test walks
 * each whole operand: run on every Plus, it made each evaluation of a 1e5-term
 * sum of squares cost a full tree walk (most of FindMinimum's time on one). */
static bool of_any_overflow(const Expr* res) {
    for (size_t i = 0; i < res->data.function.arg_count; i++)
        if (uf_head0(res->data.function.args[i], SYM_Overflow)) return true;
    return false;
}

Expr* numeric_overflow_times(const Expr* res) {
    if (!of_any_overflow(res)) return NULL;
    size_t n = res->data.function.arg_count, cnt[OF_OTHER + 1] = {0};
    for (size_t i = 0; i < n; i++) cnt[of_class(res->data.function.args[i])]++;
    if (cnt[OF_OVER] == 0 || cnt[OF_UNDER] > 0) return NULL;   /* Underflow[]: its rule */
    if (cnt[OF_INF] > 0)                       /* the infinity decides */
        return of_rebuild(res, ~(1u << OF_OVER), false, SYM_Times);
    if (cnt[OF_ZERO] > 0) return expr_new_integer(0);
    if (cnt[OF_OVER] == 1 && cnt[OF_NUM] == 0) return NULL;    /* reduced */
    return of_rebuild(res, 1u << OF_OTHER, true, SYM_Times);
}

Expr* numeric_overflow_plus(const Expr* res) {
    if (!of_any_overflow(res)) return NULL;
    size_t n = res->data.function.arg_count, cnt[OF_OTHER + 1] = {0};
    for (size_t i = 0; i < n; i++) cnt[of_class(res->data.function.args[i])]++;
    if (cnt[OF_OVER] == 0) return NULL;
    if (cnt[OF_INF] > 0)
        return of_rebuild(res, ~((1u << OF_OVER) | (1u << OF_UNDER)), false, SYM_Plus);
    if (cnt[OF_OVER] == 1 && cnt[OF_NUM] == 0 && cnt[OF_ZERO] == 0 && cnt[OF_UNDER] == 0)
        return NULL;                                           /* reduced */
    return of_rebuild(res, 1u << OF_OTHER, true, SYM_Plus);
}

#ifdef USE_MPFR   /* reopened: the MPFR promotion of a machine call */
bool numeric_unfl_deferred(void) { return g_numeric_unfl_defer > 0; }
static Expr* promote_machine_call_impl(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    size_t n = call->data.function.arg_count;
    if (n == 0) return NULL;

    /* Machine precision first (so the output matches N[f[exact]]'s ~15.95
     * digits); a high-precision retry only if that underflowed to zero — some
     * MPFR kernels (BesselK) drop the exponent at 53 bits though the value is
     * representable. Rounding the retry back to 53 bits keeps machine output. */
    const mpfr_prec_t passes[2] = { 53, (mpfr_prec_t)(53 + NUMERIC_GUARD_BITS + 64) };
    for (int p = 0; p < 2; ++p) {
        mpfr_prec_t bits = passes[p];
        bool saw = false;
        Expr** args = (Expr**)malloc(n * sizeof(Expr*));
        if (!args) return NULL;
        for (size_t i = 0; i < n; ++i)
            args[i] = promote_leaf_to_mpfr(call->data.function.args[i], bits, &saw);
        if (!saw) {                       /* no machine real to promote */
            for (size_t i = 0; i < n; ++i) expr_free(args[i]);
            free(args);
            return NULL;
        }
        Expr* promoted = expr_new_function(expr_copy(call->data.function.head), args, n);
        free(args);
        /* D5: this probe decides an underflow itself (one message, from the
         * final pass): the nested call leaves MPFR's flag raised for it. */
        const bool unfl_outer = mpfr_underflow_p() != 0;
        if (unfl_outer) mpfr_clear_underflow();
        g_numeric_unfl_defer++;
        Expr* r = eval_and_free(promoted);
        g_numeric_unfl_defer--;
        const bool unfl = mpfr_underflow_p() != 0;
        if (unfl_outer) mpfr_set_underflow(); else if (unfl) mpfr_clear_underflow();

        bool is_zero = false;
        bool finite = numeric_leaf_is_finite(r, &is_zero);

        if (finite && !is_zero) {
            if (bits > 53) round_leaf_to_machine(r);
            return demote_to_machine_if_fits(r);   /* machine when representable */
        }
        /* Degenerate at this precision. The machine-precision (53-bit) pass can
         * be misleading: a kernel may flush to zero (BesselK), or take an
         * internal machine path that overflows though the value is representable
         * (Erfi, ExpIntegralEi). Retry once at a high working precision before
         * concluding anything. */
        if (p == 0) { expr_free(r); continue; }

        /* Second pass still degenerate: this is the real shape of the value. */
        if (finite && is_zero) {
            if (unfl) return numeric_underflow_if_zero(r);    /* below MPFR's range */
            expr_free(r); return NULL;                          /* true zero: keep machine 0 */
        }
        if (r && (r->type == EXPR_REAL || r->type == EXPR_MPFR)) {
            /* Non-finite even in MPFR: past the exponent range -> Overflow[] etc. */
            return numeric_sanitize_nonfinite(r);
        }
        /* A pole: the MPFR call answered with the exact infinity there
         * (numeric_pole_value, via the evaluator's net). */
        if (r && infinity_direction(r, NULL) != INF_DIR_NONE) return r;
        expr_free(r);                     /* symbolic decline: keep caller's behaviour */
        return NULL;
    }
    return NULL;
}
Expr* numeric_promote_machine_call(const Expr* call) {
    return numeric_note_extended(promote_machine_call_impl(call));
}
#else  /* !USE_MPFR: no arbitrary-precision path to promote into */
Expr* numeric_promote_machine_call(const Expr* call) { (void)call; return NULL; }
Expr* numeric_note_extended(Expr* r) { return r; }
uint64_t numeric_extended_count(void) { return 0; }
Expr* numeric_lower_mpfr_to_machine(Expr* r) { return r; }
Expr* numeric_demote_machine_precision(Expr* r) { return r; }
long numeric_call_submachine_width(const Expr* call) { (void)call; return 0; }
Expr* numeric_raise_to_submachine_width(Expr* r, long w) { (void)w; return r; }
Expr* numeric_underflow_if_zero(Expr* r) { return r; }
bool numeric_unfl_deferred(void) { return false; }
#endif /* USE_MPFR */

/* Wrap the pure-real machine result `v` of a unary numeric `call` (head[x]),
 * where `xin` is the real input. A degenerate `v` — Inf/NaN from overflow, or a
 * flush-to-zero from a nonzero argument — is recomputed in MPFR via
 * numeric_promote_machine_call so Exp[800.], Sinh[800.], Sech[800.], ... return
 * the true extended-exponent value instead of leaking a libm artifact. In a
 * build without MPFR this is exactly expr_new_real(v) (and the evaluator's net
 * still stops any Inf/NaN from escaping). */
Expr* numeric_machine_real_or_promote(double v, double xin, const Expr* call) {
#ifdef USE_MPFR
    if (!isfinite(v) || numeric_machine_subnormal(v) || (v == 0.0 && xin != 0.0)) {
        Expr* p = numeric_promote_machine_call(call);
        if (p) return p;
    }
#else
    (void)xin; (void)call;
#endif
    return expr_new_real(v);
}

#ifdef USE_MPFR
/* True when `call` has at least one non-zero machine-real argument (the usual
 * signature of an argument big/small enough to have driven an over/underflow).
 * Only consulted on the MPFR promotion path. */
static bool call_has_nonzero_real_arg(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < call->data.function.arg_count; ++i) {
        Expr* a = call->data.function.args[i];
        if (a && a->type == EXPR_REAL && a->data.real != 0.0) return true;
        Expr *re, *im;
        if (a && is_complex(a, &re, &im)) {
            if (re->type == EXPR_REAL && re->data.real != 0.0) return true;
            if (im->type == EXPR_REAL && im->data.real != 0.0) return true;
        }
    }
    return false;
}
#endif

/* Wrap the *result* `r` of a numeric `call` computed via a machine fast path.
 * If `r` is degenerate — Inf/NaN, or a flush-to-zero while the call has a
 * non-zero real argument — recompute the call in MPFR (numeric_promote_machine_call)
 * and return that, freeing `r`. Otherwise return `r` unchanged. For heads whose
 * numeric core is a helper that only sees the argument (Erfc/Erfi/ExpIntegralEi,
 * ...), so the argument-live promotion is applied here at the builtin entry.
 * Always compiled; a no-op without MPFR (the evaluator's net still catches Inf/
 * NaN). NULL `r` (declined) is returned unchanged. */
Expr* numeric_promote_result_if_degenerate(Expr* r, const Expr* call) {
#ifdef USE_MPFR
    if (!r) return r;
    bool degen = false;
    if (r->type == EXPR_REAL) {
        double v = r->data.real;
        degen = !isfinite(v) || numeric_machine_subnormal(v)
             || (v == 0.0 && call_has_nonzero_real_arg(call));
    } else {
        Expr *re, *im;
        if (is_complex(r, &re, &im)) {
            degen = leaf_is_nonfinite(re) || leaf_is_nonfinite(im);
            /* ... or, as for a real result, a subnormal part, or both parts
             * flushed to 0 from a nonzero argument: Exp[-800. + I] was
             * Complex[0., 0.], i.e. 0. (numeric-tower review S3). */
            if (!degen && re->type == EXPR_REAL && im->type == EXPR_REAL) {
                double a = re->data.real, b = im->data.real;
                degen = numeric_machine_subnormal(a) || numeric_machine_subnormal(b)
                     || (a == 0.0 && b == 0.0 && call_has_nonzero_real_arg(call));
            }
        }
    }
    if (degen) {
        Expr* p = numeric_promote_machine_call(call);
        if (p) { expr_free(r); return p; }
    }
#else
    (void)call;
#endif
    return r;
}

/* See numeric.h. */
bool numeric_machine_value(const Expr* e, double* out) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_REAL:    *out = e->data.real; return true;
        case EXPR_INTEGER: *out = (double)e->data.integer; return true;   /* rounds to nearest */
        case EXPR_BIGINT: {
            mpq_t q;
            mpq_init(q);
            mpq_set_z(q, e->data.bigint);
            *out = numeric_mpq_to_double(q);
            mpq_clear(q);
            return true;
        }
        default: break;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && expr_is_integer_like(e->data.function.args[0])
        && expr_is_integer_like(e->data.function.args[1])) {
        mpz_t n, d;
        expr_to_mpz(e->data.function.args[0], n);   /* initialises n */
        expr_to_mpz(e->data.function.args[1], d);
        mpq_t q;
        mpq_init(q);
        mpq_set_num(q, n);
        mpq_set_den(q, d);
        mpq_canonicalize(q);
        *out = numeric_mpq_to_double(q);
        mpq_clear(q); mpz_clear(n); mpz_clear(d);
        return true;
    }
    return false;
}

/* See numeric.h. */
Expr* numeric_machine_binop_promote(const Expr* a, const Expr* b, bool mul) {
#ifdef USE_MPFR
    Expr* r = mul ? numeric_mpfr_mul(a, b, DBL_MANT_DIG)
                  : numeric_mpfr_add(a, b, DBL_MANT_DIG);
    if (r && r->type == EXPR_MPFR && !mpfr_number_p(r->data.mpfr))
        return numeric_sanitize_nonfinite(r);   /* past the MPFR range too */
    return numeric_note_extended(r);
#else
    (void)a; (void)b; (void)mul;
    return NULL;
#endif
}

/* ------------------------------------------------------------------------
 *  Top-level dispatch
 * ---------------------------------------------------------------------- */
static Expr* numericalize_top(const Expr* e, NumericSpec spec);

/* Set by the N builtin for the numericalization it is about to run and
 * consumed by the first numericalize_top that sees it, so a nested one does
 * not. A part that vanishes at the precision limit is reported (N::meprec)
 * only to N's own caller: it cannot be told from a nonzero value below the
 * noise there, and N[expr, p] promised p digits of it. Contagion inside
 * Plus/Times (N[1, 30] + (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1)), which only needs
 * the part to the precision of its partner, keeps it as a silent 0. */
static bool g_numeric_from_n = false;

/* Count of adaptive re-evaluations (numeric.h). */
static long g_numeric_reevaluations = 0;
long numeric_adaptive_reevaluations(void) { return g_numeric_reevaluations; }


#ifdef USE_MPFR
/* ---- adaptive precision for N[expr, p] ------------------------------------
 *
 * N[expr, p] promises p good digits. One evaluation at a fixed working
 * precision cannot keep that promise once the expression cancels: the result
 * then has as many good bits as the working precision exceeds the
 * cancellation, and they are reported as p digits regardless. Measured at
 * p = 32 (170 working bits): N[Cos[10^-20] - 1] had 11 good digits of 32 and
 * at p = 20 came back as an exact 0.0 (true value -5*10^-41); the exact zeros
 * E^(I Pi/4) - (-1)^(1/4) and Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1 came back as
 * 10^-52-size "values".
 *
 * So N re-evaluates at a higher working precision W until the result is
 * certified, up to p + $MaxExtraPrecision digits (plus the guard). A result at
 * W is certified when
 *   (a) it agrees with an evaluation at least 32 bits lower to p bits, either
 *       directly or by extrapolation: a loss of L bits leaves W - L good bits
 *       at every W, so a lower result that agrees on A bits has lost
 *       W_lo - A and the upper one has A + (W - W_lo) good bits (less a
 *       16-bit margin, and only from A >= 32 so noise cannot pass); and
 *   (b) every cancelling addition of the pass itself kept at least p bits
 *       (g_numeric_cancel_left): one that cancelled to an exact zero kept
 *       none, so two zeros never certify each other.
 * (b) is what makes an exact zero honest. E^1000 (E^(1/1000 - E^-1000) -
 * E^(1/1000)) is an exact 0.0 at every W below ~1450 bits (E^-1000 is absorbed
 * by 1/1000, the two exponentials are then equal) and two such zeros "agreed",
 * so N answered 0.0 for -1.001...; (a)'s 32-bit gap is what keeps a final
 * short step to the cap (330 -> 331 bits) from agreeing on rounding noise,
 * which certified 18 wrong digits of N[(Log[Cos[x]] + x^2/2 + x^4/12 +
 * x^6/45)/x^8 /. x -> 10^-10, 30].
 *
 * Each step goes to at least W + 64 and, when the pass cancelled L < W bits,
 * to p + L + 32, the precision that cancellation needs; after a cancellation
 * to zero (L unknown) the extra precision doubles.
 *
 * At the cap a part is kept if it is certified by (a). A part that is zero, or
 * keeps shrinking as W rises, is 0 to the precision reached: it is returned as
 * 0. and, to the N builtin's caller, N::meprec says it is not certified -- a
 * value below the noise at the limit (E^1000 (E^(1/1000 - E^-1000) -
 * E^(1/1000)), or (1 + 10^-40)^(10^40) - E at 10 digits) shrinks with W
 * exactly as the residue of an algebraic zero does. Any other unsettled part
 * is kept at the bits it can claim, with N::meprec. */

/* Leading bits on which two MPFR values agree (a large number when equal). */
static long mpfr_agree_bits(const mpfr_t a, const mpfr_t b) {
    if (mpfr_zero_p(a) && mpfr_zero_p(b)) return 1L << 30;
    if (mpfr_zero_p(a) || mpfr_zero_p(b) || !mpfr_number_p(a) || !mpfr_number_p(b)) return 0;
    mpfr_t d;
    mpfr_init2(d, mpfr_get_prec(a) > mpfr_get_prec(b) ? mpfr_get_prec(a) : mpfr_get_prec(b));
    mpfr_sub(d, a, b, MPFR_RNDN);
    long r = mpfr_zero_p(d) ? (1L << 30) : (long)(mpfr_get_exp(a) - mpfr_get_exp(d));
    mpfr_clear(d);
    return r;
}

/* An arbitrary-precision number: an MPFR real, or Complex[x, y] with each of
 * x, y an MPFR or an exact 0. *re / *im are the nonzero-capable MPFR parts
 * (NULL for an absent or exact-zero part). */
static bool adaptive_num_parts(const Expr* e, mpfr_srcptr* re, mpfr_srcptr* im) {
    *re = NULL; *im = NULL;
    if (!e) return false;
    if (e->type == EXPR_MPFR) { *re = e->data.mpfr; return true; }
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 2
        || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.head->data.symbol.name != SYM_Complex) return false;
    bool has_mpfr = false;
    for (int k = 0; k < 2; k++) {
        const Expr* c = e->data.function.args[k];
        if (c->type == EXPR_MPFR) {
            if (k == 0) *re = c->data.mpfr; else *im = c->data.mpfr;
            has_mpfr = true;
        } else if (!(c->type == EXPR_INTEGER && c->data.integer == 0)) {
            return false;
        }
    }
    return has_mpfr;
}

/* Exponent of the larger nonzero part of a number, LONG_MIN for a zero. */
static long adaptive_num_exp(mpfr_srcptr re, mpfr_srcptr im) {
    long t = LONG_MIN;
    if (re && mpfr_regular_p(re)) t = (long)mpfr_get_exp(re);
    if (im && mpfr_regular_p(im) && (long)mpfr_get_exp(im) > t) t = (long)mpfr_get_exp(im);
    return t;
}

/* Leading bits on which two numbers agree, measured as ONE complex number:
 * log2 |a| - log2 |a - b| (by the larger part of each). A real pass and a
 * complex one (whose imaginary noise did not round away) compare by value
 * instead of being "different shapes". This is the climb's measure of whether
 * the agreement is still growing (numericalize_top); the verdict itself is
 * part by part (expr_cap_verdict). */
static long adaptive_num_agree(mpfr_srcptr ar, mpfr_srcptr ai,
                               mpfr_srcptr br, mpfr_srcptr bi) {
    long ta = adaptive_num_exp(ar, ai), tb = adaptive_num_exp(br, bi);
    if (ta == LONG_MIN && tb == LONG_MIN) return 1L << 30;
    if (ta == LONG_MIN || tb == LONG_MIN) return 0;
    if ((ar && !mpfr_number_p(ar)) || (ai && !mpfr_number_p(ai))
        || (br && !mpfr_number_p(br)) || (bi && !mpfr_number_p(bi))) return 0;
    long dmax = LONG_MIN;
    for (int k = 0; k < 2; k++) {
        mpfr_srcptr x = k ? ai : ar, y = k ? bi : br;
        if (!x && !y) continue;
        mpfr_prec_t pr = x ? mpfr_get_prec(x) : mpfr_get_prec(y);
        if (x && y && mpfr_get_prec(y) > pr) pr = mpfr_get_prec(y);
        mpfr_t d;
        mpfr_init2(d, pr);
        if (x && y) mpfr_sub(d, x, y, MPFR_RNDN);
        else if (x) mpfr_set(d, x, MPFR_RNDN);
        else mpfr_neg(d, y, MPFR_RNDN);
        if (mpfr_regular_p(d) && (long)mpfr_get_exp(d) > dmax) dmax = (long)mpfr_get_exp(d);
        mpfr_clear(d);
    }
    if (dmax == LONG_MIN) return 1L << 30;
    return ta - dmax;
}

/* Minimum agreement over corresponding MPFR leaves of two results; -1 when
 * their shapes differ (a part changed kind between the two precisions). With
 * `unit`, an arbitrary-precision number -- real or complex -- is one leaf
 * (adaptive_num_agree); without it the comparison is the stricter part by
 * part one the climb has always certified with. */
static long expr_agree_bits(const Expr* a, const Expr* b, bool unit) {
    if (!a || !b) return -1;
    if (unit) {
        mpfr_srcptr ar, ai, br, bi;
        bool na = adaptive_num_parts(a, &ar, &ai), nb = adaptive_num_parts(b, &br, &bi);
        if (na && nb) return adaptive_num_agree(ar, ai, br, bi);
        if (na || nb) return -1;
    }
    if (a->type == EXPR_MPFR || b->type == EXPR_MPFR) {
        if (a->type != EXPR_MPFR || b->type != EXPR_MPFR) return -1;
        return mpfr_agree_bits(a->data.mpfr, b->data.mpfr);
    }
    if (a->type != EXPR_FUNCTION || b->type != EXPR_FUNCTION)
        return expr_eq((Expr*)a, (Expr*)b) ? (1L << 30) : -1;
    if (a->data.function.arg_count != b->data.function.arg_count
        || !expr_eq(a->data.function.head, b->data.function.head)) return -1;
    long m = 1L << 30;
    for (size_t i = 0; i < a->data.function.arg_count; i++) {
        long k = expr_agree_bits(a->data.function.args[i], b->data.function.args[i], unit);
        if (k < 0) return -1;
        if (k < m) m = k;
    }
    return m;
}

/* Bits of `bits` an evaluation at W can claim from agreeing on `agree`
 * leading bits with one `gap` bits lower (see the block comment above):
 * `agree` itself, or the extrapolated agree + gap - 16 when agree >= 32. */
static long adaptive_good_bits(long agree, long gap) {
    if (agree >= (1L << 29)) return agree;          /* identical */
    if (agree >= 32 && gap >= 32) {
        long g = agree + gap - 16;
        if (g > agree) return g;
    }
    return agree;
}

/* True when the part `x` of a number whose larger part has exponent `top` is
 * rounding noise beside it: absent, zero, or entirely below `prec_bits` of the
 * number's precision. */
static bool adaptive_part_is_noise(mpfr_srcptr x, long top, long prec_bits) {
    if (!x || !mpfr_regular_p(x)) return true;
    return top != LONG_MIN && (long)mpfr_get_exp(x) <= top - prec_bits;
}

/* Leading bits of the part `x` that the part `y` of the other pass confirms:
 * log2 |x| - log2 |x - y| (a missing part is 0). Large when equal; very
 * negative when x is zero and y is not. *dexp gets log2 |x - y| (LONG_MIN when
 * they are equal), the absolute error the part is known to. */
static long adaptive_part_agree(mpfr_srcptr x, mpfr_srcptr y, long* dexp) {
    *dexp = LONG_MIN;
    bool xz = !x || mpfr_zero_p(x), yz = !y || mpfr_zero_p(y);
    if (xz && yz) return 1L << 30;
    if ((x && !mpfr_number_p(x)) || (y && !mpfr_number_p(y))) return LONG_MIN / 2;
    mpfr_prec_t pr = x ? mpfr_get_prec(x) : mpfr_get_prec(y);
    if (x && y && mpfr_get_prec(y) > pr) pr = mpfr_get_prec(y);
    mpfr_t d;
    mpfr_init2(d, pr);
    if (!xz && !yz) mpfr_sub(d, x, y, MPFR_RNDN);
    else if (!xz) mpfr_set(d, x, MPFR_RNDN);
    else mpfr_neg(d, y, MPFR_RNDN);
    long r;
    if (mpfr_zero_p(d)) {
        r = 1L << 30;
    } else {
        *dexp = (long)mpfr_get_exp(d);
        r = xz ? LONG_MIN / 2 : (long)mpfr_get_exp(x) - *dexp;
    }
    mpfr_clear(d);
    return r;
}

/* A zero part of `acc` bits of accuracy (clamped to at least 1). */
static Expr* adaptive_zero_part(long acc) {
    if (acc < 1) acc = 1;
    Expr* v = expr_new_mpfr_bits((mpfr_prec_t)numeric_precision_bits_width(acc));
    if (v) mpfr_set_zero(v->data.mpfr, 1);
    return v;
}

/* The verdict on one arbitrary-precision number, real or complex, judged part
 * by part against the same number of the other pass. A part that is noise
 * beside the larger part at BOTH passes (adaptive_part_is_noise) is a zero of
 * the accuracy left there and is not compared: its digits, or even its sign,
 * say nothing (N[RootSum[#^5 - 3 #^2 + 7 # - 1 &, Log[2 - #] &], 30], real,
 * carried imaginary rounding noise; with it compared the value was refused
 * and N::meprec printed). Every other part keeps the bits the two passes
 * agree on -- its own, not the whole number's: at 400 digits the old repro
 * (P /. m -> 7/10) agrees on its real part to 298 digits while its imaginary
 * part changes sign between the passes (an ArcTan evaluated exactly on its
 * branch cut, whose argument's zero real part is rounding noise), and the
 * real part's digits are kept. A part the passes do not confirm at all is a
 * zero of the absolute accuracy they do confirm, never a value printed with
 * digits. `good` is NULL to keep each part whole (certified). */
static Expr* adaptive_num_keep(const Expr* cur, mpfr_srcptr re, mpfr_srcptr im,
                               long bits, const long* good, const long* dexp,
                               const bool* noise) {
    long top = adaptive_num_exp(re, im);
    long pb = numeric_width_precision_bits(bits);
    /* The largest disagreement of any compared part: a part the passes do not
     * confirm at all may have been moved by as much as any other part was, so
     * that is all it is known to (at 30 digits the repro's real part was
     * ~10^-25 at both passes and is -0.18; its imaginary part flipped sign) */
    long dmax = LONG_MIN;
    for (int k = 0; k < 2 && good; k++)
        if (!noise[k] && dexp[k] > dmax) dmax = dexp[k];
    Expr* part[2] = { NULL, NULL };
    for (int k = 0; k < 2; k++) {
        mpfr_srcptr x = k ? im : re;
        const Expr* src = cur->type == EXPR_MPFR ? cur : cur->data.function.args[k];
        if (!x) {
            if (cur->type == EXPR_FUNCTION) part[k] = expr_copy((Expr*)src);  /* exact 0 */
            continue;
        }
        Expr* v;
        if (noise[k] && mpfr_regular_p(x)) {
            v = adaptive_zero_part(pb - top);          /* bits below the units place */
        } else if (!mpfr_regular_p(x)) {
            v = expr_copy((Expr*)src);                 /* a zero keeps its accuracy */
        } else if (good && good[k] < 1) {
            /* unconfirmed: known only to within the largest |x - y| */
            v = adaptive_zero_part(dmax == LONG_MIN ? pb - top : -dmax);
        } else {
            long w = (long)mpfr_get_prec(x);
            if (good && good[k] < bits) {
                long kw = numeric_precision_bits_width(good[k]);
                if (kw < w) w = kw;
            }
            if (w > bits && good) w = bits;
            v = expr_new_mpfr_bits((mpfr_prec_t)w);
            if (v) mpfr_set(v->data.mpfr, x, MPFR_RNDN);
        }
        if (!v) { expr_free(part[0]); return expr_copy((Expr*)cur); }
        part[k] = v;
    }
    if (cur->type == EXPR_MPFR) return part[0];
    return make_complex(part[0], part[1]);
}

/* The verdict at the precision cap, part by part: `cur` (at the cap) against
 * `ref` (at least 32 bits lower) and `first` (the first evaluation). A fresh
 * tree, never mutating. An arbitrary-precision number, real or complex, is
 * judged by adaptive_num_keep's rule. A certified one is kept. A zero or
 * shrinking one -- or one whose `ref` is zero while some addition of the
 * pass at the cap kept at most 16 bits (`total_cancel`: noise in the last
 * bits) -- becomes a zero of `bits` precision and sets *vanished. Any other
 * unsettled number is kept at the bits it can claim and sets *unsettled, as
 * does a part whose shape changed. `extrap` says whether the agreement may be
 * extrapolated by the gap (adaptive_good_bits): not when the climb's
 * agreement stopped growing with the precision (see numericalize_top). */
static Expr* expr_cap_verdict(const Expr* cur, const Expr* ref, const Expr* first,
                              long gap, long bits, bool total_cancel, bool extrap,
                              bool* vanished, bool* unsettled) {
    mpfr_srcptr cr, ci, rr, ri;
    if (adaptive_num_parts(cur, &cr, &ci) && adaptive_num_parts(ref, &rr, &ri)) {
        long tc = adaptive_num_exp(cr, ci), tr = adaptive_num_exp(rr, ri);
        if (tc != LONG_MIN) {
            const long pb = numeric_width_precision_bits(bits);
            mpfr_srcptr cx[2] = { cr, ci }, rx[2] = { rr, ri };
            bool noise[2];
            long good[2], dexp[2];
            bool certified = true;
            for (int k = 0; k < 2; k++) {
                noise[k] = adaptive_part_is_noise(cx[k], tc, pb)
                        && adaptive_part_is_noise(rx[k], tr == LONG_MIN ? tc : tr, pb);
                good[k] = 1L << 30;
                dexp[k] = LONG_MIN;
                if (noise[k]) continue;
                long a = adaptive_part_agree(cx[k], rx[k], &dexp[k]);
                good[k] = a <= LONG_MIN / 4 ? 0 : adaptive_good_bits(a, extrap ? gap : 0);
                if (good[k] < bits) certified = false;
            }
            if (certified)
                return adaptive_num_keep(cur, cr, ci, bits, NULL, dexp, noise);
            /* shrinking: smaller than the lower evaluation by half the
             * precision gained (noise of size 2^-W shrinks by all of it) and
             * smaller than the first evaluation too */
            long drop = gap / 2 > 16 ? gap / 2 : 16;
            bool shrink;
            if (tr == LONG_MIN) {
                shrink = total_cancel;
            } else {
                mpfr_srcptr fr, fi;
                long tf = adaptive_num_parts(first, &fr, &fi) ? adaptive_num_exp(fr, fi)
                                                             : LONG_MIN;
                shrink = tc <= tr - drop && (tf == LONG_MIN || tc <= tf - 16);
            }
            if (!shrink) {
                *unsettled = true;
                return adaptive_num_keep(cur, cr, ci, bits, good, dexp, noise);
            }
        }
        *vanished = true;
        Expr* z = expr_new_mpfr_bits((mpfr_prec_t)bits);
        if (z) mpfr_set_zero(z->data.mpfr, 1);
        if (!z) return expr_copy((Expr*)cur);
        if (cur->type == EXPR_MPFR) return z;
        /* a complex zero stays complex: 0``p + 0``p I, as part by part */
        Expr* zi = expr_copy(z);
        Expr* zs[2] = { z, zi };
        return expr_new_function(expr_copy(cur->data.function.head), zs, 2);
    }
    if (cur->type != EXPR_FUNCTION || !ref || ref->type != EXPR_FUNCTION
        || cur->data.function.arg_count != ref->data.function.arg_count) {
        if (expr_agree_bits(cur, ref, true) < bits) *unsettled = true;
        return expr_copy((Expr*)cur);
    }
    bool first_ok = first && first->type == EXPR_FUNCTION
        && first->data.function.arg_count == cur->data.function.arg_count;
    size_t n = cur->data.function.arg_count;
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    if (!args) return expr_copy((Expr*)cur);
    for (size_t i = 0; i < n; i++)
        args[i] = expr_cap_verdict(cur->data.function.args[i], ref->data.function.args[i],
                                   first_ok ? first->data.function.args[i] : NULL,
                                   gap, bits, total_cancel, extrap, vanished, unsettled);
    Expr* out = expr_new_function(expr_copy(cur->data.function.head), args, n);
    free(args);
    return out;
}

/* ---- Conditioning of function calls (g_numeric_cond_bits) ---- */

static bool nbc_exact(const Expr* e);

/* Exponent of the larger part of a number value, and that it is nonzero. */
static bool cond_exp(const Expr* v, long* ex) {
    mpfr_srcptr re, im;
    if (!v) return false;
    if (v->type == EXPR_INTEGER || v->type == EXPR_BIGINT) {
        mpz_t z;
        expr_to_mpz((Expr*)v, z);
        bool nz = mpz_sgn(z) != 0;
        if (nz) *ex = (long)mpz_sizeinbase(z, 2);
        mpz_clear(z);
        return nz;
    }
    if (!adaptive_num_parts(v, &re, &im)) return false;
    long t = adaptive_num_exp(re, im);
    if (t == LONG_MIN) return false;
    *ex = t;
    return true;
}

static bool cond_rational(const Expr* e) {
    Expr *re, *im;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    if (e->data.function.head->data.symbol.name == SYM_Rational) return true;
    return is_complex((Expr*)e, &re, &im) && cond_rational(re) && cond_rational(im);
}

/* How many leading bits of x agree with a nonzero integer: 2^-60 away from 1
 * is 60, and an x that IS an integer at its precision counts them all. The
 * singular points of the elementary and special functions are integers
 * (ArcSin and EllipticK at 1, Gamma and Zeta at theirs). */
static long cond_near_integer(const Expr* x) {
    mpfr_srcptr re, im;
    if (!adaptive_num_parts(x, &re, &im) || !re || !mpfr_regular_p(re)) return 0;
    mpfr_t n, d;
    mpfr_init2(n, mpfr_get_prec(re));
    mpfr_init2(d, mpfr_get_prec(re));
    mpfr_rint(n, re, MPFR_RNDN);
    long k = 0;
    if (!mpfr_zero_p(n)) {
        mpfr_sub(d, re, n, MPFR_RNDN);
        long ed = LONG_MIN;
        if (mpfr_regular_p(d)) ed = (long)mpfr_get_exp(d);
        if (im && mpfr_regular_p(im) && (long)mpfr_get_exp(im) > ed) ed = (long)mpfr_get_exp(im);
        k = ed == LONG_MIN ? (long)mpfr_get_prec(re) : (long)mpfr_get_exp(re) - ed;
    }
    mpfr_clears(n, d, (mpfr_ptr)0);
    return k;
}

/* Record how far the call `e`, evaluated on the numericalized arguments `na`
 * to `r`, may have amplified the rounding errors of its arguments. Only an
 * argument that was rounded counts: an exact Integer or Rational is converted
 * at a width planned for it, and an inexact one is as good as it will get.
 * An estimate that is too large costs one more evaluation; the climb in
 * numericalize_top judges the digits by comparing evaluations. */
static void note_conditioning(const Expr* e, Expr* const* na, const Expr* r) {
    const Expr* h = e->data.function.head;
    const size_t n = e->data.function.arg_count;
    if (!r || h->type != EXPR_SYMBOL || g_n_held_depth > 0) return;
    const char* hn = h->data.symbol.name;
    if (hn == SYM_Plus || hn == SYM_Times || hn == SYM_Abs || hn == SYM_Re
        || hn == SYM_Im || hn == SYM_Conjugate || hn == SYM_ArcTan
        || hn == SYM_ArcSinh || hn == SYM_Tanh || hn == SYM_Erf) return;  /* |x f'/f| <= 1 */
    if (!(get_attributes(hn) & ATTR_NUMERICFUNCTION)) return;
    Expr* const* ea = e->data.function.args;

    long er = 0, worst = 0;
    const bool r_num = cond_exp(r, &er);
    mpfr_srcptr zr, zi;
    const bool r_zero = !r_num && (adaptive_num_parts(r, &zr, &zi)
        || (hn == SYM_Log && r->type == EXPR_INTEGER));
    const bool r_pole = !r_num && !r_zero && (
        (r->type == EXPR_SYMBOL && (r->data.symbol.name == SYM_ComplexInfinity
                                    || r->data.symbol.name == SYM_Infinity
                                    || r->data.symbol.name == SYM_Indeterminate))
        || is_neg_infinity_form((Expr*)r));
    if (!r_num && !r_zero && !r_pole) return;

    bool total = false;
    if (hn == SYM_Power && n == 2) {
        long ey, eb = 2;
        if (!cond_exp(na[1], &ey)) return;
        if (na[0]) (void)cond_exp(na[0], &eb);
        if (!cond_rational(ea[0]) && ea[0]->type != EXPR_SYMBOL && nbc_exact(ea[0])) worst = ey;
        if (!cond_rational(ea[1]) && nbc_exact(ea[1])) {
            /* the exponent's error is multiplied by |y Log[b]| */
            long a = eb < 0 ? -eb : eb, lb = 0;
            while (a > 1) { lb++; a >>= 1; }
            if (ey + lb > worst) worst = ey + lb;
        }
    } else {
        for (size_t i = 0; i < n; i++) {
            long ex, l;
            if (cond_rational(ea[i]) || !cond_exp(na[i], &ex)) continue;
            long k = cond_near_integer(na[i]);
            if (r_zero || r_pole) l = k > 1 ? k : 1;
            else if (hn == SYM_Log) l = -er;
            else {
                l = ex > ex - er ? ex : ex - er;
                if (k > l) l = k;
            }
            if (l <= 0 || !nbc_exact(ea[i])) continue;
            if (l > worst) worst = l;
            if (r_zero || r_pole) total = true;
        }
    }
    if (total) {
        /* a zero or an infinity of an argument that was rounded keeps nothing:
         * two of them agreeing prove nothing either */
        mpfr_srcptr xr, xi;
        for (size_t i = 0; i < n; i++)
            if (adaptive_num_parts(na[i], &xr, &xi) && xr && (long)mpfr_get_prec(xr) > worst)
                worst = (long)mpfr_get_prec(xr);
        g_numeric_cancel_left = 0;
        if (r_pole) g_numeric_cond_pole = true;
    }
    if (worst > g_numeric_cond_bits) g_numeric_cond_bits = worst;
}

/* True when `e` contains a Plus: the only way an evaluation can cancel. */
static bool expr_has_plus(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Plus) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_plus(e->data.function.args[i])) return true;
    return false;
}

#endif /* USE_MPFR -- the precision bounds below are read in every build (eval.c,
        * N, SetPrecision); only their MPFR arms are guarded. A USE_MPFR=0 build
        * failed to link without them. */

/* ---- $MinPrecision / $MaxPrecision ------------------------------------------
 *
 * Bounds, in decimal digits, on the precision of every arbitrary-precision
 * number: $MinPrecision (default 0, no lower bound) and $MaxPrecision (default
 * Infinity). Mathilda's numbers are fixed precision (the MPFR width IS the
 * precision), so the bounds bound that width; the clamp is applied by the MPFR
 * constructors (expr_set_mpfr_prec_clamp), which every MPFR Expr goes through.
 *
 * The LIVE OwnValues are read at each check, through SymbolDef pointers cached
 * per symtab generation, so Block / Clear / Unset -- which restore an OwnValue
 * without passing the assignment hook -- are seen at once. A value that is not
 * a valid bound (Block bypasses validation) reads as the default. */
static double precision_bound_digits(const char* name, SymbolDef** cache,
                                     unsigned* gen, bool upper) {
    if (*gen != symtab_generation() || !*cache) {
        *cache = symtab_get_def(name);
        *gen = symtab_generation();
    }
    const Rule* r = *cache ? (*cache)->own_values : NULL;
    const Expr* v = (r && r->replacement) ? r->replacement : NULL;
    if (!v) return upper ? INFINITY : 0.0;
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Infinity) return INFINITY;
    double d;
    if (numeric_machine_value(v, &d) && isfinite(d) && (upper ? d > 0.0 : d >= 0.0)) return d;
#ifdef USE_MPFR
    if (v->type == EXPR_MPFR && mpfr_number_p(v->data.mpfr)) {
        d = mpfr_get_d(v->data.mpfr, MPFR_RNDN);
        if (isfinite(d) && (upper ? d > 0.0 : d >= 0.0)) return d;
    }
#endif
    return upper ? INFINITY : 0.0;
}

double numeric_min_precision(void) {
    static SymbolDef* def = NULL; static unsigned gen = 0;
    return precision_bound_digits("$MinPrecision", &def, &gen, false);
}
double numeric_max_precision(void) {
    static SymbolDef* def = NULL; static unsigned gen = 0;
    return precision_bound_digits("$MaxPrecision", &def, &gen, true);
}

#ifdef USE_MPFR
/* The constructor clamp: `bits` bounded to the widths of $MinPrecision and
 * $MaxPrecision digits (numeric_digits_to_bits, as N[x, p] sizes p digits).
 * The defaults cost two OwnValue reads and leave `bits` unchanged. */
static mpfr_prec_t numeric_mpfr_prec_clamp(mpfr_prec_t bits) {
    double lo = numeric_min_precision(), hi = numeric_max_precision();
    if (lo > 0.0) {
        long b = numeric_digits_to_bits(lo);
        if ((long)bits < b) bits = (mpfr_prec_t)b;
    }
    if (isfinite(hi)) {
        long b = numeric_digits_to_bits(hi);
        if ((long)bits > b) bits = (mpfr_prec_t)b;
    }
    if (bits < MPFR_PREC_MIN) bits = MPFR_PREC_MIN;
    return bits;
}
#endif

/* See numeric.h. */
double numeric_bound_requested_precision(const char* head, double digits) {
    double lo = numeric_min_precision(), hi = numeric_max_precision();
    if (digits > hi) {
        mth_message(head, "preclg",
                    "Requested precision %g is larger than $MaxPrecision. Using current $MaxPrecision of %g instead.",
                    digits, hi);
        return hi;
    }
    if (digits < lo) {
        mth_message(head, "precsm",
                    "Requested precision %g is smaller than $MinPrecision. Using current $MinPrecision of %g instead.",
                    digits, lo);
        return lo;
    }
    return digits;
}

#ifdef USE_MPFR   /* reopened: the adaptive-precision N continues */
static long numeric_max_extra_bits(double* digits_out) {
    Rule* r = symtab_get_own_values("$MaxExtraPrecision");
    double digits = 50.0;
    if (r && r->replacement) {
        const Expr* v = r->replacement;
        double d;
        /* Infinity means "no limit": the 100000-digit cap below. A Rational
         * (or any exact / machine number) reads by value. Both used to fall
         * back silently to 50 (numeric-tower review D7). */
        if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Infinity) digits = 100000.0;
        else if (numeric_machine_value(v, &d) && isfinite(d)) digits = d;
    }
    if (!(digits >= 0.0)) digits = 0.0;
    if (digits > 100000.0) digits = 100000.0;
    if (digits_out) *digits_out = digits;
    return (long)ceil(digits * 3.3219280948873622);   /* log2(10) */
}
#endif

/* ---- branch cuts at an exact argument (nbc_*) ------------------------------
 *
 * A head with a branch cut (Power with a non-integer exponent, Log, the
 * inverse trigonometric and hyperbolic functions) evaluated at an EXACT
 * argument that lies on its cut: the exact value has Im == 0 (Re == 0 for a
 * cut on the imaginary axis), but its numerical value can carry a rounding
 * residue of either sign there -- -1/48 - 13/(768 c) - c/3 with c a complex
 * cube root is exactly -1/8, and its machine value is -0.125 - 6.9*10^-18 I.
 * The kernel then picks the side of the cut by the sign of that residue:
 * N[Sqrt[a]] was -0.353553 I (the principal value is +0.353553 I), and at
 * N[.., 30] the residue's sign changed from one precision to the next, so the
 * adaptive climb never settled and returned 0.*^-30 + 0.4 I with N::meprec.
 * No precision resolves an exact zero, so the side is decided exactly:
 *
 *  - the straddle is detected on the numerical argument (a head test and one
 *    comparison of exponents, only for a Complex argument of a cut head, so
 *    ordinary N pays nothing): the cut component is below half the working
 *    precision relative to the other, and the other lies on the cut;
 *  - the exact argument's component sign is asked of qqbar (an exact
 *    algebraic number: its minimal polynomial certifies a zero);
 *    zero -> the component is dropped, so the kernel evaluates at the real
 *    (or pure imaginary) number, the same principal-side convention as at an
 *    exact real argument (Sqrt[-1/8] = I/(2 Sqrt[2]), Log[-1] = I Pi);
 *    nonzero -> the residue is given that sign (its size is within the noise,
 *    so the value is unchanged to the precision);
 *  - otherwise (not algebraic: Pi, Log, ... inside) the argument alone is
 *    re-evaluated at rising precision, up to $MaxExtraPrecision, until the
 *    component separates from 0; if it never does, N::meprec (to N's caller)
 *    and the principal side.
 * The same path serves the zero tests' sampler, whose constant
 * subexpressions are exact: PossibleZeroQ no longer decides a residual on a
 * branch chosen by rounding. */
#ifdef USE_MPFR
static bool g_nbc_warned = false;   /* one N::meprec per user N call */

enum { NBC_NONE = 0, NBC_REAL_AXIS, NBC_IMAG_AXIS };

/* The cut axis of argument i of head hn (n arguments, numericalized args
 * `na`), or NBC_NONE; lo/hi/inside say where on the axis the cut lies: the
 * on-axis value t is on it when (inside ? lo <= t <= hi : t <= lo || t >= hi).
 * The ends are included: a point at a branch point is as ambiguous. */
static int nbc_cut(const char* hn, size_t n, size_t i, Expr* const* na,
                   double* lo, double* hi, bool* inside) {
    *inside = false;
    if (hn == SYM_Power) {
        if (n != 2 || i != 0) return NBC_NONE;
        const Expr* p = na[1];
        if (expr_is_integer_like(p)) return NBC_NONE;
        if (p->type == EXPR_REAL && p->data.real == floor(p->data.real)) return NBC_NONE;
        if (p->type == EXPR_MPFR && mpfr_integer_p(p->data.mpfr)) return NBC_NONE;
        *lo = 0.0; *hi = INFINITY; return NBC_REAL_AXIS;            /* t <= 0 */
    }
    if (hn == SYM_Log) { *lo = 0.0; *hi = INFINITY; return NBC_REAL_AXIS; }
    /* The complete elliptic integrals: K(m), E(m) and Pi(n|m) have their cuts
     * on m >= 1 and n >= 1 (the incomplete forms' cuts are in derived
     * quantities; see nbc_elliptic). */
    if ((n == 1 && (hn == SYM_EllipticK || hn == SYM_EllipticE))
        || (n == 2 && hn == SYM_EllipticPi)) {
        *lo = -INFINITY; *hi = 1.0; return NBC_REAL_AXIS;           /* t >= 1 */
    }
    if (n != 1) return NBC_NONE;
    if (hn == SYM_ArcSin || hn == SYM_ArcCos || hn == SYM_ArcTanh) {
        *lo = -1.0; *hi = 1.0; return NBC_REAL_AXIS;                /* |t| >= 1 */
    }
    if (hn == SYM_ArcCosh) { *lo = 1.0; *hi = INFINITY; return NBC_REAL_AXIS; }
    if (hn == SYM_ArcSech) { *lo = 0.0; *hi = 1.0; return NBC_REAL_AXIS; }
    if (hn == SYM_ArcCoth || hn == SYM_ArcSec || hn == SYM_ArcCsc) {
        *lo = -1.0; *hi = 1.0; *inside = true; return NBC_REAL_AXIS; /* |t| <= 1 */
    }
    if (hn == SYM_ArcTan || hn == SYM_ArcSinh) {
        *lo = -1.0; *hi = 1.0; return NBC_IMAG_AXIS;                /* |Im| >= 1 */
    }
    if (hn == SYM_ArcCot || hn == SYM_ArcCsch) {
        *lo = -1.0; *hi = 1.0; *inside = true; return NBC_IMAG_AXIS; /* |Im| <= 1 */
    }
    return NBC_NONE;
}

/* A nonzero finite inexact number: its binary exponent and precision. */
static bool nbc_num(const Expr* x, long* ex, long* prec) {
    if (x->type == EXPR_REAL) {
        if (x->data.real == 0.0 || !isfinite(x->data.real)) return false;
        int k;
        (void)frexp(x->data.real, &k);
        *ex = k; *prec = DBL_MANT_DIG;
        return true;
    }
    if (x->type == EXPR_MPFR) {
        if (!mpfr_regular_p(x->data.mpfr)) return false;
        *ex = (long)mpfr_get_exp(x->data.mpfr);
        *prec = (long)mpfr_get_prec(x->data.mpfr);
        return true;
    }
    return false;
}

static double nbc_double(const Expr* x) {
    return x->type == EXPR_REAL ? x->data.real : mpfr_get_d(x->data.mpfr, MPFR_RNDN);
}

static int nbc_sign(const Expr* x) {
    return x->type == EXPR_REAL ? (x->data.real > 0) - (x->data.real < 0)
                                : mpfr_sgn(x->data.mpfr);
}

/* True when the numerical argument z (a Complex) has its cut component
 * within the noise of its precision -- below half of it, relative to the
 * other component -- and, when `region`, the other component on the cut. */
static bool nbc_straddle(const Expr* z, int axis, double lo, double hi, bool inside,
                         bool region) {
    Expr *re, *im;
    if (!is_complex((Expr*)z, &re, &im)) return false;
    const Expr* comp  = axis == NBC_REAL_AXIS ? im : re;
    const Expr* other = axis == NBC_REAL_AXIS ? re : im;
    long ec, eo, pc, po;
    if (!nbc_num(comp, &ec, &pc) || !nbc_num(other, &eo, &po)) return false;
    long bits = pc < po ? pc : po;
    if (ec >= eo - bits / 2) return false;              /* separated from 0 */
    if (region) {
        double t = nbc_double(other);
        bool on = inside ? (t >= lo && t <= hi) : (t <= lo || t >= hi);
        if (!on) return false;
    }
    return true;
}

/* The cut component of the Complex z is an inexact exact-zero (0. or an MPFR
 * 0) left by an addition that kept fewer than half the bits (`left`, the
 * argument's cancellation record), and the other component lies on the cut:
 * a cancelled residue whose sign was lost, as ambiguous as a tiny one. */
static bool nbc_zero_straddle(const Expr* z, int axis, double lo, double hi, bool inside,
                              long left) {
    Expr *re, *im;
    if (!is_complex((Expr*)z, &re, &im)) return false;
    const Expr* comp  = axis == NBC_REAL_AXIS ? im : re;
    const Expr* other = axis == NBC_REAL_AXIS ? re : im;
    long eo, po;
    if (!nbc_num(other, &eo, &po) || left >= po / 2) return false;
    bool zero = (comp->type == EXPR_REAL && comp->data.real == 0.0)
             || (comp->type == EXPR_MPFR && mpfr_zero_p(comp->data.mpfr));
    if (!zero) return false;
    double t = nbc_double(other);
    return inside ? (t >= lo && t <= hi) : (t <= lo || t >= hi);
}

/* Every leaf exact and the whole a numeric quantity (no free symbol): the
 * argument has an exact value whose side can be decided. */
static bool nbc_exact(const Expr* e) {
    switch (e->type) {
    case EXPR_INTEGER: case EXPR_BIGINT: return true;
    case EXPR_SYMBOL:
        if (find_constant(e->data.symbol.name)) return true;
        return (get_attributes(e->data.symbol.name) & ATTR_CONSTANT) != 0;
    case EXPR_FUNCTION: {
        const Expr* h = e->data.function.head;
        if (h->type != EXPR_SYMBOL) return false;
        const char* hn = h->data.symbol.name;
        if (hn == SYM_Root || hn == SYM_AlgebraicNumber) return true;   /* exact algebraic */
        if (hn != SYM_Rational && hn != SYM_Complex &&
            !(get_attributes(hn) & ATTR_NUMERICFUNCTION)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!nbc_exact(e->data.function.args[i])) return false;
        return true;
    }
    default:
        return false;
    }
}

/* A residue of sign sg far below the precision of x (a nonzero real): what
 * an imaginary part that cancelled to an exact 0. stands for once its sign
 * is known. */
static Expr* nbc_tiny(const Expr* x, int sg) {
    if (x->type == EXPR_REAL)
        return expr_new_real(ldexp(fabs(x->data.real), -(DBL_MANT_DIG + 8)) * sg);
    Expr* t = expr_new_mpfr_bits(mpfr_get_prec(x->data.mpfr));
    if (!t) return NULL;
    mpfr_abs(t->data.mpfr, x->data.mpfr, MPFR_RNDN);
    mpfr_mul_2si(t->data.mpfr, t->data.mpfr, -(long)mpfr_get_prec(x->data.mpfr) - 8, MPFR_RNDN);
    if (sg < 0) mpfr_neg(t->data.mpfr, t->data.mpfr, MPFR_RNDN);
    return t;
}

/* True when e contains a Complex: the only source of an imaginary part
 * that can cancel to an exact 0. in a real-valued argument. */
static bool nbc_has_complex(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nbc_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* z (a Complex) with its cut component dropped (sg == 0) or given sign sg. */
static Expr* nbc_set_component(const Expr* z, int axis, int sg) {
    Expr *re, *im;
    is_complex((Expr*)z, &re, &im);
    Expr* comp = axis == NBC_REAL_AXIS ? im : re;
    if (sg == 0) {
        if (axis == NBC_REAL_AXIS) return expr_copy(re);
        return make_complex(expr_new_integer(0), expr_copy(im));
    }
    Expr* c;
    if (nbc_sign(comp) == 0) {                 /* cancelled to an exact 0. */
        c = nbc_tiny(axis == NBC_REAL_AXIS ? re : im, sg);
        if (!c) return expr_copy((Expr*)z);
    } else if (nbc_sign(comp) == sg) {
        c = expr_copy(comp);
    } else if (comp->type == EXPR_REAL) {
        c = expr_new_real(-comp->data.real);
    } else {
        c = expr_new_mpfr_bits(mpfr_get_prec(comp->data.mpfr));
        if (!c) return expr_copy((Expr*)z);
        mpfr_neg(c->data.mpfr, comp->data.mpfr, MPFR_RNDN);
    }
    return axis == NBC_REAL_AXIS ? make_complex(expr_copy(re), c)
                                 : make_complex(c, expr_copy(im));
}

/* The pass's cancellation record, handed back and reset to "nothing yet". */
static NbcRec nbc_rec_take(void) {
    NbcRec r;
    r.cancel = g_numeric_cancel_bits;
    r.left   = g_numeric_cancel_left;
    r.absorb = g_numeric_absorb_bits;
    g_numeric_cancel_bits = 0;
    g_numeric_cancel_left = LONG_MAX;
    g_numeric_absorb_bits = 0;
    return r;
}

static void nbc_rec_merge(NbcRec* into, NbcRec r) {
    if (r.cancel > into->cancel) into->cancel = r.cancel;
    if (r.left < into->left) into->left = r.left;
    if (r.absorb > into->absorb) into->absorb = r.absorb;
}

/* A head with a branch cut nbc_cut knows (a few pointer compares). */
static bool nbc_is_cut_head(const Expr* h) {
    if (h->type != EXPR_SYMBOL) return false;
    const char* n = h->data.symbol.name;
    return n == SYM_Power || n == SYM_Log || n == SYM_ArcSin || n == SYM_ArcCos
        || n == SYM_ArcTan || n == SYM_ArcCot || n == SYM_ArcSec || n == SYM_ArcCsc
        || n == SYM_ArcSinh || n == SYM_ArcCosh || n == SYM_ArcTanh || n == SYM_ArcCoth
        || n == SYM_ArcSech || n == SYM_ArcCsch
        || n == SYM_EllipticK || n == SYM_EllipticE || n == SYM_EllipticPi;
}

/* A number (real or Complex of numbers) produced by numericalization. */
static bool nbc_is_number(const Expr* v) {
    Expr *re, *im;
    if (!v) return false;
    if (v->type == EXPR_REAL || v->type == EXPR_MPFR) return true;
    if (!is_complex((Expr*)v, &re, &im)) return false;
    return (re->type == EXPR_REAL || re->type == EXPR_MPFR || expr_is_integer_like(re))
        && (im->type == EXPR_REAL || im->type == EXPR_MPFR);
}

/* Decide the side for one straddling argument: `orig` exact, `z` its
 * numerical value at `spec` (consumed). Returns the replacement value; *rec
 * is the argument's cancellation record, replaced when the value is
 * re-derived from an exact form. */
static Expr* nbc_settle(const Expr* orig, Expr* z, int axis, NumericSpec spec, NbcRec* rec) {
    int sg = flint_qqbar_part_sign(orig, axis == NBC_REAL_AXIS);
    if (sg == 0) {
        /* The component is exactly 0. The rest of the value is then derived
         * again from the canonical exact form (-1/8 for the radicand above):
         * the rounding residue's cancellation goes with it, which otherwise
         * kept N[.., p]'s adaptive climb from certifying any pass. */
        Expr* canon = flint_qqbar_canonical(orig, QQBAR_METHOD_AUTOMATIC);
        if (canon) {
            NbcRec outer = nbc_rec_take();
            Expr* v = numericalize_rec(canon, spec);
            NbcRec mine = nbc_rec_take();
            g_numeric_cancel_bits = outer.cancel;
            g_numeric_cancel_left = outer.left;
            g_numeric_absorb_bits = outer.absorb;
            expr_free(canon);
            if (nbc_is_number(v)) {
                Expr* r = is_complex(v, NULL, NULL) ? nbc_set_component(v, axis, 0) : v;
                if (r != v) expr_free(v);
                if (axis == NBC_REAL_AXIS || is_complex(r, NULL, NULL)) {
                    *rec = mine;
                    expr_free(z);
                    return r;
                }
                v = r;
            }
            expr_free(v);
        }
    }
    if (!is_complex(z, NULL, NULL)) {
        /* A real value whose imaginary part cancelled to an exact 0. (see
         * nbc_settle_args): exactly real -> as it is (the canonical form
         * above failed); a nonzero imaginary part -> a residue of its sign,
         * far below the precision, puts the value on the side it is on. */
        if (sg != 1 && sg != -1) return z;
        Expr* t = nbc_tiny(z, sg);
        return t ? make_complex(z, t) : z;
    }
    if (sg >= -1) {
        Expr* r = nbc_set_component(z, axis, sg);
        expr_free(z);
        return r;
    }
    /* Not decidable exactly: re-evaluate the argument alone, higher. Those
     * probes' cancellations are their own, not the pass's. */
    long b0 = numeric_spec_is_mpfr(spec) ? spec.bits : (long)DBL_MANT_DIG;
    long Wmax = b0 + numeric_max_extra_bits(NULL) + NUMERIC_GUARD_BITS;
    NbcRec outer = nbc_rec_take();
    Expr* found = NULL;
    for (long W = 2 * b0 > b0 + 64 ? 2 * b0 : b0 + 64; ; W *= 2) {
        if (W > Wmax) W = Wmax;
        if (W <= b0) break;
        NumericSpec w;
        w.mode = NUMERIC_MODE_MPFR;
        w.bits = W;
        Expr* r = numericalize_pass(orig, w);
        Expr *re, *im;
        if (r && is_complex(r, &re, &im) && !nbc_straddle(r, axis, 0.0, 0.0, false, false)) {
            long ec, pc;
            if (nbc_num(axis == NBC_REAL_AXIS ? im : re, &ec, &pc)) {
                found = r;                      /* separated: its sign is known */
                break;
            }
        }
        expr_free(r);
        if (W >= Wmax) break;
    }
    (void)nbc_rec_take();
    g_numeric_cancel_bits = outer.cancel;
    g_numeric_cancel_left = outer.left;
    g_numeric_absorb_bits = outer.absorb;
    if (found) {
        expr_free(z);
        return numeric_round_result(found, spec);
    }
    /* Unresolved within $MaxExtraPrecision: the principal side, reported. */
    if (g_n_user && !g_nbc_warned) {
        double mep = 50.0;
        (void)numeric_max_extra_bits(&mep);
        char* str = expr_to_string((Expr*)orig);
        mth_message("N", "meprec",
            "Internal precision limit $MaxExtraPrecision = %g reached while evaluating %s.",
            mep, str ? str : "");
        free(str);
        g_nbc_warned = true;
    }
    Expr* r = nbc_set_component(z, axis, 0);
    expr_free(z);
    return r;
}

/* ---- the incomplete elliptic integrals' cuts (nbc_elliptic) -------------
 *
 * EllipticF[phi, m], EllipticE[phi, m] and EllipticPi[n, phi, m] are
 * evaluated through Carlson's forms (flint_num_bridge.c, nb_ell_*), whose
 * cuts are not in an argument but in two derived quantities,
 *
 *   y = 1 - m Sin[phi]^2   (all three)      p = 1 - n Sin[phi]^2   (Pi),
 *
 * each with its cut on (-oo, 0], and x = Cos[phi]^2, on its cut where Re phi
 * is an odd multiple of Pi/2 (EllipticF[ArcSin[2], m]: there the side picks
 * the quasi-period shift). An exact argument can put either exactly
 * there -- an antiderivative of 1/((x - 3) Sqrt[1 + x^3]) carries
 * EllipticPi[4/(1 + (-1)^(1/3)), ArcSin[Sqrt[(1 + (-1)^(1/3))/(1 + x)]], ..]
 * with p = (x - 3)/(x + 1) < 0 on -1 < x < 3 -- and the kernel recomputes y
 * and p from the rounded arguments, so the side came from the sign of a
 * rounding residue: N[.., 30] and N[.., 40] gave values that differ by a
 * residue of the integrand (0.46 - 1.49 I against -0.35 + 1.52 I). The
 * kernel cannot know an exact zero, so the side is decided here, as for the
 * argument cuts above: the quantity is built from the EXACT arguments, the
 * sign of its imaginary part asked of qqbar (zero -> on the cut -> the limit
 * from above, the kernel's convention), or, not algebraic, separated by
 * raising the precision of the quantity alone up to $MaxExtraPrecision.
 * Only a call whose numerical quantity is within the noise of the cut pays
 * for more than one evaluation of 1 - c Sin[phi]^2. */

/* 1 - c Sin[phi]^2, evaluated (exact or numerical arguments alike). */
static Expr* nbc_ell_quantity(const Expr* c, const Expr* phi) {
    Expr* sn[1] = { expr_copy((Expr*)phi) };
    Expr* sq[2] = { expr_new_function(expr_new_symbol(SYM_Sin), sn, 1), expr_new_integer(2) };
    Expr* tm[3] = { expr_new_integer(-1), expr_copy((Expr*)c),
                    expr_new_function(expr_new_symbol(SYM_Power), sq, 2) };
    Expr* pl[2] = { expr_new_integer(1), expr_new_function(expr_new_symbol(SYM_Times), tm, 3) };
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), pl, 2));
}

/* The numerical quantity z (1 - c Sin[phi]^2 at the numericalized
 * arguments) is ambiguous: its real part negative and its imaginary part
 * within the noise, or cancelled to an exact 0. */
static bool nbc_ell_ambiguous(const Expr* z) {
    if (!z) return false;
    if (z->type == EXPR_REAL || z->type == EXPR_MPFR) return nbc_sign(z) < 0;
    Expr *re, *im;
    if (!is_complex((Expr*)z, &re, &im)) return false;
    if (!(re->type == EXPR_REAL || re->type == EXPR_MPFR) || nbc_sign(re) >= 0) return false;
    if (im->type == EXPR_REAL && im->data.real == 0.0) return true;
    if (im->type == EXPR_MPFR && mpfr_zero_p(im->data.mpfr)) return true;
    return nbc_straddle(z, NBC_REAL_AXIS, 0.0, INFINITY, false, true);
}

/* The side (+1 / -1, as flint_num_elliptic_inc_sided takes it) of the exact
 * quantity 1 - c Sin[phi]^2: the sign of its imaginary part, 0 counting as
 * +1 (on the cut: the limit from above). */
static int nbc_ell_side(const Expr* c, const Expr* phi, NumericSpec spec) {
    Expr* q = nbc_ell_quantity(c, phi);
    if (!q) return 1;
    int sg = flint_qqbar_part_sign(q, 1);
    if (sg >= -1) {
        expr_free(q);
        return sg < 0 ? -1 : 1;
    }
    /* Not algebraic: the quantity alone, higher, until Im separates. Those
     * probes' cancellations are their own, not the pass's. */
    long b0 = numeric_spec_is_mpfr(spec) ? spec.bits : (long)DBL_MANT_DIG;
    long Wmax = b0 + numeric_max_extra_bits(NULL) + NUMERIC_GUARD_BITS;
    NbcRec outer = nbc_rec_take();
    int side = 0;
    for (long W = 2 * b0 > b0 + 64 ? 2 * b0 : b0 + 64; ; W *= 2) {
        if (W > Wmax) W = Wmax;
        if (W <= b0) break;
        NumericSpec w;
        w.mode = NUMERIC_MODE_MPFR;
        w.bits = W;
        Expr* r = numericalize_pass(q, w);
        Expr *re, *im;
        long ec, pc;
        if (r && is_complex(r, &re, &im) && nbc_num(im, &ec, &pc)
            && !nbc_straddle(r, NBC_REAL_AXIS, 0.0, 0.0, false, false))
            side = nbc_sign(im);
        expr_free(r);
        if (side != 0 || W >= Wmax) break;
    }
    (void)nbc_rec_take();
    g_numeric_cancel_bits = outer.cancel;
    g_numeric_cancel_left = outer.left;
    g_numeric_absorb_bits = outer.absorb;
    if (side == 0 && g_n_user && !g_nbc_warned) {
        double mep = 50.0;
        (void)numeric_max_extra_bits(&mep);
        char* str = expr_to_string(q);
        mth_message("N", "meprec",
            "Internal precision limit $MaxExtraPrecision = %g reached while evaluating %s.",
            mep, str ? str : "");
        free(str);
        g_nbc_warned = true;
    }
    expr_free(q);
    return side < 0 ? -1 : 1;
}

/* The incomplete integral's FLINT_ELL_* kind for the call e, or -1. */
static int nbc_ell_kind(const Expr* e) {
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return -1;
    const char* hn = h->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (n == 2 && hn == SYM_EllipticF) return FLINT_ELL_F;
    if (n == 2 && hn == SYM_EllipticE) return FLINT_ELL_E;
    if (n == 3 && hn == SYM_EllipticPi) return FLINT_ELL_PI;
    return -1;
}

/* The value of the incomplete elliptic call e (exact arguments; `na` its
 * numericalized ones) when y or p is within the noise of its cut, with the
 * side decided exactly; NULL otherwise (the ordinary evaluation is right). */
static Expr* nbc_elliptic(const Expr* e, Expr* const* na, int kind, NumericSpec spec) {
    size_t n = e->data.function.arg_count;
    bool any_complex = false;
    for (size_t i = 0; i < n; i++) {
        if (!nbc_is_number(na[i])) return NULL;
        if (is_complex(na[i], NULL, NULL)) any_complex = true;
    }
    if (!any_complex) return NULL;               /* real arguments: no residue */
    Expr* const* ea = e->data.function.args;
    for (size_t i = 0; i < n; i++)
        if (!nbc_exact(ea[i])) return NULL;      /* an inexact input carries its own side */
    const size_t ip = kind == FLINT_ELL_PI ? 1 : 0;   /* phi's position */
    Expr* one = expr_new_integer(1);
    Expr* zx = nbc_ell_quantity(one, na[ip]);        /* Cos[phi]^2 = 1 - Sin[phi]^2 */
    Expr* zy = nbc_ell_quantity(na[ip + 1], na[ip]);
    Expr* zp = kind == FLINT_ELL_PI ? nbc_ell_quantity(na[0], na[1]) : NULL;
    bool ax = nbc_ell_ambiguous(zx), ay = nbc_ell_ambiguous(zy), ap = nbc_ell_ambiguous(zp);
    expr_free(zx);
    expr_free(zy);
    expr_free(zp);
    Expr* v = NULL;
    if (ax || ay || ap) {
        int sx = ax ? nbc_ell_side(one, ea[ip], spec) : 0;
        int sy = ay ? nbc_ell_side(ea[ip + 1], ea[ip], spec) : 0;
        int sp = ap ? nbc_ell_side(ea[0], ea[1], spec) : 0;
        v = flint_num_elliptic_inc_sided(kind, kind == FLINT_ELL_PI ? na[0] : NULL,
                                         na[ip], na[ip + 1], sx, sy, sp);
    }
    expr_free(one);
    return v;
}

/* See the block comment above. `new_args` are the numericalized arguments of
 * the call `e` (a cut head); a straddling one is replaced in place. `before`
 * and `per_arg` are the cancellation records the argument loop took apart;
 * they are merged back into the pass's record, less whatever a replaced
 * argument no longer carries. */
static void nbc_settle_args(const Expr* e, Expr** new_args, size_t n, NumericSpec spec,
                            NbcRec before, const NbcRec* per_arg) {
    const Expr* h = e->data.function.head;
    NbcRec rec[2];
    for (size_t i = 0; i < n; i++) rec[i] = per_arg[i];
    for (size_t i = 0; i < n; i++) {
        Expr* z = new_args[i];
        if (!z) continue;
        double lo, hi;
        bool inside;
        if (z->type == EXPR_REAL || z->type == EXPR_MPFR) {
            /* A real value is ambiguous only when an addition producing it
             * kept under half its bits: an imaginary part that cancelled to
             * an exact 0. at this precision (Plus drops it), which may as
             * well have been a residue of either sign. Rare: an exact atom
             * or an ordinary real sum records no such loss. */
            long ex, prec;
            if (rec[i].left >= (long)DBL_MANT_DIG / 2 || !nbc_num(z, &ex, &prec)
                || rec[i].left >= prec / 2) continue;
            if (nbc_cut(h->data.symbol.name, n, i, new_args, &lo, &hi, &inside)
                != NBC_REAL_AXIS) continue;
            double t = nbc_double(z);
            if (!(inside ? (t >= lo && t <= hi) : (t <= lo || t >= hi))) continue;
            const Expr* orig = e->data.function.args[i];
            if (!nbc_has_complex(orig) || !nbc_exact(orig)) continue;
            new_args[i] = nbc_settle(orig, z, NBC_REAL_AXIS, spec, &rec[i]);
            continue;
        }
        /* the common case leaves here: a symbolic argument */
        if (z->type != EXPR_FUNCTION || z->data.function.head->type != EXPR_SYMBOL
            || z->data.function.head->data.symbol.name != SYM_Complex) continue;
        int axis = nbc_cut(h->data.symbol.name, n, i, new_args, &lo, &hi, &inside);
        if (axis == NBC_NONE) continue;
        if (!nbc_straddle(z, axis, lo, hi, inside, true)
            && !nbc_zero_straddle(z, axis, lo, hi, inside, rec[i].left)) continue;
        const Expr* orig = e->data.function.args[i];
        if (!nbc_exact(orig)) continue;     /* an inexact input carries its own side */
        new_args[i] = nbc_settle(orig, z, axis, spec, &rec[i]);
    }
    NbcRec all = nbc_rec_take();
    nbc_rec_merge(&all, before);
    for (size_t i = 0; i < n; i++) nbc_rec_merge(&all, rec[i]);
    g_numeric_cancel_bits = all.cancel;
    g_numeric_cancel_left = all.left;
    g_numeric_absorb_bits = all.absorb;
}
#endif /* USE_MPFR */

Expr* numericalize(const Expr* e, NumericSpec spec) {
    int saved = g_n_held_depth;
    bool saved_contagion = g_n_contagion;
    bool saved_user = g_n_user;
    g_n_held_depth = 0;
    g_n_contagion = false;
    g_n_user = g_n_user_pending;
    g_n_user_pending = false;
#ifdef USE_MPFR
    bool saved_warned = g_nbc_warned;
    if (g_n_user) g_nbc_warned = false;
#endif
    Expr* r = numericalize_top(e, spec);
#ifdef USE_MPFR
    if (g_n_user) g_nbc_warned = saved_warned;
#endif
    g_n_held_depth = saved;
    g_n_contagion = saved_contagion;
    g_n_user = saved_user;
    return r;
}

/* numericalize_machine_unplanned: machine-precision numericalization WITHOUT
 * the working-precision plan.  numericalize raises a machine request to MPFR
 * when an exact leaf could lose accuracy in conversion (any non-dyadic rational
 * |q| >= 2: 10/3 lifts the whole evaluation to ~119 bits), which is what N
 * promises.  A caller that only screens -- PossibleZeroQ's machine rung, whose
 * threshold is relative (2^-12) and which escalates any doubtful point up its
 * own MPFR ladder -- pays ~10x for nothing: on a 10k-leaf antiderivative
 * residual, 85 ms a point against a few. */
static Expr* numericalize_machine_unplanned_pass(const Expr* e, bool memo) {
    int saved = g_n_held_depth;
    bool saved_contagion = g_n_contagion;
    bool saved_user = g_n_user;
    g_n_held_depth = 0;
    g_n_contagion = false;
    g_n_user = false;
    Expr* r = numericalize_pass_memo(e, numeric_machine_spec(), memo);
    g_n_held_depth = saved;
    g_n_contagion = saved_contagion;
    g_n_user = saved_user;
    return r;
}

Expr* numericalize_machine_unplanned(const Expr* e) {
    return numericalize_machine_unplanned_pass(e, false);
}

/* numericalize_machine_unplanned with the pass's subexpression memo on (see
 * NMemo).  A machine pass normally runs without it, because an elementary
 * machine call costs about what the lookup does.  The zero test's sample
 * points are the exception: a derivative residual repeats its subtrees many
 * times over (the 10k-leaf residual of a 2F1 PDE answer holds 57 copies of
 * three Hypergeometric2F1 calls), and at a COMPLEX point those calls are not
 * elementary -- a complex machine 2F1 runs in arb, ~50 us a call.  The memo
 * keys on the exact subtree, the spec and the contagion mode, so a hit is the
 * value a re-evaluation would give: the result is unchanged. */
Expr* numericalize_machine_unplanned_memo(const Expr* e) {
    return numericalize_machine_unplanned_pass(e, true);
}

/* numericalize for an exact operand of an inexact Plus / Times: as above,
 * but with g_n_contagion on for the duration. */
static Expr* numericalize_contagion(const Expr* e, NumericSpec spec) {
    int saved = g_n_held_depth;
    bool saved_contagion = g_n_contagion;
    bool saved_user = g_n_user;
    g_n_held_depth = 0;
    g_n_contagion = true;
    g_n_user = false;
    Expr* r = numericalize_top(e, spec);
    g_n_held_depth = saved;
    g_n_contagion = saved_contagion;
    g_n_user = saved_user;
    return r;
}

/* One evaluation of `e` at `spec` with its own subexpression memo (see
 * NMemo) when `memo`, restoring the enclosing pass's memo afterwards. */
static Expr* numericalize_pass_memo(const Expr* e, NumericSpec spec, bool memo) {
    nmemo_push(memo);
    Expr* r = numericalize_rec(e, spec);
    nmemo_pop();
    return r;
}

static Expr* numericalize_pass(const Expr* e, NumericSpec spec) {
    /* Machine-precision passes run without the memo: a machine call costs
     * about what the lookup does, so only an arbitrary-precision pass gains
     * (numericalize_machine_unplanned_memo is the screening exception). */
#ifdef USE_MPFR
    return numericalize_pass_memo(e, spec, numeric_spec_is_mpfr(spec));
#else
    return numericalize_pass_memo(e, spec, false);
#endif
}

static Expr* numericalize_top(const Expr* e, NumericSpec spec) {
    if (!e) return NULL;

#ifndef USE_MPFR
    return numericalize_pass(e, spec);
#else
    const bool from_n = g_numeric_from_n;
    g_numeric_from_n = false;
    ExactScan s;
    memset(&s, 0, sizeof(s));
    scan_exact_leaves(e, &s);

    NumericSpec work;
    bool raised = numeric_plan_working_spec(&s, spec, &work);
    long saved_target = g_n_target_bits;
    g_n_target_bits = numeric_spec_is_mpfr(spec) ? spec.bits : 0;
    long saved_cancel = g_numeric_cancel_bits;
    long saved_left = g_numeric_cancel_left;
    long saved_absorb = g_numeric_absorb_bits;
    const long saved_cond = g_numeric_cond_bits;
    const bool saved_pole = g_numeric_cond_pole;
    g_numeric_cond_bits = 0;
    g_numeric_cond_pole = false;
    g_numeric_cancel_bits = 0;
    g_numeric_absorb_bits = 0;
    Expr* r = numericalize_pass(e, work);
    const long cond = g_numeric_cond_bits;
    long cancelled = g_numeric_cancel_bits;
    long absorbed = g_numeric_absorb_bits;
    /* Adaptive precision is the promise of the N builtin's N[expr, p] (the
     * capping mode is produced solely by N); internal working-precision
     * numericalizations keep a single evaluation. */
    /* The headroom a cancellation may use is what the working precision has
     * above p LESS the bits planned for amplification by a large exact leaf
     * or exponent: those are spent by the leaf, not available to the sum.
     * N[(1 + 10^-40)^(10^40) - E, 10] ran at 231 bits, 133 of them taken by
     * the power, and its 133-bit cancellation passed as "within the guard". */
    long amp = s.amplify_bits > s.power_amplify_bits ? s.amplify_bits : s.power_amplify_bits;
    if (amp < 0 || !raised) amp = 0;
    long headroom = (raised ? work.bits : spec.bits) - spec.bits - amp;
    if (headroom < 0) headroom = 0;
    /* A function call that amplified a rounded argument's error counts too
     * (g_numeric_cond_bits), against everything above p digits: 10 of the
     * guard bits a width carries (numeric.h) and all the plan added. */
    const bool ill = cond > 10 + (raised ? work.bits - spec.bits : 0);
    bool adaptive = spec.mode == NUMERIC_MODE_MPFR_CAP && spec.bits > 0 && r
        && ((expr_has_plus(e) && cancelled > headroom) || ill);   /* lost past the guard */
    Expr* r_raw = adaptive ? expr_copy(r) : NULL;   /* the result at W, unrounded */
    if (raised) r = numeric_round_result(r, spec);

    /* Adaptive precision (see the block comment above mpfr_agree_bits): only
     * an N[expr, p] whose expression cancelled pays for a second evaluation. */
    if (adaptive) {
        const long p = spec.bits;
        double mep_digits = 50.0;
        /* The budget is p + $MaxExtraPrecision (plus the guard) -- or the
         * first pass's own precision W0 when the plan already went above it
         * for the leaves (a large exact integer is converted at its full
         * width: 667 bits for a 10^200). The climb never passes it. */
        const long W0 = raised ? work.bits : p;
        long Wmax = p + numeric_max_extra_bits(&mep_digits) + NUMERIC_GUARD_BITS;
        if (Wmax < W0) Wmax = W0;
        /* $MaxPrecision bounds the working precision too: the constructors
         * clamp every pass to it, so passes above it would all be the same. */
        {
            double hi = numeric_max_precision();
            if (isfinite(hi)) {
                long hb = numeric_digits_to_bits(hi);
                if (hb < p) hb = p;
                if (Wmax > hb) Wmax = hb;
            }
        }
        /* The two most recent results, newest first, with their precisions
         * and pass cancellations; `first` is the shrink reference at the cap. */
        Expr* prev = r_raw;  long Wp = raised ? work.bits : p;
        long Lp = ill && cond > cancelled ? cond : cancelled;
        long Ap = absorbed;
        Expr* prev2 = NULL;  long Wp2 = 0;
        Expr* first = expr_copy(r_raw);
        /* The previous comparison's agreement (as whole numbers). The
         * extrapolation adaptive_good_bits makes assumes a fixed loss, i.e. an
         * agreement that grows with the precision of the passes compared;
         * where it did not grow at all (the results agree on the same 80 bits
         * at 787, 890 and 954 bits), the passes are stable without being
         * right -- N[D[P, m] - rho /. m -> 7/10, 30] agreed with itself on a
         * wrong -0.15727953307908341438013 -- and the verdict at the cap may
         * claim only what they agree on. An agreement that did grow keeps its
         * extrapolation. */
        long Aprev = -1;
        bool compared = false;
        while (prev) {
            long W2 = Wp + 64;
            if (Lp < Wp) {                       /* a measured loss: go where it is covered */
                if (p + amp + Lp + 32 > W2) W2 = p + amp + Lp + 32;
            } else {
                /* cancelled to zero: double the extra precision -- or, when
                 * an addition of the pass absorbed an operand whole, go where
                 * that operand is seen (Exp[x] (Exp[1/x - Exp[-x]] -
                 * Exp[1/x]) at x = 1000: the E^-1000 that 1/x absorbed is the
                 * whole answer; one step to ~1500 bits instead of five
                 * doublings) */
                if (Wp - p > 64) W2 = Wp + (Wp - p);
                if (Ap > 0 && p + amp + Ap + 64 > W2) W2 = p + amp + Ap + 64;
            }
            /* the pass at the cap is compared with one 64 bits below it */
            if (W2 > Wmax - 64 && Wp < Wmax - 64) W2 = Wmax - 64;
            if (W2 > Wmax) W2 = Wmax;
            if (W2 <= Wp) {
                /* No room above the first pass: the budget is already spent
                 * (the plan's W0 reached it -- N[D[P, m] - rho /. m -> 7/10,
                 * 30] starts at 787 bits for its 10^160 coefficients -- or
                 * $MaxExtraPrecision = 0, or $MaxPrecision). The loop used to
                 * stop here and return the uncertified first pass silently:
                 * -0.157... = -rho for that exact zero, printed with all 30
                 * digits. Judge it instead, exactly as at the cap, against one
                 * pass 64 bits BELOW it (within the budget), and say so. */
                if (!compared) {
                    bool vanished = false, unsettled = true;
                    long Wl = Wp - 64;
                    Expr* low = NULL;
                    if (Wl >= p) {
                        NumericSpec wl = work; wl.bits = Wl;
                        g_numeric_cancel_bits = 0;
                        g_numeric_cancel_left = LONG_MAX;
                        g_numeric_absorb_bits = 0;
                        g_numeric_cond_bits = 0;
                        g_numeric_cond_pole = false;
                        g_numeric_reevaluations++;
                        low = numericalize_pass(e, wl);
                        if (g_numeric_cancel_bits > cancelled) cancelled = g_numeric_cancel_bits;
                        if (low && !expr_has_nonfinite_real(low)
                            && !expr_has_overflow_or_indeterminate(low)) {
                            unsettled = false;
                            /* No extrapolation: one pair of passes cannot
                             * show the agreement growing with precision. No
                             * "shrinking to zero" either (`first` = the pass
                             * itself, no total-cancel): noise from a 10^200
                             * leaf shrinks from the lower pass to this one
                             * exactly as an algebraic zero's residue does,
                             * and N[10^200 (r^3 - 4 r - 1) + 1, 30] is 1.
                             * Only two exact zeros make a zero. */
                            Expr* z = expr_cap_verdict(prev, low, prev, 64, p, false, false,
                                                       &vanished, &unsettled);
                            expr_free(prev);
                            prev = z;
                            if (g_numeric_cond_pole) unsettled = true;
                        }
                    }
                    expr_free(low);
                    if (unsettled || (vanished && from_n)) {
                        char* str = expr_to_string((Expr*)e);
                        mth_message("N", "meprec",
                            "Internal precision limit $MaxExtraPrecision = %g reached while evaluating %s.",
                            mep_digits, str ? str : "");
                        free(str);
                    }
                }
                break;
            }
            NumericSpec w = work; w.bits = W2;   /* work's mode: CAP keeps inexact leaves as they are */
            g_numeric_cancel_bits = 0;
            g_numeric_cancel_left = LONG_MAX;
            g_numeric_absorb_bits = 0;
            g_numeric_cond_bits = 0;
            g_numeric_cond_pole = false;
            g_numeric_reevaluations++;
            Expr* cur = numericalize_pass(e, w);
            long Lc = g_numeric_cancel_bits;
            long Kc = g_numeric_cancel_left;
            long Ac = g_numeric_absorb_bits;
            if (Lc > cancelled) cancelled = Lc;
            if (Ac > absorbed) absorbed = Ac;
            if (ill && g_numeric_cond_bits > Lc) Lc = g_numeric_cond_bits;
            if (!cur) break;
            /* A higher precision that comes back WORSE (a kernel that fails
             * there: N[BarnesG[37/10], 80] was Overflow[]) ends the climb on
             * the last good result instead of chasing it to the cap. */
            if ((expr_has_nonfinite_real(cur) || expr_has_overflow_or_indeterminate(cur))
                && !(expr_has_nonfinite_real(prev) || expr_has_overflow_or_indeterminate(prev))) {
                expr_free(cur);
                break;
            }
            /* compare with the newest result at least 32 bits lower */
            const Expr* ref = prev;  long Wr = Wp;
            if (W2 - Wp < 32 && prev2) { ref = prev2; Wr = Wp2; }
            long gap = W2 - Wr;
            long good = adaptive_good_bits(expr_agree_bits(cur, ref, false), gap);
            long Aunit = expr_agree_bits(cur, ref, true);
            bool extrap = !compared || Aprev < 0 || Aunit < 0
                       || Aunit >= (1L << 29) || Aunit > Aprev;
            compared = true;
            if (good >= p && Kc >= p + amp) {     /* certified: p good digits */
                expr_free(prev);
                prev = cur;
                break;
            }
            if (W2 >= Wmax) {                    /* at the cap */
                bool vanished = false, unsettled = false;
                Expr* z = expr_cap_verdict(cur, ref, first, gap, p, Kc <= 16, extrap,
                                           &vanished, &unsettled);
                /* Overflow[] / Indeterminate at the cap is a division by a
                 * difference that cancelled to zero at every precision tried
                 * (f[g[x]]/g[f[x]] at x deep in the cancellation): it is not
                 * an answer either. */
                if (expr_has_nonfinite_real(cur) || expr_has_overflow_or_indeterminate(cur)
                    || g_numeric_cond_pole)
                    unsettled = true;
                expr_free(cur);
                expr_free(prev);
                prev = z;
                /* (once: a branch-cut side left undecided in a pass has
                 * already said so, naming the argument -- nbc_settle) */
                if ((unsettled || (vanished && from_n)) && !g_nbc_warned) {
                    char* str = expr_to_string((Expr*)e);
                    mth_message("N", "meprec",
                        "Internal precision limit $MaxExtraPrecision = %g reached while evaluating %s.",
                        mep_digits, str ? str : "");
                    free(str);
                }
                break;
            }
            expr_free(prev2);
            prev2 = prev;  Wp2 = Wp;
            prev = cur;    Wp = W2;  Lp = Lc;  Ap = Ac;
            Aprev = Aunit;
        }
        expr_free(prev2);
        expr_free(first);
        if (prev) {
            expr_free(r);
            r = numeric_round_result(prev, spec);
        }
    }
    g_n_target_bits = saved_target;
    g_numeric_cond_bits = saved_cond;
    g_numeric_cond_pole = saved_pole;
    /* an enclosing numericalization sees the worst cancellation of any pass */
    g_numeric_cancel_bits = saved_cancel > cancelled ? saved_cancel : cancelled;
    if (saved_left < g_numeric_cancel_left) g_numeric_cancel_left = saved_left;
    g_numeric_absorb_bits = saved_absorb > absorbed ? saved_absorb : absorbed;

    /* A machine double has a 53-bit mantissa but only a ~1e308 exponent
     * range, so Exp[1000] flushes to inf and Exp[-1000] to zero even though
     * a machine *number* (mantissa + arbitrary exponent, as N[1001!]
     * already returns) represents both fine. When that happens, and the
     * input itself held no infinity or zero to explain it, recompute once
     * in MPFR and keep the answer only if it is genuinely better. Fires
     * only on a degenerate result, so the normal path pays nothing. */
    if (spec.mode == NUMERIC_MODE_MACHINE && s.has_call && !s.has_infinity) {
        /* A raw Inf/NaN, or the Overflow[]/Indeterminate the net rewrote one
         * into, both signal a machine overflow that MPFR may resolve. An MPFR
         * leaf in a machine-mode result likewise means a head already promoted
         * an overflow internally (Exp[1000.] -> 1.97*10^434): recompute from the
         * exact form at working precision, since a head that promoted a *rounded*
         * machine argument (E^1000 as (2.718...53-bit)^1000) is less accurate
         * than deriving E to full precision here. */
        bool inf  = expr_has_nonfinite_real(r) || expr_has_overflow_or_indeterminate(r)
                 || expr_has_extended_range_real(r);
        bool zero = !inf && !s.has_zero && expr_has_zero_real(r);
        if (inf || zero) {
            NumericSpec retry = spec;
            retry.mode = NUMERIC_MODE_MPFR;
            retry.bits = (raised && work.bits > (long)DBL_MANT_DIG + NUMERIC_GUARD_BITS)
                       ? work.bits : (long)DBL_MANT_DIG + NUMERIC_GUARD_BITS;
            Expr* alt = numeric_round_result(numericalize_rec(e, retry), spec);
            bool better = alt && !expr_has_nonfinite_real(alt)
                       && !expr_has_overflow_or_indeterminate(alt)
                       && (inf || !expr_has_zero_real(alt));
            if (better) {
                expr_free(r);
                return alt;
            }
            expr_free(alt);
        }
    }
    /* N[Underflow[]] is the machine 0. (numericalize_rec), and that holds for
     * an Underflow[] the evaluation PRODUCED as well as one it was handed:
     * N[Erfc[10^20]] evaluates Erfc[1.*10^20] to Underflow[], which must come
     * back 0. -- as N[Erfc[10^40]] already did, through the raised MPFR pass
     * and the rounding back to machine.  The reference answers 0. for both;
     * only N[..., p] keeps Underflow[] (MPFR's range is what it ran out of).
     * The N builtin's answer only (from_n): an internal machine numericalization
     * -- Equal's, the zero tests' -- must keep the surrogate, or
     * Underflow[] == E^(-10^10) would decide True on two flushed zeros. */
    if (from_n && spec.mode == NUMERIC_MODE_MACHINE && r && expr_has_underflow(r)) {
        Expr* z = numericalize_pass(r, spec);
        if (z) { expr_free(r); r = z; }
    }
    return r;
#endif
}

/* ------------------------------------------------------------------------
 *  Inexact contagion
 *
 *  Mathematica's Plus / Times numericalize exact parts (Pi, E, Sqrt[2], …)
 *  whenever any other summand / factor is inexact. Without this rule the
 *  user sees `1. Pi` frozen as `1. Pi` instead of `3.14159`. The helper
 *  below is shared so Plus and Times stay in sync and future numeric
 *  heads can opt in with one call.
 * ---------------------------------------------------------------------- */

bool arg_is_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
    if (expr_max_mpfr_prec(e) > 0) return true;
#endif
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        if (re && re->type == EXPR_REAL) return true;
        if (im && im->type == EXPR_REAL) return true;
    }
    return false;
}

/* True iff the inexact content of `e` is machine precision — i.e. there
 * is an EXPR_REAL somewhere (possibly inside Complex[...]) and no MPFR
 * value alongside. MachinePrecision wins contagion: mixing `1.` (double)
 * with `1.0`50` (MPFR) must collapse to machine, not preserve 50 digits. */
static bool arg_has_machine_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        if (re && re->type == EXPR_REAL) return true;
        if (im && im->type == EXPR_REAL) return true;
    }
    return false;
}

bool numeric_contagion_args(Expr* const* args, size_t n, Expr** out) {
    if (!args || n == 0) return false;

    bool any_inexact = false;
    bool any_machine = false;
    bool all_plain_real = true;   /* every arg already a bare machine double? */
#ifdef USE_MPFR
    long min_mpfr_prec = 0;  /* 0 = not yet observed */
#endif
    for (size_t i = 0; i < n; i++) {
        if (args[i]->type != EXPR_REAL) all_plain_real = false;
        if (arg_is_inexact(args[i])) {
            any_inexact = true;
            if (arg_has_machine_real(args[i])) any_machine = true;
#ifdef USE_MPFR
            long p = expr_max_mpfr_prec(args[i]);
            if (p > 0 && (min_mpfr_prec == 0 || p < min_mpfr_prec)) {
                min_mpfr_prec = p;
            }
#endif
        }
    }
    if (!any_inexact) return false;
    /* Fast path for the dominant case in tight float loops: every operand is
     * already a bare machine double, so contagion has nothing exact to
     * numericalize and would only clone each real into an identical one. Skip
     * the output array and the per-arg allocations entirely. */
    if (all_plain_real) return false;

    /* Precision contagion follows Mathematica: the *lowest* precision
     * among inexact operands wins. MachinePrecision is the floor — any
     * EXPR_REAL collapses the result to machine even alongside MPFR
     * values carrying more digits. With only MPFR operands, pick the
     * minimum MPFR precision so e.g. 1.0`50 + 1.0`20 lands at 20 digits
     * rather than preserving the 50-digit operand. */
    NumericSpec spec = numeric_machine_spec();   /* numericalize_contagion below */
#ifndef USE_MPFR
    (void)any_machine;                           /* read only by the MPFR arm */
#endif
#ifdef USE_MPFR
    if (!any_machine && min_mpfr_prec > 0) {
        spec.mode = NUMERIC_MODE_MPFR;
        spec.bits = min_mpfr_prec;
    }
#endif

    /* Only the numeric arguments take the inexact precision, as in the
     * reference: 1.5 + Pi + a is 4.64159 + a, but 1.5 - a stays 1.5 - a (not
     * 1.5 - 1.0 a), 1.5 + a - a is 1.5, and 1.5 (2 + a) and 1.5 + Sqrt[2] a
     * keep their exact parts. */
    for (size_t i = 0; i < n; i++) {
        const Expr* a = args[i];
        /* Machine contagion of a plain number has one answer, the correctly
         * rounded double, and needs none of numericalize's machinery (exact-
         * leaf scan, working-precision plan, memo push): {2, 1} - {0.5, 0.1}
         * spent most of its 1.8 us there, per element. An Integer is (double)v
         * (round to nearest, as leaf_from_integer); p/q with |p|, |q| <= 2^53
         * is one IEEE division of exact operands, i.e. correctly rounded, as
         * the planned path's MPFR quotient rounded to a double is. */
        if (spec.mode == NUMERIC_MODE_MACHINE) {
            if (a->type == EXPR_REAL) { out[i] = expr_copy((Expr*)a); continue; }
            if (a->type == EXPR_INTEGER) { out[i] = expr_new_real((double)a->data.integer); continue; }
            if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2 &&
                a->data.function.head->type == EXPR_SYMBOL &&
                a->data.function.head->data.symbol.name == SYM_Rational &&
                a->data.function.args[0]->type == EXPR_INTEGER &&
                a->data.function.args[1]->type == EXPR_INTEGER) {
                const int64_t p = a->data.function.args[0]->data.integer;
                const int64_t q = a->data.function.args[1]->data.integer;
                const int64_t lim = INT64_C(1) << 53;
                if (q != 0 && p >= -lim && p <= lim && q >= -lim && q <= lim) {
                    out[i] = expr_new_real((double)p / (double)q);
                    continue;
                }
            }
        }
        out[i] = expr_is_numeric_quantity(a) ? numericalize_contagion(a, spec)
                                             : expr_copy((Expr*)a);
    }
    return true;
}

/* ------------------------------------------------------------------------
 *  Mixed exact/inexact arguments of a numeric builtin
 *
 *  Zeta[2., Sqrt[2]] is a machine number in the reference, exactly as
 *  Sin[2.] is: a numeric builtin given an inexact argument numericalizes its
 *  exact numeric arguments to the inexact one's precision. Plus / Times do
 *  that in their own contagion pass; every other head used to stay
 *  unevaluated, because each one's numeric path tests "all arguments are
 *  numbers". numeric_mixed_args_call() supplies the rule once, for every
 *  NumericFunction builtin, from the evaluator (step 5 of evaluate_step).
 * ---------------------------------------------------------------------- */

/* Rational[p, q], or Complex[a, b] with integer / rational parts. */
static bool mixed_is_rational_atom(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return true;
    if (h != SYM_Complex || e->data.function.arg_count != 2) return false;
    return mixed_is_rational_atom(e->data.function.args[0]) &&
           mixed_is_rational_atom(e->data.function.args[1]);
}

/* Classify the leaves of one argument: a number (inexact or exact), a numeric
 * quantity (Sqrt[2], Pi, Gamma[1/3]: exact), or a List of those. Returns false
 * on anything else (a symbol, a string, a rule), which ends the attempt. */
static bool mixed_arg_scan(const Expr* e, bool* any_inexact, bool* any_exact,
                           bool* any_machine, long* min_bits, int depth) {
    if (e->type == EXPR_REAL) { *any_inexact = true; *any_machine = true; return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        long p = (long)mpfr_get_prec(e->data.mpfr);
        if (*min_bits == 0 || p < *min_bits) *min_bits = p;
        *any_inexact = true;
        return true;
    }
#endif
    /* Integers, rationals and exact Gaussian rationals are already what every
     * numeric path accepts beside a real (and often a structural index:
     * BesselJ's order, ProductLog's branch), so they neither trigger the
     * rewrite nor change under it. Only an irrational numeric quantity does. */
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type != EXPR_FUNCTION) {
        if (e->type == EXPR_SYMBOL && expr_is_numeric_quantity(e)) { *any_exact = true; return true; }
        return false;
    }
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im) || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_List) {
        if (arg_is_inexact(e)) {
            if (arg_has_machine_real(e)) *any_machine = true;
#ifdef USE_MPFR
            long p = numeric_min_inexact_bits(e);
            if (p > 0 && !arg_has_machine_real(e) && (*min_bits == 0 || p < *min_bits)) *min_bits = p;
#endif
            /* A compound holding an inexact leaf (Sqrt[2.]-style residue an
             * earlier pass left) is not a number; leave it alone. */
            if (!is_complex((Expr*)e, &re, &im)) return false;
            *any_inexact = true;
            return true;
        }
        if (mixed_is_rational_atom(e)) return true;
        if (!expr_is_numeric_quantity(e)) return false;
        *any_exact = true;
        return true;
    }
    /* A List argument (HypergeometricPFQ's parameter lists): its leaves count. */
    if (depth > 4) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!mixed_arg_scan(e->data.function.args[i], any_inexact, any_exact,
                            any_machine, min_bits, depth + 1))
            return false;
    return true;
}

static bool mixed_is_list(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* True iff every leaf of `e` is an inexact number or a rational atom: nothing
 * left for the rewrite to convert (and the retry's postcondition). */
static bool mixed_arg_settled(const Expr* e) {
    if (e->type == EXPR_REAL || mixed_is_rational_atom(e)) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) return arg_is_inexact(e);
    if (!mixed_is_list(e)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!mixed_arg_settled(e->data.function.args[i])) return false;
    return true;
}

/* N of one argument, leaf by leaf through Lists so a rational parameter
 * beside the irrational one keeps its exact form. */
static Expr* mixed_numericalize(const Expr* e, NumericSpec spec) {
    if (mixed_arg_settled(e)) return expr_copy((Expr*)e);
    if (!mixed_is_list(e)) return numericalize(e, spec);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    if (!a) return NULL;
    for (size_t i = 0; i < n; i++) {
        a[i] = mixed_numericalize(e->data.function.args[i], spec);
        if (!a[i]) {
            for (size_t j = 0; j < i; j++) expr_free(a[j]);
            free(a);
            return NULL;
        }
    }
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

Expr* numeric_mixed_args_call(const Expr* call, uint32_t attrs) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    size_t n = call->data.function.arg_count;
    if (n < 2) return NULL;
    /* Cheap gate first: this runs on every declined NumericFunction call
     * (Power[x, 2], ...), and an inexact argument can only be a top-level
     * Real / MPFR, a Complex, or sit inside a List. */
    bool candidate = false;
    for (size_t i = 0; i < n && !candidate; i++) {
        const Expr* a = call->data.function.args[i];
        if (a->type == EXPR_REAL) candidate = true;
#ifdef USE_MPFR
        else if (a->type == EXPR_MPFR) candidate = true;
#endif
        else if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
                 (a->data.function.head->data.symbol.name == SYM_Complex ||
                  a->data.function.head->data.symbol.name == SYM_List))
            candidate = true;
    }
    if (!candidate) return NULL;
    bool any_inexact = false, any_exact = false, any_machine = false;
    long min_bits = 0;
    for (size_t i = 0; i < n; i++) {
        if ((i == 0 && (attrs & ATTR_NHOLDFIRST)) || (i > 0 && (attrs & ATTR_NHOLDREST)))
            continue;
        if (!mixed_arg_scan(call->data.function.args[i], &any_inexact, &any_exact,
                            &any_machine, &min_bits, 0))
            return NULL;
    }
    if (!any_inexact || !any_exact) return NULL;

    /* The lowest precision governs, and machine precision is the floor. */
    NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
    if (!any_machine && min_bits > 0) {
        spec.mode = NUMERIC_MODE_MPFR_CAP;
        spec.bits = min_bits;
    }
#else
    (void)min_bits;
#endif
    Expr** args = (Expr**)malloc(n * sizeof(Expr*));
    if (!args) return NULL;
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = call->data.function.args[i];
        bool held = (i == 0 && (attrs & ATTR_NHOLDFIRST)) || (i > 0 && (attrs & ATTR_NHOLDREST));
        if (held || mixed_arg_settled(a)) { args[i] = expr_copy((Expr*)a); continue; }
        args[i] = mixed_numericalize(a, spec);
        if (!args[i] || !mixed_arg_settled(args[i])) {
            if (!args[i]) args[i] = expr_copy((Expr*)a);
            ok = false;
        }
    }
    if (!ok) {
        for (size_t i = 0; i < n; i++) expr_free(args[i]);
        free(args);
        return NULL;
    }
    Expr* out = expr_new_function(expr_copy(call->data.function.head), args, n);
    free(args);
    return out;
}

/* ------------------------------------------------------------------------
 *  Precision argument parsing
 *
 *  N[expr]                   → machine precision
 *  N[expr, MachinePrecision] → machine precision
 *  N[expr, n] with Integer n → MPFR at n decimal digits (Phase 2)
 *
 *  Returns true on success and fills *out_spec. If the precision value is
 *  symbolic or non-numeric, returns false and the caller should keep the
 *  expression unevaluated (builtin returns NULL).
 * ---------------------------------------------------------------------- */
static bool parse_precision_arg(const Expr* prec, NumericSpec* out_spec) {
    /* MachinePrecision symbol → machine mode. */
    if (prec->type == EXPR_SYMBOL
        && prec->data.symbol.name == SYM_MachinePrecision) {
        *out_spec = numeric_machine_spec();
        return true;
    }

    /* Numeric prec → MPFR when available, otherwise warn + fall back. */
    int64_t rn, rd;
    double digits = 0.0;
    if (prec->type == EXPR_INTEGER) {
        digits = (double)prec->data.integer;
    } else if (prec->type == EXPR_REAL) {
        digits = prec->data.real;
    } else if (is_rational((Expr*)prec, &rn, &rd)) {
        digits = (double)rn / (double)rd;
    } else {
        return false;  /* symbolic / unknown — keep unevaluated */
    }

    if (!(digits > 0.0)) {
        /* A non-positive precision was left unevaluated in silence
         * (numeric-tower review D7); say why. Through the funnel, so Quiet
         * and Check see it. The call stays unevaluated. */
        mth_message("N", "precbd",
                    "Requested precision %g is not a positive real number.", digits);
        return false;
    }
    digits = numeric_bound_requested_precision("N", digits);   /* $Min/$MaxPrecision */

#ifdef USE_MPFR
    /* N[expr, p] caps inexact leaves at their existing precision — it never
     * manufactures digits. NUMERIC_MODE_MPFR_CAP encodes that; SetPrecision /
     * SetAccuracy (their own parsers) use plain NUMERIC_MODE_MPFR and pad up. */
    out_spec->mode = NUMERIC_MODE_MPFR_CAP;
    out_spec->bits = numeric_digits_to_bits(digits);
    return true;
#else
    /* Phase 1 fallback: emit a one-shot warning, then use machine. */
    static bool warned = false;
    if (!warned) {
        mth_message("N", "prec", "arbitrary precision unavailable in this build (USE_MPFR=0); using machine precision.");
        warned = true;
    }
    *out_spec = numeric_machine_spec();
    return true;
#endif
}

/* ------------------------------------------------------------------------
 *  Builtin: N
 * ---------------------------------------------------------------------- */
/* ------------------------------------------------------------------------
 *  N[array] -> packed float64, directly.
 *
 * N of a large exact rectangular array (a transition matrix of Rationals, an
 * Integer table) is the common first step of every numeric linear-algebra
 * workload: N[P] then MatrixPower / Dot / LinearSolve. The generic path walks
 * it as an expression -- the exact-leaf scan, the working-precision plan, one
 * boxed Real per element -- and hands back an UNPACKED List, so every consumer
 * then repacks it (216k elements: 13.5 ms for N, ~3 ms more per repack).
 *
 * A rectangular List whose leaves are all machine-convertible numbers --
 * Integer, Rational of two int64s, machine Real -- has exactly one answer per
 * element, the correctly rounded double, and needs no plan: write it straight
 * into a float64 buffer. The doubles are bit-identical to the scalar path's
 * (an int64 -> double conversion rounds to nearest; p/q with |p|, |q| <= 2^53
 * is one correctly rounded IEEE division of exact operands; anything wider goes
 * through the same mpq rounding the scalar Rational branch uses). Any other leaf
 * (a bigint, Pi, a symbol, an MPFR number, a ragged row) declines, and so does
 * an array under the packing threshold (ndbuild_open returns NULL): the generic
 * path then runs unchanged.
 * ---------------------------------------------------------------------- */
#define N_PACK_MAX_RANK 16

/* Shape of a rectangular nested List, read off its first elements; 0 if `e`
 * is not a List. Full rectangularity is checked while filling. */
static int n_pack_shape(const Expr* e, int64_t* dims) {
    int rank = 0;
    while (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List) {
        if (rank == N_PACK_MAX_RANK || e->data.function.arg_count == 0) return 0;
        dims[rank++] = (int64_t)e->data.function.arg_count;
        e = e->data.function.args[0];
    }
    return rank;
}

/* One leaf to its correctly rounded double; false declines. */
static bool n_pack_leaf(const Expr* x, double* out, bool* exact) {
    if (x->type == EXPR_INTEGER) { *out = (double)x->data.integer; *exact = true; return true; }
    if (x->type == EXPR_REAL)    { *out = x->data.real; return true; }
    if (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
        x->data.function.head->data.symbol.name == SYM_Rational &&
        x->data.function.arg_count == 2 &&
        x->data.function.args[0]->type == EXPR_INTEGER &&
        x->data.function.args[1]->type == EXPR_INTEGER) {
        const int64_t p = x->data.function.args[0]->data.integer;
        const int64_t q = x->data.function.args[1]->data.integer;
        const int64_t lim = INT64_C(1) << 53;
        if (q == 0) return false;
        if (p >= -lim && p <= lim && q >= -lim && q <= lim) {
            *out = (double)p / (double)q;
        } else {
            mpq_t r;
            /* No mpq_init: expr_to_mpz initialises its target (as in the
             * scalar Rational branch). */
            expr_to_mpz(x->data.function.args[0], mpq_numref(r));
            expr_to_mpz(x->data.function.args[1], mpq_denref(r));
            mpq_canonicalize(r);
            *out = numeric_mpq_to_double(r);
            mpq_clear(r);
        }
        *exact = true;
        return true;
    }
    return false;
}

static bool n_pack_fill(const Expr* e, int level, int rank, const int64_t* dims,
                        double* buf, size_t* pos, bool* exact) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_List ||
        (int64_t)e->data.function.arg_count != dims[level])
        return false;
    Expr* const* a = e->data.function.args;
    const size_t n = e->data.function.arg_count;
    if (level == rank - 1) {
        for (size_t i = 0; i < n; i++)
            if (!n_pack_leaf(a[i], &buf[(*pos)++], exact)) return false;
        return true;
    }
    for (size_t i = 0; i < n; i++)
        if (!n_pack_fill(a[i], level + 1, rank, dims, buf, pos, exact)) return false;
    return true;
}

/* The packed float64 N of `e`, or NULL (not a convertible rectangular array,
 * nothing exact in it, or under the packing threshold). */
static Expr* n_pack_exact_array(const Expr* e) {
    int64_t dims[N_PACK_MAX_RANK];
    const int rank = n_pack_shape(e, dims);
    if (rank == 0) return NULL;
    /* The leaf level must hold numbers, not more Lists of a ragged depth:
     * n_pack_fill checks each one, so only the shape is needed here. */
    void* raw = NULL;
    Expr* node = ndbuild_open(rank, dims, NDT_FLOAT64, &raw);
    if (!node) return NULL;
    size_t pos = 0;
    bool exact = false;
    if (!n_pack_fill(e, 0, rank, dims, (double*)raw, &pos, &exact) || !exact) {
        /* Partially (or fully, all-Real) written: this node never escapes.
         * An all-machine-Real List is already N's answer -- the generic path
         * returns it as it stands rather than re-presenting it. */
        expr_free(node);
        return NULL;
    }
    return node;
}

Expr* builtin_n(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    const size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;

    NumericSpec spec = numeric_machine_spec();
    if (argc == 2) {
        const Expr* p = res->data.function.args[1];
        /* N[expr, {p, a}]: a precision goal and an accuracy goal. The
         * precision goal decides (N[Pi, {MachinePrecision, MachinePrecision}]
         * is machine Pi, N[Pi, {20, 20}] has 20 digits); an Infinity
         * precision goal leaves the accuracy goal, used as the digit count. */
        if (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
            p->data.function.head->data.symbol.name == SYM_List && p->data.function.arg_count == 2) {
            const Expr* pg = p->data.function.args[0];
            if (pg->type == EXPR_SYMBOL && pg->data.symbol.name == SYM_Infinity)
                pg = p->data.function.args[1];
            p = pg;
        }
        if (!parse_precision_arg(p, &spec)) {
            return NULL;  /* non-numeric precision → remain unevaluated */
        }
        /* A width no memory can hold even once (N[Pi, 99999999999999]: 41 TB
         * per number) is General::nomem up front; it used to reach the GMP
         * allocator and abort the process. */
        if (spec.mode != NUMERIC_MODE_MACHINE && !mth_bigint_bits_ok((double)spec.bits))
            return mth_nomem_abort();
    }
    /* One-argument N[expr] keeps the machine spec: Mathematica's N[expr]
     * targets machine precision even when expr is already an approximate
     * arbitrary-precision number, so N[N[Pi, 100]] comes back at machine
     * precision (see numericalize's EXPR_MPFR branch). Use the two-argument
     * N[expr, p] to request a specific number of digits. */

    /* Ownership: Mathilda evaluator frees `res` after a non-NULL return
     * (see eval.c around the builtin dispatch site), so we must NOT free
     * it ourselves. Returning NULL means "keep `res` unevaluated" — the
     * evaluator retains ownership in that path. */
    if (spec.mode == NUMERIC_MODE_MACHINE) {
        Expr* packed = n_pack_exact_array(res->data.function.args[0]);
        if (packed) return packed;
    }
    g_numeric_from_n = true;
    g_n_user_pending = true;
    Expr* out = numericalize(res->data.function.args[0], spec);
    g_numeric_from_n = false;
    g_n_user_pending = false;
    return out;
}

/* ------------------------------------------------------------------------
 *  Phase-2 MPFR fillers (stubs — implemented alongside the EXPR_MPFR work).
 * ---------------------------------------------------------------------- */
#ifdef USE_MPFR
static void fill_mpfr_pi(mpfr_t out, mpfr_prec_t bits) {
    mpfr_set_prec(out, bits);
    mpfr_const_pi(out, MPFR_RNDN);
}
static void fill_mpfr_e(mpfr_t out, mpfr_prec_t bits) {
    mpfr_set_prec(out, bits);
    mpfr_t one; mpfr_init2(one, bits); mpfr_set_ui(one, 1, MPFR_RNDN);
    mpfr_exp(out, one, MPFR_RNDN);
    mpfr_clear(one);
}
static void fill_mpfr_eulergamma(mpfr_t out, mpfr_prec_t bits) {
    mpfr_set_prec(out, bits);
    mpfr_const_euler(out, MPFR_RNDN);
}
static void fill_mpfr_catalan(mpfr_t out, mpfr_prec_t bits) {
    mpfr_set_prec(out, bits);
    mpfr_const_catalan(out, MPFR_RNDN);
}
static void fill_mpfr_goldenratio(mpfr_t out, mpfr_prec_t bits) {
    /* phi = (1 + sqrt(5)) / 2. Compute at bits + 20 guard then round. */
    mpfr_prec_t guard = bits + 20;
    mpfr_t tmp; mpfr_init2(tmp, guard);
    mpfr_set_ui(tmp, 5, MPFR_RNDN);
    mpfr_sqrt(tmp, tmp, MPFR_RNDN);
    mpfr_add_ui(tmp, tmp, 1, MPFR_RNDN);
    mpfr_div_ui(tmp, tmp, 2, MPFR_RNDN);
    mpfr_set_prec(out, bits);
    mpfr_set(out, tmp, MPFR_RNDN);
    mpfr_clear(tmp);
}
static void fill_mpfr_machineprecision(mpfr_t out, mpfr_prec_t bits) {
    mpfr_t t;
    mpfr_init2(t, bits + 16);
    mpfr_set_ui(t, 2, MPFR_RNDN);
    mpfr_log10(t, t, MPFR_RNDN);
    mpfr_mul_ui(t, t, (unsigned long)DBL_MANT_DIG, MPFR_RNDN);
    mpfr_set(out, t, MPFR_RNDN);
    mpfr_clear(t);
}

static void fill_mpfr_degree(mpfr_t out, mpfr_prec_t bits) {
    mpfr_prec_t guard = bits + 10;
    mpfr_t pi; mpfr_init2(pi, guard);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_prec(out, bits);
    mpfr_div_ui(out, pi, 180, MPFR_RNDN);
    mpfr_clear(pi);
}

/* GoldenAngle = (3 - sqrt(5)) pi = 2 pi / GoldenRatio^2, the closed form the
 * Mathematica constant carries. Computed at guard precision, then rounded. */
static void fill_mpfr_goldenangle(mpfr_t out, mpfr_prec_t bits) {
    mpfr_prec_t guard = bits + 20;
    mpfr_t s, pi; mpfr_init2(s, guard); mpfr_init2(pi, guard);
    mpfr_set_ui(s, 5, MPFR_RNDN);
    mpfr_sqrt(s, s, MPFR_RNDN);          /* sqrt(5)        */
    mpfr_ui_sub(s, 3, s, MPFR_RNDN);     /* 3 - sqrt(5)    */
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_prec(out, bits);
    mpfr_mul(out, s, pi, MPFR_RNDN);     /* (3-sqrt(5)) pi */
    mpfr_clear(s); mpfr_clear(pi);
}

/* Glaisher-Kinkelin constant A, via
 *
 *     ln A = (gamma + ln(2 pi)) / 12  -  zeta'(2) / (2 pi^2).
 *
 * MPFR has no zeta-derivative primitive, so zeta'(2) = -sum_{n>=1} ln(n)/n^2
 * is evaluated by Euler-Maclaurin summation. With f(x) = ln(x) x^-2,
 *
 *     sum_{n>=1} f(n) = sum_{n=1}^{N-1} f(n) + int_N^inf f + f(N)/2
 *                       - sum_{k>=1} B_{2k}/(2k)! f^{(2k-1)}(N),
 *
 *     int_N^inf f = (ln N + 1)/N,
 *     f^{(2k-1)}(N) = (2k-1)! N^-(2k+1) [2k (H_{2k-1} - ln N) - (2k-1)].
 *
 * The required even Bernoulli numbers come from MPFR's zeta:
 *     B_{2k} = (-1)^(k+1) 2 (2k)! zeta(2k) / (2 pi)^(2k),
 * and (2k)! cancels against the 1/(2k)! prefactor, so the correction term is
 *     B_{2k}/(2k)! f^{(2k-1)}(N)
 *       = (-1)^(k+1) 2 zeta(2k) (2k-1)! / ((2 pi N)^(2k) N)
 *         * [2k (H_{2k-1} - ln N) - (2k-1)].
 * The asymptotic correction series is divergent, so we stop once a term stops
 * shrinking (smallest-term truncation). N ~ bits/6 makes that floor lie below
 * the target precision. */
static void fill_mpfr_glaisher(mpfr_t out, mpfr_prec_t bits) {
    mpfr_prec_t guard = bits + 64;
    unsigned long N = (unsigned long)(bits / 6);
    if (N < 40) N = 40;

    mpfr_t S, t, lnN, Hk, twopiN, num, prevmag, mag;
    mpfr_init2(S, guard);   mpfr_init2(t, guard);    mpfr_init2(lnN, guard);
    mpfr_init2(Hk, guard);  mpfr_init2(twopiN, guard);
    mpfr_init2(num, guard); mpfr_init2(prevmag, guard); mpfr_init2(mag, guard);

    /* head: sum_{n=2}^{N-1} ln(n)/n^2 (n=1 term is 0) */
    mpfr_set_zero(S, +1);
    for (unsigned long n = 2; n < N; ++n) {
        mpfr_set_ui(t, n, MPFR_RNDN);
        mpfr_log(t, t, MPFR_RNDN);          /* ln n          */
        mpfr_div_ui(t, t, n, MPFR_RNDN);
        mpfr_div_ui(t, t, n, MPFR_RNDN);    /* ln n / n^2    */
        mpfr_add(S, S, t, MPFR_RNDN);
    }
    /* ln N */
    mpfr_set_ui(lnN, N, MPFR_RNDN);
    mpfr_log(lnN, lnN, MPFR_RNDN);
    /* integral tail (ln N + 1)/N */
    mpfr_add_ui(t, lnN, 1, MPFR_RNDN);
    mpfr_div_ui(t, t, N, MPFR_RNDN);
    mpfr_add(S, S, t, MPFR_RNDN);
    /* f(N)/2 = ln N / (2 N^2) */
    mpfr_div_ui(t, lnN, N, MPFR_RNDN);
    mpfr_div_ui(t, t, N, MPFR_RNDN);
    mpfr_div_ui(t, t, 2, MPFR_RNDN);
    mpfr_add(S, S, t, MPFR_RNDN);

    /* (2 pi N) for the (2 pi N)^(2k) denominator */
    mpfr_const_pi(twopiN, MPFR_RNDN);
    mpfr_mul_ui(twopiN, twopiN, 2, MPFR_RNDN);
    mpfr_mul_ui(twopiN, twopiN, N, MPFR_RNDN);

    mpfr_set_inf(prevmag, +1);
    mpfr_set_zero(Hk, +1);                  /* running H_{2k-1} */
    for (unsigned long k = 1; k < 4 * N; ++k) {
        unsigned long two_k = 2 * k;
        /* H_{2k-1} = H_{2k-3} + 1/(2k-2) + 1/(2k-1) */
        if (k > 1) {
            mpfr_set_ui(t, 1, MPFR_RNDN);
            mpfr_div_ui(t, t, two_k - 2, MPFR_RNDN);
            mpfr_add(Hk, Hk, t, MPFR_RNDN);
        }
        mpfr_set_ui(t, 1, MPFR_RNDN);
        mpfr_div_ui(t, t, two_k - 1, MPFR_RNDN);
        mpfr_add(Hk, Hk, t, MPFR_RNDN);

        /* bracket = 2k (H_{2k-1} - ln N) - (2k-1) */
        mpfr_sub(num, Hk, lnN, MPFR_RNDN);
        mpfr_mul_ui(num, num, two_k, MPFR_RNDN);
        mpfr_sub_ui(num, num, two_k - 1, MPFR_RNDN);

        /* zeta(2k) */
        mpfr_zeta_ui(t, two_k, MPFR_RNDN);
        mpfr_mul(num, num, t, MPFR_RNDN);
        /* * 2 (2k-1)! */
        mpfr_mul_ui(num, num, 2, MPFR_RNDN);
        mpfr_set_ui(t, 1, MPFR_RNDN);
        for (unsigned long j = 1; j <= two_k - 1; ++j)
            mpfr_mul_ui(t, t, j, MPFR_RNDN);   /* (2k-1)! */
        mpfr_mul(num, num, t, MPFR_RNDN);
        /* / (2pi N)^(2k) */
        mpfr_pow_ui(t, twopiN, two_k, MPFR_RNDN);
        mpfr_div(num, num, t, MPFR_RNDN);
        /* / N */
        mpfr_div_ui(num, num, N, MPFR_RNDN);
        /* sign (-1)^(k+1) */
        if ((k % 2) == 0) mpfr_neg(num, num, MPFR_RNDN);

        /* smallest-term truncation: stop when the asymptotic term grows */
        mpfr_abs(mag, num, MPFR_RNDN);
        if (mpfr_cmp(mag, prevmag) > 0) break;
        mpfr_set(prevmag, mag, MPFR_RNDN);

        /* S -= B_{2k}/(2k)! f^{(2k-1)}(N) == num */
        mpfr_sub(S, S, num, MPFR_RNDN);
    }
    /* S now == sum_{n>=1} ln(n)/n^2 == -zeta'(2). So zeta'(2) = -S. */

    /* ln A = (gamma + ln(2 pi))/12 - zeta'(2)/(2 pi^2)
     *      = (gamma + ln(2 pi))/12 + S/(2 pi^2). */
    mpfr_t pi, lnA, term;
    mpfr_init2(pi, guard); mpfr_init2(lnA, guard); mpfr_init2(term, guard);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_const_euler(lnA, MPFR_RNDN);       /* gamma */
    mpfr_mul_ui(term, pi, 2, MPFR_RNDN);
    mpfr_log(term, term, MPFR_RNDN);        /* ln(2 pi) */
    mpfr_add(lnA, lnA, term, MPFR_RNDN);
    mpfr_div_ui(lnA, lnA, 12, MPFR_RNDN);   /* (gamma + ln(2 pi))/12 */
    mpfr_mul(term, pi, pi, MPFR_RNDN);
    mpfr_mul_ui(term, term, 2, MPFR_RNDN);  /* 2 pi^2 */
    mpfr_div(term, S, term, MPFR_RNDN);     /* S/(2 pi^2) */
    mpfr_add(lnA, lnA, term, MPFR_RNDN);

    mpfr_set_prec(out, bits);
    mpfr_exp(out, lnA, MPFR_RNDN);

    mpfr_clear(S); mpfr_clear(t); mpfr_clear(lnN); mpfr_clear(Hk);
    mpfr_clear(twopiN); mpfr_clear(num); mpfr_clear(prevmag); mpfr_clear(mag);
    mpfr_clear(pi); mpfr_clear(lnA); mpfr_clear(term);
}

/* Khinchin's constant K, via the geometrically convergent zeta series
 * (Bailey-Borwein-Crandall):
 *
 *     ln K * ln 2 = sum_{n>=1} (zeta(2n) - 1)/n * sum_{k=1}^{2n-1} (-1)^(k+1)/k.
 *
 * zeta(2n) - 1 ~ 4^-n, so ~bits/2 terms reach the target precision; we stop
 * once a term drops below the working epsilon. */
static void fill_mpfr_khinchin(mpfr_t out, mpfr_prec_t bits) {
    mpfr_prec_t guard = bits + 64;
    mpfr_t S, z, inner, h, term, mag, eps;
    mpfr_init2(S, guard);    mpfr_init2(z, guard);   mpfr_init2(inner, guard);
    mpfr_init2(h, guard);    mpfr_init2(term, guard);
    mpfr_init2(mag, guard);  mpfr_init2(eps, guard);

    /* eps = 2^-(bits+32): term cutoff */
    mpfr_set_ui(eps, 1, MPFR_RNDN);
    mpfr_div_2ui(eps, eps, bits + 32, MPFR_RNDN);

    mpfr_set_zero(S, +1);
    mpfr_set_zero(inner, +1);               /* running alternating harmonic */
    unsigned long last_k = 0;               /* last index summed into inner  */
    for (unsigned long n = 1; n < 8 * (unsigned long)bits + 16; ++n) {
        unsigned long upper = 2 * n - 1;
        /* extend inner sum_{k=1}^{2n-1} (-1)^(k+1)/k */
        for (unsigned long k = last_k + 1; k <= upper; ++k) {
            mpfr_set_ui(h, 1, MPFR_RNDN);
            mpfr_div_ui(h, h, k, MPFR_RNDN);
            if ((k % 2) == 0) mpfr_neg(h, h, MPFR_RNDN);
            mpfr_add(inner, inner, h, MPFR_RNDN);
        }
        last_k = upper;

        mpfr_zeta_ui(z, 2 * n, MPFR_RNDN);
        mpfr_sub_ui(z, z, 1, MPFR_RNDN);    /* zeta(2n) - 1 */
        mpfr_div_ui(z, z, n, MPFR_RNDN);    /* /n           */
        mpfr_mul(term, z, inner, MPFR_RNDN);
        mpfr_add(S, S, term, MPFR_RNDN);

        mpfr_abs(mag, term, MPFR_RNDN);
        if (n > 3 && mpfr_cmp(mag, eps) < 0) break;
    }

    /* K = exp(S / ln 2) */
    mpfr_const_log2(h, MPFR_RNDN);
    mpfr_div(S, S, h, MPFR_RNDN);
    mpfr_set_prec(out, bits);
    mpfr_exp(out, S, MPFR_RNDN);

    mpfr_clear(S); mpfr_clear(z); mpfr_clear(inner); mpfr_clear(h);
    mpfr_clear(term); mpfr_clear(mag); mpfr_clear(eps);
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------------
 *  Builtin: MachineNumberQ
 *
 *  MachineNumberQ[expr] returns True iff expr is a machine-precision real
 *  or complex number. The definition mirrors Mathematica:
 *
 *   - A finite EXPR_REAL is a machine number; +/-inf and NaN are not, even
 *     though they share the C `double` representation. This matches WL,
 *     where MachineNumberQ[Exp[1000.]] is False because Exp[1000.] overflows
 *     IEEE range (Mathilda's cexp returns +inf, hence the isfinite check).
 *   - EXPR_INTEGER, EXPR_BIGINT, Rational[_,_] are *exact* numbers — not
 *     machine numbers — so they return False.
 *   - EXPR_MPFR is arbitrary-precision (any precision other than machine),
 *     so it returns False even when the precision happens to be 53 bits.
 *   - Complex[re, im] is a machine number iff BOTH re and im are finite
 *     machine reals. Complex with one or both exact integer parts (e.g.
 *     Complex[1, 2], a Gaussian integer) is False — consistent with WL.
 *
 *  Any non-numeric input (symbol, head other than Complex, etc.) → False.
 *  Arity != 1 keeps the call unevaluated.
 * ---------------------------------------------------------------------- */

static bool is_machine_real_leaf(const Expr* e) {
    return e
        && e->type == EXPR_REAL
        && isfinite(e->data.real);
}

Expr* builtin_machinenumberq(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION
        || res->data.function.arg_count != 1) {
        return NULL;
    }
    Expr* arg = res->data.function.args[0];

    bool is_machine = false;
    if (is_machine_real_leaf(arg)) {
        is_machine = true;
    } else {
        Expr *re = NULL, *im = NULL;
        if (is_complex(arg, &re, &im)
            && is_machine_real_leaf(re)
            && is_machine_real_leaf(im)) {
            is_machine = true;
        }
    }
    return expr_new_symbol(is_machine ? "True" : "False");
}

/* ------------------------------------------------------------------------
 *  Registration
 * ---------------------------------------------------------------------- */
void numeric_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&g_n_value_depth);
    tc_register_unwind_counter(&g_n_held_depth);
    tc_register_unwind_counter(&g_numeric_unfl_defer);
    tc_register_unwind_counter(&g_nmemo_depth);   /* see NMemo */
#ifdef USE_MPFR
    expr_set_mpfr_prec_clamp(numeric_mpfr_prec_clamp);   /* $Min/$MaxPrecision */
#endif
    symtab_add_builtin("N", builtin_n);
    /* Not Listable (the reference's N is only Protected): numericalize
     * descends into lists itself, and N[x, {p, a}] is a precision/accuracy
     * pair, not two precisions. */
    symtab_get_def("N")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("N",
        "N[expr]\n"
        "\tGives a machine-precision numerical approximation of expr.\n"
        "N[expr, n]\n"
        "\tGives a numerical approximation to n decimal digits. Requires\n"
        "\ta USE_MPFR build; without it, a warning is emitted and machine\n"
        "\tprecision is used. When the evaluation cancels, the working\n"
        "\tprecision rises until n digits are certified, up to n +\n"
        "\t$MaxExtraPrecision digits (N::meprec beyond that).\n"
        "N[expr, {p, a}]\n"
        "\tPrecision goal p and accuracy goal a; p is used (a when p is Infinity).\n");

    symtab_add_builtin("MachineNumberQ", builtin_machinenumberq);
    symtab_get_def("MachineNumberQ")->attributes |= ATTR_PROTECTED;

    /* MachinePrecision is a reserved name — mark it protected so users
     * can't accidentally overwrite it. */
    symtab_get_def("MachinePrecision")->attributes |= ATTR_PROTECTED;

    /* Mathematical constants (Pi, E, EulerGamma, Catalan, GoldenRatio,
     * Degree) are first-class constant symbols. Stamp each Constant (so D
     * treats them as constants and they read as genuine constants) and
     * Protected (so they cannot be reassigned). Their numeric values live in
     * the kConstants table above, the single source of truth for the set;
     * EulerGamma's identity is additionally stamped in src/eulergamma.c. */
    for (size_t i = 0; i < kConstantCount; ++i) {
        SymbolDef* cdef = symtab_get_def(kConstants[i].name);
        if (cdef) cdef->attributes |= (ATTR_CONSTANT | ATTR_PROTECTED);
    }
}

#ifndef USE_MPFR
/* numeric_min_inexact_bits for USE_MPFR=0 builds: a machine Real is the only
 * inexact leaf (53 bits); Complex[...] descends as in the MPFR build. */
long numeric_min_inexact_bits(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return 53;
    if (e->type == EXPR_FUNCTION) {
        Expr *re, *im;
        if (is_complex((Expr*)e, &re, &im)) {
            long a = numeric_min_inexact_bits(re);
            long b = numeric_min_inexact_bits(im);
            if (a == 0) return b;
            if (b == 0) return a;
            return a < b ? a : b;
        }
    }
    return 0;
}
#endif
