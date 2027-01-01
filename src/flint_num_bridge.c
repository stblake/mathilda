/*
 * flint_num_bridge.c
 * ------------------
 * FLINT arb/acb-backed numeric evaluation of transcendental special functions.
 * See flint_num_bridge.h. The acb result (a complex ball) is rendered to an
 * Expr through numeric_mpfr_make_complex (the same "Im rounds to 0 -> real
 * leaf" convention the hand-rolled kernels use). Everything is behind
 * USE_FLINT && USE_MPFR (acb -> Expr needs MPFR); the fallback build provides
 * stubs so the module links either way.
 */

#include "flint_num_bridge.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <float.h>
#include "numeric.h"           /* arg_is_inexact, numeric_lower_mpfr_to_machine */
#include "core.h"              /* tc_deadline_passed, tc_note_deadline */
#include "funcprog.h"          /* abort_protect_push/pop: evaluator-free ladders */

#if defined(USE_FLINT) && defined(USE_MPFR)

#include "numeric_complex.h"   /* numeric_mpfr_make_complex */
#include "numeric.h"           /* numeric_min_inexact_bits  */
#include "core.h"              /* tc_deadline_passed, tc_note_deadline */
#include "funcprog.h"          /* abort_protect_push / pop */
#include <gmp.h>
#include <mpfr.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpq.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_dirichlet.h>
#include "special_functions/mathieu_arb.h"   /* mathieu_acb */
#include "special_functions/mathieu_exponent.h"  /* mathieu_exponent_acb */
#include "core.h"        /* tc_deadline_passed, tc_note_deadline (Mathieu kernels) */
#include "funcprog.h"    /* abort_protect_push / pop (Mathieu kernels) */
#include "special_functions/weierstrass.h"   /* sf_wp_normalize */
#include "flint_compat.h"   /* mth_arb_mid_d, mth_arb_mid */
#include "core.h"           /* tc_deadline_passed / tc_note_deadline: the ladders' stop */
#include "funcprog.h"       /* abort_protect_push / _pop */
#include "special_functions/appell.h"        /* appell_acb */
#include "special_functions/sf_machine_incgamma.h"  /* sf_igamma_inv: Newton seeds */
#include "special_functions/sf_machine_incbeta.h"   /* sf_ibeta_inv */
#include <flint/dirichlet.h>
#include <flint/ulong_extras.h>
#include <flint/acb_elliptic.h>
#include <flint/acb_modular.h>
#include <flint/acb_hypgeom.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb_poly.h>
#include <flint/acb_calc.h>
#include <flint/arb_calc.h>        /* ARB_CALC_SUCCESS */

/* ------------------------------------------------------------------ */
/*  Expr -> acb  (numeric scalars only)                                */
/* ------------------------------------------------------------------ */

/* A real numeric scalar (Integer / BigInt / Rational / Real / MPFR) -> arb.
 * Set exactly (radius 0) so the ball's midpoint carries the input value; the
 * kernel's own error bounds then govern the result. Returns 0 for anything
 * else (symbolic / Complex / compound), letting the caller bail. */
static int scalar_to_arb(const Expr* e, arb_t out, slong prec) {
    switch (e->type) {
        case EXPR_INTEGER:
            arb_set_si(out, e->data.integer);
            return 1;
        case EXPR_BIGINT: {
            fmpz_t z; fmpz_init(z);
            fmpz_set_mpz(z, e->data.bigint);
            arb_set_fmpz(out, z);
            fmpz_clear(z);
            return 1;
        }
        case EXPR_REAL:
            arb_set_d(out, e->data.real);
            return 1;
        case EXPR_MPFR:
            arf_set_mpfr(arb_midref(out), e->data.mpfr);
            mag_zero(arb_radref(out));
            return 1;
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            if (h && h->type == EXPR_SYMBOL
                && h->data.symbol.name == SYM_Rational
                && e->data.function.arg_count == 2) {
                const Expr* a = e->data.function.args[0];
                const Expr* b = e->data.function.args[1];
                if ((a->type != EXPR_INTEGER && a->type != EXPR_BIGINT) ||
                    (b->type != EXPR_INTEGER && b->type != EXPR_BIGINT)) return 0;
                fmpq_t q; fmpq_init(q);
                if (a->type == EXPR_INTEGER) fmpz_set_si(fmpq_numref(q), a->data.integer);
                else                          fmpz_set_mpz(fmpq_numref(q), a->data.bigint);
                if (b->type == EXPR_INTEGER) fmpz_set_si(fmpq_denref(q), b->data.integer);
                else                          fmpz_set_mpz(fmpq_denref(q), b->data.bigint);
                fmpq_canonicalise(q);
                arb_set_fmpq(out, q, prec);
                fmpq_clear(q);
                return 1;
            }
            return 0;
        }
        default:
            return 0;
    }
}

/* A numeric scalar, possibly Complex[re, im], -> acb. */
static int expr_to_acb(const Expr* e, acb_t out, slong prec) {
    if (e->type == EXPR_FUNCTION) {
        const Expr* h = e->data.function.head;
        if (h && h->type == EXPR_SYMBOL
            && h->data.symbol.name == SYM_Complex
            && e->data.function.arg_count == 2) {
            return scalar_to_arb(e->data.function.args[0], acb_realref(out), prec)
                && scalar_to_arb(e->data.function.args[1], acb_imagref(out), prec);
        }
    }
    arb_zero(acb_imagref(out));
    return scalar_to_arb(e, acb_realref(out), prec);
}

/* Extract an fmpz from an integer-like Expr. */
static int expr_to_fmpz(const Expr* e, fmpz_t out) {
    if (e->type == EXPR_INTEGER) { fmpz_set_si(out, e->data.integer); return 1; }
    if (e->type == EXPR_BIGINT)  { fmpz_set_mpz(out, e->data.bigint); return 1; }
    return 0;
}

/* ------------------------------------------------------------------ */
/*  acb -> Expr                                                        */
/* ------------------------------------------------------------------ */

/* arf -> mpfr inside MPFR's CURRENT exponent range.  arb exponents are
 * unbounded, and arf_get_mpfr will write an exponent that only MPFR's absolute
 * limits allow (ParabolicCylinderD[7/3, 1.*^8] ~ 10^-(1.1*10^15)).  Every
 * later MPFR operation assumes its operands are in range, so such a value
 * printed but multiplied to 0 or exhausted GMP.  mpfr_check_range applies the
 * range: an underflow becomes 0 (the convention Exp[-1.*^15] -> 0. follows),
 * an overflow becomes an infinity that the caller turns into Overflow[]. */
static void nb_arf_get_mpfr(mpfr_t out, const arf_t x) {
    int t = arf_get_mpfr(out, x, MPFR_RNDN);
    mpfr_check_range(out, t, MPFR_RNDN);
}

/* Render a finite acb ball to a numeric Expr at `out_bits` precision. NULL if
 * the result is not finite (pole / overflow / indeterminate); Overflow[] when
 * a finite ball is past MPFR's exponent range. */
static Expr* acb_to_expr(const acb_t z, slong out_bits) {
    if (!acb_is_finite(z)) return NULL;
    mpfr_prec_t mp = out_bits > 2 ? (mpfr_prec_t)out_bits : 53;
    mpfr_t re, im;
    mpfr_init2(re, mp);
    mpfr_init2(im, mp);
    nb_arf_get_mpfr(re, arb_midref(acb_realref(z)));
    /* An imaginary part whose ball contains zero, beside a real part that is
     * certified nonzero, carries no digit at all: the value is consistent with
     * being real, and the midpoint is rounding noise from a complex
     * intermediate (arb's hypergeometric route for a real-valued function).
     * Rendering that midpoint gave LegendreQ[1/2, 0, 3, 2.] a spurious
     * 1.65*^-24 I, though Q_nu of type 3 is real for real nu and x > 1 (audit
     * LegendreQ#1). A genuinely complex value has an imaginary ball that
     * excludes zero once the ladder above has its bits. */
    if (arb_contains_zero(acb_imagref(z)) && !arb_contains_zero(acb_realref(z)))
        mpfr_set_zero(im, 1);
    else
        nb_arf_get_mpfr(im, arb_midref(acb_imagref(z)));
    /* A ball around 0 reaches here only when the ladder certified the zero
     * (nb_zero_certain): render it as 0, not as its midpoint, which carries no
     * digit (a 10^-600 midpoint would print as thirty wrong digits). */
    if (acb_contains_zero(z)) { mpfr_set_zero(re, 1); mpfr_set_zero(im, 1); }
    Expr* out;
    if (mpfr_inf_p(re) || mpfr_inf_p(im))
        out = expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
    else
        out = numeric_mpfr_make_complex(re, im);
    mpfr_clear(re);
    mpfr_clear(im);
    return out;
}

/* Target precision from the numeric arguments: the min inexact-bit count over
 * the arguments (an exact arg imposes no constraint), floored at 53. */
static slong pick_out_bits(const Expr* const* args, int n) {
    long best = 0;
    for (int i = 0; i < n; i++) {
        long b = numeric_min_inexact_bits(args[i]);
        if (b > 0 && (best == 0 || b < best)) best = b;
    }
    if (best < 53) best = 53;
    return (slong)best;
}

/* Guard bits added to the working precision above the target. */
#define NB_GUARD 32

/* How many times the working precision may double before we give up asking for
 * `outb` good bits and emit only the bits we actually have. Six doublings is a
 * 64x precision ladder, which covers every conditioning problem seen in
 * practice while keeping the worst case bounded. */
#define NB_MAX_DOUBLINGS 6

/* ------------------------------------------------------------------ */
/*  The evaluation ladder                                              */
/* ------------------------------------------------------------------ */
/* A kernel called once at `outb + NB_GUARD` bits and rendered at `outb` bits is
 * only right when the kernel's own ball stays within NB_GUARD bits. When it does
 * not, rendering the midpoint at `outb` bits prints digits nobody computed. Arb
 * is rigorous and will tell us, so ask.
 *
 * MEASURED, so this is not a speculative guard: N[EllipticPi[-10^30, 1/2], 30]
 * asks for 100 bits and acb_elliptic_pi comes back with 78. Without the ladder
 * the last six of the thirty digits were garbage; with it they are right
 * (1.570796326794897122662117945335*10^-15, mpmath-confirmed).
 *
 * What this is NOT. The ladder cannot see an argument that was ALREADY rounded
 * before it got here, because scalar_to_arb sets every input exactly, radius 0
 * (see its comment) -- so an ill-conditioned function applied to a correctly
 * rounded input gives a TIGHT ball around the wrong value, and no amount of
 * asking the ball will reveal it. That failure mode is real and was the headline
 * bug here (N[EllipticK[99999999999999999/10^17], 20] gave six good digits of
 * twenty; N[Zeta[1 + 1/10^20], 20] gave 2^66 + 1), and it is fixed one layer up,
 * in numeric_plan_working_spec (src/numeric.c), which is what chooses the
 * precision the arguments arrive at. Keep the two straight: this ladder covers
 * the KERNEL's losses, that plan covers the ARGUMENT's.
 *
 * The rules, in order:
 *
 *   finite?            no  -> a genuine pole. Return NULL (stay unevaluated), and
 *                             do NOT retry: doubling cannot make it finite.
 *   rel accuracy       >= outb -> done. This is the first iteration for every
 *                             well-conditioned argument, so the common path pays
 *                             one extra cheap predicate and nothing else.
 *   contains zero?     yes -> the value is 0 only if the ball says so beyond
 *                             doubt: exactly 0 (radius 0), or a radius below
 *                             2^(-NB_ZERO_SCALE outb), which a genuine zero reaches
 *                             within a few doublings and a nonzero value cannot
 *                             unless it is that small. Then it is rendered as 0.
 *                             Otherwise climb; a ball that still contains 0 when
 *                             the ladder is exhausted is undetermined: no digits,
 *                             the call declines (as for a wide ball). The old
 *                             rule emitted the midpoint of any ball tight in
 *                             ABSOLUTE terms (radius < 2^-outb), so a value
 *                             below 2^-outb came back as 0``acc:
 *                             LerchPhi[-1, 1, 10^40`30] was 0``28 (5*10^-41),
 *                             AiryAi[-10^300`30] 0``30 (-2.1*10^-76).
 *   otherwise          climb; on exhausting the ladder emit only the bits the
 *                             ball actually has, which is fewer digits and all
 *                             of them correct.
 */

/* A zero is certain when the ball is exactly 0, or both radii are below
 * 2^(-NB_ZERO_SCALE outb). A genuine zero computed at working precision wp has
 * a radius near 2^-wp times the size of the terms, so it gets there after a
 * few doublings of the ladder; a nonzero value would have to be smaller than
 * that bound itself. 16 keeps the ladder's worst case bounded (the default
 * six doublings reach 64 (outb + 32) bits). */
#define NB_ZERO_SCALE 16
static int nb_zero_certain(const acb_t z, slong outb) {
    if (!acb_contains_zero(z)) return 0;
    if (acb_is_zero(z)) return 1;                  /* exactly 0, radius 0 */
    slong e = -NB_ZERO_SCALE * (outb > 2 ? outb : 53);
    return mag_cmp_2exp_si(arb_radref(acb_realref(z)), e) < 0 &&
           mag_cmp_2exp_si(arb_radref(acb_imagref(z)), e) < 0;
}

/* Significant bits worth rendering from `z` when `outb` were asked for, or -1 to
 * mean "no digits -- bail" (not finite, or a ball around 0 that is not certainly
 * 0). A certain zero renders as 0 (acb_to_expr zeroes a zero-containing part). */
static slong nb_emit_bits(const acb_t z, slong outb) {
    if (!acb_is_finite(z)) return -1;
    slong acc = acb_rel_accuracy_bits(z);
    if (acc >= outb) return outb;
    if (acb_contains_zero(z))
        return nb_zero_certain(z, outb) ? outb : -1;
    return acc > 2 ? acc : outb;   /* acc <= 2: nothing to report; keep old shape */
}

/* True when another doubling could plausibly help. */
static int nb_should_retry(const acb_t z, slong outb, int attempt) {
    if (attempt >= NB_MAX_DOUBLINGS) return 0;
    if (!acb_is_finite(z)) return 0;              /* pole: hopeless */
    /* A ball containing zero climbs until it excludes 0 or 0 is certain (see
     * nb_zero_certain). A wide one is a cancellation loss -- HurwitzZeta[-38.5`25,
     * 1/2`25] came back from acb_dirichlet_hurwitz at 116 bits as 2.5e24 +/-
     * 1.1e25 (true value -1.36e14) -- and a tight one may be a value below
     * 2^-outb: LerchPhi[-1, 1, 10^40`30] ~ 5e-41 sat in [0 +- 2^-100]. */
    if (acb_contains_zero(z)) return !nb_zero_certain(z, outb);
    return acb_rel_accuracy_bits(z) < outb;
}

/* The working precision of the next rung.  A kernel's loss (a cancellation,
 * a value near a zero of the function) is a number of bits nearly independent
 * of the working precision, so the step goes where the measured shortfall is
 * covered -- one retry for Ai(x) 10^-40 from its zero, which a doubling also
 * needed but at 1.3x the bits.  A ball with no relative accuracy at all (one
 * around zero) still doubles. */
static slong nb_next_wp(const acb_t z, slong wp, slong outb) {
    slong acc = acb_contains_zero(z) ? 0 : acb_rel_accuracy_bits(z);
    slong next = 2 * wp;
    if (acc > 0) {
        slong need = wp + (outb - acc) + NB_GUARD;
        if (need < next) next = need;
    }
    if (next <= wp) next = wp + NB_GUARD;
    return next;
}

/* Arb kernel shapes, by arity. The incomplete elliptic kernels carry an extra
 * `times_pi` flag; static adapters below absorb it so they fit these types. */
typedef void (*nb_fn1)(acb_t, const acb_t, slong);
typedef void (*nb_fn2)(acb_t, const acb_t, const acb_t, slong);
typedef void (*nb_fn3)(acb_t, const acb_t, const acb_t, const acb_t, slong);

/* TimeConstrained and the precision ladders.  A ladder asks nb_ladder_stop()
 * before each rung; stopped, it declines (-1) and records the timeout (no
 * jump), the builtin is left unevaluated and the evaluator aborts.
 *
 * A rung is one arb call, which nothing interrupts but TimeConstrained's
 * backstop: a siglongjmp at the next FLINT allocation once the call has
 * outlived the 50 ms grace, which leaks the call's balls and everything its
 * callers hold.  Whether to let it is a choice between a leak and a stall:
 *   - a MACHINE-precision ladder (outb <= NB_PROTECT_MAX_OUTB: the *_d entry
 *     points of the ND kernels, Compile and the scalar machine path) runs
 *     abort-protected, so the backstop never unwinds it.  It is called per
 *     element inside Table / Map / compiled loops, whose packed buffers the
 *     jump leaked with it (80 MB a timeout for a Table), and its rungs are
 *     short: the overrun is one machine call (0.2 s at worst measured,
 *     GegenbauerC[10.^4 + 0.3, 0.7, 0.3]).
 *   - an ARBITRARY-precision ladder (N[f[...], d]) stays unprotected: one
 *     rung there can run for tens of seconds (N[GegenbauerC[10^5 + 1/3, 1/7,
 *     3/10], 300] is one 25 s arb call), and protecting it would turn a 0.2 s
 *     budget into that stall.  A timeout inside such a call still leaks the
 *     call's own temporaries (~7 MB for that Gegenbauer at 30000 digits); a
 *     timeout between rungs does not. */
#define NB_PROTECT_MAX_OUTB 53
/* Only the main thread is protected and records a timeout: the ND kernels'
 * parallel maps call the *_d ladders on worker threads, which the backstop
 * never unwinds (it jumps on the main thread only), and the protection depth
 * and the TIME frame are main-thread state.  A worker just stops between
 * rungs (tc_deadline_passed only reads there); the main thread notices the
 * deadline after the join. */
#define nb_on_main_thread() (tc_on_main_thread() != 0)   /* core.h */
static bool nb_ladder_stop(bool* stopped) {
    if (!*stopped && tc_deadline_passed()) *stopped = true;
    return *stopped;
}
static bool nb_ladder_begin(slong outb) {
    bool prot = outb <= NB_PROTECT_MAX_OUTB && nb_on_main_thread();
    if (prot) abort_protect_push();
    return prot;
}
static void nb_ladder_end(bool prot, bool stopped) {
    if (prot) abort_protect_pop();
    if (stopped && nb_on_main_thread()) tc_note_deadline();
}
/* Evaluate `f` at `args`, climbing the precision ladder. The arguments are
 * re-converted on every attempt because scalar_to_arb ROUNDS a Rational at
 * `prec` -- a retry that reused the first conversion would raise the working
 * precision around an input that is still only accurate to the old one. */
/* `extra`: bits added to the first rung for a kernel whose loss is known to
 * grow with an argument; `lossy`: a non-finite ball is a loss (climb), not a
 * pole -- for a kernel that returns [+-inf] when its cancellation exceeds the
 * working precision (acb_hypgeom_legendre_q at a large degree). */
static Expr* nb_eval_ex(const Expr* const* args, int n, slong outb,
                        nb_fn1 f1, nb_fn2 f2, nb_fn3 f3, slong extra, int lossy) {
    acb_t A[3], R;
    for (int i = 0; i < n; i++) acb_init(A[i]);
    acb_init(R);
    Expr* out = NULL;
    slong wp = outb + NB_GUARD + extra;
    bool stopped = false, prot = nb_ladder_begin(outb);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        int ok = 1;
        for (int i = 0; i < n && ok; i++) ok = expr_to_acb(args[i], A[i], wp);
        if (!ok) break;                            /* non-numeric: decline */
        if (n == 1)      f1(R, A[0], wp);
        else if (n == 2) f2(R, A[0], A[1], wp);
        else             f3(R, A[0], A[1], A[2], wp);
        if (lossy && !acb_is_finite(R) && attempt < NB_MAX_DOUBLINGS) { wp *= 2; continue; }
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    for (int i = 0; i < n; i++) acb_clear(A[i]);
    acb_clear(R);
    nb_ladder_end(prot, stopped);
    return out;
}

static Expr* nb_eval(const Expr* const* args, int n, slong outb,
                     nb_fn1 f1, nb_fn2 f2, nb_fn3 f3) {
    return nb_eval_ex(args, n, outb, f1, f2, f3, 0, 0);
}

static Expr* nb_eval1(const Expr* a, nb_fn1 f) {
    const Expr* args[1] = { a };
    return nb_eval(args, 1, pick_out_bits(args, 1), f, NULL, NULL);
}

static Expr* nb_eval2(const Expr* a, const Expr* b, nb_fn2 f) {
    const Expr* args[2] = { a, b };
    return nb_eval(args, 2, pick_out_bits(args, 2), NULL, f, NULL);
}

static Expr* nb_eval3(const Expr* a, const Expr* b, const Expr* c, nb_fn3 f) {
    const Expr* args[3] = { a, b, c };
    return nb_eval(args, 3, pick_out_bits(args, 3), NULL, NULL, f);
}

/* ------------------------------------------------------------------ */
/*  Kernels                                                            */
/* ------------------------------------------------------------------ */

Expr* flint_num_zeta(const Expr* s) {
    return nb_eval1(s, acb_dirichlet_zeta);
}

Expr* flint_num_hurwitz_zeta(const Expr* s, const Expr* a) {
    return nb_eval2(s, a, acb_dirichlet_hurwitz);
}

/* Derivative[n][Zeta][s] = zeta^(n)(s), 1 <= n <= 64, from arb's Taylor jet
 * of zeta at s (coefficient n times n!).  s = 1 (the pole) gives a
 * non-finite ball and declines. */
Expr* flint_num_zeta_deriv(long n, const Expr* s) {
    if (n < 1 || n > 64) return NULL;
    const Expr* args[1] = { s };
    slong outb = pick_out_bits(args, 1);
    acb_t S, R; acb_init(S); acb_init(R);
    acb_ptr J = _acb_vec_init(n + 1);
    Expr* out = NULL;
    slong wp = outb + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!expr_to_acb(s, S, wp)) break;
        acb_dirichlet_zeta_jet(J, S, 0, n + 1, wp);
        acb_set(R, J + n);
        arb_t f; arb_init(f);
        arb_fac_ui(f, (ulong)n, wp);
        acb_mul_arb(R, R, f, wp);
        arb_clear(f);
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    _acb_vec_clear(J, n + 1);
    acb_clear(S); acb_clear(R);
    nb_ladder_end(prot, stopped);
    return out;
}

Expr* flint_num_polygamma(const Expr* n, const Expr* z) {
    return nb_eval2(n, z, acb_polygamma);
}

/* See flint_num_bridge.h.  The ladder starts at bits + 64 and doubles at most
 * four times: arb picks the asymptotic expansion or the hypergeometric series
 * itself and carries rigorous error bounds, so a large order AND a large
 * argument -- BesselJ[1000.3 + 400 I, 5000. + 3000. I], 40 s through the
 * MPFR power series with its ~2|z|/ln 2 guard bits -- costs milliseconds. */
bool flint_bessel_mpfr(char kind, const mpfr_t nu_re, const mpfr_t nu_im,
                       const mpfr_t z_re, const mpfr_t z_im,
                       mpfr_t out_re, mpfr_t out_im, long bits) {
    if (!mpfr_number_p(nu_re) || !mpfr_number_p(nu_im) ||
        !mpfr_number_p(z_re) || !mpfr_number_p(z_im) || bits < 2) return false;
    acb_t NU, Z, R;
    acb_init(NU); acb_init(Z); acb_init(R);
    arf_set_mpfr(arb_midref(acb_realref(NU)), nu_re);
    arf_set_mpfr(arb_midref(acb_imagref(NU)), nu_im);
    arf_set_mpfr(arb_midref(acb_realref(Z)), z_re);
    arf_set_mpfr(arb_midref(acb_imagref(Z)), z_im);
    bool ok = false;
    for (int attempt = 0; attempt < 5; attempt++) {
        /* the caller (bessel.c) runs abort-protected: stop between rungs */
        if (attempt > 0 && tc_deadline_passed()) break;
        slong wp = ((slong)bits + 64) << attempt;
        switch (kind) {
            case 'J': acb_hypgeom_bessel_j(R, NU, Z, wp); break;
            case 'Y': acb_hypgeom_bessel_y(R, NU, Z, wp); break;
            case 'I': acb_hypgeom_bessel_i(R, NU, Z, wp); break;
            case 'K': acb_hypgeom_bessel_k(R, NU, Z, wp); break;
            default:  attempt = 5; continue;
        }
        if (!acb_is_finite(R)) break;
        if (acb_is_exact(R) || acb_rel_accuracy_bits(R) >= (slong)bits + 2) {
            nb_arf_get_mpfr(out_re, arb_midref(acb_realref(R)));
            nb_arf_get_mpfr(out_im, arb_midref(acb_imagref(R)));
            ok = mpfr_number_p(out_re) && mpfr_number_p(out_im);
            break;
        }
    }
    acb_clear(NU); acb_clear(Z); acb_clear(R);
    return ok;
}

bool flint_zeta_jet_mpfr(mpfr_t* out, long len, const mpfr_t x) {
    if (len < 1 || len > 64 || !mpfr_number_p(x) || mpfr_cmp_ui(x, 1) == 0) return false;
    slong need = 0;
    for (long j = 0; j < len; j++)
        if ((slong)mpfr_get_prec(out[j]) > need) need = (slong)mpfr_get_prec(out[j]);
    acb_t S; acb_init(S);
    acb_ptr J = _acb_vec_init(len);
    bool ok = false;
    for (slong wp = need + NB_GUARD; wp <= 8 * (need + NB_GUARD); wp *= 2) {
        arf_set_mpfr(arb_midref(acb_realref(S)), x);
        mag_zero(arb_radref(acb_realref(S)));
        arb_zero(acb_imagref(S));
        acb_dirichlet_zeta_jet(J, S, 0, len, wp);
        ok = true;
        for (long j = 0; j < len && ok; j++)
            ok = arb_is_finite(acb_realref(J + j)) &&
                 (arb_is_zero(acb_realref(J + j)) ||
                  arb_rel_accuracy_bits(acb_realref(J + j)) >= (slong)mpfr_get_prec(out[j]));
        if (ok) break;
    }
    if (ok)
        for (long j = 0; j < len; j++) nb_arf_get_mpfr(out[j], arb_midref(acb_realref(J + j)));
    _acb_vec_clear(J, len);
    acb_clear(S);
    return ok;
}


/* PolyGamma[nu, z] for a NON-INTEGER order, in the reference's convention:
 * the Riemann-Liouville derivative of order nu, from 0, of psi(z) + 1/z (which
 * is regular there), with the pole term 1/z continued analytically in nu:
 *
 *   psi^(nu)(z) = z^-nu/Gamma(1-nu) [ -gamma + Sum_{k>=1} (1 - 2F1(1,1;1-nu;-z/k))/k ]
 *                 - z^(-1-nu)/Gamma(-nu) (Log z - psi(-nu) - gamma)
 *
 * using RL[(k+z)^-1] = z^-nu/(k Gamma(1-nu)) 2F1(1,1;1-nu;-z/k). The sum runs
 * k = 1..K directly and the tail k > K through its Taylor expansion in z,
 *
 *   Sum_{k>K} (1/k - 1/(k+z)) -> -Sum_{n>=1} n!/(1-nu)_n (-z)^n zeta(n+1, K+1),
 *
 * which converges geometrically (ratio |z|/(K+1) <= 1/2 for K = 2|z| + 2). It
 * reduces to the ordinary polygamma as nu approaches an integer, and agreed with
 * the reference to the 20 digits it printed at nu = -1/2, 1/2, 3/2 and z = 1, 2,
 * -3/2, 2 + I. |z| > 5000 declines (the direct sum would cost 10^4 2F1s). */
static void nb_polygamma_frac(acb_t res, const acb_t nu, const acb_t z_in, slong prec) {
    /* A local copy: GCC's -Wstringop-overread misreads arb's inline helpers
     * applied straight to the const parameter. */
    acb_t z; acb_init(z); acb_set(z, z_in);
    double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    double az = sqrt(zr * zr + zi * zi);
    if (!(az <= 5000.0)) { acb_indeterminate(res); acb_clear(z); return; }
    slong K = (slong)(2.0 * az) + 2;
    double ratio = az / (double)(K + 1);
    slong nmax = (slong)((double)(prec + 20) / -log2(ratio > 1e-300 ? ratio : 1e-300)) + 20;
    if (nmax > 4 * prec + 100) nmax = 4 * prec + 100;

    acb_t one, t, g1, zn, c, eul, S, sum, w, term, coef, pw, mz, hz, s1, hk, a;
    acb_init(one); acb_init(t); acb_init(g1); acb_init(zn); acb_init(c);
    acb_init(eul); acb_init(S); acb_init(sum); acb_init(w); acb_init(term);
    acb_init(coef); acb_init(pw); acb_init(mz); acb_init(hz); acb_init(s1);
    acb_init(hk); acb_init(a);

    acb_one(one);
    acb_sub(t, one, nu, prec);                  /* t = 1 - nu */
    acb_rgamma(g1, t, prec);                    /* 1/Gamma(1 - nu) */
    acb_neg(a, nu);
    acb_pow(zn, z, a, prec);                    /* z^-nu */
    acb_mul(c, zn, g1, prec);                   /* c = z^-nu/Gamma(1-nu) */
    arb_const_euler(acb_realref(eul), prec);

    /* -gamma + the direct terms k = 1..K. */
    acb_neg(sum, eul);
    for (slong k = 1; k <= K; k++) {
        acb_div_si(w, z, -k, prec);
        acb_hypgeom_2f1(term, one, one, t, w, 0, prec);
        acb_sub(term, one, term, prec);
        acb_div_si(term, term, k, prec);
        acb_add(sum, sum, term, prec);
    }
    /* The tail k > K. */
    acb_neg(mz, z);
    acb_one(coef); acb_one(pw); acb_zero(s1);
    acb_set_si(hk, K + 1);
    for (slong n = 1; n <= nmax; n++) {
        acb_add_si(w, t, n - 1, prec);          /* (1-nu)_n / (1-nu)_{n-1} */
        acb_mul_si(coef, coef, n, prec);
        acb_div(coef, coef, w, prec);
        acb_mul(pw, pw, mz, prec);
        acb_set_si(w, n + 1);
        acb_dirichlet_hurwitz(hz, w, hk, prec);
        acb_mul(term, coef, pw, prec);
        acb_mul(term, term, hz, prec);
        acb_add(s1, s1, term, prec);
    }
    acb_sub(sum, sum, s1, prec);
    acb_mul(S, c, sum, prec);

    /* The continued pole term. */
    acb_rgamma(g1, a, prec);                    /* 1/Gamma(-nu) */
    acb_digamma(w, a, prec);
    acb_log(term, z, prec);
    acb_sub(term, term, w, prec);
    acb_sub(term, term, eul, prec);
    acb_sub_si(w, a, 1, prec);
    acb_pow(hz, z, w, prec);                    /* z^(-1-nu) */
    acb_mul(term, term, hz, prec);
    acb_mul(term, term, g1, prec);
    acb_sub(res, S, term, prec);

    acb_clear(one); acb_clear(t); acb_clear(g1); acb_clear(zn); acb_clear(c);
    acb_clear(eul); acb_clear(S); acb_clear(sum); acb_clear(w); acb_clear(term);
    acb_clear(coef); acb_clear(pw); acb_clear(mz); acb_clear(hz); acb_clear(s1);
    acb_clear(hk); acb_clear(a); acb_clear(z);
}

Expr* flint_num_polygamma_frac(const Expr* nu, const Expr* z) {
    return nb_eval2(nu, z, nb_polygamma_frac);
}

/* (a; q)_inf = prod_{k>=0} (1 - a q^k) for |q| < 1, at `prec`: the factors are
 * multiplied until |a q^k| < 2^-(prec + 10), which bounds the rest of the
 * product to within that of 1. Indeterminate (so the caller declines) when
 * |q| >= 1 or 10^6 factors do not reach it. */
/* log (a; q)_inf = -Sum_{m>=1} a^m / (m (1 - q^m))  (|a| < 1, |q| < 1).
 * The series converges like |a|^m whatever q is, so for |q| near 1 -- where
 * the product needs ~prec ln2 / (1 - |q|) factors, 4*10^6 at q = 0.99999 --
 * a few dozen terms replace millions of factors (QPochhammer#5).  The tail
 * after M terms is bounded by |a|^(M+1) / ((1 - |a|) (1 - |q|)) and added to
 * the ball.  Returns 0 (caller uses the product) when |a| > 3/4. */
static int nb_qpoch_inf_logseries(acb_t res, const acb_t a, const acb_t q, slong prec) {
    mag_t ma, mq, t, oneq, tail;
    mag_init(ma); mag_init(mq); mag_init(t); mag_init(oneq); mag_init(tail);
    acb_get_mag(ma, a);
    acb_get_mag(mq, q);
    int ok = 0;
    if (mag_cmp_2exp_si(ma, 0) >= 0) goto done;
    {
        /* |a| <= 3/4 */
        mag_t th; mag_init(th); mag_set_ui(th, 3); mag_mul_2exp_si(th, th, -2);
        int big = mag_cmp(ma, th) > 0;
        mag_clear(th);
        if (big) goto done;
    }
    /* 1 - |q|, from below (a lower bound for |1 - q^m|) */
    mag_one(t);
    {
        arb_t aq; arb_init(aq);
        arf_set_mag(arb_midref(aq), mq);
        arb_sub_ui(aq, aq, 1, 64);
        arb_neg(aq, aq);
        arb_get_mag_lower(oneq, aq);
        arb_clear(aq);
    }
    if (mag_is_zero(oneq)) goto done;
    {
        acb_t S, am, qm, d, term;
        acb_init(S); acb_init(am); acb_init(qm); acb_init(d); acb_init(term);
        /* |S| ~ |a| / (1 - |q|): exp(-S) to prec bits needs S to prec bits
         * ABSOLUTELY, i.e. log2 |S| more than prec relative */
        slong wp = prec + 32 + (slong)(-mag_get_d_log2_approx(oneq));
        acb_zero(S);
        acb_set(am, a);
        acb_set(qm, q);
        for (slong m = 1; m < 100000; m++) {
            acb_sub_si(d, qm, 1, wp);
            acb_neg(d, d);                           /* 1 - q^m */
            acb_mul_ui(d, d, (ulong)m, wp);
            acb_div(term, am, d, wp);
            acb_add(S, S, term, wp);
            acb_mul(am, am, a, wp);
            acb_mul(qm, qm, q, wp);
            /* tail bound |a|^(m+1) / ((1 - |a|) (1 - |q|)) */
            mag_pow_ui(tail, ma, (ulong)(m + 1));
            mag_div(tail, tail, oneq);
            {
                mag_t oma; mag_init(oma);
                arb_t x; arb_init(x);
                arf_set_mag(arb_midref(x), ma);
                arb_sub_ui(x, x, 1, 64); arb_neg(x, x);
                arb_get_mag_lower(oma, x);
                mag_div(tail, tail, oma);
                arb_clear(x); mag_clear(oma);
            }
            if (mag_cmp_2exp_si(tail, -(prec + 20)) < 0) {
                acb_add_error_mag(S, tail);
                ok = 1;
                break;
            }
        }
        if (ok) {
            acb_neg(S, S);
            acb_exp(res, S, prec);
        }
        acb_clear(S); acb_clear(am); acb_clear(qm); acb_clear(d); acb_clear(term);
    }
done:
    mag_clear(ma); mag_clear(mq); mag_clear(t); mag_clear(oneq); mag_clear(tail);
    return ok;
}

static void nb_qpoch_inf(acb_t res, const acb_t a, const acb_t q, slong prec) {
    acb_t aqk, f, qq;
    acb_init(aqk); acb_init(f); acb_init(qq);
    acb_set(qq, q);
    mag_t mq; mag_init(mq);
    acb_get_mag(mq, qq);
    if (mag_cmp_2exp_si(mq, 0) >= 0) { acb_indeterminate(res); goto done; }
    {
        /* |q| > 1 - 2^-10: the product needs > ~700 prec factors */
        mag_t th; mag_init(th);
        mag_one(th);
        int near1;
        arb_t x; arb_init(x);
        arf_set_mag(arb_midref(x), mq);
        arb_sub_ui(x, x, 1, 64); arb_neg(x, x);
        arb_get_mag_lower(th, x);
        near1 = mag_cmp_2exp_si(th, -10) < 0;
        arb_clear(x); mag_clear(th);
        if (near1 && nb_qpoch_inf_logseries(res, a, qq, prec)) goto done;
    }
    acb_one(res);
    acb_set(aqk, a);
    for (slong k = 0; ; k++) {
        if (k >= 1000000) { acb_indeterminate(res); break; }
        acb_sub_si(f, aqk, 1, prec);
        acb_neg(f, f);                       /* 1 - a q^k */
        acb_mul(res, res, f, prec);
        acb_mul(aqk, aqk, qq, prec);
        mag_t m; mag_init(m);
        acb_get_mag(m, aqk);
        int small = mag_cmp_2exp_si(m, -(prec + 10)) < 0;
        mag_clear(m);
        if (small) break;
    }
done:
    mag_clear(mq);
    acb_clear(aqk); acb_clear(f); acb_clear(qq);
}

/* (a; q)_n = (a; q)_inf / (a q^n; q)_inf, for any complex n (|q| < 1). */
static void nb_qpoch_n(acb_t res, const acb_t a, const acb_t q, const acb_t n, slong prec) {
    acb_t qn, den;
    acb_init(qn); acb_init(den);
    acb_pow(qn, q, n, prec);
    acb_mul(qn, qn, a, prec);
    nb_qpoch_inf(den, qn, q, prec);
    nb_qpoch_inf(res, a, q, prec);
    acb_div(res, res, den, prec);
    acb_clear(qn); acb_clear(den);
}

Expr* flint_num_qpochhammer(const Expr* a, const Expr* q, const Expr* n) {
    return n ? nb_eval3(a, q, n, nb_qpoch_n) : nb_eval2(a, q, nb_qpoch_inf);
}

/* The zero of J_nu nearest `seed` (a machine zero), refined by Newton in arb at
 * `bits` (+ guard) bits: x <- x - J_nu(x) / J_nu'(x), with
 * J_nu'(x) = J_{nu-1}(x) - (nu/x) J_nu(x) (DLMF 10.6.2), so a step costs two
 * Bessel evaluations. The seed carries ~50 correct bits and Newton doubles
 * them, so ONE step per doubled working precision (from 96 bits) reaches the
 * target, and a final step at the target absorbs a seed that was less
 * accurate than that. */
static Expr* nb_bessel_zero(int y, const Expr* nu, double seed, long bits) {
    slong target = bits + NB_GUARD;
    acb_t N, Nm, X, F, A;
    acb_init(N); acb_init(Nm); acb_init(X); acb_init(F); acb_init(A);
    Expr* out = NULL;
    if (!expr_to_acb(nu, N, target)) goto done;
    acb_set_d(X, seed);
    for (slong wp = 96; ; wp *= 2) {
        if (wp > target) wp = target;
        int steps = wp == target ? 2 : 1;
        acb_sub_si(Nm, N, 1, wp);
        for (int it = 0; it < steps; it++) {
            if (y) { acb_hypgeom_bessel_y(F, N, X, wp); acb_hypgeom_bessel_y(A, Nm, X, wp); }
            else   { acb_hypgeom_bessel_j(F, N, X, wp); acb_hypgeom_bessel_j(A, Nm, X, wp); }
            /* f' = f_{nu-1} - (nu/x) f_nu (f = J or Y); the step is F / f' */
            acb_t T; acb_init(T);
            acb_div(T, N, X, wp);
            acb_mul(T, T, F, wp);
            acb_sub(A, A, T, wp);
            acb_clear(T);
            acb_div(F, F, A, wp);
            acb_sub(X, X, F, wp);
            acb_get_mid(X, X);          /* Newton: carry the midpoint */
        }
        if (wp == target) break;
    }
    if (acb_is_finite(X)) out = acb_to_expr(X, bits);
done:
    acb_clear(N); acb_clear(Nm); acb_clear(X); acb_clear(F); acb_clear(A);
    return out;
}

Expr* flint_num_bessel_j_zero(const Expr* nu, double seed, long bits) {
    return nb_bessel_zero(0, nu, seed, bits);
}
Expr* flint_num_bessel_y_zero(const Expr* nu, double seed, long bits) {
    return nb_bessel_zero(1, nu, seed, bits);
}

/* Render a real ball whose radius is below 2^-bits relative, else NULL: the
 * rigorous zero routines below return a ball, and one wider than the target
 * precision (which only an extreme index could produce) is not an answer. */
static Expr* nb_tight_arb_to_expr(const arb_t x, long bits) {
    if (!arb_is_finite(x) || arb_rel_accuracy_bits(x) < bits) return NULL;
    mpfr_t m;
    mpfr_init2(m, bits > 2 ? (mpfr_prec_t)bits : 53);
    nb_arf_get_mpfr(m, arb_midref(x));
    if (mpfr_inf_p(m)) { mpfr_clear(m); return NULL; }
    return expr_new_mpfr_move(m);
}

/* The n-th nontrivial zero of zeta above (n > 0) or below (n < 0) the real
 * axis, 1/2 + I t_n, t_{-n} = -t_n. t_n is the n-th positive zero of the
 * Hardy Z function, which acb_dirichlet_hardy_z_zero isolates rigorously
 * (Gram / Rosser blocks, Turing's method -- so the INDEX is certified, not
 * merely a nearby zero) and refines at the working precision. */
Expr* flint_num_zeta_zero(const Expr* n, long bits) {
    fmpz_t k;
    fmpz_init(k);
    Expr* out = NULL;
    if (!expr_to_fmpz(n, k) || fmpz_is_zero(k)) { fmpz_clear(k); return NULL; }
    int neg = fmpz_sgn(k) < 0;
    fmpz_abs(k, k);
    /* Beyond ~10^17 the isolation cost (and its double-precision Gram
     * estimates) is out of reach; decline rather than hang. */
    if (fmpz_bits(k) > 56) { fmpz_clear(k); return NULL; }
    arb_t t;
    arb_init(t);
    for (slong wp = bits + 8; wp <= 4 * (bits + NB_GUARD); wp *= 2) {   /* certified: the ball says when it is enough */
        acb_dirichlet_hardy_z_zero(t, k, wp);
        if (arb_rel_accuracy_bits(t) >= bits) break;
    }
    Expr* im = nb_tight_arb_to_expr(t, bits);
    if (im) {
        if (neg) {
            mpfr_neg(im->data.mpfr, im->data.mpfr, MPFR_RNDN);
        }
        mpfr_t re;
        mpfr_init2(re, mpfr_get_prec(im->data.mpfr));
        mpfr_set_d(re, 0.5, MPFR_RNDN);
        out = numeric_mpfr_make_complex(re, im->data.mpfr);
        mpfr_clear(re);
        expr_free(im);
    }
    arb_clear(t);
    fmpz_clear(k);
    return out;
}

/* The Airy kernels below (zeros and values) are evaluator-free and
 * abort-protected: they poll the TimeConstrained deadline themselves. */
#include "core.h"       /* tc_deadline_passed, tc_note_deadline */
#include "funcprog.h"   /* abort_protect_push / pop */

/* The n-th (n >= 1) zero of AiryAi (which = 0), AiryAiPrime (1), AiryBi (2)
 * or AiryBiPrime (3): all four lie on the negative real axis.
 * arb_hypgeom_airy_zero starts from the asymptotic expansion of the zero and
 * refines it by Newton with a certified enclosure. */
Expr* flint_num_airy_zero(int which, const Expr* n, long bits) {
    if (which < 0 || which > 3) return NULL;
    fmpz_t k;
    fmpz_init(k);
    if (!expr_to_fmpz(n, k) || fmpz_sgn(k) <= 0 || fmpz_bits(k) > 62) {
        fmpz_clear(k);
        return NULL;
    }
    arb_t z;
    arb_init(z);
    Expr* out = NULL;
    /* Evaluator-free, so abort-protected with a deadline poll per rung: a
     * TimeConstrained timeout at 30000 digits unwound through arb and leaked
     * its frames. */
    bool timed_out = false;
    abort_protect_push();
    for (slong wp = bits + 8; wp <= 4 * (bits + NB_GUARD); wp *= 2) {   /* certified: the ball says when it is enough */
        if (tc_deadline_passed()) { timed_out = true; break; }
        arb_hypgeom_airy_zero(which == 0 ? z : NULL, which == 1 ? z : NULL,
                              which == 2 ? z : NULL, which == 3 ? z : NULL, k, wp);
        if (arb_rel_accuracy_bits(z) >= bits) break;
    }
    abort_protect_pop();
    if (timed_out) tc_note_deadline();
    else out = nb_tight_arb_to_expr(z, bits);
    arb_clear(z);
    fmpz_clear(k);
    return out;
}

/* Nielsen's generalized polylogarithm S_{n,p}(z), a positive integer p and
 * |z| < 1, from (-Log(1 - w))^p / p! = Sum_k c(k, p) w^k / k! (c the unsigned
 * Stirling numbers of the first kind) integrated against the Mellin form
 * S_{n,p}(z) = (-1)^p / (Gamma(n) p!) Int_0^inf u^(n-1) Log^p(1 - z e^-u) du:
 *
 *   S_{n,p}(z) = Sum_{k>=p} (c(k, p) / k!) z^k / k^n.
 *
 * e(k, j) = c(k, j)/k! is carried for j = 0..p by
 * e(k+1, j) = (k e(k, j) + e(k, j-1)) / (k+1). The terms decay like
 * |z|^k (Log k)^(p-1) / k^(n+1); the sum stops once |term| < 2^-(prec+10) past
 * the peak, and declines (Indeterminate) beyond 10^6 terms or for |z| >= 1,
 * where the series does not converge. It is the small-|z| method of
 * nb_nielsen_gen for an integer p. */
static void nb_nielsen(acb_t res, const acb_t n, slong p, const acb_t z_in, slong prec) {
    acb_t z; acb_init(z); acb_set(z, z_in);
    mag_t mz; mag_init(mz); acb_get_mag(mz, z);
    double az = mag_get_d(mz);
    mag_clear(mz);
    if (!(az < 1.0) || p < 1 || p > 1000) { acb_indeterminate(res); acb_clear(z); return; }
    slong nmax = az == 0.0 ? p + 1
               : (slong)((double)(prec + 20) * 0.6931471805599453 / -log(az)) + 4 * p + 100;
    if (nmax > 1000000) { acb_indeterminate(res); acb_clear(z); return; }

    arb_struct* e = (arb_struct*)flint_malloc(sizeof(arb_struct) * (size_t)(p + 1));
    for (slong j = 0; j <= p; j++) arb_init(e + j);
    acb_t zk, term, kn, kk;
    acb_init(zk); acb_init(term); acb_init(kn); acb_init(kk);
    arb_t tmp; arb_init(tmp);
    acb_zero(res);
    arb_one(e + 0);                         /* k = 0: e(0,0) = 1 */
    acb_one(zk);
    for (slong k = 0; k < nmax; k++) {
        /* advance to k + 1 */
        for (slong j = p; j >= 1; j--) {
            arb_mul_si(tmp, e + j, k, prec);
            arb_add(tmp, tmp, e + j - 1, prec);
            arb_div_si(e + j, tmp, k + 1, prec);
        }
        arb_mul_si(e + 0, e + 0, k, prec);  /* e(k+1, 0) = 0 for k >= 0 */
        arb_div_si(e + 0, e + 0, k + 1, prec);
        acb_mul(zk, zk, z, prec);
        slong kp = k + 1;
        if (kp < p) continue;
        acb_set_si(kk, kp);
        acb_pow(kn, kk, n, prec);
        acb_div(term, zk, kn, prec);
        acb_mul_arb(term, term, e + p, prec);
        acb_add(res, res, term, prec);
        if (kp > 4 * p + 20) {
            mag_t mt; mag_init(mt); acb_get_mag(mt, term);
            int tiny = mag_cmp_2exp_si(mt, -(prec + 10)) < 0;
            mag_clear(mt);
            if (tiny) break;
        }
    }
    for (slong j = 0; j <= p; j++) arb_clear(e + j);
    flint_free(e);
    acb_clear(zk); acb_clear(term); acb_clear(kn); acb_clear(kk);
    arb_clear(tmp);
    acb_clear(z);
}

/* S_{n,p}(z) for a non-integer (or complex) p and |z| < 1. With g(w) =
 * -Log(1 - w)/w = Sum_j w^j/(j+1), (-Log(1 - w))^p = w^p g(w)^p, and the
 * coefficients c_k of g^p follow J. C. P. Miller's power recurrence
 * c_k = (1/k) Sum_{j=1}^{k} ((p + 1) j - k) g_j c_{k-j}, so term by term in the
 * Mellin form
 *
 *   S_{n,p}(z) = (1/Gamma(p + 1)) Sum_{k>=0} c_k z^(p+k) / (p + k)^n.
 *
 * O(K^2) in the K ~ prec / -log2|z| terms, so it is the method for small |z|
 * or Re n <= 0 (where the quadrature below does not converge); K is capped at
 * 4000. */
static void nb_nielsen_series_gen(acb_t res, const acb_t n, const acb_t p,
                                  const acb_t z, slong prec) {
    mag_t mz; mag_init(mz); acb_get_mag(mz, z);
    double az = mag_get_d(mz);
    mag_clear(mz);
    if (!(az < 1.0)) { acb_indeterminate(res); return; }
    slong K = az == 0.0 ? 1 : (slong)((double)(prec + 20) / -log2(az)) + 10;
    if (K > 4000) { acb_indeterminate(res); return; }
    acb_struct* c = _acb_vec_init(K + 1);
    acb_t s, t, zp, zk, pk, w, p1;
    acb_init(s); acb_init(t); acb_init(zp); acb_init(zk); acb_init(pk);
    acb_init(w); acb_init(p1);
    acb_add_ui(p1, p, 1, prec);                     /* p + 1 */
    acb_one(c + 0);
    for (slong k = 1; k <= K; k++) {
        acb_zero(s);
        for (slong j = 1; j <= k; j++) {
            acb_mul_si(t, p1, j, prec);                 /* (p + 1) j - k */
            acb_sub_si(t, t, k, prec);
            acb_div_si(t, t, j + 1, prec);              /* g_j = 1/(j + 1) */
            acb_addmul(s, t, c + k - j, prec);
        }
        acb_div_si(c + k, s, k, prec);
    }
    acb_pow(zp, z, p, prec);                        /* z^p, principal */
    acb_one(zk);
    acb_zero(res);
    for (slong k = 0; k <= K; k++) {
        acb_add_si(pk, p, k, prec);
        acb_pow(w, pk, n, prec);                    /* (p + k)^n */
        acb_mul(t, c + k, zk, prec);
        acb_div(t, t, w, prec);
        acb_add(res, res, t, prec);
        acb_mul(zk, zk, z, prec);
    }
    acb_mul(res, res, zp, prec);
    acb_rgamma(t, p1, prec);
    acb_mul(res, res, t, prec);
    _acb_vec_clear(c, K + 1);
    acb_clear(s); acb_clear(t); acb_clear(zp); acb_clear(zk); acb_clear(pk);
    acb_clear(w); acb_clear(p1);
}

/* Tanh-sinh (double-exponential) quadrature of f over [0, 1], for integrands
 * with integrable singularities at either end. f receives the node t and its
 * complement 1 - t, each computed directly (1/(1 + e^-2s) and e^-2s/(1 + e^-2s))
 * so a logarithm of either keeps full relative accuracy at the endpoints. The
 * step halves until two successive sums agree to 2^-(prec+4); the difference
 * of the last two is added to the result's radius, so the caller's precision
 * ladder sees an unconverged sum as an inaccurate one. Indeterminate when no
 * level converges. */
typedef void (*nb_qfn)(acb_t out, const arb_t t, const arb_t omt, const void* ctx, slong prec);

static void nb_tanh_sinh(acb_t res, nb_qfn f, const void* ctx, slong prec) {
    slong wp = prec + 40;   /* the node sum carries ~2^16 terms' rounding */
    double khmax = asinh((double)(wp + 60) * 0.2206356) + 0.5;  /* ln2/pi */
    int maxlevel = 6 + (int)(log2((double)prec));
    acb_t S, prev, v, d;
    arb_t pi, h, kh, sh, ch, s2, e, onepe, t, omt, wgt;
    acb_init(S); acb_init(prev); acb_init(v); acb_init(d);
    arb_init(pi); arb_init(h); arb_init(kh); arb_init(sh); arb_init(ch);
    arb_init(s2); arb_init(e); arb_init(onepe); arb_init(t); arb_init(omt); arb_init(wgt);
    arb_const_pi(pi, wp);
    int done = 0;
    for (int level = 2; level <= maxlevel && !done; level++) {
        arb_one(h); arb_mul_2exp_si(h, h, -level);
        /* the centre node t = 1/2 */
        arb_set_d(t, 0.5); arb_set_d(omt, 0.5);
        f(v, t, omt, ctx, wp);
        arb_mul(wgt, h, pi, wp); arb_mul_2exp_si(wgt, wgt, -2);    /* h pi/4 */
        acb_mul_arb(S, v, wgt, wp);
        slong kmax = (slong)(khmax * (double)(1 << level)) + 1;
        for (slong k = 1; k <= kmax; k++) {
            arb_mul_si(kh, h, k, wp);
            arb_sinh_cosh(sh, ch, kh, wp);
            arb_mul(s2, sh, pi, wp);                               /* 2s = pi sinh(kh) */
            arb_neg(e, s2); arb_exp(e, e, wp);                     /* e^-2s */
            arb_add_ui(onepe, e, 1, wp);
            arb_inv(t, onepe, wp);                                 /* 1/(1 + e^-2s) */
            arb_mul(omt, e, t, wp);                                /* e^-2s/(1 + e^-2s) */
            /* w = h pi cosh(kh) e^-2s / (1 + e^-2s)^2 */
            arb_mul(wgt, h, pi, wp); arb_mul(wgt, wgt, ch, wp);
            arb_mul(wgt, wgt, omt, wp); arb_mul(wgt, wgt, t, wp);
            f(v, t, omt, ctx, wp);                                 /* the node near 1 */
            if (acb_is_finite(v)) acb_addmul_arb(S, v, wgt, wp);
            f(v, omt, t, ctx, wp);                                 /* its mirror near 0 */
            if (acb_is_finite(v)) acb_addmul_arb(S, v, wgt, wp);
            if (arb_is_zero(omt)) break;
        }
        if (level > 2) {
            /* Midpoints only: the balls' accumulated rounding radius is not the
             * discretisation error, and would keep this test from ever passing. */
            acb_get_mid(d, S);
            acb_sub(d, d, prev, wp);
            acb_get_mid(d, d);
            mag_t md, ms; mag_init(md); mag_init(ms);
            acb_get_mag(md, d); acb_get_mag(ms, S);
            mag_mul_2exp_si(ms, ms, -(prec + 4));
            if (mag_cmp(md, ms) <= 0 && acb_is_finite(S)) {
                acb_get_mid(res, S);
                acb_add_error_mag(res, md);
                done = 1;
            }
            mag_clear(md); mag_clear(ms);
        }
        acb_get_mid(prev, S);
    }
    if (!done) acb_indeterminate(res);
    acb_clear(S); acb_clear(prev); acb_clear(v); acb_clear(d);
    arb_clear(pi); arb_clear(h); arb_clear(kh); arb_clear(sh); arb_clear(ch);
    arb_clear(s2); arb_clear(e); arb_clear(onepe); arb_clear(t); arb_clear(omt); arb_clear(wgt);
}

/* The integrand of S_{n,p}(z) = 1/(Gamma(n) Gamma(p+1)) Int_0^1
 * (-Log t)^(n-1) (-Log(1 - z t))^p dt/t on one of three pieces of [0, 1]:
 * the whole interval, or, for a real z > 1 whose branch point t = 1/z lies on
 * it, [0, 1/z] and [1/z, 1]. Each piece is mapped to tau in [0, 1] so that the
 * quantity that vanishes at its ends is formed without cancellation:
 *   whole:  t = tau,                 1 - z t = (1 - tau) - (z - 1) tau
 *   left:   t = c tau (c = 1/z),     1 - z t = 1 - tau
 *   right:  t = c + (1 - c) tau,     1 - z t = (1 - z) tau   (negative: Log
 *           takes the principal + I Pi, the reference's side of the cut). */
typedef struct {
    acb_t n1, p, z, zm1;   /* n - 1, p, z, z - 1 */
    arb_t c, omc;          /* the split point 1/z and 1 - 1/z */
    int piece;             /* 0 whole, 1 left, 2 right */
    int p_int;             /* p an exact small integer: acb_pow_si */
    slong p_si;
} nb_nielsen_ctx;

static void nb_nielsen_integrand(acb_t out, const arb_t tau, const arb_t omtau,
                                 const void* vctx, slong prec) {
    const nb_nielsen_ctx* C = (const nb_nielsen_ctx*)vctx;
    arb_t t, omt, r;
    acb_t w, lw, lt;
    arb_init(t); arb_init(omt); arb_init(r);
    acb_init(w); acb_init(lw); acb_init(lt);
    if (C->piece == 0) {
        arb_set(t, tau); arb_set(omt, omtau);
        acb_mul_arb(w, C->zm1, tau, prec);
        acb_neg(w, w);
        acb_add_arb(w, w, omtau, prec);
    } else if (C->piece == 1) {
        arb_mul(t, C->c, tau, prec);
        arb_mul(omt, C->c, tau, prec); arb_sub_ui(omt, omt, 1, prec); arb_neg(omt, omt);
        acb_set_arb(w, omtau);
    } else {
        arb_mul(t, C->omc, tau, prec); arb_add(t, t, C->c, prec);
        arb_mul(omt, C->omc, omtau, prec);
        acb_mul_arb(w, C->zm1, tau, prec);
        acb_neg(w, w);
    }
    /* -Log t = Log1p((1 - t)/t), accurate as t -> 1 */
    arb_div(r, omt, t, prec);
    arb_log1p(r, r, prec);
    acb_set_arb(lt, r);
    /* -Log(1 - u) for the u = z t (or tau) that vanishes at the left end,
     * through log1p: Log of 1 - tiny cancels, and a fractional power of the
     * resulting ball about 0 is worthless. */
    if (C->piece != 2) {
        acb_t u; acb_init(u);
        if (C->piece == 0) acb_mul_arb(u, C->z, t, prec);
        else               acb_set_arb(u, tau);
        mag_t mu; mag_init(mu); acb_get_mag(mu, u);
        if (mag_cmp_2exp_si(mu, -1) < 0) {
            acb_neg(u, u);
            acb_log1p(lw, u, prec);
        } else {
            acb_log(lw, w, prec);
        }
        mag_clear(mu); acb_clear(u);
    } else {
        acb_log(lw, w, prec);
    }
    acb_neg(lw, lw);
    if (C->p_int) acb_pow_si(lw, lw, C->p_si, prec);
    else          acb_pow(lw, lw, C->p, prec);
    acb_pow(lt, lt, C->n1, prec);
    acb_mul(out, lt, lw, prec);
    acb_div_arb(out, out, t, prec);
    if (C->piece == 1) acb_mul_arb(out, out, C->c, prec);
    if (C->piece == 2) acb_mul_arb(out, out, C->omc, prec);
    arb_clear(t); arb_clear(omt); arb_clear(r);
    acb_clear(w); acb_clear(lw); acb_clear(lt);
}

/* S_{n,p}(z) by quadrature of its Mellin-type integral; Re n > 0. */
static void nb_nielsen_quad(acb_t res, const acb_t n, const acb_t p, const acb_t z, slong prec) {
    nb_nielsen_ctx C;
    acb_init(C.n1); acb_init(C.p); acb_init(C.z); acb_init(C.zm1);
    arb_init(C.c); arb_init(C.omc);
    acb_sub_ui(C.n1, n, 1, prec);
    acb_set(C.p, p);
    acb_set(C.z, z);
    acb_sub_ui(C.zm1, z, 1, prec);
    C.p_int = acb_is_int(p) && arb_is_exact(acb_realref(p)) &&
              arf_cmpabs_2exp_si(arb_midref(acb_realref(p)), 20) < 0;
    C.p_si = C.p_int ? arf_get_si(arb_midref(acb_realref(p)), ARF_RND_NEAR) : 0;
    acb_t part, g;
    acb_init(part); acb_init(g);
    int split = acb_is_real(z) && arf_cmp_si(arb_midref(acb_realref(z)), 1) > 0 && !arb_contains_si(acb_realref(z), 1);   /* z > 1: t = 1/z on the path */
    if (split) {
        arb_inv(C.c, acb_realref(z), prec);
        arb_sub_ui(C.omc, C.c, 1, prec); arb_neg(C.omc, C.omc);
        C.piece = 1; nb_tanh_sinh(res, nb_nielsen_integrand, &C, prec);
        C.piece = 2; nb_tanh_sinh(part, nb_nielsen_integrand, &C, prec);
        acb_add(res, res, part, prec);
    } else {
        C.piece = 0; nb_tanh_sinh(res, nb_nielsen_integrand, &C, prec);
    }
    acb_rgamma(g, n, prec);                         /* 1/(Gamma(n) Gamma(p + 1)) */
    acb_mul(res, res, g, prec);
    acb_add_ui(part, p, 1, prec);
    acb_rgamma(g, part, prec);
    acb_mul(res, res, g, prec);
    acb_clear(part); acb_clear(g);
    acb_clear(C.n1); acb_clear(C.p); acb_clear(C.z); acb_clear(C.zm1);
    arb_clear(C.c); arb_clear(C.omc);
}

/* The method for one S_{n,p}(z) evaluation (the caller has already decided
 * the call is one the reference evaluates): the Stirling series for a positive
 * integer p and |z| <= 3/4, the Miller series for any other p with |z| <= 1/2
 * (or Re n <= 0, where the integral diverges at t = 0), the quadrature
 * otherwise. */
/* A part whose ball contains zero and whose midpoint is negligible beside the
 * other part is an exact zero: the series' principal powers of positive reals
 * and the quadrature's rounding leave an imaginary dust of ~2^-prec (and a real
 * one on a value that is purely imaginary). */
static void nb_clean_parts(acb_t r, slong prec) {
    arb_ptr part[2] = { acb_realref(r), acb_imagref(r) };
    for (int i = 0; i < 2; i++) {
        arb_ptr a = part[i], b = part[1 - i];
        if (!arb_contains_zero(a) || arb_is_zero(a)) continue;
        mag_t ma, mb; mag_init(ma); mag_init(mb);
        arb_get_mag(ma, a); arb_get_mag(mb, b);
        mag_mul_2exp_si(mb, mb, -(prec - 8));
        if (mag_cmp(ma, mb) <= 0) arb_zero(a);
        mag_clear(ma); mag_clear(mb);
    }
}

static void nb_nielsen_gen(acb_t res, const acb_t n_in, const acb_t p_in, const acb_t z, slong prec) {
    /* local copies: GCC's -Wstringop-overread misreads arb's inline helpers on
     * the const parameters */
    acb_t n, p; acb_init(n); acb_init(p); acb_set(n, n_in); acb_set(p, p_in);
    mag_t mz; mag_init(mz); acb_get_mag(mz, z);
    double az = mag_get_d(mz);
    mag_clear(mz);
    int p_int = acb_is_int(p) && arb_is_positive(acb_realref(p)) &&
                arf_cmpabs_2exp_si(arb_midref(acb_realref(p)), 10) < 0;
    int re_n_pos = arb_is_positive(acb_realref(n));
    if (p_int && az <= 0.75) {
        nb_nielsen(res, n, arf_get_si(arb_midref(acb_realref(p)), ARF_RND_NEAR), z, prec);
    } else if (az < 1.0 && (az <= 0.5 || !re_n_pos)) {
        nb_nielsen_series_gen(res, n, p, z, prec);
    } else if (re_n_pos) {
        nb_nielsen_quad(res, n, p, z, prec);
    } else {
        acb_indeterminate(res);
    }
    if (acb_is_finite(res)) nb_clean_parts(res, prec);
    acb_clear(n); acb_clear(p);
}

Expr* flint_num_nielsen_polylog(const Expr* n, const Expr* p, const Expr* z) {
    return nb_eval3(n, p, z, nb_nielsen_gen);
}

Expr* flint_num_polylog(const Expr* s, const Expr* z) {
    return nb_eval2(s, z, acb_polylog);   /* acb_polylog(w, s, z, prec) */
}

/* The machine twin: Li_s(z) at 53 bits for machine s and z, on the precision
 * ladder.  A real order with a real z < 1 is real (no cut there): an imaginary
 * ball containing 0 is read as 0. */
bool flint_polylog_d(double sr, double si, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(sr) || !isfinite(si) || !isfinite(zr) || !isfinite(zi)) return false;
    acb_t S, Z, R;
    acb_init(S); acb_init(Z); acb_init(R);
    arb_set_d(acb_realref(S), sr); arb_set_d(acb_imagref(S), si);
    arb_set_d(acb_realref(Z), zr); arb_set_d(acb_imagref(Z), zi);
    bool real = si == 0.0 && zi == 0.0 && zr < 1.0;
    bool ok = false;
    slong wp = 53 + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(53);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        acb_polylog(R, S, Z, wp);
        if (real && acb_is_finite(R) && arb_contains_zero(acb_imagref(R))) arb_zero(acb_imagref(R));
        if (nb_should_retry(R, 53, attempt)) { wp = nb_next_wp(R, wp, 53); continue; }
        if (nb_emit_bits(R, 53) > 0) {
            *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
            *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
            ok = isfinite(*rr) && isfinite(*ri);
        }
        break;
    }
    acb_clear(S); acb_clear(Z); acb_clear(R);
    nb_ladder_end(prot, stopped);
    return ok;
}

/* Airy Ai/Bi and their derivatives (which: 0 Ai, 1 Ai', 2 Bi, 3 Bi'), through
 * acb_hypgeom_airy. The functions are entire -- no branch cuts -- so arb's
 * values match directly. They get their own ladder instead of nb_eval1's:
 *
 *  - Phase guard. For large |z| the value is exp(-+zeta) times a slowly
 *    varying factor, zeta = (2/3) z^(3/2), and an ABSOLUTE error d in zeta is
 *    a relative error d in the value (and, on the oscillatory rays, a phase
 *    error d). The first rung therefore carries 1.5 log2|z| extra bits, so
 *    zeta reaches 2^-outb absolutely; nb_eval1 started at outb + 32 and, at
 *    z = -10^300 (zeta ~ 7*10^449), its ball covered the whole envelope.
 *  - No zero-ball acceptance. nb_emit_bits emits the midpoint of a ball that
 *    contains 0 when its radius is below 2^-outb in ABSOLUTE terms: right for
 *    a function that may vanish, wrong here. |Ai(-10^300)| ~ 10^-75 is below
 *    2^-100, so AiryAi[-10^300`30] came back as 0``30 from the envelope-wide
 *    ball [0 +- 10^-75]. An Airy function at a representable nonzero point
 *    is not exactly 0, so such a ball is always a shortfall: climb, and on
 *    exhausting the ladder decline (the caller's MPFR core answers).
 *  - Abort-protected (evaluator-free) with a deadline poll between rungs: a
 *    TimeConstrained timeout at 20000 digits otherwise unwound through
 *    arb's frames and leaked them (11.5 MB over 17 timeouts).
 *  - Past MPFR's exponent range the value is Overflow[] with General::ovfl
 *    (AiryBi[10.^300], as the reference), through the nonfinite funnel. */

static Expr* nb_airy_eval(const Expr* z, int which) {
    const Expr* args[1] = { z };
    slong outb = pick_out_bits(args, 1);
    acb_t Z, R;
    acb_init(Z); acb_init(R);
    Expr* out = NULL;
    if (!expr_to_acb(z, Z, outb + NB_GUARD)) { acb_clear(Z); acb_clear(R); return NULL; }
    slong extra = 0;
    {
        mag_t m; mag_init(m);
        acb_get_mag(m, Z);
        if (mag_cmp_2exp_si(m, 4) > 0) {
            double l2 = mag_get_d_log2_approx(m);
            if (l2 > 1.0e6) l2 = 1.0e6;   /* arb's own range bounds it far earlier */
            extra = (slong)(1.5 * l2) + 8;
        }
        mag_clear(m);
    }
    abort_protect_push();
    slong wp = outb + NB_GUARD + extra;
    for (int attempt = 0; ; attempt++) {
        if (tc_deadline_passed()) { tc_note_deadline(); break; }
        if (!expr_to_acb(z, Z, wp)) break;
        acb_hypgeom_airy(which == 0 ? R : NULL, which == 1 ? R : NULL,
                         which == 2 ? R : NULL, which == 3 ? R : NULL, Z, wp);
        if (!acb_is_finite(R)) {
            if (attempt >= NB_MAX_DOUBLINGS) break;
            wp *= 2; continue;
        }
        if (!acb_contains_zero(R) && acb_rel_accuracy_bits(R) >= outb + 10) {   /* +10: rounds right */
            out = acb_to_expr(R, outb);
            break;
        }
        if (attempt >= NB_MAX_DOUBLINGS) {
            slong acc = acb_contains_zero(R) ? 0 : acb_rel_accuracy_bits(R);
            if (acc > 2) out = acb_to_expr(R, acc);   /* the bits the ball has */
            break;
        }
        wp = nb_next_wp(R, wp, outb);
    }
    abort_protect_pop();
    acb_clear(Z); acb_clear(R);
    if (out && out->type == EXPR_FUNCTION && out->data.function.arg_count == 0 &&
        out->data.function.head->type == EXPR_SYMBOL &&
        out->data.function.head->data.symbol.name == SYM_Overflow) {
        expr_free(out);                          /* announce it: General::ovfl */
        out = numeric_sanitize_nonfinite(expr_new_real(HUGE_VAL));
    }
    return out;
}

Expr* flint_num_airy_ai(const Expr* z)       { return nb_airy_eval(z, 0); }
/* The error functions are entire, so arb's values need no branch adjustment.
 * Used for large complex |z|, where the MPFR Maclaurin series needs |z|^2/ln2
 * guard bits and ~e|z|^2 terms (16 s at |z| = 100 vs milliseconds here). */
Expr* flint_num_erf(const Expr* z)  { return nb_eval1(z, acb_hypgeom_erf);  }
Expr* flint_num_erfc(const Expr* z) { return nb_eval1(z, acb_hypgeom_erfc); }
Expr* flint_num_barnesg(const Expr* z) { return nb_eval1(z, acb_barnes_g); }
Expr* flint_num_erfi(const Expr* z) { return nb_eval1(z, acb_hypgeom_erfi); }
Expr* flint_num_airy_ai_prime(const Expr* z) { return nb_airy_eval(z, 1); }
Expr* flint_num_airy_bi(const Expr* z)       { return nb_airy_eval(z, 2); }
Expr* flint_num_airy_bi_prime(const Expr* z) { return nb_airy_eval(z, 3); }

Expr* flint_num_lerchphi(const Expr* z, const Expr* s, const Expr* a) {
    return nb_eval3(z, s, a, acb_dirichlet_lerch_phi);  /* (res, z, s, a, prec) */
}

/* The approximant of depth M of the positive continued fraction (DLMF 8.19.17
 * before its even contraction, A&S 5.1.22)
 *     e^x E_s(x) = 1/(x + s/(1 + 1/(x + (s+1)/(1 + 2/(x + (s+2)/(1 + ...)))))),
 * partial numerators a_{2j-1} = s + j - 1, a_{2j} = j over denominators 1, x
 * in turn: the tail beyond level M set to 0, evaluated backward. */
static void nb_expint_cf_approx(arb_t out, const arb_t s, const arb_t x, slong M, slong prec) {
    arb_t t, a;
    arb_init(t); arb_init(a);
    arb_zero(t);                                   /* tail */
    for (slong lvl = M; lvl >= 1; lvl--) {
        slong j = (lvl + 1) / 2;
        if (lvl & 1) { arb_add_si(a, s, j - 1, prec); }   /* a = s + j - 1, b = 1 */
        else         { arb_set_si(a, j); }                /* a = j, b = x */
        /* t <- a / (b + t) */
        if (lvl & 1) arb_add_ui(t, t, 1, prec);
        else         arb_add(t, t, x, prec);
        arb_div(t, a, t, prec);
    }
    arb_add(t, t, x, prec);
    arb_inv(out, t, prec);
    arb_clear(t); arb_clear(a);
}

/* E_s(x) for real s >= 1e6 and real x > 0. arb's general E_s costs time
 * growing with s (ExpIntegralE[10^14, 1.] took 2.6 s, 10^15 did not return),
 * and that is also where the machine kernel's underflow promotion lands
 * (ExpIntegralE[10^15, 1000.] underflows a double and is recomputed here;
 * audit ExpIntegralE#1). All elements of the fraction above are positive, so
 * its approximants alternate about the value (successive ones bracket it):
 * the union of depths M and M + 1 is a rigorous enclosure, and for s this
 * large it is tight after a handful of levels. res is indeterminate outside
 * this regime (the caller then uses arb's E_s). */
static void nb_expint_large(acb_t res, const acb_t s, const acb_t z, slong prec) {
    if (!acb_is_real(s) || !acb_is_real(z)) { acb_indeterminate(res); return; }
    arb_t S, X, f0, f1, ex;
    arb_init(S); arb_init(X); arb_init(f0); arb_init(f1); arb_init(ex);
    acb_get_real(S, s);
    acb_get_real(X, z);
    int ok = 0;
    if (!arb_is_positive(X) || !(arf_cmp_si(arb_midref(S), 1000000) > 0)) goto done;
    for (slong M = 8; M <= 4 * prec + 64; M *= 2) {
        nb_expint_cf_approx(f0, S, X, M, prec);
        nb_expint_cf_approx(f1, S, X, M + 1, prec);
        arb_union(f0, f0, f1, prec);
        if (arb_rel_accuracy_bits(f0) >= prec - 4) { ok = 1; break; }
    }
    if (ok) {
        arb_neg(ex, X);
        arb_exp(ex, ex, prec);
        arb_mul(acb_realref(res), f0, ex, prec);
        arb_zero(acb_imagref(res));
    }
done:
    if (!ok) acb_indeterminate(res);
    arb_clear(S); arb_clear(X); arb_clear(f0); arb_clear(f1); arb_clear(ex);
}

Expr* flint_num_expint(const Expr* s, const Expr* z) {
    Expr* v = nb_eval2(s, z, nb_expint_large);   /* declines outside its regime */
    if (v) return v;
    return nb_eval2(s, z, acb_hypgeom_expint);    /* (res, s, z, prec) */
}

/* The upper incomplete gamma Gamma(a, z), principal branch (cut on z < 0, the
 * value there the limit from above).  arb picks the route itself -- the
 * asymptotic series for large |z|, the 1F1 representations otherwise, and for
 * an a that is an exact nonpositive integer (a ball of radius 0) the
 * Gamma(-n, z) = z^-n E_(n+1)(z) form, where Gamma(a) has a pole and the
 * lower-series route Gamma(a) - gamma(a, z) has no meaning.  Near such an a
 * the 1F1 route cancels; the ladder (nb_eval_ex) climbs until the ball has the
 * bits.  A pole (z = 0 with Re a <= 0) is a non-finite ball: NULL. */
static void nb_gamma_upper(acb_t res, const acb_t a, const acb_t z, slong prec) {
    acb_hypgeom_gamma_upper(res, a, z, 0, prec);
}

Expr* flint_num_gamma_upper(const Expr* a, const Expr* z) {
    return nb_eval2(a, z, nb_gamma_upper);
}

/* Its machine twin, the last resort of gamma_upper_machine (gamma.c): the same
 * arb kernel on exact double inputs, on the shared ladder (nb_should_retry /
 * nb_next_wp), rounded to the nearest double from a certified ball.  A
 * non-finite ball is a pole (z = 0, Re a <= 0): false. */
bool flint_gamma_upper_d(double ar, double ai, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(ar) || !isfinite(ai) || !isfinite(zr) || !isfinite(zi)) return false;
    acb_t A, Z, R;
    acb_init(A); acb_init(Z); acb_init(R);
    arb_set_d(acb_realref(A), ar); arb_set_d(acb_imagref(A), ai);
    arb_set_d(acb_realref(Z), zr); arb_set_d(acb_imagref(Z), zi);
    bool ok = false;
    slong wp = 53 + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(53);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        nb_gamma_upper(R, A, Z, wp);
        if (nb_should_retry(R, 53, attempt)) { wp = nb_next_wp(R, wp, 53); continue; }
        if (nb_emit_bits(R, 53) > 0) {
            *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
            *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
            ok = isfinite(*rr) && isfinite(*ri);
        }
        break;
    }
    acb_clear(A); acb_clear(Z); acb_clear(R);
    nb_ladder_end(prot, stopped);
    return ok;
}

static void nb_legp0(acb_t r, const acb_t n, const acb_t m, const acb_t z, slong p) { acb_hypgeom_legendre_p(r, n, m, z, 0, p); }
static void nb_legp1(acb_t r, const acb_t n, const acb_t m, const acb_t z, slong p) { acb_hypgeom_legendre_p(r, n, m, z, 1, p); }
static void nb_legq0(acb_t r, const acb_t n, const acb_t m, const acb_t z, slong p) { acb_hypgeom_legendre_q(r, n, m, z, 0, p); }
static void nb_legq1(acb_t r, const acb_t n, const acb_t m, const acb_t z, slong p) { acb_hypgeom_legendre_q(r, n, m, z, 1, p); }

Expr* flint_num_legendre_p(const Expr* n, const Expr* m, const Expr* z, int type) {
    return nb_eval3(n, m, z, type ? nb_legp1 : nb_legp0);
}
/* arb's Q_nu^mu loses about |nu| bits to cancellation (its hypergeometric
 * representation) and returns a non-finite ball when that exceeds the working
 * precision -- at 85 bits for LegendreQ[1025, 0.3]. So the first rung carries
 * |nu| extra bits (|nu| <= 10^5; beyond, the ladder alone) and a non-finite
 * ball climbs instead of declining (audit LegendreQ#2, #3). */
Expr* flint_num_legendre_q(const Expr* n, const Expr* m, const Expr* z, int type) {
    const Expr* args[3] = { n, m, z };
    slong extra = 0;
    acb_t N; acb_init(N);
    if (expr_to_acb(n, N, 64) && acb_is_finite(N)) {
        double nd = arf_get_d(arb_midref(acb_realref(N)), ARF_RND_NEAR);
        if (fabs(nd) <= 1e5) extra = (slong)fabs(nd);
    }
    acb_clear(N);
    return nb_eval_ex(args, 3, pick_out_bits(args, 3), NULL, NULL,
                      type ? nb_legq1 : nb_legq0, extra, 1);
}

/* StieltjesGamma[n] or StieltjesGamma[n, a]; n a non-negative integer. The fmpz
 * order does not fit the nb_fn* shapes, so this one climbs the ladder by hand.
 * `a` governs the precision; the default a = 1 is exact, hence the 53-bit floor. */
Expr* flint_num_stieltjes(const Expr* n, const Expr* a) {
    fmpz_t N; fmpz_init(N);
    if (!expr_to_fmpz(n, N) || fmpz_sgn(N) < 0) { fmpz_clear(N); return NULL; }
    const Expr* args[1] = { a ? a : n };
    slong outb = a ? pick_out_bits(args, 1) : 53;
    acb_t A, R; acb_init(A); acb_init(R);
    Expr* out = NULL;
    slong wp = outb + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (a && !expr_to_acb(a, A, wp)) break;
        if (!a) acb_one(A);
        acb_dirichlet_stieltjes(R, N, A, wp);
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    acb_clear(A); acb_clear(R);
    fmpz_clear(N);
    nb_ladder_end(prot, stopped);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Dirichlet L-functions                                              */
/* ------------------------------------------------------------------ */
/* The character arrives as a callback giving chi*(n) = exp(2 Pi I num/den) for
 * a primitive character mod q (src/special_functions/dirichlet.c owns the
 * labelling); it is set on FLINT's OWN generators, so FLINT's Conrey labels
 * never have to agree with Mathematica's. Euler factors (1 - chi*(p) p^-s) for
 * the primes dividing the modulus but not the conductor are applied in arb. */

static int nb_dirichlet_char(dirichlet_group_t G, dirichlet_char_t x, uint64_t q,
                             uint64_t den, flint_chi_exp_fn fn, const void* ctx) {
    dirichlet_group_init(G, (ulong)q);
    dirichlet_char_init(x, G);
    for (slong i = 0; i < G->num; i++) {
        uint64_t num = 0;
        if (!fn(ctx, (uint64_t)G->generators[i], &num)) return 0;
        ulong phi = G->P[i].phi.n;
        /* log = num * phi / den, an integer for a genuine character. */
        mpz_t t; mth_mpz_init_set_u64(t, (uint64_t)num);
        mth_mpz_mul_u64(t, t, (uint64_t)phi);
        int ok = mth_mpz_divisible_u64_p(t, (uint64_t)den);
        if (ok) { mth_mpz_divexact_u64(t, t, (uint64_t)den); x->log[i] = (ulong)mth_mpz_fdiv_u64(t, (uint64_t)phi); }
        mpz_clear(t);
        if (!ok) return 0;
    }
    _dirichlet_char_exp(x, G);
    return 1;
}

/* res *= prod (1 - chi*(p) p^-s). */
static void nb_dirichlet_euler(acb_t res, const acb_t s, int neul, const uint64_t* ep,
                               const uint64_t* enm, uint64_t den, slong prec) {
    acb_t f, c, ps;
    acb_init(f); acb_init(c); acb_init(ps);
    for (int i = 0; i < neul; i++) {
        fmpq_t r; fmpq_init(r);
        fmpq_set_si(r, (slong)(2 * (enm[i] % den)), (ulong)den);
        arb_sin_cos_pi_fmpq(acb_imagref(c), acb_realref(c), r, prec);
        fmpq_clear(r);
        acb_set_ui(ps, (ulong)ep[i]);
        acb_neg(f, s);
        acb_pow(ps, ps, f, prec);
        acb_mul(f, c, ps, prec);
        acb_sub_ui(f, f, 1, prec);
        acb_neg(f, f);
        acb_mul(res, res, f, prec);
    }
    acb_clear(f); acb_clear(c); acb_clear(ps);
}

Expr* flint_num_dirichlet_l(const Expr* s, uint64_t q, uint64_t den,
                            flint_chi_exp_fn fn, const void* ctx,
                            int neul, const uint64_t* eul_p, const uint64_t* eul_num) {
    dirichlet_group_t G; dirichlet_char_t x;
    if (!nb_dirichlet_char(G, x, q, den, fn, ctx)) {
        dirichlet_char_clear(x); dirichlet_group_clear(G);
        return NULL;
    }
    const Expr* args[1] = { s };
    slong outb = pick_out_bits(args, 1);
    acb_t S, R; acb_init(S); acb_init(R);
    Expr* out = NULL;
    slong wp = outb + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!expr_to_acb(s, S, wp)) break;
        acb_dirichlet_l(R, S, G, x, wp);
        if (neul) nb_dirichlet_euler(R, S, neul, eul_p, eul_num, den, wp);
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    acb_clear(S); acb_clear(R);
    dirichlet_char_clear(x); dirichlet_group_clear(G);
    nb_ladder_end(prot, stopped);
    return out;
}

/* Value and first derivative of L(s, chi*) * prod (1 - chi*(p) p^-s) at the
 * ball s: J[0] = value, J[1] = d/ds.
 *
 * For a non-principal chi* (q > 1) the jet is assembled from DEFLATED Hurwitz
 * zeta series, L(s) = q^-s sum_a chi(a) (zeta(s, a/q) - 1/(s-1)), which is
 * exact because sum_a chi(a) = 0 and makes every term entire: a ball containing
 * s = 1 stays finite and wide balls are far less overestimated than with
 * acb_dirichlet_l_jet, whose Hurwitz poles cancel only in exact arithmetic.
 * The principal case (q = 1, Zeta) keeps arb's own jet -- its pole is real.
 * Each Euler factor is the jet (1 - c p^-s, c log(p) p^-s), multiplied in. */
static void nb_dl_jet_hurwitz(acb_struct* J, const acb_t s, const dirichlet_group_t G,
                              const dirichlet_char_t x, slong prec) {
    ulong q = G->q;
    acb_poly_t S, Z; acb_t a, c, acc0, acc1, lq, t;
    acb_poly_init(S); acb_poly_init(Z);
    acb_init(a); acb_init(c); acb_init(acc0); acb_init(acc1); acb_init(lq); acb_init(t);
    acb_poly_set_coeff_acb(S, 0, s);
    acb_poly_set_coeff_si(S, 1, 1);                       /* s + eps */
    for (ulong k = 1; k < q; k++) {
        if (n_gcd(k, q) != 1) continue;
        acb_dirichlet_chi(c, G, x, k, prec);
        acb_set_ui(a, k); acb_div_ui(a, a, q, prec);
        acb_poly_zeta_series(Z, S, a, 1, 2, prec);
        acb_poly_get_coeff_acb(t, Z, 0); acb_addmul(acc0, c, t, prec);
        acb_poly_get_coeff_acb(t, Z, 1); acb_addmul(acc1, c, t, prec);
    }
    /* times q^-s = q^-s (1 - eps log q) */
    acb_set_ui(lq, q); acb_log(lq, lq, prec);
    acb_mul(t, lq, s, prec); acb_neg(t, t); acb_exp(t, t, prec);   /* q^-s */
    acb_mul(J, acc0, t, prec);
    acb_mul(acc1, acc1, t, prec);
    acb_submul(acc1, J, lq, prec);
    acb_set(J + 1, acc1);
    acb_poly_clear(S); acb_poly_clear(Z);
    acb_clear(a); acb_clear(c); acb_clear(acc0); acb_clear(acc1); acb_clear(lq); acb_clear(t);
}

/* The functional equation of a REAL primitive character (root number 1) as a
 * jet: L(s) = (q/Pi)^(1/2-s) Gamma((1-s+d)/2) / Gamma((s+d)/2) L(1-s). Used on
 * the left half-plane, where Hurwitz balls are hopeless. */
static void nb_dl_jet_fe(acb_struct* J, const acb_t s, const dirichlet_group_t G,
                         const dirichlet_char_t x, slong prec) {
    int d = dirichlet_parity_char(G, x);
    acb_poly_t S, A, B, C, P; acb_t t, lqp; acb_struct D[2];
    acb_poly_init(S); acb_poly_init(A); acb_poly_init(B); acb_poly_init(C); acb_poly_init(P);
    acb_init(t); acb_init(lqp); acb_init(D); acb_init(D + 1);
    acb_set_ui(lqp, G->q); acb_const_pi(t, prec); acb_div(lqp, lqp, t, prec); acb_log(lqp, lqp, prec);
    /* A = exp((1/2 - S) log(q/Pi)) */
    acb_one(t); acb_mul_2exp_si(t, t, -1); acb_sub(t, t, s, prec); acb_mul(t, t, lqp, prec);
    acb_poly_set_coeff_acb(A, 0, t);
    acb_neg(t, lqp); acb_poly_set_coeff_acb(A, 1, t);
    acb_poly_exp_series(A, A, 2, prec);
    /* B = Gamma((1 - S + d)/2) */
    acb_set_si(t, 1 + d); acb_sub(t, t, s, prec); acb_mul_2exp_si(t, t, -1);
    acb_poly_set_coeff_acb(B, 0, t);
    acb_set_si(t, -1); acb_mul_2exp_si(t, t, -1); acb_poly_set_coeff_acb(B, 1, t);
    acb_poly_gamma_series(B, B, 2, prec);
    /* C = 1/Gamma((S + d)/2) */
    acb_set_si(t, d); acb_add(t, t, s, prec); acb_mul_2exp_si(t, t, -1);
    acb_poly_set_coeff_acb(C, 0, t);
    acb_one(t); acb_mul_2exp_si(t, t, -1); acb_poly_set_coeff_acb(C, 1, t);
    acb_poly_rgamma_series(C, C, 2, prec);
    /* L(1 - S): value D0, derivative -D1 */
    acb_one(t); acb_sub(t, t, s, prec);
    nb_dl_jet_hurwitz(D, t, G, x, prec);
    acb_poly_fit_length(P, 2);
    acb_poly_set_coeff_acb(P, 0, D);
    acb_neg(t, D + 1); acb_poly_set_coeff_acb(P, 1, t);
    acb_poly_mullow(P, P, A, 2, prec);
    acb_poly_mullow(P, P, B, 2, prec);
    acb_poly_mullow(P, P, C, 2, prec);
    acb_poly_get_coeff_acb(J, P, 0);
    acb_poly_get_coeff_acb(J + 1, P, 1);
    acb_poly_clear(S); acb_poly_clear(A); acb_poly_clear(B); acb_poly_clear(C); acb_poly_clear(P);
    acb_clear(t); acb_clear(lqp); acb_clear(D); acb_clear(D + 1);
}

static void nb_dl_jet(acb_struct* J, const acb_t s, const dirichlet_group_t G,
                      const dirichlet_char_t x, int neul, const uint64_t* ep,
                      const uint64_t* enm, uint64_t den, slong prec) {
    if (G->q == 1) {
        acb_dirichlet_l_jet(J, s, G, x, 0, 2, prec);
    } else {
        arf_t ub; arf_init(ub);
        arb_get_ubound_arf(ub, acb_realref(s), prec);
        /* below -1/4, so that 1 - s stays clear of the s = 1 the Hurwitz form
         * cannot enclose; near 0 the Hurwitz form itself is well behaved. */
        arf_neg(ub, ub);
        int left = arf_cmp_2exp_si(ub, -2) > 0 && dirichlet_order_char(G, x) <= 2;
        arf_clear(ub);
        if (left) nb_dl_jet_fe(J, s, G, x, prec);
        else      nb_dl_jet_hurwitz(J, s, G, x, prec);
    }
    if (!neul) return;
    acb_t c, ps, f0, f1, t, lp;
    acb_init(c); acb_init(ps); acb_init(f0); acb_init(f1); acb_init(t); acb_init(lp);
    for (int i = 0; i < neul; i++) {
        fmpq_t r; fmpq_init(r);
        fmpq_set_si(r, (slong)(2 * (enm[i] % den)), (ulong)den);
        arb_sin_cos_pi_fmpq(acb_imagref(c), acb_realref(c), r, prec);
        fmpq_clear(r);
        acb_set_ui(ps, (ulong)ep[i]);
        acb_log(lp, ps, prec);
        acb_neg(t, s);
        acb_pow(ps, ps, t, prec);                /* p^-s            */
        acb_mul(t, c, ps, prec);                 /* c p^-s          */
        acb_one(f0); acb_sub(f0, f0, t, prec);   /* 1 - c p^-s      */
        acb_mul(f1, t, lp, prec);                /* c log p p^-s    */
        /* (J0, J1) * (f0, f1) */
        acb_mul(t, J + 1, f0, prec);
        acb_addmul(t, J, f1, prec);
        acb_set(J + 1, t);
        acb_mul(J, J, f0, prec);
    }
    acb_clear(c); acb_clear(ps); acb_clear(f0); acb_clear(f1); acb_clear(t); acb_clear(lp);
}

static void nb_dl_widen(const arb_t v, arf_t ylo, arf_t yhi, int* have, slong prec) {
    arf_t t; arf_init(t);
    arb_get_lbound_arf(t, v, prec);
    if (!*have || arf_cmp(t, ylo) < 0) arf_set(ylo, t);
    arb_get_ubound_arf(t, v, prec);
    if (!*have || arf_cmp(t, yhi) > 0) arf_set(yhi, t);
    arf_clear(t);
    *have = 1;
}

/* One certified piece of the enclosure over [lo, hi]; widens [*ylo, *yhi].
 *
 * Arb's L-function jet on a WIDE ball is badly overestimated (it sums Hurwitz
 * zetas whose poles cancel only in exact arithmetic: a ball over [1.1, 3] comes
 * back infinite), so the range is bisected until the derivative ball on a piece
 * excludes 0 -- that piece is monotone and its endpoint values bound it. Near a
 * genuine extremum the pieces never certify; at the depth limit such a piece is
 * bounded by the mean-value form L(mid) +- r sup|L'(piece)|, which is rigorous
 * and, at that width, tight. Bisection only recurses where certification
 * fails, so the cost is O(depth) pieces per extremum. */
static int nb_dl_iv_piece(const arf_t lo, const arf_t hi, int depth,
                          const dirichlet_group_t G, const dirichlet_char_t x,
                          int neul, const uint64_t* ep, const uint64_t* enm, uint64_t den,
                          arf_t ylo, arf_t yhi, int* have, slong prec) {
    acb_t S; acb_struct J[2];
    acb_init(S); acb_init(J); acb_init(J + 1);
    arb_set_interval_arf(acb_realref(S), lo, hi, prec);
    int ok = 0;
    nb_dl_jet(J, S, G, x, neul, ep, enm, den, prec);
    int fin = acb_is_finite(J + 1);
    if (fin && !arb_contains_zero(acb_realref(J + 1))) {
        acb_t P; acb_struct V[2];
        acb_init(P); acb_init(V); acb_init(V + 1);
        ok = 1;
        for (int e = 0; e < 2 && ok; e++) {
            acb_zero(P);
            arb_set_arf(acb_realref(P), e ? hi : lo);
            nb_dl_jet(V, P, G, x, neul, ep, enm, den, prec);
            if (!acb_is_finite(V)) ok = 0;
            else nb_dl_widen(acb_realref(V), ylo, yhi, have, prec);
        }
        acb_clear(P); acb_clear(V); acb_clear(V + 1);
    } else if (depth > 0) {
        arf_t mid; arf_init(mid);
        arf_add(mid, lo, hi, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_mul_2exp_si(mid, mid, -1);
        ok = nb_dl_iv_piece(lo, mid, depth - 1, G, x, neul, ep, enm, den, ylo, yhi, have, prec)
          && nb_dl_iv_piece(mid, hi, depth - 1, G, x, neul, ep, enm, den, ylo, yhi, have, prec);
        arf_clear(mid);
    } else if (fin) {
        /* L(mid) + [-r, r] * L'(piece) */
        acb_t P; acb_struct V[2]; arb_t rad, t;
        acb_init(P); acb_init(V); acb_init(V + 1); arb_init(rad); arb_init(t);
        acb_zero(P);
        arb_set(acb_realref(P), acb_realref(S));
        mag_zero(arb_radref(acb_realref(P)));               /* the midpoint */
        nb_dl_jet(V, P, G, x, neul, ep, enm, den, prec);
        if (acb_is_finite(V)) {
            arb_zero(rad);
            mag_set(arb_radref(rad), arb_radref(acb_realref(S)));   /* [-r, r] */
            arb_mul(t, rad, acb_realref(J + 1), prec);
            arb_add(t, t, acb_realref(V), prec);
            nb_dl_widen(t, ylo, yhi, have, prec);
            ok = 1;
        }
        acb_clear(P); acb_clear(V); acb_clear(V + 1); arb_clear(rad); arb_clear(t);
    }
    acb_clear(S); acb_clear(J); acb_clear(J + 1);
    return ok;
}

bool flint_dirichlet_l_interval(double lo, double hi, uint64_t q, uint64_t den,
                                flint_chi_exp_fn fn, const void* ctx,
                                int neul, const uint64_t* eul_p, const uint64_t* eul_num,
                                double* out_lo, double* out_hi) {
    if (!(lo <= hi)) return false;
    dirichlet_group_t G; dirichlet_char_t x;
    if (!nb_dirichlet_char(G, x, q, den, fn, ctx)) {
        dirichlet_char_clear(x); dirichlet_group_clear(G);
        return false;
    }
    /* Arb has no finite enclosure of these sums on a ball containing s = 1
     * (the Hurwitz poles cancel only pointwise), so such a range is declined
     * up front -- unevaluated, as Mathematica leaves it -- rather than bisected
     * towards a certain failure. A principal character has a real pole there. */
    if (lo <= 1.0 && 1.0 <= hi) {
        dirichlet_char_clear(x); dirichlet_group_clear(G);
        return false;
    }
    arf_t L, H, ylo, yhi;
    arf_init(L); arf_init(H); arf_init(ylo); arf_init(yhi);
    arf_set_d(L, lo); arf_set_d(H, hi);
    int have = 0;
    int ok = nb_dl_iv_piece(L, H, 12, G, x, neul, eul_p, eul_num, den, ylo, yhi, &have, 96);
    if (ok && have) {
        *out_lo = arf_get_d(ylo, ARF_RND_FLOOR);
        *out_hi = arf_get_d(yhi, ARF_RND_CEIL);
    }
    arf_clear(L); arf_clear(H); arf_clear(ylo); arf_clear(yhi);
    dirichlet_char_clear(x); dirichlet_group_clear(G);
    return ok && have;
}

/* ------------------------------------------------------------------ */
/*  Legendre elliptic integrals                                        */
/* ------------------------------------------------------------------ */
/* Arb's acb_elliptic_* use the PARAMETER convention m = k^2 and the
 * principal branch placement, so the complete integrals are straight
 * pass-throughs. The incomplete ones go through nb_ell_incomplete below. */

/* ---- Legendre integrals through Carlson's forms, cut-aware (nb_ell_*) ----
 *
 * Every incomplete Legendre integral is assembled from Carlson's symmetric
 * forms on the principal strip |Re phi| <= Pi/2 (DLMF 19.25.5, 19.25.7,
 * 19.25.14 after clearing the csc^2 scaling by homogeneity):
 *
 *   F(phi|m)    = s R_F(x, y, 1)
 *   E(phi|m)    = s R_F(x, y, 1) - (m/3) s^3 R_D(x, y, 1)
 *   Pi(n;phi|m) = s R_F(x, y, 1) + (n/3) s^3 R_J(x, y, 1, p)
 *
 * with s = Sin[phi], x = Cos[phi]^2, y = 1 - m s^2, p = 1 - n s^2, extended
 * off the strip by the quasi-period (+ 2k K, 2k E, 2k Pi(n|m)). This is
 * exactly Arb's own construction (acb_elliptic_f / e_inc / pi_inc agree with
 * it to the last bit on 3000 random complex triples), so off the cuts the
 * values are unchanged; what it adds is control over two things Arb's entry
 * points decide for themselves:
 *
 *  1. THE SIDE OF A CUT. y and p have cuts on (-oo, 0]: p is where the pole of
 *     R_J's integrand crosses its path, y where a square root's branch point
 *     does. An exact argument can put y or p exactly on the cut (1 - n s^2 =
 *     (x - 3)/(x + 1) < 0 in an antiderivative of 1/((x - 3) Sqrt[1 + x^3]));
 *     its numerical value then carries a rounding residue of either sign, and
 *     Arb picked the side by that residue -- a different side at 30 and at 40
 *     digits. Here the caller says which side (NB_ELL_UP / NB_ELL_DOWN, decided
 *     exactly in src/numeric.c), the quantity's imaginary part is dropped, and
 *
 *        the value ON a cut is the limit from Im y > 0 (Im p > 0),
 *
 *     the convention of the principal Sqrt and Log (continuous from above) and
 *     the one every entry point already has at a REAL argument: for real phi
 *     it is the limit m -> m - i0 (n -> n - i0), which is how EllipticK[2.] =
 *     1.31103 - 1.31103 I and EllipticPi[3/2, 1/2] = -0.45672 - 2.72070 I were
 *     already placed. The limit from below is the conjugate of the limit from
 *     above at the conjugated arguments (R(x*, y*, z*, p*) = R(x, y, z, p)*).
 *
 *  2. SPEED. Arb's R_J uses Carlson's duplication only where it is proven
 *     valid and otherwise integrates numerically -- ~6 ms per call at 128
 *     bits, 2 s at 3400, and much worse near the cut, where the integrand
 *     nearly has a pole (120 ms at machine precision, 85 s at 300 digits, for
 *     the example above). Two further cases are proven (Carlson 1995, Numer.
 *     Algorithms 10, and DLMF 19.20.14) and measured against Arb's
 *     integration here (800 random points, all agree):
 *       - x, y, z real non-negative, or x, y a conjugate pair with z > 0, and
 *         p anywhere off (-oo, 0]: the duplication algorithm directly;
 *       - the same x, y, z with p on (-oo, 0) exactly: the Cauchy principal
 *         value by DLMF 19.20.14, which moves p to p' = (z(x+y+q) - xy)/(z+q)
 *         > 0 (q = -p), less the half residue (3 Pi I/2)/Sqrt[(x+q)(y+q)(z+q)]
 *         -- the limit from Im p > 0, to 70 digits against the duplication at
 *         p + 10^-70 I.
 *     The conjugate pair is the case that matters: an antiderivative of a
 *     real integrand puts x = Cos[phi]^2 and y = 1 - m Sin[phi]^2 at complex
 *     conjugates whenever the cubic or quartic has complex roots. Anything
 *     else still goes to acb_elliptic_rj. */
enum { NB_ELL_DOWN = -1, NB_ELL_FREE = 0, NB_ELL_UP = 1 };

/* A ball that is a non-negative real (its imaginary part may be a ball
 * around 0). */
static int nb_ell_realish(const acb_t x) {
    return arb_contains_zero(acb_imagref(x)) && arb_is_nonnegative(acb_realref(x));
}

/* Carlson's duplication is valid for R_J at these x, y, z (any p off the
 * cut): real non-negative x, y and z > 0, or y the conjugate of x. Rounding
 * the arguments (n, phi, m arrive at `inb` bits) leaves a conjugate pair
 * conjugate only to within a few ulps of that precision, which no ball test
 * sees, so a pair within 2^-(inb - 8) of conjugate is made exactly conjugate
 * (x, y := their conjugate-symmetric midpoint): a perturbation inside the
 * arguments' own rounding, and the one that puts the call in the proven case
 * -- the duplication run on a NEARLY conjugate pair is not covered, and
 * measured wrong (1 in 600) where x is close to the negative real axis. */
static int nb_ell_carlson_prep(acb_t x, acb_t y, const acb_t z, slong inb, slong prec) {
    if (!nb_ell_realish(z) || !arb_is_positive(acb_realref(z))) return 0;
    if (nb_ell_realish(x) && nb_ell_realish(y)) return 1;
    if (arb_contains_zero(acb_imagref(x))) return 0;      /* on/at the real axis */
    acb_t c, d;
    mag_t md, mx;
    acb_init(c); acb_init(d);
    mag_init(md); mag_init(mx);
    acb_conj(c, x);
    acb_sub(d, c, y, prec);
    acb_get_mag(md, d);
    acb_get_mag_lower(mx, x);
    mag_mul_2exp_si(mx, mx, -(inb - 8));
    int r = mag_cmp(md, mx) <= 0;
    if (r) {
        acb_add(c, c, y, prec);                   /* y' = (conj x + y)/2, x' = conj y' */
        acb_mul_2exp_si(c, c, -1);
        acb_get_mid(y, c);
        acb_conj(x, y);
    }
    acb_clear(c); acb_clear(d);
    mag_clear(md); mag_clear(mx);
    return r;
}

/* q on the negative real axis's side: its real part certainly negative. */
static int nb_ell_on_cut_side(const acb_t q) {
    return arb_is_negative(acb_realref(q));
}

/* The side a Carlson argument q is taken on: the caller's, for a q whose
 * real part is negative (one that can be on the cut at all); otherwise
 * FREE -- except that a q whose ball straddles the cut is taken from above.
 * An argument that arrives inexact carries its own side, and the kernel's
 * inputs are exact binary numbers, so a straddle at the working precision
 * (32 guard bits past the input's) is a side below the input's own
 * precision: the convention decides it, rather than a numerical integration
 * along a path that nearly meets a pole. */
static int nb_ell_side_of(const acb_t q, int side) {
    if (!nb_ell_on_cut_side(q)) return NB_ELL_FREE;
    if (side == NB_ELL_FREE && arb_contains_zero(acb_imagref(q))
        && !arb_is_zero(acb_imagref(q)))
        return NB_ELL_UP;
    return side;
}

/* R_J(x, y, z, p) at p exactly on (-oo, 0), x, y, z as nb_ell_carlson_prep:
 * the limit from Im p > 0 (see the block comment). */
static void nb_ell_rj_cut(acb_t r, const acb_t x, const acb_t y, const acb_t z,
                          const acb_t p, slong prec) {
    acb_t q, xy, pp, t, u, v, w, a, b;
    acb_init(q); acb_init(xy); acb_init(pp); acb_init(t); acb_init(u);
    acb_init(v); acb_init(w); acb_init(a); acb_init(b);
    acb_neg(q, p);
    acb_mul(xy, x, y, prec);
    acb_add(t, x, y, prec);                          /* p' = (z(x+y+q) - xy)/(z+q) */
    acb_add(t, t, q, prec);
    acb_mul(t, t, z, prec);
    acb_sub(t, t, xy, prec);
    acb_add(u, z, q, prec);
    acb_div(pp, t, u, prec);
    acb_elliptic_rj_carlson(a, x, y, z, pp, 0, prec);
    acb_sub(t, pp, z, prec);
    acb_mul(a, a, t, prec);                          /* (p' - z) R_J(x, y, z, p') */
    acb_elliptic_rf(b, x, y, z, 0, prec);
    acb_mul_ui(b, b, 3, prec);
    acb_sub(a, a, b, prec);                          /* - 3 R_F(x, y, z) */
    acb_mul(v, pp, q, prec);                         /* p' q */
    acb_add(w, xy, v, prec);                         /* xy + p' q */
    acb_elliptic_rf(b, w, v, v, 0, prec);            /* R_C(w, v) = R_F(w, v, v) */
    acb_mul(t, xy, z, prec);
    acb_div(t, t, w, prec);
    acb_sqrt(t, t, prec);
    acb_mul(b, b, t, prec);
    acb_mul_ui(b, b, 3, prec);
    acb_add(a, a, b, prec);
    acb_div(a, a, u, prec);                          /* the principal value */
    acb_add(t, x, q, prec);                          /* (3 Pi/2)/Sqrt[(x+q)(y+q)(z+q)] */
    acb_add(v, y, q, prec);
    acb_mul(t, t, v, prec);
    acb_mul(t, t, u, prec);
    acb_sqrt(t, t, prec);
    acb_const_pi(v, prec);
    acb_mul_ui(v, v, 3, prec);
    acb_mul_2exp_si(v, v, -1);
    acb_div(v, v, t, prec);
    acb_mul_onei(v, v);
    acb_sub(r, a, v, prec);
    acb_clear(q); acb_clear(xy); acb_clear(pp); acb_clear(t); acb_clear(u);
    acb_clear(v); acb_clear(w); acb_clear(a); acb_clear(b);
}

/* The sides of the three Carlson arguments that have cuts in the Legendre
 * forms: x = Cos[phi]^2, y = 1 - m Sin[phi]^2, p = 1 - n Sin[phi]^2. */
typedef struct { int x, y, p; } NbEllSides;

/* q (real, negative) moved to q + 2^-prec |q| I. */
static void nb_ell_lift(acb_t q, slong prec) {
    arb_t t;
    arb_init(t);
    arb_abs(t, acb_realref(q));
    arb_mul_2exp_si(t, t, -prec);
    arb_get_mid_arb(acb_imagref(q), t);
    arb_clear(t);
}

/* R_F (rj == 0) or R_J (rj == 1) with x, y, p on the sides given;
 * NB_ELL_FREE leaves a side to the arguments. A side is applied only to a
 * quantity whose real part is negative -- one that can be on the cut at
 * all. One conjugation serves every side at once, so sides that disagree
 * keep the leading one (p, the residue term, then y, then x) and leave the
 * rest to the arguments: two quantities on their cuts from opposite sides
 * at once is not a case any caller has produced. */
static void nb_ell_carlson(acb_t r, int rj, const acb_t x0, const acb_t y0, const acb_t z0,
                           const acb_t p0, NbEllSides sd, slong inb, slong prec) {
    int sx = nb_ell_side_of(x0, sd.x);
    int sy = nb_ell_side_of(y0, sd.y);
    int sp = rj ? nb_ell_side_of(p0, sd.p) : NB_ELL_FREE;
    int lead = sp != NB_ELL_FREE ? sp : sy != NB_ELL_FREE ? sy : sx;
    if (sy != lead) sy = NB_ELL_FREE;
    if (sx != lead) sx = NB_ELL_FREE;
    int down = lead == NB_ELL_DOWN;
    acb_t x, y, z, p;
    acb_init(x); acb_init(y); acb_init(z); acb_init(p);
    if (down) {
        acb_conj(x, x0); acb_conj(y, y0); acb_conj(z, z0);
        if (rj) acb_conj(p, p0);
    } else {
        acb_set(x, x0); acb_set(y, y0); acb_set(z, z0);
        if (rj) acb_set(p, p0);
    }
    if (sx != NB_ELL_FREE) arb_zero(acb_imagref(x));
    if (sy != NB_ELL_FREE) arb_zero(acb_imagref(y));
    if (sp != NB_ELL_FREE) arb_zero(acb_imagref(p));
    if (!rj) {
        acb_elliptic_rf(r, x, y, z, 0, prec);         /* duplication: valid everywhere */
    } else if (nb_ell_carlson_prep(x, y, z, inb, prec)) {
        if (arb_is_zero(acb_imagref(p)) && arb_is_negative(acb_realref(p)))
            nb_ell_rj_cut(r, x, y, z, p, prec);
        else
            acb_elliptic_rj_carlson(r, x, y, z, p, 0, prec);
    } else {
        /* Arb integrates here. A branch point of x or y exactly ON its path
         * (the argument snapped to the real axis) is the slow case for its
         * quadrature; the limit from above is analytic up to the cut, so an
         * argument 2^-prec above it is the same value to the precision. */
        if (sx != NB_ELL_FREE) nb_ell_lift(x, prec);
        if (sy != NB_ELL_FREE) nb_ell_lift(y, prec);
        acb_elliptic_rj(r, x, y, z, p, 0, prec);
    }
    if (down) acb_conj(r, r);
    acb_clear(x); acb_clear(y); acb_clear(z); acb_clear(p);
}

/* Pi(n|m) = R_F(0, 1 - m, 1) + (n/3) R_J(0, 1 - m, 1, 1 - n). */
static void nb_ell_pi_complete(acb_t r, const acb_t n, const acb_t m, slong inb,
                               slong prec) {
    acb_t x, y, z, p, t;
    NbEllSides free_sd = { NB_ELL_FREE, NB_ELL_FREE, NB_ELL_FREE };
    acb_init(x); acb_init(y); acb_init(z); acb_init(p); acb_init(t);
    acb_one(z);
    acb_sub(y, z, m, prec);
    acb_sub(p, z, n, prec);
    acb_elliptic_rf(r, x, y, z, 0, prec);
    nb_ell_carlson(t, 1, x, y, z, p, free_sd, inb, prec);
    acb_mul(t, t, n, prec);
    acb_div_ui(t, t, 3, prec);
    acb_add(r, r, t, prec);
    acb_clear(x); acb_clear(y); acb_clear(z); acb_clear(p); acb_clear(t);
}

enum { NB_ELL_KIND_F = 0, NB_ELL_KIND_E, NB_ELL_KIND_PI };

/* The quasi-period shift k: phi = ph + k Pi with |Re ph| <= Pi/2, k the
 * nearest integer to Re phi / Pi (read off the midpoint).
 *
 * Re phi an odd multiple of Pi/2 is where x = Cos[phi]^2 is on ITS cut
 * (phi = Pi/2 + I t gives x = -Sinh[t]^2), and there the two candidate
 * shifts give the two sides: an exact argument such as ArcSin[2] lies
 * exactly there, and the midpoint's rounding picked k -- EllipticF[ArcSin[2],
 * 1/3] was 1.10577 - 2.02896 I at 20 digits and 2.36206 + 2.02896 I at 30.
 * With x's side given, k is the shift that keeps ph INSIDE the strip as phi
 * moves in the direction that gives Im x that sign: at the right edge
 * Re ph = Pi/2, d x = -Sin[2 phi] d phi, and moving inward (d phi < 0) gives
 * Im x the sign of -Im phi. So the shift is the lower one (ph at +Pi/2)
 * when the side is -Sign[Im phi], else the upper one (ph at -Pi/2). */
static void nb_ell_shift(fmpz_t k, const acb_t phi, int sx, slong prec) {
    arb_t q;
    arf_t kf;
    arb_init(q);
    arf_init(kf);
    arb_const_pi(q, prec);
    arb_div(q, acb_realref(phi), q, prec);
    if (sx != NB_ELL_FREE && !arb_contains_zero(acb_imagref(phi))) {
        arf_set_round(kf, arb_midref(q), 64, ARF_RND_NEAR);
        arf_get_fmpz(k, kf, ARF_RND_FLOOR);          /* Re phi ~ (k + 1/2) Pi */
        int tau = arb_is_positive(acb_imagref(phi)) ? 1 : -1;
        if (sx != -tau) fmpz_add_ui(k, k, 1);
    } else {
        arf_set_round(kf, arb_midref(q), 64, ARF_RND_NEAR);
        arf_get_fmpz(k, kf, ARF_RND_NEAR);
    }
    arf_clear(kf);
    arb_clear(q);
}

/* The incomplete integral of `kind` (n ignored unless PI), x, y and p on
 * the sides given; `inb` the arguments' precision (nb_ell_carlson_prep). */
static void nb_ell_incomplete(acb_t r, int kind, const acb_t n, const acb_t phi,
                              const acb_t m, NbEllSides sd, slong inb, slong prec) {
    acb_t ph, s, s2, x, y, z, p, t, u;
    arb_t q;
    fmpz_t k;
    acb_init(ph); acb_init(s); acb_init(s2); acb_init(x); acb_init(y);
    acb_init(z); acb_init(p); acb_init(t); acb_init(u);
    arb_init(q);
    fmpz_init(k);
    nb_ell_shift(k, phi, sd.x, prec);
    acb_set(ph, phi);
    if (!fmpz_is_zero(k)) {
        arb_const_pi(q, prec);
        arb_mul_fmpz(q, q, k, prec);
        arb_sub(acb_realref(ph), acb_realref(ph), q, prec);
    }
    acb_sin_cos(s, x, ph, prec);
    acb_mul(s2, s, s, prec);
    acb_mul(x, x, x, prec);                          /* Cos[ph]^2 */
    acb_one(z);
    acb_mul(y, m, s2, prec);
    acb_sub(y, z, y, prec);                          /* 1 - m s^2 */
    nb_ell_carlson(r, 0, x, y, z, NULL, sd, inb, prec);
    acb_mul(r, r, s, prec);
    if (kind != NB_ELL_KIND_F) {
        if (kind == NB_ELL_KIND_E) {
            nb_ell_carlson(t, 1, x, y, z, z, sd, inb, prec);   /* R_D = R_J(x, y, z, z) */
            acb_mul(t, t, m, prec);
            acb_neg(t, t);
        } else {
            acb_mul(p, n, s2, prec);
            acb_sub(p, z, p, prec);                  /* 1 - n s^2 */
            nb_ell_carlson(t, 1, x, y, z, p, sd, inb, prec);
            acb_mul(t, t, n, prec);
        }
        acb_mul(t, t, s2, prec);
        acb_mul(t, t, s, prec);
        acb_div_ui(t, t, 3, prec);
        acb_add(r, r, t, prec);
    }
    if (!fmpz_is_zero(k)) {
        if (kind == NB_ELL_KIND_F)      acb_elliptic_k(u, m, prec);
        else if (kind == NB_ELL_KIND_E) acb_elliptic_e(u, m, prec);
        else                            nb_ell_pi_complete(u, n, m, inb, prec);
        acb_mul_fmpz(u, u, k, prec);
        acb_mul_2exp_si(u, u, 1);
        acb_add(r, r, u, prec);
    }
    fmpz_clear(k);
    acb_clear(ph); acb_clear(s); acb_clear(s2); acb_clear(x); acb_clear(y);
    acb_clear(z); acb_clear(p); acb_clear(t); acb_clear(u);
    arb_clear(q);
}

/* The precision ladder of nb_eval_ex for nb_ell_incomplete (whose sides do
 * not fit the nb_fn* shapes). args = { n, phi, m } for PI, { phi, m } else. */
static Expr* nb_ell_eval(int kind, const Expr* const* args, int nargs, NbEllSides sd) {
    slong outb = pick_out_bits(args, nargs);
    acb_t A[3], R;
    for (int i = 0; i < 3; i++) acb_init(A[i]);
    acb_init(R);
    Expr* out = NULL;
    slong wp = outb + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        int ok = 1;
        for (int i = 0; i < nargs && ok; i++) ok = expr_to_acb(args[i], A[i], wp);
        if (!ok) break;                            /* non-numeric: decline */
        if (kind == NB_ELL_KIND_PI) nb_ell_incomplete(R, kind, A[0], A[1], A[2], sd, outb, wp);
        else                        nb_ell_incomplete(R, kind, NULL, A[0], A[1], sd, outb, wp);
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    for (int i = 0; i < 3; i++) acb_clear(A[i]);
    acb_clear(R);
    nb_ladder_end(prot, stopped);
    return out;
}

Expr* flint_num_elliptic_k(const Expr* m) {
    return nb_eval1(m, acb_elliptic_k);
}

Expr* flint_num_elliptic_e(const Expr* m) {
    return nb_eval1(m, acb_elliptic_e);
}

Expr* flint_num_elliptic_pi(const Expr* n, const Expr* m) {
    return nb_eval2(n, m, acb_elliptic_pi);
}

Expr* flint_num_elliptic_inc_sided(int kind, const Expr* n, const Expr* phi, const Expr* m,
                                   int side_x, int side_y, int side_p) {
    NbEllSides sd;
    sd.x = side_x < 0 ? NB_ELL_DOWN : side_x > 0 ? NB_ELL_UP : NB_ELL_FREE;
    sd.y = side_y < 0 ? NB_ELL_DOWN : side_y > 0 ? NB_ELL_UP : NB_ELL_FREE;
    sd.p = side_p < 0 ? NB_ELL_DOWN : side_p > 0 ? NB_ELL_UP : NB_ELL_FREE;
    if (kind == FLINT_ELL_PI) {
        const Expr* a[3] = { n, phi, m };
        return nb_ell_eval(NB_ELL_KIND_PI, a, 3, sd);
    }
    sd.p = NB_ELL_FREE;
    const Expr* a[2] = { phi, m };
    return nb_ell_eval(kind == FLINT_ELL_E ? NB_ELL_KIND_E : NB_ELL_KIND_F, a, 2, sd);
}

Expr* flint_num_elliptic_f(const Expr* phi, const Expr* m) {
    return flint_num_elliptic_inc_sided(FLINT_ELL_F, NULL, phi, m, 0, 0, 0);
}

Expr* flint_num_elliptic_e_inc(const Expr* phi, const Expr* m) {
    return flint_num_elliptic_inc_sided(FLINT_ELL_E, NULL, phi, m, 0, 0, 0);
}

Expr* flint_num_elliptic_pi_inc(const Expr* n, const Expr* phi, const Expr* m) {
    return flint_num_elliptic_inc_sided(FLINT_ELL_PI, n, phi, m, 0, 0, 0);
}

/* ------------------------------------------------------------------ */
/*  Tricomi confluent hypergeometric U                                 */
/* ------------------------------------------------------------------ */
/* acb_hypgeom_u has the (res, a, b, z, prec) shape nb_fn3 expects, so this is a
 * straight pass-through: FLINT places the z^(1-b) branch cut on the principal
 * branch (-infinity..0), matching Mathematica, and the precision ladder bounds
 * the whole ball. */
Expr* flint_num_hypergeometric_u(const Expr* a, const Expr* b, const Expr* z) {
    return nb_eval3(a, b, z, acb_hypgeom_u);
}

/* ------------------------------------------------------------------ */
/*  Parabolic cylinder function D_nu(z)                                */
/* ------------------------------------------------------------------ */
/* Arb has no parabolic cylinder kernel, so compose it from the confluent
 * functions, each on the side where it does not cancel (see
 * special_functions/parabolic_cylinder.c for the analysis), x = z^2/2:
 *
 *   Re z > 0:  D = 2^(nu/2) e^(-x/2) U(-nu/2, 1/2, x)
 *   else:      D = 2^(nu/2) Sqrt[Pi] e^(-x/2) [ M(-nu/2, 1/2, x) / Gamma((1-nu)/2)
 *                                   - Sqrt[2] z M((1-nu)/2, 3/2, x) / Gamma(-nu/2) ]
 *
 * acb_rgamma is entire (zero at the poles), so the second form is valid for any
 * complex nu, and x stays off U's cut whenever Re z > 0. */
static void nb_pcfd(acb_t res, const acb_t nu, const acb_t z, slong prec) {
    /* A large non-negative integer order n: D_n(z) = 2^(-n/2) e^(-z^2/4)
     * H_n(z/Sqrt[2]). The confluent forms below cancel ~n log n bits there and
     * never reached a finite ball (ParabolicCylinderD[10.^6, 1.] stayed
     * unevaluated, audit ParabolicCylinderD#2); arb's Hermite polynomial does
     * not. */
    if (acb_is_int(nu) && arf_sgn(arb_midref(acb_realref(nu))) > 0 &&
        arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 10) > 0) {
        acb_t w, s, h;
        acb_init(w); acb_init(s); acb_init(h);
        acb_set_ui(s, 2);
        acb_sqrt(s, s, prec);
        acb_div(w, z, s, prec);                    /* z/Sqrt[2]            */
        acb_hypgeom_hermite_h(h, nu, w, prec);
        /* 2^(-n/2) e^(-z^2/4) = exp(-(n/2) log 2 - z^2/4) */
        acb_set_ui(s, 2);
        acb_log(s, s, prec);
        acb_mul(s, s, nu, prec);
        acb_mul_2exp_si(s, s, -1);
        acb_mul(w, z, z, prec);
        acb_mul_2exp_si(w, w, -2);
        acb_add(s, s, w, prec);
        acb_neg(s, s);
        acb_exp(s, s, prec);
        acb_mul(res, h, s, prec);
        acb_clear(w); acb_clear(s); acb_clear(h);
        return;
    }
    acb_t x, a, b, t, u, g, e;
    acb_init(x); acb_init(a); acb_init(b); acb_init(t);
    acb_init(u); acb_init(g); acb_init(e);

    acb_mul(x, z, z, prec);
    acb_mul_2exp_si(x, x, -1);                     /* x = z^2/2            */
    acb_mul_2exp_si(a, nu, -1);                    /* nu/2                 */

    if (arb_is_positive(acb_realref(z))) {
        acb_neg(t, a);                             /* -nu/2                */
        acb_set_d(b, 0.5);
        acb_hypgeom_u(u, t, b, x, prec);
    } else {
        /* first term: M(-nu/2, 1/2, x) / Gamma((1 - nu)/2) */
        acb_neg(t, a);
        acb_set_d(b, 0.5);
        acb_hypgeom_m(u, t, b, x, 0, prec);
        acb_add(t, t, b, prec);                    /* (1 - nu)/2           */
        acb_rgamma(g, t, prec);
        acb_mul(u, u, g, prec);
        /* second term: Sqrt[2] z M((1-nu)/2, 3/2, x) / Gamma(-nu/2) */
        acb_set_d(b, 1.5);
        acb_hypgeom_m(e, t, b, x, 0, prec);
        acb_neg(t, a);
        acb_rgamma(g, t, prec);
        acb_mul(e, e, g, prec);
        acb_mul(e, e, z, prec);
        acb_set_ui(t, 2);
        acb_sqrt(t, t, prec);
        acb_mul(e, e, t, prec);
        acb_sub(u, u, e, prec);
        acb_const_pi(t, prec);
        acb_sqrt(t, t, prec);
        acb_mul(u, u, t, prec);                    /* * Sqrt[Pi]           */
    }
    /* * 2^(nu/2) e^(-x/2) = exp(nu/2 log 2 - x/2) */
    acb_set_ui(t, 2);
    acb_log(t, t, prec);
    acb_mul(t, t, a, prec);
    acb_mul_2exp_si(e, x, -1);
    acb_sub(t, t, e, prec);
    acb_exp(t, t, prec);
    acb_mul(res, u, t, prec);

    acb_clear(x); acb_clear(a); acb_clear(b); acb_clear(t);
    acb_clear(u); acb_clear(g); acb_clear(e);
}

/* The precision ladder for an ENTIRE function: a non-finite ball is never a
 * pole here, only a confluent kernel that could not bound its expansion at this
 * working precision (acb_hypgeom_m at large parameters and 53 + 32 bits), so it
 * climbs instead of giving up. Returns the bits worth emitting (<= 0: none);
 * NU and Z are (re)loaded by `load` at each working precision. */
typedef int (*nb_load2)(acb_t NU, acb_t Z, const void* ctx, slong wp);
static slong nb_pcfd_ladder(acb_t R, nb_load2 load, const void* ctx, slong outb) {
    acb_t NU, Z;
    acb_init(NU); acb_init(Z);
    slong wp = outb + NB_GUARD, bits = -1;
    bool stopped = false, prot = nb_ladder_begin(outb);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!load(NU, Z, ctx, wp)) break;
        nb_pcfd(R, NU, Z, wp);
        if (!acb_is_finite(R)) {
            if (attempt >= NB_MAX_DOUBLINGS + 2) break;
            wp *= 2;
            continue;
        }
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        bits = nb_emit_bits(R, outb);
        break;
    }
    acb_clear(NU); acb_clear(Z);
    nb_ladder_end(prot, stopped);
    return bits;
}

typedef struct { const Expr* nu; const Expr* z; } nb_pcfd_ex;
static int nb_pcfd_load_expr(acb_t NU, acb_t Z, const void* ctx, slong wp) {
    const nb_pcfd_ex* c = (const nb_pcfd_ex*)ctx;
    return expr_to_acb(c->nu, NU, wp) && expr_to_acb(c->z, Z, wp);
}
typedef struct { double nr, ni, zr, zi; } nb_pcfd_d4;
static int nb_pcfd_load_d(acb_t NU, acb_t Z, const void* ctx, slong wp) {
    const nb_pcfd_d4* c = (const nb_pcfd_d4*)ctx;
    (void)wp;
    arb_set_d(acb_realref(NU), c->nr); arb_set_d(acb_imagref(NU), c->ni);
    arb_set_d(acb_realref(Z), c->zr);  arb_set_d(acb_imagref(Z), c->zi);
    return 1;
}

Expr* flint_num_pcfd(const Expr* nu, const Expr* z) {
    const Expr* args[2] = { nu, z };
    nb_pcfd_ex ctx = { nu, z };
    acb_t R; acb_init(R);
    slong bits = nb_pcfd_ladder(R, nb_pcfd_load_expr, &ctx, pick_out_bits(args, 2));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    return out;
}

bool flint_pcfd_d(double nr, double ni, double zr, double zi, double* rr, double* ri) {
    if (!isfinite(nr) || !isfinite(ni) || !isfinite(zr) || !isfinite(zi)) return false;
    nb_pcfd_d4 ctx = { nr, ni, zr, zi };
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_pcfd_ladder(R, nb_pcfd_load_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Gegenbauer function C_n^lambda(z)                                  */
/* ------------------------------------------------------------------ */
/* The degree above which an integer order leaves the three-term recurrence for
 * acb_hypgeom_gegenbauer_c. */
#define NB_GEG_REC_MAX 100000

/* C_n^lambda(z). A non-negative integer n runs the three-term recurrence
 *   (k+1) C_{k+1} = 2 (k + lambda) z C_k - (k + 2 lambda - 1) C_{k-1},
 *   C_0 = 1, C_1 = 2 lambda z,
 * which is the explicit polynomial sum_k (-1)^k (lambda)_{n-k} (2z)^{n-2k} /
 * (k! (n-2k)!) for EVERY lambda -- the reference system's convention, finite
 * where the 2F1 form 0 * infinity is not (lambda = -1/2, -1, ...). Any other
 * order goes to arb's Gamma(n+2l)/(Gamma(2l) Gamma(n+1)) 2F1(-n, n+2l; l+1/2;
 * (1-z)/2). lambda = 0 is identically 0 (also for n = 0), as in the reference
 * system. */
static void nb_gegenbauer(acb_t res, const acb_t n, const acb_t lam, const acb_t z, slong prec) {
    if (acb_is_zero(lam)) { acb_zero(res); return; }
    if (acb_is_int(n) && arf_sgn(arb_midref(acb_realref(n))) >= 0
            && arf_cmpabs_ui(arb_midref(acb_realref(n)), NB_GEG_REC_MAX) <= 0) {
        slong N = arf_get_si(arb_midref(acb_realref(n)), ARF_RND_NEAR);
        if (N == 0) { acb_one(res); return; }
        acb_t c0, c1, c2, t, u;
        acb_init(c0); acb_init(c1); acb_init(c2); acb_init(t); acb_init(u);
        acb_one(c0);
        acb_mul(c1, lam, z, prec);
        acb_mul_2exp_si(c1, c1, 1);                 /* C_1 = 2 l z */
        for (slong k = 1; k < N; k++) {
            acb_add_si(t, lam, k, prec);            /* k + l          */
            acb_mul(t, t, z, prec);
            acb_mul_2exp_si(t, t, 1);
            acb_mul(t, t, c1, prec);                /* 2 (k + l) z C_k */
            acb_mul_2exp_si(u, lam, 1);
            acb_add_si(u, u, k - 1, prec);          /* k + 2 l - 1    */
            acb_mul(u, u, c0, prec);
            acb_sub(c2, t, u, prec);
            acb_div_si(c2, c2, k + 1, prec);
            acb_swap(c0, c1);
            acb_swap(c1, c2);
        }
        acb_set(res, c1);
        acb_clear(c0); acb_clear(c1); acb_clear(c2); acb_clear(t); acb_clear(u);
        return;
    }
    /* Gamma(n+2l)/(Gamma(2l) Gamma(n+1)) 2F1(...; l+1/2; t), with Gamma(l+1/2)
     * absorbed into the REGULARIZED 2F1 and Gamma(l+1/2)/Gamma(2l) =
     * Sqrt[Pi] 2^(1-2l)/Gamma(l) (duplication): every factor but Gamma(n+2l)
     * is then entire, so l = -1/2, -3/2, ... (a pole of the plain 2F1 at its
     * c, times the zero 1/Gamma(2l)) has its finite value -- the reference's
     * GegenbauerC[2.5, -1.5, 0.3] = 0.666651... -- where
     * acb_hypgeom_gegenbauer_c returns a non-finite ball. */
    acb_t a, b, c, t, f, g;
    acb_init(a); acb_init(b); acb_init(c); acb_init(t); acb_init(f); acb_init(g);
    acb_neg(a, n);
    acb_mul_2exp_si(b, lam, 1);
    acb_add(b, b, n, prec);                         /* n + 2l */
    acb_set_d(c, 0.5);
    acb_add(c, c, lam, prec);                       /* l + 1/2 */
    acb_one(t);
    acb_sub(t, t, z, prec);
    acb_mul_2exp_si(t, t, -1);                      /* (1 - z)/2 */
    acb_hypgeom_2f1(f, a, b, c, t, ACB_HYPGEOM_2F1_REGULARIZED, prec);
    acb_gamma(g, b, prec);
    acb_mul(f, f, g, prec);
    acb_add_ui(g, n, 1, prec);
    acb_rgamma(g, g, prec);
    acb_mul(f, f, g, prec);
    acb_rgamma(g, lam, prec);
    acb_mul(f, f, g, prec);
    acb_mul_2exp_si(g, lam, 1);
    acb_neg(g, g);
    acb_add_ui(g, g, 1, prec);                      /* 1 - 2l */
    acb_set_ui(t, 2);
    acb_pow(g, t, g, prec);
    acb_mul(f, f, g, prec);
    acb_const_pi(g, prec);
    acb_sqrt(g, g, prec);
    acb_mul(res, f, g, prec);
    acb_clear(a); acb_clear(b); acb_clear(c); acb_clear(t); acb_clear(f); acb_clear(g);
}

/* The entire-function ladder of nb_pcfd_ladder, for three arguments (a
 * non-finite ball climbs rather than being read as a pole). */
typedef int (*nb_load3)(acb_t A, acb_t B, acb_t C, const void* ctx, slong wp);
static slong nb_ladder3(acb_t R, nb_fn3 f, nb_load3 load, const void* ctx, slong outb) {
    acb_t A, B, C;
    acb_init(A); acb_init(B); acb_init(C);
    slong wp = outb + NB_GUARD, bits = -1;
    bool stopped = false, prot = nb_ladder_begin(outb);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!load(A, B, C, ctx, wp)) break;
        f(R, A, B, C, wp);
        if (!acb_is_finite(R)) {
            if (attempt >= NB_MAX_DOUBLINGS) break;
            wp *= 2;
            continue;
        }
        /* RELATIVE accuracy is required even for a ball that contains zero:
         * these functions take values far below 2^-outb (theta near |q| = 1 is
         * 1e-147 at u = 2), where the shared rule's "tight in absolute terms"
         * would emit an uncomputed midpoint. An exact zero (radius 0) is
         * accepted as it is. */
        bool exact0 = acb_is_exact(R) && acb_is_zero(R);
        if (!exact0 && acb_rel_accuracy_bits(R) < outb && attempt < NB_MAX_DOUBLINGS + 2) {
            wp = nb_next_wp(R, wp, outb);
            continue;
        }
        bits = exact0 ? outb : nb_emit_bits(R, outb);
        break;
    }
    acb_clear(A); acb_clear(B); acb_clear(C);
    nb_ladder_end(prot, stopped);
    return bits;
}
typedef struct { const Expr* a; const Expr* b; const Expr* c; } nb_ex3;
static int nb_load3_expr(acb_t A, acb_t B, acb_t C, const void* ctx, slong wp) {
    const nb_ex3* e = (const nb_ex3*)ctx;
    return expr_to_acb(e->a, A, wp) && expr_to_acb(e->b, B, wp) && expr_to_acb(e->c, C, wp);
}
typedef struct { double v[6]; } nb_d6;
static int nb_load3_d(acb_t A, acb_t B, acb_t C, const void* ctx, slong wp) {
    const nb_d6* d = (const nb_d6*)ctx;
    (void)wp;
    arb_set_d(acb_realref(A), d->v[0]); arb_set_d(acb_imagref(A), d->v[1]);
    arb_set_d(acb_realref(B), d->v[2]); arb_set_d(acb_imagref(B), d->v[3]);
    arb_set_d(acb_realref(C), d->v[4]); arb_set_d(acb_imagref(C), d->v[5]);
    return 1;
}

Expr* flint_num_gegenbauer(const Expr* n, const Expr* lam, const Expr* z) {
    const Expr* args[3] = { n, lam, z };
    nb_ex3 ctx = { n, lam, z };
    acb_t R; acb_init(R);
    slong bits = nb_ladder3(R, nb_gegenbauer, nb_load3_expr, &ctx, pick_out_bits(args, 3));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    return out;
}

bool flint_gegenbauer_d(double nr, double ni, double lr, double li, double zr, double zi,
                        double* rr, double* ri) {
    nb_d6 ctx = { { nr, ni, lr, li, zr, zi } };
    for (int i = 0; i < 6; i++) if (!isfinite(ctx.v[i])) return false;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_ladder3(R, nb_gegenbauer, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Jacobi theta functions of nome q                                   */
/* ------------------------------------------------------------------ */
/* theta_a(u, q) and its u-derivative: arb's theta_a(z, tau) at
 * tau = log(q)/(i pi), z = u/pi (q^(1/4) = e^(i pi tau/4) is then the principal
 * root); the derivative from acb_modular_theta_jet, divided by pi.
 * acb_modular_theta reduces tau to the fundamental domain, so |q| -> 1 costs
 * no series length. W encodes a + 10 prime. */
/* Remove the rounding ball the tau route leaves on a value whose phase is known
 * exactly.  For real u and real q with 0 < |q| < 1 every term of the four
 * series is real apart from the prefactor q^(1/4) of theta_1 and theta_2:
 *   theta_3, theta_4 = 1 +- 2 Sum q^(n^2) cos(2 n u)             (real),
 *   theta_1 = 2 q^(1/4) Sum (-1)^n q^(n(n+1)) sin((2n+1) u),
 *   theta_2 = 2 q^(1/4) Sum        q^(n(n+1)) cos((2n+1) u),
 * and n(n+1) is even, so q^(n(n+1)) = |q|^(n(n+1)) is real for either sign of
 * q.  The u-derivative keeps the same structure.  So for q > 0 all four are
 * real, and for q < 0 theta_1/theta_2 are e^(i pi/4) times a real number (the
 * principal q^(1/4) = |q|^(1/4) e^(i pi/4), which is what tau = log(q)/(i pi)
 * selects).  Rotate onto the real axis, drop the imaginary part only when the
 * ball contains zero (so an unexpected genuine imaginary part is kept), and
 * rotate back. */
static void nb_theta_real_axis(acb_t res, int a, const acb_t u, const acb_t q, slong prec) {
    if (!acb_is_real(u) || !acb_is_real(q) || !acb_is_finite(res)) return;
    const arb_struct* qr = acb_realref(q);
    if (arb_contains_zero(qr)) return;
    arb_t aq; arb_init(aq);
    arb_abs(aq, qr);
    arb_sub_ui(aq, aq, 1, prec);
    int inside = arb_is_negative(aq);                /* |q| < 1 certified */
    arb_clear(aq);
    if (!inside) return;
    if (arb_is_positive(qr) || a == 3 || a == 4) {
        if (arb_contains_zero(acb_imagref(res))) arb_zero(acb_imagref(res));
        return;
    }
    /* q < 0, theta_1 / theta_2: res = e^(i pi/4) r with r real. */
    acb_t w, rot;
    acb_init(w); acb_init(rot);
    arb_set_ui(acb_realref(rot), 2);
    arb_rsqrt(acb_realref(rot), acb_realref(rot), prec);   /* 1/sqrt(2) */
    arb_neg(acb_imagref(rot), acb_realref(rot));           /* e^(-i pi/4) */
    acb_mul(w, res, rot, prec);
    if (arb_contains_zero(acb_imagref(w))) {
        arb_zero(acb_imagref(w));
        acb_conj(rot, rot);                                 /* e^(+i pi/4) */
        acb_mul(res, w, rot, prec);
    }
    acb_clear(w); acb_clear(rot);
}

static void nb_theta(acb_t res, const acb_t u, const acb_t q, const acb_t W, slong prec) {
    slong code = arf_get_si(arb_midref(acb_realref(W)), ARF_RND_NEAR);
    int a = (int)(code % 10), prime = (int)(code / 10);
    if (acb_is_zero(q)) {
        if (!prime && (a == 3 || a == 4)) acb_one(res); else acb_zero(res);
        return;
    }
    acb_t tau, z, pi;
    acb_init(tau); acb_init(z); acb_init(pi);
    acb_const_pi(pi, prec);
    acb_log(tau, q, prec);
    acb_div(tau, tau, pi, prec);
    acb_div_onei(tau, tau);                          /* log(q)/(i pi) */
    acb_div(z, u, pi, prec);
    acb_ptr t = _acb_vec_init(8);
    acb_modular_theta_jet(t, t + 2, t + 4, t + 6, z, tau, 2, prec);
    acb_set(res, t + 2 * (a - 1) + prime);
    if (prime) acb_div(res, res, pi, prec);
    _acb_vec_clear(t, 8);
    acb_clear(tau); acb_clear(z); acb_clear(pi);
    nb_theta_real_axis(res, a, u, q, prec);
}

Expr* flint_num_theta(int a, int prime, const Expr* u, const Expr* q) {
    Expr* W = expr_new_integer(a + 10 * prime);
    const Expr* args[2] = { u, q };
    nb_ex3 ctx = { u, q, W };
    acb_t R; acb_init(R);
    slong bits = nb_ladder3(R, nb_theta, nb_load3_expr, &ctx, pick_out_bits(args, 2));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    expr_free(W);
    return out;
}

bool flint_theta_d(int a, int prime, double ur, double ui, double qr, double qi,
                   double* rr, double* ri) {
    nb_d6 ctx = { { ur, ui, qr, qi, (double)(a + 10 * prime), 0.0 } };
    for (int i = 0; i < 4; i++) if (!isfinite(ctx.v[i])) return false;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_ladder3(R, nb_theta, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}


/* ------------------------------------------------------------------ */
/*  BetaRegularized                                                    */
/* ------------------------------------------------------------------ */
/* I_z(a, b) = acb_hypgeom_beta_lower(a, b, z, regularized); real inputs with
 * 0 <= z <= 1 give a real value (a ball around a zero imaginary part is set to
 * zero). The four-argument form is the difference, on its own ladder so a
 * cancelling pair climbs. */
static void nb_betareg(acb_t res, const acb_t z, const acb_t a, const acb_t b, slong prec) {
    if (acb_is_real(z) && acb_is_real(a) && acb_is_real(b) && arb_is_positive(acb_realref(a)) &&
        arb_is_positive(acb_realref(b)) && arb_is_nonnegative(acb_realref(z))) {
        arb_t one; arb_init(one); arb_one(one);
        int in01 = arb_le(acb_realref(z), one);
        arb_clear(one);
        if (in01) {
            /* the real function, faster than the complex one */
            arb_hypgeom_beta_lower(acb_realref(res), acb_realref(a), acb_realref(b),
                                   acb_realref(z), 1, prec);
            arb_zero(acb_imagref(res));
            return;
        }
    }
    acb_hypgeom_beta_lower(res, a, b, z, 1, prec);
    if (acb_is_real(z) && acb_is_real(a) && acb_is_real(b) && acb_is_finite(res) &&
        arb_contains_zero(acb_imagref(res)))
        arb_zero(acb_imagref(res));
}

/* Carlson's R_F(x, y, z) (CarlsonRF) and Jacobi's zeta function
 * Z(phi | m) = E(phi | m) - E(m) F(phi | m) / K(m) (JacobiZeta), parameter
 * convention as the Legendre forms.  The ladder's ball arithmetic absorbs
 * JacobiZeta's cancellation (Z is small near phi = 0, Pi/2 for a small m). */
static void nb_carlson_rf(acb_t r, const acb_t x, const acb_t y, const acb_t z, slong prec) {
    acb_elliptic_rf(r, x, y, z, 0, prec);
}
static void nb_jacobi_zeta(acb_t r, const acb_t phi, const acb_t m, slong prec) {
    if (acb_is_zero(phi) || acb_is_zero(m)) { acb_zero(r); return; }   /* exactly 0 */
    acb_t e, k, f, ei;
    acb_init(e); acb_init(k); acb_init(f); acb_init(ei);
    acb_elliptic_e(e, m, prec);
    acb_elliptic_k(k, m, prec);
    acb_elliptic_f(f, phi, m, 0, prec);
    acb_elliptic_e_inc(ei, phi, m, 0, prec);
    acb_mul(f, f, e, prec);
    acb_div(f, f, k, prec);
    acb_sub(r, ei, f, prec);
    acb_clear(e); acb_clear(k); acb_clear(f); acb_clear(ei);
}
Expr* flint_num_carlson_rf(const Expr* x, const Expr* y, const Expr* z) {
    return nb_eval3(x, y, z, nb_carlson_rf);
}
Expr* flint_num_jacobi_zeta(const Expr* phi, const Expr* m) {
    return nb_eval2(phi, m, nb_jacobi_zeta);
}
bool flint_carlson_rf_d(double xr, double xi, double yr, double yi, double zr, double zi,
                        double* rr, double* ri) {
    nb_d6 ctx = { { xr, xi, yr, yi, zr, zi } };
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_ladder3(R, nb_carlson_rf, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* The UNregularized lower incomplete beta B_z(a, b) (Beta[z, a, b]). */
static void nb_betainc(acb_t res, const acb_t z, const acb_t a, const acb_t b, slong prec) {
    acb_hypgeom_beta_lower(res, a, b, z, 0, prec);
    if (acb_is_real(z) && acb_is_real(a) && acb_is_real(b) && acb_is_finite(res) &&
        arb_contains_zero(acb_imagref(res)))
        arb_zero(acb_imagref(res));
}

bool flint_betainc_d(double zr, double zi, double ar, double ai, double br, double bi,
                     double* rr, double* ri) {
    nb_d6 ctx = { { zr, zi, ar, ai, br, bi } };
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_ladder3(R, nb_betainc, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

Expr* flint_num_betareg(const Expr* z, const Expr* a, const Expr* b) {
    const Expr* args[3] = { z, a, b };
    nb_ex3 ctx = { z, a, b };
    acb_t R; acb_init(R);
    slong bits = nb_ladder3(R, nb_betareg, nb_load3_expr, &ctx, pick_out_bits(args, 3));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    return out;
}

bool flint_betareg_d(double zr, double zi, double ar, double ai, double br, double bi,
                     double* rr, double* ri) {
    nb_d6 ctx = { { zr, zi, ar, ai, br, bi } };
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_ladder3(R, nb_betareg, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* the four-argument ladder: e (Exprs) or d (8 doubles) */
static slong nb_betareg4_ladder(acb_t R, const Expr* const* e, const double* d, slong outb) {
    acb_t Z0, Z1, A, B, T;
    acb_init(Z0); acb_init(Z1); acb_init(A); acb_init(B); acb_init(T);
    slong wp = outb + NB_GUARD, bits = -1;
    bool stopped = false, prot = nb_ladder_begin(outb);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (d) {
            acb_set_d_d(Z0, d[0], d[1]); acb_set_d_d(Z1, d[2], d[3]);
            acb_set_d_d(A, d[4], d[5]);  acb_set_d_d(B, d[6], d[7]);
        } else if (!expr_to_acb(e[0], Z0, wp) || !expr_to_acb(e[1], Z1, wp) ||
                   !expr_to_acb(e[2], A, wp) || !expr_to_acb(e[3], B, wp)) break;
        nb_betareg(R, Z1, A, B, wp);
        nb_betareg(T, Z0, A, B, wp);
        acb_sub(R, R, T, wp);
        if (!acb_is_finite(R)) {
            if (attempt >= NB_MAX_DOUBLINGS) break;
            wp *= 2;
            continue;
        }
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        bits = nb_emit_bits(R, outb);
        break;
    }
    acb_clear(Z0); acb_clear(Z1); acb_clear(A); acb_clear(B); acb_clear(T);
    nb_ladder_end(prot, stopped);
    return bits;
}

Expr* flint_num_betareg4(const Expr* z0, const Expr* z1, const Expr* a, const Expr* b) {
    const Expr* args[4] = { z0, z1, a, b };
    acb_t R; acb_init(R);
    slong bits = nb_betareg4_ladder(R, args, NULL, pick_out_bits(args, 4));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    return out;
}

bool flint_betareg4_d(double z0r, double z0i, double z1r, double z1i, double ar, double ai,
                      double br, double bi, double* rr, double* ri) {
    double d[8] = { z0r, z0i, z1r, z1i, ar, ai, br, bi };
    for (int i = 0; i < 8; i++) if (!isfinite(d[i])) return false;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_betareg4_ladder(R, NULL, d, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Appell F1..F4                                                      */
/* ------------------------------------------------------------------ */
/* appell_acb (special_functions/appell_arb.c) on the precision ladder; the
 * arguments come from Exprs (e) or from re/im double pairs (d). */
static slong nb_appell_ladder(acb_t R, int kind, const Expr* const* e, const double* re,
                              const double* im, slong outb) {
    int n = APPELL_NARGS(kind);
    acb_ptr P = _acb_vec_init(n);
    slong wp = outb + NB_GUARD, bits = -1;
    bool stopped = false, prot = nb_ladder_begin(outb);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        int ok = 1;
        for (int k = 0; k < n && ok; k++) {
            if (e) ok = expr_to_acb(e[k], P + k, wp);
            else acb_set_d_d(P + k, re[k], im[k]);
        }
        if (!ok) break;
        appell_acb(R, kind, P, wp);
        if (!acb_is_finite(R)) {
            if (attempt >= 2) break;      /* no method / a pole: doubling rarely helps */
            wp *= 2;
            continue;
        }
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        bits = nb_emit_bits(R, outb);
        break;
    }
    _acb_vec_clear(P, n);
    nb_ladder_end(prot, stopped);
    return bits;
}

Expr* flint_num_appell(int kind, const Expr* const* args, int n) {
    if (kind < 1 || kind > 4 || n != APPELL_NARGS(kind)) return NULL;
    acb_t R; acb_init(R);
    slong bits = nb_appell_ladder(R, kind, args, NULL, NULL, pick_out_bits(args, n));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    return out;
}

bool flint_appell_d(int kind, const double* re, const double* im, double* rr, double* ri) {
    if (kind < 1 || kind > 4) return false;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_appell_ladder(R, kind, NULL, re, im, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Weierstrass elliptic functions                                     */
/* ------------------------------------------------------------------ */
/* The lattice of invariants (g2, g3) in ball arithmetic: the roots of
 * 4t^3 - g2 t - g3 (acb_poly_find_roots), a basis w1 = K(m)/sqrt(e1 - e3),
 * w3 = i K(1 - m)/sqrt(e1 - e3) for the first root ordering that is finite,
 * normalised by sf_wp_normalize (the same integer decisions as the machine
 * plan, made on the midpoints scaled to unit size) and certified: arb's
 * invariants of the reduced (1, tau), scaled by (2 w1)^-4 and (2 w1)^-6, must
 * overlap the input. For real invariants a part whose ball contains zero is
 * set to zero (a rectangular / rhombic lattice). */
static int nb_wp_lattice(acb_t w1, acb_t w3, const acb_t g2, const acb_t g3, slong prec) {
    if (acb_is_zero(g2) && acb_is_zero(g3)) return 0;
    acb_poly_t P;
    acb_poly_init(P);
    acb_t c; acb_init(c);
    acb_neg(c, g3); acb_poly_set_coeff_acb(P, 0, c);
    acb_neg(c, g2); acb_poly_set_coeff_acb(P, 1, c);
    acb_set_ui(c, 4); acb_poly_set_coeff_acb(P, 3, c);
    acb_ptr r = _acb_vec_init(3);
    int ok = 0;
    if (acb_poly_find_roots(r, P, NULL, 0, prec) == 3) {
        static const int PERM[6][3] = { {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0} };
        acb_t d, s, m, k1, k2, a1, a3, t, G2, G3;
        acb_init(d); acb_init(s); acb_init(m); acb_init(k1); acb_init(k2);
        acb_init(a1); acb_init(a3); acb_init(t); acb_init(G2); acb_init(G3);
        arb_t ab; arb_init(ab);
        bool sq = acb_is_zero(g3), hex = acb_is_zero(g2);
        bool real = acb_is_real(g2) && acb_is_real(g3);
        for (int p = 0; p < 6 && !ok; p++) {
            acb_srcptr e1 = r + PERM[p][0], e2 = r + PERM[p][1], e3 = r + PERM[p][2];
            acb_sub(d, e1, e3, prec);
            if (acb_contains_zero(d)) continue;
            acb_sqrt(s, d, prec);
            acb_sub(m, e2, e3, prec);
            acb_div(m, m, d, prec);
            acb_elliptic_k(k1, m, prec);
            acb_sub_ui(t, m, 1, prec);
            acb_neg(t, t);
            acb_elliptic_k(k2, t, prec);
            acb_div(a1, k1, s, prec);
            acb_div(a3, k2, s, prec);
            acb_mul_onei(a3, a3);
            if (!acb_is_finite(a1) || !acb_is_finite(a3)) continue;
            /* the decisions, on midpoints scaled by 1/|w1| */
            acb_abs(ab, a1, prec);
            double sc[4];
            acb_div_arb(t, a1, ab, prec);
            sc[0] = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
            sc[1] = arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR);
            acb_div_arb(t, a3, ab, prec);
            sc[2] = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
            sc[3] = arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR);
            double M[4];
            if (!sf_wp_normalize(sc[0], sc[1], sc[2], sc[3], sq, hex, M)) continue;
            acb_mul_si(w1, a1, (slong)M[0], prec);
            acb_mul_si(t, a3, (slong)M[1], prec);
            acb_add(w1, w1, t, prec);
            acb_mul_si(w3, a1, (slong)M[2], prec);
            acb_mul_si(t, a3, (slong)M[3], prec);
            acb_add(w3, w3, t, prec);
            if (real) {
                if (arb_contains_zero(acb_realref(w1))) arb_zero(acb_realref(w1));
                if (arb_contains_zero(acb_imagref(w1))) arb_zero(acb_imagref(w1));
                if (arb_contains_zero(acb_realref(w3))) arb_zero(acb_realref(w3));
                if (arb_contains_zero(acb_imagref(w3))) arb_zero(acb_imagref(w3));
            }
            /* the certificate */
            acb_div(t, w3, w1, prec);
            if (!arb_is_positive(acb_imagref(t))) continue;
            acb_elliptic_invariants(G2, G3, t, prec);
            acb_mul_2exp_si(t, w1, 1);
            acb_pow_ui(s, t, 4, prec);
            acb_div(G2, G2, s, prec);
            acb_pow_ui(s, t, 6, prec);
            acb_div(G3, G3, s, prec);
            if (acb_is_finite(G2) && acb_is_finite(G3) &&
                acb_overlaps(G2, g2) && acb_overlaps(G3, g3))
                ok = 1;
        }
        acb_clear(d); acb_clear(s); acb_clear(m); acb_clear(k1); acb_clear(k2);
        acb_clear(a1); acb_clear(a3); acb_clear(t); acb_clear(G2); acb_clear(G3);
        arb_clear(ab);
    }
    _acb_vec_clear(r, 3);
    acb_clear(c);
    acb_poly_clear(P);
    return ok;
}

/* kind (WP_* of weierstrass.h) at u over (g2, g3); res non-finite on failure */
static void nb_wp_value(acb_t res, int kind, const acb_t u, const acb_t g2, const acb_t g3,
                        slong prec) {
    acb_t w1, w3, tau, z, tw;
    acb_init(w1); acb_init(w3); acb_init(tau); acb_init(z); acb_init(tw);
    acb_indeterminate(res);
    if (acb_is_zero(g2) && acb_is_zero(g3)) {
        acb_t iu; acb_init(iu);
        acb_inv(iu, u, prec);
        if (kind == 0)      acb_mul(res, iu, iu, prec);
        else if (kind == 1) { acb_pow_ui(res, iu, 3, prec); acb_mul_si(res, res, -2, prec); }
        else if (kind == 2) acb_set(res, iu);
        else                acb_set(res, u);
        acb_clear(iu);
    } else if (nb_wp_lattice(w1, w3, g2, g3, prec)) {
        acb_div(tau, w3, w1, prec);
        acb_mul_2exp_si(tw, w1, 1);                        /* 2 w1 */
        acb_div(z, u, tw, prec);
        switch (kind) {
            case 0:
                acb_elliptic_p(res, z, tau, prec);
                acb_div(res, res, tw, prec); acb_div(res, res, tw, prec);
                break;
            case 1: {
                acb_ptr j = _acb_vec_init(2);
                acb_elliptic_p_jet(j, z, tau, 2, prec);
                acb_set(res, j + 1);
                _acb_vec_clear(j, 2);
                acb_div(res, res, tw, prec); acb_div(res, res, tw, prec);
                acb_div(res, res, tw, prec);
                break;
            }
            case 2:
                acb_elliptic_zeta(res, z, tau, prec);
                acb_div(res, res, tw, prec);
                break;
            default:
                acb_elliptic_sigma(res, z, tau, prec);
                acb_mul(res, res, tw, prec);
                break;
        }
    }
    if (acb_is_real(u) && acb_is_real(g2) && acb_is_real(g3) && acb_is_finite(res))
        arb_zero(acb_imagref(res));
    acb_clear(w1); acb_clear(w3); acb_clear(tau); acb_clear(z); acb_clear(tw);
}

/* the ladder of nb_ladder3 over (u, g2, g3) with the function code in ctx */
typedef struct { int kind; const Expr* e[3]; const double* d; } nb_wpctx;
static int nb_wp_load(acb_t A, acb_t B, acb_t C, const nb_wpctx* x, slong wp) {
    if (x->d) {
        arb_set_d(acb_realref(A), x->d[0]); arb_set_d(acb_imagref(A), x->d[1]);
        arb_set_d(acb_realref(B), x->d[2]); arb_set_d(acb_imagref(B), x->d[3]);
        arb_set_d(acb_realref(C), x->d[4]); arb_set_d(acb_imagref(C), x->d[5]);
        return 1;
    }
    return expr_to_acb(x->e[0], A, wp) && expr_to_acb(x->e[1], B, wp) &&
           expr_to_acb(x->e[2], C, wp);
}
static slong nb_wp_ladder(acb_t R, const nb_wpctx* x, slong outb) {
    acb_t A, B, C;
    acb_init(A); acb_init(B); acb_init(C);
    slong wp = outb + NB_GUARD, bits = -1;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_ladder3 */
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!nb_wp_load(A, B, C, x, wp)) break;
        nb_wp_value(R, x->kind, A, B, C, wp);
        if (!acb_is_finite(R)) {
            if (attempt >= NB_MAX_DOUBLINGS) break;
            wp *= 2;
            continue;
        }
        bool exact0 = acb_is_exact(R) && acb_is_zero(R);
        if (!exact0 && acb_rel_accuracy_bits(R) < outb && attempt < NB_MAX_DOUBLINGS + 2) {
            wp = nb_next_wp(R, wp, outb);
            continue;
        }
        bits = exact0 ? outb : nb_emit_bits(R, outb);
        break;
    }
    acb_clear(A); acb_clear(B); acb_clear(C);
    nb_ladder_end(prot, stopped);
    return bits;
}

Expr* flint_num_weierstrass(int kind, const Expr* u, const Expr* g2, const Expr* g3) {
    const Expr* args[3] = { u, g2, g3 };
    nb_wpctx x = { kind, { u, g2, g3 }, NULL };
    acb_t R; acb_init(R);
    slong bits = nb_wp_ladder(R, &x, pick_out_bits(args, 3));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    return out;
}

bool flint_weierstrass_d(int kind, double ur, double ui, double g2r, double g2i,
                         double g3r, double g3i, double* rr, double* ri) {
    double d[6] = { ur, ui, g2r, g2i, g3r, g3i };
    for (int i = 0; i < 6; i++) if (!isfinite(d[i])) return false;
    nb_wpctx x = { kind, { NULL, NULL, NULL }, d };
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_wp_ladder(R, &x, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* an exact ball hi + lo */
static void nb_set_dd(arb_t x, double hi, double lo) {
    arb_set_d(x, hi);
    arf_t t; arf_init(t);
    arf_set_d(t, lo);
    arf_add(arb_midref(x), arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
    arf_clear(t);
}

/* The machine kernel's second chance: the function of the lattice (1, tau) at
 * z, both given in double-double (from the plan; exact as balls), by arb at a
 * working precision that climbs until the value has 60 good bits. The caller
 * scales by 1/(2 w1)^k. kind: WP_* (0 P, 1 P', 2 zeta, 3 sigma). */
bool flint_wp_unit_d(int kind, const double z[4], const double tau[4], double* rr, double* ri) {
    acb_t Z, T, R;
    acb_init(Z); acb_init(T); acb_init(R);
    bool ok = false;
    for (slong prec = 128; prec <= 1024 && !ok; prec *= 2) {
        nb_set_dd(acb_realref(Z), z[0], z[1]);
        nb_set_dd(acb_imagref(Z), z[2], z[3]);
        nb_set_dd(acb_realref(T), tau[0], tau[1]);
        nb_set_dd(acb_imagref(T), tau[2], tau[3]);
        switch (kind) {
            case 0: acb_elliptic_p(R, Z, T, prec); break;
            case 1: acb_elliptic_p_prime(R, Z, T, prec); break;
            case 2: acb_elliptic_zeta(R, Z, T, prec); break;
            default: acb_elliptic_sigma(R, Z, T, prec); break;
        }
        if (acb_is_finite(R) && acb_rel_accuracy_bits(R) >= 60) {
            *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
            *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
            ok = isfinite(*rr) && isfinite(*ri);
            if (!ok) break;
        }
    }
    acb_clear(Z); acb_clear(T); acb_clear(R);
    return ok;
}

/* {w1, w3} at the arguments' precision */
Expr* flint_num_wp_halfperiods(const Expr* g2, const Expr* g3) {
    const Expr* args[2] = { g2, g3 };
    slong outb = pick_out_bits(args, 2), wp = outb + NB_GUARD;
    acb_t A, B, w1, w3;
    acb_init(A); acb_init(B); acb_init(w1); acb_init(w3);
    Expr* out = NULL;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; attempt <= NB_MAX_DOUBLINGS; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!expr_to_acb(g2, A, wp) || !expr_to_acb(g3, B, wp)) break;
        if (nb_wp_lattice(w1, w3, A, B, wp) &&
            (acb_is_zero(w1) || acb_rel_accuracy_bits(w1) >= outb) &&
            (acb_is_zero(w3) || acb_rel_accuracy_bits(w3) >= outb)) {
            Expr* a = acb_to_expr(w1, outb);
            Expr* b = acb_to_expr(w3, outb);
            if (a && b) {
                out = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ a, b }, 2);
            } else {
                if (a) expr_free(a);
                if (b) expr_free(b);
            }
            break;
        }
        wp *= 2;
    }
    acb_clear(A); acb_clear(B); acb_clear(w1); acb_clear(w3);
    nb_ladder_end(prot, stopped);
    return out;
}

/* {g2, g3} of the half-periods (w1, w3): arb's invariants of (1, tau),
 * tau = w3/w1 (or -w3/w1 when that is the upper one), scaled. */
Expr* flint_num_wp_invariants(const Expr* e1, const Expr* e3) {
    const Expr* args[2] = { e1, e3 };
    slong outb = pick_out_bits(args, 2), wp = outb + NB_GUARD;
    acb_t w1, w3, tau, G2, G3, t, s;
    acb_init(w1); acb_init(w3); acb_init(tau); acb_init(G2); acb_init(G3);
    acb_init(t); acb_init(s);
    Expr* out = NULL;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; attempt <= NB_MAX_DOUBLINGS; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!expr_to_acb(e1, w1, wp) || !expr_to_acb(e3, w3, wp)) break;
        acb_div(tau, w3, w1, wp);
        if (arb_contains_zero(acb_imagref(tau))) break;
        if (arb_is_negative(acb_imagref(tau))) acb_neg(tau, tau);
        acb_elliptic_invariants(G2, G3, tau, wp);
        acb_mul_2exp_si(t, w1, 1);
        acb_pow_ui(s, t, 4, wp);
        acb_div(G2, G2, s, wp);
        acb_pow_ui(s, t, 6, wp);
        acb_div(G3, G3, s, wp);
        if (acb_is_finite(G2) && acb_is_finite(G3) &&
            (acb_contains_zero(G2) || acb_rel_accuracy_bits(G2) >= outb) &&
            (acb_contains_zero(G3) || acb_rel_accuracy_bits(G3) >= outb)) {
            /* An invariant below the input's accuracy is zero.  The half-periods
             * carry outb bits, so tau is known only to a relative 2^-outb; g2
             * has a simple zero on the hexagonal orbit and g3 on the square
             * one, so there the computed value of the ROUNDED input is a
             * residue of order 2^-outb times the lattice scale (g2 = 8.2e-35
             * beside g3 = 12.8 at 30 digits).  No digit of it is determined by
             * the input: below 64 * 2^-outb of the scale s = |g2| + |g3|^(2/3)
             * (s^(3/2) for g3; both homogeneous in w1) it is the zero.  The
             * same rule as the machine path's (weierstrass.c). */
            {
                arb_t a2, a3, sc, th;
                arb_init(a2); arb_init(a3); arb_init(sc); arb_init(th);
                acb_abs(a2, G2, wp);
                acb_abs(a3, G3, wp);
                arb_sqr(sc, a3, wp);
                arb_root_ui(sc, sc, 3, wp);                 /* |g3|^(2/3) */
                arb_add(sc, sc, a2, wp);
                arb_mul_2exp_si(th, sc, 6 - outb);
                if (arf_cmp(arb_midref(a2), arb_midref(th)) <= 0) acb_zero(G2);
                arb_sqrt(th, sc, wp);
                arb_mul(th, th, sc, wp);                    /* s^(3/2) */
                arb_mul_2exp_si(th, th, 6 - outb);
                if (arf_cmp(arb_midref(a3), arb_midref(th)) <= 0) acb_zero(G3);
                arb_clear(a2); arb_clear(a3); arb_clear(sc); arb_clear(th);
            }
            Expr* a = acb_to_expr(G2, outb);
            Expr* b = acb_to_expr(G3, outb);
            if (a && b) out = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ a, b }, 2);
            else { if (a) expr_free(a); if (b) expr_free(b); }
            break;
        }
        wp *= 2;
    }
    acb_clear(w1); acb_clear(w3); acb_clear(tau); acb_clear(G2); acb_clear(G3);
    acb_clear(t); acb_clear(s);
    nb_ladder_end(prot, stopped);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Hankel and spherical Bessel functions                              */
/* ------------------------------------------------------------------ */
/* code (passed as the exact integer W): 0 H1, 1 H2, 2 j, 3 y, 4 h1, 5 h2 --
 * the HS_* order of special_functions/hankel_spherical.h. The Hankel functions
 * use K where J +- i Y would cancel (DLMF 10.27.8; see hankel_spherical.c). */
static void nb_hankel(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec) {
    bool use_k = (kind == 1) ? arb_is_positive(acb_imagref(z)) : arb_is_negative(acb_imagref(z));
    acb_t w, t, e;
    acb_init(w); acb_init(t); acb_init(e);
    if (use_k) {
        if (kind == 1) acb_div_onei(w, z); else acb_mul_onei(w, z);    /* -i z | i z */
        acb_hypgeom_bessel_k(t, nu, w, prec);
        acb_add_ui(e, nu, 1, prec);
        acb_mul_2exp_si(e, e, -1);                                     /* (nu+1)/2 */
        if (kind == 1) acb_neg(e, e);
        acb_exp_pi_i(e, e, prec);                                      /* e^(-+ i pi (nu+1)/2) */
        acb_mul(t, t, e, prec);
        acb_const_pi(e, prec);
        acb_div(t, t, e, prec);
        acb_mul_2exp_si(res, t, 1);                                    /* 2/pi */
    } else {
        acb_hypgeom_bessel_j(t, nu, z, prec);
        acb_hypgeom_bessel_y(w, nu, z, prec);
        acb_mul_onei(w, w);
        if (kind == 1) acb_add(res, t, w, prec); else acb_sub(res, t, w, prec);
    }
    acb_clear(w); acb_clear(t); acb_clear(e);
}

static void nb_hankel_sph(acb_t res, const acb_t n, const acb_t z, const acb_t W, slong prec) {
    /* past a TimeConstrained deadline: an exact zero ends the precision
     * ladder at once; nb_hankel_run discards it */
    if (tc_deadline_passed()) { acb_zero(res); return; }
    slong code = arf_get_si(arb_midref(acb_realref(W)), ARF_RND_NEAR);
    if (code <= 1) { nb_hankel(res, (int)code + 1, n, z, prec); return; }
    /* integer order on the negative real axis: the parity relations */
    if (acb_is_int(n) && arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z))) {
        acb_t mz; acb_init(mz);
        acb_neg(mz, z);
        int even = arf_is_int_2exp_si(arb_midref(acb_realref(n)), 1);
        acb_t c; acb_init(c);
        acb_set_si(c, code == 4 ? 5 : code == 5 ? 4 : code);
        nb_hankel_sph(res, n, mz, c, prec);
        if (code == 3) even = !even;                 /* y_n(-x) = (-1)^(n+1) y_n(x) */
        if (!even) acb_neg(res, res);
        acb_clear(c); acb_clear(mz);
        return;
    }
    acb_t nu, c, p;
    acb_init(nu); acb_init(c); acb_init(p);
    acb_set_d(nu, 0.5);
    acb_add(nu, nu, n, prec);
    if (code == 2) acb_hypgeom_bessel_j(c, nu, z, prec);
    else if (code == 3) acb_hypgeom_bessel_y(c, nu, z, prec);
    else nb_hankel(c, code == 4 ? 1 : 2, nu, z, prec);
    acb_mul_2exp_si(p, z, 1);
    acb_sqrt(p, p, prec);                            /* principal Sqrt[2 z] */
    acb_div(res, c, p, prec);
    acb_const_pi(p, prec);
    acb_sqrt(p, p, prec);
    acb_mul(res, res, p, prec);                      /* Sqrt[Pi]/Sqrt[2 z] C */
    acb_clear(nu); acb_clear(c); acb_clear(p);
}

/* The ladder, abort-protected. Nothing in it evaluates user code, so a
 * TimeConstrained timeout is taken cooperatively: the backstop's forced unwind
 * out of a long arb call skipped every acb_clear (~5 MB leaked per timeout of
 * N[HankelH1[1/3, 10^6 + I], 20000]). The overrun is bounded by one arb
 * Bessel evaluation; past the deadline the result is dropped and the deadline
 * recorded, so the evaluator raises the Abort[] at its next poll. */
static slong nb_hankel_run(acb_t R, nb_load3 load, const void* ctx, slong outb) {
    abort_protect_push();
    slong bits = nb_ladder3(R, nb_hankel_sph, load, ctx, outb);
    abort_protect_pop();
    if (tc_deadline_passed()) { tc_note_deadline(); return -1; }
    return bits;
}

Expr* flint_num_hankel_sph(int code, const Expr* n, const Expr* z) {
    Expr* W = expr_new_integer(code);
    const Expr* args[2] = { n, z };
    nb_ex3 ctx = { n, z, W };
    acb_t R; acb_init(R);
    slong bits = nb_hankel_run(R, nb_load3_expr, &ctx, pick_out_bits(args, 2));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    expr_free(W);
    return out;
}

bool flint_hankel_sph_d(int code, double nr, double ni, double zr, double zi,
                        double* rr, double* ri) {
    nb_d6 ctx = { { nr, ni, zr, zi, (double)code, 0.0 } };
    for (int i = 0; i < 4; i++) if (!isfinite(ctx.v[i])) return false;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_hankel_run(R, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Jacobi elliptic functions (parameter m)                            */
/* ------------------------------------------------------------------ */
/* sn, cn, dn by theta quotients (DLMF 22.2.4), for m off (-inf, 0] u [1, inf):
 *   tau = i K(1-m)/K(m), z = u/(2K) (arb's theta takes pi z),
 *   sn = th3(0) th1(z) / (th2(0) th4(z)), cn = th4(0) th2(z) / (th2(0) th4(z)),
 *   dn = th4(0) th3(z) / (th3(0) th4(z)).
 * Real m outside [0, 1] -- on a cut of K or K' -- goes through the reciprocal
 * (m > 1) or imaginary-modulus (m < 0) transformation first, exactly as the
 * machine kernel does. */
static void nb_jac_theta(acb_t S, acb_t C, acb_t D, const acb_t u, const acb_t m, slong prec) {
    acb_t K, Kp, tau, z, t1, t2, t3, t4, a1, a2, a3, a4, w;
    acb_init(K); acb_init(Kp); acb_init(tau); acb_init(z); acb_init(w);
    acb_init(t1); acb_init(t2); acb_init(t3); acb_init(t4);
    acb_init(a1); acb_init(a2); acb_init(a3); acb_init(a4);
    acb_elliptic_k(K, m, prec);
    acb_one(w);
    acb_sub(w, w, m, prec);
    acb_elliptic_k(Kp, w, prec);
    acb_div(tau, Kp, K, prec);
    acb_mul_onei(tau, tau);
    acb_mul_2exp_si(w, K, 1);
    acb_div(z, u, w, prec);
    acb_modular_theta(t1, t2, t3, t4, z, tau, prec);
    acb_zero(w);
    acb_modular_theta(a1, a2, a3, a4, w, tau, prec);
    acb_mul(S, a3, t1, prec); acb_mul(w, a2, t4, prec); acb_div(S, S, w, prec);
    acb_mul(C, a4, t2, prec); acb_div(C, C, w, prec);
    acb_mul(D, a4, t3, prec); acb_mul(w, a3, t4, prec); acb_div(D, D, w, prec);
    acb_clear(K); acb_clear(Kp); acb_clear(tau); acb_clear(z); acb_clear(w);
    acb_clear(t1); acb_clear(t2); acb_clear(t3); acb_clear(t4);
    acb_clear(a1); acb_clear(a2); acb_clear(a3); acb_clear(a4);
}

static void nb_jac_scd(acb_t S, acb_t C, acb_t D, const acb_t u, const acb_t m, slong prec) {
    if (acb_is_zero(m)) {
        acb_sin_cos(S, C, u, prec);
        acb_one(D);
        return;
    }
    if (acb_is_one(m)) {
        acb_tanh(S, u, prec);
        acb_sech(C, u, prec);
        acb_set(D, C);
        return;
    }
    if (arb_is_zero(acb_imagref(m))) {
        arf_struct mr = mth_arb_mid(acb_realref(m));   /* see flint_compat.h */
        acb_t v, mm, r, s, c, d;
        acb_init(v); acb_init(mm); acb_init(r); acb_init(s); acb_init(c); acb_init(d);
        if (arf_cmp_si(&mr, 1) > 0) {
            acb_sqrt(r, m, prec);
            acb_mul(v, u, r, prec);
            acb_inv(mm, m, prec);
            nb_jac_theta(s, c, d, v, mm, prec);
            acb_div(S, s, r, prec); acb_set(C, d); acb_set(D, c);
        } else if (arf_sgn(&mr) < 0) {
            acb_one(r);
            acb_sub(r, r, m, prec);                 /* 1 - m */
            acb_div(mm, m, r, prec);
            acb_neg(mm, mm);                        /* -m/(1-m) */
            acb_sqrt(r, r, prec);
            acb_mul(v, u, r, prec);
            nb_jac_theta(s, c, d, v, mm, prec);
            acb_div(S, s, d, prec); acb_div(S, S, r, prec);
            acb_div(C, c, d, prec);
            acb_inv(D, d, prec);
        } else {
            nb_jac_theta(S, C, D, u, m, prec);
        }
        acb_clear(v); acb_clear(mm); acb_clear(r); acb_clear(s); acb_clear(c); acb_clear(d);
        return;
    }
    nb_jac_theta(S, C, D, u, m, prec);
}

/* code: 0..11 the pq ratios (JAC_* order of jacobi_elliptic.h), 12 the
 * amplitude; passed in as the exact integer W so this fits the nb_fn3 shape. */
static void nb_jacobi(acb_t res, const acb_t u, const acb_t m, const acb_t W, slong prec) {
    static const int P[12] = { 0, 1, 2, 1, 1, 2, 2, 3, 3, 3, 0, 0 };
    static const int Q[12] = { 3, 3, 3, 2, 0, 1, 0, 1, 2, 0, 1, 2 };
    slong which = arf_get_si(arb_midref(acb_realref(W)), ARF_RND_NEAR);
    acb_t v[4];
    for (int i = 0; i < 4; i++) acb_init(v[i]);
    nb_jac_scd(v[0], v[1], v[2], u, m, prec);
    acb_one(v[3]);
    if (which < 12) {
        acb_div(res, v[P[which]], v[Q[which]], prec);
    } else {
        /* am = -i log(cn + i sn) + 2 pi k, k = round((pi Re u/(2 Re K) - Re)/(2 pi)) */
        acb_t w, K;
        acb_init(w); acb_init(K);
        acb_mul_onei(w, v[0]);
        acb_add(w, w, v[1], prec);
        acb_log(w, w, prec);
        acb_div_onei(res, w);
        double ur = arf_get_d(arb_midref(acb_realref(u)), ARF_RND_NEAR);
        double mr = arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR);
        double Kr = 0.0;
        if (arb_is_zero(acb_imagref(m)) && mr > 1.0) {
            acb_inv(K, m, 53); acb_elliptic_k(K, K, 53);
            Kr = arf_get_d(arb_midref(acb_realref(K)), ARF_RND_NEAR) / sqrt(mr);
        } else if (!acb_is_zero(m)) {
            acb_elliptic_k(K, m, 53);
            Kr = arf_get_d(arb_midref(acb_realref(K)), ARF_RND_NEAR);
        }
        if (Kr > 0.0 && isfinite(Kr)) {
            double pr = arf_get_d(arb_midref(acb_realref(res)), ARF_RND_NEAR);
            double k = floor((3.14159265358979323846 * ur / (2.0 * Kr) - pr)
                             / (2.0 * 3.14159265358979323846) + 0.5);
            if (k != 0.0 && fabs(k) < 1e15) {
                arb_t t; arb_init(t);
                arb_const_pi(t, prec);
                arb_mul_si(t, t, (slong)(2 * k), prec);
                arb_add(acb_realref(res), acb_realref(res), t, prec);
                arb_clear(t);
            }
        }
        /* real u and m: the value is real */
        if (arb_is_zero(acb_imagref(u)) && arb_is_zero(acb_imagref(m)))
            arb_zero(acb_imagref(res));
        acb_clear(w); acb_clear(K);
    }
    for (int i = 0; i < 4; i++) acb_clear(v[i]);
}

Expr* flint_num_jacobi(int which, const Expr* u, const Expr* m) {
    Expr* W = expr_new_integer(which);
    const Expr* args[2] = { u, m };
    nb_ex3 ctx = { u, m, W };
    acb_t R; acb_init(R);
    slong bits = nb_ladder3(R, nb_jacobi, nb_load3_expr, &ctx, pick_out_bits(args, 2));
    Expr* out = bits > 0 ? acb_to_expr(R, bits) : NULL;
    acb_clear(R);
    expr_free(W);
    return out;
}

bool flint_jacobi_d(int which, double ur, double ui, double mr, double mi,
                    double* rr, double* ri) {
    nb_d6 ctx = { { ur, ui, mr, mi, (double)which, 0.0 } };
    for (int i = 0; i < 4; i++) if (!isfinite(ctx.v[i])) return false;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_ladder3(R, nb_jacobi, nb_load3_d, &ctx, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

#include "funcprog.h"   /* abort_protect_push / pop: the Struve ladders */
#include "core.h"       /* tc_deadline_passed, tc_note_deadline */

/* ------------------------------------------------------------------ */
/*  Struve function H_nu(z)                                            */
/* ------------------------------------------------------------------ */
/* FLINT/arb has no Struve kernel, so compose it from the regularized generalized
 * hypergeometric (DLMF 11.2.1):
 *
 *     H_nu(z) = (z/2)^(nu+1) * 1F2~(1; 3/2, nu+3/2; -z^2/4)
 *
 * The regularized 1F2 (acb_hypgeom_pfq with regularized = 1) folds the 1/Gamma
 * factors into the series, so the whole expression is entire in nu -- no pole to
 * dodge at nu = -3/2, -5/2, ... -- and acb_hypgeom_pfq bounds the (convergent)
 * series rigorously. The convergent series loses ~1.44*|z| bits to cancellation;
 * flint_num_struveh folds that allowance into the starting working precision. */
static void nb_struve_hl(acb_t res, const acb_t nu, const acb_t z, int modified, slong prec) {
    acb_struct a[1], b[2];
    acb_t w, zh, t;
    acb_init(&a[0]); acb_init(&b[0]); acb_init(&b[1]);
    acb_init(w); acb_init(zh); acb_init(t);

    acb_one(&a[0]);                        /* upper parameter {1}            */
    acb_set_d(&b[0], 1.5);                 /* lower parameter 3/2 (exact)    */
    acb_add(&b[1], nu, &b[0], prec);       /* lower parameter nu + 3/2       */

    acb_mul(w, z, z, prec);                /* z^2                            */
    acb_mul_2exp_si(w, w, -2);             /* z^2 / 4                        */
    if (!modified) acb_neg(w, w);          /* -z^2 / 4 (H); +z^2 / 4 (L)     */

    acb_hypgeom_pfq(res, a, 1, b, 2, w, 1 /* regularized */, prec);

    acb_mul_2exp_si(zh, z, -1);            /* z/2                            */
    acb_add_si(t, nu, 1, prec);            /* nu + 1                         */
    acb_pow(zh, zh, t, prec);              /* (z/2)^(nu+1), principal branch */
    acb_mul(res, res, zh, prec);

    acb_clear(&a[0]); acb_clear(&b[0]); acb_clear(&b[1]);
    acb_clear(w); acb_clear(zh); acb_clear(t);
}

/* MathieuC / MathieuCPrime / MathieuS / MathieuSPrime: adapters to the nb_fn3
 * shape for the ladder. The
 * kernel adds its own guard bits for the phase nu z (log2 |z| of them), so a
 * large real z (N[MathieuC[3, 1, 10^15], 20]) resolves on the first rung. */
static void nb_mathieu_c(acb_t r, const acb_t a, const acb_t q, const acb_t z, slong prec) {
    mathieu_acb(r, a, q, z, 0, 0, prec);
}
static void nb_mathieu_cp(acb_t r, const acb_t a, const acb_t q, const acb_t z, slong prec) {
    mathieu_acb(r, a, q, z, 0, 1, prec);
}
static void nb_mathieu_s(acb_t r, const acb_t a, const acb_t q, const acb_t z, slong prec) {
    mathieu_acb(r, a, q, z, 1, 0, prec);
}
static void nb_mathieu_sp(acb_t r, const acb_t a, const acb_t q, const acb_t z, slong prec) {
    mathieu_acb(r, a, q, z, 1, 1, prec);
}
/* The Mathieu kernels never call the evaluator, so the whole ladder runs
 * abort-protected: TimeConstrained's asynchronous backstop would otherwise
 * unwind through their FLINT frames at the next allocation and leak every ball
 * they hold (about 12 MB per timeout at 3000 digits). The kernels poll
 * tc_deadline_passed themselves and return an indeterminate ball, which ends
 * the ladder; the timeout is then recorded here and taken by the evaluator. */
static Expr* nb_mathieu_protected(const Expr* const* args, int n, nb_fn2 f2, nb_fn3 f3) {
    abort_protect_push();
    Expr* r = n == 2 ? nb_eval2(args[0], args[1], f2) : nb_eval3(args[0], args[1], args[2], f3);
    abort_protect_pop();
    if (tc_deadline_passed()) tc_note_deadline();
    return r;
}
Expr* flint_num_mathieu(const Expr* a, const Expr* q, const Expr* z, int odd, int deriv) {
    nb_fn3 f = odd ? (deriv ? nb_mathieu_sp : nb_mathieu_s)
                   : (deriv ? nb_mathieu_cp : nb_mathieu_c);
    const Expr* args[3] = { a, q, z };
    return nb_mathieu_protected(args, 3, NULL, f);
}
/* MathieuCharacteristicExponent[a, q]: the kernel reports the difference of
 * two working precisions as its radius, which is what this ladder climbs on. */
Expr* flint_num_mathieu_exponent(const Expr* a, const Expr* q) {
    const Expr* args[2] = { a, q };
    return nb_mathieu_protected(args, 2, mathieu_exponent_acb, NULL);
}

static void nb_struve_h(acb_t r, const acb_t nu, const acb_t z, slong prec) {
    nb_struve_hl(r, nu, z, 0, prec);
}
static void nb_struve_l(acb_t r, const acb_t nu, const acb_t z, slong prec) {
    nb_struve_hl(r, nu, z, 1, prec);
}

/* ------------------------------------------------------------------ */
/*  Order derivatives of the Bessel functions, d/dnu                   */
/* ------------------------------------------------------------------ */
/* The Taylor jet in t of C_{s(nu+t)}(z), s = +-1, to first order, for
 * C = J (modified = 0) or I (modified = 1), from
 *     J_mu(z) = (z/2)^mu 0F1~(; mu + 1; -z^2/4),   I: +z^2/4,
 * with the regularized 0F1 summed as a power series in its parameter
 * (acb_hypgeom_pfq_series_direct, automatic truncation with a rigorous tail
 * bound; arb's series has no 1/k!, so the lower parameters are {mu + 1, 1}) and (z/2)^mu = exp(mu log(z/2)) as a series.  out has length 2. */
static void nb_bessel_order_jet(acb_poly_t out, const acb_t nu, int sgn,
                                const acb_t z, int modified, slong prec) {
    acb_poly_t o, b, w, F, E;
    acb_poly_init(o); acb_poly_init(b); acb_poly_init(w);
    acb_poly_init(F); acb_poly_init(E);
    acb_t c, L;
    acb_init(c); acb_init(L);
    /* o(t) = s (nu + t) */
    acb_set(c, nu);
    if (sgn < 0) acb_neg(c, c);
    acb_poly_set_coeff_acb(o, 0, c);
    acb_set_si(c, sgn);
    acb_poly_set_coeff_acb(o, 1, c);
    /* b(t) = o(t) + 1 */
    acb_poly_set(b, o);
    acb_one(c);
    acb_poly_get_coeff_acb(L, b, 0);
    acb_add(L, L, c, prec);
    acb_poly_set_coeff_acb(b, 0, L);
    /* w = -+ (z/2)^2 */
    acb_mul_2exp_si(c, z, -1);
    acb_mul(L, c, c, prec);
    if (!modified) acb_neg(L, L);
    acb_poly_set_acb(w, L);
    /* arb's pFq series omits the 1/k!: it is supplied by a lower parameter 1
     * (and the regularization of that parameter is 1/Gamma(1) = 1). */
    {
        acb_poly_struct bs[2];
        acb_poly_init(bs + 0); acb_poly_init(bs + 1);
        acb_poly_set(bs + 0, b);
        acb_poly_one(bs + 1);
        acb_hypgeom_pfq_series_direct(F, NULL, 0, bs, 2, w, 1, -1, 2, prec);
        acb_poly_clear(bs + 0); acb_poly_clear(bs + 1);
    }
    /* E = exp(o(t) log(z/2)) */
    acb_log(L, c, prec);
    acb_poly_scalar_mul(E, o, L, prec);
    acb_poly_exp_series(E, E, 2, prec);
    acb_poly_mullow(out, E, F, 2, prec);
    acb_clear(c); acb_clear(L);
    acb_poly_clear(o); acb_poly_clear(b); acb_poly_clear(w);
    acb_poly_clear(F); acb_poly_clear(E);
}

/* d/dnu of J (kind 'J'), I ('I'), Y ('Y'), K ('K') at (nu, z).  Y and K use
 * the connection formulas over the J / I jets at +-nu,
 *     Y_mu = (J_mu cos(mu pi) - J_{-mu}) / sin(mu pi),
 *     K_mu = (pi/2) (I_{-mu} - I_mu) / sin(mu pi),
 * differentiated as series in mu = nu + t, so they need a non-integer nu (a
 * ball for sin(nu pi) containing zero gives a non-finite result: declined). */
static void nb_bessel_dnu(acb_t r, const acb_t nu, const acb_t z, slong prec, char kind) {
    int modified = (kind == 'I' || kind == 'K');
    acb_poly_t P, M, h, sn, cs, num;
    acb_poly_init(P); acb_poly_init(M); acb_poly_init(h);
    acb_poly_init(sn); acb_poly_init(cs); acb_poly_init(num);
    nb_bessel_order_jet(P, nu, +1, z, modified, prec);
    if (kind == 'J' || kind == 'I') {
        acb_poly_get_coeff_acb(r, P, 1);
    } else {
        nb_bessel_order_jet(M, nu, -1, z, modified, prec);
        acb_t one; acb_init(one); acb_one(one);
        acb_poly_set_coeff_acb(h, 0, nu);
        acb_poly_set_coeff_acb(h, 1, one);
        acb_clear(one);
        acb_poly_sin_cos_pi_series(sn, cs, h, 2, prec);
        if (kind == 'Y') {
            acb_poly_mullow(num, P, cs, 2, prec);
            acb_poly_sub(num, num, M, prec);
        } else {
            acb_poly_sub(num, M, P, prec);
        }
        acb_poly_div_series(num, num, sn, 2, prec);
        acb_poly_get_coeff_acb(r, num, 1);
        if (kind == 'K') {
            arb_t pi2; arb_init(pi2);
            arb_const_pi(pi2, prec);
            arb_mul_2exp_si(pi2, pi2, -1);
            acb_mul_arb(r, r, pi2, prec);
            arb_clear(pi2);
        }
    }
    acb_poly_clear(P); acb_poly_clear(M); acb_poly_clear(h);
    acb_poly_clear(sn); acb_poly_clear(cs); acb_poly_clear(num);
}
static void nb_bessel_dnu_j(acb_t r, const acb_t n, const acb_t z, slong p) { nb_bessel_dnu(r, n, z, p, 'J'); }
static void nb_bessel_dnu_y(acb_t r, const acb_t n, const acb_t z, slong p) { nb_bessel_dnu(r, n, z, p, 'Y'); }
static void nb_bessel_dnu_i(acb_t r, const acb_t n, const acb_t z, slong p) { nb_bessel_dnu(r, n, z, p, 'I'); }
static void nb_bessel_dnu_k(acb_t r, const acb_t n, const acb_t z, slong p) { nb_bessel_dnu(r, n, z, p, 'K'); }

Expr* flint_num_bessel_order_deriv(char kind, const Expr* nu, const Expr* z) {
    nb_fn2 f = kind == 'J' ? nb_bessel_dnu_j : kind == 'Y' ? nb_bessel_dnu_y
             : kind == 'I' ? nb_bessel_dnu_i : kind == 'K' ? nb_bessel_dnu_k : NULL;
    if (!f) return NULL;
    return nb_eval2(nu, z, f);
}

/* H_nu(z) for real nu and a large real z > 0: H_nu = Y_nu + K_nu (DLMF 11.6.1)
 * with arb's rigorous Y_nu and the asymptotic series
 *     K_nu(z) = (1/pi) sum_{k<l} Gamma(k+1/2) (z/2)^(nu-2k-1) / Gamma(nu+1/2-k) + R_l,
 * whose remainder, for real nu, z > 0 and l >= nu - 1/2, has the sign of and
 * is bounded by the first neglected term (DLMF 11.6(i)). The convergent 1F2
 * of nb_struve_hl cancels ~1.44 z bits instead, so N[StruveH[0, 10^8], 20]
 * started at 1.4e8 bits and never returned (audit StruveH#1). Applies when z
 * is large against the precision and the order (the terms then fall below
 * 2^-prec long before they turn); res is indeterminate otherwise. */
/* `modified` selects L_nu = I_nu + M_nu instead (DLMF 11.6.2): M_nu is the
 * same series with alternating signs (-1)^(k+1).  For L the convergent 1F2
 * has no cancellation but needs ~z/2 terms, so StruveL[1, 1.*^15] never
 * returned; here I_nu ~ e^z / Sqrt[2 Pi z] dominates M_nu by far more than
 * 2^prec in the regime admitted (z > 2 prec + 64), so the truncation bound of
 * M_nu -- the first neglected term, as for K_nu -- only has to be crude. */
static void nb_struve_real_large(acb_t res, const acb_t nu, const acb_t z, int modified, slong prec) {
    if (!acb_is_real(nu) || !acb_is_real(z)) { acb_indeterminate(res); return; }
    arb_t N, Z, h, w, t, K, g, e, f;
    arb_init(N); arb_init(Z);
    arb_init(h); arb_init(w); arb_init(t); arb_init(K); arb_init(g); arb_init(e);
    arb_init(f);
    acb_get_real(N, nu);
    acb_get_real(Z, z);
    double zd = arf_get_d(arb_midref(Z), ARF_RND_DOWN);
    double nd = arf_get_d(arb_midref(N), ARF_RND_NEAR);
    int ok = 0;
    if (!arb_is_positive(Z) || !(zd > 2.0 * (double)prec + 64.0) ||
        !(zd > 4.0 * (nd * nd + 1.0))) goto done;
    arb_mul_2exp_si(h, Z, -1);                         /* z/2 */
    arb_sqr(w, h, prec);                               /* (z/2)^2 */
    /* t_0 = Gamma(1/2) (z/2)^(nu-1) / (pi Gamma(nu+1/2)) = (z/2)^(nu-1) / (sqrt(pi) Gamma(nu+1/2)) */
    arb_set_d(e, 0.5);
    arb_add(g, N, e, prec);
    arb_rgamma(g, g, prec);
    arb_sub_ui(f, N, 1, prec);
    arb_pow(t, h, f, prec);
    arb_mul(t, t, g, prec);
    arb_const_sqrt_pi(f, prec);
    arb_div(t, t, f, prec);
    if (modified) arb_neg(t, t);                       /* M_nu: t_0 carries (-1)^1 */
    arb_set(K, t);
    for (slong k = 0; k < 4 * prec + 1000; k++) {
        /* t_{k+1} = t_k (k + 1/2)(nu - 1/2 - k) / (z/2)^2, negated for M_nu */
        arb_set_d(e, (double)k + 0.5);
        arb_sub(f, N, e, prec);                        /* nu - 1/2 - k */
        arb_mul(t, t, f, prec);
        arb_mul(t, t, e, prec);
        arb_div(t, t, w, prec);
        if (modified) arb_neg(t, t);
        if (arb_is_zero(t)) { ok = 1; break; }         /* terminated: an exact sum */
        /* t is the first neglected term once it is negligible and l = k + 1
         * satisfies l >= nu - 1/2 */
        if ((double)(k + 1) >= nd - 0.5 + 1.0) {
            mag_t mt, mk;
            mag_init(mt); mag_init(mk);
            arb_get_mag(mt, t);
            arb_get_mag_lower(mk, K);
            mag_mul_2exp_si(mk, mk, -(prec + 16));
            int small = mag_cmp(mt, mk) <= 0;
            if (small) arb_add_error_mag(K, mt);
            mag_clear(mt); mag_clear(mk);
            if (small) { ok = 1; break; }
        }
        arb_add(K, K, t, prec);
    }
    if (ok) {
        if (modified) acb_hypgeom_bessel_i(res, nu, z, prec);
        else          acb_hypgeom_bessel_y(res, nu, z, prec);
        arb_add(acb_realref(res), acb_realref(res), K, prec);
        arb_zero(acb_imagref(res));
    }
done:
    if (!ok) acb_indeterminate(res);
    arb_clear(N); arb_clear(Z);
    arb_clear(h); arb_clear(w); arb_clear(t); arb_clear(K); arb_clear(g); arb_clear(e);
    arb_clear(f);
}

/* H_nu(w) for real nu and a large w in the closed right half-plane:
 * Y_nu(w) (arb) + the asymptotic series of K_nu with a rigorous remainder.
 * Rotating the Laplace integral K_nu(w) = 2 (w/2)^nu / (sqrt(pi)
 * Gamma(nu+1/2)) Int_0^inf e^(-w t) (1+t^2)^(nu-1/2) dt (DLMF 11.5.2) onto
 * the ray arg t = -arg(w)/2 keeps t^2 in Re >= 0, where the Taylor remainder
 * of (1+s)^(nu-1/2) after l > nu - 1/2 terms is at most the first omitted
 * term; integrating that bound along the ray gives
 *     |R_l| <= |t_l| / cos(arg(w)/2)^(2l+1),
 * t_l the first neglected term of the series (= the real-axis bound at
 * arg w = 0). Applies when |w| cos(arg(w)/2) is large against the precision
 * and the order; res is indeterminate otherwise. */
static void nb_struve_h_rhp_large(acb_t res, const acb_t nu, const acb_t w, slong prec) {
    if (!acb_is_real(nu) || !arb_is_nonnegative(acb_realref(w))) { acb_indeterminate(res); return; }
    arb_t N, e, f, m;
    acb_t h, wsq, t, K;
    mag_t mt, mk, mc;
    arb_init(N); arb_init(e); arb_init(f); arb_init(m);
    acb_init(h); acb_init(wsq); acb_init(t); acb_init(K);
    mag_init(mt); mag_init(mk); mag_init(mc);
    int ok = 0;
    acb_get_real(N, nu);
    double nd = arf_get_d(arb_midref(N), ARF_RND_NEAR);
    acb_abs(m, w, prec);
    double wa = arf_get_d(arb_midref(m), ARF_RND_DOWN) * (1.0 - 1e-9);
    double xr = arf_get_d(arb_midref(acb_realref(w)), ARF_RND_DOWN);
    double c2 = (wa > 0.0) ? sqrt(0.5 * (1.0 + fmax(0.0, xr) / (wa / (1.0 - 1e-9)))) * (1.0 - 1e-9) : 0.0;
    if (!(c2 > 0.7) || !(wa * c2 > 2.0 * (double)prec + 64.0) ||
        !(wa * c2 > 4.0 * (nd * nd + 1.0))) goto done;
    mag_set_d(mc, 1.0 / c2);                          /* >= 1/cos(arg(w)/2) */
    acb_mul_2exp_si(h, w, -1);                        /* w/2 */
    acb_sqr(wsq, h, prec);                            /* (w/2)^2 */
    /* t_0 = (w/2)^(nu-1) / (sqrt(pi) Gamma(nu+1/2)) */
    arb_set_d(e, 0.5);
    arb_add(f, N, e, prec);
    arb_rgamma(f, f, prec);
    arb_const_sqrt_pi(m, prec);
    arb_div(f, f, m, prec);
    arb_sub_ui(m, N, 1, prec);
    acb_set_arb(t, m);
    acb_pow(t, h, t, prec);                           /* principal: Re w >= 0 */
    acb_mul_arb(t, t, f, prec);
    acb_set(K, t);
    for (slong k = 0; k < 4 * prec + 1000; k++) {
        /* t_{k+1} = t_k (k + 1/2)(nu - 1/2 - k) / (w/2)^2 */
        arb_set_d(e, (double)k + 0.5);
        arb_sub(f, N, e, prec);
        arb_mul(f, f, e, prec);
        acb_mul_arb(t, t, f, prec);
        acb_div(t, t, wsq, prec);
        if (acb_is_zero(t)) { ok = 1; break; }        /* terminated: exact */
        slong l = k + 1;
        if ((double)l >= nd - 0.5 + 1.0) {
            acb_get_mag(mt, t);
            mag_t mp; mag_init(mp);
            mag_pow_ui(mp, mc, (ulong)(2 * l + 1));
            mag_mul(mt, mt, mp);
            mag_clear(mp);
            acb_get_mag_lower(mk, K);
            mag_mul_2exp_si(mk, mk, -(prec + 16));
            if (mag_cmp(mt, mk) <= 0) { acb_add_error_mag(K, mt); ok = 1; break; }
        }
        acb_add(K, K, t, prec);
    }
    if (ok) {
        acb_hypgeom_bessel_y(res, nu, w, prec);
        acb_add(res, res, K, prec);
    }
done:
    if (!ok) acb_indeterminate(res);
    arb_clear(N); arb_clear(e); arb_clear(f); arb_clear(m);
    acb_clear(h); acb_clear(wsq); acb_clear(t); acb_clear(K);
    mag_clear(mt); mag_clear(mk); mag_clear(mc);
}

/* res *= e^(s (nu+1) pi i / d) */
static void nb_struve_turn(acb_t res, const acb_t nu, int s, int d, slong prec) {
    acb_t p;
    acb_init(p);
    acb_add_si(p, nu, 1, prec);
    if (s < 0) acb_neg(p, p);
    if (d == 2) acb_mul_2exp_si(p, p, -1);
    acb_exp_pi_i(p, p, prec);
    acb_mul(res, res, p, prec);
    acb_clear(p);
}

/* The large-|z| route for every z: a real z > 0 takes nb_struve_real_large;
 * otherwise z is reflected into Re z >= 0 (H_nu(z e^(m pi i)) =
 * e^(m (nu+1) pi i) H_nu(z), DLMF 11.4.16, likewise L_nu; m = +1 on and above
 * the cut, -1 below), and L_nu(z) = e^(-(nu+1) pi i/2) H_nu(i z) (DLMF
 * 11.2.5, -pi < arg z <= pi/2) reduces L to H, reflected again if i z left the
 * half-plane. StruveH[0., 1.*^7 I] never returned and StruveH[0.3, -1.*^5]
 * took 0.69 s through the cancelling 1F2. */
static void nb_struve_large(acb_t res, const acb_t nu, const acb_t z, int modified, slong prec) {
    if (!acb_is_real(nu)) { acb_indeterminate(res); return; }
    if (acb_is_real(z) && arb_is_positive(acb_realref(z))) {
        nb_struve_real_large(res, nu, z, modified, prec);
        return;
    }
    acb_t w, F;
    acb_init(w); acb_init(F);
    acb_set(w, z);
    acb_one(F);
    int ok = 1;
    if (arb_is_negative(acb_realref(w))) {
        int s = arb_is_nonnegative(acb_imagref(w)) ? 1 : arb_is_negative(acb_imagref(w)) ? -1 : 0;
        if (s == 0) ok = 0;
        else { acb_neg(w, w); nb_struve_turn(F, nu, s, 1, prec); }
    } else if (!arb_is_nonnegative(acb_realref(w))) ok = 0;
    if (ok && modified) {
        if (acb_is_real(w) && arb_is_positive(acb_realref(w))) {
            nb_struve_real_large(res, nu, w, 1, prec);
        } else {
            nb_struve_turn(F, nu, -1, 2, prec);
            acb_mul_onei(w, w);                       /* i w */
            if (arb_is_negative(acb_realref(w))) {
                acb_neg(w, w);
                nb_struve_turn(F, nu, 1, 1, prec);
            } else if (!arb_is_nonnegative(acb_realref(w))) ok = 0;
            if (ok) nb_struve_h_rhp_large(res, nu, w, prec);
        }
    } else if (ok) {
        if (acb_is_real(w) && arb_is_positive(acb_realref(w)))
            nb_struve_real_large(res, nu, w, 0, prec);
        else
            nb_struve_h_rhp_large(res, nu, w, prec);
    }
    if (ok && acb_is_finite(res)) {
        acb_mul(res, res, F, prec);
        /* a real z < 0 at an integer order: a real value */
        if (acb_is_real(z) && arb_is_int(acb_realref(nu))) arb_zero(acb_imagref(res));
    } else {
        acb_indeterminate(res);
    }
    acb_clear(w); acb_clear(F);
}

static void nb_struve_h_large(acb_t res, const acb_t nu, const acb_t z, slong prec) {
    nb_struve_large(res, nu, z, 0, prec);
}
static void nb_struve_l_large(acb_t res, const acb_t nu, const acb_t z, slong prec) {
    nb_struve_large(res, nu, z, 1, prec);
}

/* The 1F2 ladder, with the cancellation allowance of the Struve series
 * itself: its terms peak near e^|z| while H_nu is of size
 * e^|Im z| (L_nu: e^|Re z|), so it loses ~1.44 (|z| - |Im z|) bits (L:
 * |z| - |Re z|), not 1.44 |z| -- which started StruveH[0, 10^4 I] at 14500
 * bits where ~64 do. It polls the TimeConstrained deadline between rungs
 * (the caller runs it abort-protected); *timed_out reports a passed deadline. */
static Expr* nb_struve_series_ladder(const Expr* nu, const Expr* z, int modified, bool* timed_out) {
    const Expr* args[2] = { nu, z };
    slong outb = pick_out_bits(args, 2);
    slong cancel = 0;
    {
        acb_t Z0; acb_init(Z0);
        if (expr_to_acb(z, Z0, 53)) {
            double zr = fabs(arf_get_d(arb_midref(acb_realref(Z0)), ARF_RND_NEAR));
            double zi = fabs(arf_get_d(arb_midref(acb_imagref(Z0)), ARF_RND_NEAR));
            double za = hypot(zr, zi);
            double loss = za - (modified ? zr : zi);
            if (za < 1e18 && loss > 0.0) cancel = (slong)(1.45 * loss) + 8;
        }
        acb_clear(Z0);
    }
    nb_fn2 f = modified ? nb_struve_l : nb_struve_h;
    acb_t NU, Z, R;
    acb_init(NU); acb_init(Z); acb_init(R);
    Expr* out = NULL;
    for (int attempt = 0; ; attempt++) {
        if (tc_deadline_passed()) { *timed_out = true; break; }
        slong wp = (outb + NB_GUARD + cancel) << attempt;
        if (!expr_to_acb(nu, NU, wp) || !expr_to_acb(z, Z, wp)) break;
        f(R, NU, Z, wp);
        if (nb_should_retry(R, outb, attempt)) continue;
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    acb_clear(NU); acb_clear(Z); acb_clear(R);
    return out;
}

/* Both Struve functions run abort-protected: the ladders call nothing but
 * arb, so TimeConstrained's asynchronous backstop must not unwind through them
 * (it leaked every ball they held -- 4.5 MB over 12 timeouts); the deadline is
 * polled between rungs and taken cooperatively here. */
static Expr* nb_struve_eval(const Expr* nu, const Expr* z, int modified) {
    bool timed_out = false;
    abort_protect_push();
    /* the asymptotic route first (no 1.44 |z|-bit start); it declines
     * (indeterminate -> NULL) outside its regime */
    Expr* v = nb_eval2(nu, z, modified ? nb_struve_l_large : nb_struve_h_large);
    if (!v && !tc_deadline_passed()) v = nb_struve_series_ladder(nu, z, modified, &timed_out);
    abort_protect_pop();
    if (timed_out || tc_deadline_passed()) {
        expr_free(v);
        tc_note_deadline();
        return NULL;
    }
    return v;
}

Expr* flint_num_struveh(const Expr* nu, const Expr* z) { return nb_struve_eval(nu, z, 0); }
Expr* flint_num_struvel(const Expr* nu, const Expr* z) { return nb_struve_eval(nu, z, 1); }

/* ------------------------------------------------------------------ */
/*  Anger J_nu(z) and Weber E_nu(z)                                    */
/* ------------------------------------------------------------------ */
/* DLMF 11.10.8-11 with the two series as regularized 1F2's (a = 1, so the
 * (1)_k / k! factor is 1 and the 1/Gamma pair is exactly 1F2~'s):
 *   S1 = 1F2~(1; 1 + nu/2, 1 - nu/2; -z^2/4)
 *   S2 = (z/2) 1F2~(1; 3/2 + nu/2, 3/2 - nu/2; -z^2/4)
 *   J_nu = cos(nu pi/2) S1 + sin(nu pi/2) S2,  E_nu = sin(nu pi/2) S1 - cos(nu pi/2) S2.
 * Entire in both nu and z, valid over the whole complex plane. */
static void nb_anger_weber(acb_t res, const acb_t nu, const acb_t z, int weber, slong prec) {
    acb_struct a[1], b[2];
    acb_t w, h, s1, s2, sn, cs, t;
    acb_init(&a[0]); acb_init(&b[0]); acb_init(&b[1]);
    acb_init(w); acb_init(h); acb_init(s1); acb_init(s2);
    acb_init(sn); acb_init(cs); acb_init(t);

    acb_one(&a[0]);
    acb_mul_2exp_si(h, nu, -1);            /* nu/2 */
    acb_mul(w, z, z, prec);
    acb_mul_2exp_si(w, w, -2);
    acb_neg(w, w);                         /* -z^2/4 */

    acb_one(t);
    acb_add(&b[0], t, h, prec);            /* 1 + nu/2 */
    acb_sub(&b[1], t, h, prec);            /* 1 - nu/2 */
    acb_hypgeom_pfq(s1, a, 1, b, 2, w, 1, prec);
    if (tc_deadline_passed()) { acb_indeterminate(res); goto out; }  /* see nb_aw_ladder */

    acb_set_d(t, 1.5);
    acb_add(&b[0], t, h, prec);            /* 3/2 + nu/2 */
    acb_sub(&b[1], t, h, prec);            /* 3/2 - nu/2 */
    acb_hypgeom_pfq(s2, a, 1, b, 2, w, 1, prec);
    acb_mul_2exp_si(t, z, -1);
    acb_mul(s2, s2, t, prec);              /* (z/2) 1F2~ */

    acb_sin_cos_pi(sn, cs, h, prec);
    if (!weber) {
        acb_mul(res, cs, s1, prec);
        acb_addmul(res, sn, s2, prec);
    } else {
        acb_mul(res, sn, s1, prec);
        acb_submul(res, cs, s2, prec);
    }
out:
    acb_clear(&a[0]); acb_clear(&b[0]); acb_clear(&b[1]);
    acb_clear(w); acb_clear(h); acb_clear(s1); acb_clear(s2);
    acb_clear(sn); acb_clear(cs); acb_clear(t);
}
/* The associated functions AngerJ[nu, mu, z] / WeberE[nu, mu, z] (see
 * sf_machine_angerkelvin.c for the series): with p = 1 + (mu - nu)/2,
 * q = 1 + (mu + nu)/2, w = -z^2/4 and the REGULARIZED 2F3 (so a non-positive
 * integer p or q needs no special case),
 *   S1 = Gamma(1+mu) Gamma(1/2) 2F3~((1+mu)/2, (2+mu)/2; 1/2, p, q; w)
 *   S2 = (z/2) Gamma(2+mu) Gamma(3/2) 2F3~((2+mu)/2, (3+mu)/2; 3/2, p+1/2, q+1/2; w)
 *   J_nu^mu = cos(nu pi/2) S1 + sin(nu pi/2) S2,  E_nu^mu = sin(nu pi/2) S1 - cos(nu pi/2) S2.
 * Gamma(1+mu) has poles at the negative integers mu: the ball is then not
 * finite and the call stays unevaluated. */
static void nb_anger_weber3(acb_t res, const acb_t nu, const acb_t mu, const acb_t z,
                            int weber, slong prec) {
    acb_struct a[2], b[3];
    acb_t w, h, s1, s2, sn, cs, t, g;
    for (int i = 0; i < 2; i++) acb_init(&a[i]);
    for (int i = 0; i < 3; i++) acb_init(&b[i]);
    acb_init(w); acb_init(h); acb_init(s1); acb_init(s2);
    acb_init(sn); acb_init(cs); acb_init(t); acb_init(g);

    acb_mul(w, z, z, prec);
    acb_mul_2exp_si(w, w, -2);
    acb_neg(w, w);                                   /* -z^2/4 */
    acb_sub(h, mu, nu, prec);
    acb_mul_2exp_si(h, h, -1);
    acb_add_ui(&b[1], h, 1, prec);                   /* p */
    acb_add(h, mu, nu, prec);
    acb_mul_2exp_si(h, h, -1);
    acb_add_ui(&b[2], h, 1, prec);                   /* q */

    acb_add_ui(t, mu, 1, prec);
    acb_mul_2exp_si(&a[0], t, -1);                   /* (1+mu)/2 */
    acb_add_ui(t, mu, 2, prec);
    acb_mul_2exp_si(&a[1], t, -1);                   /* (2+mu)/2 */
    acb_set_d(&b[0], 0.5);
    acb_hypgeom_pfq(s1, a, 2, b, 3, w, 1, prec);
    if (tc_deadline_passed()) { acb_indeterminate(res); goto out; }  /* see nb_aw_ladder */
    acb_add_ui(t, mu, 1, prec);
    acb_gamma(g, t, prec);                           /* Gamma(1+mu) */
    acb_mul(s1, s1, g, prec);
    arb_const_sqrt_pi(acb_realref(t), prec); arb_zero(acb_imagref(t));
    acb_mul(s1, s1, t, prec);                        /* * Gamma(1/2) */

    acb_set(&a[0], &a[1]);                           /* (2+mu)/2 */
    acb_add_ui(t, mu, 3, prec);
    acb_mul_2exp_si(&a[1], t, -1);                   /* (3+mu)/2 */
    acb_set_d(&b[0], 1.5);
    acb_set_d(t, 0.5);
    acb_add(&b[1], &b[1], t, prec);                  /* p + 1/2 */
    acb_add(&b[2], &b[2], t, prec);                  /* q + 1/2 */
    acb_hypgeom_pfq(s2, a, 2, b, 3, w, 1, prec);
    acb_add_ui(t, mu, 2, prec);
    acb_gamma(g, t, prec);                           /* Gamma(2+mu) */
    acb_mul(s2, s2, g, prec);
    arb_const_sqrt_pi(acb_realref(t), prec); arb_zero(acb_imagref(t));
    acb_mul_2exp_si(t, t, -1);                       /* Gamma(3/2) = sqrt(pi)/2 */
    acb_mul(s2, s2, t, prec);
    acb_mul_2exp_si(t, z, -1);
    acb_mul(s2, s2, t, prec);                        /* * z/2 */

    acb_mul_2exp_si(h, nu, -1);
    acb_sin_cos_pi(sn, cs, h, prec);
    if (!weber) { acb_mul(res, cs, s1, prec); acb_addmul(res, sn, s2, prec); }
    else        { acb_mul(res, sn, s1, prec); acb_submul(res, cs, s2, prec); }
out:
    for (int i = 0; i < 2; i++) acb_clear(&a[i]);
    for (int i = 0; i < 3; i++) acb_clear(&b[i]);
    acb_clear(w); acb_clear(h); acb_clear(s1); acb_clear(s2);
    acb_clear(sn); acb_clear(cs); acb_clear(t); acb_clear(g);
}

/* Large real z > 0, real nu (DLMF 11.10.4, 11.10.6 with the A_nu of 11.10.?
 * expanded by Watson's lemma -- u = sinh t turns A_nu(z) = (1/pi) Int_0^inf
 * e^{-nu t - z sinh t} dt into (1/pi) Int_0^inf e^{-zu} g(u) du, g(u) =
 * e^{-nu asinh u}/sqrt(1+u^2), whose Taylor coefficients times k! satisfy
 *   d_0 = 1, d_1 = -nu, d_{k+2} = -((k+1)^2 - nu^2) d_k,
 * so A_nu(z) ~ (1/pi) Sum_k d_k / z^(k+1), and A_{-nu} flips the odd terms:
 *   J_nu(z) = J_nu(z) + sin(nu pi) A_nu(z),
 *   E_nu(z) = -Y_nu(z) - cos(nu pi) A_nu(z) - A_{-nu}(z).
 * Checked against mpmath at 50 digits. The series route has to start at
 * ~1.45 z bits, so N[AngerJ[1/3, 10^6], 50] was a 1.4-million-bit 1F2 (a
 * TimeConstrained timeout inside it leaked); this route costs one J or Y. As
 * nb_struve_large: only where z is large against the precision and the order,
 * the first neglected term (past the terms' minimum) added as the error
 * radius; indeterminate elsewhere, and the caller falls to the series. */
static void nb_anger_weber_large(acb_t res, const acb_t nu, const acb_t z, int weber,
                                 slong prec) {
    if (!acb_is_real(nu) || !acb_is_real(z)) { acb_indeterminate(res); return; }
    arb_t N, Z, d0, d1, t, zp, Se, So, e, f;
    arb_init(N); arb_init(Z); arb_init(d0); arb_init(d1); arb_init(t); arb_init(zp);
    arb_init(Se); arb_init(So); arb_init(e); arb_init(f);
    acb_get_real(N, nu);
    acb_get_real(Z, z);
    double zd = arf_get_d(arb_midref(Z), ARF_RND_DOWN);
    double nd = arf_get_d(arb_midref(N), ARF_RND_NEAR);
    int ok = 0;
    if (!arb_is_positive(Z) || !(zd > 2.0 * (double)prec + 64.0) ||
        !(zd > 4.0 * (nd * nd + 1.0))) goto done;
    /* d_k / z^(k+1) for k = 0, 1, carried two at a time (the recurrence steps
     * by 2): d0 = d_k/z^(k+1), d1 = d_{k+1}/z^(k+2) */
    arb_inv(d0, Z, prec);                            /* 1/z     */
    arb_sqr(zp, Z, prec);                            /* z^2     */
    arb_div(d1, N, zp, prec);
    arb_neg(d1, d1);                                 /* -nu/z^2 */
    arb_set(Se, d0);
    arb_set(So, d1);
    for (slong k = 0; k < 4 * prec + 1000; k += 2) {
        /* d_{k+2}/z^(k+3) = -((k+1)^2 - nu^2) d_k/z^(k+1) / z^2, likewise k+3 */
        arb_sqr(t, N, prec);
        arb_set_si(e, (k + 1) * (k + 1));
        arb_sub(e, e, t, prec);
        arb_mul(d0, d0, e, prec); arb_div(d0, d0, zp, prec); arb_neg(d0, d0);
        arb_set_si(f, (k + 2) * (k + 2));
        arb_sub(f, f, t, prec);
        arb_mul(d1, d1, f, prec); arb_div(d1, d1, zp, prec); arb_neg(d1, d1);
        if (arb_is_zero(d0) && arb_is_zero(d1)) { ok = 1; break; }   /* terminated */
        if ((double)(k + 2) >= fabs(nd) + 1.0) {
            mag_t m0, m1, mk;
            mag_init(m0); mag_init(m1); mag_init(mk);
            arb_get_mag(m0, d0);
            arb_get_mag(m1, d1);
            mag_max(m0, m0, m1);
            arb_get_mag_lower(mk, Se);
            mag_mul_2exp_si(mk, mk, -(prec + 16));
            int small = mag_cmp(m0, mk) <= 0;
            if (small) {
                mag_mul_2exp_si(m0, m0, 1);          /* both parities' next terms */
                arb_add_error_mag(Se, m0);
                arb_add_error_mag(So, m0);
            }
            mag_clear(m0); mag_clear(m1); mag_clear(mk);
            if (small) { ok = 1; break; }
        }
        arb_add(Se, Se, d0, prec);
        arb_add(So, So, d1, prec);
    }
    if (ok) {
        arb_t Ap, Am, pi, s, c;
        arb_init(Ap); arb_init(Am); arb_init(pi); arb_init(s); arb_init(c);
        arb_const_pi(pi, prec);
        arb_add(Ap, Se, So, prec); arb_div(Ap, Ap, pi, prec);      /* A_nu  */
        arb_sub(Am, Se, So, prec); arb_div(Am, Am, pi, prec);      /* A_-nu */
        arb_sin_cos_pi(s, c, N, prec);
        if (!weber) {
            acb_hypgeom_bessel_j(res, nu, z, prec);
            arb_addmul(acb_realref(res), s, Ap, prec);
        } else {
            acb_hypgeom_bessel_y(res, nu, z, prec);
            acb_neg(res, res);
            arb_submul(acb_realref(res), c, Ap, prec);
            arb_sub(acb_realref(res), acb_realref(res), Am, prec);
        }
        arb_zero(acb_imagref(res));
        arb_clear(Ap); arb_clear(Am); arb_clear(pi); arb_clear(s); arb_clear(c);
    }
done:
    if (!ok) acb_indeterminate(res);
    arb_clear(N); arb_clear(Z); arb_clear(d0); arb_clear(d1); arb_clear(t); arb_clear(zp);
    arb_clear(Se); arb_clear(So); arb_clear(e); arb_clear(f);
}

/* A complex z away from the imaginary axis, |z| large: DLMF 11.10.4-6 with the
 * Laplace-type integral evaluated by arb's rigorous Gauss-Legendre integrator.
 * After the parity reflection to Re z > 0 (J_nu(-z) = J_{-nu}(z),
 * E_nu(-z) = -E_{-nu}(z)):
 *   J_nu(z) = J_nu(z) + (sin(nu pi)/pi) Int_0^inf e^{-nu t - z sinh t} dt,
 *   E_nu(z) = -Y_nu(z) - (1/pi) Int_0^inf (e^{nu t} + cos(nu pi) e^{-nu t}) e^{-z sinh t} dt.
 * The integrand is entire (no analytic-continuation checks needed), and past
 * T -- where e^{|nu| t - x sinh t} (x = Re z) has fallen 2^-(prec+20) -- the tail
 * is at most 2 e^{|nu| T - x sinh T} / (x cosh T - |nu|) (sinh t >= sinh T +
 * (t - T) cosh T), added to the ball. The power series needs ~1.45 (|z| -
 * |Im z|) bits of cancellation: N[AngerJ[1/3, 3 10^4 + 7 I], 30] was a
 * 43000-bit 1F2 taking 2.8 s (and that one uninterruptible call was the
 * TimeConstrained overrun); here it is two Bessel functions and one
 * integral, a few ms. */
typedef struct { acb_struct nu, z, cpi; int weber; } nb_aw_int_param;

static int nb_aw_integrand(acb_ptr res, const acb_t t, void* param, slong order, slong prec) {
    nb_aw_int_param* P = (nb_aw_int_param*)param;
    (void)order;                                   /* entire: holomorphic everywhere */
    acb_t s, u, e;
    acb_init(s); acb_init(u); acb_init(e);
    acb_sinh(s, t, prec);
    acb_mul(s, s, &P->z, prec);
    acb_neg(s, s);                                 /* -z sinh t */
    acb_mul(u, &P->nu, t, prec);                   /* nu t */
    acb_sub(e, s, u, prec);
    acb_exp(e, e, prec);                           /* e^{-nu t - z sinh t} */
    if (!P->weber) {
        acb_swap(res, e);
    } else {
        acb_mul(e, e, &P->cpi, prec);
        acb_add(u, s, u, prec);
        acb_exp(u, u, prec);                       /* e^{nu t - z sinh t} */
        acb_add(res, u, e, prec);
    }
    acb_clear(s); acb_clear(u); acb_clear(e);
    return 0;
}

static void nb_anger_weber_int(acb_t res, const acb_t nu0, const acb_t z0, int weber,
                               slong prec) {
    if (!acb_is_real(nu0)) { acb_indeterminate(res); return; }
    nb_aw_int_param P;
    acb_init(&P.nu); acb_init(&P.z); acb_init(&P.cpi);
    P.weber = weber;
    int flip = arf_sgn(arb_midref(acb_realref(z0))) < 0;
    if (flip) { acb_neg(&P.nu, nu0); acb_neg(&P.z, z0); }
    else      { acb_set(&P.nu, nu0); acb_set(&P.z, z0); }
    double x = arf_get_d(arb_midref(acb_realref(&P.z)), ARF_RND_DOWN);
    double an = fabs(arf_get_d(arb_midref(acb_realref(&P.nu)), ARF_RND_UP)) + 1e-300;
    acb_t I, a, b, sn, cs;
    arb_t bnd;
    acb_init(I); acb_init(a); acb_init(b); acb_init(sn); acb_init(cs);
    arb_init(bnd);
    int ok = 0;
    if (!(x > 0.0)) goto done;
    {
        /* T: past the peak (cosh t_p = |nu|/x), where |nu| t - x sinh t is
         * (prec + 20) ln 2 below its peak -- as aw_cutoff */
        double target = (double)(prec + 20) * 0.6931471805599453;
        double tp = an > x ? acosh(an / x) : 0.0;
        double g0 = an * tp - x * sinh(tp);
        double T = tp + 1.0;
        for (int i = 0; i < 60; i++) {
            double g = an * T - x * sinh(T) - (g0 - target), dg = an - x * cosh(T);
            if (!(dg < 0.0)) { T += 1.0; continue; }
            double Tn = T - g / dg;
            if (Tn <= tp) Tn = 0.5 * (T + tp);
            if (fabs(Tn - T) < 1e-6 * T) { T = Tn; break; }
            T = Tn;
        }
        if (!(T > 0.0) || T > 700.0 || !(x * cosh(T) > an)) goto done;
        acb_zero(a);
        acb_set_d(b, T);
        if (weber) { acb_cos_pi(&P.cpi, &P.nu, prec); }
        mag_t tol;
        mag_init(tol);
        mag_set_ui_2exp_si(tol, 1, -(prec + 10));
        int st = acb_calc_integrate(I, nb_aw_integrand, &P, a, b, prec, tol, NULL, prec);
        mag_clear(tol);
        if (st != ARB_CALC_SUCCESS || !acb_is_finite(I)) goto done;
        /* the tail, doubled for the weber pair of exponentials */
        {
            arb_t tt, u, v;
            arb_init(tt); arb_init(u); arb_init(v);
            arb_set_d(tt, T);
            arb_sinh_cosh(u, v, tt, 53);
            arb_get_abs_ubound_arf(arb_midref(bnd), acb_realref(&P.nu), 53);  /* |nu| */
            arb_set_arf(bnd, arb_midref(bnd));
            arb_mul(tt, tt, bnd, 53);                                       /* |nu| T */
            arb_set_d(u, x * sinh(T) * (1.0 - 1e-12));
            arb_sub(tt, tt, u, 53);
            arb_exp(tt, tt, 53);
            arb_set_d(v, x * cosh(T) * (1.0 - 1e-12));
            arb_sub(v, v, bnd, 53);
            arb_div(tt, tt, v, 53);
            arb_mul_2exp_si(tt, tt, weber ? 2 : 1);
            mag_t m; mag_init(m);
            arb_get_mag(m, tt);
            acb_add_error_mag(I, m);
            mag_clear(m);
            arb_clear(tt); arb_clear(u); arb_clear(v);
        }
        acb_const_pi(a, prec);
        acb_div(I, I, a, prec);                    /* (1/pi) Int */
        if (!weber) {
            acb_sin_pi(sn, &P.nu, prec);
            acb_hypgeom_bessel_j(res, &P.nu, &P.z, prec);
            acb_addmul(res, sn, I, prec);
        } else {
            acb_hypgeom_bessel_y(res, &P.nu, &P.z, prec);
            acb_add(res, res, I, prec);
            acb_neg(res, res);
            if (flip) acb_neg(res, res);           /* E_nu(z) = -E_{-nu}(-z) */
        }
        ok = acb_is_finite(res);
    }
done:
    if (!ok) acb_indeterminate(res);
    acb_clear(I); acb_clear(a); acb_clear(b); acb_clear(sn); acb_clear(cs);
    arb_clear(bnd);
    acb_clear(&P.nu); acb_clear(&P.z); acb_clear(&P.cpi);
}

/* The Anger-Weber ladder (two and three arguments), with a cancellation
 * allowance for the power series read off z (~1.45 |z| bits;
 * arb's 1F2 needs them even on the imaginary axis, where the terms keep one
 * sign: with (|z| - |Im z|) instead, N[AngerJ[1/3, 10^4 I], 30] came back
 * unevaluated), and:
 *  - a large real z tries nb_anger_weber_large first (two arguments), then,
 *    off the imaginary axis, where the series would need far more bits than
 *    the answer, nb_anger_weber_int;
 *  - every kernel call up to NB_AW_PROTECT_BITS of working precision runs
 *    abort-protected (abort_protect_push/pop, the Permanent pattern):
 *    TimeConstrained's asynchronous backstop otherwise unwinds out of a long
 *    acb_hypgeom_pfq at a FLINT allocation safepoint and leaks everything the
 *    call holds (the review measured 4.5 MB over 12 timeouts). The deadline
 *    is polled at every rung and between the two hypergeometric calls of a
 *    rung; once it has passed the balls are freed, tc_note_deadline()
 *    records the timeout and the call returns NULL -- the overrun is bounded
 *    by one hypergeometric call, ~0.15 s at the cap. Above the cap one call
 *    can take minutes (N[AngerJ[1/3, 10^6 I], 30] is a 1.45-million-bit
 *    1F2), and an uninterruptible minute is worse than the leak of one
 *    unwound call, so such a call stays interruptible as before.
 * It never runs evaluator code, as abort protection requires. */
#define NB_AW_PROTECT_BITS 16384
#define NB_AW_PROTECT(wp, CALL) do {                                            \
        int prot_ = (wp) <= NB_AW_PROTECT_BITS;                                \
        if (prot_) abort_protect_push();                                       \
        CALL;                                                                  \
        if (prot_) abort_protect_pop();                                        \
    } while (0)
static Expr* nb_aw_ladder(const Expr* nu, const Expr* mu, const Expr* z, int weber) {
    const Expr* args[3] = { nu, mu ? mu : z, z };
    slong outb = pick_out_bits(args, 3);
    Expr* out = NULL;
    acb_t NU, MU, Z, R;
    acb_init(NU); acb_init(MU); acb_init(Z); acb_init(R);
    slong cancel = 0;
    if (expr_to_acb(z, Z, 53)) {
        double zr = arf_get_d(arb_midref(acb_realref(Z)), ARF_RND_UP);
        double zi = arf_get_d(arb_midref(acb_imagref(Z)), ARF_RND_UP);
        double za = hypot(zr, zi);
        if (za > 0.0 && za < 1e18) cancel = (slong)(1.45 * za) + 8;
        if (!mu && zi == 0.0 && zr > 0.0 && za < 1e18) {
            /* the large-z route: one rung suffices or it declines (indeterminate) */
            slong wp = outb + NB_GUARD;
            if (expr_to_acb(nu, NU, wp) && expr_to_acb(z, Z, wp)) {
                NB_AW_PROTECT(wp, nb_anger_weber_large(R, NU, Z, weber, wp));
                if (acb_is_finite(R)) {
                    slong bits = nb_emit_bits(R, outb);
                    if (bits > 0) out = acb_to_expr(R, bits);
                }
            }
        }
    }
    /* the integral route, where the series would need far more bits than
     * the answer and the rays of the integral do not turn too often */
    if (!out && !mu && cancel > 2 * outb + 64 && expr_to_acb(z, Z, 53)) {
        double zr = fabs(arf_get_d(arb_midref(acb_realref(Z)), ARF_RND_NEAR));
        double zi = fabs(arf_get_d(arb_midref(acb_imagref(Z)), ARF_RND_NEAR));
        for (int attempt = 0; zr * 8.0 >= zi && attempt < 4 && !out; attempt++) {
            if (tc_deadline_passed()) { tc_note_deadline(); goto finish; }
            slong wp = (outb + NB_GUARD) << attempt;
            if (!expr_to_acb(nu, NU, wp) || !expr_to_acb(z, Z, wp)) break;
            NB_AW_PROTECT(wp, nb_anger_weber_int(R, NU, Z, weber, wp));
            if (!acb_is_finite(R)) break;
            if (nb_should_retry(R, outb, attempt) && attempt < 3) continue;
            slong bits = nb_emit_bits(R, outb);
            if (bits > 0) out = acb_to_expr(R, bits);
        }
    }
    for (int attempt = 0; !out; attempt++) {
        if (tc_deadline_passed()) { tc_note_deadline(); break; }
        slong wp = (outb + NB_GUARD + cancel) << attempt;
        if (!expr_to_acb(nu, NU, wp) || !expr_to_acb(z, Z, wp)) break;
        if (mu && !expr_to_acb(mu, MU, wp)) break;
        if (mu) NB_AW_PROTECT(wp, nb_anger_weber3(R, NU, MU, Z, weber, wp));
        else    NB_AW_PROTECT(wp, nb_anger_weber(R, NU, Z, weber, wp));
        if (tc_deadline_passed()) { tc_note_deadline(); break; }
        if (nb_should_retry(R, outb, attempt)) continue;
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
finish:
    acb_clear(NU); acb_clear(MU); acb_clear(Z); acb_clear(R);
    return out;
}

Expr* flint_num_anger_weber(const Expr* nu, const Expr* z, int weber) {
    return nb_aw_ladder(nu, NULL, z, weber);
}

Expr* flint_num_anger_weber3(const Expr* nu, const Expr* mu, const Expr* z, int weber) {
    return nb_aw_ladder(nu, mu, z, weber);
}

/* ------------------------------------------------------------------ */
/*  Kelvin functions ber, bei, ker, kei                                */
/* ------------------------------------------------------------------ */
/* ber/bei, from the defining series continued analytically in z (the only cut
 * is the (z/2)^nu prefactor's, along the negative real axis):
 *   ber_nu + i bei_nu "=" (z/2)^nu e^(3 nu pi i/4) 0F1~(; nu+1; i z^2/4),
 * so with P = e^(3 nu pi i/4) 0F1~(; nu+1; i z^2/4), Q = e^(-3 nu pi i/4)
 * 0F1~(; nu+1; -i z^2/4):
 *   ber_nu(z) = (z/2)^nu (P + Q)/2,  bei_nu(z) = (z/2)^nu (P - Q)/(2i).
 * ker/kei, from DLMF 10.61.2 continued with the same cut:
 *   A = e^(-nu pi i/2) K_nu(z e^(pi i/4)),  B = e^(nu pi i/2) K_nu(z e^(-pi i/4)),
 *   ker_nu(z) = (A + B)/2,  kei_nu(z) = (A - B)/(2i),
 * where a rotated argument that crosses K's cut (arg z > 3 pi/4 for A, < -3 pi/4
 * for B) is brought back by DLMF 10.34.2 with m = +-1:
 *   K_nu(w e^(+-pi i)) = e^(-+nu pi i) K_nu(w) -+ pi i I_nu(w).
 * A real order with z > 0 (or ber/bei at an integer order and real z) is real
 * by symmetry, so the imaginary part -- a tight ball about zero -- is set to 0. */
static int nb_is_real(const acb_t x) { return arb_is_zero(acb_imagref(x)); }

static void nb_kelvin(acb_t res, const acb_t nu, const acb_t z, int which, slong prec) {
    acb_t P, Q, t, e, u;
    acb_init(P); acb_init(Q); acb_init(t); acb_init(e); acb_init(u);
    if (which <= 1) {
        acb_t a, w;
        acb_init(a); acb_init(w);
        acb_add_ui(a, nu, 1, prec);                        /* nu + 1 */
        acb_mul(w, z, z, prec);
        acb_mul_2exp_si(w, w, -2);                         /* z^2/4 */
        acb_mul_onei(t, w);                                /* i z^2/4 */
        acb_hypgeom_0f1(P, a, t, 1, prec);
        acb_div_onei(t, w);                                /* -i z^2/4 */
        acb_hypgeom_0f1(Q, a, t, 1, prec);
        acb_mul_2exp_si(t, nu, -2);
        acb_mul_ui(t, t, 3, prec);                         /* 3 nu/4 */
        acb_exp_pi_i(e, t, prec);
        acb_mul(P, P, e, prec);
        acb_neg(t, t);
        acb_exp_pi_i(e, t, prec);
        acb_mul(Q, Q, e, prec);
        if (which == 0) acb_add(res, P, Q, prec);
        else { acb_sub(res, P, Q, prec); acb_div_onei(res, res); }
        acb_mul_2exp_si(res, res, -1);
        acb_mul_2exp_si(t, z, -1);
        acb_pow(t, t, nu, prec);                           /* (z/2)^nu, principal */
        acb_mul(res, res, t, prec);
        acb_clear(a); acb_clear(w);
    } else {
        /* The wrap test and the rotation are EXACT. On the rays arg z = +-3 pi/4
         * the rotated argument lands on K's cut; multiplying by the ball
         * e^(i pi/4) gave it an imaginary part straddling 0, so arb answered
         * for the wrong side or not at all (KelvinKer[0., -1.+1. I] lost its
         * imaginary part -2.89914, KelvinKei[0., -0.001+0.001 I] had the
         * wrong sign, KelvinKer[1., -1.+1. I] stayed unevaluated). Now the
         * rays themselves take the wrapped rotation, and
         *   z e^(+-i pi/4)   = ((zr -+ (-zi)) ... ) / sqrt 2,
         * written as sums and differences of the exact parts of z times the
         * real ball 1/sqrt 2, puts u EXACTLY on the positive real axis there
         * (its imaginary part is zr + zi or zi - zr, an exact 0). */
        arf_t zr, zi, nzr;
        arf_init(zr); arf_init(zi); arf_init(nzr);
        arf_set(zr, arb_midref(acb_realref(z)));
        arf_set(zi, arb_midref(acb_imagref(z)));
        int zr_neg = arf_sgn(zr) < 0, zi_sgn = arf_sgn(zi);
        arf_neg(nzr, zr);                                  /* -zr, exact */
        arb_t rs, a1, a2, X, Y;
        arb_init(rs); arb_init(a1); arb_init(a2); arb_init(X); arb_init(Y);
        acb_get_real(X, z);
        acb_get_imag(Y, z);
        arb_set_ui(rs, 2);
        arb_rsqrt(rs, rs, prec);                           /* 1/sqrt 2 */
        for (int side = 0; side < 2; side++) {
            /* side 0: A (rotation +pi/4, phase e^(-nu pi i/2)); side 1: B.
             * A wraps for 3 pi/4 <= arg z <= pi (zi >= 0, zi <= -zr), B for
             * -pi < arg z <= -3 pi/4 (zi < 0, zi >= zr). */
            acb_ptr out = side == 0 ? P : Q;
            int wrap = side == 0 ? (zr_neg && zi_sgn >= 0 && arf_cmp(zi, nzr) <= 0)
                                 : (zr_neg && zi_sgn < 0 && arf_cmp(zi, zr) >= 0);
            /* (X + iY) e^(i theta) sqrt 2 for theta = pi/4, -3 pi/4 (side 0),
             * -pi/4, 3 pi/4 (side 1): */
            if (side == 0 && !wrap)     { arb_sub(a1, X, Y, prec); arb_add(a2, X, Y, prec); }
            else if (side == 0)         { arb_sub(a1, Y, X, prec); arb_add(a2, X, Y, prec); arb_neg(a2, a2); }
            else if (!wrap)             { arb_add(a1, X, Y, prec); arb_sub(a2, Y, X, prec); }
            else                        { arb_add(a1, X, Y, prec); arb_neg(a1, a1); arb_sub(a2, X, Y, prec); }
            arb_mul(acb_realref(u), a1, rs, prec);
            arb_mul(acb_imagref(u), a2, rs, prec);        /* rotated argument */
            acb_hypgeom_bessel_k(out, nu, u, prec);
            if (wrap) {
                acb_t Iv;
                acb_init(Iv);
                acb_neg(t, nu);
                if (side == 1) acb_neg(t, t);              /* e^(-+nu pi i) */
                acb_exp_pi_i(e, t, prec);
                acb_mul(out, out, e, prec);
                acb_hypgeom_bessel_i(Iv, nu, u, prec);
                acb_const_pi(t, prec);
                acb_mul(Iv, Iv, t, prec);
                acb_mul_onei(Iv, Iv);                        /* pi i I_nu */
                if (side == 0) acb_sub(out, out, Iv, prec);
                else           acb_add(out, out, Iv, prec);
                acb_clear(Iv);
            }
            acb_mul_2exp_si(t, nu, -1);
            if (side == 0) acb_neg(t, t);                  /* -+ nu/2 */
            acb_exp_pi_i(e, t, prec);
            acb_mul(out, out, e, prec);
        }
        arf_clear(zr); arf_clear(zi); arf_clear(nzr);
        arb_clear(rs); arb_clear(a1); arb_clear(a2); arb_clear(X); arb_clear(Y);
        if (which == 2) acb_add(res, P, Q, prec);
        else { acb_sub(res, P, Q, prec); acb_div_onei(res, res); }
        acb_mul_2exp_si(res, res, -1);
    }
    if (nb_is_real(nu) && nb_is_real(z) && acb_is_finite(res)) {
        int zpos = arb_is_positive(acb_realref(z));
        int nint = acb_is_int(nu);
        if (zpos || (which <= 1 && nint)) arb_zero(acb_imagref(res));
    }
    acb_clear(P); acb_clear(Q); acb_clear(t); acb_clear(e); acb_clear(u);
}
static void nb_kelvin_ber(acb_t r, const acb_t nu, const acb_t z, slong p) { nb_kelvin(r, nu, z, 0, p); }
static void nb_kelvin_bei(acb_t r, const acb_t nu, const acb_t z, slong p) { nb_kelvin(r, nu, z, 1, p); }
static void nb_kelvin_ker(acb_t r, const acb_t nu, const acb_t z, slong p) { nb_kelvin(r, nu, z, 2, p); }
static void nb_kelvin_kei(acb_t r, const acb_t nu, const acb_t z, slong p) { nb_kelvin(r, nu, z, 3, p); }
Expr* flint_num_kelvin(const Expr* nu, const Expr* z, int which) {
    static const nb_fn2 F[4] = { nb_kelvin_ber, nb_kelvin_bei, nb_kelvin_ker, nb_kelvin_kei };
    if (which < 0 || which > 3) return NULL;
    return nb_eval2(nu, z, F[which]);
}

/* ------------------------------------------------------------------ */
/*  Meijer G-function                                                  */
/* ------------------------------------------------------------------ */
/* FLINT/arb has no Meijer G kernel; it is assembled from Slater's theorem
 * (see src/special_functions/sf_machine_meijerg.h for the formulas):
 *
 *   G = sum_{h<=m} C_h w^{b_h} pFq~(1+b_h-a; 1+b_h-b_{!=h}; (-1)^{p-m-n} w),
 *   C_h = prod_{j<=m,j!=h} pi/sin(pi(b_j-b_h)) prod_{j<=n} Gamma(1+b_h-a_j)
 *                                              / prod_{j>n} Gamma(a_j-b_h),
 *
 * with w = exp(log z / r), the REGULARIZED pFq (acb's `regularized = 1`, so a
 * non-positive-integer lower parameter needs no special case), and the dual
 * G^{n,m}_{q,p}(1-b; 1-a; 1/w) for p > q or p == q, |w| > 1.
 *
 * The log case -- two of b_1..b_m an integer apart, where the pi/sin factors
 * have poles that cancel between terms -- is evaluated by perturbation (the
 * technique mpmath's hypercomb uses): b_j += (j+1) eps with eps = 2^-E,
 * E = target + MG_EPS_GUARD, at a working precision raised by (m-1) E so the
 * cancellation of the O(eps^-(m-1)) poles is absorbed. The perturbation error
 * is O(eps), below the target by construction.
 *
 * The working precision climbs until arb certifies `outb` relative bits (the
 * nb_* ladder rules), with a step sized from the measured shortfall rather than
 * blind doubling, since the dominant loss -- cancellation between Slater terms
 * that grow like exp(c |w|^(1/(q-p))) while G decays -- is predictable from it. */

#define MG_EPS_GUARD 24
#define MG_MAX_ATTEMPTS 16
/* log 0.8 < log |w| < log 1.25: the annulus where mg_ode replaces Slater's sums
 * for p == q >= 3 (outside it they converge at least like 0.8^n). */
#define MG_ODE_LOG_INNER (-0.22314355131420976)
#define MG_ODE_LOG_OUTER ( 0.22314355131420976)

/* The inputs, either as Exprs (the MPFR / exact-via-N path) or as doubles (the
 * machine fallback); reloaded at each working precision because a Rational is
 * rounded at the precision it is loaded at. */
typedef struct {
    size_t n, p, m, q;
    const Expr* const* a;  const Expr* const* b;  const Expr* z;  const Expr* r;
    const double *ar, *ai, *br, *bi; double r_d, zr, zi;
    /* mg_ode's sub-evaluations: the same parameters with b_1 += shb and
     * a_1 -= sha, at the exact point w = owr + i owi (r = 1) */
    int ovr; double owr, owi; long shb, sha;
    int ocut;      /* -1: a w0 on the negative axis is the limit from below */
    int dualx;     /* ... of the dual G^{n,m}_{q,p}(1 - b; 1 - a | 1/w) */
} MgSrc;

static int mg_ode(const MgSrc* s, acb_srcptr A, acb_srcptr B, const acb_t logw,
                  slong wp, acb_t res);

static int mg_load(const MgSrc* s, acb_ptr A, acb_ptr B, acb_t logw, slong wp) {
    acb_t z, r;
    acb_init(z); acb_init(r);
    int ok = 1;
    if (s->a) {
        for (size_t j = 0; j < s->p && ok; j++) ok = expr_to_acb(s->a[j], A + j, wp);
        for (size_t j = 0; j < s->q && ok; j++) ok = expr_to_acb(s->b[j], B + j, wp);
        if (ok) ok = expr_to_acb(s->z, z, wp);
        if (ok) { if (s->r) ok = expr_to_acb(s->r, r, wp); else acb_one(r); }
    } else {
        for (size_t j = 0; j < s->p; j++)
            acb_set_d_d(A + j, s->ar[j], s->ai ? s->ai[j] : 0.0);
        for (size_t j = 0; j < s->q; j++)
            acb_set_d_d(B + j, s->br[j], s->bi ? s->bi[j] : 0.0);
        acb_set_d_d(z, s->zr, s->zi == 0.0 ? 0.0 : s->zi);
        acb_set_d(r, s->r_d);
    }
    if (ok && s->dualx) {                   /* (n, m) are swapped by the caller */
        acb_t u; acb_init(u);
        for (size_t j = 0; j < s->p; j++) {
            acb_swap(u, A + j);
            acb_neg(A + j, B + j); acb_add_ui(A + j, A + j, 1, wp);
            acb_neg(B + j, u);     acb_add_ui(B + j, B + j, 1, wp);
        }
        acb_clear(u);
    }
    if (ok && s->ovr) {
        acb_set_d_d(z, s->owr, s->owi);
        acb_one(r);
        if (s->q) acb_add_si(B, B, s->shb, wp);
        if (s->p) acb_sub_si(A, A, s->sha, wp);
    }
    if (ok && (acb_is_zero(z) || acb_contains_zero(r))) ok = 0;
    if (ok) {
        acb_log(logw, z, wp);      /* principal: arg(-x) = +pi for exact real z < 0 */
        if (s->ovr && s->ocut < 0 && s->owi == 0.0 && s->owr < 0.0) acb_conj(logw, logw);
        acb_div(logw, logw, r, wp);
    }
    acb_clear(z); acb_clear(r);
    return ok;
}

/* The regularized pFq of one Slater term, dispatched to arb's specialised
 * kernels where they exist (0F1, 1F1 and 2F1 carry asymptotic expansions and
 * analytic continuation that the generic summation does not). */
static void mg_pfq_reg(acb_t res, acb_srcptr u, slong pu, acb_srcptr l, slong ql,
                       const acb_t x, slong wp) {
    if (pu == 0 && ql == 0) { acb_exp(res, x, wp); return; }
    if (pu == 1 && ql == 0) {               /* (1 - x)^(-u) */
        acb_t t, e; acb_init(t); acb_init(e);
        acb_sub_si(t, x, 1, wp); acb_neg(t, t);
        acb_neg(e, u);
        acb_pow(res, t, e, wp);
        acb_clear(t); acb_clear(e);
        return;
    }
    if (pu == 0 && ql == 1) { acb_hypgeom_0f1(res, l, x, 1, wp); return; }
    if (pu == 1 && ql == 1) { acb_hypgeom_m(res, u, l, x, 1, wp); return; }
    if (pu == 2 && ql == 1) {
        acb_hypgeom_2f1(res, u, u + 1, l, x, ACB_HYPGEOM_2F1_REGULARIZED, wp);
        return;
    }
    acb_hypgeom_pfq(res, u, pu, l, ql, x, 1, wp);
}

/* One Slater sum for G^{m,n}_{p,q}(A; B; w) at log w, working precision wp. */
static void mg_slater(acb_t res, acb_srcptr A, size_t n, size_t p,
                      acb_srcptr B, size_t m, size_t q, const acb_t logw, slong wp) {
    acb_zero(res);
    if (m == 0) return;
    acb_ptr u = _acb_vec_init((slong)(p ? p : 1));
    acb_ptr l = _acb_vec_init((slong)(q ? q : 1));
    acb_t C, t, x, pi, w, sing;
    acb_init(C); acb_init(t); acb_init(x); acb_init(pi); acb_init(w); acb_init(sing);
    acb_const_pi(pi, wp);
    acb_exp(w, logw, wp);
    if (((long)p - (long)m - (long)n) % 2 != 0) acb_neg(x, w); else acb_set(x, w);
    for (size_t h = 0; h < m; h++) {
        acb_one(C);
        for (size_t j = 0; j < m; j++) {
            if (j == h) continue;
            acb_sub(t, B + j, B + h, wp);
            acb_sin_pi(t, t, wp);
            acb_div(C, C, t, wp);
            acb_mul(C, C, pi, wp);
        }
        for (size_t j = 0; j < p; j++) {
            acb_sub(t, B + h, A + j, wp);
            if (j < n) { acb_add_si(t, t, 1, wp); acb_gamma(t, t, wp); }
            else       { acb_neg(t, t); acb_rgamma(t, t, wp); }
            acb_mul(C, C, t, wp);
        }
        for (size_t k = 0; k < p; k++) {
            acb_sub(u + k, B + h, A + k, wp);
            acb_add_si(u + k, u + k, 1, wp);
        }
        size_t nl = 0;
        for (size_t j = 0; j < q; j++) {
            if (j == h) continue;
            acb_sub(l + nl, B + h, B + j, wp);
            acb_add_si(l + nl, l + nl, 1, wp);
            nl++;
        }
        mg_pfq_reg(t, u, (slong)p, l, (slong)nl, x, wp);
        if (!acb_is_finite(t) && p == 2 && nl == 1 && arb_contains_si(acb_realref(x), 1) && arb_contains_zero(acb_imagref(x))) {
            /* x = 1 for a 2F1 term (|w| = 1, p == q == 2): with Re(c-a-b) < 0
             * every term diverges like (1-x)^(c-a-b), but c-a-b = sum a - sum b
             * - 1 is the SAME for every term, so the divergent parts cancel when
             * G is finite there and G(1) is the sum of the regular parts,
             *   2F1~(a,b;c;1-) -> Gamma(c-a-b) / (Gamma(c-a) Gamma(c-b)).
             * The singular coefficients Gamma(a+b-c)/(Gamma(a)Gamma(b)) are
             * summed alongside (into `sing`) and checked to cancel. */
            acb_t s1, s2;
            acb_init(s1); acb_init(s2);
            acb_sub(s1, l, u, wp); acb_sub(s1, s1, u + 1, wp);      /* c-a-b */
            acb_gamma(t, s1, wp);
            acb_sub(s2, l, u, wp); acb_rgamma(s2, s2, wp); acb_mul(t, t, s2, wp);
            acb_sub(s2, l, u + 1, wp); acb_rgamma(s2, s2, wp); acb_mul(t, t, s2, wp);
            acb_neg(s1, s1); acb_gamma(s1, s1, wp);                  /* G(a+b-c) */
            acb_rgamma(s2, u, wp); acb_mul(s1, s1, s2, wp);
            acb_rgamma(s2, u + 1, wp); acb_mul(s1, s1, s2, wp);
            acb_mul(s1, s1, C, wp);
            acb_mul(s2, B + h, logw, wp); acb_exp(s2, s2, wp);
            acb_mul(s1, s1, s2, wp);
            acb_add(sing, sing, s1, wp);
            acb_clear(s1); acb_clear(s2);
        }
        acb_mul(C, C, t, wp);
        acb_mul(t, B + h, logw, wp);
        acb_exp(t, t, wp);
        acb_mul(C, C, t, wp);
        acb_add(res, res, C, wp);
    }
    /* The x = 1 regular-part route is only right when the divergent parts
     * cancel: a sum of singular coefficients that is not (within its own
     * error ball) zero is a genuine singularity of G. */
    if (!acb_is_zero(sing)) {
        arb_t ms, mr; arb_init(ms); arb_init(mr);
        acb_abs(ms, sing, 64); acb_abs(mr, res, 64);
        if (!acb_contains_zero(sing) &&
            !(arf_cmpabs_2exp_si(arb_midref(ms), arf_abs_bound_lt_2exp_si(arb_midref(mr)) - wp / 2) < 0))
            acb_indeterminate(res);
        arb_clear(ms); arb_clear(mr);
    }
    acb_clear(C); acb_clear(t); acb_clear(x); acb_clear(pi); acb_clear(w); acb_clear(sing);
    _acb_vec_clear(u, (slong)(p ? p : 1));
    _acb_vec_clear(l, (slong)(q ? q : 1));
}

/* One Slater expansion of G (dual = 0: the sum in w, 1: the sum in 1/w)
 * at working precision wp, with the log-case perturbation eps = 2^-E; *logc
 * is set when the perturbation applies.  A and B are the loaded parameters
 * and logw = log w; none is modified. */
static void mg_eval_expansion(const MgSrc* s, acb_srcptr A, acb_srcptr B,
                              const acb_t logw_in, int dual, slong wp, slong E,
                              acb_t res, int* logc) {
    size_t p = s->p, q = s->q, mx = (p > q ? p : q) + 1;
    acb_ptr A2 = _acb_vec_init((slong)mx), B2 = _acb_vec_init((slong)mx);
    acb_t logw, t, eps;
    acb_init(logw); acb_init(t); acb_init(eps);
    acb_set(logw, logw_in);
    *logc = 0;
    size_t n2, p2, m2, q2;
    if (!dual) {
        n2 = s->n; p2 = p; m2 = s->m; q2 = q;
        for (size_t j = 0; j < p; j++) acb_set(A2 + j, A + j);
        for (size_t j = 0; j < q; j++) acb_set(B2 + j, B + j);
    } else {
        n2 = s->m; p2 = q; m2 = s->n; q2 = p;
        for (size_t j = 0; j < q; j++) { acb_neg(A2 + j, B + j); acb_add_si(A2 + j, A2 + j, 1, wp); }
        for (size_t j = 0; j < p; j++) { acb_neg(B2 + j, A + j); acb_add_si(B2 + j, B2 + j, 1, wp); }
        acb_neg(logw, logw);
    }
    /* Log case: integer-differing b's among the first m2. */
    for (size_t h = 0; h < m2 && !*logc; h++)
        for (size_t j = h + 1; j < m2 && !*logc; j++) {
            acb_sub(t, B2 + j, B2 + h, wp);
            if (acb_contains_int(t)) *logc = 1;
        }
    slong wpe = wp;
    if (*logc) {
        /* (m2 - 1) E absorbs the cancelling eps^-(m2-1) poles of the pi/sin
         * factors; a further 2 E covers a lower parameter 1 + b_h - b_j that was
         * an exact non-positive integer and is now eps away from one (the
         * regularized pFq is continuous there, but arb evaluates it as
         * pFq / Gamma(l) with ~E bits cancelling). */
        wpe = wp + (slong)(m2 + 1) * E;
        acb_one(eps); acb_mul_2exp_si(eps, eps, -E);
        for (size_t j = 0; j < m2; j++) {
            acb_mul_si(t, eps, (slong)(j + 1), wpe);
            acb_add(B2 + j, B2 + j, t, wpe);
        }
    }
    mg_slater(res, A2, n2, p2, B2, m2, q2, logw, wpe);
    acb_clear(logw); acb_clear(t); acb_clear(eps);
    _acb_vec_clear(A2, (slong)mx); _acb_vec_clear(B2, (slong)mx);
}

/* One evaluation at working precision wp, with the log-case perturbation
 * eps = 2^-E (E ignored when there is no log case). *logc reports whether the
 * log case applies. Returns 0 when the inputs do not load or no expansion
 * applies.
 *
 * p == q with delta = m + n - p <= 0 on the unit circle.  The inner Slater
 * sum (in w) and the outer one (in 1/w) are then two different functions
 * (G^{0,1}_{1,1}(w | 1; 0) is 0 inside and 1 outside), and the
 * Mellin-Barnes integral that defines G converges on |w| = 1 only at w = 1
 * and only for delta = 0: its integrand is then O(|t|^-Re(sum a - sum b)) on
 * the vertical line, absolutely convergent for Re(sum a - sum b) > 1 (G is
 * continuous at 1, the two radial limits agree) and, at sum a - sum b = 1,
 * convergent as a principal value to the MEAN of the two radial limits --
 * the inverse Mellin transform at a jump (int_0^Inf Sin[x] Cos[x]/x =
 * (Pi/2) G^{0,1}_{1,1}(1 | 1; 0) = Pi/4).  So for delta = 0 at w = 1 the
 * value is the mean of the two expansions (each summed at x = 1, which
 * fails -- and declines -- where a radial limit is infinite), and anywhere
 * else on the circle with delta <= 0 G is not defined by its integral and
 * the evaluation declines; reading the inner sum there was a value of one
 * side only.  (delta < 0 at w = 1 keeps the inner limit, the convention the
 * symbolic reduction mg_unit_ok also uses.) */
static int mg_eval_at(const MgSrc* s, slong wp, slong E, acb_t res, int* logc) {
    size_t p = s->p, q = s->q, mx = (p > q ? p : q) + 1;
    acb_ptr A = _acb_vec_init((slong)mx), B = _acb_vec_init((slong)mx);
    acb_t logw;
    acb_init(logw);
    int ok = 0;
    *logc = 0;
    if (!mg_load(s, A, B, logw, wp)) goto out;
    if (p == q && !arb_is_negative(acb_realref(logw)) && !arb_is_positive(acb_realref(logw))) {
        long delta = (long)s->m + (long)s->n - (long)p;
        int at_one = acb_is_zero(logw);
        if (delta <= 0 && !at_one) goto out;             /* not defined there */
        if (delta == 0) {
            acb_t r2; acb_init(r2);
            int l1 = 0, l2 = 0;
            mg_eval_expansion(s, A, B, logw, 0, wp, E, res, &l1);
            mg_eval_expansion(s, A, B, logw, 1, wp, E, r2, &l2);
            *logc = l1 || l2;
            acb_add(res, res, r2, wp);
            acb_mul_2exp_si(res, res, -1);
            acb_clear(r2);
            ok = acb_is_finite(res);
            goto out;
        }
    }
    /* p == q >= 3 near |w| = 1: neither Slater sum converges usefully (both are
     * pF(p-1) series in w or 1/w, divergent past the circle and arbitrarily slow
     * on it), so the G-equation is continued across it (mg_ode). p == q == 2
     * keeps its 2F1 terms, which arb continues itself. */
    if (p == q && p >= 3) {
        double lr = arf_get_d(arb_midref(acb_realref(logw)), ARF_RND_NEAR);
        if (lr > MG_ODE_LOG_INNER && lr < MG_ODE_LOG_OUTER) {
            ok = mg_ode(s, A, B, logw, wp, res);
            goto out;
        }
    }
    /* Which expansion: by p vs q, and by |w| when p == q. */
    int dual;
    if (p < q) dual = 0;
    else if (p > q) dual = 1;
    else if (arb_is_negative(acb_realref(logw))) dual = 0;
    else if (arb_is_positive(acb_realref(logw))) dual = 1;
    else dual = 0;
    mg_eval_expansion(s, A, B, logw, dual, wp, E, res, logc);
    ok = 1;
out:
    acb_clear(logw);
    _acb_vec_clear(A, (slong)mx); _acb_vec_clear(B, (slong)mx);
    return ok;
}

/* The ladder. Returns 1 with `res` holding a ball certified to `outb` relative
 * bits (or containing zero, or the best reached), 0 when the value does not
 * exist or the inputs are not numeric.
 *
 * In the log case arb's ball does NOT cover the perturbation error, which is
 * O(eps |dG/db|) and can dwarf a small G (MeijerG[{{2,4,31},{3}},{{1.5},
 * {0.1,5}},3] = 1.25e-28 is a sum of terms ~1e-12). So two perturbations are
 * compared, eps and eps 2^-D: their difference estimates the error of the
 * second, and E grows by the measured shortfall until they agree to outb bits. */
/* The certifying ladder, shared by every kernel whose log case is evaluated by
 * perturbation (MeijerG's Slater sums, the p+1Fp connection formula): `eval`
 * computes one value at working precision wp with perturbation eps = 2^-E and
 * reports through *logc whether the perturbation applied. */
typedef int (*nb_perturbed_fn)(const void* ctx, slong wp, slong E, acb_t res, int* logc);
static int nb_perturbed_ladder(nb_perturbed_fn eval, const void* ctx, slong outb, acb_t res);

static int mg_eval_cb(const void* ctx, slong wp, slong E, acb_t res, int* logc) {
    return mg_eval_at((const MgSrc*)ctx, wp, E, res, logc);
}
static int mg_run(const MgSrc* s, slong outb, acb_t res) {
    return nb_perturbed_ladder(mg_eval_cb, s, outb, res);
}

static int nb_perturbed_ladder(nb_perturbed_fn eval, const void* ctx, slong outb, acb_t res) {
    acb_t R2, d;
    acb_init(R2); acb_init(d);
    int ok = 0, logc = 0, blowups = 0;
    slong wp = outb + NB_GUARD;
    slong E = outb + MG_EPS_GUARD;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; attempt < MG_MAX_ATTEMPTS; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!eval(ctx, wp, E, res, &logc)) break;
        if (!acb_is_finite(res)) {
            /* A genuine pole stays one; a ball that merely blew up (Gamma near
             * a pole at low precision) is retried at higher precision. */
            if (++blowups > 2) break;
            wp *= 2;
            continue;
        }
        if (acb_is_zero(res)) { ok = 1; break; }
        /* First the ball: arb's own error bound must reach the target. */
        slong acc = acb_contains_zero(res) ? -wp : acb_rel_accuracy_bits(res);
        if (acc < outb + 4) {
            ok = 1;                      /* best so far, if attempts run out */
            slong step = outb + 4 - acc;
            wp += (step < 32 ? 32 : step) + wp / 4;
            continue;
        }
        ok = 1;
        if (!logc) break;
        /* Then the perturbation (log case): compare eps and eps 2^-D. */
        slong D = outb / 2 + 32;
        if (!eval(ctx, wp, E + D, R2, &logc) || !acb_is_finite(R2)) break;
        slong acc2 = acb_contains_zero(R2) ? -wp : acb_rel_accuracy_bits(R2);
        acb_sub(d, res, R2, wp);
        acb_swap(res, R2);
        if (acc2 < outb + 4) { wp += outb + 4 - acc2 + 32; continue; }
        arb_t ad, ar; arb_init(ad); arb_init(ar);
        acb_abs(ad, d, 64); acb_abs(ar, res, 64);
        double lad = arf_get_d(arb_midref(ad), ARF_RND_UP);
        double lar = arf_get_d(arb_midref(ar), ARF_RND_DOWN);
        arb_clear(ad); arb_clear(ar);
        if (!(lad > 0) || !(lar > 0)) break;          /* identical: converged */
        double agree = log2(lar / lad);               /* bits of the eps result */
        if (agree + (double)D >= (double)outb + 4) break;
        E += (slong)((double)outb + 8 - agree);       /* error is O(eps) */
    }
    acb_clear(R2); acb_clear(d);
    if (stopped) ok = 0;
    nb_ladder_end(prot, stopped);
    return ok;
}

/* 0F1(; b; z) at arbitrary precision: acb_hypgeom_0f1, which switches to the
 * Bessel asymptotic expansion for large |z|. The direct series loses
 * ~2 sqrt|z| / ln 2 bits to cancellation for z < 0 (0F1(; 2; -10^10): 290000
 * bits), which the MPFR series of HypergeometricPFQ did not account for --
 * it returned -9.2*10^86774 for a value of size 10^-8 (audit
 * Hypergeometric0F1#1). Same precision ladder as the other kernels. */
static void nb_hyp0f1(acb_t r, const acb_t b, const acb_t z, slong prec) {
    acb_hypgeom_0f1(r, b, z, 0, prec);
}
Expr* flint_num_hyp0f1(const Expr* b, const Expr* z) {
    return nb_eval2(b, z, nb_hyp0f1);
}

/* Generic pFq(a; b; z) at `outb` bits through acb_hypgeom_pfq, starting at
 * `wp0` working bits.  For the HEAVILY cancelling direct series of
 * HypergeometricPFQ's MPFR path: at large negative z (p <= q) the peak term
 * outruns the value by ~ |z| / ln 2 bits -- 2F2(1/2, 1/2; 3/2, 3/2; -4033)
 * loses ~ 5800 -- where the MPFR series declined past 4096 bits after a
 * second of re-sums.  Arb's ball is rigorous, so the ladder simply doubles
 * until the ball carries `outb` correct bits (a non-finite ball at a low rung
 * is the cancellation overflowing the rung, not a pole: the caller has
 * already excluded lower-parameter poles), up to NB_PFQ_MAX_WP bits; ~10 ms
 * at the 8192-bit rung that settles the example.  NULL when it cannot. */
#define NB_PFQ_MAX_WP 65536
Expr* flint_num_pfq(const Expr* const* a, size_t p, const Expr* const* b, size_t q,
                    const Expr* z, long outb, long wp0) {
    if (outb < 2) return NULL;
    acb_ptr A = p ? _acb_vec_init((slong)p) : NULL;
    acb_ptr B = q ? _acb_vec_init((slong)q) : NULL;
    acb_t Z, R;
    acb_init(Z); acb_init(R);
    Expr* out = NULL;
    slong wp = wp0 > outb + NB_GUARD ? (slong)wp0 : (slong)outb + NB_GUARD;
    for (; wp <= NB_PFQ_MAX_WP; wp *= 2) {
        bool ok = expr_to_acb(z, Z, wp) != 0;
        for (size_t i = 0; i < p && ok; i++) ok = expr_to_acb(a[i], A + i, wp) != 0;
        for (size_t j = 0; j < q && ok; j++) ok = expr_to_acb(b[j], B + j, wp) != 0;
        if (!ok) break;
        acb_hypgeom_pfq(R, A, (slong)p, B, (slong)q, Z, 0, wp);
        if (!acb_is_finite(R)) continue;
        if (acb_contains_zero(R) ? !nb_zero_certain(R, (slong)outb)
                                 : acb_rel_accuracy_bits(R) < (slong)outb)
            continue;
        out = acb_to_expr(R, (slong)outb);
        break;
    }
    if (A) _acb_vec_clear(A, (slong)p);
    if (B) _acb_vec_clear(B, (slong)q);
    acb_clear(Z); acb_clear(R);
    return out;
}

/* Gauss 2F1(a, b; c; z) at arbitrary precision: acb_hypgeom_2f1, which applies
 * the linear-fractional transformations (z -> 1-z, 1/z, z/(z-1), ...) that a
 * direct series lacks -- the MPFR series HypergeometricPFQ used before needs
 * O(1/(1-|z|)) terms, so 2F1 at |z| = 0.99 cost ~60 ms at 50 digits. Same
 * precision ladder as the other kernels; NULL for non-numeric input, a pole
 * (c a non-positive integer), or a non-finite value. */
Expr* flint_num_hyp2f1(const Expr* a, const Expr* b, const Expr* c, const Expr* z) {
    const Expr* args[4] = { a, b, c, z };
    slong outb = pick_out_bits(args, 4);
    acb_t A, B, C, Z, R;
    acb_init(A); acb_init(B); acb_init(C); acb_init(Z); acb_init(R);
    Expr* out = NULL;
    slong wp = outb + NB_GUARD;
    bool stopped = false, prot = nb_ladder_begin(outb);   /* as nb_eval_ex */
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        if (!expr_to_acb(a, A, wp) || !expr_to_acb(b, B, wp) ||
            !expr_to_acb(c, C, wp) || !expr_to_acb(z, Z, wp)) break;
        acb_hypgeom_2f1(R, A, B, C, Z, 0, wp);
        if (nb_should_retry(R, outb, attempt)) { wp = nb_next_wp(R, wp, outb); continue; }
        slong bits = nb_emit_bits(R, outb);
        if (bits > 0) out = acb_to_expr(R, bits);
        break;
    }
    acb_clear(A); acb_clear(B); acb_clear(C); acb_clear(Z); acb_clear(R);
    nb_ladder_end(prot, stopped);
    return out;
}

/* ------------------------------------------------------------------ */
/*  p+1Fp analytic continuation                                        */
/* ------------------------------------------------------------------ */
/* F = P F_{P-1}(a_1..a_P; b_1..b_{P-1}; z), P >= 2, on the whole principal
 * sheet C \ [1, Infinity), with the cut taken from below (the side 2F1 uses:
 * a real z > 1 gives the limit from Im z < 0). arb's acb_hypgeom_pfq sums the
 * defining series only, which diverges for |z| > 1 and converges arbitrarily
 * slowly as |z| -> 1, so the plane is split three ways:
 *
 *   |z| <= 3/4        the series itself (acb_hypgeom_pfq, rigorous tail).
 *
 *   |z| >= 5/4        the connection formula in 1/z (DLMF 16.8.8), which is
 *                     Slater's theorem for the dual Meijer G,
 *                       F = prod Gamma(b) / prod Gamma(a)
 *                           G^{P,1}_{P,P}(1, b; a | -1/z),
 *                     so it is the MeijerG engine's own sum (mg_slater): P
 *                     regularized P F_{P-1} series in 1/z, each rigorous. The
 *                     log case (two a's an integer apart, where the pi/sin
 *                     factors have cancelling poles) is the perturbation
 *                     a_j += (j+1) 2^-E, certified by nb_perturbed_ladder's
 *                     two-eps comparison -- the mechanism MeijerG already uses.
 *
 *   otherwise         Taylor continuation of the ODE F satisfies,
 *                       [theta prod(theta + b_j - 1) - z prod(theta + a_i)] F = 0,
 *                     (theta = z d/dz; singular only at 0, 1, Infinity): the
 *                     state (F, F', .., F^(P-1)) is computed at |c0| <= 3/4 from
 *                     the series and carried along a path in C \ [1, Infinity)
 *                     in steps of at most half the distance to {0, 1}, so every
 *                     local Taylor series converges at least like 2^-n. No
 *                     parameter is special here -- integer differences, s =
 *                     sum b - sum a an integer, complex parameters -- because
 *                     the recurrence only ever divides by c^P (1 - c) != 0.
 *                     Ball arithmetic carries the rounding; the truncated tail
 *                     (geometric, ratio <= ~1/2 past the transient) is added to
 *                     the ball as four times the last terms.
 *
 *   z = 1             Re s > 0: the series, summed to N terms, plus its tail
 *                     from the asymptotic expansion of the term,
 *                       c_n = K n^(-s-1) sum_k d_k n^-k,  K = prod G(b)/prod G(a),
 *                     read off Stirling's series (Bernoulli polynomials) and
 *                     summed exactly as sum_k d_k HurwitzZeta(s+1+k, N).
 *                     Re s <= 0: no value (the caller reports the divergence).
 *
 * A terminating series (an a a non-positive integer) is a polynomial and is
 * summed directly at any z. */

#define PC_MAXP   16
#define PC_INNER  0.75
#define PC_OUTER  1.25

typedef struct {
    size_t P;                                   /* lower count is P - 1 */
    const Expr* const* a; const Expr* const* b; const Expr* z;
    const double *ar, *ai, *br, *bi; double zr, zi;
} PcSrc;

static int pc_load(const PcSrc* s, acb_ptr A, acb_ptr B, acb_t Z, slong wp) {
    size_t Q = s->P - 1;
    if (s->a) {
        for (size_t j = 0; j < s->P; j++) if (!expr_to_acb(s->a[j], A + j, wp)) return 0;
        for (size_t j = 0; j < Q; j++)    if (!expr_to_acb(s->b[j], B + j, wp)) return 0;
        return expr_to_acb(s->z, Z, wp);
    }
    for (size_t j = 0; j < s->P; j++) acb_set_d_d(A + j, s->ar[j], s->ai ? s->ai[j] : 0.0);
    for (size_t j = 0; j < Q; j++)    acb_set_d_d(B + j, s->br[j], s->bi ? s->bi[j] : 0.0);
    acb_set_d_d(Z, s->zr, s->zi);               /* a -0. imaginary part is 0: below */
    return 1;
}

static int pc_nonpos_int(const acb_t x) {
    return acb_is_int(x) && arb_is_nonpositive(acb_realref(x));
}

static double pc_mid_d(const arb_t x) { return mth_arb_mid_d(x); }
static double pc_abs_d(const acb_t x) {
    return hypot(pc_mid_d(acb_realref(x)), pc_mid_d(acb_imagref(x)));
}
/* log2 of an upper bound for |x| (-Infinity for 0): magnitudes are compared
 * in the log domain, since at a few thousand bits 2^-wp is below the double
 * range. */
static double pc_lmag(const acb_t x) {
    mag_t m; mag_init(m);
    acb_get_mag(m, x);
    double d = mag_is_zero(m) ? -INFINITY : mag_is_inf(m) ? INFINITY
                                          : mag_get_d_log2_approx(m);
    mag_clear(m);
    return d;
}
/* m += 2^l2 (rounded up). */
static void pc_mag_add_2exp(mag_t m, double l2) {
    if (!(l2 > -1e15)) return;
    if (!isfinite(l2)) { mag_inf(m); return; }
    double fl = floor(l2);
    mag_t t; mag_init(t);
    mag_set_d(t, exp2(l2 - fl) * 1.000001);
    mag_mul_2exp_si(t, t, (slong)fl);
    mag_add(m, m, t);
    mag_clear(t);
}

/* |z| >= PC_OUTER: the connection formula through mg_slater (see above). */
static void pc_inverse(acb_t R, acb_srcptr A, slong P, acb_srcptr B, const acb_t Z,
                       slong wp) {
    acb_ptr U = _acb_vec_init(P), L = _acb_vec_init(P);
    acb_t lw, t;
    acb_init(lw); acb_init(t);
    acb_one(U);
    for (slong j = 0; j + 1 < P; j++) acb_set(U + 1 + j, B + j);
    for (slong j = 0; j < P; j++) acb_set(L + j, A + j);
    acb_neg(t, Z);
    acb_log(lw, t, wp);                 /* arg(-z) = +pi for real z > 1: from below */
    acb_neg(lw, lw);
    mg_slater(R, U, 1, (size_t)P, L, (size_t)P, (size_t)P, lw, wp);
    for (slong j = 0; j + 1 < P; j++) { acb_gamma(t, B + j, wp); acb_mul(R, R, t, wp); }
    for (slong j = 0; j < P; j++)     { acb_rgamma(t, A + j, wp); acb_mul(R, R, t, wp); }
    acb_clear(lw); acb_clear(t);
    _acb_vec_clear(U, P); _acb_vec_clear(L, P);
}

/* The operator prod_{j<P} (theta + al_j) - z prod_{j<P} (theta + be_j) as
 * sum_{j<=P} z^j (Aj[j] - z Bj[j]) D^j, the theta-polynomials rewritten
 * through theta^m = sum_j S(m, j) z^j D^j (Stirling numbers of the second
 * kind). Both products are monic of degree P, so the operator is singular at
 * 0, 1 and Infinity only -- the form pc_step continues. The p+1Fp operator
 * theta prod(theta + b - 1) - z prod(theta + a) is one instance, Meijer's
 * G-equation in u = (-1)^(p-m-n) w another. */
static void pc_theta_coeffs(acb_ptr Aj, acb_ptr Bj, acb_srcptr alv, acb_srcptr bev,
                            slong P, slong wp) {
    acb_ptr al = _acb_vec_init(P + 1), be = _acb_vec_init(P + 1);
    acb_one(al);
    for (slong j = 0; j < P; j++) {                   /* * (theta + al_j) */
        for (slong k = j + 1; k >= 1; k--) {
            acb_mul(al + k, al + k, alv + j, wp);
            acb_add(al + k, al + k, al + k - 1, wp);
        }
        acb_mul(al, al, alv + j, wp);
    }
    acb_one(be);
    for (slong i = 0; i < P; i++) {                   /* * (theta + be_i) */
        for (slong k = i + 1; k >= 1; k--) {
            acb_mul(be + k, be + k, bev + i, wp);
            acb_add(be + k, be + k, be + k - 1, wp);
        }
        acb_mul(be, be, bev + i, wp);
    }
    ulong S[PC_MAXP + 1][PC_MAXP + 1];
    memset(S, 0, sizeof S);
    S[0][0] = 1;
    for (slong m = 1; m <= P; m++)
        for (slong j = 1; j <= m; j++) S[m][j] = (ulong)j * S[m - 1][j] + S[m - 1][j - 1];
    for (slong j = 0; j <= P; j++) {
        acb_zero(Aj + j); acb_zero(Bj + j);
        for (slong m = j; m <= P; m++) {
            acb_addmul_ui(Aj + j, al + m, S[m][j], wp);
            acb_addmul_ui(Bj + j, be + m, S[m][j], wp);
        }
    }
    _acb_vec_clear(al, P + 1); _acb_vec_clear(be, P + 1);
}

/* The p+1Fp operator: al = (0, b_j - 1), be = a. */
static void pc_ode_coeffs(acb_ptr Aj, acb_ptr Bj, acb_srcptr A, slong P, acb_srcptr B,
                          slong wp) {
    acb_ptr al = _acb_vec_init(P);
    acb_zero(al);
    for (slong j = 0; j + 1 < P; j++) acb_sub_ui(al + 1 + j, B + j, 1, wp);
    pc_theta_coeffs(Aj, Bj, al, A, P, wp);
    _acb_vec_clear(al, P);
}

/* One Taylor step from center c to c + h. y[k] = F^(k)(c)/k! on entry and
 * F^(k)(c + h)/k! on exit. With u_n = y_n h^n the recurrence is
 *   sum_{j,l} Qh[j][l] (n-l+1)_j u_{n-l+j} = 0,  Qh[j][l] = [h^l] q_j(c+h) h^(P-j+l),
 * q_j(z) = z^j (Aj - z Bj), solved for u_{n+P} (the j = P, l = 0 term carries
 * q_P(c) = c^P (1 - c)). It is order P + 1 in n but determined by u_0..u_{P-1}
 * (the u_{-1} slot of the first equation is empty), so every solution is the
 * Taylor series of an ODE solution and decays like (|h| / R)^n: the forward
 * recurrence is stable.
 *
 * Ball arithmetic run through a long recurrence overestimates (each step adds
 * the radii of all P + 1 predecessors), so the recurrence runs on midpoints and
 * the step is assembled as its transition matrix: column i is the scaled state
 * at c + h of the solution with u = e_i at c, each entry carrying its own
 * truncation-and-rounding radius. The new state is then M * (y_i h^i) in ball
 * arithmetic, which carries the input's radius through |M| exactly once.
 * Returns 0 when a column does not settle. */
static int pc_step(acb_ptr y, const acb_t c, const acb_t h, acb_srcptr Aj, acb_srcptr Bj,
                   slong P, slong wp) {
    slong W = P + 2;
    acb_ptr Qh = _acb_vec_init((P + 1) * W);
    acb_ptr cp = _acb_vec_init(P + 2), hp = _acb_vec_init(P + 2);
    acb_ptr M = _acb_vec_init(P * P);                 /* M[k * P + i] */
    acb_t t, r, v, lead;
    acb_init(t); acb_init(r); acb_init(v); acb_init(lead);
    acb_one(cp); acb_one(hp);
    for (slong k = 1; k <= P + 1; k++) {
        acb_mul(cp + k, cp + k - 1, c, wp);
        acb_mul(hp + k, hp + k - 1, h, wp);
    }
    ulong C[PC_MAXP + 2][PC_MAXP + 2];
    memset(C, 0, sizeof C);
    for (slong n = 0; n <= P + 1; n++) {
        C[n][0] = 1;
        for (slong k = 1; k <= n; k++) C[n][k] = C[n - 1][k - 1] + (k <= n - 1 ? C[n - 1][k] : 0);
    }
    for (slong j = 0; j <= P; j++)
        for (slong l = 0; l <= j + 1; l++) {
            acb_ptr q = Qh + j * W + l;
            acb_zero(q);
            if (l <= j) { acb_mul_ui(t, cp + (j - l), C[j][l], wp); acb_addmul(q, Aj + j, t, wp); }
            acb_mul_ui(t, cp + (j + 1 - l), C[j + 1][l], wp);
            acb_submul(q, Bj + j, t, wp);
            acb_mul(q, q, hp + (P - j + l), wp);
            acb_get_mid(q, q);
        }
    acb_set(lead, Qh + P * W);
    int ok = !acb_contains_zero(lead);
    /* The recurrence per offset d = j - l (u_{m+d}, d = -1 .. P-1) as one
     * polynomial in m: cd_d(m) = sum_{j-l=d} Qh[j][l] (m-l+1)_j, so a term
     * costs P + 1 complex products and Horner steps by the integer m. A term
     * with l > m is the empty term of the series' lower start: its Pochhammer
     * holds the factor 0 whenever u_{m+d} exists, so the polynomials hold for
     * every m (only d < -m, an index below 0, is skipped). */
    slong D = P + 1, E1 = P + 1;                      /* offsets, coefficients */
    acb_ptr cd = _acb_vec_init(D * E1);
    {
        acb_ptr pk = _acb_vec_init(E1);
        for (slong j = 0; j <= P; j++)
            for (slong l = 0; l <= j + 1; l++) {
                if (j == P && l == 0) continue;
                slong d = j - l;
                /* pk = (m - l + 1)_j = prod_{i<j} (m + i - l + 1) */
                for (slong e = 0; e < E1; e++) acb_zero(pk + e);
                acb_one(pk);
                for (slong i = 0; i < j; i++) {
                    slong k = i - l + 1;
                    for (slong e = i + 1; e >= 1; e--) {
                        acb_mul_si(pk + e, pk + e, k, wp);
                        acb_add(pk + e, pk + e, pk + e - 1, wp);
                    }
                    acb_mul_si(pk, pk, k, wp);
                }
                for (slong e = 0; e <= j; e++)
                    acb_addmul(cd + (d + 1) * E1 + e, Qh + j * W + l, pk + e, wp);
            }
        _acb_vec_clear(pk, E1);
    }
    acb_t ilead;
    acb_init(ilead);
    acb_inv(ilead, lead, wp);
    acb_neg(ilead, ilead);
    acb_get_mid(ilead, ilead);

    slong cap = 256, nmax = 40 * wp + 4000;
    acb_ptr u = _acb_vec_init(cap);
    acb_ptr s = _acb_vec_init(P);
    fmpz* bin = _fmpz_vec_init(P);                    /* C(n, k), k < P */
    for (slong col = 0; col < P && ok; col++) {
        for (slong k = 0; k < cap; k++) acb_zero(u + k);
        for (slong k = 0; k < P; k++) { acb_zero(s + k); fmpz_zero(bin + k); }
        acb_one(u + col);
        double norm = 0.0, lastmax = -INFINITY;      /* log2 */
        int small_run = 0, settled = 0;
        slong n;
        for (n = 0; n < nmax; n++) {
            if (n >= cap) {
                slong nc = 2 * cap;
                acb_ptr u2 = _acb_vec_init(nc);
                for (slong i = 0; i < cap; i++) acb_swap(u2 + i, u + i);
                _acb_vec_clear(u, cap);
                u = u2; cap = nc;
            }
            if (n >= P) {                             /* u_n from the recurrence */
                slong m = n - P;
                acb_zero(t);
                for (slong d = (m > 0 ? -1 : 0); d < P; d++) {
                    acb_srcptr cf = cd + (d + 1) * E1;
                    acb_set(v, cf + P);                /* Horner in m */
                    for (slong e = P - 1; e >= 0; e--) {
                        acb_mul_ui(v, v, (ulong)m, wp);
                        acb_add(v, v, cf + e, wp);
                    }
                    acb_addmul(t, v, u + (m + d), wp);
                }
                acb_mul(t, t, ilead, wp);
                for (slong j = 0; j < P; j++) acb_div_ui(t, t, (ulong)(m + 1 + j), wp);
                acb_get_mid(u + n, t);
            }
            for (slong k = (n < P - 1 ? n : P - 1); k >= 1; k--) fmpz_add(bin + k, bin + k, bin + k - 1);
            fmpz_one(bin);
            double tmax = -INFINITY, um = pc_lmag(u + n);
            if (um == INFINITY || um != um) break;
            for (slong k = 0; k < P && k <= n; k++) {
                acb_addmul_fmpz(s + k, u + n, bin + k, wp);
                double w = um + log2(fmpz_get_d(bin + k));
                if (w > tmax) tmax = w;
            }
            for (slong k = 0; k < P; k++) { double m2 = pc_lmag(s + k); if (m2 > norm) norm = m2; }
            if (n >= P && tmax <= norm - (double)wp - 12.0) {
                if (tmax > lastmax) lastmax = tmax;
                if (++small_run >= P + 2) { settled = 1; break; }
            } else {
                small_run = 0; lastmax = -INFINITY;
            }
        }
        if (!settled) { ok = 0; break; }
        /* the tail (ratio <= ~1/2 past the transient: 4x the last terms) and
         * the rounding of n midpoint operations at wp bits */
        mag_t e; mag_init(e);
        pc_mag_add_2exp(e, lastmax + 2.0);
        pc_mag_add_2exp(e, norm - (double)wp + 2.0 + log2((double)(n + 1)));
        for (slong k = 0; k < P; k++) {
            acb_get_mid(M + k * P + col, s + k);
            acb_add_error_mag(M + k * P + col, e);
        }
        mag_clear(e);
    }
    if (ok) {
        acb_ptr in = _acb_vec_init(P);
        for (slong i = 0; i < P; i++) acb_mul(in + i, y + i, hp + i, wp);
        for (slong k = 0; k < P; k++) {
            acb_zero(t);
            for (slong i = 0; i < P; i++) acb_addmul(t, M + k * P + i, in + i, wp);
            acb_div(y + k, t, hp + k, wp);            /* y_k = s_k / h^k */
        }
        _acb_vec_clear(in, P);
    }
    _acb_vec_clear(u, cap); _acb_vec_clear(s, P); _fmpz_vec_clear(bin, P);
    acb_clear(t); acb_clear(r); acb_clear(v); acb_clear(lead);
    _acb_vec_clear(Qh, (P + 1) * W); _acb_vec_clear(cp, P + 2); _acb_vec_clear(hp, P + 2);
    _acb_vec_clear(M, P * P);
    _acb_vec_clear(cd, D * E1);
    acb_clear(ilead);
    return ok;
}

/* The path for a continuation to Z (PC_INNER < |Z| < PC_OUTER, Z != 1) from a
 * start c0 = way[0] inside the disc (|c0| <= PC_INNER), in C minus [1,
 * Infinity): radially when arg Z is at least pi/4 away from the positive axis
 * (distance >= sin(pi/4) from 1), else from c0 = 0.55 +- i/2 along Im = +-1/2
 * (the sign of Im Z; below for a real Z, the cut convention) and then
 * vertically onto Z -- every point at distance >= 1/2 from {0, 1} until the
 * last approach, where the steps shrink geometrically. side = +-1 forces the
 * half plane of that detour (for a Z on the real axis that stands for a limit
 * from one side); 0 takes it from Im Z. Returns the number of waypoints after
 * c0 (the last is Z itself), 0 for Z = 0 or non-finite. */
static int pc_plan(const acb_t Z, int side, double way[2][2]) {
    double zr = pc_mid_d(acb_realref(Z)), zi = pc_mid_d(acb_imagref(Z));
    double az = hypot(zr, zi);
    if (!(az > 0.0) || !isfinite(az)) return 0;
    if (fabs(atan2(zi, zr)) >= 0.78539816339744830962 /* pi/4 */) {
        way[0][0] = PC_INNER * zr / az; way[0][1] = PC_INNER * zi / az;
        return 1;
    }
    double sg = side ? 0.5 * side : (zi > 0.0 ? 0.5 : -0.5);
    way[0][0] = 0.55; way[0][1] = sg;     /* |c0| = 0.743 <= PC_INNER */
    way[1][0] = zr;   way[1][1] = sg;
    return 2;
}

/* Carry the state y (y[k] = F^(k)(c)/k!) of a solution of the operator
 * (Aj, Bj) from c = way[0] through the waypoints onto Z (see pc_plan), in
 * steps of at most half the distance to {0, 1}. On success y is the state at
 * Z. Returns 0 when a step does not settle or the path stalls. */
static int pc_walk(acb_ptr y, double way[2][2], int nw, const acb_t Z, acb_srcptr Aj,
                   acb_srcptr Bj, slong P, slong wp) {
    double zr = pc_mid_d(acb_realref(Z)), zi = pc_mid_d(acb_imagref(Z));
    acb_t c, h, t;
    acb_init(c); acb_init(h); acb_init(t);
    acb_set_d_d(c, way[0][0], way[0][1]);
    int ok = 1;
    for (int w = 1; w <= nw && ok; w++) {
        int last = (w == nw);
        double tr = last ? zr : way[w][0], ti = last ? zi : way[w][1];
        for (int it = 0; ok; it++) {
            if (it > 4096) { ok = 0; break; }
            double cr = pc_mid_d(acb_realref(c)), ci = pc_mid_d(acb_imagref(c));
            double rc = hypot(cr, ci), r1 = hypot(cr - 1.0, ci);
            if (r1 < rc) rc = r1;
            double dr = tr - cr, di = ti - ci, dist = hypot(dr, di);
            int arrive = dist <= 0.5 * rc;
            if (arrive) {
                if (last) acb_sub(h, Z, c, wp);
                else { acb_set_d_d(t, tr, ti); acb_sub(h, t, c, wp); }
            } else {
                double sc = 0.5 * rc / dist;
                acb_set_d_d(h, dr * sc, di * sc);
            }
            if (!acb_is_zero(h) && !pc_step(y, c, h, Aj, Bj, P, wp)) { ok = 0; break; }
            acb_add(c, c, h, wp);
            if (arrive) break;
        }
    }
    acb_clear(c); acb_clear(h); acb_clear(t);
    return ok;
}

/* PC_INNER < |z| < PC_OUTER, z != 1: the p+1Fp ODE carried from c0 (pc_plan),
 * where the series gives the initial state. */
static int pc_ode(acb_t R, acb_srcptr A, slong P, acb_srcptr B, const acb_t Z, slong wp) {
    double way[2][2];
    int nw = pc_plan(Z, 0, way);
    if (!nw) return 0;
    slong Q = P - 1;
    acb_ptr y = _acb_vec_init(P), A2 = _acb_vec_init(P), B2 = _acb_vec_init(Q > 0 ? Q : 1);
    acb_ptr Aj = _acb_vec_init(P + 1), Bj = _acb_vec_init(P + 1);
    acb_t c, t;
    acb_init(c); acb_init(t);
    int ok = 1;
    /* Initial state: F^(k)(c0)/k! = (a)_k / ((b)_k k!) F(a + k; b + k; c0). */
    acb_set_d_d(c, way[0][0], way[0][1]);
    for (slong k = 0; k < P && ok; k++) {
        acb_one(t);
        for (slong i = 0; i < P; i++) {
            acb_add_ui(A2 + i, A + i, (ulong)k, wp);
            acb_t pr; acb_init(pr);
            acb_rising_ui(pr, A + i, (ulong)k, wp); acb_mul(t, t, pr, wp);
            acb_clear(pr);
        }
        for (slong j = 0; j < Q; j++) {
            acb_add_ui(B2 + j, B + j, (ulong)k, wp);
            acb_t pr; acb_init(pr);
            acb_rising_ui(pr, B + j, (ulong)k, wp); acb_div(t, t, pr, wp);
            acb_clear(pr);
        }
        for (slong i = 2; i <= k; i++) acb_div_ui(t, t, (ulong)i, wp);
        acb_hypgeom_pfq(y + k, A2, P, B2, Q, c, 0, wp);
        acb_mul(y + k, y + k, t, wp);
        if (!acb_is_finite(y + k)) ok = 0;
    }
    pc_ode_coeffs(Aj, Bj, A, P, B, wp);
    if (ok) ok = pc_walk(y, way, nw, Z, Aj, Bj, P, wp);
    if (ok) acb_set(R, y);
    acb_clear(c); acb_clear(t);
    _acb_vec_clear(y, P); _acb_vec_clear(A2, P); _acb_vec_clear(B2, Q > 0 ? Q : 1);
    _acb_vec_clear(Aj, P + 1); _acb_vec_clear(Bj, P + 1);
    return ok;
}

/* G^{m,n}_{p,p}(w), p >= 3, for 0.8 < |w| < 1.25 (mg_eval_at's annulus).
 *
 * For p == q the inner Slater sum (a series in w) and the outer one (in 1/w)
 * are two DIFFERENT functions in general: the defining contours differ, and
 * only when delta = m + n - p > 0 does the vertical-line integral converge on
 * |w| = 1 and join them into one analytic function there (G^{1,0}_{1,1}(w | a;
 * b) is w^b (1 - w)^(a-b-1) / Gamma(a - b) inside and 0 outside). So each is
 * continued within its own disc: |w| < 1 directly, |w| > 1 through the dual
 * G^{n,m}_{p,p}(1 - b; 1 - a | 1/w) (DLMF 16.19.1), and |w| = 1 only when
 * delta > 0 (from inside); otherwise the circle is declined, as is the
 * singular point w = (-1)^(p-m-n) and a w off the principal sheet (|arg w| >
 * Pi, from MeijerG's r argument). */
static int mg_ode_in(const MgSrc* s, acb_srcptr A, acb_srcptr B, const acb_t logw,
                     slong wp, acb_t res);

static int mg_ode(const MgSrc* s, acb_srcptr A, acb_srcptr B, const acb_t logw,
                  slong wp, acb_t res) {
    if (s->p != s->q || s->p > PC_MAXP || (s->m == 0 && s->n == 0)) return 0;
    if (arb_is_negative(acb_realref(logw))) return mg_ode_in(s, A, B, logw, wp, res);
    if (!arb_is_positive(acb_realref(logw))) {
        if ((long)s->m + (long)s->n - (long)s->p <= 0) return 0;
        return mg_ode_in(s, A, B, logw, wp, res);
    }
    MgSrc d = *s;
    d.n = s->m; d.m = s->n; d.dualx = 1;
    slong P = (slong)s->p;
    acb_ptr A2 = _acb_vec_init(P), B2 = _acb_vec_init(P);
    acb_t lw; acb_init(lw);
    for (slong j = 0; j < P; j++) {
        acb_neg(A2 + j, B + j); acb_add_ui(A2 + j, A2 + j, 1, wp);
        acb_neg(B2 + j, A + j); acb_add_ui(B2 + j, B2 + j, 1, wp);
    }
    acb_neg(lw, logw);
    int ok = mg_ode_in(&d, A2, B2, lw, wp, res);
    acb_clear(lw);
    _acb_vec_clear(A2, P); _acb_vec_clear(B2, P);
    return ok;
}

/* The continuation itself, inside the disc |w| <= 1 of the function s names:
 * Meijer's G-equation (DLMF 16.21.1)
 *   [prod_j (theta - b_j) - u prod_j (theta - a_j + 1)] G = 0,  u = (-1)^(p-m-n) w,
 * is the pc_theta_coeffs operator with al = -b, be = 1 - a (theta = u d/du =
 * w d/dw), singular only at u = 0, 1, Infinity. The state is set up at the
 * start u0 = way[0] of pc_plan's path (|u0| <= 3/4, where Slater's sum
 * converges) and carried by pc_walk onto u. The path is radial, or keeps to
 * one half plane near u = 1 -- the half plane of w's own side of the real
 * axis, read off arg w (a w on the cut, arg w = +-Pi, is the limit from that
 * side) -- so it never crosses the cut of w^b on the negative w axis, and is
 * homotopic to a path inside the disc: the value is the principal-branch G.
 *
 * Derivatives come from parameter shifts of the Mellin-Barnes integrand: with
 * m >= 1, (b_1 - theta) G = G[b_1 + 1] (Gamma(b_1 - s)(b_1 - s) = Gamma(b_1 +
 * 1 - s)); with m = 0, n >= 1, (theta + 1 - a_1) G = G[a_1 - 1]. Then w^k D^k =
 * theta (theta - 1) .. (theta - k + 1) is a combination of the P values
 * g_j = G[b_1 + j] (or G[a_1 - j]) at w0 = (-1)^(p-m-n) u0, each by Slater's
 * sum (log case by the certified perturbation ladder). */
static int mg_ode_in(const MgSrc* s, acb_srcptr A, acb_srcptr B, const acb_t logw,
                     slong wp, acb_t res) {
    slong P = (slong)s->p;
    double th = pc_mid_d(acb_imagref(logw)), pi_d = 3.14159265358979323846;
    if (fabs(th) > pi_d + 1e-12) return 0;
    /* the side of the real axis w lies on: +-1, or 0 on the positive axis */
    int wside = fabs(th) < 1e-12 ? 0 : (th > 0.0 ? 1 : -1);
    int on_axis = fabs(th) < 1e-12 || fabs(fabs(th) - pi_d) < 1e-12;
    int sigma = (((long)s->p - (long)s->m - (long)s->n) % 2 != 0) ? -1 : 1;
    acb_t U, t, w0, kap;
    acb_init(U); acb_init(t); acb_init(w0); acb_init(kap);
    acb_ptr y = _acb_vec_init(P), g = _acb_vec_init(P);
    acb_ptr Aj = _acb_vec_init(P + 1), Bj = _acb_vec_init(P + 1);
    acb_ptr al = _acb_vec_init(P), be = _acb_vec_init(P);
    acb_ptr f = _acb_vec_init(P + 1), f2 = _acb_vec_init(P + 1);
    int ok = 0;
    double way[2][2];
    int nw;
    acb_exp(U, logw, wp);
    if (sigma < 0) acb_neg(U, U);
    if (on_axis) arb_zero(acb_imagref(U));      /* the side is wside, not a rounding */
    acb_sub_ui(t, U, 1, wp);
    if (acb_contains_zero(t)) goto out;                     /* the singular point */
    nw = pc_plan(U, sigma * wside, way);
    if (!nw) goto out;
    acb_set_d_d(w0, way[0][0], way[0][1]);
    if (sigma < 0) acb_neg(w0, w0);
    /* G at w0 for the P shifted parameter sets (reloaded from the source at
     * each rung of their own ladder, w0 exact: the log case cancels
     * ~(m + 1) E bits, which a w0 or parameter ball of wp bits could not
     * supply) */
    {
        int use_b = s->m >= 1;
        MgSrc in = *s;
        in.ovr = 1;
        in.owr = pc_mid_d(acb_realref(w0)); in.owi = pc_mid_d(acb_imagref(w0));
        in.ocut = wside;
        for (slong j = 0; j < P; j++) {
            in.shb = use_b ? (long)j : 0;
            in.sha = use_b ? 0 : (long)j;
            /* The shifted parameters are balls of wp bits, so the target is
             * what they carry (asking wp would climb the inner ladder to
             * thousands of bits for digits the inputs do not have). */
            if (!nb_perturbed_ladder(mg_eval_cb, &in, wp - NB_GUARD / 2, g + j) ||
                !acb_is_finite(g + j))
                goto out;
        }
        /* On the shifted values g_j: theta g_j = (kap + d j) g_j + tau g_(j+1),
         * with (kap, d, tau) = (b_1, 1, -1) or (a_1 - 1, -1, 1). The state
         * needs f_k = theta (theta - 1) .. (theta - k + 1) G = sum_j f_j g_j. */
        int tau = use_b ? -1 : 1, d = use_b ? 1 : -1;
        if (use_b) acb_set(kap, B); else acb_sub_ui(kap, A, 1, wp);
        _acb_vec_zero(f, P + 1);
        acb_one(f);
        acb_t wk, sk; acb_init(wk); acb_init(sk);
        acb_one(wk);                                       /* w0^-k sigma^k / k! */
        for (slong k = 0; k < P; k++) {
            acb_zero(y + k);
            for (slong j = 0; j <= k; j++) acb_addmul(y + k, f + j, g + j, wp);
            acb_mul(y + k, y + k, wk, wp);
            /* f <- (theta - k) f */
            _acb_vec_zero(f2, P + 1);
            for (slong j = 0; j <= k; j++) {
                acb_add_si(sk, kap, (slong)(d * j - k), wp);
                acb_addmul(f2 + j, f + j, sk, wp);
                if (tau > 0) acb_add(f2 + j + 1, f2 + j + 1, f + j, wp);
                else         acb_sub(f2 + j + 1, f2 + j + 1, f + j, wp);
            }
            _acb_vec_swap(f, f2, P + 1);
            acb_div(wk, wk, w0, wp);
            if (sigma < 0) acb_neg(wk, wk);
            acb_div_ui(wk, wk, (ulong)(k + 1), wp);
        }
        acb_clear(wk); acb_clear(sk);
    }
    for (slong j = 0; j < P; j++) {
        acb_neg(al + j, B + j);
        acb_neg(be + j, A + j); acb_add_ui(be + j, be + j, 1, wp);
    }
    pc_theta_coeffs(Aj, Bj, al, be, P, wp);
    ok = pc_walk(y, way, nw, U, Aj, Bj, P, wp + 24);
    if (ok) acb_set(res, y);
out:
    acb_clear(U); acb_clear(t); acb_clear(w0); acb_clear(kap);
    _acb_vec_clear(y, P); _acb_vec_clear(g, P);
    _acb_vec_clear(Aj, P + 1); _acb_vec_clear(Bj, P + 1);
    _acb_vec_clear(al, P); _acb_vec_clear(be, P);
    _acb_vec_clear(f, P + 1); _acb_vec_clear(f2, P + 1);
    return ok;
}

/* z = 1, Re s > 0 (s = sum b - sum a): N terms of the series plus the tail
 *   K sum_k d_k zeta(s + 1 + k, N),
 * where log(c_n / K) = (-s-1) log n + sum_k e_k n^-k by Stirling's series
 *   e_k = (-1)^(k+1) / (k (k+1)) [sum_i B_{k+1}(a_i) - B_{k+1}(1) - sum_j B_{k+1}(b_j)]
 * and d = exp(e) as a power series in 1/n. The asymptotic sum is cut at its
 * smallest term, which bounds its error (~ e^(-2 pi N)); N is chosen so that
 * term is below 2^-wp. */
static int pc_unit(acb_t R, acb_srcptr A, slong P, acb_srcptr B, slong wp) {
    slong Q = P - 1;
    acb_t s, term, sum, t, K, tail, sk;
    acb_init(s); acb_init(term); acb_init(sum); acb_init(t); acb_init(K);
    acb_init(tail); acb_init(sk);
    int ok = 0;
    double mx = 0.0;
    acb_zero(s);
    for (slong j = 0; j < Q; j++) { acb_add(s, s, B + j, wp); double m = pc_abs_d(B + j); if (m > mx) mx = m; }
    for (slong i = 0; i < P; i++) { acb_sub(s, s, A + i, wp); double m = pc_abs_d(A + i); if (m > mx) mx = m; }
    if (!arb_is_positive(acb_realref(s)) || !(mx < 1e6)) goto out;
    {
        /* N large against wp: the k-th tail term is ~ k! / (2 pi N)^k, so
         * with N ~ 2 wp it reaches 2^-wp by k ~ wp/5, where the exp series
         * of e still has its digits (a small N needs k ~ 2 pi N terms whose
         * d_k lose their precision to the convolution). */
        slong ww = wp + 64;
        slong N = 2 * wp + 4 * (slong)ceil(mx) + 24;
        slong M = wp / 3 + 30;
        /* sum_{n < N} c_n */
        acb_one(term); acb_one(sum);
        for (slong n = 0; n + 1 < N; n++) {
            for (slong i = 0; i < P; i++) { acb_add_ui(t, A + i, (ulong)n, ww); acb_mul(term, term, t, ww); }
            for (slong j = 0; j < Q; j++) { acb_add_ui(t, B + j, (ulong)n, ww); acb_div(term, term, t, ww); }
            acb_div_ui(term, term, (ulong)(n + 1), ww);
            acb_add(sum, sum, term, ww);
        }
        /* K = prod Gamma(b) / prod Gamma(a) */
        acb_one(K);
        for (slong j = 0; j < Q; j++) { acb_gamma(t, B + j, ww); acb_mul(K, K, t, ww); }
        for (slong i = 0; i < P; i++) { acb_rgamma(t, A + i, ww); acb_mul(K, K, t, ww); }
        /* e_k, k = 1..M, then d = exp(e) */
        acb_ptr e = _acb_vec_init(M + 1), d = _acb_vec_init(M + 1);
        acb_t one; acb_init(one); acb_one(one);
        for (slong k = 1; k <= M; k++) {
            acb_bernoulli_poly_ui(t, (ulong)(k + 1), one, ww);
            acb_neg(e + k, t);
            for (slong i = 0; i < P; i++) { acb_bernoulli_poly_ui(t, (ulong)(k + 1), A + i, ww); acb_add(e + k, e + k, t, ww); }
            for (slong j = 0; j < Q; j++) { acb_bernoulli_poly_ui(t, (ulong)(k + 1), B + j, ww); acb_sub(e + k, e + k, t, ww); }
            acb_div_ui(e + k, e + k, (ulong)k, ww);
            acb_div_ui(e + k, e + k, (ulong)(k + 1), ww);
            if (k % 2 == 0) acb_neg(e + k, e + k);
        }
        _acb_poly_exp_series(d, e, M + 1, M + 1, ww);
        /* tail = sum_k d_k zeta(s + 1 + k, N), cut at the smallest term */
        acb_t aN; acb_init(aN); acb_set_ui(aN, (ulong)N);
        acb_zero(tail);
        double prev = INFINITY, smallest = INFINITY;      /* log2 */
        int settled = 0;
        for (slong k = 0; k <= M; k++) {
            acb_add_ui(sk, s, (ulong)(k + 1), ww);
            acb_hurwitz_zeta(t, sk, aN, ww);
            acb_mul(t, t, d + k, ww);
            double tm = pc_lmag(t);
            if (!isfinite(tm)) break;
            if (k > 4 && tm > prev) break;              /* asymptotic: stop at the least term */
            acb_add(tail, tail, t, ww);
            prev = tm; smallest = tm;
            if (tm <= pc_lmag(tail) - (double)ww) { settled = 1; break; }
        }
        (void)settled;
        acb_mul(tail, tail, K, ww);
        acb_add(R, sum, tail, wp);
        {
            mag_t m; mag_init(m);
            acb_get_mag(m, K);
            mag_mul_ui(m, m, 2);
            mag_t m2; mag_init(m2); pc_mag_add_2exp(m2, smallest);
            mag_mul(m, m, m2);
            acb_add_error_mag(R, m);
            mag_clear(m); mag_clear(m2);
        }
        ok = acb_is_finite(R) && isfinite(smallest);
        acb_clear(aN); acb_clear(one);
        _acb_vec_clear(e, M + 1); _acb_vec_clear(d, M + 1);
    }
out:
    acb_clear(s); acb_clear(term); acb_clear(sum); acb_clear(t); acb_clear(K);
    acb_clear(tail); acb_clear(sk);
    return ok;
}

/* One evaluation for nb_perturbed_ladder. */
static int pc_eval_cb(const void* ctx, slong wp, slong E, acb_t res, int* logc) {
    const PcSrc* s = (const PcSrc*)ctx;
    slong P = (slong)s->P, Q = P - 1;
    acb_ptr A = _acb_vec_init(P), B = _acb_vec_init(Q > 0 ? Q : 1);
    acb_t Z, t;
    acb_init(Z); acb_init(t);
    int ok = 0;
    *logc = 0;
    if (!pc_load(s, A, B, Z, wp)) goto out;
    for (slong j = 0; j < Q; j++) if (pc_nonpos_int(B + j)) goto out;   /* pole */
    for (slong i = 0; i < P; i++)
        if (pc_nonpos_int(A + i)) {                                     /* polynomial */
            acb_hypgeom_pfq(res, A, P, B, Q, Z, 0, wp);
            ok = 1;
            goto out;
        }
    if (acb_is_one(Z)) { ok = pc_unit(res, A, P, B, wp); goto out; }
    double az = pc_abs_d(Z);
    /* Two cost cuts, measured (3F2 at machine, 30 and 100 digits):
     *  - 3/4 < |z| <= 0.95: the series itself needs ~wp / -log2|z| <= 13.5 wp
     *    terms, while the ODE pays P series at |c0| = 3/4 for its initial state
     *    plus the walk -- 3F2(1/3, 2/3, 1; 3/2, 5/2; 9/10) at 30 digits 14 ms
     *    -> 0.5 ms. Past 0.95 the series' term count wins it back for the walk.
     *  - |z| >= 5/4 in the log case (two a's an integer apart): the connection
     *    formula needs the perturbation, (P + 1) E extra bits and two
     *    evaluations, while the walk out from |c0| = 3/4 (radially, |c| grows
     *    1.5x a step) needs neither; it is cheaper while |z| is below a few
     *    units, further at higher precision (z = -2: 40 -> 8 ms at 100 digits,
     *    the crossover |z| ~ 2.7 at machine precision, ~6 at 100 digits). */
    int logcase = 0;
    if (az >= PC_OUTER)
        for (slong h = 0; h < P && !logcase; h++)
            for (slong j = h + 1; j < P && !logcase; j++) {
                acb_sub(t, A + j, A + h, wp);
                if (acb_contains_int(t)) logcase = 1;
            }
    double ode_max = 1.5 + (double)wp / 96.0;
    if (az <= 0.95) {
        acb_hypgeom_pfq(res, A, P, B, Q, Z, 0, wp);
        ok = 1;
    } else if (az >= PC_OUTER && !(logcase && az <= ode_max)) {
        for (slong h = 0; h < P && !*logc; h++)
            for (slong j = h + 1; j < P && !*logc; j++) {
                acb_sub(t, A + j, A + h, wp);
                if (acb_contains_int(t)) *logc = 1;
            }
        slong wpe = wp;
        if (*logc) {
            /* (P + 1) E absorbs the cancelling eps^-(P-1) poles of the pi/sin
             * factors and the near-integer lower parameters (as in mg_eval_at);
             * the inputs are reloaded there so a rounded Rational is exact to
             * the perturbed precision. */
            wpe = wp + (P + 1) * E;
            if (!pc_load(s, A, B, Z, wpe)) goto out;
            acb_one(t); acb_mul_2exp_si(t, t, -E);
            for (slong j = 0; j < P; j++) {
                acb_t v; acb_init(v);
                acb_mul_si(v, t, j + 1, wpe);
                acb_add(A + j, A + j, v, wpe);
                acb_clear(v);
            }
        }
        pc_inverse(res, A, P, B, Z, wpe);
        ok = 1;
    } else {
        /* each step costs ~log2(n) bits of rounding and the state's growth
         * near z = 1 a few more: a margin so the first rung usually suffices */
        ok = pc_ode(res, A, P, B, Z, wp + 24);
    }
out:
    acb_clear(Z); acb_clear(t);
    _acb_vec_clear(A, P); _acb_vec_clear(B, Q > 0 ? Q : 1);
    return ok;
}

Expr* flint_num_pfq_continued(const Expr* const* a, size_t P, const Expr* const* b,
                              const Expr* z) {
    if (P < 2 || P > PC_MAXP) return NULL;
    long best = numeric_min_inexact_bits(z);
    for (size_t j = 0; j < P; j++) {
        long bj = numeric_min_inexact_bits(a[j]);
        if (bj > 0 && (best == 0 || bj < best)) best = bj;
    }
    for (size_t j = 0; j + 1 < P; j++) {
        long bj = numeric_min_inexact_bits(b[j]);
        if (bj > 0 && (best == 0 || bj < best)) best = bj;
    }
    if (best < 53) best = 53;
    PcSrc s; memset(&s, 0, sizeof s);
    s.P = P; s.a = a; s.b = b; s.z = z;
    acb_t R; acb_init(R);
    Expr* out = NULL;
    if (nb_perturbed_ladder(pc_eval_cb, &s, (slong)best, R)) {
        slong bits = nb_emit_bits(R, (slong)best);
        if (bits > 0) out = acb_to_expr(R, bits);
    }
    acb_clear(R);
    return out;
}

bool flint_pfq_continued_d(const double* ar, const double* ai, size_t P,
                           const double* br, const double* bi,
                           double zr, double zi, double* rr, double* ri) {
    if (P < 2 || P > PC_MAXP) return false;
    PcSrc s; memset(&s, 0, sizeof s);
    s.P = P; s.ar = ar; s.ai = ai; s.br = br; s.bi = bi; s.zr = zr; s.zi = zi;
    acb_t R; acb_init(R);
    bool ok = false;
    if (nb_perturbed_ladder(pc_eval_cb, &s, 53, R) && acb_is_finite(R) &&
        nb_emit_bits(R, 53) > 0) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        /* an imaginary ball around zero beside a certified real part is a real
         * value (acb_to_expr's rule) */
        *ri = (arb_contains_zero(acb_imagref(R)) && !arb_contains_zero(acb_realref(R)))
                  ? 0.0 : arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The certified hypergeometric evaluator                             */
/* ------------------------------------------------------------------ */
/* Every numeric hypergeometric value that a machine kernel cannot vouch for --
 * an argument above machine precision, a machine call the double kernel
 * declined (heavy cancellation, a terminating series of high degree, large
 * parameters), a result outside the double range -- is computed here, by arb,
 * and only ever returned with `outb` CERTIFIED bits. Mathilda has no
 * significance arithmetic: a machine-precision argument asks for a full
 * machine-precision answer, so the precision the series needs is found by
 * asking the ball, not by tracking the arguments' precision. The ladder starts
 * at outb + NB_GUARD and climbs by the measured shortfall (doubling when the
 * ball is not even finite: the cancellation overflowed the rung) up to
 * HC_MAX_WP; it never emits a value it could not certify -- such a call stays
 * unevaluated rather than printing digits nobody computed (issue #195: the
 * degree-700 polynomial 2F1(-700, 3/2; 5/2; 2 + I) cancels ~840 bits).
 *
 * The kernel per shape is arb's own, each with the transformations the plain
 * series lacks: acb_hypgeom_0f1 (Bessel asymptotics), acb_hypgeom_m (Kummer
 * and the large-|z| asymptotic series), acb_hypgeom_u, acb_hypgeom_2f1 (the
 * linear-fractional transformations and the degenerate cases), acb_hypgeom_pfq
 * for every other convergent or terminating series, and the p+1Fp analytic
 * continuation above (pc_eval) for p = q + 1 >= 3 off the unit disc. */

#define HC_MAX_WP 65536

typedef struct {
    int kind;                       /* FLINT_HYP_PFQ or FLINT_HYP_U          */
    int reg;                        /* divide by prod Gamma(b_j) (limit at poles) */
    size_t p, q;
    const Expr* const* a; const Expr* const* b; const Expr* z;   /* Expr source */
    const double *ar, *ai, *br, *bi; double zr, zi;              /* or doubles  */
} HcSrc;

static int hc_load(const HcSrc* s, acb_ptr A, acb_ptr B, acb_t Z, slong wp) {
    if (s->z) {
        for (size_t i = 0; i < s->p; i++) if (!expr_to_acb(s->a[i], A + i, wp)) return 0;
        for (size_t j = 0; j < s->q; j++) if (!expr_to_acb(s->b[j], B + j, wp)) return 0;
        return expr_to_acb(s->z, Z, wp);
    }
    for (size_t i = 0; i < s->p; i++) acb_set_d_d(A + i, s->ar[i], s->ai ? s->ai[i] : 0.0);
    for (size_t j = 0; j < s->q; j++) acb_set_d_d(B + j, s->br[j], s->bi ? s->bi[j] : 0.0);
    acb_set_d_d(Z, s->zr, s->zi);   /* -0. is 0: a cut point is taken from below */
    return 1;
}

/* p+1Fp, p >= 2, non-terminating, off the disc |z| <= 3/4: the continuation. */
static int hc_needs_continuation(const HcSrc* s, acb_srcptr A, const acb_t Z) {
    if (s->kind != FLINT_HYP_PFQ || s->p != s->q + 1 || s->q < 2) return 0;
    for (size_t i = 0; i < s->p; i++) if (pc_nonpos_int(A + i)) return 0;
    return pc_abs_d(Z) > PC_INNER;
}

/* One evaluation at working precision wp; 0 when the inputs are not numbers or
 * the shape has no kernel (p > q + 1 not terminating). */
static int hc_eval(const HcSrc* s, acb_t R, slong wp) {
    size_t p = s->p, q = s->q;
    acb_ptr A = _acb_vec_init((slong)(p ? p : 1));
    acb_ptr B = _acb_vec_init((slong)(q ? q : 1));
    acb_t Z; acb_init(Z);
    int ok = 0;
    if (!hc_load(s, A, B, Z, wp)) goto out;
    if (s->kind == FLINT_HYP_U) {
        if (p != 1 || q != 1) goto out;
        acb_hypgeom_u(R, A, B, Z, wp);
        ok = 1; goto out;
    }
    if (p == 0 && q == 1)      acb_hypgeom_0f1(R, B, Z, s->reg, wp);
    else if (p == 1 && q == 1) {
        /* acb_hypgeom_m prefers its large-|z| asymptotic expansion, whose error
         * bound fails for a large b: 1F1(1; 466.5; -307.39) at 132 bits came
         * back after ~1 s with no correct bit, at every rung below ~500 bits.
         * While |z| <= |b| the series (with Kummer's transformation for
         * Re z < 0) is short and converges geometrically: 0.3 ms. */
        if (pc_abs_d(Z) <= pc_abs_d(B)) acb_hypgeom_m_1f1(R, A, B, Z, s->reg, wp);
        else acb_hypgeom_m(R, A, B, Z, s->reg, wp);
    }
    else if (p == 2 && q == 1)
        acb_hypgeom_2f1(R, A, A + 1, B, Z, s->reg ? ACB_HYPGEOM_2F1_REGULARIZED : 0, wp);
    else if (hc_needs_continuation(s, A, Z)) {
        PcSrc ps; memset(&ps, 0, sizeof ps);
        ps.P = p; ps.a = s->a; ps.b = s->b; ps.z = s->z;
        ps.ar = s->ar; ps.ai = s->ai; ps.br = s->br; ps.bi = s->bi; ps.zr = s->zr; ps.zi = s->zi;
        /* the continuation runs its own certifying ladder at wp - NB_GUARD bits */
        if (!nb_perturbed_ladder(pc_eval_cb, &ps, wp - NB_GUARD, R)) goto out;
        if (s->reg) {
            acb_t g; acb_init(g);
            for (size_t j = 0; j < q; j++) { acb_rgamma(g, B + j, wp); acb_mul(R, R, g, wp); }
            acb_clear(g);
        }
    } else {
        int term = 0;
        for (size_t i = 0; i < p; i++) term |= pc_nonpos_int(A + i);
        if (p > q + 1 && !term) goto out;            /* divergent: no value */
        acb_hypgeom_pfq(R, A, (slong)p, B, (slong)q, Z, s->reg, wp);
    }
    ok = 1;
out:
    _acb_vec_clear(A, (slong)(p ? p : 1));
    _acb_vec_clear(B, (slong)(q ? q : 1));
    acb_clear(Z);
    return ok;
}

/* The ladder: 1 with R certified to outb + 4 relative bits (or exactly zero, or
 * a ball around zero whose radius is below 2^-(outb + 1100), i.e. a zero at
 * every precision a caller can print), 0 otherwise. */
/* log2 of the largest term of a TERMINATING pFq series (some a_i a
 * non-positive integer), from the parameters' double values: a terminating
 * series' value is a sum whose cancellation is at most (log2 of its largest
 * term) - (log2 of its value), so starting the ladder that many bits up saves
 * the rungs that only measure it (2F1(-700, 3/2; 5/2; 2 + I): terms to 2^1176,
 * two rungs -> one). 0 when the series does not terminate or the estimate is
 * not available; never more than HC_MAX_WP. */
static double hc_term_peak_log2(const HcSrc* s, acb_srcptr A, acb_srcptr B, const acb_t Z) {
    if (s->kind != FLINT_HYP_PFQ) return 0.0;
    double n = -1.0;
    for (size_t i = 0; i < s->p; i++)
        if (pc_nonpos_int(A + i)) {
            double m = -pc_mid_d(acb_realref(A + i));
            if (n < 0.0 || m < n) n = m;
        }
    if (n < 1.0 || n > 1e6) return 0.0;
    double lz = log2(pc_abs_d(Z)), lt = 0.0, peak = 0.0;
    for (double k = 0.0; k < n; k += 1.0) {
        double l = lz - log2(k + 1.0);
        for (size_t i = 0; i < s->p; i++) {
            double re = pc_mid_d(acb_realref(A + i)) + k, im = pc_mid_d(acb_imagref(A + i));
            l += 0.5 * log2(re * re + im * im);
        }
        for (size_t j = 0; j < s->q; j++) {
            double re = pc_mid_d(acb_realref(B + j)) + k, im = pc_mid_d(acb_imagref(B + j));
            l -= 0.5 * log2(re * re + im * im);
        }
        if (!isfinite(l)) return 0.0;
        lt += l;
        if (lt > peak) peak = lt;
    }
    return peak < (double)HC_MAX_WP ? peak : (double)HC_MAX_WP;
}

static int hc_run(const HcSrc* s, slong outb, acb_t R) {
    slong want = outb + 4;
    slong wp = outb + NB_GUARD;
    {
        /* a terminating series: start where its cancellation will be */
        size_t p = s->p, q = s->q;
        acb_ptr A = _acb_vec_init((slong)(p ? p : 1));
        acb_ptr B = _acb_vec_init((slong)(q ? q : 1));
        acb_t Z; acb_init(Z);
        if (hc_load(s, A, B, Z, 64)) wp += (slong)hc_term_peak_log2(s, A, B, Z);
        _acb_vec_clear(A, (slong)(p ? p : 1)); _acb_vec_clear(B, (slong)(q ? q : 1));
        acb_clear(Z);
    }
    int blowups = 0;
    while (wp <= HC_MAX_WP) {
        if (!hc_eval(s, R, wp)) return 0;
        if (!acb_is_finite(R)) {
            /* a ball that blew up (a Gamma factor near a pole at low precision,
             * a transformation's cancelling pieces): climb a few times; the
             * callers have excluded the genuine poles, so a value that stays
             * infinite is no value */
            if (++blowups > 5) return 0;
            wp *= 2;
            continue;
        }
        if (acb_is_exact(R) && acb_is_zero(R)) return 1;
        if (acb_contains_zero(R)) {
            if (mag_cmp_2exp_si(arb_radref(acb_realref(R)), -(outb + 1100)) < 0 &&
                mag_cmp_2exp_si(arb_radref(acb_imagref(R)), -(outb + 1100)) < 0) return 1;
            wp *= 2;
            continue;
        }
        slong acc = acb_rel_accuracy_bits(R);
        if (acc >= want) return 1;
        slong next = wp + (want - acc) + NB_GUARD;
        if (next < wp + wp / 4) next = wp + wp / 4;
        wp = next;
    }
    return 0;
}

static long hc_gov_bits(const HcSrc* s) {
    long best = numeric_min_inexact_bits(s->z);
    for (size_t i = 0; i < s->p; i++) {
        long b = numeric_min_inexact_bits(s->a[i]);
        if (b > 0 && (best == 0 || b < best)) best = b;
    }
    for (size_t j = 0; j < s->q; j++) {
        long b = numeric_min_inexact_bits(s->b[j]);
        if (b > 0 && (best == 0 || b < best)) best = b;
    }
    return best < 53 ? 53 : best;
}

Expr* flint_num_hyp_certified(int kind, int reg, const Expr* const* a, size_t p,
                              const Expr* const* b, size_t q, const Expr* z) {
    if (p > 32 || q > 32) return NULL;
    HcSrc s; memset(&s, 0, sizeof s);
    s.kind = kind; s.reg = reg; s.p = p; s.q = q; s.a = a; s.b = b; s.z = z;
    slong outb = (slong)hc_gov_bits(&s);
    acb_t R; acb_init(R);
    Expr* out = NULL;
    if (hc_run(&s, outb, R)) {
        if (acb_contains_zero(R)) acb_zero(R);
        out = acb_to_expr(R, outb);
        /* past MPFR's exponent range: Overflow[], announced (General::ovfl),
         * as Exp[2.*^150] is -- acb_to_expr's Overflow[] is silent */
        if (out && out->type == EXPR_FUNCTION && out->data.function.head->type == EXPR_SYMBOL &&
            out->data.function.head->data.symbol.name == SYM_Overflow) {
            expr_free(out);
            Expr* inf = expr_new_mpfr_bits(53);
            mpfr_set_inf(inf->data.mpfr, arf_sgn(arb_midref(acb_realref(R))) < 0 ? -1 : 1);
            out = numeric_sanitize_nonfinite(inf);
        }
        if (out && outb <= 53) out = numeric_lower_mpfr_to_machine(out);
    }
    acb_clear(R);
    return out;
}

bool flint_hyp_certified_d(int kind, int reg, const double* ar, const double* ai, size_t p,
                           const double* br, const double* bi, size_t q,
                           double zr, double zi, double* rr, double* ri) {
    if (p > 32 || q > 32) return false;
    HcSrc s; memset(&s, 0, sizeof s);
    s.kind = kind; s.reg = reg; s.p = p; s.q = q;
    s.ar = ar; s.ai = ai; s.br = br; s.bi = bi; s.zr = zr; s.zi = zi;
    acb_t R; acb_init(R);
    bool ok = false;
    if (hc_run(&s, 53, R)) {
        if (acb_contains_zero(R)) acb_zero(R);
        /* an imaginary ball around zero beside a certified real part is a real
         * value (acb_to_expr's rule) */
        double vr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        double vi = arb_contains_zero(acb_imagref(R)) ? 0.0
                  : arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        /* the machine surfaces carry normal doubles only (numeric tower
         * policy): a value past either end of the range is the MPFR
         * caller's -- flint_num_hyp_certified -- to answer */
        ok = isfinite(vr) && isfinite(vi) &&
             (vr == 0.0 || fabs(vr) >= DBL_MIN) && (vi == 0.0 || fabs(vi) >= DBL_MIN);
        if (ok) { *rr = vr; *ri = vi; }
    }
    acb_clear(R);
    return ok;
}

Expr* flint_num_meijerg(const Expr* const* a, size_t n, size_t p,
                        const Expr* const* b, size_t m, size_t q,
                        const Expr* z, const Expr* r) {
    if (n > p || m > q) return NULL;
    long best = numeric_min_inexact_bits(z);
    if (r) { long br = numeric_min_inexact_bits(r); if (br > 0 && (best == 0 || br < best)) best = br; }
    for (size_t j = 0; j < p; j++) {
        long bj = numeric_min_inexact_bits(a[j]);
        if (bj > 0 && (best == 0 || bj < best)) best = bj;
    }
    for (size_t j = 0; j < q; j++) {
        long bj = numeric_min_inexact_bits(b[j]);
        if (bj > 0 && (best == 0 || bj < best)) best = bj;
    }
    if (best < 53) best = 53;
    MgSrc s; memset(&s, 0, sizeof s);
    s.n = n; s.p = p; s.m = m; s.q = q; s.a = a; s.b = b; s.z = z; s.r = r;
    acb_t R; acb_init(R);
    Expr* out = NULL;
    if (mg_run(&s, (slong)best, R)) {
        slong bits = nb_emit_bits(R, (slong)best);
        if (bits > 0) out = acb_to_expr(R, bits);
    }
    acb_clear(R);
    return out;
}

bool flint_mg_eval_d(const double* ar, const double* ai, size_t n, size_t p,
                     const double* br, const double* bi, size_t m, size_t q,
                     double r, double zr, double zi,
                     double* rr, double* ri, bool* is_c) {
    if (n > p || m > q) return false;
    MgSrc s; memset(&s, 0, sizeof s);
    s.n = n; s.p = p; s.m = m; s.q = q;
    s.ar = ar; s.ai = ai; s.br = br; s.bi = bi; s.r_d = r; s.zr = zr; s.zi = zi;
    acb_t R; acb_init(R);
    bool ok = false;
    if (mg_run(&s, 53, R)) {
        *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
        *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
        *is_c = !arb_is_zero(acb_imagref(R));
        ok = isfinite(*rr) && isfinite(*ri);
    }
    acb_clear(R);
    return ok;
}

/* Hardy's Z function and the Riemann-Siegel theta function of the Riemann zeta
 * function (G = chi = NULL), one term of the series (len = 1). */
static void nb_hardy_z(acb_t r, const acb_t t, slong prec) {
    acb_dirichlet_hardy_z(r, t, NULL, NULL, 1, prec);
}
static void nb_hardy_theta(acb_t r, const acb_t t, slong prec) {
    acb_dirichlet_hardy_theta(r, t, NULL, NULL, 1, prec);
}

Expr* flint_num_hardy(const Expr* t, int theta) {
    return nb_eval1(t, theta ? nb_hardy_theta : nb_hardy_z);
}

/* The machine twin: t = tr + i ti loaded exactly, evaluated with the same
 * precision ladder as nb_eval at a 53-bit target, rounded to doubles.  Z(t)
 * near one of its zeros comes back as a tight ball around zero, accepted as
 * nb_should_retry accepts it. */
bool flint_hardy_d(int theta, double tr, double ti, double* rr, double* ri) {
    if (!isfinite(tr) || !isfinite(ti)) return false;
    acb_t T, R;
    acb_init(T); acb_init(R);
    arb_set_d(acb_realref(T), tr);
    arb_set_d(acb_imagref(T), ti);
    bool ok = false;
    bool stopped = false, prot = nb_ladder_begin(53);
    for (int attempt = 0; ; attempt++) {
        if (nb_ladder_stop(&stopped)) break;
        slong wp = (53 + NB_GUARD) << attempt;
        if (theta) nb_hardy_theta(R, T, wp); else nb_hardy_z(R, T, wp);
        if (nb_should_retry(R, 53, attempt)) continue;
        /* A machine double claims ~53 bits: a ball known to only a few bits
         * (Z at t = 1e50, where arb's Riemann-Siegel error bound swamps the
         * value, came back 9*10^40) is declined, not emitted (RiemannSiegelZ#1
         * of the 2026-11 audit). */
        if (nb_emit_bits(R, 53) >= 50) {
            *rr = arf_get_d(arb_midref(acb_realref(R)), ARF_RND_NEAR);
            *ri = arf_get_d(arb_midref(acb_imagref(R)), ARF_RND_NEAR);
            ok = isfinite(*rr) && isfinite(*ri);
        }
        break;
    }
    acb_clear(T); acb_clear(R);
    nb_ladder_end(prot, stopped);
    return ok;
}

/* x_i loaded exactly: (hi + lo) + i (hi + lo) needs at most ~2 * 53 bits plus
 * the exponent gap, well inside the working precision. */
static void mg_laurent_load(acb_t X, const double* x, slong prec) {
    arb_t t; arb_init(t);
    arb_set_d(acb_realref(X), x[0]); arb_set_d(t, x[1]);
    arb_add(acb_realref(X), acb_realref(X), t, prec);
    arb_set_d(acb_imagref(X), x[2]); arb_set_d(t, x[3]);
    arb_add(acb_imagref(X), acb_imagref(X), t, prec);
    arb_clear(t);
}

static int mg_laurent_is_pole(const double* x) {
    return x[1] == 0.0 && x[2] == 0.0 && x[3] == 0.0 && x[0] <= 0.0 && x[0] == floor(x[0]);
}

/* The midpoint of c as a double-double pair. */
static void arb_to_dd(const arb_t c, double* hi, double* lo) {
    arf_t r; arf_init(r);
    *hi = arf_get_d(arb_midref(c), ARF_RND_NEAR);
    arf_set_d(r, *hi);
    arf_sub(r, arb_midref(c), r, ARF_PREC_EXACT, ARF_RND_NEAR);
    *lo = arf_get_d(r, ARF_RND_NEAR);
    arf_clear(r);
}

bool flint_mg_laurent(size_t nf, const double* x, const int* s, const int* e,
                      size_t T, long* v, double* out) {
    if (T == 0) return false;
    /* F = Dn / Nm with Dn the product of 1/Gamma over e = -1 and Nm the
     * product of 1/Gamma over e = +1: both entire in eps, so only their known
     * zero orders (one per pole argument) need dividing out. */
    slong zn = 0, zd = 0;
    for (size_t i = 0; i < nf; i++)
        if (mg_laurent_is_pole(x + 4 * i)) { if (e[i] > 0) zn++; else zd++; }
    slong lenN = (slong)T + zn, lenD = (slong)T + zd;
    bool ok = false;
    for (slong prec = 192; prec <= 768 && !ok; prec *= 2) {
        acb_poly_t h, t, Nm, Dn, F;
        acb_poly_init(h); acb_poly_init(t); acb_poly_init(Nm); acb_poly_init(Dn);
        acb_poly_init(F);
        acb_t X; acb_init(X);
        acb_poly_one(Nm); acb_poly_one(Dn);
        for (size_t i = 0; i < nf; i++) {
            mg_laurent_load(X, x + 4 * i, prec);
            acb_poly_zero(h);
            acb_poly_set_coeff_acb(h, 0, X);
            acb_poly_set_coeff_si(h, 1, s[i] > 0 ? 1 : -1);
            slong len = e[i] > 0 ? lenN : lenD;
            acb_poly_rgamma_series(t, h, len, prec);
            if (mg_laurent_is_pole(x + 4 * i))                /* exact zero at eps = 0 */
                acb_zero(t->coeffs + 0);
            if (e[i] > 0) acb_poly_mullow(Nm, Nm, t, len, prec);
            else          acb_poly_mullow(Dn, Dn, t, len, prec);
        }
        acb_poly_shift_right(Nm, Nm, zn);
        acb_poly_shift_right(Dn, Dn, zd);
        bool good = acb_poly_length(Nm) > 0 && !acb_contains_zero(Nm->coeffs + 0);
        if (good) {
            acb_poly_div_series(F, Dn, Nm, (slong)T, prec);
            /* Every coefficient to >= 110 bits, or negligible beside the largest. */
            arb_t a, big; arb_init(a); arb_init(big);
            arb_zero(big);
            for (slong k = 0; k < (slong)T; k++) {
                acb_t c; acb_init(c);
                acb_poly_get_coeff_acb(c, F, k);
                acb_abs(a, c, 64);
                arb_max(big, big, a, 64);
                acb_clear(c);
            }
            for (slong k = 0; k < (slong)T && good; k++) {
                acb_t c; acb_init(c);
                acb_poly_get_coeff_acb(c, F, k);
                if (!acb_is_finite(c)) good = false;
                else if (!acb_is_exact(c) && acb_rel_accuracy_bits(c) < 110) {
                    mag_t rad, lim; mag_init(rad); mag_init(lim);
                    mag_hypot(rad, arb_radref(acb_realref(c)), arb_radref(acb_imagref(c)));
                    arb_get_mag(lim, big);
                    mag_mul_2exp_si(lim, lim, -115);
                    if (mag_cmp(rad, lim) > 0) good = false;
                    mag_clear(rad); mag_clear(lim);
                }
                if (good) {
                    arb_to_dd(acb_realref(c), &out[4 * k + 0], &out[4 * k + 1]);
                    arb_to_dd(acb_imagref(c), &out[4 * k + 2], &out[4 * k + 3]);
                }
                acb_clear(c);
            }
            arb_clear(a); arb_clear(big);
            ok = good;
        }
        acb_clear(X);
        acb_poly_clear(h); acb_poly_clear(t); acb_poly_clear(Nm); acb_poly_clear(Dn);
        acb_poly_clear(F);
    }
    *v = (long)(zd - zn);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  FLINT` context builtins                                            */
/* ------------------------------------------------------------------ */

static Expr* builtin_flint_zeta(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return flint_num_zeta(res->data.function.args[0]);
}

static Expr* builtin_flint_hurwitzzeta(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return flint_num_hurwitz_zeta(res->data.function.args[0],
                                  res->data.function.args[1]);
}

static Expr* builtin_flint_polygamma(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return flint_num_polygamma(res->data.function.args[0],
                               res->data.function.args[1]);
}

static Expr* builtin_flint_stieltjes(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n == 1) return flint_num_stieltjes(res->data.function.args[0], NULL);
    if (n == 2) return flint_num_stieltjes(res->data.function.args[0],
                                           res->data.function.args[1]);
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Certified signs of an exact numeric constant (flint_cert_parts_sign)*/
/* ------------------------------------------------------------------ */

#define CERT_MAX_DEPTH 256

/* Optional variable binding for flint_cert_eval_real (root_trans.c): while set,
 * the symbol g_cert_var is part of the supported language and evaluates to the
 * real ball g_cert_ball, so cert_eval becomes a rigorous INTERVAL evaluator of
 * a univariate expression over that ball.  cert_eval never calls back into the
 * evaluator, so the binding cannot leak into a nested call. */
static const char*      g_cert_var  = NULL;
static const arb_struct* g_cert_ball = NULL;

static const char* cert_head(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return NULL;
    const Expr* h = e->data.function.head;
    return (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
}

static bool cert_is_constant_symbol(const char* s) {
    return s == SYM_Pi || s == SYM_E || s == SYM_EulerGamma || s == SYM_Catalan
        || s == SYM_GoldenRatio || s == SYM_Degree || s == SYM_Khinchin
        || s == SYM_Glaisher;
}

static bool cert_is_int_like(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT;
}

static bool cert_is_rational_leaf(const Expr* e) {
    if (cert_is_int_like(e)) return true;
    return cert_head(e) == SYM_Rational && e->data.function.arg_count == 2
        && cert_is_int_like(e->data.function.args[0])
        && cert_is_int_like(e->data.function.args[1]);
}

/* Pure structural pre-pass (no arithmetic): is every node of `e` in the
 * supported constant language?  This is the cheap prefilter — a free symbol or
 * an inexact leaf anywhere is found by pointer compares before any ball is
 * computed, so the hot path (Abs[x], Sign[a b], ...) pays only a short walk. */
static bool cert_supported(const Expr* e, int depth) {
    if (depth > CERT_MAX_DEPTH) return false;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: return true;
        case EXPR_SYMBOL:
            return cert_is_constant_symbol(e->data.symbol.name)
                || (g_cert_var && e->data.symbol.name == g_cert_var);
        case EXPR_FUNCTION: break;
        default: return false;            /* Real / MPFR / String / ... */
    }
    const char* h = cert_head(e);
    if (!h) return false;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Rational) return cert_is_rational_leaf(e);
    if (h == SYM_Complex)
        return n == 2 && cert_is_rational_leaf(e->data.function.args[0])
                      && cert_is_rational_leaf(e->data.function.args[1]);
    if (h == SYM_Plus || h == SYM_Times) { if (n == 0) return false; }
    else if (h == SYM_Power || (h == SYM_Log && n == 2)) { if (n != 2) return false; }
    else if (h == SYM_Sqrt || h == SYM_Exp || h == SYM_Log
          || h == SYM_Sin || h == SYM_Cos || h == SYM_Tan
          || h == SYM_Cot || h == SYM_Sec || h == SYM_Csc
          || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh
          || h == SYM_Coth || h == SYM_Sech || h == SYM_Csch
          || h == SYM_ArcSin || h == SYM_ArcCos || h == SYM_ArcTan
          || h == SYM_ArcSinh || h == SYM_ArcCosh || h == SYM_ArcTanh
          || h == SYM_Gamma || h == SYM_Erf || h == SYM_Erfc
          || h == SYM_Abs || h == SYM_Re || h == SYM_Im || h == SYM_Conjugate) {
        if (n != 1) return false;
    } else {
        return false;
    }
    for (size_t i = 0; i < n; i++)
        if (!cert_supported(e->data.function.args[i], depth + 1)) return false;
    return true;
}

static void cert_set_real(acb_t out, const arb_t r) {
    arb_set(acb_realref(out), r);
    arb_zero(acb_imagref(out));
}

/* ArcSin / ArcCos / ArcTanh / ArcCosh of an EXACTLY real x lying on the
 * function's real-axis cut (|x| > 1, resp. x < 1 for ArcCosh), with the
 * values the evaluator gives there (N[ArcTanh[2]] = 0.549 - 1.571 I):
 *     ArcTanh[x] = ArcTanh[1/x] - Sign[x] I Pi/2          (|x| > 1)
 *     ArcSin[x]  = Sign[x] (Pi/2 - I ArcCosh[|x|])         (|x| > 1)
 *     ArcCos[x]  = Pi/2 - ArcSin[x]                        (|x| > 1)
 *     ArcCosh[x] = I ArcCos[x]                             (-1 <= x < 1)
 *                = ArcCosh[-x] + I Pi                      (x < -1)
 * Like cert_log on the negative axis, the side of the cut is a convention,
 * not an approximation; a ball that is not certifiably off the domain's
 * boundary (|x| = 1, x = -1) is refused.  Without this, Re[ArcTanh[2]] (a
 * principal-value residue) stayed unevaluated.  Returns 1 on success. */
static int cert_real_on_cut(acb_t out, const char* h, const arb_t x, slong prec) {
    arb_t a, t; arb_init(a); arb_init(t);
    int ok = 0;
    if (h == SYM_ArcCosh) {
        arb_add_ui(a, x, 1, prec);                    /* x + 1 */
        arb_sub_ui(t, x, 1, prec);                    /* x - 1 */
        if (arb_is_negative(t) && arb_is_nonnegative(a)) {        /* -1 <= x < 1 */
            arb_zero(acb_realref(out));
            arb_acos(acb_imagref(out), x, prec);
            ok = 1;
        } else if (arb_is_negative(a)) {                          /* x < -1 */
            arb_neg(t, x);
            arb_acosh(acb_realref(out), t, prec);
            arb_const_pi(acb_imagref(out), prec);
            ok = 1;
        }
    } else {
        arb_abs(a, x);
        arb_sub_ui(t, a, 1, prec);
        int sx = arb_is_positive(x) ? 1 : arb_is_negative(x) ? -1 : 0;
        if (arb_is_positive(t) && sx != 0) {                      /* |x| > 1 */
            if (h == SYM_ArcTanh) {
                arb_inv(t, x, prec);
                arb_atanh(acb_realref(out), t, prec);
                arb_const_pi(acb_imagref(out), prec);
                arb_mul_2exp_si(acb_imagref(out), acb_imagref(out), -1);
                if (sx > 0) arb_neg(acb_imagref(out), acb_imagref(out));
            } else {
                arb_acosh(t, a, prec);                            /* ArcCosh[|x|] */
                arb_const_pi(acb_realref(out), prec);
                arb_mul_2exp_si(acb_realref(out), acb_realref(out), -1);
                arb_neg(acb_imagref(out), t);                     /* ArcSin[|x|] */
                if (sx < 0) acb_neg(out, out);
                if (h == SYM_ArcCos) {                            /* Pi/2 - ArcSin */
                    acb_neg(out, out);
                    arb_const_pi(t, prec);
                    arb_mul_2exp_si(t, t, -1);
                    arb_add(acb_realref(out), acb_realref(out), t, prec);
                }
            }
            ok = 1;
        }
    }
    arb_clear(a); arb_clear(t);
    return ok;
}

/* Principal Log with a branch-cut guard.  On the cut itself (Im exactly 0,
 * Re certified < 0) the value is Log|z| + I Pi, Mathematica's convention; a
 * ball that merely touches the closed negative real axis is refused. */
static int cert_log(acb_t out, const acb_t z, slong prec) {
    const arb_struct* re = acb_realref(z);
    const arb_struct* im = acb_imagref(z);
    if (arb_is_zero(im)) {
        arb_t t; arb_init(t);
        int ok = 1;
        if (arb_is_positive(re)) {
            arb_log(t, re, prec);
            cert_set_real(out, t);
        } else if (arb_is_negative(re)) {
            arb_neg(t, re);
            arb_log(acb_realref(out), t, prec);
            arb_const_pi(acb_imagref(out), prec);
        } else ok = 0;
        arb_clear(t);
        return ok;
    }
    if (arb_is_positive(re) || !arb_contains_zero(im)) {
        acb_log(out, z, prec);
        return acb_is_finite(out);
    }
    return 0;
}

static int cert_eval(const Expr* e, acb_t out, slong prec);

/* base^x.  Integer x by exact repeated multiplication; a positive real base
 * with a real exponent via arb_pow (real result, exact-zero imaginary part);
 * an exactly-negative real base with exponent p/2 as |b|^(p/2) * I^p (keeps
 * the zero part exactly zero); otherwise Exp[x Log[b]] with the guarded Log. */
static int cert_power(const Expr* e, acb_t out, slong prec) {
    const Expr* be = e->data.function.args[0];
    const Expr* xe = e->data.function.args[1];
    acb_t b, x;
    acb_init(b); acb_init(x);
    int ok = 0;
    if (cert_is_int_like(xe)) {
        if (!cert_eval(be, b, prec)) goto done;
        fmpz_t n; fmpz_init(n);
        expr_to_fmpz(xe, n);
        if (fmpz_sgn(n) < 0 && acb_contains_zero(b)) { fmpz_clear(n); goto done; }
        if (arb_is_zero(acb_imagref(b))) {
            arb_t r; arb_init(r);
            arb_pow_fmpz(r, acb_realref(b), n, prec);
            cert_set_real(out, r);
            arb_clear(r);
        } else {
            acb_pow_fmpz(out, b, n, prec);
        }
        fmpz_clear(n);
        ok = acb_is_finite(out);
        goto done;
    }
    if (be->type == EXPR_SYMBOL && be->data.symbol.name == SYM_E) {
        if (!cert_eval(xe, x, prec)) goto done;
        if (arb_is_zero(acb_imagref(x))) {
            arb_t r; arb_init(r);
            arb_exp(r, acb_realref(x), prec);
            cert_set_real(out, r);
            arb_clear(r);
        } else acb_exp(out, x, prec);
        ok = acb_is_finite(out);
        goto done;
    }
    if (!cert_eval(be, b, prec) || !cert_eval(xe, x, prec)) goto done;
    if (arb_is_zero(acb_imagref(b)) && arb_is_zero(acb_imagref(x))) {
        if (arb_is_positive(acb_realref(b))) {
            arb_t r; arb_init(r);
            arb_pow(r, acb_realref(b), acb_realref(x), prec);
            cert_set_real(out, r);
            arb_clear(r);
            ok = acb_is_finite(out);
            goto done;
        }
        /* Exactly negative base, exponent p/2: |b|^(p/2) * I^p. */
        if (arb_is_negative(acb_realref(b)) && cert_head(xe) == SYM_Rational
            && xe->data.function.args[1]->type == EXPR_INTEGER
            && xe->data.function.args[1]->data.integer == 2
            && xe->data.function.args[0]->type == EXPR_INTEGER) {
            int64_t p = xe->data.function.args[0]->data.integer;
            arb_t r; arb_init(r);
            arb_neg(r, acb_realref(b));
            arb_pow(r, r, acb_realref(x), prec);
            int k = (int)(((p % 4) + 4) % 4);       /* I^p, p odd: I or -I */
            arb_zero(acb_realref(out));
            if (k == 1) arb_set(acb_imagref(out), r);
            else        arb_neg(acb_imagref(out), r);
            arb_clear(r);
            ok = acb_is_finite(out);
            goto done;
        }
    }
    if (acb_contains_zero(b)) goto done;
    {
        acb_t L; acb_init(L);
        if (cert_log(L, b, prec)) {
            acb_mul(L, L, x, prec);
            acb_exp(out, L, prec);
            ok = acb_is_finite(out);
        }
        acb_clear(L);
    }
done:
    acb_clear(b); acb_clear(x);
    return ok;
}

/* One-argument function application f(z).  Real-analytic heads take the arb
 * path on a real ball so the imaginary part stays EXACTLY zero (that exact
 * zero is what certifies realness downstream). */
static int cert_unary(const char* h, acb_t out, const acb_t z, slong prec) {
    bool real = arb_is_zero(acb_imagref(z)) != 0;
    const arb_struct* x = acb_realref(z);
    arb_t r; arb_init(r);
    int ok = 1;
#define CERT_RC(arbf, acbf) do { \
        if (real) { arbf(r, x, prec); cert_set_real(out, r); } \
        else acbf(out, z, prec); } while (0)
    if      (h == SYM_Exp)  CERT_RC(arb_exp,  acb_exp);
    else if (h == SYM_Sin)  CERT_RC(arb_sin,  acb_sin);
    else if (h == SYM_Cos)  CERT_RC(arb_cos,  acb_cos);
    else if (h == SYM_Tan)  CERT_RC(arb_tan,  acb_tan);
    else if (h == SYM_Cot)  CERT_RC(arb_cot,  acb_cot);
    else if (h == SYM_Sec)  CERT_RC(arb_sec,  acb_sec);
    else if (h == SYM_Csc)  CERT_RC(arb_csc,  acb_csc);
    else if (h == SYM_Sinh) CERT_RC(arb_sinh, acb_sinh);
    else if (h == SYM_Cosh) CERT_RC(arb_cosh, acb_cosh);
    else if (h == SYM_Tanh) CERT_RC(arb_tanh, acb_tanh);
    else if (h == SYM_Coth) CERT_RC(arb_coth, acb_coth);
    else if (h == SYM_Sech) CERT_RC(arb_sech, acb_sech);
    else if (h == SYM_Csch) CERT_RC(arb_csch, acb_csch);
    else if (h == SYM_Gamma) CERT_RC(arb_gamma, acb_gamma);
    else if (h == SYM_Erf)  {
        if (real) { arb_hypgeom_erf(r, x, prec); cert_set_real(out, r); }
        else acb_hypgeom_erf(out, z, prec);
    } else if (h == SYM_Erfc) {
        if (real) { arb_hypgeom_erfc(r, x, prec); cert_set_real(out, r); }
        else acb_hypgeom_erfc(out, z, prec);
    } else if (h == SYM_Log || h == SYM_Sqrt) {
        acb_t L; acb_init(L);
        ok = cert_log(L, z, prec);
        if (ok && h == SYM_Sqrt) {
            if (real && arb_is_positive(x)) { arb_sqrt(r, x, prec); cert_set_real(out, r); }
            else if (real) {                       /* exactly negative: I Sqrt[-x] */
                arb_neg(r, x); arb_sqrt(r, r, prec);
                arb_zero(acb_realref(out)); arb_set(acb_imagref(out), r);
            } else acb_sqrt(out, z, prec);        /* off the cut: principal */
        } else if (ok) acb_set(out, L);
        acb_clear(L);
    }
    /* Inverse functions: only where the ball provably avoids the cut. */
    else if (h == SYM_ArcTan || h == SYM_ArcSinh) {    /* cuts on the imaginary axis */
        if (real) {
            if (h == SYM_ArcTan) arb_atan(r, x, prec); else arb_asinh(r, x, prec);
            cert_set_real(out, r);
        } else if (!arb_contains_zero(x)) {
            if (h == SYM_ArcTan) acb_atan(out, z, prec); else acb_asinh(out, z, prec);
        } else ok = 0;
    } else if (h == SYM_ArcSin || h == SYM_ArcCos || h == SYM_ArcTanh || h == SYM_ArcCosh) {
        /* cuts on the real axis: real input strictly inside the domain, or a
         * ball that excludes the real axis altogether. */
        if (real) {
            arb_t a; arb_init(a);
            if (h == SYM_ArcCosh) {
                arb_sub_ui(a, x, 1, prec);
                ok = arb_is_positive(a);
                if (ok) arb_acosh(r, x, prec);
            } else {
                arb_abs(a, x);
                arb_sub_ui(a, a, 1, prec);
                ok = arb_is_negative(a);
                if (ok) {
                    if (h == SYM_ArcSin)      arb_asin(r, x, prec);
                    else if (h == SYM_ArcCos) arb_acos(r, x, prec);
                    else                      arb_atanh(r, x, prec);
                }
            }
            arb_clear(a);
            if (ok) cert_set_real(out, r);
            else ok = cert_real_on_cut(out, h, x, prec);
        } else if (!arb_contains_zero(acb_imagref(z))) {
            if (h == SYM_ArcSin)       acb_asin(out, z, prec);
            else if (h == SYM_ArcCos)  acb_acos(out, z, prec);
            else if (h == SYM_ArcTanh) acb_atanh(out, z, prec);
            else                       acb_acosh(out, z, prec);
        } else ok = 0;
    } else if (h == SYM_Abs) {
        acb_abs(r, z, prec); cert_set_real(out, r);
    } else if (h == SYM_Re) {
        cert_set_real(out, acb_realref(z));
    } else if (h == SYM_Im) {
        arb_set(r, acb_imagref(z)); cert_set_real(out, r);
    } else if (h == SYM_Conjugate) {
        acb_conj(out, z);
    } else ok = 0;
#undef CERT_RC
    arb_clear(r);
    return ok && acb_is_finite(out);
}

static int cert_eval(const Expr* e, acb_t out, slong prec) {
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        if (g_cert_var && s == g_cert_var) {
            cert_set_real(out, g_cert_ball);
            return 1;
        }
        arb_t r; arb_init(r);
        if (s == SYM_Pi) arb_const_pi(r, prec);
        else if (s == SYM_E) arb_const_e(r, prec);
        else if (s == SYM_EulerGamma) arb_const_euler(r, prec);
        else if (s == SYM_Catalan) arb_const_catalan(r, prec);
        else if (s == SYM_Khinchin) arb_const_khinchin(r, prec);
        else if (s == SYM_Glaisher) arb_const_glaisher(r, prec);
        else if (s == SYM_GoldenRatio) {
            arb_sqrt_ui(r, 5, prec); arb_add_ui(r, r, 1, prec); arb_mul_2exp_si(r, r, -1);
        } else if (s == SYM_Degree) {
            arb_const_pi(r, prec); arb_div_ui(r, r, 180, prec);
        } else { arb_clear(r); return 0; }
        cert_set_real(out, r);
        arb_clear(r);
        return 1;
    }
    if (cert_is_rational_leaf(e)) {
        arb_zero(acb_imagref(out));
        return scalar_to_arb(e, acb_realref(out), prec);
    }
    const char* h = cert_head(e);
    if (!h) return 0;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Complex)
        return scalar_to_arb(e->data.function.args[0], acb_realref(out), prec)
            && scalar_to_arb(e->data.function.args[1], acb_imagref(out), prec);
    if (h == SYM_Plus || h == SYM_Times) {
        acb_t t; acb_init(t);
        int ok = cert_eval(e->data.function.args[0], out, prec);
        for (size_t i = 1; ok && i < n; i++) {
            ok = cert_eval(e->data.function.args[i], t, prec);
            if (ok) {
                if (h == SYM_Plus) acb_add(out, out, t, prec);
                else               acb_mul(out, out, t, prec);
            }
        }
        acb_clear(t);
        return ok && acb_is_finite(out);
    }
    if (h == SYM_Power) return cert_power(e, out, prec);
    if (h == SYM_Log && n == 2) {                  /* Log[b, x] = Log[x]/Log[b] */
        acb_t b, x, lb;
        acb_init(b); acb_init(x); acb_init(lb);
        int ok = cert_eval(e->data.function.args[0], b, prec)
              && cert_eval(e->data.function.args[1], x, prec)
              && cert_log(lb, b, prec) && cert_log(out, x, prec)
              && !acb_contains_zero(lb);
        if (ok) {
            if (arb_is_zero(acb_imagref(lb)) && arb_is_zero(acb_imagref(out))) {
                arb_div(acb_realref(out), acb_realref(out), acb_realref(lb), prec);
            } else acb_div(out, out, lb, prec);
            ok = acb_is_finite(out);
        }
        acb_clear(b); acb_clear(x); acb_clear(lb);
        return ok;
    }
    acb_t z; acb_init(z);
    int ok = cert_eval(e->data.function.args[0], z, prec)
          && cert_unary(h, out, z, prec);
    acb_clear(z);
    return ok;
}

static int cert_arb_sign(const arb_t x) {
    if (arb_is_zero(x)) return 0;
    if (arb_is_positive(x)) return 1;
    if (arb_is_negative(x)) return -1;
    return 2;
}

bool flint_cert_parts_sign(const Expr* e, int* re_sgn, int* im_sgn) {
    *re_sgn = *im_sgn = 2;
    if (!e || !cert_supported(e, 0)) return false;
    static const slong ladder[] = { 64, 256, 1024 };
    bool any = false;
    acb_t z; acb_init(z);
    for (size_t i = 0; i < sizeof ladder / sizeof ladder[0]; i++) {
        if (!cert_eval(e, z, ladder[i])) continue;   /* a wider ball may refuse a cut */
        any = true;
        *re_sgn = cert_arb_sign(acb_realref(z));
        *im_sgn = cert_arb_sign(acb_imagref(z));
        if (*re_sgn != 2 && *im_sgn != 2) break;
    }
    acb_clear(z);
    return any;
}

void flint_cert_binding_clear(void) { g_cert_var = NULL; g_cert_ball = NULL; }

int flint_cert_eval_real(const Expr* e, const char* var, const arb_t xball,
                         arb_t out, slong prec) {
    if (!e) return 0;
    const char* sv = g_cert_var; const arb_struct* sb = g_cert_ball;
    g_cert_var = var; g_cert_ball = xball;
    int ok = 0;
    if (cert_supported(e, 0)) {
        acb_t z; acb_init(z);
        if (cert_eval(e, z, prec) && arb_is_zero(acb_imagref(z))
            && arb_is_finite(acb_realref(z))) {
            arb_set(out, acb_realref(z));
            ok = 1;
        }
        acb_clear(z);
    }
    g_cert_var = sv; g_cert_ball = sb;
    return ok;
}

void flint_num_bridge_init(void) {
    symtab_add_builtin(SYM_FLINT_Zeta, builtin_flint_zeta);
    symtab_get_def(SYM_FLINT_Zeta)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_Zeta,
        "FLINT`Zeta[s] gives the numeric value of the Riemann zeta function at "
        "the numeric argument s (real or complex), computed to the precision "
        "of s (machine precision for exact s) via FLINT's rigorous acb "
        "arithmetic (acb_dirichlet_zeta). Unevaluated for symbolic s or at the "
        "pole s = 1.");

    symtab_add_builtin(SYM_FLINT_HurwitzZeta, builtin_flint_hurwitzzeta);
    symtab_get_def(SYM_FLINT_HurwitzZeta)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_HurwitzZeta,
        "FLINT`HurwitzZeta[s, a] gives the numeric value of the Hurwitz zeta "
        "function via FLINT (acb_dirichlet_hurwitz), to the precision of the "
        "arguments. Unevaluated for symbolic arguments or at a pole.");

    symtab_add_builtin(SYM_FLINT_PolyGamma, builtin_flint_polygamma);
    symtab_get_def(SYM_FLINT_PolyGamma)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolyGamma,
        "FLINT`PolyGamma[n, z] gives the numeric value of the n-th derivative "
        "of the digamma function (n = 0 is digamma) via FLINT "
        "(acb_polygamma), to the precision of the arguments. Unevaluated for "
        "symbolic arguments or at a pole.");

    symtab_add_builtin(SYM_FLINT_StieltjesGamma, builtin_flint_stieltjes);
    symtab_get_def(SYM_FLINT_StieltjesGamma)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_StieltjesGamma,
        "FLINT`StieltjesGamma[n] and FLINT`StieltjesGamma[n, a] give the "
        "numeric value of the n-th Stieltjes constant (generalized, at a) for "
        "a non-negative integer n, via FLINT (acb_dirichlet_stieltjes). "
        "Unevaluated for negative or non-integer n.");
}

/* ------------------------------------------------------------------ */
/*  Regularized incomplete gamma and beta: forward and inverses        */
/* ------------------------------------------------------------------ */
/* GammaRegularized[a, z] = Q(a, z) and [a, z0, z1] = Q(a, z0) - Q(a, z1) on
 * the shared ladder.  Real a > 0 and real z >= 0 take arb's real regularized
 * functions (faster than the complex ones), the three-argument form through
 * the pair that is small (P(z1) - P(z0) when both points lie below a, so a
 * lower tail is not a difference of two numbers near 1); everything else is
 * acb's regularized upper function, whose continuation is the reference
 * system's (a branch cut along z < 0). */
static int nb_pos_real(const acb_t z) { return acb_is_real(z) && arb_is_positive(acb_realref(z)); }
static int nb_nonneg_real(const acb_t z) { return acb_is_real(z) && arb_is_nonnegative(acb_realref(z)); }

/* P(a, z) for real a > 0 and 0 <= z <= 3a/4 by its positive series,
 *     P = z^a e^-z/Gamma(a + 1) sum_n z^n/((a+1)...(a+n)),
 * the terms falling at least geometrically (ratio <= 3/4), with the truncated
 * tail (at most 3 times the last term) added to the radius.  arb's generic
 * lower function climbs the ladder for a large a (P(97247, 47325) ~ e^-20000:
 * minutes), this is a few hundred multiplications. */
static void nb_gamma_lower_series(arb_t res, const arb_t a, const arb_t z, slong prec) {
    if (arb_is_zero(z)) { arb_zero(res); return; }
    arb_t t, s, d, pref;
    mag_t tail;
    arb_init(t); arb_init(s); arb_init(d); arb_init(pref);
    mag_init(tail);
    slong wp = prec + 16;
    arb_one(t);
    arb_one(s);
    slong n;
    for (n = 1; n < 1000000; n++) {
        arb_add_si(d, a, n, wp);
        arb_mul(t, t, z, wp);
        arb_div(t, t, d, wp);
        arb_add(s, s, t, wp);
        /* stop once the term is below 2^-(prec + 8) of the sum, and the terms
         * are falling (z < a + n) */
        if (arf_cmpabs_2exp_si(arb_midref(t), arf_abs_bound_lt_2exp_si(arb_midref(s)) - prec - 8) < 0 &&
            arb_lt(z, d))
            break;
    }
    /* The tail: every later ratio z/(a + k) is at most r = z/(a + n + 1) < 1,
     * so it is below t r/(1 - r) -- valid for any z the loop got past, where
     * the former bound 3t held only for z <= 3a/4. */
    {
        arb_t r, one_r;
        arb_init(r); arb_init(one_r);
        arb_add_si(d, a, n + 1, wp);
        arb_div(r, z, d, wp);
        arb_sub_si(one_r, r, 1, wp);
        arb_neg(one_r, one_r);
        if (arb_is_positive(one_r)) {
            arb_div(r, r, one_r, wp);
            arb_mul(r, r, t, wp);
            arb_get_mag(tail, r);
        } else {
            mag_inf(tail);
        }
        arb_clear(r); arb_clear(one_r);
    }
    arb_add_error_mag(s, tail);
    /* z^a e^-z/Gamma(a + 1) */
    arb_log(pref, z, wp);
    arb_mul(pref, pref, a, wp);
    arb_sub(pref, pref, z, wp);
    arb_add_ui(d, a, 1, wp);
    arb_lgamma(d, d, wp);
    arb_sub(pref, pref, d, wp);
    arb_exp(pref, pref, wp);
    arb_mul(res, pref, s, prec);
    arb_clear(t); arb_clear(s); arb_clear(d); arb_clear(pref);
    mag_clear(tail);
}

/* the lower function: the series for a large a (> 64) and z <= 2a, else
 * arb's (which for a small a with a dyadic value binary-splits, faster at
 * high precision than the plain series).  For a large a with z near a, arb's
 * is both slow and loose from 128 bits up (a = 1000, z = 973: ~1 s for a ball
 * of +/- 1e-8), while the series -- positive terms, ~(z - a)+ + sqrt(a prec)
 * of them -- is tight. */
static void nb_gamma_lower_reg(arb_t res, const arb_t a, const arb_t z, slong prec) {
    arb_t q;
    arb_init(q);
    arb_mul_2exp_si(q, a, 1);                     /* 2a */
    if (arf_cmp_si(arb_midref(a), 64) > 0 && arb_is_nonnegative(z) && arb_le(z, q))
        nb_gamma_lower_series(res, a, z, prec);
    else
        arb_hypgeom_gamma_lower(res, a, z, 1, prec);
    arb_clear(q);
}

static void nb_gammareg2(acb_t res, const acb_t a, const acb_t z, slong prec) {
    if (nb_pos_real(a) && nb_nonneg_real(z)) {
        arb_hypgeom_gamma_upper(acb_realref(res), acb_realref(a), acb_realref(z), 1, prec);
        arb_zero(acb_imagref(res));
        return;
    }
    acb_hypgeom_gamma_upper(res, a, z, 1, prec);
}
static void nb_gammareg3(acb_t res, const acb_t a, const acb_t z0, const acb_t z1, slong prec) {
    if (nb_pos_real(a) && nb_nonneg_real(z0) && nb_nonneg_real(z1)) {
        arb_t u, v;
        arb_init(u); arb_init(v);
        bool lower = arb_le(acb_realref(z0), acb_realref(a)) && arb_le(acb_realref(z1), acb_realref(a));
        if (lower) {
            nb_gamma_lower_reg(u, acb_realref(a), acb_realref(z1), prec);
            nb_gamma_lower_reg(v, acb_realref(a), acb_realref(z0), prec);
        } else {
            arb_hypgeom_gamma_upper(u, acb_realref(a), acb_realref(z0), 1, prec);
            arb_hypgeom_gamma_upper(v, acb_realref(a), acb_realref(z1), 1, prec);
        }
        arb_sub(acb_realref(res), u, v, prec);
        arb_zero(acb_imagref(res));
        arb_clear(u); arb_clear(v);
        return;
    }
    acb_t t;
    acb_init(t);
    acb_hypgeom_gamma_upper(res, a, z0, 1, prec);
    acb_hypgeom_gamma_upper(t, a, z1, 1, prec);
    acb_sub(res, res, t, prec);
    acb_clear(t);
}

Expr* flint_num_gammareg(const Expr* a, const Expr* z0, const Expr* z1) {
    if (!z1) return nb_eval2(a, z0, nb_gammareg2);
    return nb_eval3(a, z0, z1, nb_gammareg3);
}

/* A real ball's midpoint as a real Expr of `bits` bits. */
static Expr* nb_arb_to_real_expr(const arb_t x, slong bits) {
    acb_t z;
    acb_init(z);
    arb_set(acb_realref(z), x);
    arb_zero(acb_imagref(z));
    Expr* out = acb_to_expr(z, bits);
    acb_clear(z);
    return out;
}

/* ln of a positive ball as a double (a seed only; the ball may lie far outside
 * the double range). */
static double nb_arb_log_d(const arb_t t) {
    arb_t l;
    arb_init(l);
    arb_log(l, t, 64);
    double d = arf_get_d(arb_midref(l), ARF_RND_NEAR);
    arb_clear(l);
    return d;
}

/* Newton's method on r(ln x) = ln(F(x)/t), F a regularized function that
 * moves monotonically in x, with the working precision DOUBLED at every step
 * from the machine seed: the cost is that of about two evaluations at the
 * target precision (the last full-precision step, one of half the precision,
 * ...), not one per digit-doubling.  `eval` writes F(x) and the logarithmic
 * derivative x F'(x)/F(x) at precision w. */
typedef void (*nb_inv_eval)(arb_t F, arb_t dlog, const arb_t x, const arb_t lx,
                            const void* ctx, slong w);
static bool nb_inverse_newton(arb_t x_out, double lx0, int seed_bits, const arb_t t,
                              nb_inv_eval eval, const void* ctx, slong wp) {
    arb_t lx, x, F, dl, lt, r;
    arb_init(lx); arb_init(x); arb_init(F); arb_init(dl); arb_init(lt); arb_init(r);
    arb_set_d(lx, lx0);
    slong have = seed_bits;
    bool ok = false;
    for (int it = 0; it < 80; it++) {
        slong target = have * 2 < wp ? have * 2 : wp;
        slong w = target + NB_GUARD;
        /* A Newton step delivers no more bits than F carries.  arb's balls are
         * rigorous but not always tight -- arb_hypgeom_gamma_lower at a = 1000,
         * x ~ 973 answers [0.2 +/- 1e-8] at every precision from 128 bits up --
         * and stepping on such a ball's midpoint converged, to 30 "digits", on a
         * point where F is off by 6e-12.  So the evaluation climbs until F has
         * the bits this step needs, and the iteration fails (the caller leaves
         * the call unevaluated) rather than step on a ball that never tightens. */
        for (int esc = 0;; esc++) {
            arb_exp(x, lx, w);
            eval(F, dl, x, lx, ctx, w);
            if (arb_rel_accuracy_bits(F) >= target || esc >= 3) break;
            w *= 2;
        }
        if (arb_rel_accuracy_bits(F) < target && arb_is_positive(F)) break;
        if (!arb_is_positive(F) || !arb_is_finite(dl) || arb_contains_zero(dl)) {
            /* the ball lost its sign: climb */
            if (have >= wp) break;
            have = target;
            continue;
        }
        arb_log(r, F, w);
        arb_log(lt, t, w);
        arb_sub(r, r, lt, w);             /* ln(F/t) */
        arb_div(r, r, dl, w);             /* the Newton step in ln x */
        arb_get_mid_arb(r, r);
        arb_sub(lx, lx, r, w);
        arb_get_mid_arb(lx, lx);
        double step = fabs(arf_get_d(arb_midref(r), ARF_RND_NEAR));
        if (!isfinite(step)) break;
        /* bits the step leaves right: a step of 2^-k means the iterate was good
         * to ~k bits, so the new one to ~2k */
        slong k = step > 0.0 ? (slong)(-log2(step)) : wp;
        if (k < 2) k = 2;
        have = (2 * k < target) ? 2 * k : target;
        if (target >= wp && (step == 0.0 || k >= wp - 4)) { ok = true; break; }
        if (target >= wp && have < wp / 2) have = wp / 2;   /* stay at full precision */
    }
    if (ok) arb_exp(x_out, lx, wp);
    arb_clear(lx); arb_clear(x); arb_clear(F); arb_clear(dl); arb_clear(lt); arb_clear(r);
    return ok;
}

/* InverseGammaRegularized: F = P (lower) or Q, d ln F/d ln x = +- x^a e^-x/(Gamma(a) F). */
typedef struct { const arb_struct* a; const arb_struct* lga; int lower; } nb_igam_ctx;
static void nb_igam_eval(arb_t F, arb_t dl, const arb_t x, const arb_t lx, const void* vctx, slong w) {
    const nb_igam_ctx* c = (const nb_igam_ctx*)vctx;
    if (c->lower) nb_gamma_lower_reg(F, c->a, x, w);
    else          arb_hypgeom_gamma_upper(F, c->a, x, 1, w);
    /* arb's ball for one side can be loose where the other side's is tight (the
     * lower function at a = 1000, x ~ 973: +/- 1e-8 at any precision, the upper
     * one +/- 1e-31): take the complement 1 - G of the other side when it
     * carries more relative bits. */
    if (arb_rel_accuracy_bits(F) < w - NB_GUARD) {
        arb_t G;
        arb_init(G);
        if (c->lower) arb_hypgeom_gamma_upper(G, c->a, x, 1, w);
        else          nb_gamma_lower_reg(G, c->a, x, w);
        arb_sub_si(G, G, 1, w);
        arb_neg(G, G);                    /* 1 - G */
        if (arb_rel_accuracy_bits(G) > arb_rel_accuracy_bits(F)) arb_swap(F, G);
        arb_clear(G);
    }
    arb_mul(dl, c->a, lx, w);
    arb_sub(dl, dl, x, w);
    arb_sub(dl, dl, c->lga, w);
    arb_exp(dl, dl, w);                   /* x^a e^-x/Gamma(a) */
    arb_div(dl, dl, F, w);
    if (!c->lower) arb_neg(dl, dl);
}

/* The two targets of an inverse, tq = the upper and tp = the lower one, as balls
 * with `wp` relative bits each (a cancellation in Q(z0) - s climbs). */
/* ---- InverseGammaRegularized at complex arguments ----------------------------
 *
 * The answer is the one the machine solver defines (sf_igamma_inv_path): the
 * continuation of the real inverse from a real base point.  The path is walked
 * in doubles -- with the machine forward Q where it is trusted, else with a
 * step that evaluates Q in acb at a low precision -- and its end is refined by
 * Newton in w = ln x, the precision doubled at each step, on
 * r(w) = ln(F(e^w)/g): F = Q against g = T, or P against 1 - T, whichever
 * target is the smaller (the complement taken where arb's ball for one side is
 * loose, as in the real route). */

typedef struct { acb_t a, T, g1; slong prec; } nb_igc_ctx;   /* g1 = 1 - T */

/* F and the logarithmic derivative x F'/F at x = e^w, at precision w_prec. */
static void nb_igc_eval(acb_t F, acb_t dl, const acb_t a, const acb_t lga,
                        const acb_t w, int useQ, slong prec) {
    acb_t x, G, e;
    acb_init(x); acb_init(G); acb_init(e);
    acb_exp(x, w, prec);
    if (useQ) acb_hypgeom_gamma_upper(F, a, x, 1, prec);
    else      acb_hypgeom_gamma_lower(F, a, x, 1, prec);
    if (acb_rel_accuracy_bits(F) < prec - NB_GUARD) {
        if (useQ) acb_hypgeom_gamma_lower(G, a, x, 1, prec);
        else      acb_hypgeom_gamma_upper(G, a, x, 1, prec);
        acb_sub_si(G, G, 1, prec);
        acb_neg(G, G);                                     /* 1 - G */
        if (acb_rel_accuracy_bits(G) > acb_rel_accuracy_bits(F)) acb_swap(F, G);
    }
    acb_mul(e, a, w, prec);
    acb_sub(e, e, x, prec);
    acb_sub(e, e, lga, prec);
    acb_exp(dl, e, prec);                                  /* x^a e^-x / Gamma(a) */
    acb_div(dl, dl, F, prec);
    if (useQ) acb_neg(dl, dl);
    acb_clear(x); acb_clear(G); acb_clear(e);
}

/* The path's Newton step with Q in acb (the machine forward declined). */
static bool nb_igc_path_step(double ar, double ai, double lgr, double lgi,
                             double tr, double ti, double wr, double wi,
                             double* dr, double* di, double* resid, void* vctx) {
    nb_igc_ctx* c = (nb_igc_ctx*)vctx;
    slong prec = c->prec;
    if (!isfinite(wr) || !(fabs(wi) <= M_PI)) return false;
    acb_t a, lga, w, F, dl, g, r;
    acb_init(a); acb_init(lga); acb_init(w); acb_init(F); acb_init(dl); acb_init(g); acb_init(r);
    acb_set_d_d(a, ar, ai);
    acb_set_d_d(lga, lgr, lgi);
    acb_set_d_d(w, wr, wi);
    int useQ = hypot(tr, ti) <= hypot(1.0 - tr, ti);
    if (useQ) acb_set_d_d(g, tr, ti);
    else      acb_set_d_d(g, 1.0 - tr, -ti);
    nb_igc_eval(F, dl, a, lga, w, useQ, prec);
    bool ok = false;
    if (acb_is_finite(F) && !acb_contains_zero(F) && acb_is_finite(dl) && !acb_contains_zero(dl)) {
        acb_div(r, F, g, prec);
        acb_log(r, r, prec);
        *resid = hypot(arf_get_d(arb_midref(acb_realref(r)), ARF_RND_NEAR),
                       arf_get_d(arb_midref(acb_imagref(r)), ARF_RND_NEAR));
        acb_div(r, r, dl, prec);
        *dr = arf_get_d(arb_midref(acb_realref(r)), ARF_RND_NEAR);
        *di = arf_get_d(arb_midref(acb_imagref(r)), ARF_RND_NEAR);
        ok = isfinite(*dr) && isfinite(*di) && isfinite(*resid);
    }
    acb_clear(a); acb_clear(lga); acb_clear(w); acb_clear(F); acb_clear(dl); acb_clear(g); acb_clear(r);
    return ok;
}

static bool nb_is_complex_expr(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Complex && e->data.function.arg_count == 2;
}

static Expr* nb_inverse_gammareg_complex(const Expr* a_e, const Expr* z0_e, const Expr* s_e) {
    const Expr* args[3] = { a_e, s_e, z0_e };
    slong bits = pick_out_bits(args, z0_e ? 3 : 2);
    slong wp = bits + 8;
    nb_igc_ctx c;
    acb_init(c.a); acb_init(c.T); acb_init(c.g1);
    acb_t S, Z0, Q0, lga, w, F, dl, r, g;
    acb_init(S); acb_init(Z0); acb_init(Q0); acb_init(lga); acb_init(w);
    acb_init(F); acb_init(dl); acb_init(r); acb_init(g);
    Expr* out = NULL;
    bool ok = false;
    slong pw = wp + NB_GUARD;
    for (int att = 0; att < NB_MAX_DOUBLINGS; att++, pw *= 2) {   /* the target T */
        /* a carried to twice the precision (see the real route) */
        if (!expr_to_acb(a_e, c.a, 2 * pw + NB_GUARD) || !expr_to_acb(s_e, S, pw)) goto done;
        if (z0_e && !expr_to_acb(z0_e, Z0, pw)) goto done;
        /* a real a <= 0 stays (the machine solver's rule) */
        if (arb_is_zero(acb_imagref(c.a)) && !arb_is_positive(acb_realref(c.a))) goto done;
        if (!z0_e) { acb_set(c.T, S); ok = true; break; }
        if (acb_is_zero(Z0)) {
            if (!arb_is_positive(acb_realref(c.a))) goto done;   /* Q(a, 0) = 1 */
            acb_one(Q0);
        } else {
            acb_hypgeom_gamma_upper(Q0, c.a, Z0, 1, pw);
        }
        acb_sub(c.T, Q0, S, pw);
        if (acb_rel_accuracy_bits(c.T) >= wp) { ok = true; break; }
    }
    if (!ok) goto done;
    ok = false;
    acb_sub_si(c.g1, c.T, 1, pw);
    acb_neg(c.g1, c.g1);
    {
        double ar = arf_get_d(arb_midref(acb_realref(c.a)), ARF_RND_NEAR);
        double ai = arf_get_d(arb_midref(acb_imagref(c.a)), ARF_RND_NEAR);
        double tr = arf_get_d(arb_midref(acb_realref(c.T)), ARF_RND_NEAR);
        double ti = arf_get_d(arb_midref(acb_imagref(c.T)), ARF_RND_NEAR);
        if (ai == 0.0 && ti == 0.0) goto done;             /* real: not this route */
        double w0r, w0i, xr, xi;
        c.prec = 96;
        if (sf_igamma_inv_complex(ar, ai, tr, ti, &xr, &xi)) {
            w0r = log(hypot(xr, xi)); w0i = atan2(xi, xr);
        } else if (!sf_igamma_inv_path(ar, ai, tr, ti, nb_igc_path_step, &c, &w0r, &w0i)) {
            goto done;
        }
        /* Newton in w, the precision doubled from the ~40-bit seed */
        int useQ;
        {   /* the smaller target by modulus */
            arb_t m1, m2; arb_init(m1); arb_init(m2);
            acb_abs(m1, c.T, 64); acb_abs(m2, c.g1, 64);
            useQ = arf_cmp(arb_midref(m1), arb_midref(m2)) <= 0;
            arb_clear(m1); arb_clear(m2);
        }
        acb_set(g, useQ ? c.T : c.g1);
        acb_set_d_d(w, w0r, w0i);
        slong have = 40;
        for (int it = 0; it < 80; it++) {
            slong target = have * 2 < wp ? have * 2 : wp;
            slong prec = target + NB_GUARD;
            for (int esc = 0;; esc++) {                   /* F must carry the bits */
                acb_lgamma(lga, c.a, prec);
                nb_igc_eval(F, dl, c.a, lga, w, useQ, prec);
                if (acb_rel_accuracy_bits(F) >= target || esc >= 3) break;
                prec *= 2;
            }
            if (acb_rel_accuracy_bits(F) < target || acb_contains_zero(dl) || !acb_is_finite(dl)) break;
            acb_div(r, F, g, prec);
            acb_log(r, r, prec);
            acb_div(r, r, dl, prec);
            acb_get_mid(r, r);
            acb_sub(w, w, r, prec);
            acb_get_mid(w, w);
            /* the step's size as a power of two (mag_get_d would floor it at the
             * double range, and a 1000-digit step is far below that) */
            mag_t m; mag_init(m);
            acb_get_mag(m, r);
            bool zero = mag_is_zero(m);
            double l2 = zero ? 0.0 : mag_get_d_log2_approx(m);
            mag_clear(m);
            if (!isfinite(l2)) break;
            slong k = zero ? wp : (slong)(-l2);
            if (k < 2) k = 2;
            have = (2 * k < target) ? 2 * k : target;
            if (target >= wp && (zero || k >= wp - 4)) { ok = true; break; }
            if (target >= wp && have < wp / 2) have = wp / 2;
        }
        if (!ok) goto done;
        /* the principal sheet: |Im ln x| <= pi */
        double wi_d = arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR);
        if (!(fabs(wi_d) <= M_PI)) goto done;
        acb_exp(r, w, wp + NB_GUARD);
        out = acb_to_expr(r, bits);
    }
done:
    acb_clear(c.a); acb_clear(c.T); acb_clear(c.g1);
    acb_clear(S); acb_clear(Z0); acb_clear(Q0); acb_clear(lga); acb_clear(w);
    acb_clear(F); acb_clear(dl); acb_clear(r); acb_clear(g);
    return out;
}

Expr* flint_num_inverse_gammareg(const Expr* a_e, const Expr* z0_e, const Expr* s_e) {
    if (nb_is_complex_expr(a_e) || nb_is_complex_expr(s_e) || nb_is_complex_expr(z0_e))
        return nb_inverse_gammareg_complex(a_e, z0_e, s_e);
    const Expr* args[3] = { a_e, s_e, z0_e };
    slong bits = pick_out_bits(args, z0_e ? 3 : 2);
    slong wp = bits + 8;
    arb_t A, S, Z0, tp, tq, X, lga, u;
    arb_init(A); arb_init(S); arb_init(Z0); arb_init(tp); arb_init(tq);
    arb_init(X); arb_init(lga); arb_init(u);
    Expr* out = NULL;
    slong w = wp + NB_GUARD;
    bool ok = false;
    for (int att = 0; att < NB_MAX_DOUBLINGS; att++, w *= 2) {
        /* An exact a that is not dyadic (1/100) becomes a ball: carry it to
         * twice the working precision, so its rounding -- magnified by Q's
         * sensitivity to a, ~1/a for a small a -- never caps the bits Newton
         * asks of F (the iteration declines on an F it cannot trust). */
        if (!scalar_to_arb(a_e, A, 2 * w + NB_GUARD) || !scalar_to_arb(s_e, S, w)) goto done;
        if (z0_e && !scalar_to_arb(z0_e, Z0, w)) goto done;
        if (!arb_is_positive(A) || !arb_is_finite(S)) goto done;
        if (z0_e) {
            if (!arb_is_nonnegative(Z0)) goto done;
            arb_hypgeom_gamma_upper(tq, A, Z0, 1, w);
            nb_gamma_lower_reg(tp, A, Z0, w);
            arb_sub(tq, tq, S, w);       /* Q(z) = Q(z0) - s */
            arb_add(tp, tp, S, w);       /* P(z) = P(z0) + s */
        } else {
            arb_set(tq, S);
            arb_sub_si(tp, S, 1, w);
            arb_neg(tp, tp);
        }
        if (arb_is_negative(tq) || arb_is_negative(tp)) goto done;     /* out of range */
        if (arb_is_zero(tq) || arb_is_zero(tp)) { ok = true; break; }
        const arb_struct* sm = arf_cmp(arb_midref(tp), arb_midref(tq)) < 0 ? tp : tq;
        if (arb_is_positive(sm) && arb_rel_accuracy_bits(sm) >= wp) { ok = true; break; }
        if (!z0_e) { ok = arb_is_positive(sm); break; }               /* exact targets */
    }
    if (!ok) goto done;
    if (arb_is_zero(tq)) { out = expr_new_symbol(SYM_Infinity); goto done; }
    if (arb_is_zero(tp)) { arb_zero(X); out = nb_arb_to_real_expr(X, bits); goto done; }
    if (!arb_is_positive(tq) || !arb_is_positive(tp)) goto done;
    {
        int lower = arf_cmp(arb_midref(tp), arb_midref(tq)) < 0;
        const arb_struct* t = lower ? tp : tq;
        double a_d = arf_get_d(arb_midref(A), ARF_RND_NEAR);
        double p_d = arf_get_d(arb_midref(tp), ARF_RND_NEAR);
        double q_d = arf_get_d(arb_midref(tq), ARF_RND_NEAR);
        double lt = nb_arb_log_d(t), x0, lx0;
        int seed_bits = 40;
        if (isfinite(a_d) && p_d >= DBL_MIN && q_d >= DBL_MIN && sf_igamma_inv(a_d, p_d, q_d, &x0) &&
            x0 > 0.0 && isfinite(x0)) {
            lx0 = log(x0);
        } else if (lower) {
            lx0 = (lt + lgamma(a_d + 1.0)) / a_d;        /* P ~ x^a/Gamma(a+1) */
            seed_bits = 4;
        } else {                                         /* Q ~ x^(a-1) e^-x/Gamma(a) */
            double y = -lt - lgamma(a_d), xx = y > 1.0 ? y : 1.0;
            for (int i = 0; i < 30; i++) xx = y + (a_d - 1.0) * log(xx);
            lx0 = log(xx > 1e-300 ? xx : 1e-300);
            seed_bits = 4;
        }
        if (!isfinite(lx0)) goto done;
        arb_lgamma(lga, A, wp + 2 * NB_GUARD);
        nb_igam_ctx ctx = { A, lga, lower };
        if (nb_inverse_newton(X, lx0, seed_bits, t, nb_igam_eval, &ctx, wp))
            out = nb_arb_to_real_expr(X, bits);
    }
done:
    arb_clear(A); arb_clear(S); arb_clear(Z0); arb_clear(tp); arb_clear(tq);
    arb_clear(X); arb_clear(lga); arb_clear(u);
    return out;
}

/* InverseBetaRegularized: F = I_x(a, b) (lower) or 1 - I_x(a, b) = I_(1-x)(b, a),
 * d ln F/d ln x = +- x^a (1-x)^(b-1)/(B(a, b) F).  The iterate is the smaller of
 * x and 1 - x (the problem is flipped, a <-> b, so it is always x), so an answer
 * next to 1 keeps its digits. */
typedef struct { const arb_struct* a; const arb_struct* b; const arb_struct* lB; int lower; } nb_ibeta_ctx;
static void nb_ibeta_eval(arb_t F, arb_t dl, const arb_t x, const arb_t lx, const void* vctx, slong w) {
    const nb_ibeta_ctx* c = (const nb_ibeta_ctx*)vctx;
    arb_t y, l1;
    arb_init(y); arb_init(l1);
    arb_sub_si(y, x, 1, w);
    arb_neg(y, y);                        /* 1 - x */
    if (c->lower) arb_hypgeom_beta_lower(F, c->a, c->b, x, 1, w);
    else          arb_hypgeom_beta_lower(F, c->b, c->a, y, 1, w);
    arb_log(l1, y, w);
    arb_mul(dl, c->a, lx, w);
    arb_sub_ui(y, c->b, 1, w);
    arb_mul(l1, l1, y, w);
    arb_add(dl, dl, l1, w);
    arb_sub(dl, dl, c->lB, w);
    arb_exp(dl, dl, w);                   /* x^a (1-x)^(b-1)/B(a, b) */
    arb_div(dl, dl, F, w);
    if (!c->lower) arb_neg(dl, dl);
    arb_clear(y); arb_clear(l1);
}

Expr* flint_num_inverse_betareg(const Expr* z0_e, const Expr* s_e, const Expr* a_e, const Expr* b_e) {
    const Expr* args[4] = { s_e, a_e, b_e, z0_e };
    slong bits = pick_out_bits(args, z0_e ? 4 : 3);
    slong wp = bits + 8;
    arb_t A, B, S, Z0, tp, tq, X, lB, u;
    arb_init(A); arb_init(B); arb_init(S); arb_init(Z0); arb_init(tp); arb_init(tq);
    arb_init(X); arb_init(lB); arb_init(u);
    Expr* out = NULL;
    slong w = wp + NB_GUARD;
    bool ok = false;
    for (int att = 0; att < NB_MAX_DOUBLINGS; att++, w *= 2) {
        /* exact non-dyadic a, b carried to twice the precision (see InverseGammaRegularized) */
        if (!scalar_to_arb(a_e, A, 2 * w + NB_GUARD) || !scalar_to_arb(b_e, B, 2 * w + NB_GUARD) ||
            !scalar_to_arb(s_e, S, w)) goto done;
        if (z0_e && !scalar_to_arb(z0_e, Z0, w)) goto done;
        if (!arb_is_positive(A) || !arb_is_positive(B) || !arb_is_finite(S)) goto done;
        if (z0_e) {
            arb_one(u);
            if (!arb_is_nonnegative(Z0) || !arb_le(Z0, u)) goto done;
            arb_hypgeom_beta_lower(tp, A, B, Z0, 1, w);     /* I(z0) */
            arb_sub_si(u, Z0, 1, w);
            arb_neg(u, u);
            arb_hypgeom_beta_lower(tq, B, A, u, 1, w);      /* 1 - I(z0) */
            arb_add(tp, tp, S, w);       /* I(z) = I(z0) + s */
            arb_sub(tq, tq, S, w);
        } else {
            arb_set(tp, S);
            arb_sub_si(tq, S, 1, w);
            arb_neg(tq, tq);
        }
        if (arb_is_negative(tq) || arb_is_negative(tp)) goto done;
        if (arb_is_zero(tq) || arb_is_zero(tp)) { ok = true; break; }
        const arb_struct* sm = arf_cmp(arb_midref(tp), arb_midref(tq)) < 0 ? tp : tq;
        if (arb_is_positive(sm) && arb_rel_accuracy_bits(sm) >= wp) { ok = true; break; }
        if (!z0_e) { ok = arb_is_positive(sm); break; }
    }
    if (!ok) goto done;
    if (arb_is_zero(tp)) { arb_zero(X); out = nb_arb_to_real_expr(X, bits); goto done; }
    if (arb_is_zero(tq)) { arb_one(X); out = nb_arb_to_real_expr(X, bits); goto done; }
    if (!arb_is_positive(tq) || !arb_is_positive(tp)) goto done;
    {
        double a_d = arf_get_d(arb_midref(A), ARF_RND_NEAR);
        double b_d = arf_get_d(arb_midref(B), ARF_RND_NEAR);
        double p_d = arf_get_d(arb_midref(tp), ARF_RND_NEAR);
        double q_d = arf_get_d(arb_midref(tq), ARF_RND_NEAR);
        double x0 = NAN;
        bool seeded = isfinite(a_d) && isfinite(b_d) && p_d >= DBL_MIN && q_d >= DBL_MIN &&
                      sf_ibeta_inv(a_d, b_d, p_d, q_d, &x0) && x0 > 0.0 && x0 < 1.0;
        /* the side: iterate in the smaller of x and 1 - x */
        int flip;
        double lu0;
        int seed_bits = 40;
        double lB_d = lgamma(a_d) + lgamma(b_d) - lgamma(a_d + b_d);
        if (seeded) {
            flip = x0 > 0.5;
            lu0 = flip ? log1p(-x0) : log(x0);
            if (flip && x0 == 1.0) seeded = false;
        }
        if (!seeded) {
            seed_bits = 4;
            int lowtail = arf_cmp(arb_midref(tp), arb_midref(tq)) < 0;
            if (lowtail) { flip = 0; lu0 = (nb_arb_log_d(tp) + log(a_d) + lB_d) / a_d; }
            else         { flip = 1; lu0 = (nb_arb_log_d(tq) + log(b_d) + lB_d) / b_d; }
            if (lu0 > log(0.5)) lu0 = log(0.5);
        }
        if (!isfinite(lu0)) goto done;
        const arb_struct* pa = flip ? B : A;
        const arb_struct* pb = flip ? A : B;
        const arb_struct* P = flip ? tq : tp;     /* I_u(pa, pb) = P */
        const arb_struct* Qt = flip ? tp : tq;
        int lower = arf_cmp(arb_midref(P), arb_midref(Qt)) <= 0;
        const arb_struct* t = lower ? P : Qt;
        slong lw = wp + 2 * NB_GUARD;
        arb_lgamma(lB, A, lw);
        arb_lgamma(u, B, lw);
        arb_add(lB, lB, u, lw);
        arb_add(u, A, B, lw);
        arb_lgamma(u, u, lw);
        arb_sub(lB, lB, u, lw);                     /* ln B(a, b) */
        nb_ibeta_ctx ctx = { pa, pb, lB, lower };
        if (nb_inverse_newton(X, lu0, seed_bits, t, nb_ibeta_eval, &ctx, wp)) {
            if (flip) { arb_sub_si(X, X, 1, wp + NB_GUARD); arb_neg(X, X); }
            out = nb_arb_to_real_expr(X, bits);
        }
    }
done:
    arb_clear(A); arb_clear(B); arb_clear(S); arb_clear(Z0); arb_clear(tp); arb_clear(tq);
    arb_clear(X); arb_clear(lB); arb_clear(u);
    return out;
}

#else /* !(USE_FLINT && USE_MPFR) */

void flint_cert_binding_clear(void) {}

bool flint_cert_parts_sign(const Expr* e, int* re_sgn, int* im_sgn) {
    (void)e; *re_sgn = *im_sgn = 2; return false;
}

Expr* flint_num_zeta(const Expr* s) { (void)s; return NULL; }
Expr* flint_num_hurwitz_zeta(const Expr* s, const Expr* a) { (void)s; (void)a; return NULL; }
Expr* flint_num_zeta_deriv(long n, const Expr* s) { (void)n; (void)s; return NULL; }
#ifdef USE_MPFR
bool flint_zeta_jet_mpfr(mpfr_t* out, long len, const mpfr_t x) {
    (void)out; (void)len; (void)x; return false;
}
bool flint_bessel_mpfr(char kind, const mpfr_t nu_re, const mpfr_t nu_im,
                       const mpfr_t z_re, const mpfr_t z_im,
                       mpfr_t out_re, mpfr_t out_im, long bits) {
    (void)kind; (void)nu_re; (void)nu_im; (void)z_re; (void)z_im;
    (void)out_re; (void)out_im; (void)bits; return false;
}
#endif
Expr* flint_num_polygamma(const Expr* n, const Expr* z) { (void)n; (void)z; return NULL; }
Expr* flint_num_polygamma_frac(const Expr* nu, const Expr* z) { (void)nu; (void)z; return NULL; }
Expr* flint_num_polylog(const Expr* s, const Expr* z) { (void)s; (void)z; return NULL; }
bool flint_polylog_d(double sr, double si, double zr, double zi, double* rr, double* ri) { (void)sr; (void)si; (void)zr; (void)zi; (void)rr; (void)ri; return false; }
Expr* flint_num_airy_ai(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_erf(const Expr* z)  { (void)z; return NULL; }
Expr* flint_num_erfc(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_barnesg(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_erfi(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_airy_ai_prime(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_airy_bi(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_airy_bi_prime(const Expr* z) { (void)z; return NULL; }
Expr* flint_num_lerchphi(const Expr* z, const Expr* s, const Expr* a) { (void)z; (void)s; (void)a; return NULL; }
Expr* flint_num_stieltjes(const Expr* n, const Expr* a) { (void)n; (void)a; return NULL; }
Expr* flint_num_expint(const Expr* s, const Expr* z) { (void)s; (void)z; return NULL; }
Expr* flint_num_gamma_upper(const Expr* a, const Expr* z) { (void)a; (void)z; return NULL; }
bool flint_gamma_upper_d(double ar, double ai, double zr, double zi, double* rr, double* ri) { (void)ar; (void)ai; (void)zr; (void)zi; (void)rr; (void)ri; return false; }
Expr* flint_num_nielsen_polylog(const Expr* n, const Expr* p, const Expr* z) { (void)n; (void)p; (void)z; return NULL; }
Expr* flint_num_bessel_j_zero(const Expr* nu, double seed, long bits) { (void)nu; (void)seed; (void)bits; return NULL; }
Expr* flint_num_zeta_zero(const Expr* n, long bits) { (void)n; (void)bits; return NULL; }
Expr* flint_num_bessel_y_zero(const Expr* nu, double seed, long bits) { (void)nu; (void)seed; (void)bits; return NULL; }
Expr* flint_num_airy_zero(int which, const Expr* n, long bits) { (void)which; (void)n; (void)bits; return NULL; }
Expr* flint_num_qpochhammer(const Expr* a, const Expr* q, const Expr* n) { (void)a; (void)q; (void)n; return NULL; }
Expr* flint_num_legendre_p(const Expr* n, const Expr* m, const Expr* z, int type) { (void)n; (void)m; (void)z; (void)type; return NULL; }
Expr* flint_num_legendre_q(const Expr* n, const Expr* m, const Expr* z, int type) { (void)n; (void)m; (void)z; (void)type; return NULL; }
Expr* flint_num_elliptic_k(const Expr* m) { (void)m; return NULL; }
Expr* flint_num_elliptic_e(const Expr* m) { (void)m; return NULL; }
Expr* flint_num_elliptic_f(const Expr* phi, const Expr* m) { (void)phi; (void)m; return NULL; }
Expr* flint_num_elliptic_e_inc(const Expr* phi, const Expr* m) { (void)phi; (void)m; return NULL; }
Expr* flint_num_elliptic_pi(const Expr* n, const Expr* m) { (void)n; (void)m; return NULL; }
Expr* flint_num_elliptic_pi_inc(const Expr* n, const Expr* phi, const Expr* m) {
    (void)n; (void)phi; (void)m; return NULL;
}
Expr* flint_num_elliptic_inc_sided(int kind, const Expr* n, const Expr* phi, const Expr* m,
                                   int side_x, int side_y, int side_p) {
    (void)kind; (void)n; (void)phi; (void)m; (void)side_x; (void)side_y; (void)side_p;
    return NULL;
}
Expr* flint_num_pcfd(const Expr* nu, const Expr* z) { (void)nu; (void)z; return NULL; }
bool flint_pcfd_d(double nr, double ni, double zr, double zi, double* rr, double* ri) {
    (void)nr; (void)ni; (void)zr; (void)zi; (void)rr; (void)ri; return false;
}
Expr* flint_num_gegenbauer(const Expr* n, const Expr* lam, const Expr* z) {
    (void)n; (void)lam; (void)z; return NULL;
}
bool flint_gegenbauer_d(double nr, double ni, double lr, double li, double zr, double zi,
                        double* rr, double* ri) {
    (void)nr; (void)ni; (void)lr; (void)li; (void)zr; (void)zi; (void)rr; (void)ri;
    return false;
}
Expr* flint_num_jacobi(int which, const Expr* u, const Expr* m) {
    (void)which; (void)u; (void)m; return NULL;
}
bool flint_jacobi_d(int which, double ur, double ui, double mr, double mi,
                    double* rr, double* ri) {
    (void)which; (void)ur; (void)ui; (void)mr; (void)mi; (void)rr; (void)ri;
    return false;
}
Expr* flint_num_hankel_sph(int code, const Expr* n, const Expr* z) {
    (void)code; (void)n; (void)z; return NULL;
}
bool flint_hankel_sph_d(int code, double nr, double ni, double zr, double zi,
                        double* rr, double* ri) {
    (void)code; (void)nr; (void)ni; (void)zr; (void)zi; (void)rr; (void)ri;
    return false;
}
Expr* flint_num_theta(int a, int prime, const Expr* u, const Expr* q) {
    (void)a; (void)prime; (void)u; (void)q; return NULL;
}
bool flint_theta_d(int a, int prime, double ur, double ui, double qr, double qi,
                   double* rr, double* ri) {
    (void)a; (void)prime; (void)ur; (void)ui; (void)qr; (void)qi; (void)rr; (void)ri;
    return false;
}
Expr* flint_num_weierstrass(int kind, const Expr* u, const Expr* g2, const Expr* g3) {
    (void)kind; (void)u; (void)g2; (void)g3; return NULL;
}
bool flint_weierstrass_d(int kind, double ur, double ui, double g2r, double g2i,
                         double g3r, double g3i, double* rr, double* ri) {
    (void)kind; (void)ur; (void)ui; (void)g2r; (void)g2i; (void)g3r; (void)g3i;
    (void)rr; (void)ri; return false;
}
Expr* flint_num_wp_halfperiods(const Expr* g2, const Expr* g3) { (void)g2; (void)g3; return NULL; }
bool flint_wp_unit_d(int kind, const double z[4], const double tau[4], double* rr, double* ri) {
    (void)kind; (void)z; (void)tau; (void)rr; (void)ri; return false;
}
Expr* flint_num_wp_invariants(const Expr* w1, const Expr* w3) { (void)w1; (void)w3; return NULL; }
Expr* flint_num_betareg(const Expr* z, const Expr* a, const Expr* b) { (void)z; (void)a; (void)b; return NULL; }
bool flint_betareg_d(double zr, double zi, double ar, double ai, double br, double bi,
                     double* rr, double* ri) {
    (void)zr; (void)zi; (void)ar; (void)ai; (void)br; (void)bi; (void)rr; (void)ri; return false;
}
Expr* flint_num_betareg4(const Expr* z0, const Expr* z1, const Expr* a, const Expr* b) {
    (void)z0; (void)z1; (void)a; (void)b; return NULL;
}
Expr* flint_num_carlson_rf(const Expr* x, const Expr* y, const Expr* z) { (void)x; (void)y; (void)z; return NULL; }
Expr* flint_num_jacobi_zeta(const Expr* phi, const Expr* m) { (void)phi; (void)m; return NULL; }
bool flint_carlson_rf_d(double xr, double xi, double yr, double yi, double zr, double zi,
                        double* rr, double* ri) {
    (void)xr; (void)xi; (void)yr; (void)yi; (void)zr; (void)zi; (void)rr; (void)ri; return false;
}
bool flint_betainc_d(double zr, double zi, double ar, double ai, double br, double bi,
                     double* rr, double* ri) {
    (void)zr; (void)zi; (void)ar; (void)ai; (void)br; (void)bi; (void)rr; (void)ri; return false;
}
bool flint_betareg4_d(double z0r, double z0i, double z1r, double z1i, double ar, double ai,
                      double br, double bi, double* rr, double* ri) {
    (void)z0r; (void)z0i; (void)z1r; (void)z1i; (void)ar; (void)ai; (void)br; (void)bi;
    (void)rr; (void)ri; return false;
}
Expr* flint_num_hypergeometric_u(const Expr* a, const Expr* b, const Expr* z) {
    (void)a; (void)b; (void)z; return NULL;
}
Expr* flint_num_bessel_order_deriv(char kind, const Expr* nu, const Expr* z) {
    (void)kind; (void)nu; (void)z; return NULL;
}
Expr* flint_num_struveh(const Expr* nu, const Expr* z) { (void)nu; (void)z; return NULL; }
Expr* flint_num_struvel(const Expr* nu, const Expr* z) { (void)nu; (void)z; return NULL; }
Expr* flint_num_anger_weber(const Expr* nu, const Expr* z, int weber) {
    (void)nu; (void)z; (void)weber; return NULL;
}
Expr* flint_num_anger_weber3(const Expr* nu, const Expr* mu, const Expr* z, int weber) {
    (void)nu; (void)mu; (void)z; (void)weber; return NULL;
}
Expr* flint_num_kelvin(const Expr* nu, const Expr* z, int which) {
    (void)nu; (void)z; (void)which; return NULL;
}
Expr* flint_num_mathieu(const Expr* a, const Expr* q, const Expr* z, int odd, int deriv) {
    (void)a; (void)q; (void)z; (void)odd; (void)deriv; return NULL;
}
Expr* flint_num_mathieu_exponent(const Expr* a, const Expr* q) {
    (void)a; (void)q; return NULL;
}
Expr* flint_num_hyp2f1(const Expr* a, const Expr* b, const Expr* c, const Expr* z) {
    (void)a; (void)b; (void)c; (void)z; return NULL;
}
Expr* flint_num_pfq(const Expr* const* a, size_t p, const Expr* const* b, size_t q,
                    const Expr* z, long outb, long wp0) {
    (void)a; (void)p; (void)b; (void)q; (void)z; (void)outb; (void)wp0; return NULL;
}
Expr* flint_num_hyp0f1(const Expr* b, const Expr* z) {
    (void)b; (void)z; return NULL;
}
Expr* flint_num_pfq_continued(const Expr* const* a, size_t P, const Expr* const* b,
                              const Expr* z) {
    (void)a; (void)P; (void)b; (void)z;
    return NULL;
}
bool flint_pfq_continued_d(const double* ar, const double* ai, size_t P,
                           const double* br, const double* bi,
                           double zr, double zi, double* rr, double* ri) {
    (void)ar; (void)ai; (void)P; (void)br; (void)bi; (void)zr; (void)zi; (void)rr; (void)ri;
    return false;
}
Expr* flint_num_hyp_certified(int kind, int reg, const Expr* const* a, size_t p,
                              const Expr* const* b, size_t q, const Expr* z) {
    (void)kind; (void)reg; (void)a; (void)p; (void)b; (void)q; (void)z; return NULL;
}
bool flint_hyp_certified_d(int kind, int reg, const double* ar, const double* ai, size_t p,
                           const double* br, const double* bi, size_t q,
                           double zr, double zi, double* rr, double* ri) {
    (void)kind; (void)reg; (void)ar; (void)ai; (void)p; (void)br; (void)bi; (void)q;
    (void)zr; (void)zi; (void)rr; (void)ri; return false;
}
Expr* flint_num_meijerg(const Expr* const* a, size_t n, size_t p,
                        const Expr* const* b, size_t m, size_t q,
                        const Expr* z, const Expr* r) {
    (void)a; (void)n; (void)p; (void)b; (void)m; (void)q; (void)z; (void)r; return NULL;
}
Expr* flint_num_hardy(const Expr* t, int theta) { (void)t; (void)theta; return NULL; }
bool flint_hardy_d(int theta, double tr, double ti, double* rr, double* ri) {
    (void)theta; (void)tr; (void)ti; (void)rr; (void)ri; return false;
}
bool flint_mg_eval_d(const double* ar, const double* ai, size_t n, size_t p,
                     const double* br, const double* bi, size_t m, size_t q,
                     double r, double zr, double zi,
                     double* rr, double* ri, bool* is_c) {
    (void)ar; (void)ai; (void)n; (void)p; (void)br; (void)bi; (void)m; (void)q;
    (void)r; (void)zr; (void)zi; (void)rr; (void)ri; (void)is_c; return false;
}
bool flint_mg_laurent(size_t nf, const double* x, const int* s, const int* e,
                      size_t T, long* v, double* out) {
    (void)nf; (void)x; (void)s; (void)e; (void)T; (void)v; (void)out; return false;
}
Expr* flint_num_dirichlet_l(const Expr* s, uint64_t q, uint64_t den,
                            flint_chi_exp_fn fn, const void* ctx,
                            int neul, const uint64_t* eul_p, const uint64_t* eul_num) {
    (void)s; (void)q; (void)den; (void)fn; (void)ctx; (void)neul; (void)eul_p; (void)eul_num;
    return NULL;
}
bool flint_dirichlet_l_interval(double lo, double hi, uint64_t q, uint64_t den,
                                flint_chi_exp_fn fn, const void* ctx,
                                int neul, const uint64_t* eul_p, const uint64_t* eul_num,
                                double* out_lo, double* out_hi) {
    (void)lo; (void)hi; (void)q; (void)den; (void)fn; (void)ctx; (void)neul; (void)eul_p;
    (void)eul_num; (void)out_lo; (void)out_hi; return false;
}
void  flint_num_bridge_init(void) { /* no FLINT/MPFR: nothing to register */ }
Expr* flint_num_gammareg(const Expr* a, const Expr* z0, const Expr* z1) {
    (void)a; (void)z0; (void)z1; return NULL;
}
Expr* flint_num_inverse_gammareg(const Expr* a, const Expr* z0, const Expr* s) {
    (void)a; (void)z0; (void)s; return NULL;
}
Expr* flint_num_inverse_betareg(const Expr* z0, const Expr* s, const Expr* a, const Expr* b) {
    (void)z0; (void)s; (void)a; (void)b; return NULL;
}


Expr* flint_num_appell(int kind, const Expr* const* args, int n) {
    (void)kind; (void)args; (void)n; return NULL;
}
bool flint_appell_d(int kind, const double* re, const double* im, double* rr, double* ri) {
    (void)kind; (void)re; (void)im; (void)rr; (void)ri; return false;
}
#endif

/* ------------------------------------------------------------------ */
/*  The numeric tail of a builtin (always compiled)                    */
/* ------------------------------------------------------------------ */

static bool nb_is_number(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.arg_count != 2) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return true;
    return h == SYM_Complex && nb_is_number(e->data.function.args[0]) &&
           nb_is_number(e->data.function.args[1]);
}

bool flint_num_call_inexact(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return false;
    bool inexact = false;
    for (size_t i = 0; i < call->data.function.arg_count; i++) {
        const Expr* a = call->data.function.args[i];
        if (!nb_is_number(a)) return false;
        if (arg_is_inexact(a)) inexact = true;
    }
    return inexact;
}

Expr* flint_num_for_call(Expr* r, const Expr* call) {
    if (!r) return NULL;
#ifdef USE_MPFR
    long bits = 0;
    for (size_t i = 0; i < call->data.function.arg_count; i++) {
        long b = numeric_min_inexact_bits(call->data.function.args[i]);
        if (b > 0 && (bits == 0 || b < bits)) bits = b;
    }
    return bits <= 53 ? numeric_lower_mpfr_to_machine(r) : r;
#else
    (void)call;
    return r;
#endif
}

/* See flint_num_bridge.h.  Both helpers have no-FLINT stubs (false / -2), so
 * this compiles in every configuration and reports -2 there. */
#include "poly/flint_qqbar.h"   /* flint_qqbar_part_sign */
int flint_cert_real_sign(const Expr* e) {
    int rs, is;
    if (!e || !flint_cert_parts_sign(e, &rs, &is)) return -2;
    if (rs != 2 && is == 0) return rs;
    if (rs != 2 && is != 2) return 2;            /* certified non-real */
    /* undecided at the top precision: an exact zero, or a real constant
     * written with I -- decided exactly for a constant algebraic number */
    int qr = flint_qqbar_part_sign(e, 0);
    if (qr == -2) return 2;
    return flint_qqbar_part_sign(e, 1) == 0 ? qr : 2;
}
