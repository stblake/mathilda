/* root_numeric.c — see root_numeric.h for the pipeline overview.
 *
 * The hard part of numerically evaluating Root[Function[p[#]], k] is
 * *root selection*: a naive Newton iteration from an unverified guess
 * can land in any basin of attraction and silently return a different
 * root than the user asked for.  The algorithm below guarantees
 * correctness in three layers:
 *
 *   - The companion-matrix QR gives us *every* approximate root in one
 *     shot, so canonical position is decidable from the start (no
 *     ambiguity about which root the iterate is converging to).
 *
 *   - The Sturm sign-variation count certifies the real-root tally is
 *     correct, so the real/complex partition used in canonical sorting
 *     is provably right (not just a per-root tolerance check that can
 *     misclassify near-real complex pairs).
 *
 *   - The basin-verification step at the end confirms the Newton-
 *     refined root still occupies canonical position k when compared
 *     against the other QR estimates uplifted to refined precision.
 */

#include "root_numeric.h"
#include "term/term_interrupt.h"   /* no memoising a declined result */

#include "expr.h"
#include "common.h"
#include "eval.h"
#include "sym_names.h"
#include "arithmetic.h"
#include "symtab.h"
#include "message.h"       /* mth_msg_suppressed / _note_fired: honour Quiet[] */

#include "poly/zupoly.h"
#include "root_trans.h"
#include "numerical_roots/nroots.h"   /* nroots_root_complex */
#include "poly/poly_eval_mpfr.h"
#include "poly/poly.h"       /* is_polynomial / get_degree_poly / get_all_coeffs_expanded */
#include "expand.h"          /* expr_expand */
#include "rationalize.h"     /* internal_exact_value */

#include "linalg/eigen.h"
#include "linalg/lapack.h"   /* mat_lapack_dgeev_values — machine-precision QR */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdarg.h>
#include <float.h>

#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include <gmp.h>

/* ====================================================================
 *  Diagnostics
 * ================================================================== */
/* root_warn and everything below belong to the arbitrary-precision root
 * solver, compiled only with MPFR; guard the diagnostic too so it is not a lone
 * unused static on the no-MPFR build (-Werror=unused-function). */
#ifdef USE_MPFR
static void root_warn(const char* tag, const char* fmt, ...) {
    /* These are Wolfram-style diagnostics (Root::conv / ::poly / ::indx).  Note
     * the firing so Check[] can detect it, then stay silent under Quiet[] — the
     * .m integrators (ParallelMixedTower, ...) run these root numericalisations
     * inside Quiet[] and expect the messages suppressed exactly as Mathematica
     * suppresses its own internals.  Matches the ops_msg pattern in assoc_ops.c. */
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(0, "Root", tag, fmt, ap);
    va_end(ap);
}

/* ====================================================================
 *  Step 1: extract polynomial and k from Root[Function[poly_in_slot], k]
 * ================================================================== */

/* Build a fresh Expr representing Slot[1]. */
static Expr* make_slot1(void) {
    Expr* one = expr_new_integer(1);
    Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot),
                                   (Expr*[]){ one }, 1);
    return slot;
}

/* True iff the candidate is `Root[Function[<body>], <integer-k>]`
 * with a positive integer k.  On success, *body_out is set to a
 * borrowed pointer into the Root tree and *k_out receives k. */
static bool parse_root_call(const Expr* e, Expr** body_out, int64_t* k_out) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (!head_is(e, SYM_Root)) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* fn = e->data.function.args[0];
    Expr* kx = e->data.function.args[1];
    if (!fn || fn->type != EXPR_FUNCTION || !head_is(fn, SYM_Function)
        || fn->data.function.arg_count != 1) return false;
    if (!kx || kx->type != EXPR_INTEGER || kx->data.integer < 1) return false;
    *body_out = fn->data.function.args[0];
    *k_out    = kx->data.integer;
    return true;
}

/* ====================================================================
 *  Step 2: squarefree part via Yun (rad(p) = p / gcd(p, p'))
 * ================================================================== */

/* In-place derivative of p with respect to the polynomial variable.
 * Returns a fresh ZUPoly p' with p'[i] = (i+1) * p[i+1].  The zero
 * polynomial's derivative is zero. */
static ZUPoly* zupoly_derivative(const ZUPoly* p) {
    if (p->deg <= 0) return zupoly_zero();
    ZUPoly* q = zupoly_new(p->deg);
    mpz_t coef; mpz_init(coef);
    for (int i = 1; i <= p->deg; i++) {
        mpz_mul_ui(coef, p->c[i], (unsigned long)i);
        zupoly_setcoef(q, i - 1, coef);
    }
    mpz_clear(coef);
    return q;
}

/* Squarefree radical of p: p / gcd(p, p').  Always returns a fresh
 * ZUPoly with positive leading coefficient. */
static ZUPoly* zupoly_squarefree_part(const ZUPoly* p) {
    ZUPoly* dp = zupoly_derivative(p);
    ZUPoly* g  = zupoly_gcd(p, dp);
    ZUPoly* r  = zupoly_divexact(p, g);
    zupoly_free(dp);
    zupoly_free(g);
    if (!r) return zupoly_copy(p);   /* fallback: leave as-is */
    /* Normalize leading sign positive. */
    if (r->deg >= 0 && mpz_sgn(r->c[r->deg]) < 0) {
        ZUPoly* neg = zupoly_neg(r);
        zupoly_free(r);
        r = neg;
    }
    return r;
}

/* ====================================================================
 *  Step 3: Frobenius companion matrix at MPFR precision
 *
 *  For p(x) = c_n x^n + c_{n-1} x^{n-1} + ... + c_0, the companion
 *  matrix is row-major n*n:
 *      C[i, n-1] = -c_i / c_n     (last column = negated normalized lower coeffs)
 *      C[i+1, i] = 1              (sub-diagonal of ones)
 *      else 0.
 *  Its eigenvalues are exactly the roots of p.
 * ================================================================== */
/* Frobenius companion from a real MPFR coefficient array c[0..n]
 * (c[i] = coeff of x^i).  Used by both the exact (ZUPoly, materialised to
 * MPFR) and inexact (machine-real / rational) Root paths. */
static void build_companion_matrix_real(const mpfr_t* c, int n, mpfr_prec_t bits,
                                        mpfr_t** out_mat, size_t* out_n) {
    *out_n = (size_t)n;
    mpfr_t* M = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(n * n));
    for (size_t i = 0; i < (size_t)(n * n); i++) {
        mpfr_init2(M[i], bits);
        mpfr_set_zero(M[i], 1);
    }
    for (int i = 0; i + 1 < n; i++) {
        mpfr_set_si(M[(size_t)(i + 1) * (size_t)n + (size_t)i], 1, MPFR_RNDN);
    }
    mpfr_t ratio; mpfr_init2(ratio, bits);
    for (int i = 0; i < n; i++) {
        mpfr_div(ratio, c[i], c[n], MPFR_RNDN);
        mpfr_neg(ratio, ratio, MPFR_RNDN);
        mpfr_set(M[(size_t)i * (size_t)n + (size_t)(n - 1)], ratio, MPFR_RNDN);
    }
    mpfr_clear(ratio);
    *out_mat = M;
}

static void free_mpfr_array(mpfr_t* a, size_t count) {
    if (!a) return;
    for (size_t i = 0; i < count; i++) mpfr_clear(a[i]);
    free(a);
}

/* ====================================================================
 *  Step 4: Sturm sign-variation real-root count
 *
 *  The Sturm chain s_0 = p, s_1 = p', s_{k+2} = -rem(s_k, s_{k+1})
 *  gives V(a) - V(b) = (real roots of p in (a, b]) for a squarefree p,
 *  where V(x) = sign variations in s_0(x), s_1(x), ..., s_m(x).
 *
 *  We evaluate at +/- infinity via the leading coefficient signs:
 *  sign(s_k(+inf)) = sign(leading_coef(s_k))
 *  sign(s_k(-inf)) = sign(leading_coef(s_k)) * (-1)^deg(s_k)
 * ================================================================== */
static int sturm_real_root_count(const ZUPoly* p) {
    if (p->deg <= 0) return 0;
    /* Build chain in a dynamic array. */
    int cap = p->deg + 2;
    ZUPoly** chain = (ZUPoly**)malloc(sizeof(ZUPoly*) * (size_t)cap);
    int n = 0;
    chain[n++] = zupoly_copy(p);
    chain[n++] = zupoly_derivative(p);
    while (chain[n - 1]->deg > 0) {
        const ZUPoly* a = chain[n - 2];
        const ZUPoly* b = chain[n - 1];
        ZUPoly *q, *r;
        if (!zupoly_pseudodivrem(a, b, &q, &r)) {
            zupoly_free(q); zupoly_free(r);
            break;
        }
        zupoly_free(q);
        if (r->deg < 0) { zupoly_free(r); break; }
        /* zupoly_pseudodivrem yields  lc(b)^N * a = q*b + r,  where
         * N = deg(a) - deg(b) + 1.  The true Euclidean remainder R is
         * R = r / lc(b)^N.  Sturm requires the chain successor to be a
         * positive scalar multiple of -R, i.e.
         *   - if lc(b) > 0, or lc(b) < 0 with N even: use -r
         *   - if lc(b) < 0 with N odd:               use  r
         * (The opposite sign cancels the sign of lc(b)^N.) */
        int lc_sgn = mpz_sgn(b->c[b->deg]);
        int N = a->deg - b->deg + 1;
        bool negate = !(lc_sgn < 0 && (N % 2 == 1));
        ZUPoly* signed_r = negate ? zupoly_neg(r) : zupoly_copy(r);
        zupoly_free(r);
        /* Primitive part keeps the leading-coefficient sign, so the
         * sign chosen above survives content removal. */
        ZUPoly* pr = zupoly_primitive_part(signed_r);
        zupoly_free(signed_r);
        chain[n++] = pr;
        if (n >= cap) break;
    }

    /* Sign variations at +inf and -inf. */
    int V_pos = 0, V_neg = 0;
    int prev_pos = 0, prev_neg = 0; /* prior nonzero sign */
    for (int i = 0; i < n; i++) {
        if (chain[i]->deg < 0) continue;  /* zero entry */
        int sgn_lc = mpz_sgn(chain[i]->c[chain[i]->deg]);
        if (sgn_lc == 0) continue;
        int sgn_pos = sgn_lc;
        int sgn_neg = (chain[i]->deg % 2 == 0) ? sgn_lc : -sgn_lc;
        if (prev_pos != 0 && sgn_pos != prev_pos) V_pos++;
        if (prev_neg != 0 && sgn_neg != prev_neg) V_neg++;
        prev_pos = sgn_pos;
        prev_neg = sgn_neg;
    }

    for (int i = 0; i < n; i++) zupoly_free(chain[i]);
    free(chain);
    return V_neg - V_pos;
}

/* ====================================================================
 *  Step 5: canonical sort
 * ================================================================== */
int root_canonical_cmp_mpfr(const mpfr_t a_re, const mpfr_t a_im, int a_real,
                            const mpfr_t b_re, const mpfr_t b_im, int b_real) {
    if (a_real && !b_real) return -1;
    if (!a_real && b_real) return  1;
    if (a_real && b_real) {
        int c = mpfr_cmp(a_re, b_re);
        if (c < 0) return -1;
        if (c > 0) return  1;
        return 0;
    }
    /* both complex */
    int c = mpfr_cmp(a_re, b_re);
    if (c < 0) return -1;
    if (c > 0) return  1;
    /* by |im| ascending */
    mpfr_t aa, bb;
    mpfr_init2(aa, mpfr_get_prec(a_im));
    mpfr_init2(bb, mpfr_get_prec(b_im));
    mpfr_abs(aa, a_im, MPFR_RNDN);
    mpfr_abs(bb, b_im, MPFR_RNDN);
    c = mpfr_cmp(aa, bb);
    mpfr_clear(aa); mpfr_clear(bb);
    if (c < 0) return -1;
    if (c > 0) return  1;
    /* tie-break: smaller im (more negative) first */
    int sa = mpfr_sgn(a_im);
    int sb = mpfr_sgn(b_im);
    if (sa < sb) return -1;
    if (sa > sb) return  1;
    return 0;
}

/* Classify a single QR-derived eigenvalue as real if |Im| <
 * `tol_factor` * max(1, |Re|).  `tol_factor` is typically
 * 2^(-bits/2). */
static int classify_real(const mpfr_t re, const mpfr_t im,
                         const mpfr_t tol_factor) {
    mpfr_prec_t bits = mpfr_get_prec(re);
    mpfr_t scale, bound, abs_im;
    mpfr_init2(scale, bits);
    mpfr_init2(bound, bits);
    mpfr_init2(abs_im, bits);
    mpfr_abs(scale, re, MPFR_RNDN);
    mpfr_t one; mpfr_init2(one, bits); mpfr_set_ui(one, 1, MPFR_RNDN);
    if (mpfr_cmp(scale, one) < 0) mpfr_set(scale, one, MPFR_RNDN);
    mpfr_mul(bound, scale, tol_factor, MPFR_RNDN);
    mpfr_abs(abs_im, im, MPFR_RNDN);
    int is_real = (mpfr_cmp(abs_im, bound) <= 0) ? 1 : 0;
    mpfr_clear(scale); mpfr_clear(bound); mpfr_clear(abs_im); mpfr_clear(one);
    return is_real;
}

/* Compare two QR estimates x, y of mathematically comparable quantities,
 * treating them as EQUAL when |x - y| <= tol * scale.  The estimates carry
 * roundoff of their own -- a purely imaginary root's real part comes back as
 * +-1e-17 noise from LAPACK, and the noise differs between LAPACK builds
 * (Accelerate vs OpenBLAS) -- so an exact comparison lets that noise, not the
 * canonical order, decide: Root[49 + 18 #^2 + #^4 &, 4] was +3.83 I on macOS and
 * another root on Linux. */
static int cmp_within(const mpfr_t x, const mpfr_t y, const mpfr_t tol_abs) {
    mpfr_t d; mpfr_init2(d, mpfr_get_prec(x));
    mpfr_sub(d, x, y, MPFR_RNDN);
    int c = 0;
    if (mpfr_cmpabs(d, tol_abs) > 0) c = mpfr_sgn(d);
    mpfr_clear(d);
    return c;
}

/* root_canonical_cmp_mpfr's order on ESTIMATES: Re and |Im| compare equal
 * within tol_rel * max(1, |a|, |b|). */
static int canonical_cmp_estimates(const mpfr_t a_re, const mpfr_t a_im, int a_real,
                                   const mpfr_t b_re, const mpfr_t b_im, int b_real,
                                   const mpfr_t tol_rel) {
    if (a_real != b_real) return a_real ? -1 : 1;
    mpfr_prec_t bits = mpfr_get_prec(a_re);
    mpfr_t sc, t, tol, aa, bb;
    mpfr_inits2(bits, sc, t, tol, aa, bb, (mpfr_ptr)0);
    mpfr_set_ui(sc, 1, MPFR_RNDN);
    mpfr_hypot(t, a_re, a_im, MPFR_RNDN); mpfr_max(sc, sc, t, MPFR_RNDN);
    mpfr_hypot(t, b_re, b_im, MPFR_RNDN); mpfr_max(sc, sc, t, MPFR_RNDN);
    mpfr_mul(tol, sc, tol_rel, MPFR_RNDN);
    int c = cmp_within(a_re, b_re, tol);
    if (c == 0 && !a_real) {
        mpfr_abs(aa, a_im, MPFR_RNDN);
        mpfr_abs(bb, b_im, MPFR_RNDN);
        c = cmp_within(aa, bb, tol);
        if (c == 0) {                 /* conjugates: more-negative Im first */
            int sa = mpfr_sgn(a_im), sb = mpfr_sgn(b_im);
            c = (sa < sb) ? -1 : (sa > sb) ? 1 : 0;
        }
    }
    mpfr_clears(sc, t, tol, aa, bb, (mpfr_ptr)0);
    return c;
}

/* Sort an array of root candidates in canonical order.  Each root
 * carries (re, im, is_real).  We use the same backing arrays directly
 * (in-place insertion sort -- n is small, typically <= 10).  `tol_rel` is the
 * relative accuracy of the estimates (see canonical_cmp_estimates). */
static void canonical_sort_roots(mpfr_t* re, mpfr_t* im, int* is_real,
                                 size_t n, const mpfr_t tol_rel) {
    mpfr_prec_t bits = (n > 0) ? mpfr_get_prec(re[0]) : 53;
    for (size_t i = 1; i < n; i++) {
        for (size_t j = i; j > 0; j--) {
            int c = canonical_cmp_estimates(re[j], im[j], is_real[j],
                                            re[j - 1], im[j - 1], is_real[j - 1],
                                            tol_rel);
            if (c >= 0) break;
            /* swap j and j-1 */
            mpfr_t tmp; mpfr_init2(tmp, bits);
            mpfr_set(tmp, re[j], MPFR_RNDN);
            mpfr_set(re[j], re[j - 1], MPFR_RNDN);
            mpfr_set(re[j - 1], tmp, MPFR_RNDN);
            mpfr_set(tmp, im[j], MPFR_RNDN);
            mpfr_set(im[j], im[j - 1], MPFR_RNDN);
            mpfr_set(im[j - 1], tmp, MPFR_RNDN);
            int tib = is_real[j];
            is_real[j] = is_real[j - 1];
            is_real[j - 1] = tib;
            mpfr_clear(tmp);
        }
    }
}

/* ====================================================================
 *  Step 6: Newton refinement at high precision
 *
 *  Standard Newton: x_{k+1} = x_k - p(x_k) / p'(x_k), using the fused
 *  Horner evaluator from poly_eval_mpfr.  Converges quadratically on
 *  simple roots.  Halts when |p(x_k)| / |p'(x_k)| < 2^(-tol_bits) relative
 *  to scale, tol_bits being the precision of the ANSWER (plus a guard), not
 *  the working precision `bits`.  The evaluation noise of p near a root of
 *  condition number kappa is about kappa 2^-bits, so a tolerance tied to
 *  `bits` (2^(-bits + 8)) failed for every kappa > 2^8 at every precision --
 *  escalating the precision moved the tolerance with it (Root::conv on a
 *  squarefree degree-16 polynomial with clustered roots, the residue field
 *  tower of Trager's K0 route).  With the tolerance fixed by the answer, a
 *  larger `bits` lowers the noise below it.
 *
 *  Returns true on convergence, false on stall.
 * ================================================================== */
#define ROOT_NEWTON_MAX_ITER 100

static bool newton_refine_real(const mpfr_t* coeffs, int deg,
                               mpfr_t x, mpfr_prec_t bits, mpfr_prec_t tol_bits) {
    mpfr_t pv, dpv, step, abs_step, tol, abs_x;
    mpfr_init2(pv, bits); mpfr_init2(dpv, bits);
    mpfr_init2(step, bits); mpfr_init2(abs_step, bits);
    mpfr_init2(tol, bits); mpfr_init2(abs_x, bits);

    mpfr_set_ui(tol, 1, MPFR_RNDN);
    mpfr_div_2si(tol, tol, (long)tol_bits, MPFR_RNDN);

    bool converged = false;
    for (int it = 0; it < ROOT_NEWTON_MAX_ITER; it++) {
        poly_eval_real_mpfr(coeffs, deg, x, pv, &dpv);
        if (mpfr_zero_p(dpv)) break;
        mpfr_div(step, pv, dpv, MPFR_RNDN);
        mpfr_sub(x, x, step, MPFR_RNDN);

        mpfr_abs(abs_step, step, MPFR_RNDN);
        mpfr_abs(abs_x, x, MPFR_RNDN);
        mpfr_t bound; mpfr_init2(bound, bits);
        mpfr_set_ui(bound, 1, MPFR_RNDN);
        if (mpfr_cmp(abs_x, bound) > 0) mpfr_set(bound, abs_x, MPFR_RNDN);
        mpfr_mul(bound, bound, tol, MPFR_RNDN);
        bool tiny = mpfr_cmp(abs_step, bound) <= 0;
        mpfr_clear(bound);
        if (tiny) { converged = true; break; }
    }

    mpfr_clear(pv); mpfr_clear(dpv);
    mpfr_clear(step); mpfr_clear(abs_step);
    mpfr_clear(tol); mpfr_clear(abs_x);
    return converged;
}

static bool newton_refine_complex(const mpfr_t* coeffs, int deg,
                                  mpfr_t xr, mpfr_t xi, mpfr_prec_t bits, mpfr_prec_t tol_bits) {
    mpfr_t pr, pi, dpr, dpi;
    mpfr_t denom, sr, si, abs_step, tol, scale, mag2;
    mpfr_init2(pr, bits); mpfr_init2(pi, bits);
    mpfr_init2(dpr, bits); mpfr_init2(dpi, bits);
    mpfr_init2(denom, bits); mpfr_init2(sr, bits); mpfr_init2(si, bits);
    mpfr_init2(abs_step, bits); mpfr_init2(tol, bits);
    mpfr_init2(scale, bits); mpfr_init2(mag2, bits);

    mpfr_set_ui(tol, 1, MPFR_RNDN);
    mpfr_div_2si(tol, tol, (long)tol_bits, MPFR_RNDN);

    bool converged = false;
    for (int it = 0; it < ROOT_NEWTON_MAX_ITER; it++) {
        poly_eval_complex_mpfr(coeffs, deg, xr, xi, pr, pi, &dpr, &dpi);
        /* step = p / p'  (complex division) */
        mpfr_mul(denom, dpr, dpr, MPFR_RNDN);
        mpfr_mul(mag2, dpi, dpi, MPFR_RNDN);
        mpfr_add(denom, denom, mag2, MPFR_RNDN);
        if (mpfr_zero_p(denom)) break;
        /* step = (p * conj(p')) / |p'|^2 */
        mpfr_mul(sr, pr, dpr, MPFR_RNDN);
        mpfr_mul(mag2, pi, dpi, MPFR_RNDN);
        mpfr_add(sr, sr, mag2, MPFR_RNDN);
        mpfr_div(sr, sr, denom, MPFR_RNDN);
        mpfr_mul(si, pi, dpr, MPFR_RNDN);
        mpfr_mul(mag2, pr, dpi, MPFR_RNDN);
        mpfr_sub(si, si, mag2, MPFR_RNDN);
        mpfr_div(si, si, denom, MPFR_RNDN);
        mpfr_sub(xr, xr, sr, MPFR_RNDN);
        mpfr_sub(xi, xi, si, MPFR_RNDN);

        mpfr_mul(mag2, sr, sr, MPFR_RNDN);
        mpfr_mul(abs_step, si, si, MPFR_RNDN);
        mpfr_add(mag2, mag2, abs_step, MPFR_RNDN);
        mpfr_sqrt(abs_step, mag2, MPFR_RNDN);
        mpfr_mul(mag2, xr, xr, MPFR_RNDN);
        mpfr_mul(scale, xi, xi, MPFR_RNDN);
        mpfr_add(mag2, mag2, scale, MPFR_RNDN);
        mpfr_sqrt(scale, mag2, MPFR_RNDN);
        mpfr_t one; mpfr_init2(one, bits); mpfr_set_ui(one, 1, MPFR_RNDN);
        if (mpfr_cmp(scale, one) < 0) mpfr_set(scale, one, MPFR_RNDN);
        mpfr_mul(scale, scale, tol, MPFR_RNDN);
        bool tiny = mpfr_cmp(abs_step, scale) <= 0;
        mpfr_clear(one);
        if (tiny) { converged = true; break; }
    }

    mpfr_clear(pr); mpfr_clear(pi);
    mpfr_clear(dpr); mpfr_clear(dpi);
    mpfr_clear(denom); mpfr_clear(sr); mpfr_clear(si);
    mpfr_clear(abs_step); mpfr_clear(tol);
    mpfr_clear(scale); mpfr_clear(mag2);
    return converged;
}

/* Compute all n roots into eval_re/eval_im (pre-init'd at wp).  For a
 * machine-precision request, solve the double companion with LAPACK dgeev —
 * ~two orders of magnitude faster than the MPFR QR and what every CAS uses at
 * this precision; the k-th root is then still selected canonically and lifted
 * to full precision by Newton, so the answer is unchanged.  Falls back to the
 * MPFR QR when LAPACK is absent, a coefficient overflows a double, or the
 * leading coefficient is ~0, and always for above-machine precision.  Returns
 * 0 on success. */
static int compute_all_roots_real_uncached(const mpfr_t* c_wp, int n, mpfr_prec_t wp,
                                           bool want_machine,
                                           mpfr_t* eval_re, mpfr_t* eval_im);

/* The eigenvalues of the last few companion matrices, keyed by the
 * coefficients themselves (exact MPFR equality), the working precision and
 * the machine flag.  N of a RootSum expands to Root[p, 1] + ... + Root[p, d]:
 * every k re-solved the same degree-d polynomial (the Root memo is per k), so
 * a degree-32 RootSum at one point paid 32 MPFR QR iterations of a 32 x 32
 * matrix -- 7 s at machine precision, 29 s at 15 digits.  Each k still does
 * its own selection and Newton refinement from the shared approximations. */
#define RQR_CACHE 8
typedef struct {
    int used, n;
    mpfr_prec_t wp;
    bool machine;
    mpfr_t* coef;              /* n + 1 */
    mpfr_t* re;                /* n */
    mpfr_t* im;                /* n */
} RqrSlot;
static RqrSlot g_rqr[RQR_CACHE];
static unsigned g_rqr_next;
static int g_rqr_atexit;

static void rqr_slot_clear(RqrSlot* s) {
    if (!s->used) return;
    free_mpfr_array(s->coef, (size_t)s->n + 1);
    free_mpfr_array(s->re, (size_t)s->n);
    free_mpfr_array(s->im, (size_t)s->n);
    s->used = 0;
}

static void rqr_cache_clear(void) {
    for (unsigned i = 0; i < RQR_CACHE; i++) rqr_slot_clear(&g_rqr[i]);
}

static mpfr_t* rqr_copy(const mpfr_t* src, size_t len, mpfr_prec_t prec) {
    mpfr_t* a = (mpfr_t*)malloc(sizeof(mpfr_t) * (len ? len : 1));
    for (size_t i = 0; i < len; i++) {
        mpfr_init2(a[i], prec);
        mpfr_set(a[i], src[i], MPFR_RNDN);
    }
    return a;
}

static int compute_all_roots_real(const mpfr_t* c_wp, int n, mpfr_prec_t wp,
                                  bool want_machine,
                                  mpfr_t* eval_re, mpfr_t* eval_im) {
    for (unsigned i = 0; i < RQR_CACHE; i++) {
        RqrSlot* s = &g_rqr[i];
        if (!s->used || s->n != n || s->wp != wp || s->machine != want_machine) continue;
        bool same = true;
        for (int j = 0; j <= n && same; j++) same = mpfr_equal_p(s->coef[j], c_wp[j]) != 0;
        if (!same) continue;
        for (int j = 0; j < n; j++) {
            mpfr_set(eval_re[j], s->re[j], MPFR_RNDN);
            mpfr_set(eval_im[j], s->im[j], MPFR_RNDN);
        }
        return 0;
    }
    int st = compute_all_roots_real_uncached(c_wp, n, wp, want_machine, eval_re, eval_im);
    if (st != 0 || n < 2) return st;
    if (!g_rqr_atexit) { g_rqr_atexit = 1; atexit(rqr_cache_clear); }
    RqrSlot* s = &g_rqr[g_rqr_next++ % RQR_CACHE];
    rqr_slot_clear(s);
    mpfr_prec_t cp = wp;
    for (int j = 0; j <= n; j++)
        if (mpfr_get_prec(c_wp[j]) > cp) cp = mpfr_get_prec(c_wp[j]);
    s->coef = rqr_copy(c_wp, (size_t)n + 1, cp);
    s->re = rqr_copy((const mpfr_t*)eval_re, (size_t)n, wp);
    s->im = rqr_copy((const mpfr_t*)eval_im, (size_t)n, wp);
    s->n = n; s->wp = wp; s->machine = want_machine; s->used = 1;
    return st;
}

static int compute_all_roots_real_uncached(const mpfr_t* c_wp, int n, mpfr_prec_t wp,
                                           bool want_machine,
                                           mpfr_t* eval_re, mpfr_t* eval_im) {
#ifdef USE_LAPACK
    if (want_machine && n >= 1) {
        double cn = mpfr_get_d(c_wp[n], MPFR_RNDN);
        if (cn != 0.0 && isfinite(cn)) {
            double* A  = (double*)calloc((size_t)n * (size_t)n, sizeof(double));
            double* wr = (double*)malloc((size_t)n * sizeof(double));
            double* wi = (double*)malloc((size_t)n * sizeof(double));
            if (A && wr && wi) {
                bool ok = true;
                /* Column-major Frobenius companion (LAPACK convention). */
                for (int i = 1; i < n; i++)
                    A[(size_t)i + (size_t)(i - 1) * (size_t)n] = 1.0;
                for (int i = 0; i < n && ok; i++) {
                    double ci = mpfr_get_d(c_wp[i], MPFR_RNDN);
                    if (!isfinite(ci)) ok = false;
                    else A[(size_t)i + (size_t)(n - 1) * (size_t)n] = -ci / cn;
                }
                if (ok && mat_lapack_dgeev_values(n, A, n, wr, wi) == 0) {
                    for (int i = 0; i < n; i++) {
                        mpfr_set_d(eval_re[i], wr[i], MPFR_RNDN);
                        mpfr_set_d(eval_im[i], wi[i], MPFR_RNDN);
                    }
                    free(A); free(wr); free(wi);
                    return 0;
                }
            }
            free(A); free(wr); free(wi);
        }
        /* fall through to the MPFR QR on any LAPACK-path bail. */
    }
#else
    (void)want_machine;
#endif
    mpfr_t* M = NULL;
    size_t Nmat = 0;
    build_companion_matrix_real(c_wp, n, wp, &M, &Nmat);
    int st = eigen_all_eigenvalues_real_mpfr(M, Nmat, wp, eval_re, eval_im);
    free_mpfr_array(M, Nmat * Nmat);
    return st;
}

/* ====================================================================
 *  Shared solver back-half.  Given the raw real coefficient array
 *  c_wp[0..n] (c_wp[i] = coeff of x^i) at working precision, find the k-th
 *  canonical root and refine it.  `sturm_n_real` is the certified real-root
 *  count for the exact (integer) path, or -1 when unavailable (inexact
 *  coefficients), in which case Sturm reconciliation is skipped.  Both the
 *  exact ZUPoly path and the inexact machine-real path funnel through here, so
 *  the canonical ordering — hence the meaning of k — is identical across them.
 * ================================================================== */
static Expr* solve_root_core(const mpfr_t* c_wp, int n, int64_t k,
                             mpfr_prec_t target_bits, mpfr_prec_t out_bits,
                             int sturm_n_real, bool want_machine) {
    if (n <= 0) return NULL;
    if (k < 1 || k > n) return NULL;   /* Root::indx is reported where Root is formed */

    /* Working precision: 2*target + 64 for QR; refinement uses target + 32.
     * c_wp is supplied at wp by the caller (same formula). */
    mpfr_prec_t wp = 2 * target_bits + 64;
    mpfr_prec_t rp = target_bits + 32;

    /* ---- Steps 3-4: all roots (LAPACK for machine, else MPFR QR) ---- */
    size_t Nmat = (size_t)n;
    mpfr_t* eval_re = (mpfr_t*)malloc(sizeof(mpfr_t) * Nmat);
    mpfr_t* eval_im = (mpfr_t*)malloc(sizeof(mpfr_t) * Nmat);
    for (size_t i = 0; i < Nmat; i++) {
        mpfr_init2(eval_re[i], wp);
        mpfr_init2(eval_im[i], wp);
    }
    int qr_status = compute_all_roots_real(c_wp, n, wp, want_machine,
                                           eval_re, eval_im);
    if (qr_status != 0) {
        free_mpfr_array(eval_re, Nmat);
        free_mpfr_array(eval_im, Nmat);
        root_warn("conv", "QR algorithm did not converge at %ld bits.",
                  (long)wp);
        return NULL;
    }

    /* ---- Step 4b: Sturm certificate (exact path only) ---- */
    /* Tolerance for QR real-classification: 2^(-wp/2). */
    mpfr_t tol_factor; mpfr_init2(tol_factor, wp);
    mpfr_set_ui(tol_factor, 1, MPFR_RNDN);
    mpfr_div_2si(tol_factor, tol_factor, (long)wp / 2, MPFR_RNDN);

    int* is_real_flags = (int*)malloc(sizeof(int) * Nmat);
    int qr_n_real = 0;
    for (size_t i = 0; i < Nmat; i++) {
        is_real_flags[i] = classify_real(eval_re[i], eval_im[i], tol_factor);
        if (is_real_flags[i]) qr_n_real++;
    }
    mpfr_clear(tol_factor);

    if (sturm_n_real >= 0 && qr_n_real != sturm_n_real) {
        /* QR's tolerance-based classification disagrees with Sturm.
         * Reconcile: if Sturm says more reals, label the smallest-|Im|
         * complex pairs as real until counts match.  If Sturm says
         * fewer reals, label the largest-|Im| ones with their real
         * complex flag.  This brings the *count* into agreement while
         * trusting Sturm; Newton refinement at higher precision will
         * resolve any leftover misclassification.
         *
         * If after reconciliation the basin-verify step rejects the
         * pick, the outer driver retries at higher precision. */
        if (qr_n_real < sturm_n_real) {
            /* Promote near-real complex to real. */
            while (qr_n_real < sturm_n_real) {
                int idx_min = -1;
                mpfr_t best; mpfr_init2(best, wp); mpfr_set_zero(best, 1);
                bool any = false;
                for (size_t i = 0; i < Nmat; i++) {
                    if (is_real_flags[i]) continue;
                    mpfr_t a; mpfr_init2(a, wp);
                    mpfr_abs(a, eval_im[i], MPFR_RNDN);
                    if (!any || mpfr_cmp(a, best) < 0) {
                        mpfr_set(best, a, MPFR_RNDN);
                        idx_min = (int)i;
                        any = true;
                    }
                    mpfr_clear(a);
                }
                mpfr_clear(best);
                if (idx_min < 0) break;
                is_real_flags[idx_min] = 1;
                mpfr_set_zero(eval_im[idx_min], 1);
                qr_n_real++;
            }
        } else {
            /* Demote false reals. */
            while (qr_n_real > sturm_n_real) {
                int idx_max = -1;
                mpfr_t best; mpfr_init2(best, wp); mpfr_set_zero(best, 1);
                bool any = false;
                for (size_t i = 0; i < Nmat; i++) {
                    if (!is_real_flags[i]) continue;
                    mpfr_t a; mpfr_init2(a, wp);
                    mpfr_abs(a, eval_im[i], MPFR_RNDN);
                    if (!any || mpfr_cmp(a, best) > 0) {
                        mpfr_set(best, a, MPFR_RNDN);
                        idx_max = (int)i;
                        any = true;
                    }
                    mpfr_clear(a);
                }
                mpfr_clear(best);
                if (idx_max < 0) break;
                is_real_flags[idx_max] = 0;
                qr_n_real--;
            }
        }
    }

    /* ---- Step 5: canonical sort ---- */
    {
        /* Accuracy of the estimates: double from LAPACK (2^-30 leaves room for
         * a mildly ill-conditioned root), else half the MPFR QR precision. */
        mpfr_t tol_rel; mpfr_init2(tol_rel, wp);
        mpfr_set_ui(tol_rel, 1, MPFR_RNDN);
        mpfr_div_2si(tol_rel, tol_rel, want_machine ? 30L : (long)wp / 2, MPFR_RNDN);
        canonical_sort_roots(eval_re, eval_im, is_real_flags, Nmat, tol_rel);
        mpfr_clear(tol_rel);
    }

    /* ---- Pick the k-th candidate ---- */
    size_t idx = (size_t)(k - 1);
    int picked_is_real = is_real_flags[idx];
    mpfr_t pick_re, pick_im;
    mpfr_init2(pick_re, rp);
    mpfr_init2(pick_im, rp);
    mpfr_set(pick_re, eval_re[idx], MPFR_RNDN);
    mpfr_set(pick_im, eval_im[idx], MPFR_RNDN);
    if (picked_is_real) mpfr_set_zero(pick_im, 1);

    /* ---- Step 6: Newton refinement ---- */
    /* Rebuild the raw coefficients at refinement precision (rp) from the
     * working-precision array; poly_eval_*_mpfr wants a plain mpfr_t[]. */
    mpfr_t* coeffs = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(n + 1));
    for (int i = 0; i <= n; i++) {
        mpfr_init2(coeffs[i], rp);
        mpfr_set(coeffs[i], c_wp[i], MPFR_RNDN);
    }
    int deg_out = n;

    bool ok;
    if (picked_is_real) {
        ok = newton_refine_real(coeffs, deg_out, pick_re, rp, out_bits + 8);
    } else {
        ok = newton_refine_complex(coeffs, deg_out, pick_re, pick_im, rp, out_bits + 8);
    }
    poly_eval_mpfr_free_coeffs(coeffs, deg_out);

    /* ---- Step 7: basin verification (only meaningful once Newton has
     * converged) ---- *
     * Confirm that the refined root is closer to the original QR estimate
     * at position idx than to any *other* QR estimate.  This is the
     * classical Newton-basin check and tolerates the noise in QR
     * eigenvalues for clustered roots (notably the Re components of a
     * conjugate pair, which differ only by QR roundoff).  Re-sorting the
     * mixed array would have been brittle for exactly that case. */
    bool same = false;
    if (ok) {
        mpfr_t dist_pick, dist_other, dr, di, sq;
        mpfr_init2(dist_pick, rp);
        mpfr_init2(dist_other, rp);
        mpfr_init2(dr, rp); mpfr_init2(di, rp); mpfr_init2(sq, rp);

        /* Distance squared from refined pick to its own QR estimate. */
        mpfr_sub(dr, pick_re, eval_re[idx], MPFR_RNDN);
        mpfr_sub(di, pick_im, eval_im[idx], MPFR_RNDN);
        mpfr_mul(dist_pick, dr, dr, MPFR_RNDN);
        mpfr_mul(sq, di, di, MPFR_RNDN);
        mpfr_add(dist_pick, dist_pick, sq, MPFR_RNDN);

        /* Minimum distance squared from refined pick to any other QR
         * estimate.  If dist_pick * 4 <= dist_other, the refined root is
         * unambiguously in the idx-basin. */
        bool first = true;
        for (size_t j = 0; j < Nmat; j++) {
            if (j == idx) continue;
            mpfr_t d; mpfr_init2(d, rp);
            mpfr_sub(dr, pick_re, eval_re[j], MPFR_RNDN);
            mpfr_sub(di, pick_im, eval_im[j], MPFR_RNDN);
            mpfr_mul(d, dr, dr, MPFR_RNDN);
            mpfr_mul(sq, di, di, MPFR_RNDN);
            mpfr_add(d, d, sq, MPFR_RNDN);
            if (first || mpfr_cmp(d, dist_other) < 0) {
                mpfr_set(dist_other, d, MPFR_RNDN);
                first = false;
            }
            mpfr_clear(d);
        }

        if (first) {
            /* Only one root — basin trivially correct. */
            same = true;
        } else {
            /* same  <=>  4 * dist_pick < dist_other  (factor 2 in distance) */
            mpfr_mul_2si(dist_pick, dist_pick, 2, MPFR_RNDN);
            same = mpfr_cmp(dist_pick, dist_other) <= 0;
        }
        mpfr_clear(dist_pick); mpfr_clear(dist_other);
        mpfr_clear(dr); mpfr_clear(di); mpfr_clear(sq);
    }

    if (!same) {
        /* Newton stalled or jumped basins (typical for a near-degenerate,
         * clustered root).  For a machine-precision request the canonically
         * sorted eigenvalue estimate is already accurate to double, so fall
         * back to it rather than fail — this keeps the objective evaluable at
         * every point during a numeric optimisation.  A higher-precision
         * request instead reports non-convergence so the caller escalates. */
        if (want_machine) {
            mpfr_set(pick_re, eval_re[idx], MPFR_RNDN);
            if (picked_is_real) mpfr_set_zero(pick_im, 1);
            else                mpfr_set(pick_im, eval_im[idx], MPFR_RNDN);
            same = true;
        } else {
            free_mpfr_array(eval_re, Nmat);
            free_mpfr_array(eval_im, Nmat);
            free(is_real_flags);
            mpfr_clear(pick_re); mpfr_clear(pick_im);
            root_warn("conv", "refinement did not converge at %ld bits.",
                      (long)rp);
            return NULL;
        }
    }

    Expr* out = NULL;
    if (same) {
        /* Round down to target precision. */
        mpfr_t re_out, im_out;
        mpfr_init2(re_out, out_bits); mpfr_init2(im_out, out_bits);
        mpfr_set(re_out, pick_re, MPFR_RNDN);
        mpfr_set(im_out, pick_im, MPFR_RNDN);
        if (picked_is_real) {
            if (want_machine) {
                double v = mpfr_get_d(re_out, MPFR_RNDN);
                out = expr_new_real(v);
            } else {
                out = expr_new_mpfr_copy(re_out);
            }
        } else {
            if (want_machine) {
                Expr* re_e = expr_new_real(mpfr_get_d(re_out, MPFR_RNDN));
                Expr* im_e = expr_new_real(mpfr_get_d(im_out, MPFR_RNDN));
                out = make_complex(re_e, im_e);
            } else {
                Expr* re_e = expr_new_mpfr_copy(re_out);
                Expr* im_e = expr_new_mpfr_copy(im_out);
                out = make_complex(re_e, im_e);
            }
        }
        mpfr_clear(re_out); mpfr_clear(im_out);
    }

    free_mpfr_array(eval_re, Nmat);
    free_mpfr_array(eval_im, Nmat);
    free(is_real_flags);
    mpfr_clear(pick_re); mpfr_clear(pick_im);
    return out;
}

/* Exact (integer ZUPoly) driver: materialise the raw coefficients at working
 * precision, certify the real-root count with Sturm, and solve. */
static Expr* solve_root_at_precision(const ZUPoly* p_squarefree,
                                     int64_t k, mpfr_prec_t target_bits,
                                     mpfr_prec_t out_bits, bool want_machine) {
    int n = p_squarefree->deg;
    if (n <= 0) return NULL;
    mpfr_prec_t wp = 2 * target_bits + 64;

    mpfr_t* c_wp = NULL;
    int dd = -1;
    zupoly_to_mpfr_coeffs(p_squarefree, wp, &c_wp, &dd);
    if (!c_wp || dd != n) { poly_eval_mpfr_free_coeffs(c_wp, dd); return NULL; }

    int sturm_n_real = sturm_real_root_count(p_squarefree);
    Expr* out = solve_root_core(c_wp, n, k, target_bits, out_bits, sturm_n_real, want_machine);
    poly_eval_mpfr_free_coeffs(c_wp, dd);
    return out;
}

/* Convert a fully-numeric real leaf (integer / real / bigint / mpfr /
 * Rational[p,q]) to an MPFR value.  Returns false for anything else —
 * notably a Complex[..] coefficient or a residual symbol — so the caller
 * leaves the Root unevaluated rather than dropping an imaginary part. */
static bool root_real_leaf_to_mpfr(const Expr* e, mpfr_t out) {
    if (!e) return false;
    int64_t nn, dd;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, MPFR_RNDN); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,    MPFR_RNDN); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,  MPFR_RNDN); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,    MPFR_RNDN); return true;
        case EXPR_FUNCTION:
            if (is_rational((Expr*)e, &nn, &dd) && dd != 0) {
                mth_mpfr_set_i64(out, nn, MPFR_RNDN);
                mpfr_t den; mpfr_init2(den, mpfr_get_prec(out));
                mth_mpfr_set_i64(den, dd, MPFR_RNDN);
                mpfr_div(out, out, den, MPFR_RNDN);
                mpfr_clear(den);
                return true;
            }
            return false;
        default: return false;
    }
}

/* Extract the polynomial `body` (a polynomial in Slot[1]) as a raw real MPFR
 * coefficient array c[0..deg] (c[i] = coeff of x^i) at precision `wp`.  On
 * success stores the array (each cell mpfr_init2'd at wp) and its degree and
 * returns true.  Returns false — leaving nothing allocated — when the body is
 * not a Slot[1] polynomial, is constant, or carries a non-numeric or non-real
 * coefficient.  This is the inexact analogue of expr_to_zupoly used when the
 * coefficients are machine reals or rationals (e.g. Root objects produced by
 * Eigenvalues after numeric substitution). */
/* Does the (held) Root body carry a machine real (EXPR_REAL) anywhere? */
static bool root_body_has_machine_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (root_body_has_machine_real(e->data.function.args[i])) return true;
    return false;
}

static bool root_body_to_real_coeffs(Expr* body, Expr* slot1, mpfr_prec_t wp,
                                     bool want_machine,
                                     mpfr_t** coeffs_out, int* deg_out) {
    /* An MPFR request with machine reals in the body: Expand evaluates, so it
     * would do the coefficient arithmetic in doubles ((1 - 2 a + a^2)/(64 a^2)
     * at a = -1.72194 comes out with 53 bits) and every root would be pinned at
     * machine precision however high wp is -- the residual of a RootSum then
     * never shrinks up a precision ladder (PossibleZeroQ read a correct
     * parametric Trager antiderivative as nonzero at a sampled a).  A machine
     * real IS an exact dyadic rational, so take the body's exact value first and
     * let the expansion be exact; the coefficients are rounded once, at wp. */
    Expr* exact_body = NULL;
    if (!want_machine && root_body_has_machine_real(body))
        exact_body = internal_exact_value(body);
    Expr* expanded = expr_expand(exact_body ? exact_body : body);
    if (exact_body) expr_free(exact_body);
    if (!expanded) return false;
    if (!is_polynomial(expanded, &slot1, 1)) { expr_free(expanded); return false; }
    int d = get_degree_poly(expanded, slot1);
    if (d < 1) { expr_free(expanded); return false; }

    Expr** coeffs = NULL;
    if (!get_all_coeffs_expanded(expanded, slot1, d, &coeffs)) {
        expr_free(expanded);
        return false;
    }

    /* Numericalise each coefficient.  For a machine-precision request use the
     * machine (double) mode — far cheaper than MPFR at wp bits, and the result
     * is stored losslessly into the wp-precision cell either way. */
    NumericSpec cs;
    cs.mode = want_machine ? NUMERIC_MODE_MACHINE : NUMERIC_MODE_MPFR;
    cs.bits = (long)wp;

    mpfr_t* rc = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)(d + 1));
    bool ok = true;
    int built = 0;
    for (int i = 0; i <= d && ok; i++) {
        mpfr_init2(rc[i], wp);
        mpfr_set_zero(rc[i], 1);
        built = i + 1;
        Expr* num = eval_and_free(numericalize(coeffs[i], cs));
        ok = root_real_leaf_to_mpfr(num, rc[i]);
        expr_free(num);
    }
    for (int i = 0; i <= d; i++) expr_free(coeffs[i]);
    free(coeffs);
    expr_free(expanded);

    if (!ok) {
        for (int i = 0; i < built; i++) mpfr_clear(rc[i]);
        free(rc);
        return false;
    }
    *coeffs_out = rc;
    *deg_out = d;
    return true;
}

/* Inexact (machine-real / rational coefficient) driver: numericalise the
 * polynomial's coefficients and solve without a Sturm certificate. */
static Expr* solve_root_inexact(Expr* body, int64_t k,
                                mpfr_prec_t target_bits, bool want_machine) {
    Expr* slot1 = make_slot1();
    Expr* out = NULL;
    for (int attempt = 0; attempt < 3 && !out; attempt++) {
        mpfr_prec_t try_bits = target_bits;
        if (attempt > 0)
            try_bits = target_bits + (mpfr_prec_t)(target_bits / 2) * (mpfr_prec_t)attempt;
        mpfr_prec_t wp = 2 * try_bits + 64;

        mpfr_t* rc = NULL;
        int deg = -1;
        if (!root_body_to_real_coeffs(body, slot1, wp, want_machine, &rc, &deg)) {
            /* Genuinely non-numeric / complex / non-polynomial: give up
             * (the Root call is returned verbatim by the caller). */
            break;
        }
        out = solve_root_core(rc, deg, k, try_bits, target_bits, /*sturm=*/-1, want_machine);
        for (int i = 0; i <= deg; i++) mpfr_clear(rc[i]);
        free(rc);
    }
    expr_free(slot1);
    return out;
}

/* ====================================================================
 *  Entry point (uncached core — see the memoising wrapper below)
 * ================================================================== */
/* Does the Root body carry a non-real number?  Root is HoldAll, so its body
 * keeps the bare symbol I unevaluated as well as any Complex[...] literal. */
static bool root_body_has_complex(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (root_body_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* A machine root value (Real, or Complex of numbers) as two doubles. */
static bool root_value_to_cdouble(const Expr* e, double* re, double* im) {
    if (!e) return false;
    if (e->type == EXPR_REAL) { *re = e->data.real; *im = 0.0; return true; }
    if (e->type == EXPR_INTEGER) { *re = (double)e->data.integer; *im = 0.0; return true; }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex
        && e->data.function.arg_count == 2) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        double x, y;
        if (a->type == EXPR_REAL) x = a->data.real;
        else if (a->type == EXPR_INTEGER) x = (double)a->data.integer; else return false;
        if (b->type == EXPR_REAL) y = b->data.real;
        else if (b->type == EXPR_INTEGER) y = (double)b->data.integer; else return false;
        *re = x; *im = y;
        return true;
    }
    return false;
}

/* The distinct roots of rad (canonical order) at machine precision; false if
 * any fails.  re/im hold rad->deg entries. */
static bool root_all_machine(const ZUPoly* rad, double* re, double* im) {
    for (int j = 1; j <= rad->deg; j++) {
        Expr* v = solve_root_at_precision(rad, j, (mpfr_prec_t)DBL_MANT_DIG, (mpfr_prec_t)DBL_MANT_DIG, true);
        bool ok = root_value_to_cdouble(v, &re[j - 1], &im[j - 1]);
        expr_free(v);
        if (!ok) return false;
    }
    return true;
}

/* Root#1: map k, an index into the roots of p counted with multiplicity, to
 * the index of the same root among the distinct roots of rad = rad(p).  The
 * canonical order lists equal roots together, so it suffices to know each
 * distinct root's multiplicity m_j:  m_j = 1 + #{i >= 1 : r_j is a root of
 * g_i},  g_1 = gcd(p, p'),  g_{i+1} = gcd(g_i, g_i').  The roots of rad(g_i)
 * are exactly a subset of those of rad, so each is matched to its nearest
 * distinct root (they are separated by far more than machine rounding).
 * Returns 0 on failure. */
static int64_t root_distinct_index(const ZUPoly* p, const ZUPoly* rad, int64_t k) {
    int m = rad->deg;
    double* re = (double*)malloc(sizeof(double) * (size_t)m);
    double* im = (double*)malloc(sizeof(double) * (size_t)m);
    int* mult = (int*)malloc(sizeof(int) * (size_t)m);
    double* gre = (double*)malloc(sizeof(double) * (size_t)m);
    double* gim = (double*)malloc(sizeof(double) * (size_t)m);
    int64_t out = 0;
    bool ok = re && im && mult && gre && gim && root_all_machine(rad, re, im);
    for (int j = 0; ok && j < m; j++) mult[j] = 1;
    ZUPoly* dp = ok ? zupoly_derivative(p) : NULL;
    ZUPoly* g = ok ? zupoly_gcd(p, dp) : NULL;
    if (dp) zupoly_free(dp);
    while (ok && g && g->deg >= 1) {
        ZUPoly* rg = zupoly_squarefree_part(g);
        if (rg->deg > m || !root_all_machine(rg, gre, gim)) ok = false;
        for (int t = 0; ok && t < rg->deg; t++) {
            int best = -1;
            double bd = 0.0;
            for (int j = 0; j < m; j++) {
                double d = hypot(gre[t] - re[j], gim[t] - im[j]);
                if (best < 0 || d < bd) { best = j; bd = d; }
            }
            mult[best]++;
        }
        zupoly_free(rg);
        ZUPoly* dg = zupoly_derivative(g);
        ZUPoly* gn = zupoly_gcd(g, dg);
        zupoly_free(dg);
        zupoly_free(g);
        g = gn;
    }
    if (g) zupoly_free(g);
    if (ok) {
        int64_t total = 0;
        for (int j = 0; j < m; j++) total += mult[j];
        int64_t cum = 0;
        /* the multiplicities must account for every root of p */
        for (int j = 0; total == p->deg && j < m; j++) {
            cum += mult[j];
            if (k <= cum) { out = j + 1; break; }
        }
    }
    free(re); free(im); free(mult); free(gre); free(gim);
    return out;
}

static Expr* root_numericalize_uncached(const Expr* root_expr, NumericSpec spec) {
    if (root_trans_is_object(root_expr))            /* Root[{f, x0}] */
        return root_trans_numericalize(root_expr, spec);
    Expr* body = NULL;
    int64_t k = 0;
    if (!parse_root_call(root_expr, &body, &k)) return NULL;

    /* Target precision. */
    bool want_machine = (spec.mode == NUMERIC_MODE_MACHINE);
    mpfr_prec_t target_bits = want_machine
        ? (mpfr_prec_t)DBL_MANT_DIG
        : (mpfr_prec_t)spec.bits;
    if (target_bits < 53) target_bits = 53;

    /* Try the exact integer-coefficient path first. */
    Expr* slot1 = make_slot1();
    ZUPoly* p_raw = expr_to_zupoly(body, slot1);
    expr_free(slot1);

    if (p_raw) {
        if (p_raw->deg <= 0) {
            zupoly_free(p_raw);
            root_warn("poly", "polynomial is constant (no roots).");
            return NULL;
        }
        /* Squarefree radical. */
        ZUPoly* p = zupoly_squarefree_part(p_raw);
        if (p->deg < p_raw->deg) {
            /* Root#1: Root[f, k] numbers the deg f roots of f counted with
             * multiplicity, but k indexed the distinct roots of rad(f)
             * (Root[#^2 (# - 1) &, 2] gave 1., k = 3 was out of range). */
            if (k < 1 || k > p_raw->deg) {   /* Root::indx: reported by builtin_root */
                zupoly_free(p); zupoly_free(p_raw);
                return NULL;
            }
            int64_t kd = root_distinct_index(p_raw, p, k);
            if (kd < 1) { zupoly_free(p); zupoly_free(p_raw); return NULL; }
            k = kd;
        }
        zupoly_free(p_raw);

        /* Up to 3 escalations on basin-verify failure. */
        Expr* out = NULL;
        for (int attempt = 0; attempt < 3 && !out; attempt++) {
            mpfr_prec_t try_bits = target_bits;
            if (attempt > 0)
                try_bits = target_bits + (mpfr_prec_t)(target_bits / 2) * (mpfr_prec_t)attempt;
            out = solve_root_at_precision(p, k, try_bits, target_bits, want_machine);
        }
        zupoly_free(p);
        return out;
    }

    /* Non-integer coefficients: fall back to the numeric solver over the
     * polynomial's machine-real / rational coefficients.  This is what lets
     * Root[] objects — e.g. Eigenvalues of a matrix with symbolic entries,
     * after numeric substitution — be numericalised, so N and the numeric
     * optimisers (NMinimize) can evaluate them. */
    Expr* r = solve_root_inexact(body, k, target_bits, want_machine);
    if (r) return r;
    /* Non-real coefficients (Root[#^3 - I # + 1 &, k], the roots of a RootSum
     * over a Gaussian-coefficient denominator): the real-coefficient solvers
     * above decline; solve over C and number the roots as the reference does
     * (nroots_root_complex). */
    if (root_body_has_complex(body)) {
        /* As in root_body_to_real_coeffs: with machine reals in the body an
         * MPFR request must not let Expand do the coefficient arithmetic in
         * doubles, or every root is pinned at 53 bits however high the rung
         * (a RootSum with complex sampled coefficients then held a 2^-60
         * residual through 1000 bits, and PossibleZeroQ read a correct
         * parametric Trager antiderivative, 1/((x^4 + b)^2 (x^4 + a)^(1/4)),
         * as nonzero at a complex sampled b).  A machine real IS an exact
         * dyadic rational: expand its exact value, round once at wp. */
        Expr* exact_body = (!want_machine && root_body_has_machine_real(body))
                         ? internal_exact_value(body) : NULL;
        Expr* s1 = make_slot1();
        r = nroots_root_complex(exact_body ? exact_body : body, s1, k, (long)target_bits, want_machine);
        expr_free(s1);
        if (exact_body) expr_free(exact_body);
    }
    return r;
}

/* ====================================================================
 *  root_numericalize result memo, keyed by (Root[] expr, mode, bits)
 *
 *  N[Root[p, k]] at a fixed precision is a pure, deterministic function of the
 *  Root object and the request: identical inputs always give an identical value
 *  (or the identical non-convergence — the solver reads no mutable global
 *  state).  Yet one numeric verification re-numericalises the *same* Root
 *  constant many times: the ParallelMixedTower verify-gate samples a candidate
 *  antiderivative — which carries Root constants — at dozens of points, and each
 *  sample recomputes those loop-invariant constants from scratch.  When such a
 *  constant's minimal polynomial is one the MPFR companion-QR cannot refine
 *  (high degree, huge coefficients), every recomputation costs three escalating
 *  arbitrary-precision eigen-solves: Integrate[Sqrt[t^7/(1-5 t^2)] // PowerExpand,
 *  t] burned 82 s and 1560 Root::conv lines on TWO deg-16 constants recomputed
 *  260x each.  Memoising collapses that to one solve per (constant, precision).
 *
 *  A Root object is a session-independent constant, so an entry never goes
 *  stale.  Bounded open addressing, reset near full, leaked at exit — the same
 *  discipline as the qqbar caches in flint_qqbar.c.
 * ================================================================== */
#define RNUM_CACHE_SIZE 256u          /* power of two; open addressing */
typedef struct {
    Expr*    key;      /* deep copy of the Root[] expr, for collision-check */
    int      mode;     /* spec.mode */
    long     bits;     /* spec.bits */
    uint64_t h;        /* expr_hash(key) mixed with mode/bits */
    Expr*    val;      /* result (NULL == non-convergence / declined) */
    int      fired;    /* the uncached call emitted >= 1 diagnostic */
    int      used;
} RNumSlot;
static RNumSlot g_rnum_cache[RNUM_CACHE_SIZE];
static size_t   g_rnum_count = 0;

static uint64_t rnum_key_hash(const Expr* root_expr, NumericSpec spec) {
    uint64_t h = expr_hash(root_expr);
    h ^= (uint64_t)spec.mode * 0x9e3779b97f4a7c15ULL;
    h ^= (uint64_t)(unsigned long)spec.bits + 0x165667b19e3779f9ULL;
    return h;
}

static void rnum_cache_reset(void) {
    for (unsigned i = 0; i < RNUM_CACHE_SIZE; i++) {
        if (g_rnum_cache[i].used) {
            expr_free(g_rnum_cache[i].key);
            expr_free(g_rnum_cache[i].val);   /* expr_free(NULL) is a no-op */
            g_rnum_cache[i].used = 0;
        }
    }
    g_rnum_count = 0;
}

/* Probe.  On hit fills *out (a fresh copy, or NULL for a cached non-result) and
 * *fired, and returns 1; on miss returns 0. */
static int rnum_cache_get(const Expr* root_expr, NumericSpec spec, uint64_t h,
                          Expr** out, int* fired) {
    unsigned mask = RNUM_CACHE_SIZE - 1u, i = (unsigned)h & mask;
    for (unsigned probe = 0; probe < RNUM_CACHE_SIZE; probe++) {
        RNumSlot* s = &g_rnum_cache[i];
        if (!s->used) return 0;
        if (s->h == h && s->mode == (int)spec.mode && s->bits == spec.bits
            && expr_eq(s->key, root_expr)) {
            *out   = s->val ? expr_copy(s->val) : NULL;
            *fired = s->fired;
            return 1;
        }
        i = (i + 1u) & mask;
    }
    return 0;   /* table full without a match: treat as a miss */
}

static void rnum_cache_put(const Expr* root_expr, NumericSpec spec, uint64_t h,
                           const Expr* val, int fired) {
    if (g_rnum_count * 4u >= RNUM_CACHE_SIZE * 3u) rnum_cache_reset();   /* >75% */
    unsigned mask = RNUM_CACHE_SIZE - 1u, i = (unsigned)h & mask;
    for (unsigned probe = 0; probe < RNUM_CACHE_SIZE; probe++) {
        RNumSlot* s = &g_rnum_cache[i];
        if (!s->used) {
            s->key   = expr_copy((Expr*)root_expr);
            s->mode  = (int)spec.mode;
            s->bits  = spec.bits;
            s->h     = h;
            s->val   = val ? expr_copy((Expr*)val) : NULL;
            s->fired = fired;
            s->used  = 1;
            g_rnum_count++;
            return;
        }
        if (s->h == h && s->mode == (int)spec.mode && s->bits == spec.bits
            && expr_eq(s->key, root_expr)) return;   /* already present */
        i = (i + 1u) & mask;
    }
}

/* ====================================================================
 *  Entry point (public, memoising)
 * ================================================================== */
Expr* root_numericalize(const Expr* root_expr, NumericSpec spec) {
    /* Only genuine Root[Function[..], k] calls are memoised; a malformed
     * argument returns NULL cheaply from the core and need not be cached. */
    Expr* body_probe = NULL; int64_t k_probe = 0;
    if (!parse_root_call(root_expr, &body_probe, &k_probe)
        && !root_trans_is_object(root_expr)) return NULL;

    uint64_t h = rnum_key_hash(root_expr, spec);
    Expr* cached = NULL; int cached_fired = 0;
    if (rnum_cache_get(root_expr, spec, h, &cached, &cached_fired)) {
        /* Preserve Check[] semantics: a memoised computation that fired a
         * diagnostic re-notes the firing on every hit so Check[] still sees it.
         * root_warn (Fix A) keeps it silent under Quiet[]; the hit itself never
         * reprints, which also throttles an unquieted storm to the first miss. */
        if (cached_fired) mth_msg_note_fired();
        return cached;
    }

    unsigned long fired_before = mth_msg_fired_count();
    Expr* out = root_numericalize_uncached(root_expr, spec);
    int fired = (mth_msg_fired_count() != fired_before);
    /* An interactive interrupt or a due TimeConstrained / MemoryConstrained
     * abort makes the evaluations inside decline (or answer Abort[]): that
     * result is not this Root's value, so it is never memoised. */
    if (!mth_interrupt_pending() && !eval_abort_raised())
        rnum_cache_put(root_expr, spec, h, out, fired);
    return out;
}

#else  /* USE_MPFR not defined */

Expr* root_numericalize(const Expr* root_expr, NumericSpec spec) {
    (void)root_expr; (void)spec;
    return NULL;
}

#endif /* USE_MPFR */
