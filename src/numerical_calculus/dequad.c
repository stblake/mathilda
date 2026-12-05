/*
 * dequad.c — double-exponential (exp-sinh) half-line quadrature (see dequad.h)
 *
 * Transformation:  x(t) = a + exp((π/2) sinh t),  covering (a, ∞) as t runs
 * over (-∞, ∞), with weight x'(t) = (π/2) cosh t · exp((π/2) sinh t).  The
 * trapezoidal rule on t converges double-exponentially for integrands analytic
 * on the half line and decaying at +∞.  Each refinement halves the step h and
 * compares against the previous estimate; the tails are truncated where the
 * transformed integrand falls below a relative floor.
 */

#include "dequad.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define DEQ_TMAX_MACHINE 7.0      /* |t| beyond this overflows the transform   */
#define DEQ_REL_FLOOR    1e-17    /* tail cut: term < floor * running max       */

/* ------------------------------------------------------------------ *
 *  Machine precision                                                  *
 * ------------------------------------------------------------------ */

/* One transformed sample at parameter t. Returns false (skip/truncate) if the
 * transform overflows, x is non-finite, or the user sample fails. */
static bool deq_term_machine(DeQuadSampleMachine f, void* ctx, double a,
                             double t, double _Complex* term) {
    double w = (M_PI / 2.0) * sinh(t);
    if (w > 700.0) return false;               /* exp(w) would overflow        */
    double ex = exp(w);
    double x = a + ex;
    if (!isfinite(x)) return false;
    double weight = (M_PI / 2.0) * cosh(t) * ex;
    if (!isfinite(weight)) return false;
    double _Complex fv;
    if (!f(ctx, x, &fv)) return false;
    double _Complex tm = fv * weight;
    if (!isfinite(creal(tm)) || !isfinite(cimag(tm))) return false;
    *term = tm;
    return true;
}

bool dequad_halfline_machine(DeQuadSampleMachine f, void* ctx, double a,
                             double reltol, int max_levels,
                             double _Complex* result, double* abserr) {
    return dequad_halfline_machine_ex(f, ctx, a, reltol, max_levels, 0,
                                      result, abserr, NULL);
}

bool dequad_halfline_machine_ex(DeQuadSampleMachine f, void* ctx, double a,
                                double reltol, int max_levels, int min_level,
                                double _Complex* result, double* abserr,
                                bool* all_zero) {
    if (reltol <= 0.0) reltol = 1e-13;
    if (max_levels < 1) max_levels = 1;
    if (min_level > max_levels) min_level = max_levels;
    double h = 1.0;                            /* level-0 step                  */
    double _Complex prev = 0.0, best = 0.0;
    bool have_prev = false;
    double maxabs = 0.0;
    *abserr = INFINITY;

    for (int level = 0; level <= max_levels; level++, h *= 0.5) {
        double _Complex sum = 0.0, c0;
        if (deq_term_machine(f, ctx, a, 0.0, &c0)) sum = c0;
        double maxterm = cabs(sum);
        const double lcenter = de_log2_mag(maxterm);   /* the t = 0 term */

        /* Each tail: add terms until they have stayed below the relative floor,
         * or — crucially for integrands that hit a roundoff noise floor while
         * the exp-sinh weight keeps growing — until the terms, having decayed,
         * rise again and keep growing (the noise-amplification signature).
         * Both are judged over a t-window and the noise cut is confirmed
         * before it is taken, so an interior zero of the integrand is not
         * mistaken for the tail (DeTailGuard, dequad.h). */
        for (int side = -1; side <= 1; side += 2) {
            DeTailGuard g; de_tail_guard_init(&g, lcenter);
            double _Complex ckpt = 0.0;
            for (int k = 1; ; k++) {
                double t = side * k * h;
                if (fabs(t) > DEQ_TMAX_MACHINE) break;
                double _Complex tm;
                if (!deq_term_machine(f, ctx, a, t, &tm)) break;
                int act = de_tail_step(&g, fabs(t), cabs(tm), &maxterm,
                                       DEQ_REL_FLOOR);
                if (act == DE_TAIL_ROLLBACK_STOP) { sum = ckpt; break; }
                if (act == DE_TAIL_CHECKPOINT) ckpt = sum;
                sum += tm;
                if (act == DE_TAIL_ADD_STOP) break;
            }
        }

        if (maxterm > maxabs) maxabs = maxterm;
        double _Complex Ival = h * sum;
        best = Ival;
        if (have_prev && level >= min_level) {
            double diff = cabs(Ival - prev);
            *abserr = diff;
            if (diff <= reltol * cabs(Ival) + 1e-300) {
                if (all_zero) *all_zero = (maxabs == 0.0);
                *result = Ival; return true;
            }
        }
        prev = Ival;
        have_prev = true;
    }
    if (all_zero) *all_zero = (maxabs == 0.0);
    *result = best;
    return false;
}

/* ------------------------------------------------------------------ *
 *  MPFR precision                                                     *
 * ------------------------------------------------------------------ */

#ifdef USE_MPFR

/* Scratch carried across samples so each transformed point reuses buffers. */
typedef struct {
    mpfr_t halfpi, w, ex, cosh_t, weight, x, fr, fi, t;
} DeqMpfrScratch;

static void deq_scratch_init(DeqMpfrScratch* s, mpfr_prec_t p) {
    mpfr_inits2(p, s->halfpi, s->w, s->ex, s->cosh_t, s->weight,
                s->x, s->fr, s->fi, s->t, (mpfr_ptr)0);
    mpfr_const_pi(s->halfpi, MPFR_RNDN);
    mpfr_div_2ui(s->halfpi, s->halfpi, 1, MPFR_RNDN);   /* π/2 */
}

static void deq_scratch_clear(DeqMpfrScratch* s) {
    mpfr_clears(s->halfpi, s->w, s->ex, s->cosh_t, s->weight,
                s->x, s->fr, s->fi, s->t, (mpfr_ptr)0);
}

/* Transformed sample at parameter `tv` (a double), accumulating Re/Im of the
 * weighted value into (out_re,out_im) via add. Returns false to truncate. */
static bool deq_term_mpfr(DeQuadSampleMPFR f, void* ctx, const mpfr_t a,
                          DeqMpfrScratch* s, double tv,
                          mpfr_t term_re, mpfr_t term_im) {
    mpfr_set_d(s->t, tv, MPFR_RNDN);
    mpfr_sinh(s->w, s->t, MPFR_RNDN);
    mpfr_mul(s->w, s->w, s->halfpi, MPFR_RNDN);        /* w = (π/2) sinh t      */
    mpfr_exp(s->ex, s->w, MPFR_RNDN);                  /* exp(w)                */
    if (!mpfr_number_p(s->ex)) return false;
    mpfr_add(s->x, a, s->ex, MPFR_RNDN);               /* x = a + exp(w)        */
    if (!mpfr_number_p(s->x)) return false;
    mpfr_cosh(s->cosh_t, s->t, MPFR_RNDN);
    mpfr_mul(s->weight, s->halfpi, s->cosh_t, MPFR_RNDN);
    mpfr_mul(s->weight, s->weight, s->ex, MPFR_RNDN);  /* (π/2) cosh t exp(w)   */
    if (!mpfr_number_p(s->weight)) return false;
    if (!f(ctx, s->x, s->fr, s->fi)) return false;
    if (!mpfr_number_p(s->fr) || !mpfr_number_p(s->fi)) return false;
    mpfr_mul(term_re, s->fr, s->weight, MPFR_RNDN);
    mpfr_mul(term_im, s->fi, s->weight, MPFR_RNDN);
    return true;
}


/* The terms one level computed on one side, t = k h for k = 1 .. n, kept so
 * the next level (step h/2) reads its even nodes t = 2k (h/2) instead of
 * evaluating the integrand there again: each halving then costs only its new
 * odd nodes, half of what re-sampling the whole level did.  The terms are a
 * deterministic function of t, so the sums -- and the tail guard that walks
 * them in order -- are exactly those of the uncached loop. */
typedef struct {
    mpfr_t* re;
    mpfr_t* im;
    size_t n, cap;    /* n valid terms (k = 1 .. n); cap entries initialised */
} DeqSideCache;

/* Store term k, where k == c->n + 1 (the walk is consecutive from k = 1). */
static void deq_cache_put(DeqSideCache* c, size_t k, const mpfr_t re, const mpfr_t im,
                          mpfr_prec_t p) {
    if (k > c->cap) {
        size_t nc = c->cap ? 2 * c->cap : 64;
        while (nc < k) nc *= 2;
        c->re = realloc(c->re, sizeof(mpfr_t) * nc);
        c->im = realloc(c->im, sizeof(mpfr_t) * nc);
        for (size_t i = c->cap; i < nc; i++) { mpfr_init2(c->re[i], p); mpfr_init2(c->im[i], p); }
        c->cap = nc;
    }
    mpfr_set(c->re[k - 1], re, MPFR_RNDN);
    mpfr_set(c->im[k - 1], im, MPFR_RNDN);
    c->n = k;
}

static void deq_cache_free(DeqSideCache* c) {
    for (size_t i = 0; i < c->cap; i++) { mpfr_clear(c->re[i]); mpfr_clear(c->im[i]); }
    free(c->re); free(c->im);
}

bool dequad_halfline_mpfr(DeQuadSampleMPFR f, void* ctx, const mpfr_t a,
                          long bits, double reltol, int max_levels,
                          mpfr_t out_re, mpfr_t out_im, double* abserr) {
    if (reltol <= 0.0) reltol = 1e-13;
    if (max_levels < 1) max_levels = 1;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    DeqMpfrScratch sc; deq_scratch_init(&sc, p);

    /* t range grows with precision; the relative-floor break does the real work
     * but a slowly-decaying algebraic tail (∝ x^{-1-ε}, ε→0, as in ζ(s) for s
     * near 1) only crosses the floor at large t, so the cap must be generous.
     * MPFR's wide exponent range tolerates the huge exp((π/2) sinh t). */
    double tmax = 6.5 + 1.1 * log((double)bits);
    double lfloor = -(double)bits - 4.0;   /* log2 of the relative tail floor */

    mpfr_t sum_re, sum_im, I_re, I_im, prev_re, prev_im, tr, ti, diff_re, diff_im;
    mpfr_t ck_re, ck_im;   /* noise checkpoint (DeTailGuard) */
    mpfr_inits2(p, sum_re, sum_im, I_re, I_im, prev_re, prev_im,
                tr, ti, diff_re, diff_im, ck_re, ck_im, (mpfr_ptr)0);

    double h = 1.0;
    bool have_prev = false, converged = false;
    *abserr = INFINITY;

    /* [0]/[1]: the previous level's terms on t < 0 / t > 0; [2]/[3]: this
     * level's, swapped in at the end of the level. */
    DeqSideCache cache[4];
    memset(cache, 0, sizeof cache);
    mpfr_t c0_re, c0_im;               /* the t = 0 term, the same every level */
    mpfr_inits2(p, c0_re, c0_im, (mpfr_ptr)0);
    bool c0_ok = deq_term_mpfr(f, ctx, a, &sc, 0.0, c0_re, c0_im);

    for (int level = 0; level <= max_levels; level++, h *= 0.5) {
        mpfr_set_ui(sum_re, 0, MPFR_RNDN);
        mpfr_set_ui(sum_im, 0, MPFR_RNDN);
        double lmax = -INFINITY;   /* log2 of the level's largest term */
        if (c0_ok) {
            mpfr_add(sum_re, sum_re, c0_re, MPFR_RNDN);
            mpfr_add(sum_im, sum_im, c0_im, MPFR_RNDN);
            lmax = de_mpfr_log2_l1(c0_re, c0_im);
        }
        const double lcenter = lmax;                   /* the t = 0 term */
        for (int side = -1; side <= 1; side += 2) {
            DeqSideCache* prv = &cache[side < 0 ? 0 : 1];
            DeqSideCache* cur = &cache[side < 0 ? 2 : 3];
            cur->n = 0;
            DeTailGuard g; de_tail_guard_init(&g, lcenter);   /* dequad.h */
            for (int k = 1; ; k++) {
                double t = side * k * h;
                if (fabs(t) > tmax) break;
                if (level > 0 && (k & 1) == 0 && (size_t)(k / 2) <= prv->n) {
                    mpfr_set(tr, prv->re[k / 2 - 1], MPFR_RNDN);
                    mpfr_set(ti, prv->im[k / 2 - 1], MPFR_RNDN);
                } else if (!deq_term_mpfr(f, ctx, a, &sc, t, tr, ti)) break;
                deq_cache_put(cur, (size_t)k, tr, ti, p);
                int act = de_tail_step_log2(&g, fabs(t), de_mpfr_log2_l1(tr, ti),
                                            &lmax, lfloor);
                if (act == DE_TAIL_ROLLBACK_STOP) {
                    mpfr_set(sum_re, ck_re, MPFR_RNDN);
                    mpfr_set(sum_im, ck_im, MPFR_RNDN);
                    break;
                }
                if (act == DE_TAIL_CHECKPOINT) {
                    mpfr_set(ck_re, sum_re, MPFR_RNDN);
                    mpfr_set(ck_im, sum_im, MPFR_RNDN);
                }
                mpfr_add(sum_re, sum_re, tr, MPFR_RNDN);
                mpfr_add(sum_im, sum_im, ti, MPFR_RNDN);
                if (act == DE_TAIL_ADD_STOP) break;
            }
        }
        mpfr_mul_d(I_re, sum_re, h, MPFR_RNDN);
        mpfr_mul_d(I_im, sum_im, h, MPFR_RNDN);

        mpfr_set(out_re, I_re, MPFR_RNDN);
        mpfr_set(out_im, I_im, MPFR_RNDN);
        if (have_prev) {
            mpfr_sub(diff_re, I_re, prev_re, MPFR_RNDN);
            mpfr_sub(diff_im, I_im, prev_im, MPFR_RNDN);
            *abserr = de_mpfr_l1_d(diff_re, diff_im);
            if (de_mpfr_level_converged(diff_re, diff_im, I_re, I_im, reltol,
                                        lmax + log2(h), bits)) {
                converged = true; break;
            }
        }
        mpfr_set(prev_re, I_re, MPFR_RNDN);
        mpfr_set(prev_im, I_im, MPFR_RNDN);
        have_prev = true;
        for (int i = 0; i < 2; i++) {
            DeqSideCache tmp = cache[i]; cache[i] = cache[i + 2]; cache[i + 2] = tmp;
        }
    }

    for (int i = 0; i < 4; i++) deq_cache_free(&cache[i]);
    mpfr_clears(c0_re, c0_im, (mpfr_ptr)0);
    deq_scratch_clear(&sc);
    mpfr_clears(sum_re, sum_im, I_re, I_im, prev_re, prev_im,
                tr, ti, diff_re, diff_im, ck_re, ck_im, (mpfr_ptr)0);
    return converged;
}
#endif /* USE_MPFR */
