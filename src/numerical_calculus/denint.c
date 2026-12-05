/*
 * denint.c — tanh-sinh (finite) and sinh-sinh (whole-line) double-exponential
 * quadrature.  See denint.h.  Structure mirrors dequad.c: level-by-level step
 * halving, symmetric tail accumulation with a relative-floor cut and a
 * roundoff-noise blow-up guard, machine and MPFR variants.
 */

#include "denint.h"

#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* tanh-sinh |t| cap.  The weight of a REGULAR integrand underflows near
 * t = 4.5 and the tail cut stops it there; a strong endpoint singularity
 * (x - a)^alpha, alpha near -1, still carries mass far below: the terms decay
 * only like exp(-(1 + alpha) (pi/2) e^|t|), and x^-0.9 has a relative 7e-7 of
 * its integral below the node at t = 4.5 (x ~ 1e-61) -- the cap was the whole
 * error of NIntegrate[x^-0.9, {x, 0, 1}, Method -> "DoubleExponential"].  So
 * the cap is where the endpoint offset itself leaves the double range
 * ((pi/2) sinh t = 354, the term function's own guard). */
#define DEN_TS_TMAX   6.2
#define DEN_SS_TMAX   5.0      /* sinh-sinh |t| cap (x overflows beyond)        */
#define DEN_REL_FLOOR 1e-17    /* tail cut: term < floor * running max          */

/* ================================================================== *
 *  Machine precision                                                  *
 * ================================================================== */

/* tanh-sinh transformed sample on [a,b] at parameter t.  The abscissa is built
 * from the accurate endpoint offset dist = (b-a)/2 · (1 - tanh|u|) so it never
 * collapses onto a singular endpoint while the weight is still significant. */
static bool den_ts_term_machine(DeQuadSampleMachine f, void* ctx,
                                double a, double b, double t,
                                double _Complex* term) {
    double half = 0.5 * (b - a);
    double u = (M_PI / 2.0) * sinh(t);
    double au = fabs(u);
    if (au > 350.0) return false;
    double eu = exp(-2.0 * au);
    double onep = 1.0 + eu;
    double sech2 = 4.0 * eu / (onep * onep);            /* sech^2(u)             */
    double weight = (M_PI / 2.0) * cosh(t) * sech2;     /* x'(t) / half          */
    if (!isfinite(weight) || weight == 0.0) return false;
    double dist = half * (2.0 * eu / onep);             /* half·(1 - tanh|u|)    */
    double x = (t >= 0.0) ? (b - dist) : (a + dist);
    if (x <= a || x >= b) return false;                 /* rounded onto endpoint */
    double _Complex fv;
    if (!f(ctx, x, &fv)) return false;
    double _Complex tm = fv * (weight * half);
    if (!isfinite(creal(tm)) || !isfinite(cimag(tm))) return false;
    *term = tm;
    return true;
}

/* sinh-sinh transformed sample on (-∞,∞):  x = sinh((π/2) sinh t). */
static bool den_ss_term_machine(DeQuadSampleMachine f, void* ctx, double t,
                                double _Complex* term) {
    double u = (M_PI / 2.0) * sinh(t);
    if (fabs(u) > 350.0) return false;
    double x = sinh(u);
    if (!isfinite(x)) return false;
    double weight = (M_PI / 2.0) * cosh(t) * cosh(u);   /* x'(t)                 */
    if (!isfinite(weight)) return false;
    double _Complex fv;
    if (!f(ctx, x, &fv)) return false;
    double _Complex tm = fv * weight;
    if (!isfinite(creal(tm)) || !isfinite(cimag(tm))) return false;
    *term = tm;
    return true;
}

/* Shared machine DE driver, parameterised by the transform's term function. */
typedef bool (*DenTermMachine)(DeQuadSampleMachine, void*, double t, double _Complex*);

/* Wrappers giving the two transforms a uniform (t -> term) signature. */
typedef struct { DeQuadSampleMachine f; void* ctx; double a, b; } DenTsCtx;
static bool den_ts_thunk(DeQuadSampleMachine f, void* ctx, double t, double _Complex* o) {
    DenTsCtx* c = (DenTsCtx*)ctx; (void)f;
    return den_ts_term_machine(c->f, c->ctx, c->a, c->b, t, o);
}
static bool den_ss_thunk(DeQuadSampleMachine f, void* ctx, double t, double _Complex* o) {
    DenTsCtx* c = (DenTsCtx*)ctx; (void)f;
    return den_ss_term_machine(c->f, c->ctx, t, o);
}

static bool den_run_machine(DenTermMachine term, void* tctx, double tmax,
                            double reltol, int max_levels, int min_level,
                            double _Complex* result, double* abserr,
                            bool* all_zero) {
    if (reltol <= 0.0) reltol = 1e-13;
    if (max_levels < 1) max_levels = 1;
    if (min_level > max_levels) min_level = max_levels;
    double h = 1.0;
    double _Complex prev = 0.0, best = 0.0;
    bool have_prev = false, any = false;
    double maxabs = 0.0;      /* largest |term| of the run (all_zero) */
    *abserr = INFINITY;

    for (int level = 0; level <= max_levels; level++, h *= 0.5) {
        double _Complex sum = 0.0, c0;
        if (term(NULL, tctx, 0.0, &c0)) { sum = c0; any = true; }
        double maxterm = cabs(sum);
        const double lcenter = de_log2_mag(maxterm);   /* the t = 0 term */
        for (int side = -1; side <= 1; side += 2) {
            /* Floor cut over a t-window, noise cut confirmed before it is
             * taken: an interior zero is not the tail (DeTailGuard, dequad.h). */
            DeTailGuard g; de_tail_guard_init(&g, lcenter);
            double _Complex ckpt = 0.0;
            for (int k = 1; ; k++) {
                double t = side * k * h;
                if (fabs(t) > tmax) break;
                double _Complex tm;
                if (!term(NULL, tctx, t, &tm)) break;
                any = true;
                int act = de_tail_step(&g, fabs(t), cabs(tm), &maxterm,
                                       DEN_REL_FLOOR);
                if (act == DE_TAIL_ROLLBACK_STOP) { sum = ckpt; break; }
                if (act == DE_TAIL_CHECKPOINT) ckpt = sum;
                sum += tm;
                if (act == DE_TAIL_ADD_STOP) break;
            }
        }
        if (maxterm > maxabs) maxabs = maxterm;
        double _Complex Ival = h * sum;
        best = Ival;
        /* MinRecursion: no verdict before level min_level (an all-zero first
         * level agrees with an all-zero second one about a feature neither
         * sampled) */
        if (have_prev && level >= min_level) {
            double diff = cabs(Ival - prev);
            *abserr = diff;
            if (diff <= reltol * cabs(Ival) + 1e-300) {
                if (!any) break;               /* no numeric sample at all */
                if (all_zero) *all_zero = (maxabs == 0.0);
                *result = Ival; return true;
            }
        }
        prev = Ival;
        have_prev = true;
    }
    if (all_zero) *all_zero = any && (maxabs == 0.0);
    *result = any ? best : NAN + NAN * I;
    return false;
}

bool denint_tanhsinh_machine(DeQuadSampleMachine f, void* ctx, double a, double b,
                             double reltol, int max_levels,
                             double _Complex* result, double* abserr) {
    DenTsCtx c = { f, ctx, a, b };
    return den_run_machine(den_ts_thunk, &c, DEN_TS_TMAX, reltol, max_levels, 0,
                           result, abserr, NULL);
}

bool denint_tanhsinh_machine_ex(DeQuadSampleMachine f, void* ctx, double a, double b,
                                double reltol, int max_levels, int min_level,
                                double _Complex* result, double* abserr,
                                bool* all_zero) {
    DenTsCtx c = { f, ctx, a, b };
    return den_run_machine(den_ts_thunk, &c, DEN_TS_TMAX, reltol, max_levels, min_level,
                           result, abserr, all_zero);
}

bool denint_sinhsinh_machine(DeQuadSampleMachine f, void* ctx,
                             double reltol, int max_levels,
                             double _Complex* result, double* abserr) {
    DenTsCtx c = { f, ctx, 0.0, 0.0 };
    return den_run_machine(den_ss_thunk, &c, DEN_SS_TMAX, reltol, max_levels, 0,
                           result, abserr, NULL);
}

bool denint_sinhsinh_machine_ex(DeQuadSampleMachine f, void* ctx,
                                double reltol, int max_levels, int min_level,
                                double _Complex* result, double* abserr,
                                bool* all_zero) {
    DenTsCtx c = { f, ctx, 0.0, 0.0 };
    return den_run_machine(den_ss_thunk, &c, DEN_SS_TMAX, reltol, max_levels, min_level,
                           result, abserr, all_zero);
}

/* ================================================================== *
 *  MPFR precision                                                     *
 * ================================================================== */

#ifdef USE_MPFR

typedef struct {
    mpfr_t halfpi, t, s, u, au, eu, onep, tmp, weight, x, fr, fi, half, a, b;
    bool finite;   /* false => tanh-sinh (uses a,b,half); n/a for sinh-sinh */
    /* recentred rule (DEN_TERM_RECENTRED): the map kind and the centre / width
     * of the feature in the map variable y (see denint_recentre_*). */
    DenRecentreKind rc_kind;
    double rc_y0, rc_w;
} DenMpfrScratch;

/* The term a level of den_run_mpfr sums at parameter t. */
typedef enum { DEN_TERM_TANHSINH, DEN_TERM_SINHSINH, DEN_TERM_RECENTRED } DenTermKind;

static void den_scratch_init(DenMpfrScratch* sc, mpfr_prec_t p) {
    mpfr_inits2(p, sc->halfpi, sc->t, sc->s, sc->u, sc->au, sc->eu, sc->onep,
                sc->tmp, sc->weight, sc->x, sc->fr, sc->fi, sc->half,
                sc->a, sc->b, (mpfr_ptr)0);
    mpfr_const_pi(sc->halfpi, MPFR_RNDN);
    mpfr_div_2ui(sc->halfpi, sc->halfpi, 1, MPFR_RNDN);   /* π/2 */
    sc->finite = false;
    sc->rc_kind = DEN_RC_HALFLINE; sc->rc_y0 = 0.0; sc->rc_w = 1.0;
}
static void den_scratch_clear(DenMpfrScratch* sc) {
    mpfr_clears(sc->halfpi, sc->t, sc->s, sc->u, sc->au, sc->eu, sc->onep,
                sc->tmp, sc->weight, sc->x, sc->fr, sc->fi, sc->half,
                sc->a, sc->b, (mpfr_ptr)0);
}

/* tanh-sinh MPFR term at parameter tv. */
static bool den_ts_term_mpfr(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                             double tv, mpfr_t term_re, mpfr_t term_im) {
    mpfr_set_d(sc->t, tv, MPFR_RNDN);
    /* sinh t and cosh t from one exponential (the transform otherwise costs
     * three exps a node, as much as a cheap integrand) */
    mpfr_sinh_cosh(sc->s, sc->x, sc->t, MPFR_RNDN);       /* x holds cosh t */
    mpfr_mul(sc->u, sc->s, sc->halfpi, MPFR_RNDN);        /* u = (π/2) sinh t */
    mpfr_abs(sc->au, sc->u, MPFR_RNDN);
    if (mpfr_get_d(sc->au, MPFR_RNDN) > 1e9) return false;
    mpfr_mul_2ui(sc->tmp, sc->au, 1, MPFR_RNDN);          /* 2|u| */
    mpfr_neg(sc->tmp, sc->tmp, MPFR_RNDN);
    mpfr_exp(sc->eu, sc->tmp, MPFR_RNDN);                 /* eu = exp(-2|u|) */
    mpfr_add_ui(sc->onep, sc->eu, 1, MPFR_RNDN);          /* 1 + eu */
    /* weight = (π/2) cosh t · sech^2(u) = (π/2) cosh t · 4 eu/(1+eu)^2 */
    mpfr_mul(sc->weight, sc->halfpi, sc->x, MPFR_RNDN);
    mpfr_mul_2ui(sc->tmp, sc->eu, 2, MPFR_RNDN);          /* 4 eu */
    mpfr_mul(sc->weight, sc->weight, sc->tmp, MPFR_RNDN);
    mpfr_mul(sc->tmp, sc->onep, sc->onep, MPFR_RNDN);     /* (1+eu)^2 */
    mpfr_div(sc->weight, sc->weight, sc->tmp, MPFR_RNDN);
    if (!mpfr_number_p(sc->weight) || mpfr_zero_p(sc->weight)) return false;
    /* dist = half · 2 eu/(1+eu);  x = (t>=0)? b-dist : a+dist */
    mpfr_mul_2ui(sc->tmp, sc->eu, 1, MPFR_RNDN);          /* 2 eu */
    mpfr_div(sc->tmp, sc->tmp, sc->onep, MPFR_RNDN);
    mpfr_mul(sc->tmp, sc->tmp, sc->half, MPFR_RNDN);      /* dist */
    if (tv >= 0.0) mpfr_sub(sc->x, sc->b, sc->tmp, MPFR_RNDN);
    else           mpfr_add(sc->x, sc->a, sc->tmp, MPFR_RNDN);
    if (mpfr_lessequal_p(sc->x, sc->a) || mpfr_greaterequal_p(sc->x, sc->b)) return false;
    if (!f(ctx, sc->x, sc->fr, sc->fi)) return false;
    if (!mpfr_number_p(sc->fr) || !mpfr_number_p(sc->fi)) return false;
    mpfr_mul(sc->weight, sc->weight, sc->half, MPFR_RNDN);  /* x'(t) = weight·half */
    mpfr_mul(term_re, sc->fr, sc->weight, MPFR_RNDN);
    mpfr_mul(term_im, sc->fi, sc->weight, MPFR_RNDN);
    return true;
}

/* sinh-sinh MPFR term at parameter tv. */
static bool den_ss_term_mpfr(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                             double tv, mpfr_t term_re, mpfr_t term_im) {
    mpfr_set_d(sc->t, tv, MPFR_RNDN);
    mpfr_sinh(sc->s, sc->t, MPFR_RNDN);
    mpfr_mul(sc->u, sc->s, sc->halfpi, MPFR_RNDN);        /* u = (π/2) sinh t */
    mpfr_sinh(sc->x, sc->u, MPFR_RNDN);                   /* x = sinh u */
    if (!mpfr_number_p(sc->x)) return false;
    mpfr_cosh(sc->tmp, sc->t, MPFR_RNDN);
    mpfr_mul(sc->weight, sc->halfpi, sc->tmp, MPFR_RNDN);
    mpfr_cosh(sc->tmp, sc->u, MPFR_RNDN);
    mpfr_mul(sc->weight, sc->weight, sc->tmp, MPFR_RNDN); /* (π/2) cosh t cosh u */
    if (!mpfr_number_p(sc->weight)) return false;
    if (!f(ctx, sc->x, sc->fr, sc->fi)) return false;
    if (!mpfr_number_p(sc->fr) || !mpfr_number_p(sc->fi)) return false;
    mpfr_mul(term_re, sc->fr, sc->weight, MPFR_RNDN);
    mpfr_mul(term_im, sc->fi, sc->weight, MPFR_RNDN);
    return true;
}

/* The MPFR driver nests its levels: level L halves the step and evaluates only
 * the odd multiples of the new step, so the samples of every coarser level are
 * reused (the running sum is the sum over all nodes so far; I = h * sum).  A
 * side's tail is cut on level 0's grid, through the shared guard; a finer level
 * only fills in nodes inside the span the side has already settled on (its new
 * odd nodes are still run through a fresh guard, so a noise rise between them
 * cuts too), which keeps every level a trapezoidal sum over one common range.
 *
 * Convergence: the double-exponential error falls roughly quadratically per
 * halving, so once the level differences are shrinking (d_L < d_{L-1}) the
 * error of level L is estimated as d_L^2 / d_{L-1} rather than d_L, which
 * saves the final confirming level: half the samples of the run. */
static bool den_rc_term_mpfr(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                             double tv, mpfr_t term_re, mpfr_t term_im);

static bool den_term_mpfr(DenTermKind kind, DeQuadSampleMPFR f, void* ctx,
                          DenMpfrScratch* sc, double t, mpfr_t tr, mpfr_t ti) {
    switch (kind) {
    case DEN_TERM_TANHSINH: return den_ts_term_mpfr(f, ctx, sc, t, tr, ti);
    case DEN_TERM_SINHSINH: return den_ss_term_mpfr(f, ctx, sc, t, tr, ti);
    default:                return den_rc_term_mpfr(f, ctx, sc, t, tr, ti);
    }
}

static bool den_run_mpfr(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                         DenTermKind kind, long bits, double tmax,
                         double reltol, mpfr_srcptr abstol, int max_levels,
                         mpfr_t out_re, mpfr_t out_im, double* abserr) {
    if (reltol <= 0.0) reltol = 1e-13;
    if (max_levels < 1) max_levels = 1;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    double lfloor = -(double)bits - 4.0;   /* log2 of the relative tail floor */
    double lrel = log2(reltol);
    double labs = abstol ? de_mpfr_log2_abs(abstol) : -INFINITY;

    mpfr_t sum_re, sum_im, I_re, I_im, prev_re, prev_im, tr, ti, dr, di;
    mpfr_t ck_re, ck_im;   /* noise checkpoint (DeTailGuard) */
    mpfr_inits2(p, sum_re, sum_im, I_re, I_im, prev_re, prev_im, tr, ti, dr, di,
                ck_re, ck_im, (mpfr_ptr)0);
    mpfr_set_ui(sum_re, 0, MPFR_RNDN);
    mpfr_set_ui(sum_im, 0, MPFR_RNDN);

    double h = 1.0;
    bool have_prev = false, converged = false;
    double lprevd = INFINITY;          /* log2 of the previous level difference */
    int stalled = 0;                   /* consecutive levels without progress  */
    bool any = false;                  /* some sample was numeric              */
    double tcut[2] = { tmax, tmax };   /* settled |t| span per side            */
    double lmax = -INFINITY;           /* log2 of the largest term so far      */
    double lcenter = -INFINITY;
    *abserr = INFINITY;

    for (int level = 0; level <= max_levels; level++) {
        if (level == 0) {
            bool ok0 = den_term_mpfr(kind, f, ctx, sc, 0.0, tr, ti);
            if (ok0) {
                any = true;
                mpfr_add(sum_re, sum_re, tr, MPFR_RNDN);
                mpfr_add(sum_im, sum_im, ti, MPFR_RNDN);
                lmax = de_mpfr_log2_l1(tr, ti);
            }
            lcenter = lmax;                            /* the t = 0 term */
        } else {
            h *= 0.5;
        }
        int kstep = (level == 0) ? 1 : 2;   /* finer levels: odd nodes only */
        /* The guard reads this level's terms against this level's maximum, as
         * the unnested driver did: a maximum carried over from a coarser level
         * would make a side still climbing toward a peak the coarse grid already
         * sampled look decayed, then rising -- a confirmed noise cut. */
        double lmax_lvl = lcenter;
        for (int side = -1; side <= 1; side += 2) {
            int si = (side > 0);
            double span = tcut[si];
            double reached = 0.0;
            DeTailGuard g; de_tail_guard_init(&g, lcenter);   /* dequad.h */
            for (int k = 1; ; k++) {
                double t = side * k * h;
                if (fabs(t) > tmax) break;
                /* an even node inside the settled span is already summed */
                if (kstep == 2 && (k & 1) == 0 && fabs(t) <= span) continue;
                bool ok = den_term_mpfr(kind, f, ctx, sc, t, tr, ti);
                if (!ok) break;
                any = true;
                double lt = de_mpfr_log2_l1(tr, ti);
                int act = de_tail_step_log2(&g, fabs(t), lt, &lmax_lvl, lfloor);
                if (lt > lmax) lmax = lt;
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
                reached = fabs(t);
                if (act == DE_TAIL_ADD_STOP) break;
            }
            /* the span the side's sum now covers on this level's grid */
            if (reached > span || level == 0 || reached + h < span) tcut[si] = reached;
        }
        mpfr_mul_d(I_re, sum_re, h, MPFR_RNDN);
        mpfr_mul_d(I_im, sum_im, h, MPFR_RNDN);
        mpfr_set(out_re, I_re, MPFR_RNDN);
        mpfr_set(out_im, I_im, MPFR_RNDN);
        if (have_prev) {
            mpfr_sub(dr, I_re, prev_re, MPFR_RNDN);
            mpfr_sub(di, I_im, prev_im, MPFR_RNDN);
            *abserr = de_mpfr_l1_d(dr, di);
            double ld = de_mpfr_log2_l1(dr, di);
            /* quadratic-convergence error estimate once the differences shrink */
            double lest = (level >= 3 && ld < lprevd) ? 2.0 * ld - lprevd : ld;
            double lI = de_mpfr_log2_l1(I_re, I_im);
            if (ld == -INFINITY || lest <= lrel + lI || lest <= labs
                || de_mpfr_level_converged(dr, di, I_re, I_im, reltol,
                                           lmax + log2(h), bits)) {
                converged = true; break;
            }
            /* Noise floor: an integrand whose values carry fewer digits than
             * the goal (machine numbers inside a WorkingPrecision -> 25 run)
             * stops improving; each further level doubles the cost for
             * nothing, so after two levels without a bit of progress the best
             * estimate is returned unconverged (the caller warns).  Only a
             * difference already far below the integral (20 bits) counts:
             * an under-resolved oscillation (Cos[1000 Sin[x]]) also stalls,
             * at differences of the integral's own size, until h resolves it. */
            if (level >= 4 && !(ld < lprevd - 1.0) && ld < lI - 20.0) {
                if (++stalled >= 2) break;
            } else {
                stalled = 0;
            }
            lprevd = ld;
        }
        mpfr_set(prev_re, I_re, MPFR_RNDN);
        mpfr_set(prev_im, I_im, MPFR_RNDN);
        have_prev = true;
    }

    /* No sample was a number: there is no estimate (an all-failing sum of
     * zero is not the integral 0). */
    if (!any) {
        mpfr_set_nan(out_re); mpfr_set_nan(out_im);
        converged = false;
    }
    mpfr_clears(sum_re, sum_im, I_re, I_im, prev_re, prev_im, tr, ti, dr, di,
                ck_re, ck_im, (mpfr_ptr)0);
    return converged;
}

bool denint_tanhsinh_mpfr(DeQuadSampleMPFR f, void* ctx,
                          const mpfr_t a, const mpfr_t b,
                          long bits, double reltol, int max_levels,
                          mpfr_t out_re, mpfr_t out_im, double* abserr) {
    return denint_tanhsinh_mpfr_abs(f, ctx, a, b, bits, reltol, NULL, max_levels,
                                    out_re, out_im, abserr);
}

bool denint_tanhsinh_mpfr_abs(DeQuadSampleMPFR f, void* ctx,
                              const mpfr_t a, const mpfr_t b,
                              long bits, double reltol, mpfr_srcptr abstol,
                              int max_levels,
                              mpfr_t out_re, mpfr_t out_im, double* abserr) {
    DenMpfrScratch sc; den_scratch_init(&sc, (mpfr_prec_t)bits);
    mpfr_set(sc.a, a, MPFR_RNDN);
    mpfr_set(sc.b, b, MPFR_RNDN);
    mpfr_sub(sc.half, b, a, MPFR_RNDN);
    mpfr_div_2ui(sc.half, sc.half, 1, MPFR_RNDN);   /* (b-a)/2 */
    double tmax = 4.0 + 0.25 * log((double)bits);
    bool ok = den_run_mpfr(f, ctx, &sc, DEN_TERM_TANHSINH, bits, tmax, reltol, abstol, max_levels,
                           out_re, out_im, abserr);
    den_scratch_clear(&sc);
    return ok;
}

bool denint_sinhsinh_mpfr(DeQuadSampleMPFR f, void* ctx,
                          long bits, double reltol, int max_levels,
                          mpfr_t out_re, mpfr_t out_im, double* abserr) {
    DenMpfrScratch sc; den_scratch_init(&sc, (mpfr_prec_t)bits);
    double tmax = 4.5 + 0.25 * log((double)bits);
    bool ok = den_run_mpfr(f, ctx, &sc, DEN_TERM_SINHSINH, bits, tmax, reltol, NULL, max_levels,
                           out_re, out_im, abserr);
    den_scratch_clear(&sc);
    return ok;
}

/* ================================================================== *
 *  Recentred double-exponential rule (see denint.h)                   *
 * ================================================================== */

/* The range map at y = sc->u: the abscissa into sc->x and dx/dy into
 * sc->weight.  Half line: x = a + e^y.  Finite: x = a + len s(y) with the
 * logistic s(y) = 1/(1 + e^-y), formed from the offset to the NEAREST
 * endpoint, len e^-|y|/(1 + e^-|y|), so a node next to either endpoint keeps
 * its distance exactly; dx/dy = len e^-|y|/(1 + e^-|y|)^2.  False when the
 * exponential leaves MPFR's range or the abscissa rounds onto an endpoint
 * (the side's tail is then truncated, as the other DE rules do). */
static bool den_rc_point(DenMpfrScratch* sc) {
    if (sc->rc_kind == DEN_RC_HALFLINE) {
        mpfr_exp(sc->eu, sc->u, MPFR_RNDN);
        if (!mpfr_regular_p(sc->eu)) return false;
        mpfr_add(sc->x, sc->a, sc->eu, MPFR_RNDN);
        if (!mpfr_number_p(sc->x) || mpfr_equal_p(sc->x, sc->a)) return false;
        mpfr_set(sc->weight, sc->eu, MPFR_RNDN);
        return true;
    }
    mpfr_abs(sc->tmp, sc->u, MPFR_RNDN);
    mpfr_neg(sc->tmp, sc->tmp, MPFR_RNDN);
    mpfr_exp(sc->eu, sc->tmp, MPFR_RNDN);                 /* e^-|y| */
    if (!mpfr_regular_p(sc->eu)) return false;
    mpfr_add_ui(sc->onep, sc->eu, 1, MPFR_RNDN);          /* 1 + e^-|y| */
    mpfr_div(sc->tmp, sc->eu, sc->onep, MPFR_RNDN);       /* offset / len */
    mpfr_div(sc->weight, sc->tmp, sc->onep, MPFR_RNDN);
    mpfr_mul(sc->weight, sc->weight, sc->half, MPFR_RNDN);
    mpfr_mul(sc->tmp, sc->tmp, sc->half, MPFR_RNDN);      /* offset */
    if (mpfr_sgn(sc->u) <= 0) mpfr_add(sc->x, sc->a, sc->tmp, MPFR_RNDN);
    else                      mpfr_sub(sc->x, sc->b, sc->tmp, MPFR_RNDN);
    if (mpfr_lessequal_p(sc->x, sc->a) || mpfr_greaterequal_p(sc->x, sc->b)) return false;
    return true;
}

/* Recentred term at parameter v = tv: y = y0 + w sinh v, weight
 * x'(y) w cosh v. */
static bool den_rc_term_mpfr(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                             double tv, mpfr_t term_re, mpfr_t term_im) {
    mpfr_set_d(sc->t, tv, MPFR_RNDN);
    mpfr_sinh_cosh(sc->s, sc->au, sc->t, MPFR_RNDN);      /* au holds cosh v */
    mpfr_mul_d(sc->u, sc->s, sc->rc_w, MPFR_RNDN);
    mpfr_add_d(sc->u, sc->u, sc->rc_y0, MPFR_RNDN);       /* y */
    if (!den_rc_point(sc)) return false;
    if (!f(ctx, sc->x, sc->fr, sc->fi)) return false;
    if (!mpfr_number_p(sc->fr) || !mpfr_number_p(sc->fi)) return false;
    mpfr_mul(sc->weight, sc->weight, sc->au, MPFR_RNDN);
    mpfr_mul_d(sc->weight, sc->weight, sc->rc_w, MPFR_RNDN);
    if (!mpfr_number_p(sc->weight)) return false;
    mpfr_mul(term_re, sc->fr, sc->weight, MPFR_RNDN);
    mpfr_mul(term_im, sc->fi, sc->weight, MPFR_RNDN);
    return true;
}

/* log2 of the mass density |f(x(y)) x'(y)| at y (-Inf where the sample fails
 * or vanishes). */
static double den_rc_logmass(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                             double y) {
    mpfr_set_d(sc->u, y, MPFR_RNDN);
    if (!den_rc_point(sc)) return -INFINITY;
    if (!f(ctx, sc->x, sc->fr, sc->fi)) return -INFINITY;
    if (!mpfr_number_p(sc->fr) || !mpfr_number_p(sc->fi)) return -INFINITY;
    double l = de_mpfr_log2_l1(sc->fr, sc->fi);
    if (l == -INFINITY) return l;
    return l + de_mpfr_log2_abs(sc->weight);
}

static void den_rc_setup(DenMpfrScratch* sc, DenRecentreKind kind,
                         const mpfr_t a, mpfr_srcptr b) {
    sc->rc_kind = kind;
    mpfr_set(sc->a, a, MPFR_RNDN);
    if (kind == DEN_RC_FINITE) {
        mpfr_set(sc->b, b, MPFR_RNDN);
        mpfr_sub(sc->half, b, a, MPFR_RNDN);              /* len (not halved) */
    }
}

/* Golden-section budget: the bracket shrinks by 0.618 a sample, so 120
 * samples reach a width of 1e-25 of the starting grid step. */
#define DEN_RC_GOLD_MAX 120
/* the bracket lies within the peak's top once its ends are this close (bits) */
#define DEN_RC_TOP_BITS 0.5
/* centring must gain at least this factor in step size */
#define DEN_RC_GAIN 4.0
#define DEN_RC_GRID_MAX 48

#define DEN_RC_REFINE 3

/* Refine the grid maximum k (an interior local maximum) by golden-section
 * search on the bracket (lo, xb, hi), m(xb) >= m(lo), m(hi): each probe goes
 * into the longer side, and the bracket closes on the probe or the old
 * middle, whichever is higher, until its ends are within DEN_RC_TOP_BITS of
 * the middle -- the bracket then lies inside the peak's top, where the log
 * mass is a parabola whose curvature gives the width w (nats of y, capped at
 * the standard rule's own scale).  False when it does not get there. */
static bool den_rc_refine(DeQuadSampleMPFR f, void* ctx, DenMpfrScratch* sc,
                          const double* grid, const double* ml, int k,
                          DenRecentreKind kind, double* y_out, double* w_out,
                          double* m_out) {
    const double g = 0.3819660112501051;            /* 2 - golden ratio */
    double lo = grid[k - 1], hi = grid[k + 1], xb = grid[k];
    double mlo = ml[k - 1], mhi = ml[k + 1], mb = ml[k];
    bool top = false;
    for (int it = 0; it < DEN_RC_GOLD_MAX; it++) {
        double me = mlo < mhi ? mlo : mhi;
        if (mb - me < DEN_RC_TOP_BITS) { top = true; break; }
        if (!(hi - lo > 1e-12 * (1.0 + fabs(xb)))) break;  /* below double y */
        bool right = (hi - xb) >= (xb - lo);
        double x = right ? xb + g * (hi - xb) : xb - g * (xb - lo);
        double mx = den_rc_logmass(f, ctx, sc, x);
        if (mx > mb) {
            if (right) { lo = xb; mlo = mb; } else { hi = xb; mhi = mb; }
            xb = x; mb = mx;
        } else if (right) { hi = x; mhi = mx; }
        else              { lo = x; mlo = mx; }
    }
    if (!top) return false;
    /* curvature of the log mass through (lo, xb, hi), in nats */
    double c = 2.0 * ((mhi - mb) / (hi - xb) - (mb - mlo) / (xb - lo))
             / (hi - lo) * 0.6931471805599453;
    if (!(c < 0.0) || !isfinite(c)) return false;
    double w = 1.0 / sqrt(-c);
    double wdef = (kind == DEN_RC_HALFLINE) ? 0.5 * M_PI : M_PI;
    if (w > wdef) w = wdef;
    *y_out = xb; *w_out = w; *m_out = mb;
    return true;
}

bool denint_recentre_locate_mpfr(DeQuadSampleMPFR f, void* ctx, DenRecentreKind kind,
                                 const mpfr_t a, mpfr_srcptr b, long bits,
                                 double* y0_out, double* w_out) {
    if (kind == DEN_RC_FINITE && !b) return false;
    DenMpfrScratch sc; den_scratch_init(&sc, (mpfr_prec_t)bits);
    den_rc_setup(&sc, kind, a, b);

    /* The grid in y.  Half line: x - a from e^-14 to e^30 in steps of e^2.
     * Finite: |y| <= 16 in steps of 2, then steps growing by 1.25 out to the
     * working precision's smallest offset, e^-(bits ln 2): a feature next to
     * an endpoint is a scale feature (near-pole, boundary layer) whose log
     * mass is a tent of slope ~1 in y, visible to a coarse grid. */
    static const double far[] = { 20, 25, 31, 39, 49, 61, 76, 95, 119, 149, 186 };
    double grid[DEN_RC_GRID_MAX], ml[DEN_RC_GRID_MAX];
    int ng = 0;
    if (kind == DEN_RC_HALFLINE) {
        for (int k = -7; k <= 15; k++) grid[ng++] = 2.0 * k;
    } else {
        int nf = 0;
        double ymax = (double)bits * 0.6931471805599453 + 4.0;
        while (nf < (int)(sizeof far / sizeof far[0]) && far[nf] <= ymax) nf++;
        for (int i = nf - 1; i >= 0; i--) grid[ng++] = -far[i];
        for (int k = -16; k <= 16; k += 2) grid[ng++] = k;
        for (int i = 0; i < nf; i++) grid[ng++] = far[i];
    }
    for (int i = 0; i < ng; i++) ml[i] = den_rc_logmass(f, ctx, &sc, grid[i]);
    /* Refine the grid's interior local maxima, highest first (at most
     * DEN_RC_REFINE of them): a narrow spike shows on the grid only through
     * its shoulders, as a local maximum that need not be the global one when
     * a broader feature shares the range.  The one of largest mass wins. */
    int cand[DEN_RC_REFINE], nc = 0;
    for (int i = 1; i < ng - 1; i++) {
        if (!(ml[i] > -INFINITY && ml[i - 1] > -INFINITY && ml[i + 1] > -INFINITY)) continue;
        if (!(ml[i] > ml[i - 1] && ml[i] >= ml[i + 1])) continue;
        int pos;
        if (nc < DEN_RC_REFINE) pos = nc++;
        else if (ml[i] > ml[cand[DEN_RC_REFINE - 1]]) pos = DEN_RC_REFINE - 1;
        else continue;
        while (pos > 0 && ml[cand[pos - 1]] < ml[i]) { cand[pos] = cand[pos - 1]; pos--; }
        cand[pos] = i;
    }
    bool found = false;
    double by = 0.0, bw = 0.0, bm = -INFINITY, bmass = -INFINITY;
    for (int c = 0; c < nc; c++) {
        double y, w, mtop;
        if (!den_rc_refine(f, ctx, &sc, grid, ml, cand[c], kind, &y, &w, &mtop)) continue;
        double lmass = mtop + log2(w);            /* log2 of the peak's mass */
        if (lmass > bmass) { bmass = lmass; by = y; bw = w; bm = mtop; found = true; }
    }
    if (found) {
        /* The feature must carry the mass: its share ~ w sqrt(2 pi)
         * (density relative to the peak's) against what the grid sees
         * outside it.  An oscillatory integrand has a lobe like this
         * everywhere (Sin[100 x]^2 on [0, 1]) and goes to the rules built
         * for it. */
        double rest = 0.0;
        for (int i = 0; i < ng; i++) {
            if (!(ml[i] > -INFINITY) || fabs(grid[i] - by) <= 3.0 * bw) continue;
            double dy = 0.5 * (grid[i < ng - 1 ? i + 1 : i] - grid[i > 0 ? i - 1 : i]);
            rest += exp2(ml[i] - bm) * dy;
        }
        bool dominant = rest <= DEN_RC_GAIN * bw * 2.5066282746310002;
        /* the standard rule's resolution at the feature, against its width */
        double wdef = (kind == DEN_RC_HALFLINE) ? 0.5 * M_PI : M_PI;
        found = dominant && sqrt(by * by + wdef * wdef) >= DEN_RC_GAIN * bw;
        if (found) { *y0_out = by; *w_out = bw; }
    }
    den_scratch_clear(&sc);
    return found;
}

bool denint_recentre_mpfr(DeQuadSampleMPFR f, void* ctx, DenRecentreKind kind,
                          const mpfr_t a, mpfr_srcptr b, long bits,
                          double y0, double w, double reltol, int max_levels,
                          mpfr_t out_re, mpfr_t out_im, double* abserr) {
    if (kind == DEN_RC_FINITE && !b) return false;
    DenMpfrScratch sc; den_scratch_init(&sc, (mpfr_prec_t)bits);
    den_rc_setup(&sc, kind, a, b);
    sc.rc_y0 = y0; sc.rc_w = w;
    /* v span: y must reach ~2 bits nats either side of the feature (the mass
     * of an algebraic tail decays like e^-|y - y0|); the tail guard cuts the
     * sum long before wherever the decay is faster */
    double tmax = asinh(2.0 * (double)bits / w) + 1.0;
    bool ok = den_run_mpfr(f, ctx, &sc, DEN_TERM_RECENTRED, bits, tmax, reltol, NULL,
                           max_levels, out_re, out_im, abserr);
    den_scratch_clear(&sc);
    return ok;
}

/* ================================================================== *
 *  Clenshaw-Curtis at MPFR precision (smooth pieces of a split range)  *
 * ================================================================== *
 *
 * On an interval where the integrand is analytic and varies on the
 * interval's own scale, a polynomial rule converges geometrically in the node
 * count, where tanh-sinh, built for endpoint singularities, pays ~2 tmax/h
 * nodes regardless: 344 samples for Exp[-u] on [0, 1] at 120 digits, against
 * 33 Clenshaw-Curtis nodes.  The Chebyshev points cos(j pi/N) nest under
 * doubling N, so each refinement evaluates only the N new odd-index nodes;
 * the node and weight tables are built once per (N, precision) in a cache the
 * caller owns, shared by every piece of one split integral. */

struct CcCache {
    long bits;
    int  have;                          /* levels built: N = CC_N0 << l     */
    mpfr_t* x[CC_MAX_LEVEL + 1];        /* cos(j pi / N), j = 0..N          */
    mpfr_t* w[CC_MAX_LEVEL + 1];        /* weights on [-1, 1], j = 0..N     */
};

CcCache* ccquad_cache_new(long bits) {
    CcCache* c = (CcCache*)calloc(1, sizeof *c);
    if (c) c->bits = bits;
    return c;
}

void ccquad_cache_free(CcCache* c) {
    if (!c) return;
    for (int l = 0; l < c->have; l++) {
        long n = (long)CC_N0 << l;
        for (long j = 0; j <= n; j++) { mpfr_clear(c->x[l][j]); mpfr_clear(c->w[l][j]); }
        free(c->x[l]); free(c->w[l]);
    }
    free(c);
}

/* Build level l: nodes cos(j pi/N) and the Clenshaw-Curtis weights
 *   w_j = (c_j/N) (1 - sum_{k=1}^{N/2} b_k/(4k^2 - 1) cos(2 k j pi/N)),
 * c_0 = c_N = 1, c_j = 2 otherwise; b_{N/2} = 1, b_k = 2 otherwise. */
static void cc_build(CcCache* c, int l) {
    long n = (long)CC_N0 << l;
    mpfr_prec_t p = (mpfr_prec_t)c->bits;
    c->x[l] = (mpfr_t*)malloc((size_t)(n + 1) * sizeof(mpfr_t));
    c->w[l] = (mpfr_t*)malloc((size_t)(n + 1) * sizeof(mpfr_t));
    mpfr_t pi, t, acc, coef;
    mpfr_inits2(p, pi, t, acc, coef, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    for (long j = 0; j <= n; j++) {
        mpfr_init2(c->x[l][j], p);
        mpfr_init2(c->w[l][j], p);
        if (l > 0 && (j & 1) == 0) {           /* shared with level l-1 */
            mpfr_set(c->x[l][j], c->x[l - 1][j / 2], MPFR_RNDN);
        } else {
            mpfr_mul_si(t, pi, j, MPFR_RNDN);
            mpfr_div_si(t, t, n, MPFR_RNDN);
            mpfr_cos(c->x[l][j], t, MPFR_RNDN);
        }
    }
    /* cos(m pi/N) for m = 0..2N-1, read off the nodes by symmetry */
    for (long j = 0; j <= n; j++) {
        mpfr_set_ui(acc, 1, MPFR_RNDN);
        for (long k = 1; k <= n / 2; k++) {
            long m = (2 * k * j) % (2 * n);
            mpfr_srcptr cm = (m <= n) ? c->x[l][m] : c->x[l][2 * n - m];
            mpfr_set_si(coef, (k == n / 2) ? 1 : 2, MPFR_RNDN);
            mpfr_div_si(coef, coef, 4 * k * k - 1, MPFR_RNDN);
            mpfr_mul(t, coef, cm, MPFR_RNDN);
            mpfr_sub(acc, acc, t, MPFR_RNDN);
        }
        mpfr_mul_ui(acc, acc, (j == 0 || j == n) ? 1 : 2, MPFR_RNDN);
        mpfr_div_si(c->w[l][j], acc, n, MPFR_RNDN);
    }
    mpfr_clears(pi, t, acc, coef, (mpfr_ptr)0);
    c->have = l + 1;
}

bool ccquad_mpfr(DeQuadSampleMPFR f, void* ctx, const mpfr_t a, const mpfr_t b,
                 long bits, double reltol, mpfr_srcptr abstol, CcCache* cache,
                 mpfr_t out_re, mpfr_t out_im, double* abserr) {
    return ccquad_mpfr_upto(f, ctx, a, b, bits, reltol, abstol, cache, CC_MAX_LEVEL,
                            out_re, out_im, abserr);
}

bool ccquad_mpfr_upto(DeQuadSampleMPFR f, void* ctx, const mpfr_t a, const mpfr_t b,
                      long bits, double reltol, mpfr_srcptr abstol, CcCache* cache,
                      int max_level, mpfr_t out_re, mpfr_t out_im, double* abserr) {
    if (!cache || cache->bits != bits) return false;
    if (max_level > CC_MAX_LEVEL) max_level = CC_MAX_LEVEL;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    long nmax = (long)CC_N0 << CC_MAX_LEVEL;
    mpfr_t* fr = (mpfr_t*)malloc((size_t)(nmax + 1) * sizeof(mpfr_t));
    mpfr_t* fi = (mpfr_t*)malloc((size_t)(nmax + 1) * sizeof(mpfr_t));
    mpfr_t mid, half, x, Ir, Ii, Pr, Pi, dr, di, t;
    mpfr_inits2(p, mid, half, x, Ir, Ii, Pr, Pi, dr, di, t, (mpfr_ptr)0);
    mpfr_add(mid, a, b, MPFR_RNDN);  mpfr_div_2ui(mid, mid, 1, MPFR_RNDN);
    mpfr_sub(half, b, a, MPFR_RNDN); mpfr_div_2ui(half, half, 1, MPFR_RNDN);
    long have_n = 0;            /* f values held for the nodes of N = have_n */
    bool ok = true, conv = false;
    double lrel = log2(reltol);
    double labs = abstol ? de_mpfr_log2_abs(abstol) : -INFINITY;
    double lprevd = INFINITY;
    *abserr = INFINITY;
    for (int l = 0; l <= max_level && ok; l++) {
        long n = (long)CC_N0 << l;
        if (cache->have <= l) cc_build(cache, l);
        /* gather f on the level's nodes: stored at index j * (nmax / n) */
        long stride = nmax / n;
        for (long j = 0; j <= n; j++) {
            if (have_n && (j & 1) == 0) continue;           /* nested node */
            long s = j * stride;
            mpfr_mul(x, cache->x[l][j], half, MPFR_RNDN);
            mpfr_add(x, mid, x, MPFR_RNDN);
            mpfr_init2(fr[s], p); mpfr_init2(fi[s], p);
            if (!f(ctx, x, fr[s], fi[s]) || !mpfr_number_p(fr[s]) || !mpfr_number_p(fi[s])) {
                mpfr_clear(fr[s]); mpfr_clear(fi[s]);
                /* clear what this level already stored, then stop */
                for (long q = 0; q < j; q++) {
                    if (have_n && (q & 1) == 0) continue;
                    mpfr_clear(fr[q * stride]); mpfr_clear(fi[q * stride]);
                }
                ok = false; break;
            }
        }
        if (!ok) break;
        have_n = n;
        mpfr_set_zero(Ir, 1); mpfr_set_zero(Ii, 1);
        for (long j = 0; j <= n; j++) {
            long s = j * stride;
            mpfr_mul(t, cache->w[l][j], fr[s], MPFR_RNDN); mpfr_add(Ir, Ir, t, MPFR_RNDN);
            mpfr_mul(t, cache->w[l][j], fi[s], MPFR_RNDN); mpfr_add(Ii, Ii, t, MPFR_RNDN);
        }
        mpfr_mul(Ir, Ir, half, MPFR_RNDN);
        mpfr_mul(Ii, Ii, half, MPFR_RNDN);
        if (l > 0) {
            mpfr_sub(dr, Ir, Pr, MPFR_RNDN);
            mpfr_sub(di, Ii, Pi, MPFR_RNDN);
            *abserr = de_mpfr_l1_d(dr, di);
            double ld = de_mpfr_log2_l1(dr, di);
            /* geometric convergence: doubling N squares the error, so once the
             * differences shrink the current error is ~ d_l^2 / d_{l-1} */
            double lest = (l >= 2 && ld < lprevd) ? 2.0 * ld - lprevd : ld;
            double lI = de_mpfr_log2_l1(Ir, Ii);
            /* rounding floor: the sum cannot settle below ~2^-bits |I| */
            if (ld == -INFINITY || lest <= lrel + lI || lest <= labs
                || ld <= lI - (double)bits + 8.0) {
                conv = true;
            }
            /* a bounded probe (max_level < CC_MAX_LEVEL) gives up as soon as a
             * doubling stops paying for itself -- under 8 bits gained is the
             * algebraic convergence of an endpoint singularity, not the
             * geometric convergence it is looking for */
            if (!conv && max_level < CC_MAX_LEVEL && l >= 2 && !(ld < lprevd - 8.0))
                ok = false;
            lprevd = ld;
        }
        mpfr_set(Pr, Ir, MPFR_RNDN);
        mpfr_set(Pi, Ii, MPFR_RNDN);
        if (conv) break;
    }
    if (have_n) {
        long stride = nmax / have_n;
        for (long j = 0; j <= have_n; j++) {
            mpfr_clear(fr[j * stride]); mpfr_clear(fi[j * stride]);
        }
    }
    if (conv) { mpfr_set(out_re, Ir, MPFR_RNDN); mpfr_set(out_im, Ii, MPFR_RNDN); }
    mpfr_clears(mid, half, x, Ir, Ii, Pr, Pi, dr, di, t, (mpfr_ptr)0);
    free(fr); free(fi);
    return conv;
}

#endif /* USE_MPFR */
