/* plotrange_discrete.c -- plot ranges for DiscretePlot, RevolutionPlot3D and
 * SphericalPlot3D:
 *
 *   DiscretePlot`EstimatePlotRange[f, n]          {nmin, nmax} (integers)
 *   RevolutionPlot3D`EstimatePlotRange[f, t]      {tmin, tmax}
 *   SphericalPlot3D`EstimatePlotRange[r, t, p]    {{0, Pi}, {0, 2 Pi}}
 *
 * with the feature routines DiscretePlot`EstimatePlotRange`Domain,
 * `SignChanges, `Extrema, `Period, `Growth, `Limit and
 * RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry, and the iterator-less
 * forms of the three plotters (plot_auto_range_rewrite_kind, plotrange.c).
 * Design: docs/design/plot_range_estimation.md §21.
 *
 * DiscretePlot reads f at integers only.  Every value the estimator looks at
 * is f evaluated at an exact integer (Prime[n], n!, Binomial, Mod and (-1)^n
 * have no useful continuous reading), guarded per evaluation and under the
 * 1-D budget.  The continuous extension (the Plot estimator's pool) is used
 * only to propose candidates where the integer probes are sparse, and each
 * is kept only when the integers beside it confirm it: Sin[Pi n] has a zero
 * and an extremum in every unit interval of x and none at all as a
 * sequence. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot_common.h"
#include "assoc.h"
#include "message.h"
#include "print.h"
#include "numeric.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Parameters                                                          */
/* ------------------------------------------------------------------ */

#define PD_DENSE      64      /* every integer in [-64, 64] is read */
#define PD_LADDER_LO  7       /* then blocks at +-2^7 .. +-2^13 */
#define PD_LADDER_HI  13
#define PD_BLOCK      6       /* consecutive integers read at each ladder point */
#define PD_EVAL_SECS  0.05    /* each exact evaluation */
#define PD_MIN_WIDTH  20      /* a discrete window spans at least 20 steps (as [-10, 10]) */
#define PD_GROWTH     1e3     /* a growing side ends where |f| has grown 1000-fold */
#define PD_GROWTH_MIN 5       /* ... but at least 5 steps past the last feature */
#define PD_APPROACH   0.05    /* a converging side: within 5% of the visible scale */
#define PD_MAX_RUNS   64      /* domain runs reported */
#define PD_CHUNK      256     /* cached values per chunk */
#define PD_MACHINE_LOG 690.0  /* log|f| past which a value cannot be drawn */
#define PD_CHUNKS     64

enum { PD_SIGN = 0, PD_EXT, PD_DOM, PD_NK };

/* A value of the sequence: defined (a real number), its value as a double
 * (+-Infinity past the machine range), log|f| (-Infinity at 0) and sign. */
typedef struct {
    int64_t k;
    bool def;
    bool slow;       /* the evaluation ran out of time: not a domain end, but
                        a value too costly to plot ((n!)! at n = 9) */
    double y, la;
    int sg;
} PdVal;

typedef struct {
    PrScope* s;
    Expr*    g;              /* borrowed: the body as written, evaluated at each
                                integer (Boole[PrimeQ[n]] is 0 when evaluated
                                with n symbolic) */
    Expr*    ge;             /* borrowed: the body evaluated once, for Limit, the
                                structural period and the continuous pool */
    PdVal    dense[2 * PD_DENSE + 1];
    PdVal*   chunk[PD_CHUNKS]; /* values read elsewhere (the ladder, bisections),
                                 in chunks that never move: a PdVal* from pd_at
                                 stays valid while others are read */
    size_t   nextra;
    PdVal    ring[8];        /* past the chunks' capacity: a short-lived slot */
    int      ringpos;
    double   scale;          /* max |f| over the dense defined values */
    double   med;            /* their median |f| (a scale for rounding noise that
                                an exponential's largest values do not swamp) */
} PdSeq;

/* The features of a sequence: positions (integers, or k + 1/2 for a strict
 * sign change between k and k + 1) per kind, maxima / minima marked, and
 * whether a kind continues without end on either side. */
typedef struct {
    DVec   pos[PD_NK];
    DVec   maxima, minima;
    bool   infinite[PD_NK];
} PdFeat;

/* The domain: runs [a, b] of consecutive defined integers, +-Infinity for a
 * run that reaches the outermost probe. */
typedef struct {
    double a[PD_MAX_RUNS], b[PD_MAX_RUNS];
    int n;
} PdDomain;

/* One side's growth regime of |f(n)| as n -> side * Infinity. */
enum { PG_UNKNOWN = 0, PG_UNDEFINED, PG_BOUNDED, PG_POLYNOMIAL, PG_EXPONENTIAL, PG_FACTORIAL };
typedef struct {
    int kind;
    double rate;     /* degree, base, or order */
} PdGrowth;

/* ------------------------------------------------------------------ */
/* Exact evaluation at an integer                                      */
/* ------------------------------------------------------------------ */

static double pd_log_mpz(const mpz_t z) {
    signed long e;
    double d = mpz_get_d_2exp(&e, z);
    return log(fabs(d)) + (double)e * log(2.0);
}

/* log|e| and the sign of an exact integer expression. */
static bool pd_int_log(const Expr* e, double* la, int* sg, double* y) {
    if (e->type == EXPR_INTEGER) {
        int64_t v = e->data.integer;
        *sg = (v > 0) - (v < 0);
        *y = (double)v;
        *la = v == 0 ? -INFINITY : log(fabs((double)v));
        return true;
    }
    if (e->type == EXPR_BIGINT) {
        *sg = mpz_sgn(e->data.bigint);
        *la = pd_log_mpz(e->data.bigint);
        *y = *la > 700 ? *sg * INFINITY : mpz_get_d(e->data.bigint);
        return true;
    }
    return false;
}

/* Read an evaluated value: a real number (exact, machine or arbitrary
 * precision, or a complex with a negligible imaginary part). */
static bool pd_read(PrScope* s, Expr* r, PdVal* v) {
    v->def = false;
    if (!r) return false;
    double la, y;
    int sg;
    if (pd_int_log(r, &la, &sg, &y)) {
        v->def = true; v->y = y; v->la = la; v->sg = sg;
        return true;
    }
    if (head_name(r) == SYM_Rational && r->data.function.arg_count == 2) {
        double l0, l1, y0, y1;
        int s0, s1;
        if (pd_int_log(r->data.function.args[0], &l0, &s0, &y0)
            && pd_int_log(r->data.function.args[1], &l1, &s1, &y1) && s1 != 0) {
            v->def = true;
            v->sg = s0 * s1;
            v->la = l0 - l1;
            v->y = (fabs(v->la) < 700) ? v->sg * exp(v->la) : (v->la > 0 ? v->sg * INFINITY : 0.0);
            if (isfinite(y0) && isfinite(y1) && fabs(y0) < 1e300 && fabs(y1) < 1e300) v->y = y0 / y1;
            return true;
        }
        return false;
    }
    if (plot_sample_real(r, &y) && isfinite(y)) {
        v->def = true; v->y = y; v->sg = sgn(y); v->la = y == 0 ? -INFINITY : log(fabs(y));
        return true;
    }
    /* beyond the machine range (an arbitrary-precision real, E^10000): the
     * logarithm and sign, when the value is a real number */
    if (!expr_is_numeric_quantity(r)) return false;
    Expr* q = pr_guarded(s, mk1(SYM_N, mk3(SYM_List, mk1(SYM_Log, mk1(SYM_Abs, expr_copy(r))),
                                           mk1(SYM_Sign, mk1(SYM_Re, expr_copy(r))),
                                           mk1(SYM_Abs, mk1(SYM_Im, expr_copy(r))))), PD_EVAL_SECS);
    bool ok = false;
    double t[3];
    if (q && head_name(q) == SYM_List && q->data.function.arg_count == 3) {
        ok = true;
        for (int i = 0; i < 3 && ok; i++)
            ok = plot_sample_real(q->data.function.args[i], &t[i]) && isfinite(t[i]);
        if (ok && t[2] > 1e-10 * exp(fmin(t[0], 700.0))) ok = false;   /* not real */
    }
    expr_free(q);
    if (!ok) return false;
    v->def = true;
    v->la = t[0];
    v->sg = (int)t[1];
    v->y = t[0] > 700 ? v->sg * INFINITY : v->sg * exp(t[0]);
    return true;
}

/* f(k) evaluated at the exact integer k, guarded (PD_EVAL_SECS, clamped to
 * the scope's deadline, a $RecursionLimit overflow contained). */
static void pd_eval(PrScope* s, const Expr* g, int64_t k, PdVal* v) {
    v->k = k;
    v->def = false;
    v->slow = false;
    v->y = NAN;
    v->la = NAN;
    v->sg = 0;
    double left = s->deadline - pr_now();
    double secs = PD_EVAL_SECS * s->scale;
    bool clamped = secs > left;      /* a timeout then is the budget's, not f's */
    if (clamped) secs = left;
    if (secs <= 0.002 || eval_abort_raised()) return;
    Expr* kv = expr_new_integer(k);
    iter_bind(s->vars[0], kv);
    expr_free(kv);
    Expr* tc = mk2(SYM_TimeConstrained, expr_copy((Expr*)g), expr_new_real(secs));
    bool had = eval_overflow_fired();
    Expr* r = evaluate(tc);
    expr_free(tc);
    pr_unbind(s);
    if (!had && eval_overflow_fired()) {
        /* $RecursionLimit: contained; the value is not computed (the plotter
         * could not compute it either) */
        eval_overflow_clear();
        expr_free(r);
        return;
    }
    if (r && (sym_is(r, SYM_DollarAborted) || eval_is_inflight_unwind(r))) {
        v->slow = sym_is(r, SYM_DollarAborted) && !clamped;
        expr_free(r);
        return;
    }
    pd_read(s, r, v);
    expr_free(r);
}

/* The body evaluated once (pr_eval_body), with a $RecursionLimit overflow
 * contained: a recursive definition evaluated at a symbolic n (a[n_] :=
 * a[n - 1] + a[n - 2]) overflows, and the sticky unwinding mode would keep
 * every user rule from firing in the evaluations at the integers that
 * follow.  Then the body is kept as written. */
static Expr* pd_eval_body(PrScope* s, Expr* body) {
    bool had = eval_overflow_fired();
    Expr* g = pr_eval_body(s, body);
    if (!had && eval_overflow_fired()) {
        eval_overflow_clear();
        expr_free(g);
        g = expr_copy(body);
    }
    return g;
}

static void pd_seq_open(PdSeq* q, PrScope* s, Expr* g, Expr* ge) {
    memset(q, 0, sizeof *q);
    q->s = s;
    q->g = g;
    q->ge = ge;
    double mags[2 * PD_DENSE + 1];
    int nm = 0;
    /* outward from 0, so a spent budget loses the far ends first */
    for (int j = 0; j <= 2 * PD_DENSE; j++) {
        int i = PD_DENSE + ((j & 1) ? (j + 1) / 2 : -(j / 2));
        pd_eval(s, g, (int64_t)i - PD_DENSE, &q->dense[i]);
        if (q->dense[i].def && isfinite(q->dense[i].y)) {
            mags[nm++] = fabs(q->dense[i].y);
            if (fabs(q->dense[i].y) > q->scale) q->scale = fabs(q->dense[i].y);
        }
    }
    if (nm > 0) {
        qsort(mags, (size_t)nm, sizeof(double), dbl_cmp);
        q->med = mags[nm / 2];
    }
}

static void pd_seq_close(PdSeq* q) {
    for (int i = 0; i < PD_CHUNKS; i++) free(q->chunk[i]);
    memset(q->chunk, 0, sizeof q->chunk);
    q->nextra = 0;
}

/* The value at k: from the dense samples, the cache, or evaluated (and
 * cached).  The pointer stays valid until the sequence is closed (past the
 * cache's capacity, for the next seven reads). */
static const PdVal* pd_at(PdSeq* q, int64_t k) {
    if (k >= -PD_DENSE && k <= PD_DENSE) return &q->dense[k + PD_DENSE];
    for (size_t i = 0; i < q->nextra; i++) {
        PdVal* v = &q->chunk[i / PD_CHUNK][i % PD_CHUNK];
        if (v->k == k) return v;
    }
    PdVal* v;
    if (q->nextra < (size_t)PD_CHUNK * PD_CHUNKS) {
        size_t c = q->nextra / PD_CHUNK;
        if (!q->chunk[c]) q->chunk[c] = malloc(sizeof(PdVal) * PD_CHUNK);
        v = &q->chunk[c][q->nextra % PD_CHUNK];
        q->nextra++;
    } else {
        v = &q->ring[q->ringpos];
        q->ringpos = (q->ringpos + 1) % 8;
    }
    pd_eval(q->s, q->g, k, v);
    return v;
}

/* Are two defined values equal (to rounding, relative to the sequence's
 * scale)? */
static bool pd_eq(const PdSeq* q, const PdVal* a, const PdVal* b) {
    if (!a->def || !b->def) return a->def == b->def;
    if (!isfinite(a->y) || !isfinite(b->y))
        return a->sg == b->sg && fabs(a->la - b->la) <= 1e-12 * fmax(1.0, fabs(a->la));
    double tol = 1e-10 * fmax(fabs(a->y), fabs(b->y)) + 1e-13 * q->med;
    return fabs(a->y - b->y) <= tol;
}

/* Is the value zero: exactly, or to rounding beside its neighbours (0.1 n -
 * 0.3 at n = 3 is 5.6e-17 between values of size 0.1)? */
static bool pd_zero(PdSeq* q, const PdVal* v) {
    if (!v->def || !isfinite(v->y)) return false;
    if (v->y == 0) return true;
    double m = 0;
    for (int d = -1; d <= 1; d += 2) {
        const PdVal* w = pd_at(q, v->k + d);
        if (w->def && isfinite(w->y)) m = fmax(m, fabs(w->y));
    }
    return fabs(v->y) <= 1e-12 * m;
}

static int pd_sign(PdSeq* q, const PdVal* v) {
    return pd_zero(q, v) ? 0 : v->sg;
}

/* ------------------------------------------------------------------ */
/* Probes: the dense integers, then the ladder of blocks               */
/* ------------------------------------------------------------------ */

/* The probe positions in increasing order: -2^13 .. -2^7 (each the start of a
 * block read outward), every integer in [-64, 64], 2^7 .. 2^13. */
static size_t pd_probes(int64_t* out) {
    size_t n = 0;
    for (int j = PD_LADDER_HI; j >= PD_LADDER_LO; j--) out[n++] = -((int64_t)1 << j);
    for (int64_t k = -PD_DENSE; k <= PD_DENSE; k++) out[n++] = k;
    for (int j = PD_LADDER_LO; j <= PD_LADDER_HI; j++) out[n++] = (int64_t)1 << j;
    return n;
}
#define PD_NPROBES (2 * (PD_LADDER_HI - PD_LADDER_LO + 1) + 2 * PD_DENSE + 1)

/* Bisection on the integers in (a, b) for the first k after a where pred
 * changes from its value at a; pred(a) != pred(b). */
typedef int (*PdPred)(PdSeq* q, int64_t k);
static int64_t pd_bisect(PdSeq* q, int64_t a, int64_t b, PdPred pred) {
    int pa = pred(q, a);
    while (b - a > 1 && !pr_expired(q->s)) {
        int64_t m = a + (b - a) / 2;
        if (pred(q, m) == pa) a = m; else b = m;
    }
    return b;
}

/* In the domain: defined, or too costly to evaluate (a timeout says nothing
 * about the domain). */
static int pd_pred_def(PdSeq* q, int64_t k) {
    const PdVal* v = pd_at(q, k);
    return v->def || v->slow;
}
static int pd_pred_sign(PdSeq* q, int64_t k) {
    const PdVal* v = pd_at(q, k);
    return v->def ? pd_sign(q, v) : 2;
}
/* the sign of the forward difference f(k + 1) - f(k) */
static int pd_pred_slope(PdSeq* q, int64_t k) {
    const PdVal* a = pd_at(q, k);
    const PdVal* b = pd_at(q, k + 1);
    if (!a->def || !b->def) return 2;
    if (pd_eq(q, a, b)) return 0;
    if (isfinite(a->y) && isfinite(b->y)) return b->y > a->y ? 1 : -1;
    double ya = a->sg * a->la, yb = b->sg * b->la;   /* huge: compare signed magnitudes */
    if (a->sg != b->sg) return b->sg > a->sg ? 1 : -1;
    return (a->sg > 0 ? yb > ya : yb < ya) ? 1 : -1;
}

/* ------------------------------------------------------------------ */
/* Domain                                                              */
/* ------------------------------------------------------------------ */

static void pd_domain(PdSeq* q, PdDomain* D) {
    int64_t P[PD_NPROBES];
    size_t np = pd_probes(P);
    D->n = 0;
    double run_a = NAN;
    for (size_t i = 0; i < np; i++) {
        bool d = pd_pred_def(q, P[i]);
        bool dprev = i > 0 && pd_pred_def(q, P[i - 1]);
        if (i > 0 && d != dprev && P[i] - P[i - 1] > 1) {
            /* a transition between sparse probes: bisect to the integer */
            int64_t t = pd_bisect(q, P[i - 1], P[i], pd_pred_def);
            if (d) run_a = (double)t;
            else if (D->n < PD_MAX_RUNS) { D->a[D->n] = run_a; D->b[D->n] = (double)(t - 1); D->n++; }
            continue;
        }
        if (d && !dprev) run_a = i == 0 ? -INFINITY : (double)P[i];
        if (!d && dprev && D->n < PD_MAX_RUNS) {
            D->a[D->n] = run_a;
            D->b[D->n] = (double)P[i - 1];
            D->n++;
        }
    }
    if (pd_pred_def(q, P[np - 1]) && D->n < PD_MAX_RUNS) {
        D->a[D->n] = run_a;
        D->b[D->n] = INFINITY;
        D->n++;
    }
}

/* ------------------------------------------------------------------ */
/* Period                                                              */
/* ------------------------------------------------------------------ */

/* Does f(k + p) == f(k) hold at every dense k (both inside the dense range),
 * with at least `need` defined pairs, and at the ladder points (compared with
 * their representative in the dense range)? */
static bool pd_has_period(PdSeq* q, int64_t p, int need) {
    int pairs = 0;
    for (int64_t k = -PD_DENSE; k + p <= PD_DENSE; k++) {
        const PdVal* a = pd_at(q, k);
        const PdVal* b = pd_at(q, k + p);
        if (!pd_eq(q, a, b)) return false;
        if (a->def) pairs++;
    }
    if (pairs < need) return false;
    for (int j = PD_LADDER_LO; j <= PD_LADDER_HI && !pr_expired(q->s); j++)
        for (int side = -1; side <= 1; side += 2) {
            int64_t K = side * ((int64_t)1 << j);
            int64_t r = K % p;            /* a representative in [-p + 1, p - 1] */
            if (!pd_eq(q, pd_at(q, K), pd_at(q, r))) return false;
        }
    return true;
}

/* The least integer period of the sequence: 1 for a constant, 0 for none.
 * Small periods are found directly (at least two repetitions inside the
 * dense range); a longer one from the structural period P of f (an occurrence
 * of Sin, Cos, Mod, ... with a linear argument): the least integer multiple
 * of P, verified at the integers. */
static int64_t pd_period(PdSeq* q, bool* quasi, double* Pq) {
    *quasi = false;
    *Pq = 0;
    int ndef = 0;
    for (int i = 0; i <= 2 * PD_DENSE; i++) ndef += q->dense[i].def;
    if (ndef < 3) return 0;
    for (int64_t p = 1; 3 * p <= 2 * PD_DENSE + 1; p++)
        if (pd_has_period(q, p, (int)(2 * PD_DENSE + 1 - p) / 3)) return p;
    double P = pr_period_q(q->s, q->ge, 0, quasi);
    if (P > 0 && !*quasi) {
        for (int b = 1; b <= 24; b++) {
            double m = P * b;
            if (fabs(m - floor(m + 0.5)) <= 1e-9 * m && m < 1e6) {
                int64_t p = (int64_t)floor(m + 0.5);
                if (p >= 2) {
                    /* the period exceeds a third of the dense range: check
                     * f(k + p) == f(k) at scattered k */
                    bool ok = true;
                    int pairs = 0;
                    for (int64_t k = -PD_DENSE; k <= PD_DENSE && ok; k += 7) {
                        const PdVal* a = pd_at(q, k);
                        const PdVal* c = pd_at(q, k + p);
                        ok = pd_eq(q, a, c);
                        pairs += a->def;
                    }
                    if (ok && pairs >= 4) return p;
                }
                break;
            }
        }
    }
    /* periodic in x but not at the integers (Sin[n]: P = 2 Pi): quasi-periodic */
    if (P > 0) { *quasi = true; *Pq = P; }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Features                                                            */
/* ------------------------------------------------------------------ */

static void pd_feat_free(PdFeat* F) {
    for (int k = 0; k < PD_NK; k++) dv_free(&F->pos[k]);
    dv_free(&F->maxima);
    dv_free(&F->minima);
}

/* The sign changes, zeros and extrema among the consecutive integers [a, b]
 * (all read).  Zeros interior to a run of zeros are not features (the tail
 * of Binomial[10, n]); an extremum needs defined neighbours on both sides; a
 * plateau extremum is reported at both its ends. */
static void pd_scan(PdSeq* q, int64_t a, int64_t b, PdFeat* F) {
    for (int64_t k = a; k <= b; k++) {
        const PdVal* v = pd_at(q, k);
        if (!v->def) continue;
        const PdVal* w = k < b ? pd_at(q, k + 1) : NULL;
        int sv = pd_sign(q, v);
        if (w && w->def) {
            int sw = pd_sign(q, w);
            if (sv * sw < 0) dv_push(&F->pos[PD_SIGN], (double)k + 0.5);
        }
        if (sv == 0) {
            const PdVal* u = k > a ? pd_at(q, k - 1) : NULL;
            bool zl = u && pd_zero(q, u), zr = w && pd_zero(q, w);
            if (!(zl && zr) && !((k == a || k == b) && (zl || zr))) dv_push(&F->pos[PD_SIGN], (double)k);
        }
    }
    /* extrema over runs of equal values */
    int64_t k = a;
    while (k <= b) {
        const PdVal* v = pd_at(q, k);
        if (!v->def) { k++; continue; }
        int64_t e = k;
        while (e < b && pd_eq(q, v, pd_at(q, e + 1))) e++;
        if (k > a && e < b) {
            const PdVal* l = pd_at(q, k - 1);
            const PdVal* r = pd_at(q, e + 1);
            if (l->def && r->def) {
                int s1 = pd_pred_slope(q, k - 1), s2 = pd_pred_slope(q, e);
                if (s1 > 0 && s2 < 0) {
                    dv_push(&F->maxima, (double)k);
                    if (e > k) dv_push(&F->maxima, (double)e);
                } else if (s1 < 0 && s2 > 0) {
                    dv_push(&F->minima, (double)k);
                    if (e > k) dv_push(&F->minima, (double)e);
                }
            }
        }
        k = e + 1;
    }
}

/* Confirm a candidate x0 of the continuous extension at the integers beside
 * it: the features among floor(x0) - 1 .. floor(x0) + 2. */
static void pd_confirm(PdSeq* q, double x0, PdFeat* F) {
    if (!(fabs(x0) < 1e12)) return;
    int64_t k0 = (int64_t)floor(x0);
    pd_scan(q, k0 - 1, k0 + 2, F);
    for (int64_t k = k0 - 1; k < k0 + 2; k++)
        if (pd_at(q, k)->def != pd_at(q, k + 1)->def)
            dv_push(&F->pos[PD_DOM], pd_at(q, k)->def ? (double)k : (double)(k + 1));
}

/* Does the block of PD_BLOCK integers from K outward (side) hold a feature
 * of kind `kind`? */
static bool pd_block_has(PdSeq* q, int64_t K, int side, int kind) {
    PdFeat B;
    memset(&B, 0, sizeof B);
    int64_t a = side > 0 ? K : K - (PD_BLOCK - 1), b = side > 0 ? K + PD_BLOCK - 1 : K;
    pd_scan(q, a, b, &B);
    bool has = kind == PD_SIGN ? B.pos[PD_SIGN].n > 0 : (B.maxima.n + B.minima.n) > 0;
    pd_feat_free(&B);
    return has;
}

/* The features of the sequence: the dense scan, transitions between the
 * sparse probes (a sign change, a change of slope, a domain end), bisected to
 * the integer, and the continuous extension's candidates beyond the dense
 * range, confirmed at the integers.  A kind whose two outermost ladder
 * blocks on a side both hold one continues without end. */
static void pd_features(PdSeq* q, const PdDomain* D, PdFeat* F) {
    memset(F, 0, sizeof *F);
    pd_scan(q, -PD_DENSE, PD_DENSE, F);
    for (int i = 0; i < D->n; i++) {
        if (isfinite(D->a[i])) dv_push(&F->pos[PD_DOM], D->a[i]);
        if (isfinite(D->b[i])) dv_push(&F->pos[PD_DOM], D->b[i]);
    }
    /* between the sparse probes */
    int64_t P[PD_NPROBES];
    size_t np = pd_probes(P);
    for (size_t i = 0; i + 1 < np && !pr_expired(q->s); i++) {
        int64_t a = P[i], b = P[i + 1];
        if (b - a <= 1) continue;
        int sa = pd_pred_sign(q, a), sb = pd_pred_sign(q, b);
        if (sa != 2 && sb != 2 && sa * sb < 0) {
            int64_t t = pd_bisect(q, a, b, pd_pred_sign);
            pd_scan(q, t - 1, t + 1, F);
        }
        /* the slope f(k + 1) - f(k) at each probe */
        int da = pd_pred_slope(q, a), db = pd_pred_slope(q, b);
        if (da != 2 && db != 2 && da * db < 0) {
            int64_t t = pd_bisect(q, a, b, pd_pred_slope);
            pd_scan(q, t - 2, t + 2, F);
        }
    }
    /* the continuous extension's candidates where the probes are sparse */
    if (!pr_expired(q->s)) {
        PrPool1 pool;
        bool had = eval_overflow_fired();
        pr_pool1_build(q->s, q->ge, &pool, pr_now() + 0.5 * PR_BUDGET_SYM_1D * q->s->scale);
        if (!had && eval_overflow_fired()) eval_overflow_clear();   /* contained, as pd_eval_body */
        DVec cand = DV_INIT;
        pr_estimator_candidates_1d(&pool, &cand);
        pr_pool1_free(&pool);
        pr_sort_unique(&cand);
        int tried = 0;
        for (size_t i = 0; i < cand.n && tried < 64 && !pr_expired(q->s); i++) {
            if (fabs(cand.v[i]) <= PD_DENSE - 2) continue;
            pd_confirm(q, cand.v[i], F);
            tried++;
        }
        free(cand.v);
    }
    /* unending kinds */
    for (int side = -1; side <= 1; side += 2) {
        int64_t K1 = side * ((int64_t)1 << (PD_LADDER_HI - 1)), K2 = side * ((int64_t)1 << PD_LADDER_HI);
        if (pd_block_has(q, K1, side, PD_SIGN) && pd_block_has(q, K2, side, PD_SIGN))
            F->infinite[PD_SIGN] = true;
        if (pd_block_has(q, K1, side, PD_EXT) && pd_block_has(q, K2, side, PD_EXT))
            F->infinite[PD_EXT] = true;
    }
    for (int k = 0; k < PD_NK; k++) pr_sort_unique(&F->pos[k]);
    pr_sort_unique(&F->maxima);
    pr_sort_unique(&F->minima);
    for (size_t i = 0; i < F->maxima.n; i++) dv_push(&F->pos[PD_EXT], F->maxima.v[i]);
    for (size_t i = 0; i < F->minima.n; i++) dv_push(&F->pos[PD_EXT], F->minima.v[i]);
    pr_sort_unique(&F->pos[PD_EXT]);
}

/* ------------------------------------------------------------------ */
/* Growth and limits toward +-Infinity                                 */
/* ------------------------------------------------------------------ */

/* log of the largest |f| over the ladder block at side * 2^j; NAN when the
 * block has no defined value, -Infinity when it is all zeros. */
static double pd_block_log(PdSeq* q, int j, int side) {
    int64_t K = side * ((int64_t)1 << j);
    double best = NAN;
    for (int i = 0; i < PD_BLOCK; i++) {
        const PdVal* v = pd_at(q, K + side * i);
        if (!v->def) continue;
        if (isnan(best) || v->la > best) best = v->la;
    }
    return best;
}

/* The growth regime of |f(n)| as n -> side * Infinity, read from the block
 * maxima L_j at n = 2^10 .. 2^13: a polynomial has a settled degree
 * (L_(j+1) - L_j)/log 2, an exponential a settled rate (L_(j+1) - L_j)/2^j,
 * a factorial-type growth (log|f| ~ c n log n) a rate that grows by c log 2
 * per doubling. */
static void pd_growth(PdSeq* q, int side, PdGrowth* G) {
    G->kind = PG_UNKNOWN;
    G->rate = NAN;
    double L[4];
    for (int i = 0; i < 4; i++) L[i] = pd_block_log(q, 10 + i, side);
    bool any = false;
    for (int i = 0; i < 4; i++) if (!isnan(L[i])) any = true;
    if (!any) { G->kind = PG_UNDEFINED; return; }
    for (int i = 0; i < 4; i++) if (!isfinite(L[i])) return;
    double d[3], e[3], p[3];
    for (int i = 0; i < 3; i++) {
        d[i] = L[i + 1] - L[i];
        e[i] = d[i] / (double)((int64_t)1 << (10 + i));
        p[i] = d[i] / log(2.0);
    }
    /* polynomial: the degree settled */
    if (fabs(p[2] - p[1]) <= 0.05 && fabs(p[1] - p[0]) <= 0.08) {
        double deg = p[2];
        if (fabs(deg) <= 0.03) { G->kind = PG_BOUNDED; G->rate = 0; return; }
        if (fabs(deg - floor(deg + 0.5)) <= 0.02) deg = floor(deg + 0.5);
        G->kind = PG_POLYNOMIAL;
        G->rate = deg;
        return;
    }
    /* exponential: the rate settled */
    if (fabs(e[2] - e[1]) <= 0.02 * fabs(e[2]) && fabs(e[1] - e[0]) <= 0.04 * fabs(e[1])) {
        G->kind = PG_EXPONENTIAL;
        G->rate = exp(e[2]);
        return;
    }
    /* factorial type: the rate grows by a constant c log 2 per doubling */
    double i1 = e[2] - e[1], i0 = e[1] - e[0];
    if (i1 != 0 && fabs(i1 - i0) <= 0.15 * fabs(i1) && fabs(i1) > 0.02 * fabs(e[2])) {
        G->kind = PG_FACTORIAL;
        G->rate = i1 / log(2.0);
        if (fabs(G->rate - floor(G->rate + 0.5)) <= 0.05) G->rate = floor(G->rate + 0.5);
        return;
    }
    /* irregular but not growing (Sin[n] sampled in blocks) */
    if (fabs(L[3] - L[0]) <= 0.5) { G->kind = PG_BOUNDED; G->rate = 0; }
}

static const char* pd_growth_name(int kind) {
    switch (kind) {
    case PG_UNDEFINED:   return "Undefined";
    case PG_BOUNDED:     return "Bounded";
    case PG_POLYNOMIAL:  return "Polynomial";
    case PG_EXPONENTIAL: return "Exponential";
    case PG_FACTORIAL:   return "Factorial";
    default:             return "Unknown";
    }
}

/* Does |f| grow without bound faster than any power toward `side`? */
static bool pd_growth_fast(const PdGrowth* G) {
    return (G->kind == PG_EXPONENTIAL && G->rate > 1) || (G->kind == PG_FACTORIAL && G->rate > 0);
}

/* Does the tail settle at L: the largest |f - L| over 48 integers scattered
 * through [2^12, 2^13] (side-signed) at most half the largest over the dense
 * integers?  A limit read at a few ladder points, or from Limit of a body
 * that evaluates to something else at the integers (Boole[PrimeQ[n]] is 0
 * with n symbolic), is believed only then: the primes near 6000 are 1 away. */
static bool pd_tail_settles(PdSeq* q, int side, double L) {
    double dmax = 0;
    for (int i = 0; i <= 2 * PD_DENSE; i++) {
        const PdVal* v = &q->dense[i];
        if (v->def && isfinite(v->y)) dmax = fmax(dmax, fabs(v->y - L));
    }
    double tmax = 0;
    int got = 0;
    for (int j = 0; j < 48 && !pr_expired(q->s); j++) {
        int64_t k = side * (4096 + 85 * (int64_t)j + (int64_t)((j * j) % 37));
        const PdVal* v = pd_at(q, k);
        if (!v->def) continue;
        if (!isfinite(v->y)) return false;
        tmax = fmax(tmax, fabs(v->y - L));
        got++;
    }
    return got >= 24 && tmax <= 0.5 * dmax;
}

/* The limit of f(n) as n -> side * Infinity: Limit of the continuous
 * extension when it gives a finite real that the integers approach (when
 * the limit of f(x) exists it is the limit of the sequence), else the
 * integers at the ladder points converging (Aitken's extrapolation of
 * f(2^11), f(2^12), f(2^13)); either way the scattered tail must settle
 * (pd_tail_settles).  False when neither. */
static bool pd_limit(PdSeq* q, int side, double* L) {
    int64_t K[3];
    double f[3];
    for (int i = 0; i < 3; i++) {
        K[i] = side * ((int64_t)1 << (PD_LADDER_HI - 2 + i));
        const PdVal* v = pd_at(q, K[i]);
        if (!v->def || !isfinite(v->y)) return false;
        f[i] = v->y;
    }
    double spread = 0;
    for (int i = 1; i < PD_BLOCK; i++) {
        const PdVal* v = pd_at(q, K[2] + side * i);
        if (!v->def || !isfinite(v->y)) return false;
        spread = fmax(spread, fabs(v->y - f[2]));
    }
    double scale = fmax(q->scale, 1e-300);
    /* symbolic */
    Expr* dir = side > 0 ? expr_new_symbol(SYM_Infinity)
                         : mk2(SYM_Times, expr_new_integer(-1), expr_new_symbol(SYM_Infinity));
    Expr* lim = pr_guarded(q->s, mk2(SYM_Limit, expr_copy(q->ge), mk2(SYM_Rule, expr_copy(q->s->vars[0]), dir)),
                           PR_SOLVE_SECS);
    double l;
    bool sym = lim && plot_sample_real(lim, &l) && isfinite(l)
        && fabs(f[2] - l) <= fmax(fabs(f[0] - l), 1e-12 * scale) + 1e-12 * scale
        && fabs(f[2] - l) <= 0.05 * scale;
    expr_free(lim);
    if (sym && pd_tail_settles(q, side, l)) {
        *L = l;
        return true;
    }
    /* numeric: the differences shrink and the last block has settled */
    double d1 = f[1] - f[0], d2 = f[2] - f[1];
    if (!(fabs(d2) <= 1e-3 * scale && spread <= 1e-3 * scale)) return false;
    if (!(fabs(d2) <= fabs(d1) + 1e-14 * scale)) return false;
    double est = f[2];
    double den = d2 - d1;
    if (den != 0 && d1 != 0 && d2 / d1 > 0 && d2 / d1 < 1) est = f[2] - d2 * d2 / den;
    if (fabs(est) <= 1e-9 * scale) est = 0;
    if (!pd_tail_settles(q, side, est)) return false;
    *L = est;
    return true;
}

/* ------------------------------------------------------------------ */
/* The window                                                          */
/* ------------------------------------------------------------------ */

/* max |f - L| over the defined integers of [lo, hi] (at most 4001 read). */
static double pd_dev(PdSeq* q, double lo, double hi, double L) {
    double m = 0;
    int64_t a = (int64_t)ceil(lo), b = (int64_t)floor(hi);
    int64_t step = (b - a) / 4000 + 1;
    for (int64_t k = a; k <= b && !pr_expired(q->s); k += step) {
        const PdVal* v = pd_at(q, k);
        if (v->def && isfinite(v->y)) m = fmax(m, fabs(v->y - L));
    }
    return m;
}

/* Is f within tol of L at k and the next two integers outward? */
static bool pd_near(PdSeq* q, int64_t k, int side, double L, double tol) {
    for (int i = 0; i < 3; i++) {
        const PdVal* v = pd_at(q, k + side * i);
        if (v->def && !(isfinite(v->y) && fabs(v->y - L) <= tol)) return false;
    }
    return true;
}

/* Extend the window's end on `side` until f stays within PD_APPROACH of the
 * visible deviation from its limit L (the approach shows, and ends), at most
 * `cap` steps beyond the end. */
static void pd_extend_to_limit(PdSeq* q, int side, double L, double cap, double* lo, double* hi) {
    double A = pd_dev(q, *lo, *hi, L);
    if (!(A > 0)) return;
    double tol = PD_APPROACH * A;
    int64_t end = (int64_t)(side > 0 ? floor(*hi) : ceil(*lo));
    if (pd_near(q, end, side, L, tol)) return;
    int64_t d = 1, far = -1;
    while ((double)d <= cap && !pr_expired(q->s)) {
        if (pd_near(q, end + side * d, side, L, tol)) { far = d; break; }
        d *= 2;
    }
    if (far < 0) {
        if (side > 0) *hi = (double)end + cap; else *lo = (double)end - cap;
        return;
    }
    int64_t a = far / 2, b = far;   /* not near at a (or a == 0), near at b */
    while (b - a > 1 && !pr_expired(q->s)) {
        int64_t m = a + (b - a) / 2;
        if (pd_near(q, end + side * m, side, L, tol)) b = m; else a = m;
    }
    if (side > 0) *hi = (double)(end + b); else *lo = (double)(end - b);
}

/* Is the sequence constant beyond x toward `side` (the dense values past it,
 * at least three, and the ladder)? */
static bool pd_constant_tail(PdSeq* q, double x, int side) {
    int64_t k0 = (int64_t)(side > 0 ? floor(x) + 1 : ceil(x) - 1);
    const PdVal* ref = NULL;
    int cnt = 0;
    for (int64_t k = k0; side > 0 ? k <= PD_DENSE : k >= -PD_DENSE; k += side) {
        const PdVal* v = pd_at(q, k);
        if (!v->def) continue;
        if (!ref) ref = v;
        else if (!pd_eq(q, ref, v)) return false;
        cnt++;
    }
    if (cnt < 3 || !ref) return false;
    for (int j = PD_LADDER_LO; j <= PD_LADDER_HI; j++) {
        const PdVal* v = pd_at(q, side * ((int64_t)1 << j));
        if (v->def && !pd_eq(q, ref, v)) return false;
    }
    return true;
}

/* The domain's hull, and whether [lo, hi] meets a run. */
static void pd_domain_hull(const PdDomain* D, double* a, double* b) {
    *a = INFINITY;
    *b = -INFINITY;
    for (int i = 0; i < D->n; i++) {
        if (D->a[i] < *a) *a = D->a[i];
        if (D->b[i] > *b) *b = D->b[i];
    }
}

static bool pd_meets(const PdDomain* D, double lo, double hi) {
    for (int i = 0; i < D->n; i++) if (D->a[i] <= hi && D->b[i] >= lo) return true;
    return false;
}

/* Place a window of width W (the preferred [lo, hi]) inside the domain: moved
 * to the nearest run when it meets none, clipped to the hull.  Returns which
 * ends the domain fixed (bit 0: lo, bit 1: hi). */
static int pd_place(const PdDomain* D, double* lo, double* hi) {
    double da, db;
    pd_domain_hull(D, &da, &db);
    double W = *hi - *lo;
    int locked = 0;
    if (!pd_meets(D, *lo, *hi)) {
        /* the nearest run end */
        double best = INFINITY, at = 0;
        int dir = 1;
        for (int i = 0; i < D->n; i++) {
            double ends[2] = { D->a[i], D->b[i] };
            for (int e = 0; e < 2; e++) {
                if (!isfinite(ends[e])) continue;
                double dist = fmin(fabs(ends[e] - *lo), fabs(ends[e] - *hi));
                if (dist < best) { best = dist; at = ends[e]; dir = e == 0 ? 1 : -1; }
            }
        }
        if (isfinite(best)) {
            if (dir > 0) { *lo = at; *hi = at + W; } else { *hi = at; *lo = at - W; }
        }
    }
    if (*lo < da) { *lo = da; locked |= 1; }
    if (*hi > db) { *hi = db; locked |= 2; }
    return locked;
}

/* The window of one sequence g (borrowed, evaluated) in the scope's
 * variable: integers lo < hi. */
static bool pd_mentions(PrScope* s, const Expr* held, const Expr* g) {
    return mentions(held, s->vars[0]) || mentions(g, s->vars[0]);
}

static void pd_window(PrScope* s, Expr* held, Expr* g, double* lo, double* hi) {
    *lo = -PR_DEFAULT_HALF;
    *hi = PR_DEFAULT_HALF;
    if (!pd_mentions(s, held, g)) return;
    pr_hp_budget = PR_HP_MAX_PROBES;
    PdSeq q;
    pd_seq_open(&q, s, held, g);
    PdDomain D;
    pd_domain(&q, &D);
    if (D.n == 0) { pd_seq_close(&q); return; }     /* defined nowhere: nothing to plot */
    bool quasi;
    double Pq;
    int64_t p = pd_period(&q, &quasi, &Pq);
    int locked = 0;
    if (p == 1) {
        /* a constant: the default window, in the domain */
        locked = pd_place(&D, lo, hi);
    } else if (p >= 2) {
        /* two periods */
        double da, db;
        pd_domain_hull(&D, &da, &db);
        *lo = -(double)p;
        *hi = (double)p;
        if (da > *lo) { *lo = da; *hi = da + 2.0 * (double)p; }
        if (*hi > db) *hi = db;
        locked = 3;
    } else {
        PdFeat F;
        pd_features(&q, &D, &F);
        DVec all = DV_INIT;
        bool unb = false;
        for (int k = 0; k < PD_NK; k++) {
            for (size_t i = 0; i < F.pos[k].n; i++) dv_push(&all, F.pos[k].v[i]);
            unb = unb || F.infinite[k];
        }
        pr_sort_unique(&all);
        if (pr_debug()) {
            fprintf(stderr, "[plotrange] discrete: %zu features%s:", all.n, unb ? " (unbounded)" : "");
            for (size_t i = 0; i < all.n; i++) fprintf(stderr, " %g", all.v[i]);
            fprintf(stderr, "\n");
        }
        PrHull hull;
        double wave = quasi ? Pq : pr_wave_scale(s, g, 0);
        if (!pr_select(&all, unb, 6, wave, lo, hi, &hull)) {
            *lo = -PR_DEFAULT_HALF;
            *hi = PR_DEFAULT_HALF;
            hull.bounded = false;
            hull.none = true;
        }
        free(all.v);
        /* a lone feature: ten steps to each side (the integers need no zoom
         * relative to |c|, unlike Plot's c +- |c|/10) */
        if (hull.bounded && hull.b - hull.a < 0.5) {
            double c = floor(hull.a + 0.5);
            *lo = c - PR_DEFAULT_HALF;
            *hi = c + PR_DEFAULT_HALF;
        }
        locked = pd_place(&D, lo, hi);
        double W0 = *hi - *lo;
        for (int side = -1; side <= 1; side += 2) {
            int bit = side < 0 ? 1 : 2;
            if (locked & bit) continue;
            double hend = hull.bounded ? (side < 0 ? hull.a : hull.b) : 0.0;
            PdGrowth G;
            pd_growth(&q, side, &G);
            double Lim;
            if (pd_growth_fast(&G)) {
                /* growth faster than any power: end where |f| has grown
                 * PD_GROWTH-fold over the features (at least PD_GROWTH_MIN
                 * steps past them), so the growth shows and the values
                 * before it stay readable */
                double da, db;
                pd_domain_hull(&D, &da, &db);
                if (hend < da) hend = da;
                if (hend > db) hend = db;
                int64_t a = (int64_t)(side < 0 ? floor(hend) : ceil(hend));
                double S0 = -INFINITY;
                int64_t h0 = hull.bounded ? (int64_t)ceil(hull.a) : a, h1 = hull.bounded ? (int64_t)floor(hull.b) : a;
                for (int64_t k = h0; k <= h1 && k - h0 < 4000; k++) {
                    const PdVal* v = pd_at(&q, k);
                    if (v->def && v->la > S0) S0 = v->la;
                }
                for (int64_t k = a; !isfinite(S0) && (k - a) * side < 64; k += side) {
                    const PdVal* v = pd_at(&q, k);
                    if (v->def && isfinite(v->la)) S0 = v->la;
                }
                if (isfinite(S0)) {
                    double target = S0 + log(PD_GROWTH);
                    for (int64_t k = a + side * PD_GROWTH_MIN; (double)((k - a) * side) <= 10 * W0 + PD_GROWTH_MIN; k += side) {
                        const PdVal* v = pd_at(&q, k);
                        if (pr_expired(s)) break;
                        if (v->def && v->la >= target) {
                            if (side > 0 && (double)k < *hi) { *hi = (double)k; locked |= bit; }
                            if (side < 0 && (double)k > *lo) { *lo = (double)k; locked |= bit; }
                            break;
                        }
                    }
                }
            } else if (pd_limit(&q, side, &Lim)) {
                pd_extend_to_limit(&q, side, Lim, 10 * W0, lo, hi);
            }
            /* an eventually constant tail gets one step of margin */
            if (hull.bounded && pd_constant_tail(&q, hend, side)) {
                double m = fmax(1.0, ceil(0.1 * (hull.b - hull.a)));
                if (side < 0 && hend - m > *lo) *lo = hend - m;
                if (side > 0 && hend + m < *hi) *hi = hend + m;
                locked |= bit;
            }
        }
        locked |= pd_place(&D, lo, hi);
        pd_feat_free(&F);
    }
    /* a value too costly to evaluate, or past the machine range, cannot be
     * drawn: each side ends before the first one (read outward from the
     * middle) */
    if (*hi - *lo <= 20000) {
        int64_t mid = (int64_t)floor(0.5 * (*lo + *hi));
        for (int side = -1; side <= 1; side += 2) {
            for (int64_t k = mid; side > 0 ? (double)k <= *hi : (double)k >= *lo; k += side) {
                if (pr_expired(s)) break;
                const PdVal* v = pd_at(&q, k);
                if (v->slow || (v->def && v->la > PD_MACHINE_LOG)) {
                    if (side > 0) *hi = (double)(k - 1); else *lo = (double)(k + 1);
                    locked |= side > 0 ? 2 : 1;
                    break;
                }
            }
        }
        if (!(*hi > *lo)) { *lo = (double)mid - 1; *hi = (double)mid; }
    }
    /* integers, at least PD_MIN_WIDTH steps where an end is free */
    *lo = floor(*lo + 1e-9);
    *hi = ceil(*hi - 1e-9);
    double da, db;
    pd_domain_hull(&D, &da, &db);
    for (int it = 0; *hi - *lo < PD_MIN_WIDTH && it < 2 * PD_MIN_WIDTH; it++) {
        bool can_lo = !(locked & 1) && *lo - 1 >= da, can_hi = !(locked & 2) && *hi + 1 <= db;
        if (!can_lo && !can_hi) break;
        if (can_hi && (!can_lo || (it % 2 == 0))) *hi += 1; else *lo -= 1;
    }
    if (!(*hi > *lo)) *hi = *lo + 1;
    if (!pr_sane(lo, hi)) { *lo = -PR_DEFAULT_HALF; *hi = PR_DEFAULT_HALF; }
    pd_seq_close(&q);
}

/* The sequences of a body: a List's elements (held as written when the body
 * is a List as written, else the evaluated elements), or the body itself;
 * held[i] with its evaluated form ge[i].  Returns the count. */
static size_t pd_elements(Expr* body, Expr* g, Expr*** held, Expr*** ge) {
    if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        *ge = g->data.function.args;
        *held = (head_name(body) == SYM_List && body->data.function.arg_count == g->data.function.arg_count)
                    ? body->data.function.args : g->data.function.args;
        return g->data.function.arg_count;
    }
    *held = NULL;
    *ge = NULL;
    return 1;
}

void plot_estimate_range_discrete(Expr* body, Expr* nv, double* lo, double* hi) {
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &nv, 1, PR_BUDGET_1D);
    Expr* g = pd_eval_body(&s, body);
    Expr** hs, **gs;
    size_t n = pd_elements(body, g, &hs, &gs);
    if (gs) {
        /* several sequences: the hull of their windows */
        *lo = INFINITY;
        *hi = -INFINITY;
        for (size_t i = 0; i < n; i++) {
            double a, b;
            s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
            pd_window(&s, hs[i], gs[i], &a, &b);
            if (a < *lo) *lo = a;
            if (b > *hi) *hi = b;
        }
        if (!pr_sane(lo, hi)) { *lo = -PR_DEFAULT_HALF; *hi = PR_DEFAULT_HALF; }
    } else {
        pd_window(&s, body, g, lo, hi);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* ------------------------------------------------------------------ */
/* DiscretePlot routines                                               */
/* ------------------------------------------------------------------ */

static Expr* pd_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* pd_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

/* An integer, a half-integer (exact), or +-Infinity. */
static Expr* pd_num(double x) {
    if (x == INFINITY) return expr_new_symbol(SYM_Infinity);
    if (x == -INFINITY) return mk1(SYM_DirectedInfinity, expr_new_integer(-1));
    if (x == floor(x)) return expr_new_integer((int64_t)x);
    int64_t twice = (int64_t)floor(2 * x + 0.5);
    Expr* r = mk2(SYM_Rational, expr_new_integer(twice), expr_new_integer(2));
    Expr* e = evaluate(r);
    expr_free(r);
    return e;
}

static Expr* pd_list(const DVec* v) {
    Expr** a = malloc(sizeof(Expr*) * (v->n ? v->n : 1));
    for (size_t i = 0; i < v->n; i++) a[i] = pd_num(v->v[i]);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, v->n);
    free(a);
    return l;
}

/* The representatives of an infinite set: the points within two periods (or
 * 16) of the origin. */
static void pd_trim(DVec* v, int64_t p) {
    double lim = p > 0 ? fmax(16.0, 2.0 * (double)p) : 16.0;
    size_t m = 0;
    for (size_t i = 0; i < v->n; i++) if (fabs(v->v[i]) <= lim) v->v[m++] = v->v[i];
    v->n = m;
}

typedef struct {
    PdSeq q;
    PdDomain D;
    int64_t p;
    bool quasi;
    double Pq;
} PdCtx;

typedef Expr* (*PdRoutine)(PrScope* s, Expr* held, Expr* g);

/* Runs a DiscretePlot routine over the body (quietly, under the 1-D budget):
 * one sequence gives its answer, a List a List of answers. */
static Expr* pd_call(const char* head, Expr* res, PdRoutine fn) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &var, 1, PR_BUDGET_1D);
    Expr* body = res->data.function.args[0];
    Expr* g = pd_eval_body(&s, body);
    Expr** hs, **gs;
    size_t n = pd_elements(body, g, &hs, &gs);
    Expr** outs = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
        outs[i] = gs ? fn(&s, hs[i], gs[i]) : fn(&s, body, g);
    }
    Expr* out = gs ? expr_new_function(expr_new_symbol(SYM_List), outs, n) : outs[0];
    free(outs);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(var);
    return out;
}

static void pd_ctx_open(PdCtx* c, PrScope* s, Expr* held, Expr* g) {
    pr_hp_budget = PR_HP_MAX_PROBES;
    pd_seq_open(&c->q, s, held, g);
    pd_domain(&c->q, &c->D);
    c->p = c->D.n ? pd_period(&c->q, &c->quasi, &c->Pq) : 0;
}

static Expr* pd_domain_one(PrScope* s, Expr* held, Expr* g) {
    PdCtx c;
    pd_ctx_open(&c, s, held, g);
    Expr** runs = malloc(sizeof(Expr*) * (c.D.n ? c.D.n : 1));
    for (int i = 0; i < c.D.n; i++)
        runs[i] = mk2(SYM_List, pd_num(c.D.a[i]),
                      pd_num(c.D.b[i]));
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), runs, (size_t)c.D.n);
    free(runs);
    pd_seq_close(&c.q);
    return out;
}

Expr* builtin_pd_domain(Expr* res) {
    return pd_call("DiscretePlot`EstimatePlotRange`Domain", res, pd_domain_one);
}

/* A point-set answer: a List, or <|"Points" -> ..., "Infinite" -> True,
 * "Period" -> p|> (p when the sequence is periodic). */
static Expr* pd_set_answer(DVec* v, bool infinite, int64_t p) {
    if (!infinite) return pd_list(v);
    pd_trim(v, p);
    Expr* rules[3];
    size_t n = 0;
    rules[n++] = pd_rule("Points", pd_list(v));
    rules[n++] = pd_rule("Infinite", expr_new_symbol(SYM_True));
    if (p >= 2) rules[n++] = pd_rule("Period", expr_new_integer(p));
    return pd_assoc(rules, n);
}

static Expr* pd_sign_one(PrScope* s, Expr* held, Expr* g) {
    PdCtx c;
    pd_ctx_open(&c, s, held, g);
    PdFeat F;
    memset(&F, 0, sizeof F);
    if (c.D.n && pd_mentions(s, held, g)) pd_features(&c.q, &c.D, &F);
    bool inf = F.infinite[PD_SIGN] || (c.p >= 2 && F.pos[PD_SIGN].n > 0);
    Expr* out = pd_set_answer(&F.pos[PD_SIGN], inf, c.p);
    pd_feat_free(&F);
    pd_seq_close(&c.q);
    return out;
}

Expr* builtin_pd_sign_changes(Expr* res) {
    return pd_call("DiscretePlot`EstimatePlotRange`SignChanges", res, pd_sign_one);
}

static Expr* pd_extrema_one(PrScope* s, Expr* held, Expr* g) {
    PdCtx c;
    pd_ctx_open(&c, s, held, g);
    PdFeat F;
    memset(&F, 0, sizeof F);
    if (c.D.n && pd_mentions(s, held, g) && c.p != 1) pd_features(&c.q, &c.D, &F);
    bool inf = F.infinite[PD_EXT] || (c.p >= 2 && F.pos[PD_EXT].n > 0);
    if (inf) { pd_trim(&F.maxima, c.p); pd_trim(&F.minima, c.p); }
    Expr* rules[4];
    size_t n = 0;
    rules[n++] = pd_rule("Maxima", pd_list(&F.maxima));
    rules[n++] = pd_rule("Minima", pd_list(&F.minima));
    if (inf) {
        rules[n++] = pd_rule("Infinite", expr_new_symbol(SYM_True));
        if (c.p >= 2) rules[n++] = pd_rule("Period", expr_new_integer(c.p));
    }
    pd_feat_free(&F);
    pd_seq_close(&c.q);
    return pd_assoc(rules, n);
}

Expr* builtin_pd_extrema(Expr* res) {
    return pd_call("DiscretePlot`EstimatePlotRange`Extrema", res, pd_extrema_one);
}

static Expr* pd_period_one(PrScope* s, Expr* held, Expr* g) {
    if (!pd_mentions(s, held, g)) return expr_new_integer(1);
    PdCtx c;
    pd_ctx_open(&c, s, held, g);
    Expr* out;
    if (c.p >= 1) out = expr_new_integer(c.p);
    else if (c.quasi && c.Pq > 0) out = mk2(SYM_Missing, expr_new_string("QuasiPeriodic"), expr_new_real(c.Pq));
    else out = expr_new_symbol(SYM_None);
    pd_seq_close(&c.q);
    return out;
}

Expr* builtin_pd_period(Expr* res) {
    return pd_call("DiscretePlot`EstimatePlotRange`Period", res, pd_period_one);
}

static Expr* pd_growth_one(PrScope* s, Expr* held, Expr* g) {
    PdSeq q;
    pr_hp_budget = PR_HP_MAX_PROBES;
    pd_seq_open(&q, s, held, g);
    Expr* sides[2];
    for (int i = 0; i < 2; i++) {
        PdGrowth G;
        if (!pd_mentions(s, held, g)) {
            G.kind = q.dense[PD_DENSE].def ? PG_BOUNDED : PG_UNDEFINED;
            G.rate = 0;
        } else {
            pd_growth(&q, i == 0 ? -1 : 1, &G);
        }
        Expr* r[2];
        size_t n = 0;
        r[n++] = pd_rule("Kind", expr_new_string(pd_growth_name(G.kind)));
        if (G.kind == PG_POLYNOMIAL) r[n++] = pd_rule("Degree", expr_new_real(G.rate));
        if (G.kind == PG_EXPONENTIAL) r[n++] = pd_rule("Base", expr_new_real(G.rate));
        if (G.kind == PG_FACTORIAL) r[n++] = pd_rule("Order", expr_new_real(G.rate));
        sides[i] = pd_assoc(r, n);
    }
    pd_seq_close(&q);
    Expr* rules[2] = { pd_rule("-Infinity", sides[0]), pd_rule("Infinity", sides[1]) };
    return pd_assoc(rules, 2);
}

Expr* builtin_pd_growth(Expr* res) {
    return pd_call("DiscretePlot`EstimatePlotRange`Growth", res, pd_growth_one);
}

static Expr* pd_limit_one(PrScope* s, Expr* held, Expr* g) {
    PdSeq q;
    pr_hp_budget = PR_HP_MAX_PROBES;
    pd_seq_open(&q, s, held, g);
    Expr* sides[2];
    for (int i = 0; i < 2; i++) {
        int side = i == 0 ? -1 : 1;
        double L;
        PdGrowth G;
        if (!pd_mentions(s, held, g)) {
            double y = q.dense[PD_DENSE].y;
            sides[i] = q.dense[PD_DENSE].def && isfinite(y) ? expr_new_real(y)
                                                           : mk1(SYM_Missing, expr_new_string("Undefined"));
            continue;
        }
        pd_growth(&q, side, &G);
        if (G.kind == PG_UNDEFINED) sides[i] = mk1(SYM_Missing, expr_new_string("Undefined"));
        else if (pd_limit(&q, side, &L)) sides[i] = expr_new_real(L == 0 ? 0.0 : L);
        else if (pd_growth_fast(&G) || (G.kind == PG_POLYNOMIAL && G.rate > 0))
            sides[i] = mk1(SYM_Missing, expr_new_string("Unbounded"));
        else sides[i] = mk1(SYM_Missing, expr_new_string("NotConvergent"));
    }
    pd_seq_close(&q);
    Expr* rules[2] = { pd_rule("-Infinity", sides[0]), pd_rule("Infinity", sides[1]) };
    return pd_assoc(rules, 2);
}

Expr* builtin_pd_limit(Expr* res) {
    return pd_call("DiscretePlot`EstimatePlotRange`Limit", res, pd_limit_one);
}

Expr* builtin_discrete_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars("DiscretePlot`EstimatePlotRange", res, 1, &var)) return NULL;
    double lo, hi;
    plot_estimate_range_discrete(res->data.function.args[0], var, &lo, &hi);
    expr_free(var);
    return mk2(SYM_List, expr_new_integer((int64_t)lo), expr_new_integer((int64_t)hi));
}

/* ------------------------------------------------------------------ */
/* RevolutionPlot3D                                                    */
/* ------------------------------------------------------------------ */

/* Is g a profile curve {x, z} or {x, y, z} (a List of two or three
 * non-Lists), as RevolutionPlot3D reads it? */
static bool rv_is_curve(const Expr* g) {
    if (head_name(g) != SYM_List) return false;
    size_t n = g->data.function.arg_count;
    if (n != 2 && n != 3) return false;
    for (size_t i = 0; i < n; i++)
        if (head_name(g->data.function.args[i]) == SYM_List) return false;
    return true;
}

/* Several profiles, as the plotter reads them: a List whose first element is
 * a List ({{f1}, {f2}}, {{x1, z1}, {x2, z2}}). */
static bool rv_several(const Expr* g) {
    return head_name(g) == SYM_List && g->data.function.arg_count > 0
        && head_name(g->data.function.args[0]) == SYM_List;
}

/* The centres c of the profile's mirror symmetry: x(c + u) == -x(c - u),
 * z(c + u) == z(c - u), so that the two halves of the profile about c revolve
 * to the same surface.  c is a zero of x (the profile meets the axis there);
 * each zero of x in [lo, hi] is tested at nine scattered u in (0, w), at
 * least four of them defined on both sides.  Appends to out. */
static void rv_mirror_centres(PrScope* s, const Expr* xc, const Expr* zc, double lo, double hi, DVec* out) {
    PrSet zs;
    pr_zeros_set(s, (Expr*)xc, &zs);
    PrFn fx, fz;
    prfn_init(&fx, s, (Expr*)xc);
    prfn_init(&fz, s, (Expr*)zc);
    double w = fmax(hi - lo, 1e-6);
    /* the extent of the profile, for the tolerance */
    double ext = 0;
    for (int i = 0; i <= 64; i++) {
        double t = lo + w * i / 64.0, a, b;
        if (prfn_at(s, &fx, t, &a)) ext = fmax(ext, fabs(a));
        if (prfn_at(s, &fz, t, &b)) ext = fmax(ext, fabs(b));
    }
    double tol = 1e-7 * fmax(ext, 1e-300);
    static const double us[9] = { 0.071, 0.133, 0.219, 0.297, 0.373, 0.452, 0.531, 0.617, 0.703 };
    for (size_t i = 0; i < zs.pts.n; i++) {
        double c = zs.pts.v[i];
        if (c < lo - 1e-9 * w || c > hi + 1e-9 * w) continue;
        int good = 0;
        bool ok = true;
        for (int j = 0; j < 9 && ok; j++) {
            double u = us[j] * w, xa, xb, za, zb;
            bool da = prfn_at(s, &fx, c + u, &xa) && prfn_at(s, &fz, c + u, &za);
            bool db = prfn_at(s, &fx, c - u, &xb) && prfn_at(s, &fz, c - u, &zb);
            if (da != db) { ok = false; break; }
            if (!da) continue;
            if (fabs(xa + xb) > tol * (1 + u) || fabs(za - zb) > tol * (1 + u)) ok = false;
            else good++;
        }
        if (ok && good >= 4) dv_push(out, fabs(c) < 1e-12 ? 0.0 : c);
    }
    free(zs.pts.v);
    prfn_free(&fx);
    prfn_free(&fz);
}

/* The period of the profile when it is closed (every component periodic
 * with a common period): the ParametricPlot closing period read from its
 * window -- a closed profile's window is one closing period {0, T}. */
static double rv_common_period(PrScope* s, const Expr* xc, const Expr* zc) {
    bool q1, q2;
    double P1 = mentions(xc, s->vars[0]) ? pr_period_q(s, xc, 0, &q1) : -1;
    double P2 = mentions(zc, s->vars[0]) ? pr_period_q(s, zc, 0, &q2) : -1;
    if (P1 == 0 || P2 == 0) return 0;
    if (P1 < 0 && P2 < 0) return 0;
    if (P1 < 0) return q2 ? 0 : P2;
    if (P2 < 0) return q1 ? 0 : P1;
    if (q1 || q2) return 0;
    double P = fmax(P1, P2), pmin = fmin(P1, P2);
    for (int b = 1; b <= 24; b++) {
        double r = P * b / pmin;
        if (fabs(r - floor(r + 0.5)) <= 1e-9 * r) return P * b;
    }
    return 0;
}

/* The window of a parametric profile {x, z} (held body `body`, evaluated `g`):
 * the ParametricPlot window of the curve, then -- when the curve is
 * mirror-symmetric about a parameter c -- only one half of it, the one at
 * positive radius: the two halves revolve to the same surface. */
static void rv_profile_window(PrScope* s, Expr* g, double* lo, double* hi) {
    plot_estimate_range_parametric(g, s->vars[0], lo, hi);
    if (g->data.function.arg_count != 2) return;
    const Expr* xc = g->data.function.args[0];
    const Expr* zc = g->data.function.args[1];
    if (!mentions(xc, s->vars[0])) return;
    double W = *hi - *lo;
    DVec cs = DV_INIT;
    rv_mirror_centres(s, xc, zc, *lo, *hi, &cs);
    pr_sort_unique(&cs);
    if (cs.n == 0) { free(cs.v); return; }
    PrFn fx;
    prfn_init(&fx, s, (Expr*)xc);
    double T = rv_common_period(s, xc, zc);
    double a = *lo, b = *hi;
    if (T > 0 && fabs(W - T) <= 1e-6 * T) {
        /* a closed profile drawn once: between two consecutive centres half a
         * period apart, the half at positive radius */
        double c = cs.v[0];
        double m = c + T / 4, x;
        if (prfn_at(s, &fx, m, &x) && x < 0) c += T / 2;
        a = c;
        b = c + T / 2;
        while (a >= T / 2 - 1e-9 * T) { a -= T; b -= T; }
        while (b <= -T / 2 + 1e-9 * T) { a += T; b += T; }
    } else {
        /* an open profile: from the centre nearest the window's middle, the
         * side at positive radius, as far as the farther end */
        double mid = 0.5 * (*lo + *hi), c = cs.v[0];
        for (size_t i = 1; i < cs.n; i++) if (fabs(cs.v[i] - mid) < fabs(c - mid)) c = cs.v[i];
        double reach = fmax(*hi - c, c - *lo), x;
        if (!(reach > 1e-9 * fmax(1.0, fabs(c)))) { prfn_free(&fx); free(cs.v); return; }
        if (prfn_at(s, &fx, c + 1e-3 * reach, &x) && x >= 0) { a = c; b = c + reach; }
        else { a = c - reach; b = c; }
    }
    prfn_free(&fx);
    free(cs.v);
    if (pr_sane(&a, &b)) { *lo = a; *hi = b; }
}

/* The window of a height profile f (the curve {t, f(t)}): t is the radius.
 * A negative t is revolved to radius |t| with height f(t) -- a second,
 * different surface z = f(-r) -- so the window is read from the axial
 * section of the surface z = f(r), the even function f(|t|): its features
 * are those of f at t > 0 mirrored, and the axis t = 0 where the surface
 * closes (when f is defined there).  They are selected and widened as Plot
 * selects and widens (pr_select, pr_widen_1d on the section), giving the
 * section's window [-R, R], and the profile is {0, R} (domain-trimmed,
 * rounded).  f's own candidates are read, not the section's: Abs hides
 * the zeros and extrema from Solve.  A periodic f repeats on each side of
 * the axis: R = its period (two periods across the surface).  When f is
 * real only at negative t, the plotter's revolution of |t| is the only
 * surface there is: {-R, 0} from f(-|t|). */
static void rv_height_window(PrScope* s, Expr* body, Expr* g, double* lo, double* hi) {
    Expr* var = s->vars[0];
    PrFn f;
    prfn_init(&f, s, g);
    if (!mentions(g, var)) {
        *lo = 0;
        *hi = PR_DEFAULT_HALF;
        prfn_free(&f);
        return;
    }
    bool quasi;
    double P = pr_period_q(s, g, 0, &quasi);
    PrPool1 pool;
    DVec cand = DV_INIT;
    bool unb = false;
    if (!(P > 0)) {
        pr_hp_budget = PR_HP_MAX_PROBES;
        pr_pool1_build(s, g, &pool, pr_now() + PR_BUDGET_SYM_1D * s->scale);
        unb = pr_estimator_candidates_1d(&pool, &cand);
        pr_pool1_free(&pool);
        pr_sort_unique(&cand);
        pr_verify_features(s, &f, &cand);
    }
    for (int side = 1; side >= -1; side -= 2) {
        double R;
        if (P > 0) {
            R = quasi ? 2 * P : P;
        } else {
            DVec sym = DV_INIT;
            double y, tiny = 1e-12;
            for (size_t i = 0; i < cand.n; i++) {
                double c = side * cand.v[i];
                if (c > tiny) { dv_push(&sym, c); dv_push(&sym, -c); }
            }
            if (prfn_at(s, &f, side * 1e-9, &y) || prfn_at(s, &f, 0.0, &y)) dv_push(&sym, 0.0);
            pr_sort_unique(&sym);
            /* the section f(side |t|), sampled */
            Expr* at = side > 0 ? mk1(SYM_Abs, expr_copy(var))
                                : mk2(SYM_Times, expr_new_integer(-1), mk1(SYM_Abs, expr_copy(var)));
            Expr* sec = pr_replace_body(s, expr_copy(body), mk2(SYM_Rule, expr_copy(var), at));
            PrFn fs;
            prfn_init(&fs, s, sec);
            PrHull hull;
            double a, b;
            if (!pr_select(&sym, unb, 6, pr_wave_scale(s, g, 0), &a, &b, &hull)) {
                a = -PR_DEFAULT_HALF;
                b = PR_DEFAULT_HALF;
                hull.a = hull.b = 0;
                hull.n = 0;
                hull.bounded = false;
                hull.none = true;
            }
            if (sec && (hull.bounded || hull.none)) pr_widen_1d(s, &fs, &hull, &a, &b);
            prfn_free(&fs);
            expr_free(sec);
            free(sym.v);
            R = fmax(fabs(a), fabs(b));
        }
        double a = side > 0 ? 0.0 : -R, b = side > 0 ? R : 0.0;
        if (pr_finalize_1d(s, &f, &a, &b, P > 0)) {
            *lo = a;
            *hi = b;
            free(cand.v);
            prfn_free(&f);
            return;
        }
    }
    /* real on neither half-line at the section's scale: the Plot window */
    free(cand.v);
    prfn_free(&f);
    plot_estimate_range_1d(body, var, lo, hi);
}

static void rv_window(PrScope* s, Expr* body, Expr* g, double* lo, double* hi) {
    if (rv_is_curve(g)) rv_profile_window(s, g, lo, hi);
    else rv_height_window(s, body, g, lo, hi);
}

void plot_estimate_range_revolution(Expr* body, Expr* tv, double* lo, double* hi) {
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &tv, 1, PR_BUDGET_1D);
    Expr* g = pd_eval_body(&s, body);
    if (rv_several(g)) {
        size_t n = g->data.function.arg_count;
        *lo = INFINITY;
        *hi = -INFINITY;
        for (size_t i = 0; i < n; i++) {
            double a, b;
            Expr* gi = g->data.function.args[i];
            /* {f} is the height f */
            if (head_name(gi) == SYM_List && gi->data.function.arg_count == 1) gi = gi->data.function.args[0];
            s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
            rv_window(&s, gi, gi, &a, &b);
            if (a < *lo) *lo = a;
            if (b > *hi) *hi = b;
        }
        if (!pr_sane(lo, hi)) { *lo = 0; *hi = PR_DEFAULT_HALF; }
    } else {
        rv_window(&s, pr_has_conditional_defs(body, 0) ? body : g, g, lo, hi);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

Expr* builtin_revolution_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars("RevolutionPlot3D`EstimatePlotRange", res, 1, &var)) return NULL;
    double lo, hi;
    plot_estimate_range_revolution(res->data.function.args[0], var, &lo, &hi);
    expr_free(var);
    return mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

/* The mirror-symmetry centres of a profile: for a height f, {0.} when f is
 * even (the profile {t, f(t)} is symmetric about t = 0), else {}; for a
 * curve {x, z}, the parameters c with x(c + u) == -x(c - u) and z(c + u) ==
 * z(c - u), within one closing period of a closed curve, else within the
 * estimated window. */
static Expr* rv_mirror_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    DVec cs = DV_INIT;
    Expr* var = s->vars[0];
    if (rv_is_curve(g) && g->data.function.arg_count == 2) {
        const Expr* xc = g->data.function.args[0];
        const Expr* zc = g->data.function.args[1];
        double lo, hi;
        plot_estimate_range_parametric(g, var, &lo, &hi);
        double T = rv_common_period(s, xc, zc);
        if (T > 0) { lo = 0; hi = T * (1 - 1e-9); }
        if (mentions(xc, var)) rv_mirror_centres(s, xc, zc, lo, hi, &cs);
    } else if (!rv_is_curve(g) && mentions(g, var)) {
        Expr* tv = var;
        Expr* prof = mk2(SYM_List, expr_copy(tv), expr_copy(g));
        rv_mirror_centres(s, prof->data.function.args[0], prof->data.function.args[1], -PR_DEFAULT_HALF,
                          PR_DEFAULT_HALF, &cs);
        expr_free(prof);
    }
    pr_sort_unique(&cs);
    Expr** a = malloc(sizeof(Expr*) * (cs.n ? cs.n : 1));
    for (size_t i = 0; i < cs.n; i++) a[i] = expr_new_real(cs.v[i]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, cs.n);
    free(a);
    free(cs.v);
    return out;
}

/* Runs rv_mirror_one over the body as RevolutionPlot3D reads it: one
 * profile (a height, or a curve {x, z}), or several ({{f1}, {f2}},
 * {{x1, z1}, ...}) giving a List of answers. */
Expr* builtin_rv_mirror_symmetry(Expr* res) {
    const char* head = "RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &var, 1, PR_BUDGET_1D);
    Expr* g = pd_eval_body(&s, res->data.function.args[0]);
    bool many = rv_several(g);
    size_t n = many ? g->data.function.arg_count : 1;
    Expr** outs = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        Expr* gi = many ? g->data.function.args[i] : g;
        if (many && head_name(gi) == SYM_List && gi->data.function.arg_count == 1) gi = gi->data.function.args[0];
        s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
        pr_hp_budget = PR_HP_MAX_PROBES;
        outs[i] = rv_mirror_one(&s, gi, NULL);
    }
    Expr* out = many ? expr_new_function(expr_new_symbol(SYM_List), outs, n) : outs[0];
    free(outs);
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(var);
    return out;
}

/* ------------------------------------------------------------------ */
/* SphericalPlot3D                                                     */
/* ------------------------------------------------------------------ */

/* The angle ranges of a spherical surface are not estimated: r(theta, phi)
 * is a function on the sphere of directions, and the canonical ranges
 * theta in [0, Pi], phi in [0, 2 Pi] cover every direction exactly once.  A
 * narrower range leaves out part of the surface; a wider one draws part of
 * it twice.  Neither symmetry nor periodicity helps: a radius of period
 * 2 Pi/k in phi still has k distinct lobes around the axis, and a radius
 * undefined in some directions is simply absent there (the plotter leaves
 * those samples out).  So there is nothing to estimate. */
void plot_estimate_range_spherical(Expr* body, Expr* tv, Expr* pv, double r[4]) {
    (void)body;
    (void)tv;
    (void)pv;
    r[0] = 0;
    r[1] = M_PI;
    r[2] = 0;
    r[3] = 2 * M_PI;
}

Expr* builtin_spherical_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* body = res->data.function.args[0];
    Expr* vars[2] = { NULL, NULL };
    const char* head = "SphericalPlot3D`EstimatePlotRange";
    if (argc == 3) {
        if (!pr_call_vars(head, res, 2, vars)) return NULL;
    } else {
        /* a radius of the polar angle alone (axially symmetric), or a
         * constant (a sphere), is a surface too */
        size_t n = pr_free_vars(body, vars, 2, 2);
        if (n > 2) {
            expr_free(vars[0]);
            expr_free(vars[1]);
            pr_novar(head, body, 2, n);
            return NULL;
        }
    }
    double r[4];
    plot_estimate_range_spherical(body, vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return mk2(SYM_List, mk2(SYM_List, expr_new_real(r[0]), expr_new_real(r[1])),
               mk2(SYM_List, expr_new_real(r[2]), expr_new_real(r[3])));
}
