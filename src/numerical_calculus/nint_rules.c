/*
 * nint_rules.c -- NIntegrate: the named one-dimensional rules and strategies,
 * and the named oscillatory methods.
 *
 *   Method -> "GlobalAdaptive" | "LocalAdaptive"            (strategies)
 *   Method -> "GaussKronrodRule" | "LobattoKronrodRule" |
 *             "ClenshawCurtisRule"                           (rules: run under
 *                                                             GlobalAdaptive)
 *   Method -> {"GlobalAdaptive", Method -> rule, sub-options}
 *   Method -> "DoubleExponentialOscillatory" | "ExtrapolatingOscillatory"
 *
 * A strategy integrates panels with one interpolatory rule and its embedded
 * rule (nrule.h: Gauss-Kronrod of any "Points", Lobatto-Kronrod,
 * Clenshaw-Curtis, closed Newton-Cotes); the error of a panel is the
 * difference of the two, scaled as in QUADPACK.
 *
 *   GlobalAdaptive  refines the panel of largest error (split into
 *                   "Partitioning" parts, default 2) until the summed error
 *                   meets max(10^-AccuracyGoal, |I| 10^-PrecisionGoal); a run
 *                   whose summed error has increased more than
 *                   "MaxErrorIncreases" times stops with NIntegrate::eincr.
 *   LocalAdaptive   accepts a panel once its own error is below the tolerance
 *                   share of its width (the tolerance taken from the rule's
 *                   estimate over the whole range), and otherwise splits it.
 *
 * Both apply the "SingularityHandler" to a panel that touches an end of the
 * range once it has been split "SingularityDepth" times (default 4):
 *   Automatic, "DoubleExponential"  tanh-sinh on the panel;
 *   "IMT"        x = p + (q - p) e^(1 - 1/t) from the singular end p, every
 *                derivative of which vanishes at t = 0, then the strategy's
 *                own rule on t in [0, 1];
 *   "SidiSin"    Sidi's x = p + (q - p) psi(t), psi' = (8/3) sin^4(pi t),
 *                which flattens both ends of the panel;
 *   None         bisection only.
 * A handler that does not converge leaves the panel to bisection.
 *
 * The strategies are written once against a small panel interface
 * (NrBackend) with a machine-precision and an MPFR implementation.  An
 * infinite range is mapped onto a finite one (x = a + t/(1 - t), or
 * x = t/(1 - t^2) on the whole line) and its end at t = 1 left to the
 * singularity handler.
 *
 * The oscillatory methods are the engines the Automatic cascade already uses,
 * applied when named: "DoubleExponentialOscillatory" is the Ooura-Mori rule
 * (oscde.c) for amp(x) Sin|Cos[w x + c] on a half line (a phase offset is
 * split into a sine and a cosine part); "ExtrapolatingOscillatory" integrates
 * between the zeros of the oscillation and extrapolates the partial sums with
 * Wynn's epsilon (oscint.c).  On a range or integrand neither applies to, or
 * when it does not converge, the integral is computed by the Automatic rules,
 * as LevinRule falls back. */

#include "nint_internal.h"
#include "nrule.h"
#include <limits.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Automatic settings. */
#define NR_SING_DEPTH_AUTO      4
#define NR_MAX_ERR_INCR_AUTO    400
#define NR_PARTITIONING_AUTO    2
#define NR_MAX_DEPTH_AUTO       60     /* bisections of one panel            */
#define NR_LOCAL_MAX_DEPTH_AUTO 30
#define NR_HANDLER_MAX_SPLIT    400    /* refinements of a transformed panel */
#define NR_MPFR_MAX_EVAL_AUTO   400000 /* integrand evaluations at MPFR       */
#define NR_RECOMPUTE_EVERY      128    /* exact re-summation of the error     */
#define NR_AUTO_SAMPLES         16000  /* Automatic MaxRecursion, in samples  */
/* A handled singular panel holds the hardest part of the integral, often
 * most of it (x^-0.9 on [0, 1]): its transformed integral is asked for two
 * digits beyond the run's relative goal, so it does not set the error of the
 * whole by itself. */
#define NR_HANDLER_TOL_FACTOR   1e-2

bool ni_rules_engaged(const NiOpts* o) {
    return o->method == NI_GK || o->method == NI_LOCALADAPT
        || o->method == NI_LK || o->method == NI_CC;
}

/* ------------------------------------------------------------------ *
 *  Configuration                                                      *
 * ------------------------------------------------------------------ */

typedef struct {
    NrKind        kind;
    int           points;
    NiStrategy    strategy;
    NiSingHandler handler;
    int           sing_depth;
    int           max_err_incr;    /* < 0: unlimited */
    int           partitioning;
    int           max_depth;
    long          max_split;
    long          max_eval;        /* <= 0: unlimited */
    int           init_panels;
    double        reltol, abstol;
    int           de_levels;
    /* the panel error is |K - G| itself, not QUADPACK's rescaling of it, which
     * presumes a smooth integrand: set for the transformed panels of the IMT
     * and SidiSin handlers, whose integrands keep an algebraic end */
    bool          raw_err;
    /* set (when non-NULL) by a machine run whose singular end holds more of
     * the integral than the double can resolve -- see nrm_end_resolved */
    bool*         lost;
    /* > 0: stop (not converged) once the estimated error has not halved over
     * this many consecutive splits -- the Automatic cascade's bisection stage
     * (ni_rules_mpfr_auto_bisect), whose integrand may carry noise above the
     * goal (an inner NIntegrate) that no subdivision can get under */
    long          stall_splits;
} NrCfg;

static NrKind nr_kind_of(NiRuleKind k) {
    switch (k) {
    case NI_RULE_LK: return NR_LOBATTO_KRONROD;
    case NI_RULE_CC: return NR_CLENSHAW_CURTIS;
    case NI_RULE_NC: return NR_NEWTON_COTES;
    default:         return NR_GAUSS_KRONROD;
    }
}

/* "Points" -> Automatic.  At machine precision 5 (11 Gauss-Kronrod nodes);
 * at WorkingPrecision -> d a rule of degree about d, since a fixed-order rule
 * needs ever more panels per digit: 10^-50 from the 5-point Clenshaw-Curtis
 * pair takes ~10^8 panels of a smooth integrand, from a degree-50 rule a few.
 * Gauss-Kronrod and Lobatto-Kronrod are exact to degree ~3n, Clenshaw-Curtis
 * to n - 1.  Newton-Cotes keeps 5 (Boole's rule, Simpson's embedded: with 3
 * points the embedded trapezoidal rule makes every estimate first order), at
 * any precision: its weights grow with n. */
static int nr_auto_points(const NiOpts* o, NrKind kind) {
    if (kind == NR_NEWTON_COTES) return 5;
    if (!o->prec_mpfr) return NR_POINTS_DEFAULT;
    double d = ni_wp_digits(o);
    int n = (kind == NR_CLENSHAW_CURTIS) ? (int)ceil(d) + 1 : (int)ceil(d / 3.0) + 2;
    if (n < NR_POINTS_DEFAULT) n = NR_POINTS_DEFAULT;
    if (n > nr_points_max(kind)) n = nr_points_max(kind);
    return n;
}

static void nr_cfg_from_opts(const NiOpts* o, NrCfg* c) {
    const NiRuleSpec* rs = &o->rs;
    c->kind = nr_kind_of(rs->rule);
    c->points = rs->points > 0 ? rs->points : nr_auto_points(o, c->kind);
    c->strategy = rs->strategy;
    c->handler = rs->handler;
    c->sing_depth = rs->sing_depth >= 0 ? rs->sing_depth : NR_SING_DEPTH_AUTO;
    c->max_err_incr = rs->max_err_incr == INT_MAX ? -1
                    : rs->max_err_incr >= 0 ? rs->max_err_incr : NR_MAX_ERR_INCR_AUTO;
    c->partitioning = rs->partitioning >= 2 ? rs->partitioning : NR_PARTITIONING_AUTO;
    int max_subdiv; long max_eval;
    ni_gk_budget(o, &max_subdiv, &max_eval);
    c->max_split = max_subdiv;
    c->max_eval = max_eval;
    int r = o->max_recursion;
    c->max_depth = r >= 0 ? r
                 : (rs->strategy == NI_STRAT_LOCAL ? NR_LOCAL_MAX_DEPTH_AUTO : NR_MAX_DEPTH_AUTO);
    /* the local strategy's refinements are bounded by depth, its total by
     * the evaluation budget */
    if (rs->strategy == NI_STRAT_LOCAL && r < 0) c->max_split = NI_GK_MAX_SUBDIV;
    /* Automatic: the Gauss-Kronrod subdivision budget is a sample budget
     * (NR_AUTO_SAMPLES), so a rule of few nodes per panel gets as many
     * samples as one of many, not five times fewer */
    if (r < 0 && rs->strategy == NI_STRAT_GLOBAL) {
        const NrRule* R = nr_rule_get(c->kind, c->points, 0);
        long by_samples = R ? NR_AUTO_SAMPLES / R->m : 0;
        if (by_samples > c->max_split) c->max_split = by_samples;
    }
    int mr = o->min_recursion > 20 ? 20 : o->min_recursion;
    c->init_panels = mr > 0 ? (1 << mr) : 1;
    c->de_levels = ni_de_levels(o);
    c->reltol = 0.0; c->abstol = 0.0;
    c->raw_err = false;
    c->lost = NULL;
    c->stall_splits = 0;
}

/* ------------------------------------------------------------------ *
 *  The panel interface and the strategies                             *
 * ------------------------------------------------------------------ */

typedef struct {
    void* st;
    /* Split panel idx into k equal parts and evaluate them: the first part
     * replaces idx, the others are appended; kids[0..k-1] receive their
     * indices.  false: allocation failed. */
    bool   (*split)(void* st, int idx, int k, int* kids);
    /* Apply handler h to panel idx; true (value and error replaced) when it
     * converged. */
    bool   (*handle)(void* st, int idx, NiSingHandler h);
    double (*err)(void* st, int idx);
    bool   (*splittable)(void* st, int idx);
    void   (*ends)(void* st, int idx, bool* lo, bool* hi);
    double (*frac)(void* st, int idx);       /* width / range width        */
    double (*total_mag)(void* st);           /* |sum of the panel values|  */
    long   (*nev)(void* st);
    int    (*count)(void* st);
} NrBackend;

typedef enum { NR_ST_CONV = 0, NR_ST_NOCONV, NR_ST_EINCR } NrStatus;

#define NR_F_TRIED 1    /* the handler was tried (and failed) here or above */
#define NR_F_DONE  2    /* no further refinement                            */

typedef struct {
    int* depth;
    unsigned char* flags;
    int cap;
} NrMeta;

static bool nr_meta_grow(NrMeta* m, int n) {
    if (n <= m->cap) return true;
    int nc = m->cap ? m->cap : 64;
    while (nc < n) nc *= 2;
    int* d = realloc(m->depth, sizeof(int) * (size_t)nc);
    if (!d) return false;
    m->depth = d;
    unsigned char* f = realloc(m->flags, (size_t)nc);
    if (!f) return false;
    m->flags = f;
    for (int i = m->cap; i < nc; i++) { m->depth[i] = 0; m->flags[i] = 0; }
    m->cap = nc;
    return true;
}

/* The summed error: finite part plus a count of infinite (unevaluable)
 * panels, so a panel's infinite error leaves and enters it exactly. */
typedef struct { double fin; int ninf; } NrErr;
static void nr_err_add(NrErr* e, double v, int sgn) {
    if (!isfinite(v)) e->ninf += sgn;
    else e->fin += sgn * v;
}
static double nr_err_val(const NrErr* e) { return e->ninf > 0 ? INFINITY : (e->fin > 0 ? e->fin : 0.0); }
static void nr_err_recompute(NrErr* e, const NrBackend* B) {
    e->fin = 0.0; e->ninf = 0;
    int n = B->count(B->st);
    for (int i = 0; i < n; i++) nr_err_add(e, B->err(B->st, i), 1);
}

/* Max-heap of panel indices by error. */
typedef struct { int* a; int n, cap; const NrBackend* B; } NrHeap;
static bool nr_heap_push(NrHeap* h, int idx) {
    if (h->n == h->cap) {
        int nc = h->cap ? 2 * h->cap : 64;
        int* na = realloc(h->a, sizeof(int) * (size_t)nc);
        if (!na) return false;
        h->a = na; h->cap = nc;
    }
    int i = h->n++;
    h->a[i] = idx;
    double e = h->B->err(h->B->st, idx);
    while (i > 0) {
        int p = (i - 1) / 2;
        if (!(h->B->err(h->B->st, h->a[p]) < e)) break;
        h->a[i] = h->a[p]; h->a[p] = idx; i = p;
    }
    return true;
}
static int nr_heap_pop(NrHeap* h) {
    int top = h->a[0];
    int last = h->a[--h->n];
    if (h->n > 0) {
        int i = 0;
        h->a[0] = last;
        double e = h->B->err(h->B->st, last);
        for (;;) {
            int l = 2 * i + 1, r = l + 1, m = i;
            double em = e;
            if (l < h->n) { double el = h->B->err(h->B->st, h->a[l]); if (el > em) { m = l; em = el; } }
            if (r < h->n) { double er = h->B->err(h->B->st, h->a[r]); if (er > em) { m = r; } }
            if (m == i) break;
            h->a[i] = h->a[m]; h->a[m] = last; i = m;
        }
    }
    return top;
}

/* Try the singularity handler on panel idx: when it applies (an end of the
 * range, deep enough, not yet tried here) and converges.  The summed error
 * is updated. */
static bool nr_try_handler(const NrBackend* B, const NrCfg* cfg, NrMeta* M, int idx,
                           NrErr* te) {
    if (cfg->handler == NI_SH_NONE || (M->flags[idx] & NR_F_TRIED)
        || M->depth[idx] < cfg->sing_depth)
        return false;
    bool lo, hi;
    B->ends(B->st, idx, &lo, &hi);
    if (!lo && !hi) return false;
    M->flags[idx] |= NR_F_TRIED;
    double e0 = B->err(B->st, idx);
    if (!B->handle(B->st, idx, cfg->handler)) return false;
    nr_err_add(te, e0, -1);
    nr_err_add(te, B->err(B->st, idx), 1);
    M->flags[idx] |= NR_F_DONE;
    return true;
}

static bool nr_split(const NrBackend* B, const NrCfg* cfg, NrMeta* M, int idx,
                     NrErr* te, int* kids) {
    int k = cfg->partitioning;
    double e0 = B->err(B->st, idx);
    int d = M->depth[idx];
    unsigned char fl = M->flags[idx] & NR_F_TRIED;
    if (!nr_meta_grow(M, B->count(B->st) + k)) return false;
    if (!B->split(B->st, idx, k, kids)) return false;
    nr_err_add(te, e0, -1);
    for (int j = 0; j < k; j++) {
        M->depth[kids[j]] = d + 1;
        M->flags[kids[j]] = fl;
        nr_err_add(te, B->err(B->st, kids[j]), 1);
    }
    return true;
}

static bool nr_budget_left(const NrBackend* B, const NrCfg* cfg, long nsplit) {
    if (nsplit >= cfg->max_split) return false;
    if (cfg->max_eval > 0 && B->nev(B->st) >= cfg->max_eval) return false;
    return true;
}

static NrStatus nr_global(const NrBackend* B, const NrCfg* cfg) {
    NrMeta M = { NULL, NULL, 0 };
    NrHeap H = { NULL, 0, 0, B };
    NrErr te = { 0.0, 0 };
    int n0 = B->count(B->st);
    NrStatus st = NR_ST_NOCONV;
    int* kids = malloc(sizeof(int) * (size_t)cfg->partitioning);
    if (!kids || !nr_meta_grow(&M, n0)) goto out;
    for (int i = 0; i < n0; i++) {
        nr_err_add(&te, B->err(B->st, i), 1);
        if (!nr_heap_push(&H, i)) goto out;
    }
    double prev = nr_err_val(&te);
    long nsplit = 0, incr = 0, iter = 0;
    double best = prev;
    long best_at = 0;
    for (;;) {
        if (++iter % NR_RECOMPUTE_EVERY == 0) nr_err_recompute(&te, B);
        double tol = fmax(cfg->abstol, cfg->reltol * B->total_mag(B->st));
        double cur = nr_err_val(&te);
        if (cur <= tol) { st = NR_ST_CONV; break; }
        if (H.n == 0 || !nr_budget_left(B, cfg, nsplit)) break;
        int idx = nr_heap_pop(&H);
        if (!nr_try_handler(B, cfg, &M, idx, &te)) {
            if (M.depth[idx] >= cfg->max_depth || !B->splittable(B->st, idx)) {
                M.flags[idx] |= NR_F_DONE;
                continue;
            }
            if (!nr_split(B, cfg, &M, idx, &te, kids)) break;
            nsplit++;
            bool pushed = true;
            for (int j = 0; j < cfg->partitioning && pushed; j++)
                pushed = nr_heap_push(&H, kids[j]);
            if (!pushed) break;
        }
        double now = nr_err_val(&te);
        if (isfinite(now) && isfinite(prev) && now > prev * (1.0 + 1e-12)) {
            incr++;
            if (cfg->max_err_incr >= 0 && incr > cfg->max_err_incr) {
                if (now <= fmax(cfg->abstol, cfg->reltol * B->total_mag(B->st)))
                    st = NR_ST_CONV;
                else
                    st = NR_ST_EINCR;
                break;
            }
        }
        prev = now;
        if (cfg->stall_splits > 0) {
            if (isfinite(now) && (!isfinite(best) || now < 0.5 * best)) { best = now; best_at = nsplit; }
            else if (nsplit - best_at > cfg->stall_splits) break;      /* stalled */
        }
    }
out:
    free(kids);
    free(H.a);
    free(M.depth);
    free(M.flags);
    return st;
}

static NrStatus nr_local(const NrBackend* B, const NrCfg* cfg) {
    NrMeta M = { NULL, NULL, 0 };
    NrErr te = { 0.0, 0 };
    int n0 = B->count(B->st);
    int* stack = NULL;
    int sn = 0, scap = 0;
    bool conv = true;
    int* kids = malloc(sizeof(int) * (size_t)cfg->partitioning);
    if (!kids || !nr_meta_grow(&M, n0)) { conv = false; goto out; }
    /* the tolerance from the first estimate over the whole range */
    double tol = fmax(cfg->abstol, cfg->reltol * B->total_mag(B->st));
    for (int i = 0; i < n0; i++) nr_err_add(&te, B->err(B->st, i), 1);
    scap = n0 + 64;
    stack = malloc(sizeof(int) * (size_t)scap);
    if (!stack) { conv = false; goto out; }
    for (int i = n0 - 1; i >= 0; i--) stack[sn++] = i;
    long nsplit = 0;
    while (sn > 0) {
        int idx = stack[--sn];
        if (B->err(B->st, idx) <= tol * B->frac(B->st, idx)) continue;
        /* a handled panel converged to the run's relative goal on its own
         * value: its share of the width says nothing about its share of the
         * integral, which at a singular end is most of it */
        if (nr_try_handler(B, cfg, &M, idx, &te)) continue;
        if (M.depth[idx] >= cfg->max_depth || !B->splittable(B->st, idx)
            || !nr_budget_left(B, cfg, nsplit)) {
            conv = false;
            continue;
        }
        if (!nr_split(B, cfg, &M, idx, &te, kids)) { conv = false; break; }
        nsplit++;
        if (sn + cfg->partitioning > scap) {
            scap = 2 * scap + cfg->partitioning;
            int* ns = realloc(stack, sizeof(int) * (size_t)scap);
            if (!ns) { conv = false; break; }
            stack = ns;
        }
        for (int j = cfg->partitioning - 1; j >= 0; j--) stack[sn++] = kids[j];
    }
    /* the panels' errors may sum to within the tolerance after all */
    nr_err_recompute(&te, B);
    if (!conv && nr_err_val(&te) <= fmax(cfg->abstol, cfg->reltol * B->total_mag(B->st)))
        conv = true;
out:
    free(kids);
    free(stack);
    free(M.depth);
    free(M.flags);
    return conv ? NR_ST_CONV : NR_ST_NOCONV;
}

static NrStatus nr_run(const NrBackend* B, const NrCfg* cfg) {
    return cfg->strategy == NI_STRAT_LOCAL ? nr_local(B, cfg) : nr_global(B, cfg);
}

/* QUADPACK's error scaling of |K - G| by the rule's smoothness gauge
 * resasc, with the roundoff floor 50 eps resabs. */
static double nr_scale_err(double err, double resasc, double resabs, double eps) {
    if (!isfinite(resasc) || !isfinite(resabs)) return err;
    if (resasc != 0.0 && err != 0.0) {
        double r = 200.0 * err / resasc;
        err = resasc * (r < 1.0 ? pow(r, 1.5) : 1.0);
    }
    if (resabs > DBL_MIN / (50.0 * eps)) {
        double fl = 50.0 * eps * resabs;
        if (fl > err) err = fl;
    }
    return err;
}

/* The NIntegrate::eincr diagnostic. */
static void nr_warn_eincr(int max_incr, double val, double err) {
    ni_warn("eincr", "The global error of the strategy GlobalAdaptive has "
            "increased more than %d times. The global error is expected to "
            "decrease monotonically after a number of integrand evaluations. "
            "Suspect one of the following: the working precision is "
            "insufficient for the specified precision goal; the integrand is "
            "highly oscillatory or it is not a (piecewise) smooth function; or "
            "the true value of the integral is 0. Increasing the value of the "
            "GlobalAdaptive option MaxErrorIncreases might lead to a convergent "
            "numerical integration. NIntegrate obtained %.10g and %.6g for the "
            "integral and error estimates.", max_incr, val, err);
}

/* ------------------------------------------------------------------ *
 *  Machine backend                                                    *
 * ------------------------------------------------------------------ */

typedef struct { double a, b; double _Complex v; double err; } NrMPanel;

typedef struct {
    GkSampleMachine f; void* fc;
    const NrRule* R;
    const NrCfg* cfg;
    double A, B;                  /* the range: the ends a handler may take */
    NrMPanel* p; int n, cap;
    long nev, ngood;
    double _Complex* fv;          /* sample scratch (R->m)                  */
} NrMach;

static void nrm_eval(NrMach* S, NrMPanel* P) {
    const NrRule* R = S->R;
    double a = P->a, b = P->b;
    double c = 0.5 * (a + b), h = 0.5 * (b - a);
    double _Complex K = 0.0, G = 0.0;
    double resabs = 0.0;
    bool bad = false;
    for (int i = 0; i < R->m; i++) {
        double x = c + h * R->x[i];
        if (R->x[i] == -1.0) x = a;
        else if (R->x[i] == 1.0) x = b;
        double _Complex v;
        S->nev++;
        if (!S->f(S->fc, x, &v) || !isfinite(creal(v)) || !isfinite(cimag(v))) {
            v = 0.0; bad = true;
        } else S->ngood++;
        S->fv[i] = v;
        K += R->w[i] * v;
        G += R->we[i] * v;
        resabs += R->w[i] * cabs(v);
    }
    double ah = fabs(h);
    double _Complex mean = 0.5 * K;   /* K/2 is the mean of f on [-1, 1] */
    double resasc = 0.0;
    for (int i = 0; i < R->m; i++) resasc += R->w[i] * cabs(S->fv[i] - mean);
    K *= h; G *= h;
    double err = S->cfg->raw_err ? cabs(K - G)
               : nr_scale_err(cabs(K - G), resasc * ah, resabs * ah, DBL_EPSILON);
    P->v = K;
    P->err = bad ? INFINITY : err;
}

static bool nrm_split(void* st, int idx, int k, int* kids) {
    NrMach* S = (NrMach*)st;
    if (S->n + k - 1 > S->cap) {
        int nc = S->cap * 2 + k;
        NrMPanel* np = realloc(S->p, sizeof(NrMPanel) * (size_t)nc);
        if (!np) return false;
        S->p = np; S->cap = nc;
    }
    double a = S->p[idx].a, b = S->p[idx].b;
    for (int j = 0; j < k; j++) {
        int t = (j == 0) ? idx : S->n++;
        kids[j] = t;
        S->p[t].a = (j == 0) ? a : a + (b - a) * j / k;
        S->p[t].b = (j == k - 1) ? b : a + (b - a) * (j + 1) / k;
        nrm_eval(S, &S->p[t]);
    }
    return true;
}

static double nrm_err(void* st, int idx) { return ((NrMach*)st)->p[idx].err; }
static bool nrm_splittable(void* st, int idx) {
    NrMach* S = (NrMach*)st;
    double a = S->p[idx].a, b = S->p[idx].b;
    double m = 0.5 * (a + b);
    return m > a && m < b && (b - a) > 8.0 * DBL_EPSILON * fmax(fabs(a), fabs(b));
}
static void nrm_ends(void* st, int idx, bool* lo, bool* hi) {
    NrMach* S = (NrMach*)st;
    *lo = S->p[idx].a == S->A;
    *hi = S->p[idx].b == S->B;
}
static double nrm_frac(void* st, int idx) {
    NrMach* S = (NrMach*)st;
    return (S->p[idx].b - S->p[idx].a) / (S->B - S->A);
}
static double nrm_total_mag(void* st) {
    NrMach* S = (NrMach*)st;
    double _Complex t = 0.0;
    for (int i = 0; i < S->n; i++) t += S->p[i].v;
    return cabs(t);
}
static long nrm_nev(void* st) { return ((NrMach*)st)->nev; }
static int nrm_count(void* st) { return ((NrMach*)st)->n; }
static bool nrm_handle(void* st, int idx, NiSingHandler h);

static const NrRule* nr_rule_for(const NrCfg* cfg, long bits) {
    return nr_rule_get(cfg->kind, cfg->points, bits);
}

/* ∫_a^b f by the configured strategy at machine precision.  have: some sample
 * was numeric. */
static NrStatus nr_integrate_machine(GkSampleMachine f, void* fc, double a, double b,
                                     const NrCfg* cfg, double _Complex* val,
                                     double* err, bool* have, long* nev) {
    *val = 0.0; *err = INFINITY; *have = false;
    const NrRule* R = nr_rule_for(cfg, 0);
    if (!R) return NR_ST_NOCONV;
    NrMach S;
    S.f = f; S.fc = fc; S.R = R; S.cfg = cfg; S.A = a; S.B = b;
    S.nev = 0; S.ngood = 0;
    int n0 = cfg->init_panels;
    S.cap = n0 + 64;
    S.p = malloc(sizeof(NrMPanel) * (size_t)S.cap);
    S.fv = malloc(sizeof(double _Complex) * (size_t)R->m);
    S.n = n0;
    for (int i = 0; i < n0; i++) {
        S.p[i].a = (i == 0) ? a : a + (b - a) * i / n0;
        S.p[i].b = (i == n0 - 1) ? b : a + (b - a) * (i + 1) / n0;
        nrm_eval(&S, &S.p[i]);
    }
    NrBackend B = { &S, nrm_split, nrm_handle, nrm_err, nrm_splittable, nrm_ends,
                    nrm_frac, nrm_total_mag, nrm_nev, nrm_count };
    NrStatus st = nr_run(&B, cfg);
    double _Complex t = 0.0;
    double e = 0.0;
    for (int i = 0; i < S.n; i++) { t += S.p[i].v; e += S.p[i].err; }
    *val = t; *err = e;
    *have = S.ngood > 0;
    if (nev) *nev += S.nev;
    free(S.p);
    free(S.fv);
    return st;
}

/* The singularity transformations, as samplers over t in [0, 1]. */
typedef struct {
    GkSampleMachine f; void* fc;
    double p, q;       /* the panel                                 */
    int side;          /* IMT: +1 singular at p, -1 singular at q   */
    bool sidi;
} NrMap;

/* Sidi's map at s in [0, 1/2]: psi(s) = I(pi s)/I(pi), I(u) the integral of
 * sin^4 over [0, u], with I(pi) = 3 pi/8.  The closed form
 * 3u/8 - sin(2u)/4 + sin(4u)/32 cancels to ~u^5/5 near 0 (all its digits lost
 * below u ~ 1e-3), so there the series of sin^4 v = (3 - 4 cos 2v + cos 4v)/8
 * is integrated term by term:
 *   I(u) = sum_{k>=2} (-1)^k (16^k - 4^(k+1)) u^(2k+1) / (8 (2k)! (2k+1)). */
static double nr_sidi_psi(double s) {
    double u = M_PI * s, Iu;
    if (u >= 1.0) {
        Iu = 3.0 * u / 8.0 - sin(2.0 * u) / 4.0 + sin(4.0 * u) / 32.0;
    } else {
        double u2 = u * u;
        double A = 256.0 * u2 * u2 * u / 24.0;     /* 16^2 u^5 / 4! */
        double B = 64.0 * u2 * u2 * u / 24.0;      /* 4^3 u^5 / 4!  */
        Iu = 0.0;
        for (int k = 2; k < 60; k++) {
            double term = (A - B) / (8.0 * (2 * k + 1));
            Iu += (k & 1) ? -term : term;
            if (fabs(term) <= 1e-18 * fabs(Iu)) break;
            A *= 16.0 * u2 / ((2.0 * k + 1.0) * (2.0 * k + 2.0));
            B *= 4.0 * u2 / ((2.0 * k + 1.0) * (2.0 * k + 2.0));
        }
    }
    return Iu / (3.0 * M_PI / 8.0);
}

/* The abscissa and dx/dt of a handler map at t: IMT x = p + L e^(1 - 1/t)
 * from the singular end p (or q - L e^(1 - 1/t) from q); SidiSin
 * x = p + L psi(t), formed from the nearer end (psi(1 - s) = 1 - psi(s)) so the
 * distance to it keeps its digits.  false: the node is on an end (its weight
 * is below the resolution of the distance), contributing 0. */
static bool nr_map_point(const NrMap* m, double t, double* x, double* dx) {
    double L = m->q - m->p;
    if (m->sidi) {
        bool near_q = t > 0.5;
        double s = near_q ? 1.0 - t : t;
        double sn = sin(M_PI * s);
        *dx = L * (8.0 / 3.0) * sn * sn * sn * sn;
        double d = L * nr_sidi_psi(s);
        *x = near_q ? m->q - d : m->p + d;
        return *dx != 0.0 && *x != (near_q ? m->q : m->p);
    }
    if (!(t > 0.0)) return false;
    double phi = exp(1.0 - 1.0 / t);
    *dx = L * phi / (t * t);
    *x = m->side > 0 ? m->p + L * phi : m->q - L * phi;
    return *dx != 0.0 && *x != (m->side > 0 ? m->p : m->q);
}

static bool nr_map_sample(void* vp, double t, double _Complex* out) {
    NrMap* m = (NrMap*)vp;
    double x, dx;
    if (!nr_map_point(m, t, &x, &dx)) { *out = 0.0; return true; }
    double _Complex v;
    if (!m->f(m->fc, x, &v) || !isfinite(creal(v)) || !isfinite(cimag(v))) return false;
    *out = v * dx;
    return true;
}

/* Whether the double resolves the integral at the end e of a handled panel.
 * Every handler samples ever closer to a singular end, and in double the
 * distance to an end e != 0 bottoms out at an ulp of e: the sliver below it
 * is never sampled, and for (1 - x)^(-2/3) on [0, 1] it holds 1.2e-5 of the
 * integral, which every rule then silently drops (so does any rule on
 * 1/Sqrt[x - 1/4] from 1/4: 2e-8).  The sliver's share is estimated by
 * |f| at the nearest double times its width; when it is not negligible
 * against the panel, the machine pass is not to be trusted. */
static bool nrm_end_resolved(NrMach* S, double e, double inward, double panel, double tol) {
    double x = nextafter(e, inward);
    double _Complex v;
    S->nev++;
    if (!S->f(S->fc, x, &v)) return true;          /* nothing to judge by */
    double m = cabs(v) * fabs(x - e);
    if (!isfinite(m)) return false;
    return m <= NR_HANDLER_TOL_FACTOR * tol * fmax(panel, DBL_MIN);
}

/* tanh-sinh on [a, b] at machine precision, for the "DoubleExponential"
 * singularity handler.  The abscissa x = a + L s(u), s(u) = 1/(1 + e^(-pi sinh u)),
 * is formed from the nearer end -- a + L s(u) for u <= 0, b - L s(-u) for
 * u > 0 -- so its distance to that end, L/(1 + e^(pi sinh|u|)), keeps every
 * digit; forming it as a + L (1 + tanh(...))/2 cancels to nothing within
 * ~1e-16 L of a, which near x^-0.9 at 0 is where most of the integral is.
 * Weight L pi cosh(u) s(u) s(-u).  The step is halved until two levels agree
 * to reltol (from the third on).  A side stops where its terms vanish, or at
 * a node the double cannot separate from the end. */
static double _Complex nr_ts_side(GkSampleMachine f, void* fc, double a, double b,
                                  double h, int k0, int dk, long* nev, bool* bad) {
    double L = b - a;
    double _Complex sum = 0.0;
    for (int sgn = -1; sgn <= 1; sgn += 2) {
        int small = 0;
        for (int k = k0; ; k += dk) {
            double u = sgn * k * h;
            double au = fabs(u);
            if (au > 7.0) break;
            double sh = sinh(au);
            double q = 1.0 / (1.0 + exp(M_PI * sh));    /* distance / L */
            double w = L * M_PI * cosh(au) * q * (1.0 - q);
            if (!(q > 0.0) || !(w > 0.0)) break;
            double x = (u <= 0.0) ? a + L * q : b - L * q;
            if (x <= a || x >= b) break;
            double _Complex v;
            (*nev)++;
            if (!f(fc, x, &v) || !isfinite(creal(v)) || !isfinite(cimag(v))) {
                /* in the bulk the integrand has no value: no estimate; in a
                 * tail, the end of that side */
                if (q > 1e-3) *bad = true;
                break;
            }
            double _Complex t = w * v;
            sum += t;
            if (au > 2.0 && cabs(t) <= 1e-20 * cabs(sum)) {
                if (++small >= 2) break;
            } else small = 0;
        }
    }
    return sum;
}

static bool nr_ts_machine(GkSampleMachine f, void* fc, double a, double b, double reltol,
                          int levels, double _Complex* val, double* err, long* nev) {
    bool bad = false;
    double h = 1.0;
    /* level 0: u = 0, +-1, +-2, ... */
    double _Complex S = 0.0, v0;
    (*nev)++;
    if (f(fc, 0.5 * (a + b), &v0) && isfinite(creal(v0)) && isfinite(cimag(v0)))
        S = (b - a) * M_PI * 0.25 * v0;                  /* cosh 0 = 1, s = 1/2 */
    else
        bad = true;
    S += nr_ts_side(f, fc, a, b, h, 1, 1, nev, &bad);
    double _Complex In = h * S, Ip = In;
    bool conv = false;
    double d = INFINITY;
    for (int lev = 1; lev <= levels && !bad; lev++) {
        h *= 0.5;
        /* the new nodes: odd multiples of h */
        S += nr_ts_side(f, fc, a, b, h, 1, 2, nev, &bad);
        Ip = In;
        In = h * S;
        d = cabs(In - Ip);
        if (lev >= 3 && d <= reltol * cabs(In)) { conv = true; break; }
    }
    *val = In;
    *err = d;
    return conv && !bad;
}

static bool nrm_handle(void* st, int idx, NiSingHandler h) {
    NrMach* S = (NrMach*)st;
    NrMPanel* P = &S->p[idx];
    double tol = S->cfg->reltol > 0.0 ? S->cfg->reltol : NI_MACHINE_MIN_RELTOL;
    if (S->cfg->lost && !*S->cfg->lost) {
        bool lo, hi;
        nrm_ends(st, idx, &lo, &hi);
        double mag = cabs(P->v);
        if ((lo && !nrm_end_resolved(S, P->a, P->b, mag, tol))
            || (hi && !nrm_end_resolved(S, P->b, P->a, mag, tol)))
            *S->cfg->lost = true;
    }
    /* Automatic: IMT, which keeps every node clear of the singular end, then
     * the double-exponential rule */
    if (h == NI_SH_AUTO) return nrm_handle(st, idx, NI_SH_IMT) || nrm_handle(st, idx, NI_SH_DE);
    if (h == NI_SH_DE) {
        double _Complex v; double e;
        bool conv = nr_ts_machine(S->f, S->fc, P->a, P->b, tol, S->cfg->de_levels,
                                  &v, &e, &S->nev);
        if (!conv || !isfinite(creal(v)) || !isfinite(cimag(v))) return false;
        /* converged: the levels agreed to tol */
        if (e > tol * cabs(v)) e = tol * cabs(v);
        P->v = v; P->err = e;
        return true;
    }
    /* IMT (one end at a time) and SidiSin: the transformed panel integrated
     * by the same rule, globally adaptive, no handler of its own */
    NrCfg sub = *S->cfg;
    sub.handler = NI_SH_NONE;
    sub.strategy = NI_STRAT_GLOBAL;
    sub.max_split = NR_HANDLER_MAX_SPLIT;
    sub.max_err_incr = -1;
    sub.init_panels = 1;
    sub.abstol = S->cfg->abstol;
    sub.raw_err = true;
    sub.lost = NULL;
    sub.reltol = fmax(S->cfg->reltol * NR_HANDLER_TOL_FACTOR, NI_MACHINE_MIN_RELTOL);
    bool lo, hi;
    nrm_ends(st, idx, &lo, &hi);
    double _Complex total = 0.0;
    double etot = 0.0;
    NrMap m;
    m.f = S->f; m.fc = S->fc; m.sidi = (h == NI_SH_SIDISIN);
    int pieces = (!m.sidi && lo && hi) ? 2 : 1;
    for (int k = 0; k < pieces; k++) {
        double mid = 0.5 * (P->a + P->b);
        m.p = (pieces == 2 && k == 1) ? mid : P->a;
        m.q = (pieces == 2 && k == 0) ? mid : P->b;
        m.side = (pieces == 2) ? (k == 0 ? 1 : -1) : (lo ? 1 : -1);
        double _Complex v; double e; bool have;
        NrStatus s = nr_integrate_machine(nr_map_sample, &m, 0.0, 1.0, &sub,
                                          &v, &e, &have, &S->nev);
        if (s != NR_ST_CONV || !have) return false;
        total += v; etot += e;
    }
    P->v = total; P->err = etot;
    return true;
}

/* ∫_a^b f under the options' rule method at machine precision.  *lost
 * (when non-NULL) reports a singular end the double could not resolve. */
static NiAtt nr_machine(GkSampleMachine f, void* fc, double a, double b, const NiOpts* o,
                        bool* lost) {
    NiAtt out = { false, false, 0.0, INFINITY };
    NrCfg cfg;
    nr_cfg_from_opts(o, &cfg);
    ni_machine_tols(o, &cfg.reltol, &cfg.abstol);
    cfg.lost = lost;
    if (b == a) { out.have = true; out.conv = true; out.err = 0.0; return out; }
    double _Complex v; double e; bool have;
    long nev = 0;
    NrStatus st = nr_integrate_machine(f, fc, a, b, &cfg, &v, &e, &have, &nev);
    out.have = have && isfinite(creal(v)) && isfinite(cimag(v));
    out.val = v;
    out.err = e;
    out.conv = (st == NR_ST_CONV);
    /* the verdict for the goal message (ni_warn_goal): an adaptive strategy
     * stops short only at its budget -- MaxPoints (maxp) when that was given
     * and spent, else its subdivision / depth budget (ncvb) */
    if (st == NR_ST_NOCONV && out.have) {
        if (o->max_points > 0 && nev >= o->max_points)
            ni_note_fail(o->cx, NI_FAIL_MAXP, nev, NAN, NULL);
        else
            ni_note_fail(o->cx, NI_FAIL_NCVB, cfg.max_depth, NAN, NULL);
    }
    if (st == NR_ST_EINCR && out.have) {
        nr_warn_eincr(cfg.max_err_incr, creal(v) != 0.0 || cimag(v) == 0.0 ? creal(v) : cimag(v), e);
        /* eincr is this run's diagnostic: the generic goal warning would only
         * repeat it */
        out.conv = true;
    }
    return out;
}

NiAtt ni_rules_core_finite(NiCtx* ctx, double a, double b, const NiOpts* o) {
    bool lost = false;
    NiAtt r = nr_machine(ni_sample_machine, ctx, a, b, o, &lost);
    /* a singular end beyond the double's resolution: the pass is re-run at
     * machine-equivalent MPFR precision, where the distance to the end keeps
     * its digits (as for a sample beyond the double range, NiContext.beyond) */
    if (lost && ctx->spec.mode == NUMERIC_MODE_MACHINE && !ctx->cx->escalated)
        ctx->cx->beyond = true;
    return r;
}

/* ------------------------------------------------------------------ *
 *  MPFR backend                                                       *
 * ------------------------------------------------------------------ */
#ifdef USE_MPFR

typedef struct { mpfr_t a, b, re, im; double err; } NrPPanel;

typedef struct {
    DeQuadSampleMPFR f; void* fc;
    const NrRule* R;
    const NrCfg* cfg;
    long bits;
    mpfr_t A, B;
    NrPPanel* p; int n, cap;
    long nev, ngood;
    double _Complex* fd;         /* the samples as doubles (error gauge)   */
    mpfr_t c, h, x, vr, vi, Kr, Ki, Gr, Gi, t;
} NrMp;

static void nrp_panel_init(NrMp* S, NrPPanel* P) {
    mpfr_inits2((mpfr_prec_t)S->bits, P->a, P->b, P->re, P->im, (mpfr_ptr)0);
    P->err = INFINITY;
}

static void nrp_eval(NrMp* S, NrPPanel* P) {
    const NrRule* R = S->R;
    mpfr_add(S->c, P->a, P->b, MPFR_RNDN); mpfr_div_2ui(S->c, S->c, 1, MPFR_RNDN);
    mpfr_sub(S->h, P->b, P->a, MPFR_RNDN); mpfr_div_2ui(S->h, S->h, 1, MPFR_RNDN);
    mpfr_set_zero(S->Kr, 1); mpfr_set_zero(S->Ki, 1);
    mpfr_set_zero(S->Gr, 1); mpfr_set_zero(S->Gi, 1);
    double resabs = 0.0;
    bool bad = false;
    for (int i = 0; i < R->m; i++) {
        if (R->x[i] == -1.0) mpfr_set(S->x, P->a, MPFR_RNDN);
        else if (R->x[i] == 1.0) mpfr_set(S->x, P->b, MPFR_RNDN);
        else { mpfr_mul(S->x, S->h, R->mx[i], MPFR_RNDN); mpfr_add(S->x, S->x, S->c, MPFR_RNDN); }
        S->nev++;
        if (!S->f(S->fc, S->x, S->vr, S->vi)
            || !mpfr_number_p(S->vr) || !mpfr_number_p(S->vi)) {
            mpfr_set_zero(S->vr, 1); mpfr_set_zero(S->vi, 1);
            bad = true;
        } else S->ngood++;
        S->fd[i] = mpfr_get_d(S->vr, MPFR_RNDN) + I * mpfr_get_d(S->vi, MPFR_RNDN);
        mpfr_mul(S->t, S->vr, R->mw[i], MPFR_RNDN); mpfr_add(S->Kr, S->Kr, S->t, MPFR_RNDN);
        mpfr_mul(S->t, S->vi, R->mw[i], MPFR_RNDN); mpfr_add(S->Ki, S->Ki, S->t, MPFR_RNDN);
        if (R->we[i] != 0.0) {
            mpfr_mul(S->t, S->vr, R->mwe[i], MPFR_RNDN); mpfr_add(S->Gr, S->Gr, S->t, MPFR_RNDN);
            mpfr_mul(S->t, S->vi, R->mwe[i], MPFR_RNDN); mpfr_add(S->Gi, S->Gi, S->t, MPFR_RNDN);
        }
        resabs += R->w[i] * cabs(S->fd[i]);
    }
    double _Complex mean = 0.5 * (mpfr_get_d(S->Kr, MPFR_RNDN) + I * mpfr_get_d(S->Ki, MPFR_RNDN));
    double resasc = 0.0;
    for (int i = 0; i < R->m; i++) resasc += R->w[i] * cabs(S->fd[i] - mean);
    mpfr_mul(P->re, S->Kr, S->h, MPFR_RNDN);
    mpfr_mul(P->im, S->Ki, S->h, MPFR_RNDN);
    mpfr_mul(S->Gr, S->Gr, S->h, MPFR_RNDN);
    mpfr_mul(S->Gi, S->Gi, S->h, MPFR_RNDN);
    mpfr_sub(S->Gr, P->re, S->Gr, MPFR_RNDN);
    mpfr_sub(S->Gi, P->im, S->Gi, MPFR_RNDN);
    double raw = hypot(mpfr_get_d(S->Gr, MPFR_RNDN), mpfr_get_d(S->Gi, MPFR_RNDN));
    double ah = fabs(mpfr_get_d(S->h, MPFR_RNDN));
    double err = S->cfg->raw_err ? raw
               : nr_scale_err(raw, resasc * ah, resabs * ah, ldexp(1.0, -(int)S->bits));
    P->err = bad ? INFINITY : err;
}

static bool nrp_split(void* st, int idx, int k, int* kids) {
    NrMp* S = (NrMp*)st;
    if (S->n + k - 1 > S->cap) {
        int nc = S->cap * 2 + k;
        NrPPanel* np = realloc(S->p, sizeof(NrPPanel) * (size_t)nc);
        if (!np) return false;
        S->p = np; S->cap = nc;
    }
    mpfr_t a, w;
    mpfr_inits2((mpfr_prec_t)S->bits, a, w, (mpfr_ptr)0);
    mpfr_set(a, S->p[idx].a, MPFR_RNDN);
    mpfr_sub(w, S->p[idx].b, S->p[idx].a, MPFR_RNDN);
    mpfr_div_si(w, w, k, MPFR_RNDN);
    mpfr_t b0;
    mpfr_init2(b0, (mpfr_prec_t)S->bits);
    mpfr_set(b0, S->p[idx].b, MPFR_RNDN);
    for (int j = 0; j < k; j++) {
        int t = (j == 0) ? idx : S->n++;
        if (j > 0) nrp_panel_init(S, &S->p[t]);
        kids[j] = t;
        mpfr_mul_si(S->t, w, j, MPFR_RNDN);
        mpfr_add(S->p[t].a, a, S->t, MPFR_RNDN);
        if (j == 0) mpfr_set(S->p[t].a, a, MPFR_RNDN);
        if (j == k - 1) mpfr_set(S->p[t].b, b0, MPFR_RNDN);
        else {
            mpfr_mul_si(S->t, w, j + 1, MPFR_RNDN);
            mpfr_add(S->p[t].b, a, S->t, MPFR_RNDN);
        }
        nrp_eval(S, &S->p[t]);
    }
    mpfr_clears(a, w, b0, (mpfr_ptr)0);
    return true;
}

static double nrp_err(void* st, int idx) { return ((NrMp*)st)->p[idx].err; }
static bool nrp_splittable(void* st, int idx) {
    NrMp* S = (NrMp*)st;
    mpfr_sub(S->t, S->p[idx].b, S->p[idx].a, MPFR_RNDN);
    if (mpfr_zero_p(S->t)) return false;
    long ew = (long)mpfr_get_exp(S->t);
    long ea = mpfr_zero_p(S->p[idx].a) ? LONG_MIN : (long)mpfr_get_exp(S->p[idx].a);
    long eb = mpfr_zero_p(S->p[idx].b) ? LONG_MIN : (long)mpfr_get_exp(S->p[idx].b);
    long em = ea > eb ? ea : eb;
    return em == LONG_MIN || ew > em - S->bits + 8;
}
static void nrp_ends(void* st, int idx, bool* lo, bool* hi) {
    NrMp* S = (NrMp*)st;
    *lo = mpfr_equal_p(S->p[idx].a, S->A) != 0;
    *hi = mpfr_equal_p(S->p[idx].b, S->B) != 0;
}
static double nrp_frac(void* st, int idx) {
    NrMp* S = (NrMp*)st;
    mpfr_sub(S->t, S->p[idx].b, S->p[idx].a, MPFR_RNDN);
    mpfr_sub(S->x, S->B, S->A, MPFR_RNDN);
    mpfr_div(S->t, S->t, S->x, MPFR_RNDN);
    return mpfr_get_d(S->t, MPFR_RNDN);
}
static double nrp_total_mag(void* st) {
    NrMp* S = (NrMp*)st;
    mpfr_set_zero(S->Kr, 1); mpfr_set_zero(S->Ki, 1);
    for (int i = 0; i < S->n; i++) {
        mpfr_add(S->Kr, S->Kr, S->p[i].re, MPFR_RNDN);
        mpfr_add(S->Ki, S->Ki, S->p[i].im, MPFR_RNDN);
    }
    return hypot(mpfr_get_d(S->Kr, MPFR_RNDN), mpfr_get_d(S->Ki, MPFR_RNDN));
}
static long nrp_nev(void* st) { return ((NrMp*)st)->nev; }
static int nrp_count(void* st) { return ((NrMp*)st)->n; }
static bool nrp_handle(void* st, int idx, NiSingHandler h);

static NrStatus nr_integrate_mpfr(DeQuadSampleMPFR f, void* fc, mpfr_srcptr a, mpfr_srcptr b,
                                  const NrCfg* cfg, long bits, mpfr_t re, mpfr_t im,
                                  double* err, bool* have, long* nev) {
    mpfr_set_zero(re, 1); mpfr_set_zero(im, 1);
    *err = INFINITY; *have = false;
    const NrRule* R = nr_rule_for(cfg, bits);
    if (!R) return NR_ST_NOCONV;
    NrMp S;
    S.f = f; S.fc = fc; S.R = R; S.cfg = cfg; S.bits = bits;
    S.nev = 0; S.ngood = 0;
    mpfr_inits2((mpfr_prec_t)bits, S.A, S.B, S.c, S.h, S.x, S.vr, S.vi, S.Kr, S.Ki,
                S.Gr, S.Gi, S.t, (mpfr_ptr)0);
    mpfr_set(S.A, a, MPFR_RNDN);
    mpfr_set(S.B, b, MPFR_RNDN);
    int n0 = cfg->init_panels;
    S.cap = n0 + 64;
    S.p = malloc(sizeof(NrPPanel) * (size_t)S.cap);
    S.fd = malloc(sizeof(double _Complex) * (size_t)R->m);
    S.n = n0;
    mpfr_t w;
    mpfr_init2(w, (mpfr_prec_t)bits);
    mpfr_sub(w, S.B, S.A, MPFR_RNDN);
    mpfr_div_si(w, w, n0, MPFR_RNDN);
    for (int i = 0; i < n0; i++) {
        nrp_panel_init(&S, &S.p[i]);
        if (i == 0) mpfr_set(S.p[i].a, S.A, MPFR_RNDN);
        else { mpfr_mul_si(S.t, w, i, MPFR_RNDN); mpfr_add(S.p[i].a, S.A, S.t, MPFR_RNDN); }
        if (i == n0 - 1) mpfr_set(S.p[i].b, S.B, MPFR_RNDN);
        else { mpfr_mul_si(S.t, w, i + 1, MPFR_RNDN); mpfr_add(S.p[i].b, S.A, S.t, MPFR_RNDN); }
        nrp_eval(&S, &S.p[i]);
    }
    mpfr_clear(w);
    NrBackend B = { &S, nrp_split, nrp_handle, nrp_err, nrp_splittable, nrp_ends,
                    nrp_frac, nrp_total_mag, nrp_nev, nrp_count };
    NrStatus st = nr_run(&B, cfg);
    double e = 0.0;
    for (int i = 0; i < S.n; i++) {
        mpfr_add(re, re, S.p[i].re, MPFR_RNDN);
        mpfr_add(im, im, S.p[i].im, MPFR_RNDN);
        e += S.p[i].err;
        mpfr_clears(S.p[i].a, S.p[i].b, S.p[i].re, S.p[i].im, (mpfr_ptr)0);
    }
    *err = e;
    *have = S.ngood > 0;
    if (nev) *nev += S.nev;
    free(S.p);
    free(S.fd);
    mpfr_clears(S.A, S.B, S.c, S.h, S.x, S.vr, S.vi, S.Kr, S.Ki, S.Gr, S.Gi, S.t,
                (mpfr_ptr)0);
    return st;
}

typedef struct {
    DeQuadSampleMPFR f; void* fc;
    mpfr_srcptr p, q;
    int side;
    bool sidi;
    long bits;
} NrMapMp;

/* nr_sidi_psi at the precision of `out` (s in [0, 1/2]). */
static void nr_sidi_psi_mpfr(mpfr_t out, const mpfr_t s) {
    mpfr_prec_t pr = mpfr_get_prec(out) + 16;
    mpfr_t u, Iu, A, B, u2, term, pi;
    mpfr_inits2(pr, u, Iu, A, B, u2, term, pi, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_mul(u, pi, s, MPFR_RNDN);
    if (mpfr_cmp_ui(u, 1) >= 0) {
        /* 3u/8 - sin(2u)/4 + sin(4u)/32 */
        mpfr_mul_ui(Iu, u, 3, MPFR_RNDN);
        mpfr_div_ui(Iu, Iu, 8, MPFR_RNDN);
        mpfr_mul_2ui(term, u, 1, MPFR_RNDN);
        mpfr_sin(term, term, MPFR_RNDN);
        mpfr_div_ui(term, term, 4, MPFR_RNDN);
        mpfr_sub(Iu, Iu, term, MPFR_RNDN);
        mpfr_mul_2ui(term, u, 2, MPFR_RNDN);
        mpfr_sin(term, term, MPFR_RNDN);
        mpfr_div_ui(term, term, 32, MPFR_RNDN);
        mpfr_add(Iu, Iu, term, MPFR_RNDN);
    } else if (!mpfr_zero_p(u)) {
        mpfr_sqr(u2, u, MPFR_RNDN);
        mpfr_sqr(A, u2, MPFR_RNDN);
        mpfr_mul(A, A, u, MPFR_RNDN);               /* u^5 */
        mpfr_mul_ui(B, A, 64, MPFR_RNDN);
        mpfr_div_ui(B, B, 24, MPFR_RNDN);
        mpfr_mul_ui(A, A, 256, MPFR_RNDN);
        mpfr_div_ui(A, A, 24, MPFR_RNDN);
        mpfr_set_zero(Iu, 1);
        for (long k = 2; k < 100000; k++) {
            mpfr_sub(term, A, B, MPFR_RNDN);
            mpfr_div_ui(term, term, (unsigned long)(8 * (2 * k + 1)), MPFR_RNDN);
            if (k & 1) mpfr_sub(Iu, Iu, term, MPFR_RNDN);
            else       mpfr_add(Iu, Iu, term, MPFR_RNDN);
            if (mpfr_zero_p(term)
                || (long)mpfr_get_exp(term) < (long)mpfr_get_exp(Iu) - (long)pr)
                break;
            unsigned long den = (unsigned long)((2 * k + 1) * (2 * k + 2));
            mpfr_mul(A, A, u2, MPFR_RNDN); mpfr_mul_ui(A, A, 16, MPFR_RNDN);
            mpfr_div_ui(A, A, den, MPFR_RNDN);
            mpfr_mul(B, B, u2, MPFR_RNDN); mpfr_mul_ui(B, B, 4, MPFR_RNDN);
            mpfr_div_ui(B, B, den, MPFR_RNDN);
        }
    } else {
        mpfr_set_zero(Iu, 1);
    }
    /* / (3 pi / 8) */
    mpfr_mul_ui(Iu, Iu, 8, MPFR_RNDN);
    mpfr_div_ui(Iu, Iu, 3, MPFR_RNDN);
    mpfr_div(out, Iu, pi, MPFR_RNDN);
    mpfr_clears(u, Iu, A, B, u2, term, pi, (mpfr_ptr)0);
}

static bool nr_map_sample_mpfr(void* vp, const mpfr_t t, mpfr_t out_re, mpfr_t out_im) {
    NrMapMp* m = (NrMapMp*)vp;
    mpfr_prec_t pr = (mpfr_prec_t)m->bits;
    if (mpfr_get_prec(t) > pr) pr = mpfr_get_prec(t);
    mpfr_t phi, dphi, s, x, L;
    mpfr_inits2(pr, phi, dphi, s, x, L, (mpfr_ptr)0);
    bool ok = true, zero = false;
    mpfr_sub(L, m->q, m->p, MPFR_RNDN);
    if (m->sidi) {
        /* x = p + L psi(t), from the nearer end; dx = L (8/3) sin(pi s)^4 */
        bool near_q = mpfr_cmp_d(t, 0.5) > 0;
        if (near_q) mpfr_ui_sub(s, 1, t, MPFR_RNDN);
        else        mpfr_set(s, t, MPFR_RNDN);
        mpfr_const_pi(dphi, MPFR_RNDN);
        mpfr_mul(dphi, dphi, s, MPFR_RNDN);
        mpfr_sin(dphi, dphi, MPFR_RNDN);
        mpfr_sqr(dphi, dphi, MPFR_RNDN);
        mpfr_sqr(dphi, dphi, MPFR_RNDN);
        mpfr_mul_ui(dphi, dphi, 8, MPFR_RNDN);
        mpfr_div_ui(dphi, dphi, 3, MPFR_RNDN);
        nr_sidi_psi_mpfr(phi, s);
        mpfr_mul(x, L, phi, MPFR_RNDN);
        if (near_q) mpfr_sub(x, m->q, x, MPFR_RNDN);
        else        mpfr_add(x, m->p, x, MPFR_RNDN);
        if (mpfr_zero_p(dphi) || mpfr_equal_p(x, near_q ? m->q : m->p)) zero = true;
    } else {
        if (mpfr_sgn(t) <= 0) zero = true;
        else {
            /* phi = e^(1 - 1/t), dphi = phi/t^2 */
            mpfr_ui_div(phi, 1, t, MPFR_RNDN);
            mpfr_ui_sub(phi, 1, phi, MPFR_RNDN);
            mpfr_exp(phi, phi, MPFR_RNDN);
            mpfr_sqr(s, t, MPFR_RNDN);
            mpfr_div(dphi, phi, s, MPFR_RNDN);
            mpfr_mul(x, L, phi, MPFR_RNDN);
            if (m->side > 0) mpfr_add(x, m->p, x, MPFR_RNDN);
            else             mpfr_sub(x, m->q, x, MPFR_RNDN);
            if (mpfr_zero_p(dphi) || mpfr_equal_p(x, m->side > 0 ? m->p : m->q)) zero = true;
        }
    }
    if (!zero) {
        ok = m->f(m->fc, x, out_re, out_im)
             && mpfr_number_p(out_re) && mpfr_number_p(out_im);
        if (ok) {
            mpfr_mul(dphi, dphi, L, MPFR_RNDN);
            mpfr_mul(out_re, out_re, dphi, MPFR_RNDN);
            mpfr_mul(out_im, out_im, dphi, MPFR_RNDN);
        }
    } else {
        mpfr_set_zero(out_re, 1);
        mpfr_set_zero(out_im, 1);
    }
    mpfr_clears(phi, dphi, s, x, L, (mpfr_ptr)0);
    return ok;
}

static bool nrp_handle(void* st, int idx, NiSingHandler h) {
    NrMp* S = (NrMp*)st;
    NrPPanel* P = &S->p[idx];
    if (h == NI_SH_AUTO) return nrp_handle(st, idx, NI_SH_IMT) || nrp_handle(st, idx, NI_SH_DE);
    double tol = S->cfg->reltol > 0.0 ? S->cfg->reltol : 1e-300;
    mpfr_t vr, vi;
    mpfr_inits2((mpfr_prec_t)S->bits, vr, vi, (mpfr_ptr)0);
    bool ok = false;
    double etot = 0.0;
    if (h == NI_SH_DE) {
        int lev = S->cfg->de_levels < NI_MPFR_MIN_LEVELS ? NI_MPFR_MIN_LEVELS : S->cfg->de_levels;
        ok = denint_tanhsinh_mpfr(S->f, S->fc, P->a, P->b, S->bits, tol, lev, vr, vi, &etot)
             && mpfr_number_p(vr) && mpfr_number_p(vi);
        /* converged: the rule certified its levels to tol; its reported
         * difference can be a coarser level's */
        if (ok) {
            double mag = hypot(mpfr_get_d(vr, MPFR_RNDN), mpfr_get_d(vi, MPFR_RNDN));
            if (isfinite(mag) && etot > tol * mag) etot = tol * mag;
        }
    } else {
        NrCfg sub = *S->cfg;
        sub.handler = NI_SH_NONE;
        sub.strategy = NI_STRAT_GLOBAL;
        sub.max_split = NR_HANDLER_MAX_SPLIT;
        sub.max_err_incr = -1;
        sub.init_panels = 1;
        sub.raw_err = true;
        sub.reltol = S->cfg->reltol * NR_HANDLER_TOL_FACTOR;
        bool lo, hi;
        nrp_ends(st, idx, &lo, &hi);
        NrMapMp m;
        m.f = S->f; m.fc = S->fc; m.sidi = (h == NI_SH_SIDISIN); m.bits = S->bits;
        int pieces = (!m.sidi && lo && hi) ? 2 : 1;
        mpfr_t mid, zero, one, pr, pi;
        mpfr_inits2((mpfr_prec_t)S->bits, mid, zero, one, pr, pi, (mpfr_ptr)0);
        mpfr_add(mid, P->a, P->b, MPFR_RNDN);
        mpfr_div_2ui(mid, mid, 1, MPFR_RNDN);
        mpfr_set_ui(zero, 0, MPFR_RNDN);
        mpfr_set_ui(one, 1, MPFR_RNDN);
        mpfr_set_zero(vr, 1); mpfr_set_zero(vi, 1);
        ok = true;
        for (int k = 0; k < pieces && ok; k++) {
            m.p = (pieces == 2 && k == 1) ? mid : P->a;
            m.q = (pieces == 2 && k == 0) ? mid : P->b;
            m.side = (pieces == 2) ? (k == 0 ? 1 : -1) : (lo ? 1 : -1);
            double e; bool have;
            NrStatus s = nr_integrate_mpfr(nr_map_sample_mpfr, &m, zero, one, &sub, S->bits,
                                           pr, pi, &e, &have, &S->nev);
            if (s != NR_ST_CONV || !have) { ok = false; break; }
            mpfr_add(vr, vr, pr, MPFR_RNDN);
            mpfr_add(vi, vi, pi, MPFR_RNDN);
            etot += e;
        }
        mpfr_clears(mid, zero, one, pr, pi, (mpfr_ptr)0);
    }
    if (ok) {
        mpfr_set(P->re, vr, MPFR_RNDN);
        mpfr_set(P->im, vi, MPFR_RNDN);
        P->err = etot;
    }
    mpfr_clears(vr, vi, (mpfr_ptr)0);
    return ok;
}

/* ∫_a^b f under the options' rule method at the working precision. */
static bool nr_mpfr(DeQuadSampleMPFR f, void* fc, mpfr_srcptr a, mpfr_srcptr b,
                    const NiOpts* o, mpfr_t re, mpfr_t im, double* abserr) {
    NrCfg cfg;
    nr_cfg_from_opts(o, &cfg);
    cfg.reltol = ni_mpfr_reltol(o);
    /* Under PrecisionGoal -> Automatic the strategies keep the goal they were
     * validated at, WorkingPrecision - 10, not the WP - 2 of the other MPFR
     * rules (NI_MPFR_GOAL_MARGIN): pushed to WP - 2 their deep panels lose
     * digits ("SidiSin" on 1/Sqrt[x (1 - x)] at 30 digits: 27 correct at a
     * goal of 26, 10 at 28).  Open item for the strategies. */
    if (!(o->prec_goal > 0.0)) {
        double wp = numeric_bits_to_digits(o->target_bits > 0 ? o->target_bits : o->bits);
        double pg = wp - 10.0;
        if (pg < 1.0) pg = 1.0;
        cfg.reltol = pow(10.0, -pg);
    }
    cfg.abstol = (o->acc_goal_user && o->acc_goal > 0.0 && isfinite(o->acc_goal))
               ? pow(10.0, -o->acc_goal) : 0.0;
    if (cfg.max_eval <= 0) cfg.max_eval = NR_MPFR_MAX_EVAL_AUTO;
    if (mpfr_equal_p(a, b)) {
        mpfr_set_zero(re, 1); mpfr_set_zero(im, 1);
        *abserr = 0.0;
        return true;
    }
    bool have;
    NrStatus st = nr_integrate_mpfr(f, fc, a, b, &cfg, o->bits, re, im, abserr, &have, NULL);
    if (!have) {
        /* no numeric sample: the caller sees a non-number */
        mpfr_set_nan(re);
        return false;
    }
    if (st == NR_ST_EINCR) {
        nr_warn_eincr(cfg.max_err_incr, mpfr_get_d(re, MPFR_RNDN), *abserr);
        return true;      /* the diagnostic is eincr, not the goal warning */
    }
    return st == NR_ST_CONV;
}

bool ni_rules_mpfr_finite(NiCtx* ctx, mpfr_srcptr a, mpfr_srcptr b, const NiOpts* o,
                          mpfr_t re, mpfr_t im, double* abserr) {
    return nr_mpfr(ni_sample_mpfr, ctx, a, b, o, re, im, abserr);
}

/* The Automatic MPFR cascade's bisection stage (ni_mpfr_finite): the global
 * Gauss-Kronrod strategy with bisection only (no singularity handler), its
 * depth to the working precision (one bisection per bit approaches a jump),
 * at most `max_eval` samples, the goal of the MPFR rules (ni_mpfr_reltol and
 * the AccuracyGoal), and stopped once it stalls.  True only for a converged
 * result, never with a message: a decline leaves the integral to the
 * cascade's next rule. */
bool ni_rules_mpfr_auto_bisect(NiCtx* ctx, mpfr_srcptr a, mpfr_srcptr b, const NiOpts* o,
                               long max_eval, mpfr_t re, mpfr_t im, double* abserr) {
    NrCfg cfg;
    nr_cfg_from_opts(o, &cfg);
    cfg.handler = NI_SH_NONE;
    cfg.reltol = ni_mpfr_reltol(o);
    cfg.abstol = (o->acc_goal_user && o->acc_goal > 0.0 && isfinite(o->acc_goal))
               ? pow(10.0, -o->acc_goal) : 0.0;
    if (o->max_recursion < 0) cfg.max_depth = (int)(o->bits + 16);
    if (o->max_points <= 0) cfg.max_eval = max_eval;
    if (cfg.max_split < cfg.max_eval) cfg.max_split = cfg.max_eval;
    cfg.max_err_incr = -1;
    cfg.stall_splits = 64;
    *abserr = 0.0;
    if (mpfr_equal_p(a, b)) {
        mpfr_set_zero(re, 1); mpfr_set_zero(im, 1);
        return true;
    }
    bool have;
    NrStatus st = nr_integrate_mpfr(ni_sample_mpfr, ctx, a, b, &cfg, o->bits, re, im, abserr, &have, NULL);
    return have && st == NR_ST_CONV;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Infinite ranges under a rule method                                *
 * ------------------------------------------------------------------ */

/* x = a + s t/(1 - t) on [0, 1) (a half line to the right, s = +1, or to the
 * left, s = -1) or x = t/(1 - t^2) on (-1, 1) (the whole line, s = 0), times
 * the Jacobian dx/dt.  The end t = 1 (t = +-1) is not sampled: it is left to
 * the strategy's singularity handler. */
typedef struct {
    NiCtx* c;
    double a;
    int s;
#ifdef USE_MPFR
    mpfr_srcptr am;
#endif
} NrInf;

static bool nr_inf_sample(void* vp, double t, double _Complex* out) {
    NrInf* m = (NrInf*)vp;
    double x, jac;
    if (m->s == 0) {
        double d = 1.0 - t * t;
        if (!(d > 0.0)) return false;
        x = t / d;
        jac = (1.0 + t * t) / (d * d);
    } else {
        double d = 1.0 - t;
        if (!(d > 0.0)) return false;
        x = m->a + m->s * (t / d);
        jac = 1.0 / (d * d);
    }
    if (!isfinite(x) || !isfinite(jac)) return false;
    double _Complex v;
    if (!ni_sample_machine(m->c, x, &v)) return false;
    *out = v * jac;
    return true;
}

#ifdef USE_MPFR
static bool nr_inf_sample_mpfr(void* vp, const mpfr_t t, mpfr_t out_re, mpfr_t out_im) {
    NrInf* m = (NrInf*)vp;
    mpfr_prec_t pr = mpfr_get_prec(out_re);
    if (mpfr_get_prec(t) > pr) pr = mpfr_get_prec(t);
    mpfr_t d, x, j;
    mpfr_inits2(pr, d, x, j, (mpfr_ptr)0);
    bool ok = true;
    if (m->s == 0) {
        mpfr_sqr(d, t, MPFR_RNDN);
        mpfr_ui_sub(d, 1, d, MPFR_RNDN);
        if (mpfr_sgn(d) <= 0) ok = false;
        else {
            mpfr_div(x, t, d, MPFR_RNDN);
            mpfr_sqr(j, t, MPFR_RNDN);
            mpfr_add_ui(j, j, 1, MPFR_RNDN);
            mpfr_div(j, j, d, MPFR_RNDN);
            mpfr_div(j, j, d, MPFR_RNDN);
        }
    } else {
        mpfr_ui_sub(d, 1, t, MPFR_RNDN);
        if (mpfr_sgn(d) <= 0) ok = false;
        else {
            mpfr_div(x, t, d, MPFR_RNDN);
            if (m->s < 0) mpfr_neg(x, x, MPFR_RNDN);
            mpfr_add(x, x, m->am, MPFR_RNDN);
            mpfr_ui_div(j, 1, d, MPFR_RNDN);
            mpfr_sqr(j, j, MPFR_RNDN);
        }
    }
    if (ok) ok = ni_sample_mpfr(m->c, x, out_re, out_im);
    if (ok) {
        mpfr_mul(out_re, out_re, j, MPFR_RNDN);
        mpfr_mul(out_im, out_im, j, MPFR_RNDN);
    }
    mpfr_clears(d, x, j, (mpfr_ptr)0);
    return ok;
}
#endif

/* ∫ over the half line from a (s = +1: [a, oo), s = -1: (-oo, a]) or over
 * the whole line (s = 0) by the rule method, times `sign`.  s = -1 is
 * oriented from -oo to a. */
static Expr* nr_run_infinite(Expr* body, const char* var, double a, int s, double sign,
                             const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.ac_enabled = true;
    NrInf m;
    m.c = &ctx; m.a = a; m.s = s;
    double t0 = (s == 0) ? -1.0 : 0.0;
    Expr* out = NULL;
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        mpfr_t am, lo, hi, re, im;
        mpfr_inits2(o->bits, am, lo, hi, re, im, (mpfr_ptr)0);
        ni_endpoint_mpfr(o, a, am);
        m.am = am;
        mpfr_set_d(lo, t0, MPFR_RNDN);
        mpfr_set_ui(hi, 1, MPFR_RNDN);
        double err = INFINITY;
        bool conv = nr_mpfr(nr_inf_sample_mpfr, &m, lo, hi, o, re, im, &err);
        ni_bind_restore(&bind);
        /* |dx/dt| is the Jacobian of every map, so each runs in the
         * positive direction: only `sign` orients the result */
        out = ni_mpfr_result(re, im, sign, conv, err, o);
        mpfr_clears(am, lo, hi, re, im, (mpfr_ptr)0);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        return out;
    }
#endif
    NiAtt r = nr_machine(nr_inf_sample, &m, t0, 1.0, o, NULL);
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    if (!r.have) return NULL;
    if (!r.conv) ni_warn_goal(o, r.err, cabs(r.val));
    return ni_from_complex_d(r.val * sign);
}

/* ------------------------------------------------------------------ *
 *  "DoubleExponentialOscillatory" and "ExtrapolatingOscillatory"      *
 * ------------------------------------------------------------------ */

/* body with the variable replaced by rep (consumed). */
static Expr* nr_subst(const Expr* body, const char* var, Expr* rep) {
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                                   (Expr*[]){ expr_new_symbol(var), rep }, 2);
    return ni_ev(SYM_ReplaceAll, (Expr*[]){ expr_copy((Expr*)body), rule }, 2, var);
}

/* The Fourier pieces of body on [a, oo): body(a + u) =
 *   alpha_s amp(a + u) Sin[w u] + alpha_c amp(a + u) Cos[w u],  w > 0,
 * for body = amp Sin|Cos[g] with g linear in the variable and amp free of
 * oscillation.  `a_ex` is the exact lower end (borrowed).  On success the two
 * piece bodies (in the same variable, NULL when its coefficient is exactly 0),
 * their coefficients (exact) and w (double) are returned. */
static bool nr_fourier_pieces(const Expr* body, const char* var, const Expr* a_ex,
                              Expr** ps, Expr** pc, Expr** as, Expr** ac, double* w) {
    *ps = *pc = *as = *ac = NULL;
    Expr* fb = expr_copy((Expr*)body);
    if (levin_is_head(fb, SYM_Times)) {
        fb = expr_unshare(fb);
        eval_flatten_args(fb, SYM_Times);
    }
    LevinKernel k; Expr* g = NULL; Expr* amp = NULL;
    bool ok = levin_detect_kernel(fb, var, &k, &g, &amp);
    expr_free(fb);
    if (!ok) return false;
    if ((k != LEVIN_KERNEL_SIN && k != LEVIN_KERNEL_COS) || (amp && nc_has_phase(amp, var))) {
        expr_free(g); expr_free(amp);
        return false;
    }
    if (!amp) amp = expr_new_integer(1);
    Expr* gp = levin_phase_derivative(g, var);
    double wd = 0.0;
    if (!gp || ni_mentions(gp, var) || !ni_to_double_real(gp, &wd) || !(wd != 0.0)
        || !isfinite(wd)) {
        expr_free(g); expr_free(amp); expr_free(gp);
        return false;
    }
    /* c0 = g(a); body(a + u) = amp(a + u) {Sin|Cos}[w u + c0] */
    Expr* c0 = nr_subst(g, var, expr_copy((Expr*)a_ex));
    Expr* wabs = ni_ev(SYM_Abs, (Expr*[]){ gp }, 1, var);
    Expr* ampa = nr_subst(amp, var, ni_ev2(SYM_Plus, expr_new_symbol(var),
                                           expr_copy((Expr*)a_ex), var));
    Expr* sgn = expr_new_integer(wd > 0 ? 1 : -1);
    Expr* cos0 = ni_ev(SYM_Cos, (Expr*[]){ expr_copy(c0) }, 1, var);
    Expr* sin0 = ni_ev(SYM_Sin, (Expr*[]){ c0 }, 1, var);
    if (k == LEVIN_KERNEL_SIN) {
        /* sin(w u + c0) = s sin(|w| u) cos c0 + cos(|w| u) sin c0 */
        *as = ni_ev2(SYM_Times, sgn, cos0, var);
        *ac = sin0;
    } else {
        /* cos(w u + c0) = cos(|w| u) cos c0 - s sin(|w| u) sin c0 */
        *as = ni_ev2(SYM_Times, ni_ev2(SYM_Times, expr_new_integer(-1), sgn, var), sin0, var);
        *ac = cos0;
    }
    Expr* wu = ni_ev2(SYM_Times, expr_copy(wabs), expr_new_symbol(var), var);
    bool zs = *as && (*as)->type == EXPR_INTEGER && (*as)->data.integer == 0;
    bool zc = *ac && (*ac)->type == EXPR_INTEGER && (*ac)->data.integer == 0;
    if (!zs) *ps = ni_ev2(SYM_Times, expr_copy(ampa),
                          ni_ev(SYM_Sin, (Expr*[]){ expr_copy(wu) }, 1, var), var);
    if (!zc) *pc = ni_ev2(SYM_Times, expr_copy(ampa),
                          ni_ev(SYM_Cos, (Expr*[]){ expr_copy(wu) }, 1, var), var);
    expr_free(wu);
    expr_free(ampa);
    expr_free(wabs);
    expr_free(g);
    expr_free(amp);
    *w = fabs(wd);
    if ((!zs && !*ps) || (!zc && !*pc) || !*as || !*ac) {
        expr_free(*ps); expr_free(*pc); expr_free(*as); expr_free(*ac);
        *ps = *pc = *as = *ac = NULL;
        return false;
    }
    return true;
}

/* The Ooura-Mori rule on ∫_a^oo body (a_ex exact, a its double): adds the
 * value into (*val) / (re, im).  false: not a Fourier integrand, or the rule
 * did not converge. */
static bool nr_deo_halfline(Expr* body, const char* var, const Expr* a_ex,
                            const NiOpts* o, double _Complex* val, double* err
#ifdef USE_MPFR
                            , mpfr_t re, mpfr_t im
#endif
                            ) {
    Expr *ps, *pc, *as, *ac;
    double w;
    if (!nr_fourier_pieces(body, var, a_ex, &ps, &pc, &as, &ac, &w)) return false;
    bool ok = true;
    Expr* piece[2] = { ps, pc };
    Expr* coef[2] = { as, ac };
    OscDeKind kind[2] = { OSCDE_SIN, OSCDE_COS };
    for (int i = 0; i < 2 && ok; i++) {
        if (!piece[i]) continue;
        NiBind bind;
        ni_bind_snapshot(&bind, var);
        NiCtx ctx;
        ni_ctx_init(&ctx, piece[i], &bind, numeric_machine_spec(), o->cx);
        ctx.ac_enabled = true;
#ifdef USE_MPFR
        if (o->prec_mpfr) {
            ctx.spec.mode = NUMERIC_MODE_MPFR;
            ctx.spec.bits = o->bits;
            mpfr_t pr, pi, cr, ci, t;
            mpfr_inits2(o->bits, pr, pi, cr, ci, t, (mpfr_ptr)0);
            double e = INFINITY;
            ok = oscde_fourier_mpfr(ni_sample_mpfr, &ctx, w, kind[i], o->bits,
                                    ni_mpfr_reltol(o), 16, pr, pi, &e);
            NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
            Expr* cn = ok ? numericalize(coef[i], sp) : NULL;
            bool inexact;
            if (!cn || !get_approx_mpfr(cn, cr, ci, &inexact)) ok = false;
            expr_free(cn);
            if (ok) {
                /* (re, im) += (cr + i ci)(pr + i pi) */
                mpfr_mul(t, cr, pr, MPFR_RNDN); mpfr_add(re, re, t, MPFR_RNDN);
                mpfr_mul(t, ci, pi, MPFR_RNDN); mpfr_sub(re, re, t, MPFR_RNDN);
                mpfr_mul(t, cr, pi, MPFR_RNDN); mpfr_add(im, im, t, MPFR_RNDN);
                mpfr_mul(t, ci, pr, MPFR_RNDN); mpfr_add(im, im, t, MPFR_RNDN);
                *err += e;
            }
            mpfr_clears(pr, pi, cr, ci, t, (mpfr_ptr)0);
        } else
#endif
        {
            double reltol, abstol;
            ni_machine_tols(o, &reltol, &abstol);
            double _Complex v; double e;
            ok = oscde_fourier_machine(ni_sample_machine, &ctx, w, kind[i], reltol, 12,
                                       200000, &v, &e);
            Expr* cn = ok ? numericalize(coef[i], numeric_machine_spec()) : NULL;
            double _Complex cz;
            if (!cn || !ni_to_complex(cn, &cz)) ok = false;
            expr_free(cn);
            if (ok) { *val += cz * v; *err += cabs(cz) * e; }
        }
        ni_bind_restore(&bind);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
    }
    expr_free(ps); expr_free(pc); expr_free(as); expr_free(ac);
    return ok;
}

/* Integration between the zeros with Wynn's epsilon on [a, oo) (reflect:
 * the variable is -u, the range (-oo, -a]); adds into the accumulators. */
static bool nr_eo_halfline(Expr* body, const char* var, double a, bool reflect,
                           const NiOpts* o, double _Complex* val, double* err
#ifdef USE_MPFR
                           , mpfr_t re, mpfr_t im
#endif
                           ) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.ac_enabled = true;
    if (reflect) ctx.x_scale = -1.0;
    bool ok;
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        NiCtx gctx = ctx;                       /* the zeros, at machine precision */
        gctx.spec = numeric_machine_spec();
        gctx.ac = NULL; gctx.ac_prec = NULL; gctx.ac_tried = false;
        mpfr_t pr, pi;
        mpfr_inits2(o->bits, pr, pi, (mpfr_ptr)0);
        double e = INFINITY;
        ok = osc_integrate_mpfr(ni_sample_machine, &gctx, ni_sample_mpfr, &ctx, a, o->bits,
                                ni_mpfr_reltol(o), NI_OSC_HALFLINE_LOBES, ni_mpfr_levels(o),
                                pr, pi, &e);
        if (ok) {
            mpfr_add(re, re, pr, MPFR_RNDN);
            mpfr_add(im, im, pi, MPFR_RNDN);
            *err += e;
        }
        mpfr_clears(pr, pi, (mpfr_ptr)0);
        autocompiled_free(gctx.ac);
        autocompiled_free(gctx.ac_prec);
    } else
#endif
    {
        double reltol, abstol;
        ni_machine_tols(o, &reltol, &abstol);
        /* the epsilon table's estimate (its last two extrapolants) runs a
         * digit or two optimistic: asked for two more */
        reltol = fmax(reltol * NR_HANDLER_TOL_FACTOR, NI_MACHINE_MIN_RELTOL);
        double _Complex v; double e;
        ok = osc_integrate_machine(ni_sample_machine, &ctx, a, 0.0, true, reltol,
                                   NI_OSC_HALFLINE_LOBES, &v, &e);
        if (ok) { *val += v; *err += e; }
    }
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    return ok;
}

/* The oscillatory methods on a real half line or the whole line.  NULL with
 * *handled false when they do not apply or do not converge. */
static Expr* nr_run_oscillatory(Expr* body, const char* var, const NiBound* lo,
                                const NiBound* hi, const NiOpts* o, bool* handled) {
    *handled = false;
    /* pieces: each a half line [a, oo) of body (reflected: of body(-x)) */
    struct { double a; bool reflect; Expr* a_ex; } pc[2];
    int np = 0;
    double sign = 1.0;
    NiBoundKind ka = lo->kind, kb = hi->kind;
    const Expr* n0 = o->spec_nnodes == 2 ? o->spec_nodes[0] : NULL;
    const Expr* n1 = o->spec_nnodes == 2 ? o->spec_nodes[1] : NULL;
    if (ka == NI_B_FIN && kb == NI_B_PINF && n0) {
        pc[np].a = creal(lo->z); pc[np].reflect = false; pc[np++].a_ex = expr_copy((Expr*)n0);
    } else if (ka == NI_B_PINF && kb == NI_B_FIN && n1) {
        pc[np].a = creal(hi->z); pc[np].reflect = false; pc[np++].a_ex = expr_copy((Expr*)n1);
        sign = -1.0;
    } else if (ka == NI_B_NINF && kb == NI_B_FIN && n1) {
        pc[np].a = -creal(hi->z); pc[np].reflect = true;
        pc[np++].a_ex = ni_ev2(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)n1), var);
    } else if (ka == NI_B_FIN && kb == NI_B_NINF && n0) {
        pc[np].a = -creal(lo->z); pc[np].reflect = true;
        pc[np++].a_ex = ni_ev2(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)n0), var);
        sign = -1.0;
    } else if ((ka == NI_B_NINF && kb == NI_B_PINF) || (ka == NI_B_PINF && kb == NI_B_NINF)) {
        pc[np].a = 0.0; pc[np].reflect = false; pc[np++].a_ex = expr_new_integer(0);
        pc[np].a = 0.0; pc[np].reflect = true; pc[np++].a_ex = expr_new_integer(0);
        if (ka == NI_B_PINF) sign = -1.0;
    } else {
        return NULL;
    }
    double _Complex val = 0.0;
    double err = 0.0;
    bool ok = true;
#ifdef USE_MPFR
    mpfr_t re, im;
    long bits = o->prec_mpfr ? o->bits : 64;
    mpfr_inits2(bits, re, im, (mpfr_ptr)0);
    mpfr_set_zero(re, 1); mpfr_set_zero(im, 1);
#endif
    for (int i = 0; i < np && ok; i++) {
        if (o->method == NI_DEOSC) {
            Expr* b = pc[i].reflect
                    ? nr_subst(body, var, ni_ev2(SYM_Times, expr_new_integer(-1),
                                                 expr_new_symbol(var), var))
                    : expr_copy(body);
            ok = b && nr_deo_halfline(b, var, pc[i].a_ex, o, &val, &err
#ifdef USE_MPFR
                                      , re, im
#endif
                                      );
            expr_free(b);
        } else {
            ok = nr_eo_halfline(body, var, pc[i].a, pc[i].reflect, o, &val, &err
#ifdef USE_MPFR
                                , re, im
#endif
                                );
        }
    }
    for (int i = 0; i < np; i++) expr_free(pc[i].a_ex);
    Expr* out = NULL;
    if (ok) {
        *handled = true;
#ifdef USE_MPFR
        if (o->prec_mpfr) out = ni_mpfr_result(re, im, sign, true, err, o);
        else
#endif
        if (isfinite(creal(val)) && isfinite(cimag(val))) out = ni_from_complex_d(val * sign);
        else *handled = false;
    }
#ifdef USE_MPFR
    mpfr_clears(re, im, (mpfr_ptr)0);
#endif
    return out;
}

Expr* ni_rules_dispatch_1d(Expr* body, const char* var, const NiBound* lo,
                           const NiBound* hi, const NiOpts* o, bool* handled) {
    *handled = false;
    if (o->method == NI_DEOSC || o->method == NI_EXTRAPOSC)
        return nr_run_oscillatory(body, var, lo, hi, o, handled);
    if (!ni_rules_engaged(o)) return NULL;
    NiBoundKind ka = lo->kind, kb = hi->kind;
    bool lf = ka == NI_B_FIN, hf = kb == NI_B_FIN;
    *handled = true;
    if (lf && kb == NI_B_PINF) return nr_run_infinite(body, var, creal(lo->z), 1, 1.0, o);
    if (ka == NI_B_PINF && hf) return nr_run_infinite(body, var, creal(hi->z), 1, -1.0, o);
    if (ka == NI_B_NINF && hf) return nr_run_infinite(body, var, creal(hi->z), -1, 1.0, o);
    if (lf && kb == NI_B_NINF) return nr_run_infinite(body, var, creal(lo->z), -1, -1.0, o);
    if (ka == NI_B_NINF && kb == NI_B_PINF) return nr_run_infinite(body, var, 0.0, 0, 1.0, o);
    if (ka == NI_B_PINF && kb == NI_B_NINF) return nr_run_infinite(body, var, 0.0, 0, -1.0, o);
    *handled = false;
    return NULL;
}
