/* plotrange_features.c -- the feature routines of one variable,
 * Plot`EstimatePlotRange`<Kind>[f, x], and the estimator's composition of
 * them.
 *
 * Every routine reads the candidate pool of f (plotrange.c: pr_pool1_build),
 * built once per call by the same symbolic and numeric stages the estimator
 * runs, with every candidate tagged by its source.  A routine OWNS some
 * sources -- the estimator's candidate set is the union of the routines' own
 * sources, so its windows are those of the single list it read before the
 * routines existed -- and DRAWS on a wider mask of them, which a classifier
 * then filters (a denominator zero is a vertical asymptote or a hole, a sign
 * change of f a zero or a pole).  Design: docs/design/plot_range_estimation.md
 * §12. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot.h"
#include "assoc.h"
#include "message.h"
#include <string.h>

/* The point-set kinds, in the order the estimator unions them. */
enum {
    PK_ZEROS, PK_EXTREMA, PK_INFLECTIONS, PK_CUSPS, PK_JUMPS, PK_DOMAIN,
    PK_VASYMPTOTES, PK_HOLES, PK_N
};

#define B(t) PR_SRC_BIT(PR_SRC_##t)

/* The sources each kind owns: a partition of the 1-D sources. */
static const unsigned pk_owned[PK_N] = {
    B(F), B(F1), B(F2), B(KINK), B(STEP) | B(NUMJUMP), B(DOMAIN), B(DEN) | B(POLE), B(HOLE)
};

bool pr_estimator_candidates_1d(const PrPool1* pool, DVec* out) {
    bool unb = false;
    unsigned all = 0;
    for (int k = 0; k < PK_N; k++) {
        if (pr_pool1_collect(pool, pk_owned[k], out)) unb = true;
        all |= pk_owned[k];
    }
    /* a candidate no routine owns (none today) still reaches the window */
    if (pr_pool1_collect(pool, ~all, out)) unb = true;
    return unb;
}

/* ------------------------------------------------------------------ */
/* The sources each routine draws on                                   */
/* ------------------------------------------------------------------ */

/* Wider than what a kind owns: the classifier decides.  A cusp is often found
 * as a radicand (x^(2/3)), a corner as a Piecewise condition; a pole as a
 * denominator zero, a pole argument, a sign change of f or a numeric jump; a
 * Log end is both a domain boundary and a vertical asymptote. */
static const unsigned pk_draws[PK_N] = {
    /* Zeros       */ B(F),
    /* Extrema     */ B(F1) | B(KINK) | B(DOMAIN) | B(STEP),
    /* Inflections */ B(F2) | B(F1),
    /* Cusps       */ B(KINK) | B(F1) | B(DOMAIN) | B(STEP) | B(DEN) | B(NUMJUMP),
    /* Jumps       */ B(STEP) | B(NUMJUMP) | B(KINK),
    /* Domain      */ B(DOMAIN) | B(DEN) | B(HOLE) | B(POLE),
    /* VAsymptotes */ B(DEN) | B(POLE) | B(HOLE) | B(DOMAIN) | B(F) | B(NUMJUMP),
    /* Holes       */ B(HOLE) | B(DEN) | B(POLE) | B(F),
};

static const char* const pk_name[PK_N] = {
    "Plot`EstimatePlotRange`Zeros", "Plot`EstimatePlotRange`Extrema",
    "Plot`EstimatePlotRange`InflectionPoints", "Plot`EstimatePlotRange`Cusps",
    "Plot`EstimatePlotRange`Jumps", "Plot`EstimatePlotRange`DomainBoundaries",
    "Plot`EstimatePlotRange`VerticalAsymptotes", "Plot`EstimatePlotRange`Holes",
};

/* ------------------------------------------------------------------ */
/* The classification context                                          */
/* ------------------------------------------------------------------ */

typedef struct {
    PrScope* s;
    PrPool1  pool;
    PrFn     f, f1, f2;   /* f, f', f'' (f1, f2 may be unavailable) */
    Expr*    gr;          /* the real-root reading of f (NULL: the same) */
    PrFn     fr;
    DVec     all;         /* every candidate, sorted: local probe scales */
} PrCtx;

/* g with every u^(p/q), q odd, read as Surd[u, q]^p: real where the principal
 * power is not (x^(2/3) at x < 0), so that a cusp of the real-root reading
 * is seen from both sides.  NULL when g has no such power. */
static Expr* pr_real_root_reading(const Expr* e, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    if (head_name(e) == SYM_Power && n == 2 && head_name(e->data.function.args[1]) == SYM_Rational) {
        const Expr* r = e->data.function.args[1];
        const Expr* p = r->data.function.args[0];
        const Expr* q = r->data.function.args[1];
        if (r->data.function.arg_count == 2 && p->type == EXPR_INTEGER && q->type == EXPR_INTEGER
            && (q->data.integer & 1)) {
            *changed = true;
            Expr* base = pr_real_root_reading(e->data.function.args[0], changed);
            return mk2(SYM_Power, mk2(SYM_Surd, base, expr_copy((Expr*)q)), expr_copy((Expr*)p));
        }
    }
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = pr_real_root_reading(e->data.function.args[i], changed);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

static void pr_ctx_open(PrCtx* c, PrScope* s, Expr* g) {
    memset(c, 0, sizeof *c);
    c->s = s;
    pr_hp_budget = PR_HP_MAX_PROBES;
    pr_pool1_build(s, g, &c->pool, pr_now() + PR_BUDGET_SYM_1D * s->scale);
    pr_hp_budget = PR_HP_MAX_PROBES;      /* a fresh allowance for the classifiers */
    prfn_init(&c->f, s, g);
    prfn_init(&c->f1, s, c->pool.g1);
    prfn_init(&c->f2, s, c->pool.g2);
    bool changed = false;
    Expr* r = pr_real_root_reading(g, &changed);
    if (changed) {
        c->gr = pr_eval(s, r);
        prfn_init(&c->fr, s, c->gr);
    } else {
        expr_free(r);
    }
    c->all = (DVec)DV_INIT;
    pr_pool1_collect(&c->pool, ~0u, &c->all);
    pr_sort_unique(&c->all);
}

static void pr_ctx_close(PrCtx* c) {
    prfn_free(&c->f);
    prfn_free(&c->f1);
    prfn_free(&c->f2);
    prfn_free(&c->fr);
    expr_free(c->gr);
    free(c->all.v);
    pr_pool1_free(&c->pool);
}

/* The probe distance at x: 1e-3 of its scale, but within a quarter of the
 * distance to the nearest other candidate (the zeros of Sin[1/x] crowd 0),
 * and well above the rounding of x. */
static double pr_probe_h(const PrCtx* c, double x) {
    double sc = fmax(1.0, fabs(x));
    double H = 1e-3 * sc;
    for (size_t i = 0; i < c->all.n; i++) {
        double d = fabs(c->all.v[i] - x);
        if (d > 1e-9 * sc && 0.25 * d < H) H = 0.25 * d;
    }
    double lo = 1e-7 * fmax(fabs(x), 1e-3);
    return H < lo ? lo : H;
}

static bool fat(PrCtx* c, const PrFn* f, double x, double* y) {
    return prfn_at(c->s, f, x, y);
}

/* The reading of f to classify x with: f when it is defined on both sides,
 * else the real-root reading when that is. */
static const PrFn* pr_pick(PrCtx* c, double x, double H) {
    double y;
    if (fat(c, &c->f, x - H, &y) && fat(c, &c->f, x + H, &y)) return &c->f;
    if (c->gr && fat(c, &c->fr, x - H, &y) && fat(c, &c->fr, x + H, &y) && fat(c, &c->fr, x, &y))
        return &c->fr;
    return &c->f;
}

/* ---- the classifiers: is the candidate x a feature of the kind? ---- */

/* A zero: f(x) defined and 0, or negligible beside f at x -+ H. */
static bool cl_zero(PrCtx* c, double x, double H) {
    double y, yl, yr;
    if (!fat(c, &c->f, x, &y)) return false;
    if (y == 0) return true;
    double side = 0;
    if (fat(c, &c->f, x - H, &yl)) side = fmax(side, fabs(yl));
    if (fat(c, &c->f, x + H, &yr)) side = fmax(side, fabs(yr));
    return side > 0 && fabs(y) <= 1e-6 * side;
}

/* f continuous at x on both sides: the steps to x -+ H/100 are clearly
 * smaller than those to x -+ H (a jump does not shrink). */
static bool pr_continuous(PrCtx* c, const PrFn* f, double x, double H, double y) {
    for (int sd = -1; sd <= 1; sd += 2) {
        double a, b;
        if (!fat(c, f, x + sd * H, &a) || !fat(c, f, x + sd * 1e-2 * H, &b)) return false;
        double tiny = 1e-12 * (1 + fabs(y));
        if (fabs(b - y) > 0.5 * fabs(a - y) + tiny) return false;
    }
    return true;
}

/* A local extremum: f continuous at x and f(x) strictly above or below f on
 * both sides, at two distances. */
static bool cl_extremum(PrCtx* c, double x, double H) {
    const PrFn* f = pr_pick(c, x, H);
    double y;
    if (!fat(c, f, x, &y) || !pr_continuous(c, f, x, H, y)) return false;
    int want = 0;
    for (int k = 0; k < 2; k++) {
        double h = k ? 0.1 * H : H, yl, yr;
        if (!fat(c, f, x - h, &yl) || !fat(c, f, x + h, &yr)) return false;
        int sl = sgn(yl - y), sr = sgn(yr - y);
        if (sl == 0 || sl != sr) return false;
        if (k == 0) want = sl; else if (sl != want) return false;
    }
    return true;
}

/* The sign of f'' at t: from f'' itself (confirmed at 40 digits when the
 * machine value is small), else from a second difference of f. */
static int pr_concavity(PrCtx* c, const PrFn* f, double t, double h) {
    if (f == &c->f && c->f2.body) {
        double v;
        if (fat(c, &c->f2, t, &v)) {
            int sg;
            double mag;
            if (pr_hp_at(c->s, c->f2.body, t, &sg, &mag) == PR_HP_REAL) return sg;
            return sgn(v);
        }
    }
    double a, b, m;
    if (!fat(c, f, t - h, &a) || !fat(c, f, t, &m) || !fat(c, f, t + h, &b)) return 0;
    double d2 = a - 2 * m + b;
    if (fabs(d2) <= 64 * 2.2e-16 * (fabs(a) + 2 * fabs(m) + fabs(b))) return 0;
    return sgn(d2);
}

/* An inflection point: f continuous at x and f'' of opposite strict signs on
 * the two sides (x^3 at 0, whether stationary or not). */
static bool cl_inflection(PrCtx* c, double x, double H) {
    const PrFn* f = pr_pick(c, x, H);
    double y;
    if (!fat(c, f, x, &y) || !pr_continuous(c, f, x, H, y)) return false;
    int sl = pr_concavity(c, f, x - H, 0.5 * H), sr = pr_concavity(c, f, x + H, 0.5 * H);
    return sl != 0 && sr != 0 && sl != sr;
}

/* A cusp or corner: f continuous at x, and the one-sided slopes differ, by an
 * amount that does not shrink with the distance (on a smooth curve it shrinks
 * in proportion): Abs[x - 1] at 1, x^(2/3) at 0 (in the real-root reading),
 * Max[x - 1, 0] at 1.  A vertical tangent with the same slope sign on both
 * sides (x^(1/3) at 0) is not one. */
static bool cl_cusp(PrCtx* c, double x, double H) {
    const PrFn* f = pr_pick(c, x, H);
    double y;
    if (!fat(c, f, x, &y) || !pr_continuous(c, f, x, H, y)) return false;
    double diff[2];
    for (int k = 0; k < 2; k++) {
        double h = k ? 1e-2 * H : H, yl, yr;
        if (!fat(c, f, x - h, &yl) || !fat(c, f, x + h, &yr)) return false;
        double sl = (y - yl) / h, sr = (yr - y) / h;
        diff[k] = fabs(sl - sr);
        double noise = 1e-9 * (1 + fabs(y)) / h;
        if (!(diff[k] > 1e-3 * (fabs(sl) + fabs(sr)) + noise)) return false;
    }
    return diff[1] >= 0.5 * diff[0];
}

/* A jump: finite one-sided limits that differ.  Each side is read at H/100
 * and H/10^4 and must have settled (a steep smooth rise has not), without
 * growing (a pole). */
static bool cl_jump(PrCtx* c, double x, double H) {
    double l1, l2, r1, r2;
    double h1 = 1e-2 * H, h2 = 1e-4 * H;
    if (!fat(c, &c->f, x - h1, &l1) || !fat(c, &c->f, x - h2, &l2)
        || !fat(c, &c->f, x + h1, &r1) || !fat(c, &c->f, x + h2, &r2)) return false;
    double d = fabs(l2 - r2);
    if (!(d > 1e-9 * (fabs(l2) + fabs(r2)) + 1e-300)) return false;
    if (fabs(l1 - l2) > 0.1 * d || fabs(r1 - r2) > 0.1 * d) return false;
    return fabs(l2) <= 2 * fabs(l1) + d && fabs(r2) <= 2 * fabs(r1) + d;
}

/* A domain boundary: f real on one side (at H and H/100) and not real on the
 * other (at both, and at 40 digits: not an overflow of machine numbers). */
static bool cl_domain(PrCtx* c, double x, double H) {
    bool def[2], und[2];
    for (int k = 0; k < 2; k++) {
        int sd = k ? 1 : -1;
        double a, b;
        bool da = fat(c, &c->f, x + sd * H, &a), db = fat(c, &c->f, x + sd * 1e-2 * H, &b);
        def[k] = da && db;
        double xs[2] = { x + sd * H, 0.0 };
        und[k] = !da && !db && pr_hp_undefined(c->s, c->f.body, xs);
    }
    return (def[0] && und[1]) || (def[1] && und[0]);
}

/* |f(t)|, through a 40-digit probe when the machine value overflows. */
static bool pr_mag(PrCtx* c, double t, double* m) {
    double y;
    if (fat(c, &c->f, t, &y)) { *m = fabs(y); return true; }
    int sg;
    double mag;
    double xs[2] = { t, 0.0 };
    if (pr_hp_eval(c->s, c->f.body, xs, &sg, &mag) == PR_HP_REAL) {
        *m = isfinite(mag) ? mag : 1e308;
        return true;
    }
    return false;
}

/* A vertical asymptote: |f| grows without bound on at least one side.  Read
 * at H, H/100, H/10^4: growing, and not decelerating (a value converging to
 * a limit gains less at each step; Log[x] gains equal amounts). */
static bool cl_vasymptote(PrCtx* c, double x, double H) {
    for (int sd = -1; sd <= 1; sd += 2) {
        double m[3];
        bool ok = true;
        for (int k = 0; k < 3 && ok; k++) ok = pr_mag(c, x + sd * H * pow(1e-2, k), &m[k]);
        if (!ok) continue;
        if (m[2] >= 1e300 && m[0] < m[2]) return true;
        if (m[0] >= 1e300 && m[1] >= 1e300 && m[2] >= 1e300) return true;
        if (m[0] < m[1] && m[1] < m[2] && m[2] - m[1] >= 0.8 * (m[1] - m[0]) && m[2] > 1.2 * m[0]) return true;
    }
    return false;
}

/* A hole: f not real at x (also at 40 digits), real on both sides with one
 * finite limit: (x^2 - 1)/(x + 1) at -1, Sin[x]/x at 0. */
static bool cl_hole(PrCtx* c, double x, double H) {
    double y, l1, l2, r1, r2;
    double xs[2] = { x, 0.0 };
    if (fat(c, &c->f, x, &y) || !pr_hp_undefined(c->s, c->f.body, xs)) return false;
    double h1 = 1e-2 * H, h2 = 1e-4 * H;
    if (!fat(c, &c->f, x - h1, &l1) || !fat(c, &c->f, x - h2, &l2)
        || !fat(c, &c->f, x + h1, &r1) || !fat(c, &c->f, x + h2, &r2)) return false;
    double sc = 1 + fabs(l2) + fabs(r2);
    if (fabs(l1 - l2) > 1e-2 * sc || fabs(r1 - r2) > 1e-2 * sc) return false;
    return fabs(l2 - r2) <= 1e-5 * sc;
}

typedef bool (*PrClassifier)(PrCtx*, double, double);
static const PrClassifier pk_classify[PK_N] = {
    cl_zero, cl_extremum, cl_inflection, cl_cusp, cl_jump, cl_domain, cl_vasymptote, cl_hole
};

/* ------------------------------------------------------------------ */
/* Point sets: finite, or infinite with representatives                */
/* ------------------------------------------------------------------ */

typedef struct {
    DVec   pts;       /* sorted, unique */
    bool   infinite;
    double period;    /* 0: none */
    double acc;       /* NAN: none */
} PrSet;

/* The member of a family (a Solve value with C[k], maybe a
 * ConditionalExpression) at C[_] = k, or at C[_] = +-Infinity (kinf = +-1):
 * NAN when it is not a real or its condition fails. */
static double pr_family_at(PrScope* s, const Expr* val, int64_t k, int kinf) {
    const Expr* v = val;
    const Expr* cond = NULL;
    if (head_name(val) == SYM_ConditionalExpression && val->data.function.arg_count == 2) {
        v = val->data.function.args[0];
        cond = val->data.function.args[1];
    }
    Expr* by = kinf ? (kinf > 0 ? expr_new_symbol(SYM_Infinity)
                                : mk2(SYM_Times, expr_new_integer(-1), expr_new_symbol(SYM_Infinity)))
                    : expr_new_integer(k);
    Expr* rule = mk2(SYM_Rule, mk1(SYM_C, expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0)), by);
    Expr* pair = mk2(SYM_List, expr_copy((Expr*)v),
                     (cond && !kinf) ? expr_copy((Expr*)cond) : expr_new_symbol(SYM_True));
    Expr* r = pr_eval(s, mk2(SYM_ReplaceAll, pair, rule));
    double x = NAN;
    if (head_name(r) == SYM_List && r->data.function.arg_count == 2
        && sym_is(r->data.function.args[1], SYM_True) && !numericize_bound(r->data.function.args[0], &x))
        x = NAN;
    expr_free(r);
    return isfinite(x) ? x : NAN;
}

/* A common spacing of the points nearest the origin: x[i + m] - x[i] the
 * same for every i, m = 1 .. 4 (two interleaved families, Sin[x] == 1/2, have
 * m = 2).  0 when there is none. */
static double pr_spacing(const DVec* v) {
    if (v->n < 4) return 0;
    /* the (at most) 16 points nearest the origin, in order */
    size_t lo = 0, n = v->n;
    while (n > 16) {
        if (fabs(v->v[lo]) > fabs(v->v[lo + n - 1])) lo++;
        n--;
    }
    const double* x = v->v + lo;
    for (size_t m = 1; m <= 4 && m + 3 <= n; m++) {
        double d = x[m] - x[0];
        bool ok = d > 0;
        for (size_t i = 0; ok && i + m < n; i++)
            if (fabs(x[i + m] - x[i] - d) > 1e-6 * d) ok = false;
        if (ok) return d;
    }
    return 0;
}

/* The candidates of `kind` from the context, classified. */
static void pr_classify(PrCtx* c, int kind, PrSet* out) {
    out->pts = (DVec)DV_INIT;
    out->infinite = false;
    out->period = 0;
    out->acc = NAN;
    DVec cand = DV_INIT;
    bool unb = pr_pool1_collect(&c->pool, pk_draws[kind], &cand);
    pr_sort_unique(&cand);
    for (size_t i = 0; i < cand.n && !eval_abort_raised(); i++) {
        double x = cand.v[i];
        if (pk_classify[kind](c, x, pr_probe_h(c, x))) dv_push(&out->pts, x);
    }
    free(cand.v);
    /* a bisected feature at the origin carries the bisection's rounding */
    for (size_t i = 0; i < out->pts.n; i++)
        if (fabs(out->pts.v[i]) < 1e-9) out->pts.v[i] = 0.0;
    pr_sort_unique(&out->pts);
    /* infinitely many: a solution family whose members are of this kind, a
     * Floor-type step, or the members crowding the outer decades */
    (void)unb;
    for (int i = 0; i < c->pool.fams.n; i++) {
        if (!(pk_draws[kind] & PR_SRC_BIT(c->pool.fams.tag[i]))) continue;
        int good = 0;
        for (int k = -3; k <= 3; k++) {
            double x = pr_family_at(c->s, c->pool.fams.e[i], k, 0);
            if (isfinite(x) && pk_classify[kind](c, x, pr_probe_h(c, x))) good++;
        }
        if (good < 2) continue;
        out->infinite = true;
        double a = pr_family_at(c->s, c->pool.fams.e[i], 0, 1);
        if (isfinite(a) && !isfinite(out->acc)) out->acc = a;
    }
    if (kind == PK_JUMPS && c->pool.unb[PR_SRC_STEP] && out->pts.n >= 2) out->infinite = true;
    if (pr_crowded_outer_decades(&out->pts)) out->infinite = true;
    if (out->infinite && !isfinite(out->acc)) out->period = pr_spacing(&out->pts);
}

/* Keep the representatives of an infinite set: those within two periods of
 * the origin, the twelve farthest from an accumulation point, or else the
 * twelve nearest the origin. */
static void pr_representatives(PrSet* r) {
    if (!r->infinite || r->pts.n == 0) return;
    DVec* v = &r->pts;
    size_t m = 0;
    if (r->period > 0) {
        double lim = 2 * r->period * (1 + 1e-9);
        for (size_t i = 0; i < v->n; i++) if (fabs(v->v[i]) <= lim) v->v[m++] = v->v[i];
        if (m > 0) { v->n = m; return; }
    }
    double c = isfinite(r->acc) ? r->acc : 0.0;
    int dir = isfinite(r->acc) ? -1 : 1;     /* -1: keep the farthest */
    while (v->n > 12) {
        /* drop the end point that is the worse choice */
        double dl = fabs(v->v[0] - c), dr = fabs(v->v[v->n - 1] - c);
        bool drop_left = dir > 0 ? dl > dr : dl < dr;
        if (drop_left) memmove(v->v, v->v + 1, sizeof(double) * (v->n - 1));
        v->n--;
    }
}

static Expr* mk0_list(void) {
    return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
}

static Expr* pr_real_list(const DVec* v) {
    Expr** a = malloc(sizeof(Expr*) * (v->n ? v->n : 1));
    for (size_t i = 0; i < v->n; i++) a[i] = expr_new_real(v->v[i]);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, v->n);
    free(a);
    return l;
}

static Expr* pr_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

/* An Association from `n` rules (consumed). */
static Expr* pr_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

static Expr* pr_set_result(PrSet* r) {
    if (!r->infinite) return pr_real_list(&r->pts);
    pr_representatives(r);
    Expr* rules[4];
    size_t n = 0;
    rules[n++] = pr_rule("Points", pr_real_list(&r->pts));
    rules[n++] = pr_rule("Infinite", expr_new_symbol(SYM_True));
    if (r->period > 0) rules[n++] = pr_rule("Period", expr_new_real(r->period));
    if (isfinite(r->acc)) rules[n++] = pr_rule("AccumulatesAt", expr_new_real(r->acc == 0 ? 0.0 : r->acc));
    return pr_assoc(rules, n);
}

/* Union of b into a (b freed). */
static void pr_set_union(PrSet* a, PrSet* b, bool first) {
    if (first) { *a = *b; return; }
    for (size_t i = 0; i < b->pts.n; i++) dv_push(&a->pts, b->pts.v[i]);
    free(b->pts.v);
    pr_sort_unique(&a->pts);
    if (b->infinite) {
        if (!a->infinite) { a->period = b->period; a->acc = b->acc; }
        else {
            if (a->period != b->period) a->period = 0;
            if (!(a->acc == b->acc)) a->acc = NAN;
        }
        a->infinite = true;
    }
}

/* ------------------------------------------------------------------ */
/* Calls: variables, quiet scope, List bodies                          */
/* ------------------------------------------------------------------ */

typedef Expr* (*PrPerFunction)(PrScope* s, Expr* g, void* data);

/* Runs `fn` on the evaluated body of res (in its variable), quietly, under
 * the 1-D budget.  A List body: fn per element, the results in a List (the
 * point-set routines union them instead, see pr_points_call). */
static Expr* pr_call_1d(const char* head, Expr* res, Expr** var_out, Expr** g_out, PrScope* s) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    mth_msg_suppress_push();
    pr_scope_open(s, &var, 1, PR_BUDGET_1D);
    *g_out = pr_eval(s, expr_copy(res->data.function.args[0]));
    *var_out = var;
    return res;   /* non-NULL: proceed */
}

static void pr_call_1d_done(PrScope* s, Expr* var, Expr* g) {
    expr_free(g);
    pr_scope_close(s);
    mth_msg_suppress_pop();
    expr_free(var);
}

/* The elements of a body: a List's arguments, else the body itself. */
static size_t pr_elements(Expr* g, Expr*** el) {
    if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        *el = g->data.function.args;
        return g->data.function.arg_count;
    }
    *el = NULL;
    return 1;
}

static Expr* pr_points_call(Expr* res, int kind) {
    PrScope s;
    Expr* var;
    Expr* g;
    if (!pr_call_1d(pk_name[kind], res, &var, &g, &s)) return NULL;
    Expr** el;
    size_t n = pr_elements(g, &el);
    PrSet acc;
    memset(&acc, 0, sizeof acc);
    for (size_t i = 0; i < n; i++) {
        Expr* gi = el ? el[i] : g;
        s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
        PrSet r;
        if (!mentions(gi, var)) {
            r.pts = (DVec)DV_INIT;
            r.infinite = false;
            r.period = 0;
            r.acc = NAN;
        } else {
            PrCtx c;
            pr_ctx_open(&c, &s, gi);
            pr_classify(&c, kind, &r);
            pr_ctx_close(&c);
        }
        pr_set_union(&acc, &r, i == 0);
    }
    Expr* out = pr_set_result(&acc);
    free(acc.pts.v);
    pr_call_1d_done(&s, var, g);
    return out;
}

#define PR_POINTS_BUILTIN(fname, kind) \
    Expr* fname(Expr* res) { return pr_points_call(res, kind); }

PR_POINTS_BUILTIN(builtin_pr_zeros, PK_ZEROS)
PR_POINTS_BUILTIN(builtin_pr_extrema, PK_EXTREMA)
PR_POINTS_BUILTIN(builtin_pr_inflections, PK_INFLECTIONS)
PR_POINTS_BUILTIN(builtin_pr_cusps, PK_CUSPS)
PR_POINTS_BUILTIN(builtin_pr_jumps, PK_JUMPS)
PR_POINTS_BUILTIN(builtin_pr_domain_boundaries, PK_DOMAIN)
PR_POINTS_BUILTIN(builtin_pr_vertical_asymptotes, PK_VASYMPTOTES)
PR_POINTS_BUILTIN(builtin_pr_holes, PK_HOLES)

/* Runs a per-function routine over the body; a List body gives a List. */
static Expr* pr_each_call(const char* head, Expr* res, PrPerFunction fn) {
    PrScope s;
    Expr* var;
    Expr* g;
    if (!pr_call_1d(head, res, &var, &g, &s)) return NULL;
    Expr** el;
    size_t n = pr_elements(g, &el);
    Expr** outs = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / (double)n) * s.scale;
        pr_hp_budget = PR_HP_MAX_PROBES;
        outs[i] = fn(&s, el ? el[i] : g, NULL);
    }
    Expr* out;
    if (el) out = expr_new_function(expr_new_symbol(SYM_List), outs, n);
    else out = outs[0];
    free(outs);
    pr_call_1d_done(&s, var, g);
    return out;
}

/* ------------------------------------------------------------------ */
/* HorizontalAsymptotes, Period                                        */
/* ------------------------------------------------------------------ */

static Expr* pr_missing(const char* why) {
    return mk1(SYM_Missing, expr_new_string(why));
}

/* The limit of f at side * Infinity from f at side * 10^k, k = 6 .. 12: a
 * machine real when the values settle (the last step under 5% of the whole
 * drift, as the estimator's limit test), Missing["Unbounded"] when |f| grows
 * past every sample (or overflows), Missing["Oscillating"] otherwise,
 * Missing["Undefined"] when f is not real out there. */
static Expr* pr_limit_at(PrScope* s, const PrFn* f, int side) {
    double v[7];
    int huge = 0;     /* samples past the machine range (real at 40 digits) */
    for (int k = 0; k < 7; k++) {
        double t = side * pow(10.0, 6 + k);
        if (prfn_at(s, f, t, &v[k])) continue;
        int sg;
        double mag;
        double xs[2] = { t, 0.0 };
        if (pr_hp_eval(s, f->body, xs, &sg, &mag) == PR_HP_REAL) { v[k] = sg * 1e308; huge++; continue; }
        /* past the 40-digit range too, after growing past the machine's */
        return pr_missing(huge ? "Unbounded" : "Undefined");
    }
    if (huge) return pr_missing("Unbounded");
    double drift = fabs(v[0] - v[6]), step = fabs(v[5] - v[6]);
    if (step <= 0.05 * drift || step <= 1e-12 * fabs(v[6])) {
        /* settled: but a steady climb by equal factors (x, Log[x]) is not */
        bool grows = true;
        for (int k = 1; k < 7; k++) if (!(fabs(v[k]) > fabs(v[k - 1]) * (1 + 1e-9))) grows = false;
        if (!grows || fabs(v[6]) < 1e3) {
            double L = v[6];
            if (fabs(L) < 1e-9) L = 0.0;
            return expr_new_real(L);
        }
    }
    bool mono = true;
    for (int k = 1; k < 7; k++) if (!(fabs(v[k]) >= fabs(v[k - 1]))) mono = false;
    if (mono && fabs(v[6]) > 1e3 * fmax(1.0, fabs(v[0])) * 1e-3 && fabs(v[6]) > fabs(v[0]))
        return pr_missing("Unbounded");
    return pr_missing("Oscillating");
}

static Expr* pr_hasym_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    PrFn f;
    prfn_init(&f, s, g);
    Expr* lo = pr_limit_at(s, &f, -1);
    Expr* hi = pr_limit_at(s, &f, 1);
    prfn_free(&f);
    return mk2(SYM_List, lo, hi);
}

Expr* builtin_pr_horizontal_asymptotes(Expr* res) {
    return pr_each_call("Plot`EstimatePlotRange`HorizontalAsymptotes", res, pr_hasym_one);
}

/* The period of g in the scope's variable vi: a machine real, Missing["QuasiPeriodic", P]
 * for incommensurate waves (P the longest period), None when not periodic. */
Expr* pr_period_expr(PrScope* s, const Expr* g, size_t vi) {
    if (!mentions(g, s->vars[vi])) return expr_new_symbol(SYM_None);
    bool quasi;
    double P = pr_period_q(s, g, vi, &quasi);
    if (!(P > 0)) return expr_new_symbol(SYM_None);
    if (quasi) return mk2(SYM_Missing, expr_new_string("QuasiPeriodic"), expr_new_real(P));
    return expr_new_real(P);
}

static Expr* pr_period_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    return pr_period_expr(s, g, 0);
}

Expr* builtin_pr_period(Expr* res) {
    return pr_each_call("Plot`EstimatePlotRange`Period", res, pr_period_one);
}

/* ------------------------------------------------------------------ */
/* Intersections                                                       */
/* ------------------------------------------------------------------ */

#define PR_MAX_PAIRS_ROUTINE 15

Expr* builtin_pr_intersections(Expr* res) {
    const char* head = "Plot`EstimatePlotRange`Intersections";
    PrScope s;
    Expr* var;
    Expr* g;
    if (!pr_call_1d(head, res, &var, &g, &s)) return NULL;
    Expr** el;
    size_t n = pr_elements(g, &el);
    PrSet acc;
    memset(&acc, 0, sizeof acc);
    bool first = true;
    int pairs = 0;
    if (el) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n && pairs < PR_MAX_PAIRS_ROUTINE; j++, pairs++) {
                Expr* d = pr_eval(&s, mk2(SYM_Plus, expr_copy(el[i]),
                                          mk2(SYM_Times, expr_new_integer(-1), expr_copy(el[j]))));
                PrSet r;
                r.pts = (DVec)DV_INIT;
                r.infinite = false;
                r.period = 0;
                r.acc = NAN;
                if (d && mentions(d, var)) {
                    s.deadline = pr_now() + fmax(0.3, PR_BUDGET_1D / 2) * s.scale;
                    PrCtx c;
                    pr_ctx_open(&c, &s, d);
                    pr_classify(&c, PK_ZEROS, &r);
                    pr_ctx_close(&c);
                }
                expr_free(d);
                pr_set_union(&acc, &r, first);
                first = false;
            }
    }
    Expr* out = pr_set_result(&acc);
    free(acc.pts.v);
    pr_call_1d_done(&s, var, g);
    return out;
}

/* ------------------------------------------------------------------ */
/* CurvatureRegions                                                    */
/* ------------------------------------------------------------------ */

/* The curvature a viewer sees is that of the graph as drawn: x scaled by the
 * window width W, f by its range R over the window and the plot's aspect
 * ratio (height = 0.618 W).  In those units (1/W) the graph's curvature is
 *
 *     kappa = |v''| / (1 + v'^2)^(3/2),   v' = 0.618 W f' / R,  v'' = 0.618 W^2 f'' / R,
 *
 * which is scale-free: 1/kappa is the radius of curvature in window widths.
 * "High": kappa >= max(PR_KAPPA_HIGH_REL * median, PR_KAPPA_HIGH) -- well
 * above the curve's typical bending, and a bend tighter than a window width;
 * "Low": kappa <= PR_KAPPA_LOW (a radius of 20 widths or more: nearly
 * straight) over at least PR_KAPPA_LOW_MIN of the window.  "Peaks": the
 * local maxima of kappa inside the high regions. */
#define PR_KAPPA_N          801
#define PR_KAPPA_ASPECT     0.618
#define PR_KAPPA_HIGH_REL   3.0
#define PR_KAPPA_HIGH       1.0
#define PR_KAPPA_LOW        0.05
#define PR_KAPPA_LOW_MIN    0.05

/* f' and f'' at t from the derivative cache (f'' as the central difference
 * of f' when f'' was not kept: a line's f'' is 0 and dropped), else from
 * central differences of f with step h. */
static bool pr_derivs_at(PrCtx* c, double t, double h, double* d1, double* d2) {
    double a, b, m;
    if (c->f1.body && fat(c, &c->f1, t, d1)) {
        if (c->f2.body) return fat(c, &c->f2, t, d2);
        if (!fat(c, &c->f1, t - h, &a) || !fat(c, &c->f1, t + h, &b)) return false;
        *d2 = (b - a) / (2 * h);
        return true;
    }
    if (!fat(c, &c->f, t - h, &a) || !fat(c, &c->f, t, &m) || !fat(c, &c->f, t + h, &b)) return false;
    *d1 = (b - a) / (2 * h);
    *d2 = (a - 2 * m + b) / (h * h);
    return true;
}

/* kappa sampled over a window. */
typedef struct {
    double lo, hi, W, R;
    double x[PR_KAPPA_N], k[PR_KAPPA_N];
    unsigned char d[PR_KAPPA_N];
    double med;
} PrKappa;

static int pr_dcmp(const void* a, const void* b) { return dbl_cmp(a, b); }

static void pr_kappa_sample(PrCtx* c, double lo, double hi, PrKappa* K) {
    K->lo = lo;
    K->hi = hi;
    K->W = hi - lo;
    double* fv = malloc(sizeof(double) * PR_KAPPA_N);
    int nf = 0;
    for (int i = 0; i < PR_KAPPA_N; i++) {
        K->x[i] = lo + K->W * i / (PR_KAPPA_N - 1);
        double y;
        if (fat(c, &c->f, K->x[i], &y)) fv[nf++] = y;
    }
    /* the range from the 2nd to the 98th percentile: a pole in the window
     * does not flatten everything else */
    K->R = 0;
    if (nf >= 10) {
        qsort(fv, (size_t)nf, sizeof(double), pr_dcmp);
        K->R = fv[(int)(0.98 * (nf - 1))] - fv[(int)(0.02 * (nf - 1))];
        if (!(K->R > 0)) K->R = fv[nf - 1] - fv[0];
    }
    free(fv);
    double h = 1e-4 * K->W;
    double ks[PR_KAPPA_N];
    int nk = 0;
    for (int i = 0; i < PR_KAPPA_N; i++) {
        double d1, d2;
        K->d[i] = K->R > 0 && pr_derivs_at(c, K->x[i], h, &d1, &d2) && isfinite(d1) && isfinite(d2);
        K->k[i] = 0;
        if (!K->d[i]) continue;
        double v1 = PR_KAPPA_ASPECT * K->W * d1 / K->R;
        double v2 = PR_KAPPA_ASPECT * K->W * K->W * d2 / K->R;
        double q = 1 + v1 * v1;
        K->k[i] = fabs(v2) / (q * sqrt(q));
        if (!isfinite(K->k[i])) { K->d[i] = 0; continue; }
        ks[nk++] = K->k[i];
    }
    K->med = 0;
    if (nk) {
        qsort(ks, (size_t)nk, sizeof(double), pr_dcmp);
        K->med = ks[nk / 2];
    }
}

/* Appends {a, b} to an interval list. */
static void pr_push_interval(Expr*** a, size_t* n, size_t* cap, double lo, double hi) {
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *a = realloc(*a, sizeof(Expr*) * *cap); }
    (*a)[(*n)++] = mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

static Expr* pr_expr_list(Expr** a, size_t n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, n);
    free(a);
    return l;
}

/* The high and low regions of a sampled kappa, and the peaks of the high
 * ones. */
static void pr_kappa_regions(const PrKappa* K, double rel, Expr** high, Expr** low, DVec* peaks) {
    double hth = fmax(rel * K->med, PR_KAPPA_HIGH);
    Expr** ha = NULL; size_t hn = 0, hc = 0;
    Expr** la = NULL; size_t ln = 0, lc = 0;
    for (int pass = 0; pass < 2; pass++) {
        int i = 0;
        while (i < PR_KAPPA_N) {
            bool in = K->d[i] && (pass == 0 ? K->k[i] >= hth : K->k[i] <= PR_KAPPA_LOW);
            if (!in) { i++; continue; }
            int j = i;
            while (j + 1 < PR_KAPPA_N && K->d[j + 1]
                   && (pass == 0 ? K->k[j + 1] >= hth : K->k[j + 1] <= PR_KAPPA_LOW)) j++;
            if (pass == 0) {
                pr_push_interval(&ha, &hn, &hc, K->x[i], K->x[j]);
                for (int m = i; m <= j; m++) {
                    bool left = m == 0 || !K->d[m - 1] || K->k[m] > K->k[m - 1];
                    bool right = m == PR_KAPPA_N - 1 || !K->d[m + 1] || K->k[m] >= K->k[m + 1];
                    if (!left || !right) continue;
                    double xp = K->x[m];
                    /* the vertex of the parabola through the three samples */
                    if (m > 0 && m + 1 < PR_KAPPA_N && K->d[m - 1] && K->d[m + 1]) {
                        double a = K->k[m - 1], b = K->k[m], cc = K->k[m + 1];
                        double den = a - 2 * b + cc;
                        if (den < 0) {
                            double off = 0.5 * (a - cc) / den;
                            if (fabs(off) <= 1) xp += off * (K->x[1] - K->x[0]);
                        }
                    }
                    if (fabs(xp) < 1e-9 * K->W) xp = 0.0;
                    dv_push(peaks, xp);
                }
            } else if (K->x[j] - K->x[i] >= PR_KAPPA_LOW_MIN * K->W) {
                pr_push_interval(&la, &ln, &lc, K->x[i], K->x[j]);
            }
            i = j + 1;
        }
    }
    *high = pr_expr_list(ha, hn);
    *low = pr_expr_list(la, ln);
}

static Expr* pr_curvature_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    Expr* rules[5];
    size_t nr = 0;
    if (!mentions(g, s->vars[0])) {
        rules[nr++] = pr_rule("High", mk0_list());
        rules[nr++] = pr_rule("Low", mk0_list());
        rules[nr++] = pr_rule("Peaks", mk0_list());
        return pr_assoc(rules, nr);
    }
    PrCtx c;
    pr_ctx_open(&c, s, g);
    double lo, hi;
    pr_window_1d(s, g, &c.pool, &lo, &hi);
    PrKappa* K = malloc(sizeof(PrKappa));
    pr_kappa_sample(&c, lo, hi, K);
    if (pr_debug()) {
        double kmax = 0;
        for (int i = 0; i < PR_KAPPA_N; i++) if (K->d[i] && K->k[i] > kmax) kmax = K->k[i];
        fprintf(stderr, "[plotrange] curvature: window {%g, %g}, range %g, median %g, max %g\n",
                lo, hi, K->R, K->med, kmax);
    }
    Expr* high;
    Expr* low;
    DVec peaks = DV_INIT;
    if (!(K->R > 0)) {
        /* constant on the window: straight everywhere */
        high = mk0_list();
        low = mk1(SYM_List, mk2(SYM_List, expr_new_real(lo), expr_new_real(hi)));
    } else {
        pr_kappa_regions(K, PR_KAPPA_HIGH_REL, &high, &low, &peaks);
    }
    pr_sort_unique(&peaks);
    rules[nr++] = pr_rule("High", high);
    rules[nr++] = pr_rule("Low", low);
    rules[nr++] = pr_rule("Peaks", pr_real_list(&peaks));
    bool quasi;
    double P = pr_period_q(s, g, 0, &quasi);
    if (P > 0 && !quasi) {
        rules[nr++] = pr_rule("Infinite", expr_new_symbol(SYM_True));
        rules[nr++] = pr_rule("Period", expr_new_real(P));
    }
    free(peaks.v);
    free(K);
    pr_ctx_close(&c);
    return pr_assoc(rules, nr);
}

Expr* builtin_pr_curvature_regions(Expr* res) {
    return pr_each_call("Plot`EstimatePlotRange`CurvatureRegions", res, pr_curvature_one);
}

void pr_curvature_peaks_1d(PrScope* s, const PrPool1* pool, Expr* g, double lo, double hi,
                           double rel, DVec* out) {
    PrCtx c;
    memset(&c, 0, sizeof c);
    c.s = s;
    prfn_init(&c.f, s, g);
    prfn_init(&c.f1, s, pool->g1);
    prfn_init(&c.f2, s, pool->g2);
    PrKappa* K = malloc(sizeof(PrKappa));
    pr_kappa_sample(&c, lo, hi, K);
    if (K->R > 0) {
        Expr* high;
        Expr* low;
        pr_kappa_regions(K, rel, &high, &low, out);
        expr_free(high);
        expr_free(low);
    }
    free(K);
    prfn_free(&c.f);
    prfn_free(&c.f1);
    prfn_free(&c.f2);
}
