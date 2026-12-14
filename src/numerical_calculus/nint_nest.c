/*
 * nint_nest.c -- NIntegrate: the iterated multidimensional rule, in C.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 *
 * NIntegrate[f, {x1, a1, b1}, {x2, a2[x1], b2[x1]}, ...] as nested adaptive
 * quadrature, every level QUADPACK's QAGS (gk_qags_machine): the integrand of
 * level k at x_k is the integral of level k+1 over [a_{k+1}(x_1..x_k),
 * b_{k+1}(..)].  The integrand is compiled once as a d-variable program, and
 * every bound once as a program in the outer variables, so an inner integral
 * costs its samples and nothing else.  (The evaluator's iterated path builds an
 * inner NIntegrate per outer node: re-pre-evaluated, re-probed and recompiled
 * every time, 26-98x scipy's nested QUADPACK on a triangle or a tetrahedron.)
 *
 * Infinite ranges: a half line [c, oo) is mapped onto t in [0, 1) by
 * x = c + t/(1-t), (-oo, c] by x = c - t/(1-t) (Jacobian 1/(1-t)^2); the whole
 * line is split at 0.  QAGS never samples an end of its range, and a sample
 * whose abscissa overflows contributes 0 (the integrand has decayed there).
 *
 * Region integrands (Boole, UnitStep, Piecewise conditions).  Each boundary
 * l == r of a condition is an equation g = l - r = 0, assigned to the
 * innermost integration variable it contains.  Its roots in that variable,
 * functions of the outer variables, are breakpoints of the inner integrals:
 * between them the integrand is smooth, and the jumps sit on panel ends,
 * where the Gauss-Kronrod nodes never fall.  A boundary polynomial in its
 * variable (degree <= NI_NEST_MAX_DEG) has its coefficients compiled and its
 * real roots found exactly at every outer node; any other is scanned for
 * sign changes.  The outer integrands are then continuous but have kinks
 * and square-root points where the inner breakpoints appear, vanish or
 * cross -- so each polynomial boundary is also projected one level out (its
 * discriminant, its values on the inner range's ends, its leading
 * coefficient, its resultants with the level's other boundaries: the
 * cylindrical decomposition's projection), and those equations give the
 * outer breakpoints.  QAGS then sees only endpoint singularities, which its
 * extrapolation settles.  This replaced the quasi-Monte Carlo cell count that
 * gave Boole[x^2 + y^2 <= 1] two digits and no warning.
 *
 * Tolerances: each level asks for NI_NEST_HEADROOM of the relative goal (the
 * outer estimate does not see the inner errors), and an inner integral gets
 * an absolute floor of that goal times the largest integral of its level seen
 * so far, so an inner integral that vanishes does not chase relative digits
 * nothing can see.  An inner integral that misses its goal counts against the
 * result by its excess error relative to its level's scale.
 */

#include "nint_internal.h"

/* Integrands are sampled through the evaluator only when they do not compile;
 * these bound the work of a run (beyond them the call declines to the
 * evaluator's path, or reports what it has). */
#define NI_NEST_QAGS_LIMIT   100       /* QAGS subintervals per 1-D integral  */
#define NI_NEST_HEADROOM     0.1       /* each level's goal, relative to the run's */
#define NI_NEST_RETRY_SUBDIV 200       /* plain GK bisections behind a QAGS miss */
#define NI_NEST_DEFAULT_EVALS 40000000L /* a few seconds of compiled samples   */
#define NI_NEST_MAX_EQS      48        /* boundary equations, with projections */
#define NI_NEST_MAX_LEVELS   16        /* lattice levels placed as exact boundaries */
#define NI_NEST_MAX_DEG      8         /* polynomial boundaries solved exactly */
#define NI_NEST_MAX_BRK      64        /* breakpoints of one inner integral    */
#define NI_NEST_SCAN         32        /* sign-change scan of other boundaries */
#define NI_NEST_RELAX        1e3       /* goal relaxation of the run behind a spent budget */

/* A function of the outer coordinates x[0..nv-1]: a constant, a compiled
 * program, or (when the program does not compile) an expression evaluated by
 * the evaluator with the variables bound. */
typedef struct {
    bool          is_const;
    double        c;
    int           nv;
    AutoCompiled* ac;
    Expr*         expr;            /* owned */
} NestFn;

/* A boundary equation of level k: a polynomial in x_k with coefficient
 * functions of x[0..k-1] (deg > 0), or g itself as a function of x[0..k]
 * (deg == 0). */
typedef struct {
    int    deg;
    NestFn coef[NI_NEST_MAX_DEG + 1];
    NestFn h;
    Expr*  src;                    /* owned: g, for dedup and resultants */
} NestEq;

typedef struct {
    int    lo_kind, hi_kind;       /* 0 finite (lo/hi), +1 +Infinity, -1 -Infinity */
    NestFn lo, hi;
    NestEq eq[NI_NEST_MAX_EQS];
    int    neq;
    double maxw;                   /* largest |integral| x outer Jacobian so far */
} NestLevel;

typedef struct {
    size_t        d;
    Expr*         body;            /* borrowed */
    NiBind*       binds;
    AutoCompiled* ac;
    NestLevel*    lev;             /* d levels */
    double        x[NI_MAX_VARS];
    /* jw[k]: the product of the outer levels' Jacobians at the current node
     * (what an error of level k's integral is multiplied by in the total) */
    double        jw[NI_MAX_VARS + 1];
    double        rq, aq;          /* each level's goal                      */
    double        miss;            /* largest relative excess of an inner integral */
    long          n_eval, max_eval;
    bool          aborted;
    /* a half-line panel of some level did not converge: on a mapped infinite
     * range that is what a divergent integral looks like (its Jacobian
     * 1/(1-t)^2 is not integrable), whatever the outer estimate says */
    long          noconv_inf;
} NiNest2;

/* One QAGS panel of level k: the abscissa map and the inner integral. */
typedef struct {
    NiNest2* N;
    int      k;
    int      map;                  /* NEST_MAP_* */
    double   base, span;
} NestPanel;

/* Panel maps: none; the half lines base + t/(1-t) and base - t/(1-t); and the
 * smoothing x = base + span (3u^2 - 2u^3) of a finite panel of an outer level,
 * whose Jacobian 6 span u (1 - u) vanishes at both ends: the outer integrands
 * of a region or a curved bound have square-root ends (2 Sqrt[1 - x^2] for the
 * disk), which the map makes smooth, so QAGS takes them in a panel or two
 * instead of extrapolating a bisection sequence -- at every node of every
 * enclosing level.  A smooth integrand stays smooth (a polynomial of degree p
 * becomes one of degree 3p + 2, which QK21 still integrates exactly up to
 * p = 9). */
#define NEST_MAP_NONE    0
#define NEST_MAP_HALF_UP 1
#define NEST_MAP_HALF_DN 2
#define NEST_MAP_SMOOTH  3

static const char* nest_var(const NiNest2* N, size_t j) { return N->binds[j].name; }

static void nest_fn_clear(NestFn* f) {
    autocompiled_free(f->ac);
    expr_free(f->expr);
    f->ac = NULL; f->expr = NULL;
}

/* Bind x_0 .. x_{nv-1} to the current coordinates (interpreter path). */
static void nest_bind(NiNest2* N, int nv) {
    for (int j = 0; j < nv; j++) {
        Expr* v = expr_new_real(N->x[j]);
        ni_bind_set(&N->binds[j], v);
        expr_free(v);
    }
    eval_clock_bump();
}

/* Initialise f from e (consumed) as a function of x[0..nv-1]. */
static bool nest_fn_init(NiNest2* N, NestFn* f, Expr* e, int nv) {
    memset(f, 0, sizeof *f);
    f->nv = nv;
    bool free_of = true;
    for (int j = 0; j < nv && free_of; j++)
        if (ni_mentions(e, nest_var(N, (size_t)j))) free_of = false;
    if (free_of) {
        Expr* v = ni_num_endpoint(e);
        expr_free(e);
        bool ok = v && ni_to_double_real(v, &f->c) && isfinite(f->c);
        expr_free(v);
        f->is_const = true;
        return ok;
    }
    const Expr* syms[NI_MAX_VARS];
    Expr* owned[NI_MAX_VARS];
    for (int j = 0; j < nv; j++) { owned[j] = expr_new_symbol(nest_var(N, (size_t)j)); syms[j] = owned[j]; }
    f->ac = autocompile_new(e, syms, (size_t)nv);
    for (int j = 0; j < nv; j++) expr_free(owned[j]);
    f->expr = e;
    return true;
}

static bool nest_fn_eval(NiNest2* N, const NestFn* f, double* out) {
    if (f->is_const) { *out = f->c; return true; }
    if (f->ac && autocompiled_eval_real(f->ac, N->x, out) && isfinite(*out)) return true;
    nest_bind(N, f->nv);
    /* a bound, not an integrand sample: no EvaluationMonitor call */
    Expr* raw = ni_sample_eval_aux(f->expr);
    Expr* num = raw ? numericalize(raw, numeric_machine_spec()) : NULL;
    expr_free(raw);
    bool ok = num && ni_to_double_real(num, out) && isfinite(*out);
    expr_free(num);
    return ok;
}

/* The integrand at the current coordinates. */
static bool nest_sample(NiNest2* N, double _Complex* out) {
    if (++N->n_eval > N->max_eval) { N->aborted = true; return false; }
    if (N->ac) {
        double _Complex z;
        if (autocompiled_eval_complex(N->ac, N->x, &z) && isfinite(creal(z)) && isfinite(cimag(z))) {
            *out = z;
            return true;
        }
    }
    nest_bind(N, (int)N->d);
    Expr* raw = ni_sample_eval(N->body);
    Expr* num = raw ? numericalize(raw, numeric_machine_spec()) : NULL;
    expr_free(raw);
    bool ok = num && ni_to_complex(num, out) && isfinite(creal(*out)) && isfinite(cimag(*out));
    expr_free(num);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Breakpoints                                                        *
 * ------------------------------------------------------------------ */

static double nest_poly_at(const double* c, int deg, double t) {
    double v = c[deg];
    for (int i = deg - 1; i >= 0; i--) v = v * t + c[i];
    return v;
}

/* Real roots of c[0] + c[1] t + ... + c[deg] t^deg in the open (lo, hi)
 * (either end may be infinite), appended to out[*n] (at most maxo).  The
 * roots of the derivative split the range into monotone pieces, each
 * bisected on a sign change; a critical point where the value vanishes to
 * rounding is a double root (a tangency) and is kept. */
static void nest_poly_roots(const double* c0, int deg, double lo, double hi,
                            double* out, int* n, int maxo) {
    double c[NI_NEST_MAX_DEG + 1];
    double m = 0.0;
    for (int i = 0; i <= deg; i++) { c[i] = c0[i]; m = fmax(m, fabs(c[i])); }
    if (!(m > 0.0) || !isfinite(m)) return;
    while (deg > 0 && fabs(c[deg]) <= 1e-13 * m) deg--;
    if (deg == 0) return;
#define NEST_PUSH(r) do { double _r = (r); \
        if (*n < maxo && isfinite(_r) && _r > lo && _r < hi) out[(*n)++] = _r; } while (0)
    if (deg == 1) { NEST_PUSH(-c[0] / c[1]); return; }
    if (deg == 2) {
        double a = c[2], b = c[1], cc = c[0];
        double disc = b * b - 4.0 * a * cc, scale = b * b + fabs(4.0 * a * cc);
        if (disc < -1e-13 * scale) return;
        if (disc < 0.0) disc = 0.0;
        double q = -0.5 * (b + copysign(sqrt(disc), b));
        if (q == 0.0) { NEST_PUSH(0.0); return; }
        NEST_PUSH(q / a);
        if (disc > 0.0) NEST_PUSH(cc / q);
        return;
    }
    /* Cauchy's bound replaces an infinite end */
    double B = 0.0;
    for (int i = 0; i < deg; i++) B = fmax(B, fabs(c[i] / c[deg]));
    B += 1.0;
    double L = fmax(lo, -B), H = fmin(hi, B);
    if (!(L < H)) return;
    double dc[NI_NEST_MAX_DEG];
    for (int i = 1; i <= deg; i++) dc[i - 1] = (double)i * c[i];
    double cr[NI_NEST_MAX_DEG + 2]; int ncr = 0;
    nest_poly_roots(dc, deg - 1, L, H, cr, &ncr, NI_NEST_MAX_DEG);
    qsort(cr, (size_t)ncr, sizeof(double), ni_dbl_cmp);
    double pts[NI_NEST_MAX_DEG + 3]; int np = 0;
    pts[np++] = L;
    for (int i = 0; i < ncr; i++) pts[np++] = cr[i];
    pts[np++] = H;
    for (int i = 0; i + 1 < np; i++) {
        double u = pts[i], v = pts[i + 1];
        double pu = nest_poly_at(c, deg, u), pv = nest_poly_at(c, deg, v);
        if (pu == 0.0 || pv == 0.0 || (pu < 0.0) == (pv < 0.0)) continue;
        for (int it = 0; it < 200 && v - u > 4e-16 * fmax(1.0, fabs(u)); it++) {
            double w = 0.5 * (u + v), pw = nest_poly_at(c, deg, w);
            if (pw == 0.0) { u = v = w; break; }
            if ((pw < 0.0) == (pu < 0.0)) { u = w; pu = pw; } else v = w;
        }
        NEST_PUSH(0.5 * (u + v));
    }
    for (int i = 0; i < ncr; i++) {
        double t = cr[i], mag = 0.0, p = 1.0;
        for (int j = 0; j <= deg; j++) { mag += fabs(c[j]) * p; p *= fabs(t); }
        if (fabs(nest_poly_at(c, deg, t)) <= 1e-12 * mag) NEST_PUSH(t);
    }
#undef NEST_PUSH
}

/* Breakpoints of level k in (lo, hi) at the current outer coordinates,
 * sorted and merged; returns their count. */
static int nest_breakpoints(NiNest2* N, int k, double lo, double hi, double* out) {
    NestLevel* L = &N->lev[k];
    int n = 0;
    for (int e = 0; e < L->neq && n < NI_NEST_MAX_BRK; e++) {
        NestEq* q = &L->eq[e];
        if (q->deg > 0) {
            double c[NI_NEST_MAX_DEG + 1];
            bool ok = true;
            for (int i = 0; i <= q->deg && ok; i++) ok = nest_fn_eval(N, &q->coef[i], &c[i]);
            if (ok) nest_poly_roots(c, q->deg, lo, hi, out, &n, NI_NEST_MAX_BRK);
        } else if (isfinite(lo) && isfinite(hi)) {
            /* sign changes of g on a uniform grid, refined by bisection */
            double save = N->x[k];
            double tp = lo, gp = NAN;
            for (int s = 0; s <= NI_NEST_SCAN && n < NI_NEST_MAX_BRK; s++) {
                double t = lo + (hi - lo) * (double)s / NI_NEST_SCAN, g;
                N->x[k] = t;
                if (!nest_fn_eval(N, &q->h, &g)) { gp = NAN; tp = t; continue; }
                if (s > 0 && isfinite(gp) && g != 0.0 && gp != 0.0 && (g < 0.0) != (gp < 0.0)) {
                    double u = tp, v = t, gu = gp;
                    for (int it = 0; it < 100 && v - u > 4e-16 * fmax(1.0, fabs(u)); it++) {
                        double w = 0.5 * (u + v), gw;
                        N->x[k] = w;
                        if (!nest_fn_eval(N, &q->h, &gw)) break;
                        if ((gw < 0.0) == (gu < 0.0)) { u = w; gu = gw; } else v = w;
                    }
                    double r = 0.5 * (u + v);
                    if (r > lo && r < hi) out[n++] = r;
                }
                tp = t; gp = g;
            }
            N->x[k] = save;
        }
    }
    if (n > 1) {
        qsort(out, (size_t)n, sizeof(double), ni_dbl_cmp);
        double tol = 1e-12 * ((isfinite(lo) && isfinite(hi)) ? hi - lo : 1.0);
        int w = 0;
        for (int i = 0; i < n; i++)
            if (w == 0 || out[i] - out[w - 1] > tol * fmax(1.0, fabs(out[i]))) out[w++] = out[i];
        n = w;
    }
    return n;
}

/* ------------------------------------------------------------------ *
 *  The levels                                                         *
 * ------------------------------------------------------------------ */

static bool nest_integrate(NiNest2* N, int k, double lo, double hi,
                           double _Complex* val, double* err, bool* conv);

static bool nest_panel_f(void* vp, double t, double _Complex* out) {
    NestPanel* P = (NestPanel*)vp;
    NiNest2* N = P->N;
    if (N->aborted) return false;
    double x = t, J = 1.0;
    if (P->map == NEST_MAP_SMOOTH) {
        x = P->base + P->span * t * t * (3.0 - 2.0 * t);
        J = 6.0 * P->span * t * (1.0 - t);
    } else if (P->map) {
        double s = 1.0 - t;
        J = 1.0 / (s * s);
        x = (P->map == NEST_MAP_HALF_UP) ? P->base + t / s : P->base - t / s;
    }
    if (!isfinite(x) || !isfinite(J)) { *out = 0.0; return true; }
    int k = P->k;
    N->x[k] = x;
    double _Complex f;
    if ((size_t)k + 1 == N->d) {
        if (!nest_sample(N, &f)) {
            /* an overflowed sample far out on a mapped axis: decayed */
            if (P->map && P->map != NEST_MAP_SMOOTH && !N->aborted && fabs(x) > 1e100) {
                *out = 0.0;
                return true;
            }
            return false;
        }
    } else {
        NestLevel* L = &N->lev[k + 1];
        double a, b;
        if (L->lo_kind) a = L->lo_kind > 0 ? INFINITY : -INFINITY;
        else if (!nest_fn_eval(N, &L->lo, &a)) return false;
        if (L->hi_kind) b = L->hi_kind > 0 ? INFINITY : -INFINITY;
        else if (!nest_fn_eval(N, &L->hi, &b)) return false;
        double e; bool cv;
        N->jw[k + 1] = N->jw[k] * fabs(J);
        if (!nest_integrate(N, k + 1, a, b, &f, &e, &cv)) return false;
    }
    *out = f * J;
    return isfinite(creal(*out)) && isfinite(cimag(*out));
}

/* One QAGS run of level k over the panel P on [t0, t1]; the plain adaptive
 * rule behind a QAGS miss (QAGS takes bisections that change neither value nor
 * error for roundoff and stops, which is also what a peak narrower than its
 * nodes looks like). */
static GkResult nest_qags(NestPanel* P, double t0, double t1, double abstol, double reltol) {
    GkResult R = gk_qags_machine(nest_panel_f, P, t0, t1, abstol, reltol, NI_NEST_QAGS_LIMIT);
    if (R.status == GK_NOCONV && !P->N->aborted) {
        GkResult R2 = gk_integrate_machine(nest_panel_f, P, t0, t1, abstol, reltol,
                                           NI_NEST_RETRY_SUBDIV, 0, true);
        if (R2.status == GK_OK || (R2.status == GK_NOCONV && R2.abs_err < R.abs_err)) R = R2;
    }
    return R;
}

/* The integral of level k over [lo, hi] at the current outer coordinates
 * (x[0..k-1]).  False when a sample was not numeric (or the budget ran out). */
static bool nest_integrate(NiNest2* N, int k, double lo, double hi,
                           double _Complex* val, double* err, bool* conv) {
    *val = 0.0; *err = 0.0; *conv = true;
    if (lo == hi) return true;
    if (isnan(lo) || isnan(hi)) return false;
    double sign = 1.0;
    if (lo > hi) { double t = lo; lo = hi; hi = t; sign = -1.0; }
    double pts[NI_NEST_MAX_BRK + 3];
    int np = 0;
    pts[np++] = lo;
    np += nest_breakpoints(N, k, lo, hi, pts + 1);
    /* a whole line without breakpoints is split at 0 */
    if (np == 1 && isinf(lo) && isinf(hi)) pts[np++] = 0.0;
    pts[np++] = hi;
    NestLevel* L = &N->lev[k];
    /* an inner level's absolute floor: the goal times the largest weighted
     * integral of the level, over this node's weight (an inner integral far
     * out on a mapped half line is multiplied by a large Jacobian, and its
     * absolute error with it) */
    double wk = N->jw[k] > 0.0 ? N->jw[k] : 1.0;
    double abstol = (k == 0) ? N->aq
                             : fmax(N->aq / wk, NI_NEST_HEADROOM * N->rq * L->maxw / wk);
    double share = abstol / (double)(np - 1);
    double _Complex sum = 0.0;
    double esum = 0.0;
    bool allok = true;
    for (int i = 0; i + 1 < np; i++) {
        NestPanel P = { N, k, NEST_MAP_NONE, 0.0, 0.0 };
        double t0 = pts[i], t1 = pts[i + 1];
        if (isinf(t0) && isinf(t1)) return false;          /* cannot happen */
        if (isinf(t0)) { P.map = NEST_MAP_HALF_DN; P.base = t1; t0 = 0.0; t1 = 1.0; }
        else if (isinf(t1)) { P.map = NEST_MAP_HALF_UP; P.base = t0; t0 = 0.0; t1 = 1.0; }
        else if ((size_t)k + 1 < N->d) {
            P.map = NEST_MAP_SMOOTH; P.base = t0; P.span = t1 - t0; t0 = 0.0; t1 = 1.0;
        }
        GkResult R = nest_qags(&P, t0, t1, share, N->rq);
        if (N->aborted || R.status == GK_NONNUMERIC) return false;
        if (R.status != GK_OK) {
            allok = false;
            if (P.map == NEST_MAP_HALF_UP || P.map == NEST_MAP_HALF_DN) N->noconv_inf++;
        }
        /* a mapped half line integrates in the orientation of t */
        sum += R.value;
        esum += R.abs_err;
    }
    *val = sign * sum;
    *err = esum;
    *conv = allok;
    double mag = cabs(sum);
    if (k > 0) {
        if (mag * wk > L->maxw) L->maxw = mag * wk;
        if (!allok) {
            /* the weighted excess over the RUN's goal, relative to the
             * level's weighted scale */
            double req = fmax(N->aq / wk, N->rq / NI_NEST_HEADROOM * mag);
            double m = (esum - req) * wk / fmax(L->maxw, 1e-300);
            if (m > N->miss) N->miss = m;
        }
    }
    return isfinite(creal(sum)) && isfinite(cimag(sum));
}

/* ------------------------------------------------------------------ *
 *  Setup: bounds and boundary equations                               *
 * ------------------------------------------------------------------ */

/* The level of e: the innermost integration variable it contains (-1: none). */
static int nest_level_of(const NiNest2* N, const Expr* e) {
    for (int j = (int)N->d - 1; j >= 0; j--)
        if (ni_mentions(e, nest_var(N, (size_t)j))) return j;
    return -1;
}

static Expr* nest_call1(const char* head, Expr* a) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ a }, 1));
}
static Expr* nest_call2(const char* head, Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ a, b }, 2));
}
static Expr* nest_call3(const char* head, Expr* a, Expr* b, Expr* c) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ a, b, c }, 3));
}

static bool nest_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Queue of boundary functions g (each = 0 is a boundary) still to place. */
typedef struct { Expr* v[4 * NI_NEST_MAX_EQS]; int n, total; } NestQueue;

/* Queue g, or each distinct non-constant factor of it (a squared factor's
 * double root has no sign change to find). */
static void nest_enqueue(NiNest2* N, NestQueue* Q, Expr* g, bool factor) {
    if (!g) return;
    if (nest_level_of(N, g) < 0 || Q->total >= NI_NEST_MAX_EQS) { expr_free(g); return; }
    if (factor) {
        Expr* fl = nest_call1(SYM_FactorList, expr_copy(g));
        if (nest_is_list(fl) && fl->data.function.arg_count >= 1) {
            for (size_t i = 0; i < fl->data.function.arg_count; i++) {
                Expr* pr = fl->data.function.args[i];
                if (!nest_is_list(pr) || pr->data.function.arg_count != 2) continue;
                Expr* fac = pr->data.function.args[0];
                if (nest_level_of(N, fac) < 0) continue;
                if (Q->n < (int)(sizeof Q->v / sizeof Q->v[0]) && Q->total < NI_NEST_MAX_EQS) {
                    Q->v[Q->n++] = expr_copy(fac);
                    Q->total++;
                }
            }
            expr_free(fl);
            expr_free(g);
            return;
        }
        expr_free(fl);
    }
    if (Q->n < (int)(sizeof Q->v / sizeof Q->v[0])) { Q->v[Q->n++] = g; Q->total++; }
    else expr_free(g);
}

/* Place boundary g (consumed) on its level, and queue its projection. */
static void nest_place(NiNest2* N, NestQueue* Q, Expr* g, Expr** spec_lo, Expr** spec_hi) {
    int k = nest_level_of(N, g);
    if (k < 0) { expr_free(g); return; }
    NestLevel* L = &N->lev[k];
    if (L->neq >= NI_NEST_MAX_EQS) { expr_free(g); return; }
    /* the same boundary twice (a projection that recurs) is placed once */
    for (int e = 0; e < L->neq; e++)
        if (L->eq[e].src && expr_eq(L->eq[e].src, g)) { expr_free(g); return; }
    Expr* var = expr_new_symbol(nest_var(N, (size_t)k));
    NestEq* q = &L->eq[L->neq];
    memset(q, 0, sizeof *q);
    Expr* pq = nest_call2(SYM_PolynomialQ, expr_copy(g), expr_copy(var));
    bool poly = pq && pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True;
    expr_free(pq);
    Expr* cl = poly ? nest_call2(SYM_CoefficientList, expr_copy(g), expr_copy(var)) : NULL;
    int deg = nest_is_list(cl) ? (int)cl->data.function.arg_count - 1 : -1;
    if (deg >= 1 && deg <= NI_NEST_MAX_DEG) {
        bool ok = true;
        q->deg = deg;
        for (int i = 0; i <= deg; i++) {
            if (!ok) { memset(&q->coef[i], 0, sizeof q->coef[i]); continue; }
            ok = nest_fn_init(N, &q->coef[i], expr_copy(cl->data.function.args[i]), k);
        }
        if (!ok) {
            for (int i = 0; i <= deg; i++) nest_fn_clear(&q->coef[i]);
            q->deg = -1;
        }
    } else {
        q->deg = -1;
    }
    if (q->deg < 0) {
        /* not a polynomial of small degree in its variable: scanned */
        q->deg = 0;
        if (!nest_fn_init(N, &q->h, expr_copy(g), k + 1)) q->deg = -1;
    }
    bool placed = q->deg >= 0;
    if (placed) L->neq++;
    /* projection one level out (k >= 1 only) */
    if (placed && k >= 1) {
        if (q->deg >= 2) {
            nest_enqueue(N, Q, nest_call2(SYM_Discriminant, expr_copy(g), expr_copy(var)), true);
            nest_enqueue(N, Q, expr_copy(cl->data.function.args[q->deg]), true);
        }
        /* where a root meets an end of the level's range */
        Expr* ends[2] = { spec_lo[k], spec_hi[k] };
        for (int s = 0; s < 2; s++) {
            if (!ends[s]) continue;
            Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                                           (Expr*[]){ expr_copy(var), expr_copy(ends[s]) }, 2);
            nest_enqueue(N, Q, nest_call2(SYM_ReplaceAll, expr_copy(g), rule), q->deg > 0);
        }
        /* crossings with the level's earlier polynomial boundaries */
        if (q->deg > 0)
            for (int e = 0; e < L->neq - 1; e++)
                if (L->eq[e].deg > 0 && L->eq[e].src)
                    nest_enqueue(N, Q, nest_call3(SYM_Resultant, expr_copy(g),
                                                  expr_copy(L->eq[e].src), expr_copy(var)), true);
    }
    expr_free(cl);
    expr_free(var);
    if (placed) q->src = g; else expr_free(g);
}

/* ------------------------------------------------------------------ *
 *  Entry                                                              *
 * ------------------------------------------------------------------ */

/* Collect the boundary functions l - r of the region conditions of `body`. */
static void nest_region_boundaries(const Expr* body, Expr*** gs, size_t* ng) {
    Expr** eqs = NULL; size_t ne = 0, cap = 0;
    ni_region_boundaries(body, false, &eqs, &ne, &cap);
    *gs = malloc((ne ? ne : 1) * sizeof(Expr*));
    *ng = 0;
    for (size_t i = 0; i < ne; i++) {
        Expr* eq = eqs[i];
        if (eq && eq->type == EXPR_FUNCTION && eq->data.function.arg_count == 2) {
            Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Subtract),
                (Expr*[]){ expr_copy(eq->data.function.args[0]),
                           expr_copy(eq->data.function.args[1]) }, 2));
            if (g) (*gs)[(*ng)++] = g;
        }
        expr_free(eq);
    }
    free(eqs);
}

/* The level sets of the lattice heads (Floor[u], Round[u], Mod[u, c], ...;
 * ni_region_lattice) as boundary functions, queued on Q.  The levels u
 * reaches are read off an interval enclosure of u over the integration
 * region (each variable an Interval over its range, a dependent range
 * enclosed through the Intervals of the variables it depends on), so none
 * is missed; each level off + k period becomes the boundary u - level, which
 * is polynomial when u is and so gets exact roots and projections.  Beyond
 * NI_NEST_MAX_LEVELS levels, or when u is not enclosed, the jumps are the
 * sign changes of Sin[Pi (u - off)/period], which the scan finds. */
static void nest_lattice_boundaries(NiNest2* N, NestQueue* Q, const Expr* body, Expr** specs) {
    NiLattice* lat = NULL; size_t nl = 0, cap = 0;
    ni_region_lattice(body, &lat, &nl, &cap);
    if (nl == 0) { free(lat); return; }
    /* the enclosure rules  x_j -> Interval[{min lo_j, max hi_j}] */
    size_t d = N->d;
    Expr** rules = malloc(d * sizeof(Expr*));
    size_t nr = 0;
    for (size_t j = 0; j < d; j++) {
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), NULL, nr);
        for (size_t q = 0; q < nr; q++) rl->data.function.args[q] = expr_copy(rules[q]);
        Expr* lo = nest_call2(SYM_ReplaceAll, expr_copy(specs[j]->data.function.args[1]), expr_copy(rl));
        Expr* hi = nest_call2(SYM_ReplaceAll, expr_copy(specs[j]->data.function.args[2]), rl);
        Expr* mn = nest_call1(SYM_Min, nest_call1(SYM_N, lo));
        Expr* mx = nest_call1(SYM_Max, nest_call1(SYM_N, hi));
        Expr* iv = nest_call1(SYM_Interval, expr_new_function(expr_new_symbol(SYM_List),
                                                              (Expr*[]){ mn, mx }, 2));
        rules[nr++] = expr_new_function(expr_new_symbol(SYM_Rule),
                                        (Expr*[]){ expr_new_symbol(nest_var(N, j)), iv }, 2);
    }
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, nr);
    free(rules);
    for (size_t i = 0; i < nl; i++) {
        NiLattice* L = &lat[i];
        if (nest_level_of(N, L->u) < 0) continue;
        double umin = NAN, umax = NAN, p = NAN, off = NAN;
        Expr* rg = nest_call1(SYM_N, nest_call2(SYM_ReplaceAll, expr_copy((Expr*)L->u), expr_copy(rl)));
        Expr* a = nest_call1(SYM_Min, expr_copy(rg));
        Expr* b = nest_call1(SYM_Max, rg);
        Expr* pn = nest_call1(SYM_N, expr_copy(L->period));
        Expr* on = nest_call1(SYM_N, expr_copy(L->off));
        bool ok = ni_to_double_real(a, &umin) && ni_to_double_real(b, &umax)
               && ni_to_double_real(pn, &p) && ni_to_double_real(on, &off)
               && isfinite(umin) && isfinite(umax) && p != 0.0 && isfinite(p) && isfinite(off);
        expr_free(a); expr_free(b); expr_free(pn); expr_free(on);
        double kmin = 0.0, kmax = -1.0;
        if (ok) {
            p = fabs(p);
            kmin = ceil((umin - off) / p);
            kmax = floor((umax - off) / p);
        }
        if (ok && kmax < kmin) continue;               /* u stays inside one level */
        if (ok && kmax - kmin + 1.0 <= NI_NEST_MAX_LEVELS) {
            Expr* pe = nest_call1(SYM_Abs, expr_copy(L->period));
            for (double k = kmin; k <= kmax; k += 1.0) {
                /* u - (off + k |period|) */
                Expr* lev = nest_call2(SYM_Plus, expr_copy(L->off),
                                       nest_call2(SYM_Times, expr_new_integer((int64_t)k), expr_copy(pe)));
                nest_enqueue(N, Q, nest_call2(SYM_Subtract, expr_copy((Expr*)L->u), lev), false);
            }
            expr_free(pe);
        } else {
            Expr* arg = nest_call2(SYM_Times, expr_new_symbol(SYM_Pi),
                            nest_call2(SYM_Divide, nest_call2(SYM_Subtract, expr_copy((Expr*)L->u),
                                                              expr_copy(L->off)),
                                       expr_copy(L->period)));
            nest_enqueue(N, Q, nest_call1(SYM_Sin, arg), false);
        }
    }
    expr_free(rl);
    for (size_t i = 0; i < nl; i++) { expr_free(lat[i].period); expr_free(lat[i].off); }
    free(lat);
}

Expr* ni_try_nested(Expr* body, Expr** specs, size_t d, const NiOpts* o, bool region) {
    if (d < 2 || d > NI_MAX_VARS || o->prec_mpfr || o->exclusions) return NULL;
    for (size_t j = 0; j < d; j++) {
        Expr* s = specs[j];
        if (s->type != EXPR_FUNCTION || s->data.function.arg_count != 3
            || s->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
        /* a bound may depend on outer variables only */
        for (size_t q = j; q < d; q++) {
            const char* v = specs[q]->data.function.args[0]->data.symbol.name;
            if (ni_mentions(s->data.function.args[1], v) || ni_mentions(s->data.function.args[2], v))
                return NULL;
        }
    }
    NiNest2 N;
    memset(&N, 0, sizeof N);
    N.d = d;
    N.body = body;
    N.binds = malloc(d * sizeof(NiBind));
    N.lev = calloc(d, sizeof(NestLevel));
    if (!N.binds || !N.lev) { free(N.binds); free(N.lev); return NULL; }
    for (size_t j = 0; j < d; j++)
        ni_bind_snapshot(&N.binds[j], specs[j]->data.function.args[0]->data.symbol.name);

    bool ok = true;
    Expr* spec_lo[NI_MAX_VARS];
    Expr* spec_hi[NI_MAX_VARS];
    for (size_t j = 0; j < d && ok; j++) {
        NestLevel* L = &N.lev[j];
        Expr* ends[2] = { specs[j]->data.function.args[1], specs[j]->data.function.args[2] };
        for (int s = 0; s < 2 && ok; s++) {
            Expr* nv = ni_num_endpoint(ends[s]);
            NiBound b;
            ni_classify(nv, &b);
            expr_free(nv);
            int kind = 0;
            if (b.kind == NI_B_PINF) kind = 1;
            else if (b.kind == NI_B_NINF) kind = -1;
            else if (b.kind == NI_B_CPLX || b.kind == NI_B_CRAY) ok = false;
            if (s == 0) L->lo_kind = kind; else L->hi_kind = kind;
            if (!ok) break;
            if (kind == 0) {
                NestFn* f = (s == 0) ? &L->lo : &L->hi;
                ok = nest_fn_init(&N, f, expr_copy(ends[s]), (int)j);
            }
            (s == 0 ? spec_lo : spec_hi)[j] = kind ? NULL : ends[s];
        }
    }

    if (ok && region) {
        Expr** gs; size_t ng;
        nest_region_boundaries(body, &gs, &ng);
        NestQueue Q; Q.n = 0; Q.total = 0;
        for (size_t i = 0; i < ng; i++) nest_enqueue(&N, &Q, gs[i], false);
        free(gs);
        nest_lattice_boundaries(&N, &Q, body, specs);
        /* breadth-first: the projections of a boundary are queued behind it */
        for (int qi = 0; qi < Q.n; qi++) {
            Expr* g = Q.v[qi];
            Q.v[qi] = NULL;
            nest_place(&N, &Q, g, spec_lo, spec_hi);
        }
    }

    Expr* out = NULL;
    if (ok) {
        const Expr* syms[NI_MAX_VARS];
        Expr* owned[NI_MAX_VARS];
        for (size_t j = 0; j < d; j++) { owned[j] = expr_new_symbol(nest_var(&N, j)); syms[j] = owned[j]; }
        /* Compiled -> False / EvaluationMonitor: interpreter samples only */
        N.ac = o->cx->no_compile ? NULL : autocompile_new(body, syms, d);
        for (size_t j = 0; j < d; j++) expr_free(owned[j]);

        double reltol, abstol;
        ni_machine_tols(o, &reltol, &abstol);
        N.rq = NI_NEST_HEADROOM * reltol;
        N.aq = NI_NEST_HEADROOM * abstol;
        N.max_eval = (o->max_points > 0) ? o->max_points : NI_NEST_DEFAULT_EVALS;

        N.jw[0] = 1.0;
        NestLevel* L0 = &N.lev[0];
        double a = L0->lo_kind ? (L0->lo_kind > 0 ? INFINITY : -INFINITY) : L0->lo.c;
        double b = L0->hi_kind ? (L0->hi_kind > 0 ? INFINITY : -INFINITY) : L0->hi.c;
        double _Complex val; double err; bool conv;
        bool done = nest_integrate(&N, 0, a, b, &val, &err, &conv) && !N.aborted;
        /* The budget ran out (not a non-numeric sample, not a MaxPoints the
         * user set): the goal is out of the rule's reach in the time it was
         * given -- four levels of endpoint singularities, Boole[x y < z w]
         * on the unit 4-cube, cost ~10^9 samples at the default goal.  Run
         * once more at NI_NEST_RELAX times the goal on a fresh budget, and
         * report the error that run achieves against the call's goal: a
         * value good to the error it states, where the fallback (randomised
         * QMC) gave 4 digits. */
        if (!done && N.aborted && N.n_eval > N.max_eval && o->max_points <= 0) {
            N.aborted = false;
            N.n_eval = 0;
            N.miss = 0.0;
            N.noconv_inf = 0;
            for (size_t j = 0; j < d; j++) N.lev[j].maxw = 0.0;
            N.rq *= NI_NEST_RELAX;
            N.aq *= NI_NEST_RELAX;
            done = nest_integrate(&N, 0, a, b, &val, &err, &conv) && !N.aborted;
        }
        if (done) {
            double total_err = err + (N.miss > 0.0 ? N.miss * cabs(val) : 0.0);
            bool met = total_err <= fmax(abstol, reltol * cabs(val));
            if (N.noconv_inf > 0)
                ni_warn("ncvb", "the integration over an infinite range failed to converge "
                        "(%ld half-line integrals did not settle); the integral may be "
                        "divergent. Returning the best estimate obtained.", N.noconv_inf);
            else if (!met) ni_warn_goal(o, total_err, cabs(val));
            out = ni_from_complex_d(val);
        }
    }

    for (size_t j = d; j-- > 0;) ni_bind_restore(&N.binds[j]);
    autocompiled_free(N.ac);
    for (size_t j = 0; j < d; j++) {
        NestLevel* L = &N.lev[j];
        nest_fn_clear(&L->lo);
        nest_fn_clear(&L->hi);
        for (int e = 0; e < L->neq; e++) {
            NestEq* q = &L->eq[e];
            if (q->deg > 0) for (int i = 0; i <= q->deg; i++) nest_fn_clear(&q->coef[i]);
            else nest_fn_clear(&q->h);
            expr_free(q->src);
        }
    }
    free(N.lev);
    free(N.binds);
    return out;
}
