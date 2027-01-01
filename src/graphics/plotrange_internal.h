/* plotrange_internal.h -- the internals shared by the plot-range estimators
 * (plotrange.c) and the feature routines built on them
 * (plotrange_features.c: Plot`EstimatePlotRange`<Kind>, plotrange_features2d.c:
 * Plot3D`EstimatePlotRange`<Kind>).  Design: docs/design/plot_range_estimation.md
 * (§12 describes the routines, the source tags and the classifiers).
 *
 * Not a public interface: everything here exists so that the estimators and
 * the routines read ONE set of candidates per function -- the symbolic
 * equations and the numeric scans run once per scope, each candidate tagged
 * with the source it came from -- and so that a routine's answer is, by
 * construction, a classified subset of what the estimator saw. */
#ifndef MATHILDA_GRAPHICS_PLOTRANGE_INTERNAL_H
#define MATHILDA_GRAPHICS_PLOTRANGE_INTERNAL_H

#include "expr.h"
#include "iter.h"
#include "mtime.h"
#include "eval.h"
#include "sym_names.h"
#include "compile/autocompile.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#define PR_DEFAULT_HALF   10.0     /* the fallback window [-10, 10] */
#define PR_GRID           401      /* uniform 1-D grid size */
#define PR_GRID2          41       /* 2-D grid size per axis */
#define PR_MAX_FEATURES   4096
#define PR_MAX_SOLUTIONS  256      /* per equation */
#define PR_MAX_EQUATIONS  48
#define PR_MAX_LEAVES     4000     /* a derivative larger than this is not used */
#define PR_MAG_CAP        1e15     /* largest |bound| returned */
#define PR_MIN_DEFINED    0.2      /* fraction of defined samples required */
#define PR_BUDGET_1D      2.0      /* seconds, scaled by MATHILDA_TC_SCALE */
#define PR_BUDGET_SYM_1D  0.3
#define PR_BUDGET_2D      3.0
#define PR_SOLVE_SECS     0.06     /* Solve is exact and fast when it succeeds */
#define PR_NSOLVE_SECS    0.03     /* the numeric stage covers the same box */
#define PR_HP_DIGITS      40
#define PR_HP_MAX_PROBES  400      /* per estimate, to bound the cost */

enum { PR_HP_UNKNOWN = 0, PR_HP_NONREAL = 1, PR_HP_REAL = 2 };

/* ------------------------------------------------------------------ */
/* Candidate sources                                                    */
/* ------------------------------------------------------------------ */

/* Every candidate position is tagged with the source that produced it.  The
 * estimator unions all of them; each feature routine draws on a mask of them
 * and classifies (docs/design/plot_range_estimation.md §12). */
enum {
    PR_SRC_NONE = 0,
    PR_SRC_F,        /* f == 0 solved; exact zeros and sign changes of f     */
    PR_SRC_F1,       /* f' == 0 solved; zeros and sign changes of f'         */
    PR_SRC_F2,       /* f'' == 0 solved; zeros and sign changes of f''       */
    PR_SRC_DEN,      /* Denominator[Together[f]] == 0                        */
    PR_SRC_HOLE,     /* Denominator[f] == 0 as written (removable points)    */
    PR_SRC_POLE,     /* pole arguments: Tan/Sec/Cot/Csc, negative powers     */
    PR_SRC_STEP,     /* step arguments (UnitStep, Sign), Piecewise/If/Which/
                        Boole conditions                                     */
    PR_SRC_DOMAIN,   /* radicands, Log/ArcSin/ArcCos/ArcCosh/ArcTanh/ArcCoth
                        arguments; numeric domain transitions                */
    PR_SRC_KINK,     /* Abs / Max / Min / Clip kinks                         */
    PR_SRC_NUMJUMP,  /* numeric jumps of f on the uniform grids              */
    PR_SRC_SECTION,  /* 2-D: features of a 1-D section                       */
    PR_SRC_CRIT,     /* 2-D: critical points (gradient == 0; grid cells)     */
    PR_SRC_RIDGE,    /* 2-D: grid ridges / valleys (f_x or f_y sign changes) */
    PR_SRC_CURV,     /* curvature peaks of a bounded transition as drawn: found
                        in the first window, so added after it is chosen
                        (pr_estimate_1d_pool), then the window is chosen again */
    PR_SRC_N
};
#define PR_SRC_BIT(t) (1u << (t))

/* ------------------------------------------------------------------ */
/* Small utilities                                                     */
/* ------------------------------------------------------------------ */

/* A growable list of machine reals.  With `track` set every value also gets
 * the tag `cur` in t[] (the candidate pools); otherwise t stays NULL and the
 * vector is freed with free(v), as everywhere in the estimators. */
typedef struct {
    double* v;
    size_t n, cap;
    unsigned char* t;
    unsigned char cur;
    bool track;
} DVec;

#define DV_INIT { NULL, 0, 0, NULL, 0, false }

static inline void dv_push(DVec* d, double x) {
    if (!isfinite(x) || fabs(x) > 1e300 || d->n >= PR_MAX_FEATURES) return;
    if (d->n == d->cap) {
        d->cap = d->cap ? 2 * d->cap : 64;
        d->v = realloc(d->v, sizeof(double) * d->cap);
        if (d->track) d->t = realloc(d->t, d->cap);
    }
    if (d->track) d->t[d->n] = d->cur;
    d->v[d->n++] = x;
}

static inline void dv_free(DVec* d) {
    free(d->v);
    free(d->t);
    d->v = NULL;
    d->t = NULL;
    d->n = d->cap = 0;
}

static inline int dbl_cmp(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

static inline Expr* mk1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(h), args, 1);
}
static inline Expr* mk2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), args, 2);
}
static inline Expr* mk3(const char* h, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c };
    return expr_new_function(expr_new_symbol(h), args, 3);
}

static inline bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static inline const char* head_name(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head
        || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    return e->data.function.head->data.symbol.name;
}

static inline bool mentions(const Expr* e, const Expr* var) {
    return iter_expr_mentions_symbol(e, var->data.symbol.name);
}

static inline int sgn(double v) { return (v > 0) - (v < 0); }

/* Node count of `e`, stopping at `cap`. */
size_t pr_leaf_count(const Expr* e, size_t cap);

/* MATHILDA_PLOTRANGE_DEBUG=1 traces where each feature comes from. */
bool pr_debug(void);
void pr_trace(const char* what, int k, double x);

/* ------------------------------------------------------------------ */
/* Scope: the shadowed variables, the clock, guarded evaluation        */
/* ------------------------------------------------------------------ */

/* The solution families (Solve answers with C[k]) met while a pool is built,
 * each with the source tag of its equation: the routines read their spacing
 * and accumulation point from them. */
#define PR_MAX_FAMILIES 32
typedef struct {
    Expr* e[PR_MAX_FAMILIES];          /* owned copies of the family values */
    unsigned char tag[PR_MAX_FAMILIES];
    int n;
} PrFamilies;

#define PR_MAX_VARS 3   /* ContourPlot3D / RegionPlot3D scopes have three */

typedef struct {
    Expr*       vars[PR_MAX_VARS];
    size_t      nvar;
    IterShadow  tok[PR_MAX_VARS];
    double      deadline;   /* absolute, mth_mono_seconds */
    double      scale;      /* MATHILDA_TC_SCALE */
    PrFamilies* fams;       /* NULL, or where pr_family records families */
} PrScope;

static inline double pr_now(void) { return mth_mono_seconds(); }

static inline bool pr_expired(const PrScope* s) {
    return pr_now() >= s->deadline || eval_abort_raised();
}

void  pr_scope_open(PrScope* s, Expr** vars, size_t nvar, double budget);
void  pr_scope_close(PrScope* s);
void  pr_unbind(PrScope* s);
Expr* pr_eval(PrScope* s, Expr* call);
/* The body as the estimator reads it: evaluated, or held as written when it
 * calls a user definition whose rules carry conditions. */
Expr* pr_eval_body(PrScope* s, const Expr* body);
/* Does e call a user definition whose rules carry conditions (the case in
 * which pr_eval_body holds the body)? */
bool  pr_has_conditional_defs(const Expr* e, int depth);
/* g - h, held likewise when either calls such a definition. */
Expr* pr_difference(PrScope* s, const Expr* g, const Expr* h);
/* g - h as its zeros are sought: exact where the inputs are approximate,
 * Together when not much larger (issue #344). */
Expr* pr_difference_exact(PrScope* s, const Expr* g, const Expr* h);
Expr* pr_guarded(PrScope* s, Expr* call, double secs);
bool  pr_mentions_any(PrScope* s, const Expr* e);

/* ------------------------------------------------------------------ */
/* Samplers and high-precision probes                                  */
/* ------------------------------------------------------------------ */

/* A real-valued function of the scope's variables: compiled when possible,
 * else evaluated by the interpreter with the variables bound. */
typedef struct {
    Expr*         body;   /* borrowed; NULL = unavailable */
    AutoCompiled* ac;
} PrFn;

void   prfn_init(PrFn* f, PrScope* s, Expr* body);
void   prfn_free(PrFn* f);
bool   prfn_eval(PrScope* s, const PrFn* f, const double* xs, double* out);
bool   prfn_at(PrScope* s, const PrFn* f, double x, double* out);
double pr_value_at(PrScope* s, const Expr* e, size_t vi, double t, double other);

extern int pr_hp_budget;        /* 40-digit probes left in this estimate */
int  pr_hp_eval(PrScope* s, const Expr* e, const double* xs, int* sg, double* mag);
int  pr_hp_at(PrScope* s, const Expr* e, double x, int* sg, double* mag);
/* Is the machine zero of e at x (neighbours xl, xr) a zero at 40/150 digits?
 * False when the precise values are reals of one strict sign beside a value
 * not small, or when every digit cancels at all three points. */
bool pr_hp_zero(PrScope* s, const Expr* e, double xl, double x, double xr);
bool pr_hp_undefined(PrScope* s, const Expr* e, const double* xs);

/* ------------------------------------------------------------------ */
/* Periodicity, derivatives, Solve                                     */
/* ------------------------------------------------------------------ */

double pr_period_q(PrScope* s, const Expr* g, size_t vi, bool* quasi);
double pr_period(PrScope* s, const Expr* g, size_t vi);
Expr*  pr_derivative(PrScope* s, const Expr* g, const Expr* var);
void   pr_solve_1d(PrScope* s, const Expr* h, const Expr* var, DVec* feat, bool* unbounded);
/* Read a Solve / NSolve answer: each numeric value of vars[k] pushed to
 * feat[k] (NULL: skipped; feat has PR_MAX_VARS entries), families expanded
 * when `families`; false when r is not a List of solutions. */
bool   pr_read_solutions(PrScope* s, const Expr* r, DVec* feat[PR_MAX_VARS], bool* unbounded,
                         bool families);
bool   pr_has_C(const Expr* e);
/* The domain of the InterpolatingFunction(s) g applies to the variable vi
 * (affine arguments mapped back, several intersected); false when none
 * (plotrange.c, issue #345). */
bool   pr_interp_window(PrScope* s, const Expr* g, size_t vi, double* lo, double* hi);

/* ------------------------------------------------------------------ */
/* Window selection helpers                                            */
/* ------------------------------------------------------------------ */

void pr_sort_unique(DVec* f);
bool pr_crowded_outer_decades(const DVec* f);
bool pr_limit(PrScope* s, const PrFn* f, int side, double* L);
bool pr_range(PrScope* s, const PrFn* f, double lo, double hi, double* fmin, double* fmax);

/* The feature hull behind a window chosen by pr_select. */
typedef struct {
    double a, b;     /* the hull [a, b] (a == b: a single feature) */
    bool bounded;    /* false: no hull (unbounded features, or none) */
    bool none;       /* no features at all: the window is the default */
    size_t n;        /* features in the hull */
} PrHull;

/* Window selection and the safeguards (plotrange.c, §4.4 and §6 of the
 * design): shared by the curve estimators (plotrange_curves.c). */
bool pr_select(DVec* f, bool unbounded, size_t need, double wave, double* lo, double* hi,
               PrHull* hull);
bool pr_sane(double* lo, double* hi);
bool pr_finalize_1d(PrScope* s, const PrFn* f, double* lo, double* hi, bool periodic);
void pr_fallback_1d(PrScope* s, const PrFn* f, double* lo, double* hi);
void pr_extend_to_limit(PrScope* s, const PrFn* f, int side, double L, double cap,
                        double* lo, double* hi);
void pr_widen_1d(PrScope* s, const PrFn* f, const PrHull* h, double* lo, double* hi);
void pr_verify_features(PrScope* s, const PrFn* f, DVec* feat);
double pr_wave_scale(PrScope* s, const Expr* g, size_t vi);
bool pr_finalize_2d(PrScope* s, const PrFn* f, double r[4], const bool periodic[2]);
/* g /. rule (both owned), evaluated, or substituted under Hold when g calls a
 * conditional user definition. */
Expr* pr_replace_body(PrScope* s, Expr* g, Expr* rule);
/* Small enough and free of heads Solve must not see (Piecewise, Floor, ...). */
bool pr_solvable(const Expr* h);
/* The 1-D numeric stage over f (and its derivatives): sign changes, domain
 * transitions, jumps, each pushed with ktag[k] (fns[k]). */
void pr_numeric_1d(PrScope* s, const PrFn* fns, const unsigned char* ktag, int nf, DVec* feat);

/* ------------------------------------------------------------------ */
/* Candidate pools                                                     */
/* ------------------------------------------------------------------ */

/* The candidates of a function of one variable: everything the 1-D
 * estimator's symbolic and numeric stages find, tagged, plus what was
 * computed on the way (derivatives, families, per-source unboundedness).
 * Built once (pr_pool1_build); the estimator and every routine read it. */
typedef struct {
    Expr*      g;              /* borrowed */
    Expr*      g1, *g2;        /* owned: f', f'' as sampled (NULL: none) */
    DVec       feat;           /* tracked: the raw candidates */
    bool       unbounded;      /* infinitely many (families, Floor-type) */
    bool       unb[PR_SRC_N];  /* per source */
    PrFamilies fams;
} PrPool1;

void pr_pool1_build(PrScope* s, Expr* g, PrPool1* pool, double sym_until);
void pr_pool1_free(PrPool1* pool);
/* Appends to `out` the candidates of `pool` whose source is in `mask`; returns
 * whether any of those sources found infinitely many. */
bool pr_pool1_collect(const PrPool1* pool, unsigned mask, DVec* out);
/* The estimator's candidates: the union of every 1-D feature routine's own
 * sources (plotrange_features.c); returns whether any has infinitely many. */
bool pr_estimator_candidates_1d(const PrPool1* pool, DVec* out);
/* The peaks of the curvature of g as drawn in [lo, hi] (plotrange_features.c,
 * CurvatureRegions) where it stands at least `rel` times its median (and
 * above 1), appended to out. */
void pr_curvature_peaks_1d(PrScope* s, const PrPool1* pool, Expr* g, double lo, double hi,
                           double rel, DVec* out);
/* The estimator's window for g read from a pool built for it. */
void pr_window_1d(PrScope* s, Expr* g, const PrPool1* pool, double* lo, double* hi);

/* A point of the plane with the source that produced it, and how well it is
 * placed (0: exact, from Solve; else the grid step it was found to). */
typedef struct { double x, y, tol; unsigned char tag; } PrPt;

typedef struct { PrPt* p; size_t n, cap; } PrPts;

static inline void pts_push(PrPts* P, double x, double y, unsigned char tag, double tol) {
    if (!isfinite(x) || !isfinite(y) || P->n >= PR_MAX_FEATURES) return;
    if (P->n == P->cap) {
        P->cap = P->cap ? 2 * P->cap : 32;
        P->p = realloc(P->p, sizeof(PrPt) * P->cap);
    }
    P->p[P->n].x = x;
    P->p[P->n].y = y;
    P->p[P->n].tag = tag;
    P->p[P->n].tol = tol;
    P->n++;
}

/* Sort, snap near-zero coordinates, drop near duplicates (within the larger
 * of 1e-7 relative and the placement tolerance); the points as a List of
 * {x, y} (plotrange_features2d.c). */
void  pts_sort_unique(PrPts* P);
Expr* pts_list(const PrPts* P);

typedef struct { double x[4], y[4]; int n; } CritPts;

/* The candidates of a function of two variables: the per-axis coordinates
 * the 2-D estimator selects from (tagged), and, for the routines, the points
 * behind them -- Solve's solutions and the grid classes' extreme cells --
 * with the source of each, and which sources are unbounded (a Solve family,
 * a grid class that reaches the edge of the widest grid). */
typedef struct {
    Expr*   g;                 /* borrowed */
    Expr*   gx, *gy;           /* owned partial derivatives (NULL: none) */
    DVec    feat[2];           /* tracked: per-axis candidates */
    bool    unb[2];            /* per axis: infinitely many */
    PrPts   pts;               /* candidate points */
    bool    unb_src[PR_SRC_N]; /* per source: a Solve family */
    bool    loc_src[PR_SRC_N]; /* per source: a grid class localized on some grid */
    bool    unloc_src[PR_SRC_N]; /* per source: a grid class reaching a grid's edge */
} PrPool2;

/* Solve (then NSolve on the box |x|, |y| < 100 when `nsolve_too`) a List of
 * expressions, each == 0 (owned): coordinates to fx / fy with fx->cur's tag,
 * points to pool->pts when pool is given (plotrange.c). */
void pr_solve_2d(PrScope* s, Expr* eqs, DVec* fx, DVec* fy, double secs, bool nsolve_too,
                 CritPts* crit, PrPool2* pool);

void pr_pool2_build(PrScope* s, Expr* g, const PrFn* f, PrPool2* pool);
/* Is the source unbounded in the pool: a Solve family, or a grid class that
 * reached a grid's edge and was never localized? */
bool pr_pool2_unbounded(const PrPool2* pool, int tag);
/* The estimator's window r = {xmin, xmax, ymin, ymax} for g from a pool built
 * for it. */
void pr_window_2d(PrScope* s, Expr* g, const PrPool2* pool, double r[4]);
void pr_pool2_free(PrPool2* pool);
bool pr_pool2_collect(const PrPool2* pool, int axis, unsigned mask, DVec* out);
/* The 2-D estimator's candidates along `axis`: the union of every 2-D feature
 * routine's own sources (plotrange_features2d.c). */
bool pr_estimator_candidates_2d(const PrPool2* pool, int axis, DVec* out);

/* Symmetries of f(x, y): f(x, y) = f(y, x); f even (1) / odd (2) / neither
 * (0) in vars[a]. */
bool pr_swap_symmetric(PrScope* s, const PrFn* f);
int  pr_parity_kind(PrScope* s, const PrFn* f, int a);

/* The period of g in vars[vi] as a routine answers it: a machine real,
 * Missing["QuasiPeriodic", P], or None. */
Expr* pr_period_expr(PrScope* s, const Expr* g, size_t vi);

/* Variables of a routine call: args[1 .. nvars] (symbols), else the free
 * variables of the body; false (with head::novar / head::ivar) when they
 * cannot be determined. */
bool pr_call_vars(const char* head, Expr* res, size_t nvars, Expr** vars);

/* A point set as the 1-D routines answer it: finite, or infinite with
 * representatives, a period or an accumulation point (plotrange_features.c). */
typedef struct {
    DVec   pts;       /* sorted, unique */
    bool   infinite;
    double period;    /* 0: none */
    double acc;       /* NAN: none */
} PrSet;

/* The member of a Solve family at C[_] = k (or +-Infinity, kinf = +-1); NAN
 * when not a real or its condition fails. */
double pr_family_at(PrScope* s, const Expr* val, int64_t k, int kinf);
/* A common spacing of the points nearest the origin; 0 when none. */
double pr_spacing(const DVec* v);
/* The routine's answer for a set: a List of reals, or the infinite-set
 * Association (representatives kept); the set's points may be trimmed. */
Expr* pr_set_result(PrSet* r);
void  pr_set_union(PrSet* a, PrSet* b, bool first);
/* The zeros of g in the scope's (single) variable, as Plot`EstimatePlotRange`Zeros. */
void  pr_zeros_set(PrScope* s, Expr* g, PrSet* out);

/* The free variables of a held body (copies in out[0 .. min(count, cap)),
 * the count returned), read as the iterator-less plots read them; and the
 * head::novar message when they are not as many as wanted (plotrange.c). */
size_t pr_free_vars(Expr* body, Expr** out, size_t cap, size_t want);
void   pr_novar(const char* head, Expr* body, size_t want, size_t got);

/* ------------------------------------------------------------------ */
/* Asymptotic behaviour as x -> +-Infinity (plotrange_asymptotic.c)    */
/* ------------------------------------------------------------------ */

enum {
    PA_UNKNOWN = 0, PA_CONSTANT, PA_LINEAR, PA_POLYNOMIAL, PA_EXPONENTIAL, PA_LOGARITHMIC,
    PA_OSCILLATORY, PA_OSC_UNBOUNDED, PA_UNDEFINED, PA_N
};

/* One side's behaviour: the kind, the leading term (exact, owned; NULL:
 * unknown), the asymptote a x + b (Constant: a = 0; Linear with a settling
 * offset) both as machine reals and as the line expression (owned), whether
 * f oscillates out there (-1: not known), and the growth order p of a
 * Polynomial (NAN: unknown). */
typedef struct {
    int    kind;
    Expr*  leading;
    bool   has_line;
    double a, b;
    Expr*  line;
    int    oscillates;
    double power;
    bool   damped;     /* a damped / growing oscillation (pr_damped) */
    Expr*  envelope;   /* its exact envelope (owned; NULL: unknown) */
} PrAsym;

/* The behaviour of g (borrowed; f its sampler) toward side * Infinity in the
 * scope's first variable: Limit under the scope's budget first, the 40-digit
 * ladder 10^4 .. 10^12 when the symbolic route declines. */
void  pr_asymptotic(PrScope* s, const Expr* g, const PrFn* f, int side, PrAsym* out);
void  pr_asym_free(PrAsym* a);
const char* pr_asym_kind_name(int kind);
Expr* pr_asym_expr(const PrAsym* a);
Expr* pr_asym_both(PrScope* s, const Expr* g);
/* HorizontalAsymptotes' answer for a side: the limit, or Missing[why]. */
Expr* pr_asym_horizontal(const PrAsym* a);
/* Extend the window's end on `side` until f is within 5% of the window's
 * vertical extent of the line a x + b (and stays so beyond); at most `cap`
 * from the old end, unchanged when not reached. */
void  pr_extend_to_line(PrScope* s, const PrFn* f, int side, double a, double b, double cap,
                        double* lo, double* hi);

/* The asymptote of the curve {xc(t), yc(t)} as t -> side * Infinity, from
 * each component's behaviour: a vertical line (x tends to a constant, y
 * grows), a horizontal one, or y == m x + c (m = lim y/x, c = lim y - m x).
 * line = {nx, ny, d}: the line nx x + ny y == d, (nx, ny) a unit normal. */
bool  pr_curve_asymptote(PrScope* s, const Expr* xc, const Expr* yc, int side, double line[3]);
/* Extend the t-window's end on `side` until the curve is within 5% of its
 * drawn extent of the line (and stays so beyond); at most `cap` from the
 * old end, unchanged when not reached. */
void  pr_extend_curve_to_line(PrScope* s, const PrFn* fx, const PrFn* fy, int side, const double line[3],
                              double cap, double* lo, double* hi);

/* ------------------------------------------------------------------ */
/* Damped and growing oscillation (plotrange_asymptotic.c)             */
/* ------------------------------------------------------------------ */

enum { PD_EXPONENTIAL = 0, PD_GAUSSIAN, PD_ALGEBRAIC, PD_OTHER, PD_N };

/* One side's pseudo-periodic oscillation under a monotone envelope: the
 * pseudo-period 2 Pi/omega, the exact envelope (owned; NULL when only the
 * numeric route saw it), its kind and rate (e-folding rate, coefficient of
 * x^2, or power; NAN for Other), the direction, and for a Gaussian its
 * centre. */
typedef struct {
    bool   found;
    double period;
    Expr*  envelope;
    int    kind;
    double rate;
    bool   growth;
    double center;
} PrDamped;

/* g (borrowed, f its sampler) toward side * Infinity in the scope's first
 * variable: symbolically, an envelope times periodic factors (additive
 * constants aside); else numerically, from the heights of the oscillation's
 * half-swings over its tail. */
void  pr_damped(PrScope* s, const Expr* g, const PrFn* f, int side, PrDamped* out);
void  pr_damped_free(PrDamped* d);
/* <|"-Infinity" -> d, "Infinity" -> d|> for g in the scope's variable. */
Expr* pr_damped_both(PrScope* s, const Expr* g);
/* The window rule for a damped / growing oscillation (exponential or
 * Gaussian envelope): a decaying side until the envelope is at 5% of its value
 * at the anchor (the origin, or the envelope's peak), at least half a
 * pseudo-period; a growing side until it has grown by e^(1/2), at most two
 * pseudo-periods.  Sides without one keep their end.  False (the
 * window untouched) when neither side has one. */
bool  pr_damped_window(PrScope* s, const Expr* g, const PrFn* f, double* lo, double* hi);

/* ------------------------------------------------------------------ */
/* Helpers of the curve plots shared with the 3-D plots                */
/* (plotrange_curves.c)                                                */
/* ------------------------------------------------------------------ */

#define PC_MAX_CURVES  8
/* A window end rounded by floor/ceil x step, replaced by the short decimal
 * it stands for (1.2, not 1.2000000000000002). */
double pc_tidy(double v);
/* The equations of a (evaluated) contour body: each lhs == rhs gives
 * lhs - rhs; with `all`, any other element is read as f == 0.  At most
 * PC_MAX_CURVES, owned. */
void   pc_collect_equations(PrScope* s, const Expr* g, bool all, Expr** hs, int* n);
/* Does the body (or a List in it) hold an equation? */
bool   pc_has_equation(const Expr* g);
/* The boundaries of a region: every comparison in it (through And / Or /
 * Not / Xor / lists, chains split) gives a - b.  At most PC_MAX_CURVES. */
void   pc_collect_boundaries(PrScope* s, const Expr* c, Expr** hs, int* n);
/* The region's indicator If[pred, 1., 0.] (owned). */
Expr*  pc_indicator(const Expr* g);
/* Is g a single curve (a List of at least two non-Lists)? */
bool   pp_is_curve(const Expr* g);
/* The least T > 0 after which the space curve g (a List of components in the
 * scope's first variable) repeats up to a translation, r(t + T) = r(t) + shift
 * with shift != 0 (a helix); 0 when none (plotrange_3d.c, §20). */
double pp_translation_period(PrScope* s, const Expr* g, double shift[3]);

/* Runs a per-function routine over the body of a routine call (1-D, quiet,
 * budgeted); a List body gives a List (plotrange_features.c). */
typedef Expr* (*PrPerFunction)(PrScope* s, Expr* g, void* data);
Expr* pr_each_call(const char* head, Expr* res, PrPerFunction fn);

#endif /* MATHILDA_GRAPHICS_PLOTRANGE_INTERNAL_H */
