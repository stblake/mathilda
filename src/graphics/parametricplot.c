/* parametricplot.c — ParametricPlot[body, {t, tmin, tmax}, opts...]
 *                  — ParametricPlot[body, {t, tmin, tmax}, {r, rmin, rmax}, opts...]
 *
 * HoldAll: the body and all iterator specs are unevaluated when received.
 *
 * One-iterator form:
 *   body must evaluate to {x, y} for each t. Single body or
 *   {body1, body2,...} (list of bodies) for multi-curve.
 *   Adaptive 2D sampling with a Euclidean chord-deviation flatness test.
 *   Output: Graphics[{Line[...], ...}, opts].
 *
 * Two-iterator form:
 *   body evaluates to {x, y} for each (t, r) pair.
 *   Samples a PlotPoints x PlotPoints grid and builds Polygon[] quads,
 *   like Plot3D but mapped back into the xy-plane.
 *   Output: Graphics[{Polygon[...], ...}, opts].
 *
 * In both forms the body can be any expression that evaluates to a
 * 2-element numeric list: a literal {fx, fy}, or a computed form such as
 * r^2 * {Sqrt[t] Cos[t], Sin[t]}, as long as the result has head List and
 * exactly two finite-real elements. */

#include "parametricplot.h"
#include "plot_common.h"
#include "plotrange.h"
#include "plot.h"          /* plot_pole_exclusions, plot_band_trim */
#include "graphics_options.h"
#include "compile/autocompile.h"   /* machine fast path for each coordinate */
#include "iter.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "common.h"
#include "message.h"
#include "checked_alloc.h"   /* mth_alloc2_ok: the PlotPoints grid */
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ---- Shared evaluation context ---- */

typedef struct {
    Expr* var1;             /* first (or only) iterator variable */
    Expr* var2;             /* second iterator variable; NULL for 1-iterator form */
    Expr* body;             /* expression that evaluates to {x, y} when vars are set */
    Expr* region_function;  /* borrowed; NULL = no filter */
    /* The two coordinate components compiled separately.  The engine returns one
     * machine number per program, and a parametric body IS a pair, so a single
     * program cannot express it — but the pair is written out literally as
     * List[x(t), y(t)], so each half compiles on its own.  Both NULL unless both
     * compiled: half a fast path would still pay for the whole interpreter
     * round-trip and only complicate the parity story. */
    AutoCompiled* acx;
    AutoCompiled* acy;
    double cur[2];          /* the parameter values of the sample being tested */
    size_t ncur;
} ParamEvalCtx;

/* Compile the two components of a literal {x(t), y(t)} body against the
 * iterator variables.  A non-literal body (a symbol, or f[t] that returns a
 * pair) is left to the interpreter. */
static void param_ctx_compile(ParamEvalCtx* ctx) {
    ctx->acx = ctx->acy = NULL;
    const Expr* b = ctx->body;
    if (!b || b->type != EXPR_FUNCTION || b->data.function.head->type != EXPR_SYMBOL
        || b->data.function.head->data.symbol.name != SYM_List
        || b->data.function.arg_count != 2)
        return;
    const Expr* vars[2] = { ctx->var1, ctx->var2 };
    size_t nv = ctx->var2 ? 2 : 1;
    ctx->acx = autocompile_new(b->data.function.args[0], vars, nv);
    ctx->acy = ctx->acx ? autocompile_new(b->data.function.args[1], vars, nv) : NULL;
    if (!ctx->acy) { autocompiled_free(ctx->acx); ctx->acx = NULL; }
}

static void param_ctx_free(ParamEvalCtx* ctx) {
    autocompiled_free(ctx->acx); ctx->acx = NULL;
    autocompiled_free(ctx->acy); ctx->acy = NULL;
}

/* RegionFunction gets f[x, y, u] (f[x, y, u, v] for a surface), as in the reference (audit
 * ParametricPlot#3); a function of the point alone, f[x, y] or f[x], is still read. */
static bool param_region_ok(const ParamEvalCtx* ctx, double x, double y) {
    if (!ctx->region_function) return true;
    if (ctx->ncur > 0) {
        Expr* a[4] = { expr_new_real(x), expr_new_real(y), NULL, NULL };
        for (size_t i = 0; i < ctx->ncur; i++) a[2 + i] = expr_new_real(ctx->cur[i]);
        Expr* call = expr_new_function(expr_copy(ctx->region_function), a, 2 + ctx->ncur);
        Expr* r = evaluate(call);
        expr_free(call);
        bool t = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
        bool f = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_False;
        expr_free(r);
        if (t) return true;
        if (f) return false;
    }
    return eval_region(ctx->region_function, x, y);
}

/* Evaluate ctx->body (with vars already set in the symbol table) and
 * extract the resulting {x, y} pair.  Returns true on success.
 * The evaluator owns the result; we free it here. */
static bool eval_body_xy(ParamEvalCtx* ctx, double* x_out, double* y_out) {
    /* A sample at a singular point (1/t at t = 0) is simply excluded: its
     * Power::infy / Infinity::indet are sampling noise, neither printed nor
     * seen by Check[] (audit PolarPlot#2, ParametricPlot3D#3). */
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* result = evaluate(ctx->body);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    bool ok = false;
    if (result && result->type == EXPR_FUNCTION
        && result->data.function.head->type == EXPR_SYMBOL
        && result->data.function.head->data.symbol.name == SYM_List
        && result->data.function.arg_count == 2) {
        double x, y;
        if (plot_sample_real(result->data.function.args[0], &x)
            && plot_sample_real(result->data.function.args[1], &y)
            && param_region_ok(ctx, x, y)) {
            *x_out = x; *y_out = y; ok = true;
        }
    }
    expr_free(result);
    return ok;
}

/* Evaluate the body at the given variable values.
 *
 * This is the ONE place that binds the iterator variables, and it binds them
 * only when the interpreter is actually reached — the compiled path never
 * touches the symbol table, which is most of what makes it fast. */
static bool param_eval_at(ParamEvalCtx* ctx, const double* vals, size_t nvals,
                          double* x_out, double* y_out) {
    ctx->ncur = nvals > 2 ? 2 : nvals;
    for (size_t i = 0; i < ctx->ncur; i++) ctx->cur[i] = vals[i];
    if (ctx->acx) {
        double x, y;
        if (plot_sample_compiled(ctx->acx, vals, &x) && isfinite(x)
            && plot_sample_compiled(ctx->acy, vals, &y) && isfinite(y)) {
            if (!param_region_ok(ctx, x, y)) return false;
            *x_out = x; *y_out = y;
            return true;
        }
        /* Fall through: a component that declines may still have a real value
         * the interpreter can produce. */
    }
    /* symtab_add_own_value COPIES its replacement, so the temporary is ours to
     * free — passing expr_new_real(...) inline leaked one Expr per sample, which
     * is what this path did before the fast path existed to expose it. */
    Expr* v1 = expr_new_real(vals[0]);
    symtab_add_own_value(ctx->var1->data.symbol.name, ctx->var1, v1);
    expr_free(v1);
    if (nvals > 1 && ctx->var2) {
        Expr* v2 = expr_new_real(vals[1]);
        symtab_add_own_value(ctx->var2->data.symbol.name, ctx->var2, v2);
        expr_free(v2);
    }
    return eval_body_xy(ctx, x_out, y_out);
}

/* Set var1 = t and evaluate the body (1-iterator form). */
static bool param_eval(double t, ParamEvalCtx* ctx, double* x_out, double* y_out) {
    return param_eval_at(ctx, &t, 1, x_out, y_out);
}

/* ---- 2D adaptive sampler (1-iterator form) ---- */

typedef struct {
    double t, x, y;
    bool   valid;
    bool   break_before;
} ParamPt;

/* Maximum Euclidean deviation of the curve from the chord the renderer draws,
 * as a fraction of the sampled bounding-box diagonal. This is the primary
 * refinement driver, mirroring FLAT_TOL in sampling.c -- kept at the SAME
 * 0.0006 so a parametric curve refines to the same sub-pixel smoothness a
 * y=f(x) Plot does. The diagonal is the honest normaliser here (a parametric
 * curve is not a graph of x, so neither axis is privileged), which makes this
 * marginally tighter per-axis than sampling.c's y-range normalisation -- as it
 * should be, since screen error is Euclidean in both axes at once.
 *
 * At the previous 0.0025 the refiner barely engaged: a default unit circle
 * stopped at depth 1 (49 points, visibly faceted); at 0.0006 it reaches depth 2
 * (~97 points, smooth), and roses/Lissajous figures scale up proportionally.
 * PolarPlot delegates here, so it inherits this directly. */
#define PARAM_FLAT_TOL 0.0006

typedef struct {
    ParamPt* pts;
    size_t   len;
    size_t   cap;
    long     max_points;
    bool     pending_break;
} ParamBuf;

static void pbuf_push(ParamBuf* buf, double t, double x, double y) {
    if (buf->len == buf->cap) {
        buf->cap *= 2;
        buf->pts = realloc(buf->pts, sizeof(ParamPt) * buf->cap);
    }
    ParamPt* p = &buf->pts[buf->len++];
    p->t = t; p->x = x; p->y = y;
    p->valid = true;
    p->break_before = buf->pending_break;
    buf->pending_break = false;
}

static bool pbuf_capped(const ParamBuf* buf) {
    return buf->max_points > 0 && (long)buf->len >= buf->max_points;
}

static void param_subdivide(ParamEvalCtx* ctx, ParamBuf* buf,
                             double at, double ax, double ay, bool a_ok,
                             double bt, double bx, double by, bool b_ok,
                             int depth, int max_rec, double diag) {
    if (pbuf_capped(buf) || depth >= max_rec) {
        if (b_ok) pbuf_push(buf, bt, bx, by);
        else buf->pending_break = true;
        return;
    }

    double mt = (at + bt) / 2.0, mx = 0.0, my = 0.0;
    bool m_ok = param_eval(mt, ctx, &mx, &my);

    if (a_ok && b_ok && m_ok) {
        double lx = (ax + bx) / 2.0, ly = (ay + by) / 2.0;
        double dev = sqrt((mx-lx)*(mx-lx) + (my-ly)*(my-ly));

        /* Three-probe anti-aliasing (mirrors sampling.c). */
        double q1t = (at + mt) / 2.0, q3t = (mt + bt) / 2.0;
        double q1x = 0.0, q1y = 0.0, q3x = 0.0, q3y = 0.0;
        bool q1_ok = param_eval(q1t, ctx, &q1x, &q1y);
        bool q3_ok = param_eval(q3t, ctx, &q3x, &q3y);
        if (q1_ok && q3_ok) {
            double d1 = sqrt((q1x-(ax+0.25*(bx-ax)))*(q1x-(ax+0.25*(bx-ax)))
                           + (q1y-(ay+0.25*(by-ay)))*(q1y-(ay+0.25*(by-ay))));
            double d3 = sqrt((q3x-(ax+0.75*(bx-ax)))*(q3x-(ax+0.75*(bx-ax)))
                           + (q3y-(ay+0.75*(by-ay)))*(q3y-(ay+0.75*(by-ay))));
            if (d1 > dev) dev = d1;
            if (d3 > dev) dev = d3;
        }
        if (dev < PARAM_FLAT_TOL * diag) {
            pbuf_push(buf, bt, bx, by);
            return;
        }
    }

    param_subdivide(ctx, buf, at, ax, ay, a_ok, mt, mx, my, m_ok, depth+1, max_rec, diag);
    param_subdivide(ctx, buf, mt, mx, my, m_ok, bt, bx, by, b_ok, depth+1, max_rec, diag);
}

static ParamPt* param_sample(ParamEvalCtx* ctx,
                               double tmin, double tmax,
                               long plot_points, int max_rec, long max_pts,
                               double diag_given, size_t* out_count) {
    *out_count = 0;
    if (!ctx || !(tmin < tmax) || plot_points < 2) return NULL;

    double* gt  = malloc(sizeof(double) * (size_t)plot_points);
    double* gx  = malloc(sizeof(double) * (size_t)plot_points);
    double* gy  = malloc(sizeof(double) * (size_t)plot_points);
    bool*   gok = malloc(sizeof(bool)   * (size_t)plot_points);

    double xlo = 1e300, xhi = -1e300, ylo = 1e300, yhi = -1e300;
    for (long i = 0; i < plot_points; i++) {
        double t = tmin + (tmax - tmin) * (double)i / (double)(plot_points - 1);
        if (i == plot_points - 1) t = tmax;
        gt[i] = t;
        gok[i] = param_eval(t, ctx, &gx[i], &gy[i]);
        if (gok[i]) {
            if (gx[i] < xlo) xlo = gx[i];
            if (gx[i] > xhi) xhi = gx[i];
            if (gy[i] < ylo) ylo = gy[i];
            if (gy[i] > yhi) yhi = gy[i];
        }
    }
    double xspan = (xhi > xlo) ? (xhi - xlo) : 1.0;
    double yspan = (yhi > ylo) ? (yhi - ylo) : 1.0;
    double diag  = sqrt(xspan*xspan + yspan*yspan);
    if (diag < 1e-12) diag = 1.0;
    /* a piece beside a pole: the caller's robust scale, not this piece's
     * extent (which the pole's values make huge, and the sampling coarse) */
    if (diag_given > 0) diag = diag_given;

    ParamBuf buf;
    buf.cap   = (size_t)plot_points * 4;
    buf.pts   = malloc(sizeof(ParamPt) * buf.cap);
    buf.len   = 0;
    buf.max_points   = max_pts;
    buf.pending_break = false;

    if (gok[0]) pbuf_push(&buf, gt[0], gx[0], gy[0]);
    else buf.pending_break = true;

    for (long i = 0; i + 1 < plot_points && !pbuf_capped(&buf); i++) {
        param_subdivide(ctx, &buf,
                         gt[i],   gx[i],   gy[i],   gok[i],
                         gt[i+1], gx[i+1], gy[i+1], gok[i+1],
                         0, max_rec, diag);
    }

    free(gt); free(gx); free(gy); free(gok);

    if (buf.len == 0) { free(buf.pts); return NULL; }
    *out_count = buf.len;
    return buf.pts;
}

/* ---- Option parsing ---- */

typedef struct {
    long  plot_points;      /* samples in the first variable (curves: the seed grid) */
    long  plot_points2;     /* samples in the second variable (regions only) */
    int   max_recursion;
    long  max_plot_points;
    GfxMesh mesh;           /* shared Mesh grammar: a curve draws points (All:
                             * every sample; n / positions / Full: at those t),
                             * a region lines of constant t and r */
    Expr* mesh_style;       /* borrowed; held MeshStyle; NULL = default */
    Expr* region_function;  /* borrowed */
    Expr* color_function;   /* borrowed */
    bool  color_function_scaling;
} ParamSampleOpts;

/* `opts_start`: index of the first trailing Rule[] arg in res.
 * `default_plot_points`: 50 for 1-iterator (adaptive, matching Plot's seed
 *   density -- the initial grid is the anti-alias floor the refiner cannot
 *   recover), 75 for 2-iterator (uniform grid).
 * For 1-iterator form: 2.  For 2-iterator form: 3. */
static bool split_options_param(Expr* res, size_t opts_start, long default_plot_points,
                                  ParamSampleOpts* sopts,
                                  Expr*** pass_out, size_t* pass_count_out,
                                  Expr** single_color_out) {
    sopts->plot_points            = default_plot_points;
    sopts->plot_points2           = default_plot_points;
    sopts->max_recursion          = 6;
    sopts->max_plot_points        = -1;
    gfx_mesh_parse(NULL, 2, &sopts->mesh);     /* None */
    sopts->mesh_style             = NULL;
    sopts->region_function        = NULL;
    sopts->color_function         = NULL;
    sopts->color_function_scaling = true;
    *single_color_out = NULL;

    size_t argc = res->data.function.arg_count;
    size_t cap  = (argc > opts_start ? argc - opts_start : 0) + 4 + 1; /* PlotRangePadding */
    Expr** pass = malloc(sizeof(Expr*) * cap);
    size_t n    = 0;

    bool have_axes = false, have_aspect = false, have_style = false, have_frame = false;

#define PFAIL() do { for (size_t k_ = 0; k_ < n; k_++) expr_free(pass[k_]); free(pass); \
        gfx_mesh_free(&sopts->mesh); expr_free(*single_color_out); *single_color_out = NULL; return false; } while (0)

    for (size_t i = opts_start; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) {
            /* audit ParametricPlot#6: a stray argument after the iterators */
            char* bs = expr_to_string(arg);
            char* cs = expr_to_string(res);
            mth_message("ParametricPlot", "nonopt",
                        "Options expected (instead of %s) beyond position %zu in %s. "
                        "An option must be a rule or a list of rules.",
                        bs ? bs : "?", opts_start, cs ? cs : "?");
            free(bs); free(cs);
            PFAIL();
        }
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_PlotPoints) {
            /* n, Automatic, or {n1, n2}: n1 samples in the first parameter and
             * n2 in the second (issue #193).  A curve has one parameter and
             * reads n1. */
            long v1 = sopts->plot_points, v2 = sopts->plot_points2;
            if (!parse_plot_points_pair("ParametricPlot", rhs, &v1, &v2)) PFAIL();
            sopts->plot_points = v1; sopts->plot_points2 = v2;
        } else if (name == SYM_MaxRecursion) {
            /* n >= 0 or Automatic (the routine's default), as in Plot3D */
            if (!gfx_max_recursion(rhs, sopts->max_recursion, &sopts->max_recursion)) PFAIL();
        } else if (name == SYM_MaxPlotPoints) {
            Expr* v = evaluate(rhs);
            bool is_inf = (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Infinity);
            long lv = -1;
            bool ok = is_inf;
            if (!ok && v->type == EXPR_INTEGER && v->data.integer > 0) { lv = v->data.integer; ok = true; }
            expr_free(v);
            if (!ok) PFAIL();
            sopts->max_plot_points = lv;
        } else if (name == SYM_Mesh) {
            /* the shared Mesh grammar (None, All, Full, Automatic, n,
             * {n1, n2}, positions); an invalid value is Mesh::ilevels */
            gfx_mesh_option(rhs, 2, &sopts->mesh);
        } else if (name == SYM_MeshStyle) {
            sopts->mesh_style = rhs;
        } else if (name == SYM_RegionFunction) {
            sopts->region_function = rhs;
        } else if (name == SYM_ColorFunction) {
            sopts->color_function = rhs;
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            sopts->color_function_scaling = !(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_PlotStyle) {
            Expr* style = plot_style_checked(evaluate(rhs));
            if (!style) continue;
            have_style = true;
            if (*single_color_out) expr_free(*single_color_out);
            *single_color_out = style;
            Expr* a[2] = { expr_copy(lhs), expr_copy(*single_color_out) };
            pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        } else if (name == SYM_AspectRatio) {
            have_aspect = true;
            if (rhs->type == EXPR_SYMBOL
                && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_Full
                    || rhs->data.symbol.name == SYM_None)) {
                pass[n++] = expr_copy(arg);
            } else {
                double v;
                Expr* val = (numericize_bound(rhs, &v) && v > 0)
                    ? expr_new_real(v) : expr_new_symbol(SYM_Automatic);
                Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), val };
                pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
            }
        } else {
            if (name == SYM_Axes)  have_axes  = true;
            if (name == SYM_Frame) {
                if (!(rhs->type == EXPR_SYMBOL
                      && (rhs->data.symbol.name == SYM_False || rhs->data.symbol.name == SYM_None)))
                    have_frame = true;
            }
            Expr* val = evaluate(rhs);   /* borrows: no copy to leak */
            Expr* a[2] = { expr_copy(lhs), val };
            pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    if (!have_axes && !have_frame) {
        Expr* a[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_True) };
        pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_aspect) {
        /* Automatic (true geometry: equal unit lengths on x and y), as in
         * the reference; the renderer shapes the window from the data extent. */
        Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), expr_new_symbol(SYM_Automatic) };
        pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_style) {
        Expr* rgb_a[3] = { expr_new_real(0.2), expr_new_real(0.4), expr_new_real(0.8) };
        Expr* rgb = expr_new_function(expr_new_symbol(SYM_RGBColor), rgb_a, 3);
        Expr* a[2] = { expr_new_symbol(SYM_PlotStyle), expr_copy(rgb) };
        pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        *single_color_out = rgb;
    }

    *pass_out       = pass;
    *pass_count_out = n;
    return true;
#undef PFAIL
}

/* ---- Primitive assembly: 1-iterator (Line) form ---- */

/* The displayed band of a curve plot (ParametricPlot, PolarPlot): the extent
 * of every curve, each coordinate's runaway tails at a pole trimmed as Plot
 * trims its y-band (plot_band_trim, read against the parameter). */
typedef struct {
    double lo[2], hi[2];
    bool   any;
    bool   clipped;
} ParamBand;

static void param_add_band(ParamBand* band, const ParamPt* pts, size_t n) {
    PlotPoint* pp = malloc(sizeof(PlotPoint) * n);
    for (int a = 0; a < 2; a++) {
        for (size_t i = 0; i < n; i++) {
            pp[i].x = pts[i].t;
            pp[i].y = a == 0 ? pts[i].x : pts[i].y;
            pp[i].valid = true;
            pp[i].break_before = pts[i].break_before;
        }
        double lo, hi;
        if (plot_band_trim(pp, n, false, false, &lo, &hi)) band->clipped = true;
        if (!band->any || lo < band->lo[a]) band->lo[a] = lo;
        if (!band->any || hi > band->hi[a]) band->hi[a] = hi;
    }
    band->any = true;
    free(pp);
}

/* Sample the curve over [tmin, tmax], broken at the poles of its components
 * in t (Tan/Sec/Cot/Csc arguments, negative powers: plot_pole_exclusions, as
 * Plot's Exclusions -> Automatic does), so a pole is a gap, not a stroke
 * across the picture, and its tails can be trimmed from the band.  Many
 * pieces share four grids' worth of PlotPoints, as in Plot. */
static ParamPt* param_sample_split(ParamEvalCtx* ctx, Expr* body, Expr* var1, double tmin, double tmax,
                                   const ParamSampleOpts* sopts, size_t* out_count) {
    double* excl = NULL;
    size_t nexcl = 0;
    if (body->type == EXPR_FUNCTION && body->data.function.head->type == EXPR_SYMBOL
        && body->data.function.head->data.symbol.name == SYM_List && !sopts->region_function)
        for (size_t k = 0; k < body->data.function.arg_count && k < 2; k++)
            excl = plot_pole_exclusions(body->data.function.args[k], var1, tmin, tmax, excl, &nexcl);
    /* only the poles inside the range: one at an end is a gap of the
     * sampler already (PolarPlot[1/t, {t, 0, 2 Pi}] samples as before) */
    double eps = (tmax - tmin) * 1e-6;
    size_t m = 0;
    for (size_t i = 0; i < nexcl; i++)
        if (excl[i] > tmin + eps && excl[i] < tmax - eps) excl[m++] = excl[i];
    nexcl = m;
    if (nexcl == 0) {
        free(excl);
        return param_sample(ctx, tmin, tmax, sopts->plot_points, sopts->max_recursion,
                            sopts->max_plot_points, 0.0, out_count);
    }
    /* The flatness scale of every piece: the diagonal of the robust ranges
     * of the curve over a uniform grid of the whole range (a pole's spike
     * clipped, as plot_robust_yrange does for the band). */
    double diag = 0.0;
    {
        enum { G = 401 };
        double* gx = malloc(sizeof(double) * G);
        double* gy = malloc(sizeof(double) * G);
        size_t ng = 0;
        for (int i = 0; i < G; i++) {
            double t = tmin + (tmax - tmin) * (i + 0.5) / G;
            if (param_eval(t, ctx, &gx[ng], &gy[ng])) ng++;
        }
        if (ng >= 8) {
            double a, b, c, d;
            plot_robust_yrange(gx, ng, &a, &b);
            plot_robust_yrange(gy, ng, &c, &d);
            diag = sqrt((b - a) * (b - a) + (d - c) * (d - c));
        }
        free(gx);
        free(gy);
    }
    /* the pieces between the poles, an epsilon gap at each */
    double* cut = malloc(sizeof(double) * (2 * nexcl + 2));
    size_t nc = 0;
    double lo = tmin;
    for (size_t i = 0; i < nexcl; i++) {
        if (excl[i] <= lo + eps) continue;
        cut[nc++] = lo;
        cut[nc++] = excl[i] - eps;
        lo = excl[i] + eps;
    }
    cut[nc++] = lo;
    cut[nc++] = tmax;
    free(excl);
    size_t npieces = nc / 2;
    ParamPt* all = NULL;
    size_t n = 0, cap = 0;
    for (size_t r = 0; r < npieces; r++) {
        double a = cut[2 * r], b = cut[2 * r + 1];
        if (!(a < b)) continue;
        long rpp = sopts->plot_points;
        if (npieces > 4) {
            double share = ceil(4.0 * (double)rpp * (b - a) / (tmax - tmin));
            if (share < (double)rpp) rpp = share < 4.0 ? 4 : (long)share;
        }
        size_t rn;
        ParamPt* rp = param_sample(ctx, a, b, rpp, sopts->max_recursion, sopts->max_plot_points, diag, &rn);
        for (size_t i = 0; i < rn; i++) {
            if (n == cap) { cap = cap ? 2 * cap : 256; all = realloc(all, sizeof(ParamPt) * cap); }
            all[n] = rp[i];
            if (i == 0 && n > 0) all[n].break_before = true;
            n++;
        }
        free(rp);
    }
    free(cut);
    *out_count = n;
    if (n == 0) { free(all); return NULL; }
    return all;
}

static Expr** build_param_curve(Expr* body, Expr* var1,
                                  double tmin, double tmax,
                                  const ParamSampleOpts* sopts,
                                  Expr* curve_color, ParamBand* band,
                                  size_t* out_count) {
    *out_count = 0;

    ParamEvalCtx ctx = { .var1 = var1, .var2 = NULL, .body = body,
                          .region_function = sopts->region_function };
    param_ctx_compile(&ctx);

    size_t npts;
    ParamPt* pts = param_sample_split(&ctx, body, var1, tmin, tmax, sopts, &npts);
    if (band && pts && npts > 0) param_add_band(band, pts, npts);
    /* Mesh -> n / {t1, ...} / Full: the curve at those t (n: t_k = tmin +
     * k (tmax - tmin)/(n + 1), k = 1..n). */
    Expr** mesh_pts = NULL;
    size_t nmesh = 0;
    const GfxMeshAxis* max = &sopts->mesh.axis[0];
    size_t nts = 0;
    double* mts = (max->kind == GFX_MESH_COUNT || max->kind == GFX_MESH_POSITIONS
                   || max->kind == GFX_MESH_FULL) && pts && npts > 0
        ? gfx_mesh_positions(max, tmin, tmax, (long)npts, sopts->plot_points, &nts) : NULL;
    if (nts > 0) {
        mesh_pts = malloc(sizeof(Expr*) * nts);
        for (size_t k = 0; k < nts; k++) {
            double t = mts[k];
            double x, y;
            if (param_eval_at(&ctx, &t, 1, &x, &y)) {
                Expr* xy[2] = { expr_new_real(x), expr_new_real(y) };
                mesh_pts[nmesh++] = expr_new_function(expr_new_symbol(SYM_List), xy, 2);
            }
        }
    }
    param_ctx_free(&ctx);
    free(mts);
    if (!pts || npts == 0) { free(pts); free(mesh_pts); return NULL; }

    /* The curve's extent, for ColorFunction's scaled x and y. */
    double xlo = pts[0].x, xhi = pts[0].x, ylo = pts[0].y, yhi = pts[0].y;
    for (size_t i = 1; i < npts; i++) {
        if (pts[i].x < xlo) xlo = pts[i].x;
        if (pts[i].x > xhi) xhi = pts[i].x;
        if (pts[i].y < ylo) ylo = pts[i].y;
        if (pts[i].y > yhi) yhi = pts[i].y;
    }

    Expr** prims = malloc(sizeof(Expr*) * (npts * 4 + 8));
    size_t pc = 0;
    size_t run_start = 0;

    for (size_t i = 1; i <= npts; i++) {
        bool end_of_run = (i == npts) || pts[i].break_before;
        if (!end_of_run) continue;

        size_t run_len = i - run_start;
        if (run_len >= 2) {
            if (sopts->color_function) {
                for (size_t j = 0; j + 1 < run_len; j++) {
                    size_t a = run_start + j, b = a + 1;
                    double tmid = (pts[a].t + pts[b].t) / 2.0;
                    /* A named gradient sweeps the parameter; a function gets
                     * f[x, y, u] -- the point, then the parameter -- each
                     * scaled to [0, 1] by default (audit ParametricPlot#8). */
                    prims[pc++] = sopts->color_function->type == EXPR_STRING
                        ? eval_color_function(sopts->color_function, tmid, 0.0, tmin, tmax,
                                              sopts->color_function_scaling)
                        : eval_color_function3(sopts->color_function,
                                               (pts[a].x + pts[b].x) / 2.0,
                                               (pts[a].y + pts[b].y) / 2.0, tmid,
                                               xlo, xhi, ylo, yhi, tmin, tmax,
                                               sopts->color_function_scaling);
                    Expr* pa[2] = { expr_new_real(pts[a].x), expr_new_real(pts[a].y) };
                    Expr* pb[2] = { expr_new_real(pts[b].x), expr_new_real(pts[b].y) };
                    Expr* seg[2] = {
                        expr_new_function(expr_new_symbol(SYM_List), pa, 2),
                        expr_new_function(expr_new_symbol(SYM_List), pb, 2),
                    };
                    Expr* seg_list = expr_new_function(expr_new_symbol(SYM_List), seg, 2);
                    Expr* largs[1] = { seg_list };
                    prims[pc++] = expr_new_function(expr_new_symbol(SYM_Line), largs, 1);
                }
            } else {
                Expr** line_pts = malloc(sizeof(Expr*) * run_len);
                for (size_t j = 0; j < run_len; j++) {
                    Expr* xy[2] = { expr_new_real(pts[run_start + j].x),
                                    expr_new_real(pts[run_start + j].y) };
                    line_pts[j] = expr_new_function(expr_new_symbol(SYM_List), xy, 2);
                }
                Expr* pts_list = expr_new_function(expr_new_symbol(SYM_List), line_pts, run_len);
                free(line_pts);
                Expr* largs[1] = { pts_list };
                prims[pc++] = expr_new_function(expr_new_symbol(SYM_Line), largs, 1);
            }
        }
        run_start = i;
    }

    if (max->kind == GFX_MESH_ALL && npts > 0) {
        if (curve_color && !sopts->color_function) prims[pc++] = expr_copy(curve_color);
        if (sopts->mesh_style) prims[pc++] = evaluate(sopts->mesh_style);
        /* PointSize is a diameter as a fraction of the plot width. */
        Expr* ps_arg[1] = { expr_new_real(0.005) };
        prims[pc++] = expr_new_function(expr_new_symbol(SYM_PointSize), ps_arg, 1);
        Expr** dots = malloc(sizeof(Expr*) * npts);
        for (size_t j = 0; j < npts; j++) {
            Expr* xy[2] = { expr_new_real(pts[j].x), expr_new_real(pts[j].y) };
            dots[j] = expr_new_function(expr_new_symbol(SYM_List), xy, 2);
        }
        Expr* dot_list = expr_new_function(expr_new_symbol(SYM_List), dots, npts);
        free(dots);
        Expr* pt_args[1] = { dot_list };
        prims[pc++] = expr_new_function(expr_new_symbol(SYM_Point), pt_args, 1);
    }

    if (nmesh > 0) {
        if (curve_color && !sopts->color_function) prims[pc++] = expr_copy(curve_color);
        if (sopts->mesh_style) prims[pc++] = evaluate(sopts->mesh_style);
        Expr* ps_arg[1] = { expr_new_real(0.01) };
        prims[pc++] = expr_new_function(expr_new_symbol(SYM_PointSize), ps_arg, 1);
        Expr* dot_list = expr_new_function(expr_new_symbol(SYM_List), mesh_pts, nmesh);
        Expr* pt_args[1] = { dot_list };
        prims[pc++] = expr_new_function(expr_new_symbol(SYM_Point), pt_args, 1);
    }
    free(mesh_pts);

    free(pts);
    if (pc == 0) { free(prims); return NULL; }
    *out_count = pc;
    return prims;
}

/* ---- Primitive assembly: 2-iterator (Polygon) form ---- */

/* Grid point in (x,y)-space. */
typedef struct { double x, y; bool valid; } GridPt2D;

/* Helper: make a 2-element {x,y} List. */
static Expr* xy_pair(double x, double y) {
    Expr* a[2] = { expr_new_real(x), expr_new_real(y) };
    return expr_new_function(expr_new_symbol(SYM_List), a, 2);
}

/* Build a Polygon/Line primitive list from a 2-iterator ParametricPlot.
 * Samples an n×n grid in (t,r)-space, maps each point to (x,y) via body,
 * and emits one Polygon[] per valid 2×2 cell. */
static Expr** build_param_region(Expr* body, Expr* var1, Expr* var2,
                                   double t1min, double t1max,
                                   double t2min, double t2max,
                                   const ParamSampleOpts* sopts,
                                   Expr* color,
                                   size_t* out_count) {
    *out_count = 0;
    /* n1 samples in the first parameter (rows i), n2 in the second (columns j);
     * grid[i * n2 + j]. */
    long n1 = sopts->plot_points, n2 = sopts->plot_points2;
    if (n1 < 2 || n2 < 2) return NULL;

    size_t ntotal = (size_t)n1 * (size_t)n2;
    GridPt2D* grid = malloc(sizeof(GridPt2D) * ntotal);

    ParamEvalCtx ctx = { .var1 = var1, .var2 = var2, .body = body,
                          .region_function = sopts->region_function };
    param_ctx_compile(&ctx);

    for (long i = 0; i < n1; i++) {
        double t = t1min + (t1max - t1min) * (double)i / (double)(n1-1);
        if (i == n1-1) t = t1max;
        for (long j = 0; j < n2; j++) {
            double r = t2min + (t2max - t2min) * (double)j / (double)(n2-1);
            if (j == n2-1) r = t2max;
            double v[2] = { t, r };
            GridPt2D* p = &grid[i * n2 + j];
            p->valid = param_eval_at(&ctx, v, 2, &p->x, &p->y);
        }
    }
    param_ctx_free(&ctx);

    /* Worst-case allocation: a Polygon per cell, preceded by its colour when a
     * ColorFunction is given (two per cell: the old one-per-cell bound wrote
     * past the end of the array, a heap overflow that crashed), plus the
     * colour directive and the mesh. */
    size_t ncells = (size_t)(n1-1) * (size_t)(n2-1);
    size_t pcap = 2 * ncells + 4;
    Expr** prims = malloc(sizeof(Expr*) * pcap);
    size_t pc = 0;

    /* Color directive up front (solid by default; pass PlotStyle -> {color, Opacity[a]}
     * to get a transparent region fill). */
    if (color && !sopts->color_function)
        prims[pc++] = expr_copy(color);

    /* Polygon quads. */
    for (long i = 0; i < n1-1; i++) {
        for (long j = 0; j < n2-1; j++) {
            GridPt2D* p00 = &grid[i * n2 + j];
            GridPt2D* p10 = &grid[(i+1) * n2 + j];
            GridPt2D* p11 = &grid[(i+1) * n2 + (j+1)];
            GridPt2D* p01 = &grid[i * n2 + (j+1)];

            if (!p00->valid || !p10->valid || !p11->valid || !p01->valid) continue;

            if (sopts->color_function) {
                /* Color by (t_mid, r_mid) passed as (x_scaled, y_scaled). */
                double tmid = t1min + (t1max - t1min) * (i + 0.5) / (double)(n1-1);
                double rmid = t2min + (t2max - t2min) * (j + 0.5) / (double)(n2-1);
                prims[pc++] = eval_color_function(sopts->color_function,
                                                   tmid, rmid,
                                                   t1min, t1max,
                                                   sopts->color_function_scaling);
            }

            Expr* verts[4] = {
                xy_pair(p00->x, p00->y),
                xy_pair(p10->x, p10->y),
                xy_pair(p11->x, p11->y),
                xy_pair(p01->x, p01->y),
            };
            Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), verts, 4);
            Expr* pargs[1] = { vlist };
            prims[pc++] = expr_new_function(expr_new_symbol(SYM_Polygon), pargs, 1);
        }
    }

    /* Mesh: lines of constant t and r through the shared grid mesh
     * (Mesh -> n draws n per direction; All one per interior sample row). */
    if (gfx_mesh_any(&sopts->mesh)) {
        GfxGridPt* gg = malloc(sizeof(GfxGridPt) * ntotal);
        for (size_t k = 0; k < ntotal; k++) gg[k] = (GfxGridPt){ grid[k].x, grid[k].y, 0.0, grid[k].valid };
        Expr* ms = sopts->mesh_style ? evaluate(sopts->mesh_style) : NULL;
        gfx_mesh_grid_lines(&sopts->mesh, gg, n1, n2, t1min, t1max, t2min, t2max, n1, n2, 2, ms,
                            &prims, &pc, &pcap);
        free(gg);
    }

    free(grid);
    if (pc == 0) { free(prims); return NULL; }
    *out_count = pc;
    return prims;
}

/* ---- Helper: is this a 3-element iterator spec {var, min, max}? ---- */
static bool is_iterator(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && e->data.function.arg_count == 3
        && e->data.function.args[0]->type == EXPR_SYMBOL;
}

/* ---- Helpers ---- */

/* True when the call gave PlotStyle explicitly (split_options_param also
 * injects a default one, which must not be read as a per-curve style). */
static bool has_explicit_style(Expr* res, size_t opts_start) {
    for (size_t i = opts_start; i < res->data.function.arg_count; i++) {
        Expr* arg = res->data.function.args[i];
        if (is_rule_arg(arg) && arg->data.function.args[0]->type == EXPR_SYMBOL
            && arg->data.function.args[0]->data.symbol.name == SYM_PlotStyle)
            return true;
    }
    return false;
}

/* Style for curve/region i of a multi-body plot (see plot_curve_style). */
static Expr* multi_style(const Expr* style, size_t i, size_t count, bool* scoped) {
    Expr* base = palette_color(i);
    Expr* st = plot_series_style(style, i, count, base, scoped);
    expr_free(base);
    return st;
}

/* Legend of a plot with no per-body styles. For a single curve or region
 * the swatch is the colour its PlotStyle draws in: the last colour of a list
 * or Directive, the entry of a one-entry list (as the renderer reads it), and
 * the default curve colour for a style without one (Automatic, None, Thick)
 * -- never the style itself, which is not a colour. */
static Expr* unstyled_legend_meta(Expr* legends, Expr** bodies, size_t n, const Expr* style) {
    const Expr* s = style;
    if (head_is(s, SYM_List) && s->data.function.arg_count == 1) s = s->data.function.args[0];
    Expr* rgb_a[3] = { expr_new_real(0.2), expr_new_real(0.4), expr_new_real(0.8) };
    Expr* base = expr_new_function(expr_new_symbol(SYM_RGBColor), rgb_a, 3);
    Expr* colour = s ? plot_style_color(s, base) : expr_copy(base);
    Expr* meta = build_legend_meta(legends, bodies, n, colour);
    expr_free(colour);
    expr_free(base);
    return meta;
}

/* Append n prims to out[*pc], wrapped in their own List scope when the
 * curve's style carries non-colour directives. Takes the prims array. */
static void append_curve(Expr** out, size_t* pc, Expr** prims, size_t n, bool scoped) {
    if (scoped && n > 0) {
        out[(*pc)++] = expr_new_function(expr_new_symbol(SYM_List), prims, n);
    } else {
        for (size_t j = 0; j < n; j++) out[(*pc)++] = prims[j];
    }
    free(prims);
}

/* Pre-scan trailing Rule args starting at `opts_start` for PlotLegends.
 * Returns the evaluated value (caller owns), or NULL if absent. */
static Expr* prescan_plotlegends(Expr* res, size_t opts_start) {
    size_t argc = res->data.function.arg_count;
    for (size_t i = opts_start; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) continue;
        Expr* lhs = arg->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_PlotLegends)
            return evaluate(arg->data.function.args[1]);
    }
    return NULL;
}

/* Assemble a Graphics[] expression from a primitives list, pass-through
 * options, and an optional legend metadata node. */
static Expr* make_graphics(const char* head, Expr* prim_list, Expr** pass, size_t npass,
                             Expr* legend_meta, const ParamBand* band) {
    /* A numeric PlotRange is stored resolved; there is no domain axis, so
     * PlotRange -> s is {-s, s} on both axes, as on a Graphics (#208). */
    gfx_store_plot_range(head, pass, &npass, prim_list, 2, 0, NULL, NULL);
    /* An automatic range whose curves break at a pole shows the band, the
     * runaway tails trimmed (as Plot's y-band); the complete lines stay in
     * the primitives for Show[..., PlotRange -> All].  `pass` has a spare
     * slot (split_options_param reserves one). */
    if (band && band->clipped) {
        size_t pr = 0;
        while (pr < npass && !(pass[pr]->type == EXPR_FUNCTION && pass[pr]->data.function.arg_count == 2
                               && pass[pr]->data.function.args[0]->type == EXPR_SYMBOL
                               && pass[pr]->data.function.args[0]->data.symbol.name == SYM_PlotRange))
            pr++;
        Expr* a[2] = { expr_new_symbol(SYM_PlotRange), gfx_range_value(band->lo, band->hi, 2) };
        if (pr < npass) expr_free(pass[pr]);
        else npass++;
        pass[pr] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    size_t g_argc = 1 + npass + (legend_meta ? 1 : 0);
    Expr** g_args = malloc(sizeof(Expr*) * g_argc);
    g_args[0] = prim_list;
    for (size_t i = 0; i < npass; i++) g_args[1 + i] = pass[i];
    if (legend_meta) g_args[g_argc - 1] = legend_meta;
    Expr* g = expr_new_function(expr_new_symbol(SYM_Graphics), g_args, g_argc);
    free(g_args);
    return g;
}

/* ---- Entry point ---- */

Expr* builtin_parametricplot(Expr* res) {
    /* ParametricPlot[{x, y}], ParametricPlot[{x, y}, t] (a curve) or
     * [{x, y}, u, v] (a region), with or without options: the ranges are
     * estimated (ParametricPlot`EstimatePlotRange) and plotted over. */
    if (res->data.function.arg_count >= 1 && plot_auto_range_form(res, PR_KIND_PARAMETRIC)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_PARAMETRIC, "ParametricPlot");
        if (!rw) return NULL;
        Expr* out = parametricplot_with_head(rw, "ParametricPlot");
        expr_free(rw);
        return out;
    }
    return parametricplot_with_head(res, "ParametricPlot");
}

Expr* parametricplot_with_head(Expr* res, const char* head) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    /* arg 1 must be a {var, min, max} iterator. */
    Expr* iter1 = res->data.function.args[1];
    if (!is_iterator(iter1)) return NULL;

    bool two_iter = (argc >= 3) && is_iterator(res->data.function.args[2]);
    Expr* rd = plot_parametric_body(res, two_iter, 2);
    if (rd) return rd;

    Expr* var1 = iter1->data.function.args[0];
    double t1min, t1max;
    if (!plot_range_bounds("ParametricPlot", iter1, &t1min, &t1max)) return NULL;

    size_t opts_start = two_iter ? 3 : 2;

    /* Extract PlotLegends before split_options_param (same pattern as Plot). */
    Expr* legends = prescan_plotlegends(res, opts_start);

    if (two_iter) {
        /* ---- 2-iterator form: filled region(s) ---- */
        Expr* iter2 = res->data.function.args[2];
        Expr* var2  = iter2->data.function.args[0];
        double t2min, t2max;
        if (!plot_range_bounds("ParametricPlot", iter2, &t2min, &t2max)) { expr_free(legends); return NULL; }

        Expr* body = res->data.function.args[0];

        /* Multi-surface: body is a List whose first element is also a List,
         * e.g. {{2r Cos[t], r Sin[t]}, {r Cos[t], 2r Sin[t]}}. Each sub-body
         * is rendered as a separate region in a distinct palette colour.
         * Single-surface: everything else ({fx,fy} or a computed expression). */
        bool body_is_list = (body->type == EXPR_FUNCTION
                             && body->data.function.head->type == EXPR_SYMBOL
                             && body->data.function.head->data.symbol.name == SYM_List);
        bool multi2 = (body_is_list
                       && body->data.function.arg_count >= 1
                       && body->data.function.args[0]->type == EXPR_FUNCTION
                       && body->data.function.args[0]->data.function.head->type == EXPR_SYMBOL
                       && body->data.function.args[0]->data.function.head->data.symbol.name == SYM_List);

        Expr** sub_bodies;
        size_t nsub;
        if (multi2) {
            sub_bodies = body->data.function.args;
            nsub       = body->data.function.arg_count;
        } else {
            sub_bodies = &body;
            nsub       = 1;
        }

        ParamSampleOpts sopts;
        Expr** pass;
        size_t npass;
        Expr* color = NULL;
        if (!split_options_param(res, 3, 75, &sopts, &pass, &npass, &color)) {
            expr_free(legends); return NULL;
        }
        /* The n1 x n2 grid is sized by the user's PlotPoints: refuse one that
         * cannot be allocated (General::nomem) rather than dereference NULL. */
        if (!mth_alloc2_ok(sopts.plot_points, sopts.plot_points2, sizeof(GridPt2D))) {
            for (size_t k = 0; k < npass; k++) expr_free(pass[k]);
            free(pass); expr_free(color); expr_free(legends);
            gfx_mesh_free(&sopts.mesh);
            return mth_nomem_abort();
        }

        IterShadow old1 = iter_spec_shadow(var1);
        IterShadow old2 = iter_spec_shadow(var2);

        size_t total = 0;
        Expr*** per_prims  = malloc(sizeof(Expr**) * nsub);
        size_t* per_counts = malloc(sizeof(size_t)  * nsub);
        bool any = false;

        const Expr* style2 = has_explicit_style(res, 3) ? color : NULL;
        bool* scoped2 = calloc(nsub, sizeof(bool));
        for (size_t si = 0; si < nsub; si++) {
            /* build_param_region prepends the style directive internally, so
             * just pass region si's style (palette colour or PlotStyle entry)
             * for multi or the single color for single-surface. */
            Expr* sc = multi2 ? multi_style(style2, si, nsub, &scoped2[si]) : color;
            per_prims[si] = build_param_region(sub_bodies[si], var1, var2,
                                                t1min, t1max, t2min, t2max,
                                                &sopts, sc, &per_counts[si]);
            if (multi2) expr_free(sc);
            if (per_counts[si] > 0) any = true;
            total += per_counts[si];
        }

        iter_spec_restore(var2, old2);
        iter_spec_restore(var1, old1);
        gfx_mesh_free(&sopts.mesh);

        (void)any;   /* nothing plottable is an empty plot (audit ParametricPlot#4) */

        Expr** prims = malloc(sizeof(Expr*) * (total ? total : 1));
        size_t pc = 0;
        for (size_t si = 0; si < nsub; si++)
            append_curve(prims, &pc, per_prims[si], per_counts[si], scoped2[si]);
        free(per_prims); free(per_counts); free(scoped2);

        Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, pc);
        free(prims);

        Expr* legend_meta = (multi2 && style2)
            ? build_legend_meta_styled(legends, sub_bodies, nsub, color, style2)
            : unstyled_legend_meta(legends, sub_bodies, nsub, color);
        expr_free(legends);

        /* legend_meta ownership transfers into make_graphics → Graphics[...] */
        Expr* g = make_graphics(head, prim_list, pass, npass, legend_meta, NULL);
        free(pass);
        expr_free(color);
        return g;

    } else {
        /* ---- 1-iterator form: parametric curve(s) ---- */
        Expr* spec = res->data.function.args[0];

        /* Determine single-body vs. multi-body.
         * Multi: spec is a List whose first element is also a List.
         * Single: everything else (a literal {fx,fy}, or a computed body). */
        bool is_list_head = (spec->type == EXPR_FUNCTION
                             && spec->data.function.head->type == EXPR_SYMBOL
                             && spec->data.function.head->data.symbol.name == SYM_List);

        bool multi = (is_list_head
                      && spec->data.function.arg_count >= 1
                      && spec->data.function.args[0]->type == EXPR_FUNCTION
                      && spec->data.function.args[0]->data.function.head->type == EXPR_SYMBOL
                      && spec->data.function.args[0]->data.function.head->data.symbol.name == SYM_List);

        Expr** bodies;
        size_t nbodies;
        if (multi) {
            bodies  = spec->data.function.args;
            nbodies = spec->data.function.arg_count;
        } else {
            bodies  = &spec;    /* single body: the whole spec expression */
            nbodies = 1;
        }

        ParamSampleOpts sopts;
        Expr** pass;
        size_t npass;
        Expr* single_color = NULL;
        if (!split_options_param(res, 2, 50, &sopts, &pass, &npass, &single_color)) {
            expr_free(legends); return NULL;
        }

        IterShadow old1 = iter_spec_shadow(var1);

        /* the band is used for an automatic range only (none given, or
         * PlotRange -> Automatic) */
        ParamBand band;
        memset(&band, 0, sizeof band);
        bool want_band = true;
        for (size_t k = 0; k < npass; k++) {
            const Expr* r = pass[k];
            if (r->type == EXPR_FUNCTION && r->data.function.arg_count == 2
                && r->data.function.args[0]->type == EXPR_SYMBOL
                && r->data.function.args[0]->data.symbol.name == SYM_PlotRange
                && !(r->data.function.args[1]->type == EXPR_SYMBOL
                     && r->data.function.args[1]->data.symbol.name == SYM_Automatic))
                want_band = false;
        }
        if (sopts.region_function) want_band = false;

        size_t total = 0;
        Expr*** per_prims  = malloc(sizeof(Expr**) * nbodies);
        size_t* per_counts = malloc(sizeof(size_t)  * nbodies);
        bool any = false;

        const Expr* style1 = has_explicit_style(res, 2) ? single_color : NULL;
        /* bake: each curve's style goes into the primitives -- several curves,
         * or one with a List of several styles, for which the renderer applies
         * no base style (audit Directive#1). */
        bool bake = multi || (style1 && head_is(style1, SYM_List)
                              && style1->data.function.arg_count > 1);
        Expr** styles1 = calloc(nbodies, sizeof(Expr*));   /* bake only */
        bool* scoped1 = calloc(nbodies, sizeof(bool));
        for (size_t ci = 0; ci < nbodies; ci++) {
            /* Curve ci's style: palette colour or PlotStyle entry (multi);
             * a single curve is styled from the PlotStyle option. */
            if (bake) styles1[ci] = multi_style(style1, ci, nbodies, &scoped1[ci]);
            Expr* cc = bake ? styles1[ci] : single_color;
            per_prims[ci] = build_param_curve(bodies[ci], var1, t1min, t1max,
                                               &sopts, cc, want_band ? &band : NULL, &per_counts[ci]);
            if (per_counts[ci] > 0) any = true;
            total += per_counts[ci];
        }

        iter_spec_restore(var1, old1);
        gfx_mesh_free(&sopts.mesh);

        /* A body never numeric on the range (ParametricPlot[{x, y}, ...]) is
         * an empty plot, Graphics[{}, ...], as in the reference (audit
         * ParametricPlot#4), not an unevaluated call. */
        (void)any;

        Expr* legend_meta = bake
            ? build_legend_meta_resolved(legends, bodies, nbodies, styles1)
            : unstyled_legend_meta(legends, bodies, nbodies, single_color);
        size_t cap = total + (bake ? nbodies : 0) + 1;
        Expr** prims = malloc(sizeof(Expr*) * cap);
        size_t pc = 0;
        for (size_t ci = 0; ci < nbodies; ci++) {
            if (bake && scoped1[ci]) {
                /* {Directive[...], lines...}: the directive's scope. */
                Expr** sub = malloc(sizeof(Expr*) * (per_counts[ci] + 1));
                sub[0] = styles1[ci]; styles1[ci] = NULL;
                for (size_t j = 0; j < per_counts[ci]; j++) sub[1 + j] = per_prims[ci][j];
                prims[pc++] = expr_new_function(expr_new_symbol(SYM_List), sub, per_counts[ci] + 1);
                free(sub);
            } else {
                if (bake) { prims[pc++] = styles1[ci]; styles1[ci] = NULL; }
                for (size_t j = 0; j < per_counts[ci]; j++) prims[pc++] = per_prims[ci][j];
            }
            expr_free(styles1[ci]);
            free(per_prims[ci]);
        }
        free(per_prims); free(per_counts); free(styles1); free(scoped1);

        Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, pc);
        free(prims);

        expr_free(legends);

        /* legend_meta ownership transfers into make_graphics → Graphics[...] */
        Expr* g = make_graphics(head, prim_list, pass, npass, legend_meta, want_band ? &band : NULL);
        free(pass);
        expr_free(single_color);
        return g;
    }
}
