/* parametricplot3d.c — ParametricPlot3D[body, {t, tmin, tmax}, opts...]
 *                     — ParametricPlot3D[body, {t, tmin, tmax}, {u, umin, umax}, opts...]
 *
 * HoldAll: the body and all iterator specs are unevaluated when received.
 *
 * One-iterator form:
 *   body must evaluate to {x, y, z} for each t. Single body or
 *   {body1, body2,...} (list of bodies) for multi-curve.
 *   Adaptive 3D sampling with a Euclidean chord-deviation test in (x,y,z) space.
 *   Three interior probes per interval prevent aliasing against periodic curves.
 *   Output: Graphics3D[{Line[...], ...}, opts].
 *
 * Two-iterator form:
 *   body evaluates to {x, y, z} for each (t, u) pair.
 *   Samples a PlotPoints x PlotPoints grid and builds Polygon[] quads,
 *   like Plot3D but driven by a parametric mapping instead of f(x,y).
 *   Output: Graphics3D[{Polygon[...], ...}, opts].
 *
 * In both forms the body can be any expression that evaluates to a
 * 3-element numeric list: a literal {fx, fy, fz}, or a computed form,
 * as long as the result has head List and exactly three finite-real elements.
 * ColorFunction receives scaled (x,y,z) coordinates (spatial, not parameter),
 * identical to Plot3D's convention. "Rainbow" sweeps hue over the z-extent. */

#include "parametricplot3d.h"
#include "plot_common.h"
#include "plotrange.h"
#include "graphics_options.h"
#include "message.h"
#include "print.h"
#include "compile/autocompile.h"   /* machine fast path for each coordinate */
#include "iter.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "modular.h"
#include "checked_alloc.h"   /* mth_alloc2_ok: the PlotPoints grid */
#include <stdlib.h>
#include <math.h>

/* ---- 3D region function: f[x,y,z] tried first, then f[x,y] fallback ---- */

static bool eval_region3d(Expr* rfn, double x, double y, double z) {
    Expr* args[3] = { expr_new_real(x), expr_new_real(y), expr_new_real(z) };
    Expr* call = expr_new_function(expr_copy(rfn), args, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    bool is_true  = (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True);
    bool is_false = (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_False);
    expr_free(r);
    if (is_true)  return true;
    if (is_false) return false;
    return eval_region(rfn, x, y);
}

/* ---- Body evaluation context ---- */

typedef struct {
    Expr* var1;             /* first (or only) iterator variable */
    Expr* var2;             /* second iterator variable; NULL for 1-iterator form */
    Expr* body;             /* expression that evaluates to {x, y, z} */
    Expr* region_function;  /* borrowed; NULL = no filter */
    AutoCompiled* ac[3];    /* x/y/z compiled as f(vars); ac[0] NULL = interpreter */
} Param3DEvalCtx;

/* Compile the three components of a literal {x(t), y(t), z(t)} body.  The
 * engine returns one machine number per program, so a coordinate triple needs
 * three of them; all-or-nothing, since a partial fast path would still pay the
 * whole interpreter round-trip. */
static void param3d_ctx_compile(Param3DEvalCtx* ctx) {
    for (int i = 0; i < 3; i++) ctx->ac[i] = NULL;
    const Expr* b = ctx->body;
    if (!b || b->type != EXPR_FUNCTION || b->data.function.head->type != EXPR_SYMBOL
        || b->data.function.head->data.symbol.name != SYM_List
        || b->data.function.arg_count != 3)
        return;
    const Expr* vars[2] = { ctx->var1, ctx->var2 };
    size_t nv = ctx->var2 ? 2 : 1;
    for (int i = 0; i < 3; i++) {
        ctx->ac[i] = autocompile_new(b->data.function.args[i], vars, nv);
        if (!ctx->ac[i]) {
            for (int j = 0; j < i; j++) { autocompiled_free(ctx->ac[j]); ctx->ac[j] = NULL; }
            return;
        }
    }
}

static void param3d_ctx_free(Param3DEvalCtx* ctx) {
    for (int i = 0; i < 3; i++) { autocompiled_free(ctx->ac[i]); ctx->ac[i] = NULL; }
}

static bool param3d_region_ok(const Param3DEvalCtx* ctx, double x, double y, double z) {
    return !ctx->region_function || eval_region3d(ctx->region_function, x, y, z);
}

/* Evaluate ctx->body (with vars already set in symtab) and extract {x,y,z}.
 * Returns true on success and stores the coordinates in xo, yo, zo. */
static bool eval_body_xyz(Param3DEvalCtx* ctx, double* xo, double* yo, double* zo) {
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
        && result->data.function.arg_count == 3) {
        double x, y, z;
        if (plot_sample_real(result->data.function.args[0], &x)
            && plot_sample_real(result->data.function.args[1], &y)
            && plot_sample_real(result->data.function.args[2], &z)
            && param3d_region_ok(ctx, x, y, z)) {
            *xo = x; *yo = y; *zo = z; ok = true;
        }
    }
    expr_free(result);
    return ok;
}

/* Evaluate the body at the given variable values.  The one place that binds the
 * iterator variables, and it binds only when the interpreter is reached. */
static bool param3d_eval_at(Param3DEvalCtx* ctx, const double* vals, size_t nvals,
                            double* xo, double* yo, double* zo) {
    if (ctx->ac[0]) {
        double c[3];
        bool ok = true;
        for (int i = 0; i < 3 && ok; i++)
            ok = plot_sample_compiled(ctx->ac[i], vals, &c[i]) && isfinite(c[i]);
        if (ok) {
            if (!param3d_region_ok(ctx, c[0], c[1], c[2])) return false;
            *xo = c[0]; *yo = c[1]; *zo = c[2];
            return true;
        }
        /* Fall through: a declining component may still have a real value. */
    }
    /* symtab_add_own_value COPIES its replacement, so the temporary is ours to
     * free — passing expr_new_real(...) inline leaked one Expr per sample. */
    Expr* v1 = expr_new_real(vals[0]);
    symtab_add_own_value(ctx->var1->data.symbol.name, ctx->var1, v1);
    expr_free(v1);
    if (nvals > 1 && ctx->var2) {
        Expr* v2 = expr_new_real(vals[1]);
        symtab_add_own_value(ctx->var2->data.symbol.name, ctx->var2, v2);
        expr_free(v2);
    }
    return eval_body_xyz(ctx, xo, yo, zo);
}

/* Set var1 = t and evaluate the body (1-iterator form). */
static bool param3d_eval(double t, Param3DEvalCtx* ctx,
                          double* xo, double* yo, double* zo) {
    return param3d_eval_at(ctx, &t, 1, xo, yo, zo);
}

/* ---- 3D adaptive sampler (1-iterator form) ---- */

typedef struct {
    double t, x, y, z;
    bool   valid;
    bool   break_before;
} ParamPt3D;

#define PARAM3D_FLAT_TOL 0.0025

typedef struct {
    ParamPt3D* pts;
    size_t     len;
    size_t     cap;
    long       max_points;
    bool       pending_break;
} ParamBuf3D;

static void pbuf3d_push(ParamBuf3D* buf, double t, double x, double y, double z) {
    if (buf->len == buf->cap) {
        buf->cap *= 2;
        buf->pts = realloc(buf->pts, sizeof(ParamPt3D) * buf->cap);
    }
    ParamPt3D* p = &buf->pts[buf->len++];
    p->t = t; p->x = x; p->y = y; p->z = z;
    p->valid = true;
    p->break_before = buf->pending_break;
    buf->pending_break = false;
}

static bool pbuf3d_capped(const ParamBuf3D* buf) {
    return buf->max_points > 0 && (long)buf->len >= buf->max_points;
}

static void param3d_subdivide(Param3DEvalCtx* ctx, ParamBuf3D* buf,
                               double at, double ax, double ay, double az, bool a_ok,
                               double bt, double bx, double by, double bz, bool b_ok,
                               int depth, int max_rec, double diag) {
    if (pbuf3d_capped(buf) || depth >= max_rec) {
        if (b_ok) pbuf3d_push(buf, bt, bx, by, bz);
        else buf->pending_break = true;
        return;
    }

    double mt = (at + bt) / 2.0, mx = 0.0, my = 0.0, mz = 0.0;
    bool m_ok = param3d_eval(mt, ctx, &mx, &my, &mz);

    if (a_ok && b_ok && m_ok) {
        double lx = (ax + bx) / 2.0, ly = (ay + by) / 2.0, lz = (az + bz) / 2.0;
        double dev = sqrt((mx-lx)*(mx-lx) + (my-ly)*(my-ly) + (mz-lz)*(mz-lz));

        /* Three-probe anti-aliasing: prevents resonance with periodic curves. */
        double q1t = (at + mt) / 2.0, q3t = (mt + bt) / 2.0;
        double q1x = 0.0, q1y = 0.0, q1z = 0.0;
        double q3x = 0.0, q3y = 0.0, q3z = 0.0;
        bool q1_ok = param3d_eval(q1t, ctx, &q1x, &q1y, &q1z);
        bool q3_ok = param3d_eval(q3t, ctx, &q3x, &q3y, &q3z);
        if (q1_ok && q3_ok) {
            double ix1 = ax + 0.25*(bx-ax), iy1 = ay + 0.25*(by-ay), iz1 = az + 0.25*(bz-az);
            double ix3 = ax + 0.75*(bx-ax), iy3 = ay + 0.75*(by-ay), iz3 = az + 0.75*(bz-az);
            double d1 = sqrt((q1x-ix1)*(q1x-ix1) + (q1y-iy1)*(q1y-iy1) + (q1z-iz1)*(q1z-iz1));
            double d3 = sqrt((q3x-ix3)*(q3x-ix3) + (q3y-iy3)*(q3y-iy3) + (q3z-iz3)*(q3z-iz3));
            if (d1 > dev) dev = d1;
            if (d3 > dev) dev = d3;
        }
        if (dev < PARAM3D_FLAT_TOL * diag) {
            pbuf3d_push(buf, bt, bx, by, bz);
            return;
        }
    }

    param3d_subdivide(ctx, buf,
                       at, ax, ay, az, a_ok,
                       mt, mx, my, mz, m_ok,
                       depth+1, max_rec, diag);
    param3d_subdivide(ctx, buf,
                       mt, mx, my, mz, m_ok,
                       bt, bx, by, bz, b_ok,
                       depth+1, max_rec, diag);
}

/* Sample the parametric curve over [tmin, tmax].
 * Returns a heap-allocated ParamPt3D array (caller frees), or NULL. */
static ParamPt3D* param3d_sample(Param3DEvalCtx* ctx,
                                   double tmin, double tmax,
                                   long plot_points, int max_rec, long max_pts,
                                   size_t* out_count) {
    *out_count = 0;
    if (!ctx || !(tmin < tmax) || plot_points < 2) return NULL;

    double* gt  = malloc(sizeof(double) * (size_t)plot_points);
    double* gx  = malloc(sizeof(double) * (size_t)plot_points);
    double* gy  = malloc(sizeof(double) * (size_t)plot_points);
    double* gz  = malloc(sizeof(double) * (size_t)plot_points);
    bool*   gok = malloc(sizeof(bool)   * (size_t)plot_points);

    double xlo = 1e300, xhi = -1e300;
    double ylo = 1e300, yhi = -1e300;
    double zlo = 1e300, zhi = -1e300;
    for (long i = 0; i < plot_points; i++) {
        double t = tmin + (tmax - tmin) * (double)i / (double)(plot_points - 1);
        if (i == plot_points - 1) t = tmax;
        gt[i] = t;
        gok[i] = param3d_eval(t, ctx, &gx[i], &gy[i], &gz[i]);
        if (gok[i]) {
            if (gx[i] < xlo) xlo = gx[i];
            if (gx[i] > xhi) xhi = gx[i];
            if (gy[i] < ylo) ylo = gy[i];
            if (gy[i] > yhi) yhi = gy[i];
            if (gz[i] < zlo) zlo = gz[i];
            if (gz[i] > zhi) zhi = gz[i];
        }
    }
    double xspan = (xhi > xlo) ? (xhi - xlo) : 1.0;
    double yspan = (yhi > ylo) ? (yhi - ylo) : 1.0;
    double zspan = (zhi > zlo) ? (zhi - zlo) : 1.0;
    double diag  = sqrt(xspan*xspan + yspan*yspan + zspan*zspan);
    if (diag < 1e-12) diag = 1.0;

    ParamBuf3D buf;
    buf.cap          = (size_t)plot_points * 4;
    buf.pts          = malloc(sizeof(ParamPt3D) * buf.cap);
    buf.len          = 0;
    buf.max_points   = max_pts;
    buf.pending_break = false;

    if (gok[0]) pbuf3d_push(&buf, gt[0], gx[0], gy[0], gz[0]);
    else buf.pending_break = true;

    for (long i = 0; i + 1 < plot_points && !pbuf3d_capped(&buf); i++) {
        param3d_subdivide(ctx, &buf,
                           gt[i],   gx[i],   gy[i],   gz[i],   gok[i],
                           gt[i+1], gx[i+1], gy[i+1], gz[i+1], gok[i+1],
                           0, max_rec, diag);
    }

    free(gt); free(gx); free(gy); free(gz); free(gok);

    if (buf.len == 0) { free(buf.pts); return NULL; }
    *out_count = buf.len;
    return buf.pts;
}

/* ---- Option parsing ---- */

typedef struct {
    long  plot_points;       /* samples in the first variable (curves: the seed grid) */
    long  plot_points2;      /* samples in the second variable (surfaces only) */
    int   max_recursion;
    long  max_plot_points;
    GfxMesh mesh;            /* shared Mesh grammar (default Automatic) */
    Expr* mesh_style;        /* borrowed; held MeshStyle; NULL = GrayLevel[0.15] */
    Expr* boundary_style;   /* owned, evaluated once for all surface patches */
    Expr* region_function;   /* borrowed */
    Expr* color_function;    /* borrowed */
    bool  color_function_scaling;
    bool  wire;              /* two iterators and PlotStyle -> None */
    bool  have_style;        /* PlotStyle given (else the default colour) */
} Param3DSampleOpts;

/* Parses trailing Rule args starting at opts_start.
 * Outputs the evaluated pass-through option list (for Graphics3D) and the
 * resolved single PlotStyle color. AspectRatio is silently dropped (orbit
 * camera has no ratio). */
static bool split_options_param3d(Expr* res, size_t opts_start, long default_plot_points,
                                    Param3DSampleOpts* sopts,
                                    Expr*** pass_out, size_t* pass_count_out,
                                    Expr** single_color_out) {
    sopts->plot_points            = default_plot_points;
    sopts->plot_points2           = default_plot_points;
    sopts->max_recursion          = 6;
    sopts->max_plot_points        = -1;
    gfx_mesh_parse(NULL, 2, &sopts->mesh);
    sopts->mesh.axis[0].kind = sopts->mesh.axis[1].kind = GFX_MESH_AUTOMATIC;
    sopts->mesh_style             = NULL;
    sopts->boundary_style         = NULL;
    sopts->wire                   = false;
    sopts->region_function        = NULL;
    sopts->color_function         = NULL;
    sopts->color_function_scaling = true;
    *single_color_out = NULL;

    size_t argc = res->data.function.arg_count;
    size_t cap  = (argc > opts_start ? argc - opts_start : 0) + 4 + 1; /* PlotRangePadding */
    Expr** pass = malloc(sizeof(Expr*) * cap);
    size_t n    = 0;

    bool have_axes = false, have_style = false;

#define P3D_FAIL() do { \
    for (size_t k_ = 0; k_ < n; k_++) expr_free(pass[k_]); \
    free(pass); \
    gfx_mesh_free(&sopts->mesh); \
    expr_free(sopts->boundary_style); \
    expr_free(*single_color_out); \
    *single_color_out = NULL; \
    return false; \
} while (0)

    for (size_t i = opts_start; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) P3D_FAIL();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_PlotPoints) {
            /* n, Automatic, or {n1, n2}: n1 samples in the first parameter and
             * n2 in the second (issue #193).  A curve has one parameter and
             * reads n1. */
            long v1 = sopts->plot_points, v2 = sopts->plot_points2;
            if (!parse_plot_points_pair(res->data.function.head->data.symbol.name, rhs, &v1, &v2)) P3D_FAIL();
            sopts->plot_points = v1; sopts->plot_points2 = v2;
        } else if (name == SYM_MaxRecursion) {
            /* n >= 0 or Automatic (the routine's default), as in Plot3D */
            if (!gfx_max_recursion(rhs, sopts->max_recursion, &sopts->max_recursion)) P3D_FAIL();
        } else if (name == SYM_MaxPlotPoints) {
            Expr* v = evaluate(rhs);
            bool is_inf = (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Infinity);
            long lv = -1;
            bool ok = is_inf;
            if (!ok && v->type == EXPR_INTEGER && v->data.integer > 0) { lv = v->data.integer; ok = true; }
            expr_free(v);
            if (!ok) P3D_FAIL();
            sopts->max_plot_points = lv;
        } else if (name == SYM_Mesh) {
            /* The shared Mesh grammar (issue #198): None, All, Full,
             * Automatic, n, {n1, n2}, positions.  A surface draws mesh lines
             * in each parameter; a curve draws points (All: every sample;
             * n / positions: at those parameter values). */
            gfx_mesh_option(rhs, 2, &sopts->mesh);
        } else if (opts_start == 3 && name == SYM_BoundaryStyle) {
            expr_free(sopts->boundary_style);
            sopts->boundary_style = evaluate(rhs);
        } else if (name == SYM_MeshStyle) {
            sopts->mesh_style = rhs;
        } else if (name == SYM_RegionFunction) {
            sopts->region_function = rhs;
        } else if (name == SYM_ColorFunction) {
            sopts->color_function = rhs;
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            sopts->color_function_scaling =
                !(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_PlotStyle) {
            /* Styles go on the primitives, not into the picture's options
             * (graphics_options.h; issue #196). */
            Expr* v = plot_style_checked(evaluate(rhs));
            if (!v) continue;
            sopts->wire = opts_start == 3 && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None;
            if (v->type == EXPR_SYMBOL
                && (v->data.symbol.name == SYM_Automatic || v->data.symbol.name == SYM_None)) {
                expr_free(v);
                continue;
            }
            have_style = true;
            if (*single_color_out) expr_free(*single_color_out);
            *single_color_out = v;
        } else {
            /* AspectRatio: silently drop — no meaning for the orbit camera. */
            if (name == SYM_AspectRatio) continue;
            if (name == SYM_Axes) have_axes = true;
            Expr* val = evaluate(rhs);
            Expr* a[2] = { expr_copy(lhs), val };
            pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    if (!have_axes) {
        Expr* a[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_True) };
        pass[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_style) *single_color_out = plot3d_style(NULL, 0, 1);
    sopts->have_style = have_style;

    *pass_out       = pass;
    *pass_count_out = n;
    return true;
#undef P3D_FAIL
}

/* ---- Primitive helpers ---- */

static Expr* xyz_point(double x, double y, double z) {
    Expr* a[3] = { expr_new_real(x), expr_new_real(y), expr_new_real(z) };
    return expr_new_function(expr_new_symbol(SYM_List), a, 3);
}

static Expr* line3d_two_pts(double ax, double ay, double az,
                             double bx, double by, double bz) {
    Expr* pts[2] = { xyz_point(ax, ay, az), xyz_point(bx, by, bz) };
    Expr* plist  = expr_new_function(expr_new_symbol(SYM_List), pts, 2);
    Expr* largs[1] = { plist };
    return expr_new_function(expr_new_symbol(SYM_Line), largs, 1);
}

/* ---- Primitive assembly: 1-iterator (Line) form ---- */

static Expr** build_param3d_curve(Expr* body, Expr* var1,
                                    double tmin, double tmax,
                                    const Param3DSampleOpts* sopts,
                                    Expr* curve_color,
                                    size_t* out_count) {
    *out_count = 0;

    Param3DEvalCtx ctx = { .var1 = var1, .var2 = NULL, .body = body,
                             .region_function = sopts->region_function };
    param3d_ctx_compile(&ctx);

    size_t npts;
    ParamPt3D* pts = param3d_sample(&ctx, tmin, tmax,
                                      sopts->plot_points, sopts->max_recursion,
                                      sopts->max_plot_points, &npts);
    param3d_ctx_free(&ctx);
    if (!pts || npts == 0) { free(pts); return NULL; }

    /* Compute xyz range for ColorFunction spatial scaling. */
    double xlo = pts[0].x, xhi = pts[0].x;
    double ylo = pts[0].y, yhi = pts[0].y;
    double zlo = pts[0].z, zhi = pts[0].z;
    for (size_t j = 1; j < npts; j++) {
        if (pts[j].x < xlo) xlo = pts[j].x;
        if (pts[j].x > xhi) xhi = pts[j].x;
        if (pts[j].y < ylo) ylo = pts[j].y;
        if (pts[j].y > yhi) yhi = pts[j].y;
        if (pts[j].z < zlo) zlo = pts[j].z;
        if (pts[j].z > zhi) zhi = pts[j].z;
    }

    /* Generous capacity: one color + one Line per segment at most, plus mesh. */
    Expr** prims = malloc(sizeof(Expr*) * (npts * 4 + 4));
    size_t pc = 0;
    size_t run_start = 0;

    for (size_t i = 1; i <= npts; i++) {
        bool end_of_run = (i == npts) || pts[i].break_before;
        if (!end_of_run) continue;

        size_t run_len = i - run_start;
        if (run_len >= 2) {
            if (sopts->color_function) {
                /* Per-segment color using spatial midpoint coordinates. */
                for (size_t j = 0; j + 1 < run_len; j++) {
                    size_t a = run_start + j, b = a + 1;
                    double cx = (pts[a].x + pts[b].x) / 2.0;
                    double cy = (pts[a].y + pts[b].y) / 2.0;
                    double cz = (pts[a].z + pts[b].z) / 2.0;
                    prims[pc++] = eval_color_function3(sopts->color_function,
                                                        cx, cy, cz,
                                                        xlo, xhi, ylo, yhi, zlo, zhi,
                                                        sopts->color_function_scaling);
                    prims[pc++] = line3d_two_pts(pts[a].x, pts[a].y, pts[a].z,
                                                  pts[b].x, pts[b].y, pts[b].z);
                }
            } else {
                Expr** line_pts = malloc(sizeof(Expr*) * run_len);
                for (size_t j = 0; j < run_len; j++) {
                    line_pts[j] = xyz_point(pts[run_start + j].x,
                                             pts[run_start + j].y,
                                             pts[run_start + j].z);
                }
                Expr* pts_list = expr_new_function(expr_new_symbol(SYM_List),
                                                    line_pts, run_len);
                free(line_pts);
                Expr* largs[1] = { pts_list };
                prims[pc++] = expr_new_function(expr_new_symbol(SYM_Line), largs, 1);
            }
        }
        run_start = i;
    }

    /* Mesh on a curve: points -- every sample (All), or the curve at the
     * parameter values of Mesh -> n / {t1, ...} (interpolated between the
     * bracketing samples). */
    const GfxMeshAxis* max = &sopts->mesh.axis[0];
    size_t nmesh = 0;
    double* mts = NULL;
    if (max->kind == GFX_MESH_COUNT || max->kind == GFX_MESH_POSITIONS)
        mts = gfx_mesh_positions(max, tmin, tmax, (long)npts, sopts->plot_points, &nmesh);
    if ((max->kind == GFX_MESH_ALL || nmesh > 0) && npts > 0) {
        Expr** dots = malloc(sizeof(Expr*) * (npts > nmesh ? npts : nmesh));
        size_t nd = 0;
        if (max->kind == GFX_MESH_ALL) {
            for (size_t j = 0; j < npts; j++) dots[nd++] = xyz_point(pts[j].x, pts[j].y, pts[j].z);
        } else {
            for (size_t k = 0; k < nmesh; k++) {
                for (size_t j = 0; j + 1 < npts; j++) {
                    if (pts[j + 1].break_before || !(pts[j].t <= mts[k] && mts[k] <= pts[j + 1].t)) continue;
                    double span = pts[j + 1].t - pts[j].t;
                    double u = span > 0 ? (mts[k] - pts[j].t) / span : 0.0;
                    dots[nd++] = xyz_point(pts[j].x + u * (pts[j + 1].x - pts[j].x),
                                           pts[j].y + u * (pts[j + 1].y - pts[j].y),
                                           pts[j].z + u * (pts[j + 1].z - pts[j].z));
                    break;
                }
            }
        }
        if (nd > 0) {
            if (curve_color && !sopts->color_function) prims[pc++] = expr_copy(curve_color);
            double diag = sqrt((xhi-xlo)*(xhi-xlo) + (yhi-ylo)*(yhi-ylo) + (zhi-zlo)*(zhi-zlo));
            double msize = (diag > 0) ? diag * 0.0025 : 0.005;
            Expr* ps_arg[1] = { expr_new_real(msize) };
            prims[pc++] = expr_new_function(expr_new_symbol(SYM_PointSize), ps_arg, 1);
            Expr* dot_list = expr_new_function(expr_new_symbol(SYM_List), dots, nd);
            Expr* pt_args[1] = { dot_list };
            prims[pc++] = expr_new_function(expr_new_symbol(SYM_Point), pt_args, 1);
        }
        free(dots);
    }
    free(mts);

    free(pts);
    if (pc == 0) { free(prims); return NULL; }
    *out_count = pc;
    return prims;
}

/* ---- Primitive assembly: 2-iterator (Polygon surface) form ---- */

typedef struct { double x, y, z; bool valid; } GridPt3DParam;

/* The outline follows the parameter rectangle, including both sides of
 * a periodic seam. A list of directives must govern the following lines,
 * not form a scope that ends before the first line. */
static Expr* boundary_pen(const Expr* value, bool wire) {
    if (!value) return NULL;
    if (value->type == EXPR_SYMBOL && value->data.symbol.name == SYM_Automatic) {
        if (!wire) return NULL;
        Expr* gray[] = { expr_new_real(0.) };
        return expr_new_function(expr_new_symbol(SYM_GrayLevel), gray, 1);
    }
    if (value->type == EXPR_SYMBOL && value->data.symbol.name == SYM_None) return NULL;
    if (value->type != EXPR_FUNCTION || value->data.function.head->type != EXPR_SYMBOL
        || value->data.function.head->data.symbol.name != SYM_List)
        return expr_copy((Expr*)value);
    size_t n = value->data.function.arg_count;
    if (!n) return NULL;
    Expr* pen = expr_new_function(expr_new_symbol(SYM_Directive), NULL, n);
    for (size_t i = 0; i < n; i++)
        pen->data.function.args[i] = expr_copy(value->data.function.args[i]);
    return pen;
}

static void add_boundary(Expr** edges, size_t* n, const GridPt3DParam* a, const GridPt3DParam* b) {
    if (a->x == b->x && a->y == b->y && a->z == b->z) return;
    edges[(*n)++] = line3d_two_pts(a->x, a->y, a->z, b->x, b->y, b->z);
}

static Expr** build_param3d_surface(Expr* body, Expr* var1, Expr* var2,
                                     double t1min, double t1max,
                                     double t2min, double t2max,
                                     const Param3DSampleOpts* sopts,
                                     Expr* color, Expr** edges,
                                     size_t* out_count) {
    *out_count = 0;
    /* n1 samples in the first parameter (rows i), n2 in the second (columns j);
     * grid[i * n2 + j]. */
    long n1 = sopts->plot_points, n2 = sopts->plot_points2;
    if (n1 < 2 || n2 < 2) return NULL;

    size_t ntotal = (size_t)n1 * (size_t)n2;
    GridPt3DParam* grid = malloc(sizeof(GridPt3DParam) * ntotal);

    Param3DEvalCtx ctx = { .var1 = var1, .var2 = var2, .body = body,
                             .region_function = sopts->region_function };
    param3d_ctx_compile(&ctx);

    /* Sample the grid and compute xyz bbox for ColorFunction scaling. */
    double xlo = 1e300, xhi = -1e300;
    double ylo = 1e300, yhi = -1e300;
    double zlo = 1e300, zhi = -1e300;

    for (long i = 0; i < n1; i++) {
        double t = t1min + (t1max - t1min) * (double)i / (double)(n1-1);
        if (i == n1-1) t = t1max;
        for (long j = 0; j < n2; j++) {
            double u = t2min + (t2max - t2min) * (double)j / (double)(n2-1);
            if (j == n2-1) u = t2max;
            double v[2] = { t, u };
            GridPt3DParam* p = &grid[i * n2 + j];
            p->valid = param3d_eval_at(&ctx, v, 2, &p->x, &p->y, &p->z);
            if (p->valid) {
                if (p->x < xlo) xlo = p->x;
                if (p->x > xhi) xhi = p->x;
                if (p->y < ylo) ylo = p->y;
                if (p->y > yhi) yhi = p->y;
                if (p->z < zlo) zlo = p->z;
                if (p->z > zhi) zhi = p->z;
            }
        }
    }
    param3d_ctx_free(&ctx);

    /* Worst-case capacity: 2 per cell (color+polygon) + mesh lines. */
    size_t ncells = (size_t)(n1-1) * (size_t)(n2-1);
    size_t pcap = 2 * ncells + 4;
    Expr** prims = malloc(sizeof(Expr*) * pcap);
    size_t pc = 0;

    /* Color directive up front (solid by default; pass PlotStyle -> {color, Opacity[a]}
     * to get a transparent surface). */
    if (!sopts->wire && color && !sopts->color_function)
        prims[pc++] = expr_copy(color);

    /* Each outer grid edge belongs to at most one emitted quad. */
    size_t ne = 1;   /* slot zero is the pen */

    /* Polygon quads. */
    for (long i = 0; i < n1-1; i++) {
        for (long j = 0; j < n2-1; j++) {
            GridPt3DParam* p00 = &grid[i * n2 + j];
            GridPt3DParam* p10 = &grid[(i+1) * n2 + j];
            GridPt3DParam* p11 = &grid[(i+1) * n2 + (j+1)];
            GridPt3DParam* p01 = &grid[i * n2 + (j+1)];

            if (!p00->valid || !p10->valid || !p11->valid || !p01->valid) continue;

            if (edges) {
                if (j == 0)      add_boundary(edges, &ne, p00, p10);
                if (i == n1-2)   add_boundary(edges, &ne, p10, p11);
                if (j == n2-2)   add_boundary(edges, &ne, p11, p01);
                if (i == 0)      add_boundary(edges, &ne, p01, p00);
            }
            if (sopts->wire) continue;

            if (sopts->color_function) {
                double cx = (p00->x + p10->x + p11->x + p01->x) / 4.0;
                double cy = (p00->y + p10->y + p11->y + p01->y) / 4.0;
                double cz = (p00->z + p10->z + p11->z + p01->z) / 4.0;
                prims[pc++] = eval_color_function3(sopts->color_function,
                                                    cx, cy, cz,
                                                    xlo, xhi, ylo, yhi, zlo, zhi,
                                                    sopts->color_function_scaling);
            }

            Expr* verts[4] = {
                xyz_point(p00->x, p00->y, p00->z),
                xyz_point(p10->x, p10->y, p10->z),
                xyz_point(p11->x, p11->y, p11->z),
                xyz_point(p01->x, p01->y, p01->z),
            };
            Expr* vlist  = expr_new_function(expr_new_symbol(SYM_List), verts, 4);
            Expr* pargs[1] = { vlist };
            prims[pc++] = expr_new_function(expr_new_symbol(SYM_Polygon), pargs, 1);
        }
    }

    /* Mesh: lines of constant first / second parameter, through the shared
     * grid mesh (Mesh -> n draws n equally spaced lines per direction,
     * Automatic 15, All one per sample row; issue #198). */
    if (gfx_mesh_any(&sopts->mesh)) {
        GfxGridPt* gg = malloc(sizeof(GfxGridPt) * ntotal);
        for (size_t k = 0; k < ntotal; k++)
            gg[k] = (GfxGridPt){ grid[k].x, grid[k].y, grid[k].z, grid[k].valid };
        Expr* ms = sopts->mesh_style ? evaluate(sopts->mesh_style) : NULL;
        gfx_mesh_grid_lines(&sopts->mesh, gg, n1, n2, t1min, t1max, t2min, t2max,
                            n1, n2, 3, ms, &prims, &pc, &pcap);
        free(gg);
    }

    /* Keep face opacity and mesh directives out of the boundary pen. */
    if (ne > 1) {
        edges[0] = expr_copy(sopts->boundary_style);
        prims[0] = expr_new_function(expr_new_symbol(SYM_List), prims, pc);
        prims[1] = expr_new_function(expr_new_symbol(SYM_List), edges, ne);
        pc = 2;
    }
    free(grid);
    if (pc == 0) { free(prims); return NULL; }
    *out_count = pc;
    return prims;
}

/* ---- Helper: is `e` a valid {var, min, max} iterator spec? ---- */
static bool is_iterator_3d(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && e->data.function.arg_count == 3
        && e->data.function.args[0]->type == EXPR_SYMBOL;
}

/* ---- Pre-scan for PlotLegends before option parsing ---- */
static Expr* prescan_plotlegends3d(Expr* res, size_t opts_start) {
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

/* ---- Assemble Graphics3D[prim_list, opts..., legend_meta?] ---- */
static Expr* make_graphics3d(Expr* prim_list, Expr** pass, size_t npass,
                               Expr* legend_meta) {
    gfx_store_plot_range("ParametricPlot3D", pass, &npass, prim_list, 3, 0, NULL, NULL);
    size_t g_argc = 1 + npass + (legend_meta ? 1 : 0);
    Expr** g_args = malloc(sizeof(Expr*) * g_argc);
    g_args[0] = prim_list;
    for (size_t i = 0; i < npass; i++) g_args[1 + i] = pass[i];
    if (legend_meta) g_args[g_argc - 1] = legend_meta;
    Expr* g = expr_new_function(expr_new_symbol(SYM_Graphics3D), g_args, g_argc);
    free(g_args);
    return g;
}

/* ---- Entry point ---- */

/* `labels` (borrowed, may be NULL): the user's own bodies, used as the
 * "Expressions" legend labels when a wrapper (RevolutionPlot3D,
 * SphericalPlot3D) hands in transformed Cartesian coordinates; ignored unless
 * there is one per plotted body. */
static Expr* parametric3d_run(Expr* res, Expr** labels, size_t nlabels);

Expr* builtin_parametricplot3d(Expr* res) {
    size_t argc = res->data.function.arg_count;
    /* ParametricPlot3D[{x, y, z}], [{x, y, z}, t] (a curve) or [.., u, v] (a
     * surface), with or without options: the ranges are estimated
     * (ParametricPlot3D`EstimatePlotRange, §20) and plotted over */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_PARAMETRIC3D)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_PARAMETRIC3D, "ParametricPlot3D");
        if (!rw) return NULL;
        Expr* out = builtin_parametricplot3d(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 2) return NULL;

    /* First positional arg after the body must be a {var, min, max} iterator. */
    Expr* iter1 = res->data.function.args[1];
    if (!is_iterator_3d(iter1)) return NULL;

    Expr* rd = plot_parametric_body(res, argc >= 3 && is_iterator_3d(res->data.function.args[2]), 3);
    if (rd) return rd;

    return parametric3d_run(res, NULL, 0);
}

static Expr* parametric3d_run(Expr* res, Expr** labels, size_t nlabels) {
    size_t argc = res->data.function.arg_count;
    const char* name = res->data.function.head->data.symbol.name;
    Expr* iter1 = res->data.function.args[1];
    Expr* var1 = iter1->data.function.args[0];
    double t1min, t1max;
    if (!plot_range_bounds(name, iter1, &t1min, &t1max)) return NULL;

    /* Check for optional second iterator → 2-iterator (surface) form. */
    bool two_iter = (argc >= 3) && is_iterator_3d(res->data.function.args[2]);
    size_t opts_start = two_iter ? 3 : 2;

    Expr* legends = prescan_plotlegends3d(res, opts_start);

    if (two_iter) {
        /* ---- 2-iterator form: parametric 3D surface patch ---- */
        Expr* iter2 = res->data.function.args[2];
        Expr* var2  = iter2->data.function.args[0];
        double t2min, t2max;
        if (!plot_range_bounds(name, iter2, &t2min, &t2max)) { expr_free(legends); return NULL; }

        Expr* body = res->data.function.args[0];

        /* Multi-surface detection: body is a List whose first element is also
         * a List (i.e. {{fx1,fy1,fz1}, {fx2,fy2,fz2}}), not a single
         * {fx,fy,fz} triple. */
        bool body_is_list = (body->type == EXPR_FUNCTION
                              && body->data.function.head->type == EXPR_SYMBOL
                              && body->data.function.head->data.symbol.name == SYM_List);
        bool multi2 = (body_is_list
                       && body->data.function.arg_count >= 1
                       && body->data.function.args[0]->type == EXPR_FUNCTION
                       && body->data.function.args[0]->data.function.head->type == EXPR_SYMBOL
                       && body->data.function.args[0]->data.function.head->data.symbol.name
                          == SYM_List);

        Expr** sub_bodies;
        size_t nsub;
        if (multi2) {
            sub_bodies = body->data.function.args;
            nsub       = body->data.function.arg_count;
        } else {
            sub_bodies = &body;
            nsub       = 1;
        }

        Param3DSampleOpts sopts;
        Expr** pass;
        size_t npass;
        Expr* color = NULL;
        if (!split_options_param3d(res, 3, 25, &sopts, &pass, &npass, &color)) {
            expr_free(legends); return NULL;
        }
        /* The n1 x n2 grid is sized by the user's PlotPoints: refuse one that
         * cannot be allocated (General::nomem) rather than dereference NULL. */
        bool grid_ok = mth_alloc2_ok(sopts.plot_points, sopts.plot_points2, sizeof(GridPt3DParam));
        Expr* pen = boundary_pen(sopts.boundary_style, sopts.wire);
        expr_free(sopts.boundary_style);
        sopts.boundary_style = pen;
        /* Reuse one checked work array across patches. A rectangle has
         * two sides of each length, and one slot for the directive. */
        Expr** edges = NULL;
        if (grid_ok && pen) {
            int64_t n = 2 * ((int64_t)sopts.plot_points + sopts.plot_points2 - 2) + 1;
            edges = mth_malloc_n(n, sizeof *edges);
        }
        if (!grid_ok || (pen && !edges)) {
            for (size_t k = 0; k < npass; k++) expr_free(pass[k]);
            free(pass); expr_free(color); expr_free(legends);
            gfx_mesh_free(&sopts.mesh);
            expr_free(sopts.boundary_style);
            return grid_ok ? mth_nomem_exception() : mth_nomem_abort();
        }

        IterShadow old1 = iter_spec_shadow(var1);
        IterShadow old2 = iter_spec_shadow(var2);

        size_t total = 0;
        Expr*** per_prims  = malloc(sizeof(Expr**) * nsub);
        size_t* per_counts = malloc(sizeof(size_t)  * nsub);
        Expr**  sstyles    = malloc(sizeof(Expr*)   * (nsub ? nsub : 1));
        bool any = false;

        Expr* style = multi2 && !sopts.have_style ? NULL : color;
        for (size_t si = 0; si < nsub; si++) {
            sstyles[si] = plot3d_style(style, si, nsub);
            per_prims[si] = build_param3d_surface(sub_bodies[si], var1, var2,
                                                   t1min, t1max, t2min, t2max,
                                                   &sopts, sstyles[si], edges, &per_counts[si]);
            if (per_counts[si] > 0) any = true;
            total += per_counts[si];
        }

        free(edges);
        expr_free(sopts.boundary_style);
        iter_spec_restore(var2, old2);
        iter_spec_restore(var1, old1);
        gfx_mesh_free(&sopts.mesh);

        (void)any;   /* nothing plottable is an empty Graphics3D (audit ParametricPlot3D#2) */

        /* Several surfaces: each surface's style and primitives form their
         * own List scope, so a directive (Opacity, a colour) of one surface
         * cannot carry over to the next. */
        bool scope_each = nsub > 1;
        Expr** prims = malloc(sizeof(Expr*) * (total ? total : 1));
        size_t pc = 0;
        for (size_t si = 0; si < nsub; si++) {
            if (scope_each) {
                if (per_counts[si] > 0)
                    prims[pc++] = expr_new_function(expr_new_symbol(SYM_List),
                                                    per_prims[si], per_counts[si]);
            } else {
                for (size_t j = 0; j < per_counts[si]; j++) prims[pc++] = per_prims[si][j];
            }
            free(per_prims[si]);
        }
        free(per_prims); free(per_counts);

        Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, pc);
        free(prims);

        Expr** lab = labels && nlabels == nsub ? labels : sub_bodies;
        Expr* legend_meta = build_legend_meta_resolved(legends, lab, nsub, sstyles);
        expr_free(legends);
        for (size_t si = 0; si < nsub; si++) expr_free(sstyles[si]);
        free(sstyles);

        Expr* g = make_graphics3d(prim_list, pass, npass, legend_meta);
        free(pass);
        expr_free(color);
        return g;

    } else {
        /* ---- 1-iterator form: 3D parametric space curve(s) ---- */
        Expr* spec = res->data.function.args[0];

        /* Multi-curve: spec is a List whose first element is also a List. */
        bool is_list_head = (spec->type == EXPR_FUNCTION
                              && spec->data.function.head->type == EXPR_SYMBOL
                              && spec->data.function.head->data.symbol.name == SYM_List);
        bool multi = (is_list_head
                      && spec->data.function.arg_count >= 1
                      && spec->data.function.args[0]->type == EXPR_FUNCTION
                      && spec->data.function.args[0]->data.function.head->type == EXPR_SYMBOL
                      && spec->data.function.args[0]->data.function.head->data.symbol.name
                         == SYM_List);

        Expr** bodies;
        size_t nbodies;
        if (multi) {
            bodies  = spec->data.function.args;
            nbodies = spec->data.function.arg_count;
        } else {
            bodies  = &spec;
            nbodies = 1;
        }

        Param3DSampleOpts sopts;
        Expr** pass;
        size_t npass;
        Expr* single_color = NULL;
        if (!split_options_param3d(res, 2, 25, &sopts, &pass, &npass, &single_color)) {
            expr_free(legends); return NULL;
        }

        IterShadow old1 = iter_spec_shadow(var1);

        size_t total = 0;
        Expr*** per_prims  = malloc(sizeof(Expr**) * nbodies);
        size_t* per_counts = malloc(sizeof(size_t)  * nbodies);
        bool any = false;

        Expr** cstyles = malloc(sizeof(Expr*) * (nbodies ? nbodies : 1));
        Expr* style = multi && !sopts.have_style ? NULL : single_color;
        for (size_t ci = 0; ci < nbodies; ci++) {
            Expr* cc = plot3d_style(style, ci, nbodies);
            cstyles[ci] = cc;
            per_prims[ci] = build_param3d_curve(bodies[ci], var1, t1min, t1max,
                                                  &sopts, cc, &per_counts[ci]);
            if (per_counts[ci] > 0) any = true;
            total += per_counts[ci];
        }

        iter_spec_restore(var1, old1);
        gfx_mesh_free(&sopts.mesh);

        /* A body never numeric on the range is an empty Graphics3D[{}, ...],
         * as in the reference (audit ParametricPlot3D#2). */
        (void)any;

        /* Several curves: each curve's style and primitives form their own
         * List scope (as in the 2D Plot), so one curve's thickness or opacity
         * cannot carry over to the next. */
        bool scope_each = nbodies > 1;
        size_t cap = total + (multi ? nbodies : 0) + 1;
        Expr** prims = malloc(sizeof(Expr*) * cap);
        size_t pc = 0;
        for (size_t ci = 0; ci < nbodies; ci++) {
            if (per_counts[ci] == 0) { free(per_prims[ci]); continue; }  /* an empty curve carries no style */
            /* each curve's style heads its primitives (a ColorFunction
             * colours every segment itself) */
            bool styled = !sopts.color_function || multi;
            if (scope_each) {
                size_t m = per_counts[ci] + (styled ? 1 : 0), k = 0;
                Expr** sc = malloc(sizeof(Expr*) * m);
                if (styled) sc[k++] = expr_copy(cstyles[ci]);
                for (size_t j = 0; j < per_counts[ci]; j++) sc[k++] = per_prims[ci][j];
                prims[pc++] = expr_new_function(expr_new_symbol(SYM_List), sc, m);
                free(sc);
            } else {
                if (styled) prims[pc++] = expr_copy(cstyles[ci]);
                for (size_t j = 0; j < per_counts[ci]; j++) prims[pc++] = per_prims[ci][j];
            }
            free(per_prims[ci]);
        }
        free(per_prims); free(per_counts);

        Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, pc);
        free(prims);

        Expr** lab = labels && nlabels == nbodies ? labels : bodies;
        Expr* legend_meta = build_legend_meta_resolved(legends, lab, nbodies, cstyles);
        expr_free(legends);
        for (size_t ci = 0; ci < nbodies; ci++) expr_free(cstyles[ci]);
        free(cstyles);

        Expr* g = make_graphics3d(prim_list, pass, npass, legend_meta);
        free(pass);
        expr_free(single_color);
        return g;
    }
}

/* ---- RevolutionPlot3D ---- */

/* Reduce a surface to held Cartesian coordinates. Expand them under the
 * same iterator Block as ParametricPlot3D, before coordinate compilation.
 * The original head is retained for range and option diagnostics. */
static Expr* coordinate_surface(Expr* res, Expr* body, Expr* angle, size_t start,
                                const char* skip, Expr** labels, size_t nlabels) {
    size_t argc = res->data.function.arg_count;
    Expr** args = malloc((argc + 1) * sizeof(*args));
    args[0] = body;
    args[1] = expr_copy(res->data.function.args[1]);
    args[2] = angle;
    size_t n = 3;
    for (size_t i = start; i < argc; i++) {
        Expr* opt = res->data.function.args[i];
        if (skip && is_rule_arg(opt) && opt->data.function.args[0]->type == EXPR_SYMBOL
            && opt->data.function.args[0]->data.symbol.name == skip) continue;
        args[n++] = expr_copy(opt);
    }
    Expr* call = expr_new_function(expr_copy(res->data.function.head), args, n);
    free(args);
    Expr* expanded = plot_redispatch_list_body(call, 2);
    if (expanded && eval_unwind_pending()) {   /* the body threw: propagate it */
        expr_free(call);
        return expanded;
    }
    Expr* result = parametric3d_run(expanded ? expanded : call, labels, nlabels);
    expr_free(expanded);
    expr_free(call);
    return result;
}

static bool surface_list(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* A positional argument that should be an iterator {v, min, max} but is not:
 * report it as Plot3D does (pllim/plln/plld via plot_range_bounds). */
static void iterator_message(const char* head, const Expr* spec) {
    double lo, hi;
    (void)plot_range_bounds(head, spec, &lo, &hi);
}

/* The "Expressions" legend labels of a wrapper: the user's own bodies, one per
 * plotted surface (borrowed). A single body is one label; {f} is labelled f. */
static Expr** user_labels(Expr* body, bool several, size_t* n) {
    if (!several) {
        *n = 1;
        Expr** l = malloc(sizeof(Expr*));
        l[0] = surface_list(body) && body->data.function.arg_count == 1
             ? body->data.function.args[0] : body;
        return l;
    }
    *n = body->data.function.arg_count;
    Expr** l = malloc(sizeof(Expr*) * (*n ? *n : 1));
    for (size_t i = 0; i < *n; i++) {
        Expr* b = body->data.function.args[i];
        l[i] = surface_list(b) && b->data.function.arg_count == 1 ? b->data.function.args[0] : b;
    }
    return l;
}

static Expr* unit_axis(int i) {
    Expr* v[3];
    for (int j = 0; j < 3; j++) v[j] = expr_new_integer(i == j);
    return expr_new_function(expr_new_symbol(SYM_List), v, 3);
}

static Expr* revolution_axis(Expr* rhs) {
    Expr* e = evaluate(rhs);
    if (surface_list(e) && e->data.function.arg_count == 3) {
        double v[3];
        if (gfx_coerce_double(e->data.function.args[0], &v[0])
            && gfx_coerce_double(e->data.function.args[1], &v[1])
            && gfx_coerce_double(e->data.function.args[2], &v[2])
            && (v[0] != 0 || v[1] != 0 || v[2] != 0)) return e;
    } else if (e->type == EXPR_STRING) {
        for (int i = 0; i < 3; i++) {
            if (e->data.string[0] == "XYZ"[i] && e->data.string[1] == '\0') {
                expr_free(e);
                return unit_axis(i);
            }
        }
    }
    char* s = expr_to_string(e);
    mth_message("RevolutionPlot3D", "axis",
                "The value of the option RevolutionAxis -> %s is not \"X\", \"Y\", \"Z\" or a vector.",
                s ? s : "?");
    free(s);
    expr_free(e);
    return unit_axis(2);
}

/* RotationMatrix[angle, axis] . {x, y, z}. Use the kernel's own
 * rotation convention, including normalization of oblique axes. */
static Expr* rotate_profile(Expr* f, Expr* var, Expr* matrix) {
    Expr* point;
    /* {f} is the height f, the form that lists several: {{f1}, {f2}}. */
    if (surface_list(f) && f->data.function.arg_count == 1) f = f->data.function.args[0];
    if (surface_list(f) && f->data.function.arg_count == 3) {
        point = expr_copy(f);
    } else {
        bool pair = surface_list(f);
        if (pair && f->data.function.arg_count != 2) return NULL;
        Expr* p[3] = { expr_copy(pair ? f->data.function.args[0] : var), expr_new_integer(0),
                       expr_copy(pair ? f->data.function.args[1] : f) };
        point = expr_new_function(expr_new_symbol(SYM_List), p, 3);
    }
    Expr* dot[2] = { expr_copy(matrix), point };
    return expr_new_function(expr_new_symbol(SYM_Dot), dot, 2);
}

Expr* builtin_revolutionplot3d(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;
    /* RevolutionPlot3D[f], RevolutionPlot3D[f, t] (and with options): the
     * profile's range is estimated (RevolutionPlot3D`EstimatePlotRange); the
     * angle stays the full turn. */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_REVOLUTION)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_REVOLUTION, "RevolutionPlot3D");
        if (!rw) return NULL;
        Expr* out = builtin_revolutionplot3d(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 2) return NULL;
    if (!is_iterator_3d(a[1])) {
        if (!is_rule_arg(a[1])) iterator_message("RevolutionPlot3D", a[1]);
        return NULL;
    }
    Expr* flat = plot_splice_option_lists(res, 2);
    if (flat) return flat;
    bool explicit_angle = argc > 2 && is_iterator_3d(a[2]);
    size_t start = explicit_angle ? 3 : 2;
    const char* key = intern_symbol("RevolutionAxis");
    Expr* axis = NULL;
    for (size_t i = start; i < argc; i++) {
        if (!is_rule_arg(a[i])) {
            /* the third argument, when not an option, is the angle iterator */
            if (i == 2) iterator_message("RevolutionPlot3D", a[i]);
            return NULL;
        }
        Expr* lhs = a[i]->data.function.args[0];
        if (!axis && lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == key)
            axis = a[i]->data.function.args[1];
    }
    if (!surface_list(a[0])) {
        Expr* rd = plot_redispatch_list_body(res, start - 1);
        if (rd) return rd;
    }
    Expr* angle;
    if (explicit_angle) angle = expr_copy(a[2]);
    else {
        Expr* turn[2] = { expr_new_integer(2), expr_new_symbol(SYM_Pi) };
        Expr* spec[3] = { mth_scratch_symbol("phi"), expr_new_integer(0),
                          expr_new_function(expr_new_symbol(SYM_Times), turn, 2) };
        angle = expr_new_function(expr_new_symbol(SYM_List), spec, 3);
    }
    Expr* rot[2] = { expr_copy(angle->data.function.args[0]),
                     axis ? revolution_axis(axis) : unit_axis(2) };
    Expr* matrix = expr_new_function(expr_new_symbol("RotationMatrix"), rot, 2);
    Expr* var = a[1]->data.function.args[0];
    Expr* body = NULL;
    bool several = surface_list(a[0]) && a[0]->data.function.arg_count
                   && surface_list(a[0]->data.function.args[0]);
    if (several) {
        size_t n = a[0]->data.function.arg_count;
        Expr** profiles = malloc(n * sizeof(*profiles));
        size_t i = 0;
        for (; i < n; i++) {
            profiles[i] = rotate_profile(a[0]->data.function.args[i], var, matrix);
            if (!profiles[i]) break;
        }
        if (i == n) body = expr_new_function(expr_new_symbol(SYM_List), profiles, n);
        else while (i) expr_free(profiles[--i]);
        free(profiles);
    } else {
        body = rotate_profile(a[0], var, matrix);
    }
    expr_free(matrix);
    if (!body) { expr_free(angle); return NULL; }
    size_t nlab;
    Expr** lab = user_labels(a[0], several, &nlab);
    Expr* out = coordinate_surface(res, body, angle, start, key, lab, nlab);
    free(lab);
    return out;
}

/* ---- SphericalPlot3D ---- */

/* Multiply by the radial unit vector, leaving the symbolic work to the
 * iterator-local expansion in coordinate_surface. Polar angle t is
 * measured from +z, azimuth p from +x towards +y. */
static Expr* spherical_profile(Expr* radius, Expr* t, Expr* p) {
    Expr* sint = expr_new_function(expr_new_symbol(SYM_Sin), (Expr*[]){ expr_copy(t) }, 1);
    Expr* cost = expr_new_function(expr_new_symbol(SYM_Cos), (Expr*[]){ expr_copy(t) }, 1);
    Expr* sinp = expr_new_function(expr_new_symbol(SYM_Sin), (Expr*[]){ expr_copy(p) }, 1);
    Expr* cosp = expr_new_function(expr_new_symbol(SYM_Cos), (Expr*[]){ expr_copy(p) }, 1);
    Expr* v[3] = {
        expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(sint), cosp }, 2),
        expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ sint, sinp }, 2),
        cost
    };
    Expr* point[2] = { expr_copy(radius), expr_new_function(expr_new_symbol(SYM_List), v, 3) };
    return expr_new_function(expr_new_symbol(SYM_Times), point, 2);
}

Expr* builtin_sphericalplot3d(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;
    /* SphericalPlot3D[r], SphericalPlot3D[r, theta, phi] (and with options):
     * the canonical ranges {theta, 0, Pi}, {phi, 0, 2 Pi} -- every direction
     * once (SphericalPlot3D`EstimatePlotRange: nothing to estimate). */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_SPHERICAL)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_SPHERICAL, "SphericalPlot3D");
        if (!rw) return NULL;
        Expr* out = builtin_sphericalplot3d(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 3) return NULL;
    for (size_t k = 1; k <= 2; k++) {
        if (!is_iterator_3d(a[k])) {
            if (!is_rule_arg(a[k])) iterator_message("SphericalPlot3D", a[k]);
            return NULL;
        }
    }
    Expr* flat = plot_splice_option_lists(res, 3);
    if (flat) return flat;
    for (size_t i = 3; i < argc; i++)
        if (!is_rule_arg(a[i])) return NULL;

    Expr* t = a[1]->data.function.args[0];
    Expr* p = a[2]->data.function.args[0];
    Expr* body;
    if (surface_list(a[0])) {
        size_t n = a[0]->data.function.arg_count;
        if (n == 0) return NULL;
        Expr** points = malloc(n * sizeof(*points));
        for (size_t i = 0; i < n; i++)
            points[i] = spherical_profile(a[0]->data.function.args[i], t, p);
        body = expr_new_function(expr_new_symbol(SYM_List), points, n);
        free(points);
    } else {
        Expr* rd = plot_redispatch_list_body(res, 2);
        if (rd) return rd;
        body = spherical_profile(a[0], t, p);
    }
    size_t nlab;
    Expr** lab = user_labels(a[0], surface_list(a[0]), &nlab);
    Expr* out = coordinate_surface(res, body, expr_copy(a[2]), 3, NULL, lab, nlab);
    free(lab);
    return out;
}
