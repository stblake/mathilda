/* plot3d.c — Plot3D[f, {x,xmin,xmax}, {y,ymin,ymax}, opts...].
 *
 * Mirrors plot.c's shape as closely as the dimensionality allows: HoldAll
 * (the iterator vars have no value yet), a single split_options3() pass
 * that separates the sampler's own options from a passthrough list copied
 * onto the resulting Graphics3D[...] result -- exactly split_options's role
 * in plot.c, just with the smaller set of options that have a 3D meaning.
 * Anything not recognised here falls into the generic passthrough branch and
 * is inertly ignored by the renderer.
 *
 * The one place 3D genuinely cannot reuse 2D's sampler (sampling.c) is the
 * adaptive refinement itself: that sampler bisects an *ordered* 1D interval,
 * which has no 2D analogue without inventing a per-cell quadtree -- and a
 * quadtree creates T-junction cracks where differently-refined cells meet.
 * Instead MaxRecursion here doubles the *whole* grid's resolution when a
 * cheap flatness spot-check fails, capped at a few levels and a hard
 * point-count ceiling. This stays crack-free (every level is a uniform grid)
 * and gives MaxRecursion real meaning, at the cost of refining more than
 * strictly necessary -- an acceptable trade for "simple and clear" over a
 * true adaptive mesh. */

#include "plot3d.h"
#include "plotrange.h"
#include "plot_common.h"
#include "common.h"
#include "graphics_options.h"
#include "message.h"
#include "print.h"
#include "sampling.h"
#include "compile/autocompile.h"
#include "iter.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "checked_alloc.h"   /* mth_alloc2_ok: the PlotPoints grid */
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ---- PlotRange: explicit numeric z-band (mirrors plot.c's plotrange_yband) ---- */

static bool list2_nums3(Expr* e, double* a, double* b) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && e->data.function.arg_count == 2
        && numericize_bound(e->data.function.args[0], a)
        && numericize_bound(e->data.function.args[1], b);
}

/* Recognizes a bare {zmin,zmax}, an {xspec,{zmin,zmax}} pair, or a
 * {{xmin,xmax},{ymin,ymax},{zmin,zmax}} triple -- in every case taking the
 * last element if it is itself a 2-number list, else the whole 2-number
 * list. Anything with a non-numeric (Automatic/All) z side leaves the
 * outputs untouched and returns false. */
static bool plotrange_zband(Expr* rhs, double* lo, double* hi) {
    Expr* v = evaluate(rhs);
    double a, b;
    bool ok = false;
    if (v->type == EXPR_FUNCTION && v->data.function.head
        && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_List) {
        size_t n = v->data.function.arg_count;
        if (n >= 2 && list2_nums3(v->data.function.args[n - 1], &a, &b)) ok = true;
        else if (n == 2 && numericize_bound(v->data.function.args[0], &a)
                 && numericize_bound(v->data.function.args[1], &b)) ok = true;
    } else if (v->type != EXPR_SYMBOL && numericize_bound(v, &b) && b > 0) {
        a = -b;                                     /* s: {-s, s} in z */
        ok = true;
    }
    expr_free(v);
    if (ok && a > b) { double t = a; a = b; b = t; }
    if (ok && a < b) { *lo = a; *hi = b; return true; }
    return false;
}

/* ---- Option parsing ---- */

/* Plot3D has two parameters. An implicit surface uses three axes
 * and reads the same rendering, style and sampling options. */
bool plot3d_split_options(Expr* res, size_t dim, Plot3DSampleOpts* sopts,
                            Expr*** passthrough_out, size_t* passthrough_count_out,
                            Expr** single_color_out) {
    const char* name3 = res->data.function.head->data.symbol.name;
    sopts->plot_points = 25;
    for (size_t k = 0; k < 3; k++) sopts->shape[k] = 25;
    sopts->boundary = NULL;
    sopts->contours = NULL;
    sopts->legends = NULL;
    sopts->max_recursion = 2;
    gfx_mesh_parse(NULL, dim, &sopts->mesh);
    for (size_t k = 0; k < dim; k++) sopts->mesh.axis[k].kind = GFX_MESH_AUTOMATIC;
    sopts->mesh_style = NULL;
    sopts->region_function = NULL;
    sopts->color_function = NULL;
    sopts->color_function_scaling = true;
    sopts->exclusion_style = NULL;
    sopts->zclip_lo = 0.0;
    sopts->zclip_hi = -1.0;
    *single_color_out = NULL;

    size_t argc = res->data.function.arg_count;
    /* +3 headroom for the Axes/BoxRatios defaults potentially
     * appended below when the caller didn't already supply them. */
    size_t cap = (argc > 3 ? argc - 3 : 0) + 3 + 1; /* PlotRangePadding */
    Expr** passthrough = malloc(sizeof(Expr*) * cap);
    size_t n = 0;

    bool have_axes = false, have_box_ratios = false;

#define FAIL_CLEANUP3() do { for (size_t k_ = 0; k_ < n; k_++) expr_free(passthrough[k_]); free(passthrough); \
        gfx_mesh_free(&sopts->mesh); expr_free(*single_color_out); *single_color_out = NULL; return false; } while (0)

    for (size_t i = dim + 1; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) FAIL_CLEANUP3();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (dim == 3 && name == SYM_BoundaryStyle) {
            sopts->boundary = rhs;
        } else if (dim == 3 && name == SYM_Contours) {
            sopts->contours = rhs;
        } else if (dim == 3 && name == SYM_PlotLegends) {
            sopts->legends = rhs;
        } else if (dim == 3 && name == SYM_PlotPoints) {
            Expr* v = evaluate(rhs);
            long defaults[3] = {25, 25, 25};
            bool ok = gfx_plot_points(name3, v, 3, defaults, sopts->shape);
            expr_free(v);
            if (!ok) FAIL_CLEANUP3();
        } else if (dim == 3 && name == SYM_MaxRecursion) {
            if (!gfx_max_recursion(rhs, 2, &sopts->max_recursion)) FAIL_CLEANUP3();
        } else if (name == SYM_PlotPoints) {
            /* n, Automatic (the default, audit Plot3D#2) or {nx, ny} (audit Plot3D#3). The
             * adaptive sampler refines one square base grid, so a per-axis count samples the
             * base grid at the finer of the two and lets the refinement follow the surface. */
            long vx = sopts->plot_points, vy = sopts->plot_points;
            if (!parse_plot_points_pair("Plot3D", rhs, &vx, &vy)) FAIL_CLEANUP3();
            sopts->plot_points = vx > vy ? vx : vy;
        } else if (name == SYM_MaxRecursion) {
            Expr* mv = evaluate(rhs);
            bool automatic = mv->type == EXPR_SYMBOL && mv->data.symbol.name == SYM_Automatic;
            expr_free(mv);
            if (!automatic) {
                long v;
                if (!parse_long_value(rhs, &v) || v < 0) FAIL_CLEANUP3();
                sopts->max_recursion = (int)v;
            }
        } else if (name == SYM_Mesh) {
            /* The shared Mesh grammar (graphics_options.h): None, All, Full,
             * Automatic (15 lines, the default), n, {nx, ny}, positions --
             * n equally spaced lines in each direction (issue #199). */
            gfx_mesh_option(rhs, dim, &sopts->mesh);
        } else if (name == SYM_MeshStyle) {
            sopts->mesh_style = rhs;
        } else if (name == SYM_RegionFunction) {
            /* RegionFunction -> None is the default (no restriction), not a
             * function that rejects every point. */
            Expr* v = evaluate(rhs);
            bool none = v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None;
            expr_free(v);
            sopts->region_function = none ? NULL : rhs;
        } else if (name == SYM_ColorFunction) {
            sopts->color_function = rhs;
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            sopts->color_function_scaling = !(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_ExclusionStyle) {
            /* Store the raw rhs for use in the sampler; also pass through to
             * the Graphics3D options so the renderer can inspect it if needed. */
            sopts->exclusion_style = rhs;
            Expr* val = evaluate(rhs);
            Expr* a[2] = { expr_copy(lhs), val };
            passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        } else if (name == SYM_PlotStyle || (dim == 3 && name == SYM_ContourStyle)) {
            /* The style goes on the surface's primitives (graphics_options.h,
             * "what a plot stores"), not into the picture's options, so Show
             * keeps it on this surface only (issue #196). */
            if (*single_color_out) expr_free(*single_color_out);
            *single_color_out = evaluate(rhs);
            if (*single_color_out && (*single_color_out)->type == EXPR_SYMBOL
                && ((*single_color_out)->data.symbol.name == SYM_Automatic
                    || (dim == 3 && (*single_color_out)->data.symbol.name == SYM_None))) {
                expr_free(*single_color_out);
                *single_color_out = NULL;
            }
        } else {
            if (name == SYM_Axes) have_axes = true;
            else if (name == SYM_BoxRatios) have_box_ratios = true;
            else if (name == SYM_PlotRange) {
                /* Pins the refinement's z-band; the value still passes
                 * through below for the renderer's box framing. */
                plotrange_zband(rhs, &sopts->zclip_lo, &sopts->zclip_hi);
            }
            /* Plot3D is HoldAll, so this option's value would otherwise
             * reach the Graphics3D[...] result unevaluated -- evaluate it
             * here once, exactly as split_options does for Plot. */
            Expr* val = evaluate(rhs);
            Expr* a[2] = { expr_copy(lhs), val };
            passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    if (!have_axes) {
        Expr* a[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_True) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_box_ratios) {
        /* Implicit surfaces use a cube. Plot3D retains a display box of side ratios 1:1:0.4,
         * so the z-shape reads clearly instead of being flattened to true
         * scale (where a small z-range hides the surface). */
        Expr* r[3] = { expr_new_real(1.0), expr_new_real(1.0), expr_new_real(dim == 3 ? 1.0 : 0.4) };
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), r, 3);
        Expr* a[2] = { expr_new_symbol(SYM_BoxRatios), rl };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }

    *passthrough_out = passthrough;
    *passthrough_count_out = n;
    return true;
}
#undef FAIL_CLEANUP3

/* ---- Grid sampling ---- */

typedef struct {
    double x, y, z; /* z = f(x,y) when fn_ok, else 0 */
    bool   valid;   /* fn_ok AND RegionFunction accepted */
    bool   fn_ok;   /* f(x,y) evaluated to a finite real (z is meaningful) */
    /* State of the cell starting here, for rims on grid lines. */
    enum { CELL_EMPTY, CELL_FULL, CELL_PARTIAL, CELL_COLLAPSED } cell;
} GridPt;

typedef struct {
    Expr* varx;            /* iterator symbol, borrowed */
    Expr* vary;             /* iterator symbol, borrowed */
    Expr* body;             /* f, borrowed */
    Expr* region_function;  /* borrowed; NULL = none */
    AutoCompiled* ac;       /* compiled body fast path f(x,y); NULL = interpreter */
} Plot3DEvalCtx;

/* RegionFunction: f[x,y,z] (3-arg) tried first (Mathematica's Plot3D
 * convention); anything that doesn't resolve to True/False falls back to
 * the shared 2-arg/1-arg idiom (eval_region) Plot already uses, so a
 * RegionFunction written for Plot keeps working under Plot3D too. */
static bool region3(Expr* region_fn, double x, double y, double z, bool callback) {
    Expr* args3[3] = { expr_new_real(x), expr_new_real(y), expr_new_real(z) };
    Expr* call3 = expr_new_function(expr_copy(region_fn), args3, 3);
    Expr* r3 = callback ? eval_callback(call3) : evaluate(call3);
    expr_free(call3);
    bool true3 = (r3->type == EXPR_SYMBOL && r3->data.symbol.name == SYM_True);
    bool false3 = (r3->type == EXPR_SYMBOL && r3->data.symbol.name == SYM_False);
    expr_free(r3);
    if (true3) return true;
    if (false3 || (callback && eval_unwind_pending())) return false;
    return eval_region(region_fn, x, y);
}

bool eval_region3(Expr* region_fn, double x, double y, double z) {
    return region3(region_fn, x, y, z, false);
}

/* Evaluate f(x,y) and store the result in *z_out when finite. Does NOT
 * apply RegionFunction -- use plot3d_eval_fn for the combined check. */
static bool plot3d_eval_z(double x, double y, Plot3DEvalCtx* ctx, double* z_out) {
    if (ctx->ac) {
        double xs[2] = { x, y }, z;
        if (!plot_sample_compiled(ctx->ac, xs, &z) || !isfinite(z)) return false;
        *z_out = z;
        return true;
    }
    Expr* xval = expr_new_real(x);
    Expr* yval = expr_new_real(y);
    symtab_add_own_value(ctx->varx->data.symbol.name, ctx->varx, xval);
    symtab_add_own_value(ctx->vary->data.symbol.name, ctx->vary, yval);
    /* A failed sample and an interrupted evaluation are different. Park
     * the first Throw or Abort for the enclosing evaluator frame. */
    Expr* result = eval_callback(ctx->body);
    bool ok = !eval_unwind_pending() && plot_sample_real(result, z_out);
    expr_free(result);
    expr_free(xval);
    expr_free(yval);
    return ok;
}

static bool plot3d_eval_fn(double x, double y, Plot3DEvalCtx* ctx, double* z_out) {
    return plot3d_eval_z(x, y, ctx, z_out) &&
           (!ctx->region_function || region3(ctx->region_function, x, y, *z_out, true));
}

static GridPt* build_grid(Plot3DEvalCtx* ctx, double xmin, double xmax, double ymin, double ymax, long n) {
    GridPt* grid = malloc(sizeof(GridPt) * (size_t)n * (size_t)n);
    for (long i = 0; i < n; i++) {
        double x = xmin + (xmax - xmin) * (double)i / (double)(n - 1);
        if (i == n - 1) x = xmax; /* avoid float drift off the edge */
        for (long j = 0; j < n; j++) {
            double y = ymin + (ymax - ymin) * (double)j / (double)(n - 1);
            if (j == n - 1) y = ymax;
            double z = 0.0;
            bool fn_ok = plot3d_eval_z(x, y, ctx, &z);
            bool valid = fn_ok && (!ctx->region_function ||
                                    region3(ctx->region_function, x, y, z, true));
            if (eval_unwind_pending()) { free(grid); return NULL; }
            GridPt* p = &grid[i * n + j];
            p->x = x; p->y = y; p->z = fn_ok ? z : 0.0;
            p->valid = valid; p->fn_ok = fn_ok; p->cell = CELL_EMPTY;
        }
    }
    return grid;
}

/* Clamp into the displayed z-band, exactly mirroring sampling.c's
 * clamp_band: a degenerate band (lo >= hi) means "no clip". */
static double clamp_band3(double z, double lo, double hi) {
    if (!(lo < hi)) return z;
    if (z < lo) return lo;
    if (z > hi) return hi;
    return z;
}

/* Maximum deviation of the surface from its bilinear interpolant at each
 * cell center, as a fraction of the displayed z-extent -- the 2D analogue
 * of sampling.c's chord-vs-curve flatness test (see the file header comment
 * for why this drives whole-grid doubling rather than a per-cell quadtree).
 * One extra f[x,y] evaluation per cell. */
#define FLAT_TOL3D 0.0025

static bool surface_is_flat(Plot3DEvalCtx* ctx, const GridPt* grid, long n,
                             double zclip_lo, double zclip_hi, double zspan) {
    for (long i = 0; i + 1 < n; i++) {
        for (long j = 0; j + 1 < n; j++) {
            const GridPt* p00 = &grid[i * n + j],     *p10 = &grid[(i + 1) * n + j];
            const GridPt* p01 = &grid[i * n + j + 1], *p11 = &grid[(i + 1) * n + j + 1];
            if (!p00->valid || !p10->valid || !p01->valid || !p11->valid) continue;

            double cx = (p00->x + p10->x) / 2.0;
            double cy = (p00->y + p01->y) / 2.0;
            double cz;
            if (!plot3d_eval_fn(cx, cy, ctx, &cz)) {
                if (eval_unwind_pending()) return true;
                continue;
            }

            double bilinear = (p00->z + p10->z + p01->z + p11->z) / 4.0;
            double dev = fabs(clamp_band3(cz, zclip_lo, zclip_hi) - clamp_band3(bilinear, zclip_lo, zclip_hi));
            if (dev > FLAT_TOL3D * zspan) return false;
        }
    }
    return true;
}

/* Samples f over [xmin,xmax]x[ymin,ymax] on a uniform grid, doubling the
 * whole grid's resolution (up to max_recursion times, hard-capped at 200
 * points/axis) while surface_is_flat() fails. Returns the final grid at
 * resolution *out_n x *out_n (caller frees with free()). */
static GridPt* sample_surface(Plot3DEvalCtx* ctx, double xmin, double xmax, double ymin, double ymax,
                               long plot_points, int max_recursion,
                               double zclip_lo, double zclip_hi, long* out_n) {
    long n = plot_points;
    GridPt* grid = build_grid(ctx, xmin, xmax, ymin, ymax, n);

    for (int level = 0; grid && level < max_recursion && n < 200; level++) {
        size_t total = (size_t)n * (size_t)n;
        double* zs = malloc(sizeof(double) * total);
        size_t zc = 0;
        for (size_t k = 0; k < total; k++) {
            if (grid[k].valid) zs[zc++] = clamp_band3(grid[k].z, zclip_lo, zclip_hi);
        }
        double zlo, zhi;
        plot_robust_yrange(zs, zc, &zlo, &zhi);
        free(zs);
        double zspan = (zhi > zlo) ? zhi - zlo : 1.0;

        if (surface_is_flat(ctx, grid, n, zclip_lo, zclip_hi, zspan)) break;

        long nn = n * 2;
        if (nn > 200) nn = 200;
        free(grid);
        n = nn;
        grid = build_grid(ctx, xmin, xmax, ymin, ymax, n);
    }

    *out_n = n;
    return grid;
}

/* ---- Primitive assembly ---- */

static Expr* mesh_line(const GridPt* a, const GridPt* b) {
    Expr* pts[2] = { gfx_point3(a->x, a->y, a->z), gfx_point3(b->x, b->y, b->z) };
    Expr* plist = expr_new_function(expr_new_symbol(SYM_List), pts, 2);
    Expr* largs[1] = { plist };
    return expr_new_function(expr_new_symbol(SYM_Line), largs, 1);
}

/* ---- Sutherland-Hodgman boundary clipping ---- */

typedef struct {
    double x, y, z;
    bool   is_crossing; /* vertex on a clipped edge */
} ClipPt;

/* Work from the accepted end, so the two incident cells obtain the same
 * vertex, including its height. Never interpolate with the zero stored in
 * a failed sample. An isolated failure (e.g. 1/x at zero) has no rejected
 * interval. A pole at the end of a half-open domain has no finite limit. */
static bool edge_point(Plot3DEvalCtx* ctx, const GridPt* in, const GridPt* out,
                       ClipPt* result) {
    double lo = 0., hi = 1., z = in->z;
    bool rejected = false;
    for (int k = 0; k < 54; k++) {
        double t = (lo + hi) * .5;
        double x = in->x + t * (out->x - in->x);
        double y = in->y + t * (out->y - in->y);
        double value;
        if (plot3d_eval_fn(x, y, ctx, &value)) {
            lo = t;
            z = value;
        } else {
            if (eval_unwind_pending()) return false;
            hi = t;
            if (x != out->x || y != out->y) rejected = true;
        }
    }
    if (!rejected && !out->fn_ok) return false;
    /* Is the height settled at the cut? Sample at three distances inside
     * it, each 2^-10 of the last. Near a Hoelder boundary, z ~ z* + C d^p
     * (any root), the successive differences shrink by 2^(-10p); a
     * logarithmic pole has equal differences and a power pole growing
     * ones. Accepting a ratio up to 1/2 admits every exponent p >= 0.1.
     * The floor admits a surface that is constant up to rounding noise,
     * whose differences are noise against noise. A cut within 2^-24 of
     * the accepted corner is that corner: the last probe would fall below
     * the 2^-54 resolution of the search. */
    if (lo >= 0x1p-24) {
        double step = fmin(lo, 1. / 64) * 0x1p-6, zs[3];
        for (int k = 0; k < 3; k++, step *= 0x1p-10) {
            double t = lo - step;
            if (!plot3d_eval_fn(in->x + t * (out->x - in->x),
                                in->y + t * (out->y - in->y), ctx, &zs[k]))
                return false;   /* an isolated failure inside, or an unwind */
        }
        double d1 = fabs(zs[1] - zs[0]), d2 = fabs(zs[2] - zs[1]);
        double noise = 64 * DBL_EPSILON *
            fmax(1., fmax(fmax(fabs(zs[0]), fabs(zs[2])), fabs(z)));
        if (d2 > .5 * d1 + noise || fabs(z - zs[2]) > d2 + noise) return false;
    } else {
        lo = 0.;
        z = in->z;
    }
    *result = (ClipPt){ in->x + lo * (out->x - in->x),
                        in->y + lo * (out->y - in->y), z, true };
    /* The last accepted sample may be one representable step from a
     * corner because evaluating the body rounded back onto its boundary.
     * Use the corner itself rather than emitting a one-ulp sliver. */
    if ((result->x == in->x || result->x == nextafter(in->x, out->x)) &&
        (result->y == in->y || result->y == nextafter(in->y, out->y)))
        *result = (ClipPt){ in->x, in->y, in->z, true };
    return true;
}

/* The cut on one grid edge, shared by the two cells either side of it, so
 * an edge is bisected once rather than once per cell (the answer is the
 * same either way: edge_point always works from the accepted end). */
typedef struct {
    signed char state;  /* 0 not yet searched, 1 cut found, -1 no finite cut */
    ClipPt pt;
} EdgeCut;

/* Clip a cell in counterclockwise order. An edge ending exactly at a
 * retained grid vertex contributes that vertex once. edges[k] caches the
 * cut on the side ending at the k-th corner (q3-q0, q0-q1, q1-q2, q2-q3).
 *
 * Returns the vertex count of the polygon in out[0..]. A cell whose two
 * accepted corners are diagonal is ambiguous: the domain may join them
 * across the middle (one hexagon) or keep them apart (two triangles, as
 * at the saddle of Sqrt[x y]). The midpoints of the two chords that would
 * bridge them decide; when either is rejected, out[0..2] and out[3..5]
 * are the two triangles, the return value is 3 and *second is 3.
 * Otherwise *second is 0. */
static int clip_quad(Plot3DEvalCtx* ctx, const GridPt* q0, const GridPt* q1,
                     const GridPt* q2, const GridPt* q3, EdgeCut* edges[4],
                     ClipPt* out, int* second) {
    const GridPt* poly[4] = { q0, q1, q2, q3 };
    int nc = 0;
    *second = 0;
    for (int i = 0; i < 4; i++) {
        const GridPt* curr = poly[i];
        const GridPt* prev = poly[(i + 3) & 3];
        if (curr->valid != prev->valid) {
            EdgeCut* e = edges[i];
            if (e->state == 0) {
                const GridPt* a = curr->valid ? curr : prev;
                const GridPt* b = curr->valid ? prev : curr;
                e->state = edge_point(ctx, a, b, &e->pt) ? 1 : -1;
                /* An unwind is not a verdict on the edge; the caller stops. */
                if (eval_unwind_pending()) return 0;
            }
            if (e->state < 0) return 0;
            out[nc++] = e->pt;
        }
        if (curr->valid) {
            out[nc++] = (ClipPt){ curr->x, curr->y, curr->z, false };
        }
    }
    int count = 0;
    for (int k = 0; k < nc; k++) {
        if (count && out[k].x == out[count-1].x && out[k].y == out[count-1].y)
            out[count-1].is_crossing = true;
        else out[count++] = out[k];
    }
    if (count > 1 && out[0].x == out[count-1].x && out[0].y == out[count-1].y) {
        out[0].is_crossing = true;
        count--;
    }
    /* Six vertices with none merged: two diagonal corners and four cuts,
     * laid out cut, corner, cut, cut, corner, cut from the first corner's
     * predecessor. out[0] is always a cut, so the first corner v is 1
     * (q0 and q2 accepted) or 2 (q1 and q3). */
    if (nc == 6 && count == 6) {
        int v = out[1].is_crossing ? 2 : 1;
        /* The chords (v+1, v+2) and (v+4, v+5) cut off the two rejected
         * corners. The hexagon is right when the middle of the cell, between
         * them, is in the domain: probe the centre and the points halfway
         * from it to each chord's midpoint. (A chord's own midpoint does not
         * decide: it lies on the rejected side for a convex rejected corner
         * as much as at a saddle; and the centre alone is not enough, as at
         * the saddle of Sqrt[x y] it is the boundary point itself.) */
        double cx = (q0->x + q2->x) / 2., cy = (q0->y + q2->y) / 2., z;
        bool joined = plot3d_eval_fn(cx, cy, ctx, &z);
        for (int k = 1; k <= 4 && joined; k += 3) {
            const ClipPt* a = &out[(v + k) % 6];
            const ClipPt* b = &out[(v + k + 1) % 6];
            joined = plot3d_eval_fn((cx + (a->x + b->x) / 2.) / 2.,
                                    (cy + (a->y + b->y) / 2.) / 2., ctx, &z);
        }
        if (!joined) {
            ClipPt tri[6];
            for (int k = 0; k < 6; k++) tri[k] = out[(v + 5 + k) % 6];
            for (int k = 0; k < 6; k++) out[k] = tri[k];
            *second = 3;
            return 3;
        }
    }
    return count;
}

/* Retain just the clipped cells, in grid order, for the mesh and outline.
 * Both use the polygon already emitted, without evaluating f again. */
typedef struct { long i, j; int count; ClipPt vertices[6]; } PartialCell;
typedef struct { PartialCell* cells; size_t count, cap; } Cuts;

static bool remember_cut(Cuts* cuts, long i, long j, int count, const ClipPt* points) {
    if (cuts->count == cuts->cap) {
        size_t bytes;
        if (cuts->cap > INT64_MAX/2) return false;
        size_t cap = cuts->cap ? cuts->cap * 2 : 16;
        if (!mth_alloc_ok((int64_t)cap, sizeof(PartialCell), &bytes)) return false;
        PartialCell* cells = realloc(cuts->cells, bytes);
        if (!cells) return false;
        cuts->cells = cells;
        cuts->cap = cap;
    }
    PartialCell* c = &cuts->cells[cuts->count++];
    c->i = i; c->j = j; c->count = count;
    for (int k = 0; k < count; k++) c->vertices[k] = points[k];
    return true;
}

/* Intersect a mesh plane with a partial cell, in increasing parameter
 * order. An interpolated mesh line need not pass through a grid vertex. */
static bool mesh_cut(const void* data, int dir, long row, long col, double p,
                     GfxGridPt* first, GfxGridPt* last) {
    const Cuts* cuts = data;
    long i = dir ? col : row, j = dir ? row : col;
    size_t lo = 0, hi = cuts->count;
    while (lo < hi) {
        size_t m = lo + (hi - lo)/2;
        const PartialCell* c = &cuts->cells[m];
        if (c->i < i || (c->i == i && c->j < j)) lo = m + 1;
        else hi = m;
    }
    /* A split saddle cell holds two triangles, stored consecutively. The
     * callback returns one segment, so a mesh line crossing both draws
     * neither there rather than one segment bridging the gap. */
    bool found = false;
    for (; lo < cuts->count && cuts->cells[lo].i == i && cuts->cells[lo].j == j; lo++) {
        const PartialCell* c = &cuts->cells[lo];
        double low = INFINITY, high = -INFINITY;
        GfxGridPt f = {0}, l = {0};
        for (int k = 0; k < c->count; k++) {
            const ClipPt* a = &c->vertices[k];
            const ClipPt* b = &c->vertices[(k + 1) % c->count];
            double u = dir ? a->y : a->x, v = dir ? b->y : b->x;
            if (p < fmin(u,v) || p > fmax(u,v)) continue;
            double t = u == v ? 0. : (p-u)/(v-u);
            GfxGridPt q = { a->x + t*(b->x-a->x), a->y + t*(b->y-a->y),
                            a->z + t*(b->z-a->z), true };
            double s = dir ? q.x : q.y;
            if (s < low)  { low = s; f = q; }
            if (s > high) { high = s; l = q; }
        }
        if (!(high > low)) continue;
        if (found) return false;
        found = true;
        *first = f;
        *last = l;
    }
    return found;
}

/* Compute the z-range [*zlo, *zhi] of all valid grid points using the same
 * robust range as the adaptive sampler's flatness test. Returns false when
 * the grid has no valid points (empty zrange, zlo > zhi). */
static bool grid_zrange(const GridPt* grid, long n, double* zlo, double* zhi) {
    size_t total = (size_t)n * (size_t)n;
    double* zs = malloc(sizeof(double) * total);
    size_t zc = 0;
    for (size_t k = 0; k < total; k++) {
        if (grid[k].valid) zs[zc++] = grid[k].z;
    }
    plot_robust_yrange(zs, zc, zlo, zhi);
    free(zs);
    return *zlo < *zhi;
}

/* The automatic vertical range of a surface with a pole. Plot trims a curve's
 * band where it runs away into a singularity (plot_band_trim); the surface
 * analogue is a grid spike that runs away. A candidate is a value outside the
 * robust band (plot_robust_yrange: median +- 4 MADs) that is a local extreme
 * along x or along y (ties allowed, for a pole midway between two samples)
 * and differs by more than the band's width from at least one neighbour
 * there (a neighbour outside the domain counts as differing).
 * That is the sample nearest a singular curve, as x^2 + y^2 == 1 is for
 * x^2/(1 - x^2 - y^2): 9604 on the 25-point grid, with the surface around it
 * within a few units. A steep surface that only rises (E^(3 x)) has no
 * extreme inside the grid, so its full extent is kept.
 *
 * A narrow genuine peak (E^(-100 (x^2 + y^2)) on {-2, 2}^2) is a candidate
 * too, so a candidate must also run away: grid_runaway walks from it along
 * each axis and diagonal, up to the neighbouring samples, for a value 100
 * times larger than every value around it (or not finite). A peak is bounded and fails;
 * a pole passes within a few evaluations. Only the PR3_PROBES most extreme
 * candidates of each side are probed.
 *
 * On a side that runs away, the band reaches the farthest value within one
 * band width beyond the robust band, so the surface next to the pole is shown
 * and its spike is not -- and then the farthest value of the smooth surface
 * away from the spikes (band_extend_smooth), so growth elsewhere on the grid
 * is not cut with them. Returns true when it trimmed.
 *
 * The routine (plot3d_height_band, declared in plot3d.h) reads a plain height
 * grid and calls back for the off-grid probes, so every surface plotter with
 * an automatic vertical range shares it: Plot3D (grid_band_trim below) and
 * ComplexPlot3D (the modulus |f| over the z-plane, complexplot.c). */
typedef struct { double lo, hi; bool clipped, any; } Plot3DBand;

#define PR3_PROBES 8

static bool grid_runaway(Plot3DHeightFn fn, void* ud, double px, double py, double pz,
                         double hx, double hy, double target) {
    /* Along the axes for a singular curve, and along the diagonals for a
     * singular point between samples (the origin of 1/(x^2 + y^2)). */
    static const int dirs[8][2] = { {1, 0}, {-1, 0}, {0, 1}, {0, -1},
                                    {1, 1}, {-1, -1}, {1, -1}, {-1, 1} };
    for (int d = 0; d < 8; d++) {
        double dx = dirs[d][0] * hx, dy = dirs[d][1] * hy;
        /* Coarse scan of the segment to the neighbour, then refine around
         * its largest |f| by shrinking the bracket. */
        double best_t = 0.0, best = fabs(pz);
        for (int k = 1; k <= 9; k++) {
            double t = k / 10.0, z;
            if (!fn(ud, px + t * dx, py + t * dy, &z)) {
                if (eval_unwind_pending()) return false;
                continue;
            }
            if (!isfinite(z) || fabs(z) > target) return true;
            if (fabs(z) > best) { best = fabs(z); best_t = t; }
        }
        double w = 0.1;
        /* best_t may stay 0: the sample nearest a pole is usually within a
         * hundredth of a cell of it, closer than the coarse scan looks. */
        for (int it = 0; it < 40; it++) {
            w *= 0.5;
            for (int side = -1; side <= 1; side += 2) {
                double t = best_t + side * w, z;
                if (t <= 0.0 || t >= 1.0) continue;
                if (!fn(ud, px + t * dx, py + t * dy, &z)) {
                    if (eval_unwind_pending()) return false;
                    continue;
                }
                if (!isfinite(z) || fabs(z) > target) return true;
                if (fabs(z) > best) { best = fabs(z); best_t = t; }
            }
        }
    }
    return false;
}

/* The sample coordinate of index i of n on [lo, hi], exactly as build_grid
 * places it (the last one snapped onto hi). */
static double grid_coord(double lo, double hi, long i, long n) {
    return i == n - 1 ? hi : lo + (hi - lo) * (double)i / (double)(n - 1);
}

/* The magnitude a probe from sample k must exceed to run away: 100 times its
 * own and its eight neighbours' (and at least the band width), as above. */
static double runaway_target(const double* z, const unsigned char* valid, long nx, long ny,
                             size_t k, double span) {
    long ci = (long)(k / (size_t)ny), cj = (long)(k % (size_t)ny);
    double local = fmax(fabs(z[k]), span);
    for (long di = -1; di <= 1; di++)
        for (long dj = -1; dj <= 1; dj++) {
            long ii = ci + di, jj = cj + dj;
            if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
            size_t kq = (size_t)ii * (size_t)ny + (size_t)jj;
            if (valid[kq] && fabs(z[kq]) > local) local = fabs(z[kq]);
        }
    return 100.0 * local;
}

typedef struct { double v; size_t k; } BandTerminal;

static int cmp_terminal_desc(const void* pa, const void* pb) {
    double a = ((const BandTerminal*)pa)->v, b = ((const BandTerminal*)pb)->v;
    return (a < b) - (a > b);
}

#define PR3_BASIN_PROBES 32

/* Whether the grid resolves the extreme k (side s) as a smooth one. Along
 * every line through k, the rise into k (d1, from the next sample) is
 * compared with the rise before it (d2, from the one after): a smooth
 * extreme, or smooth growth reaching the edge of the domain, rises no faster
 * than the grid already saw (d1 ~ d2, or less at a rounded top), while the
 * sample nearest a pole climbs at least three times as fast (1/r sampled at
 * e from the pole: d1/d2 = (e + 2h)/e, and e <= h/sqrt(2)). A rise smaller
 * than a quarter of the band width is noise, not a spike. */
static bool extreme_resolved(const double* z, const unsigned char* valid, long nx, long ny,
                             size_t k, int s, double span) {
    long ci = (long)(k / (size_t)ny), cj = (long)(k % (size_t)ny);
    for (long di = -1; di <= 1; di++)
        for (long dj = -1; dj <= 1; dj++) {
            if (di == 0 && dj == 0) continue;
            long i1 = ci - di, j1 = cj - dj, i2 = ci - 2 * di, j2 = cj - 2 * dj;
            if (i2 < 0 || j2 < 0 || i2 >= nx || j2 >= ny) continue;
            size_t k1 = (size_t)i1 * (size_t)ny + (size_t)j1;
            size_t k2 = (size_t)i2 * (size_t)ny + (size_t)j2;
            if (!valid[k1] || !valid[k2]) continue;
            double d1 = s * (z[k] - z[k1]), d2 = s * (z[k1] - z[k2]);
            if (d1 > 0.25 * span && d1 > 3.0 * fmax(d2, 0.0)) return false;
        }
    return true;
}

/* A trimmed side keeps the smooth part of the surface beyond the band. Once
 * one spike runs away, the band alone (robust band + one width) would also cut
 * every smooth value past it -- Gamma[z]'s rise to 6 at Re z = 4, beside its
 * poles. So each sample is followed uphill (downhill for the low side, s = -1)
 * along its steepest 8-neighbour to the extreme it climbs to; an extreme
 * beyond the band is a spike when it borders an undefined sample (a pole on a
 * grid point, an overflow), is not resolved by the grid (extreme_resolved: the
 * sample nearest a pole), runs away (grid_runaway), or is past the probe
 * budget, and smooth otherwise. The edge reaches the farthest value whose
 * climb ends at a smooth extreme: the surface is clipped only around its
 * spikes. Returns the new edge (`edge` unchanged when nothing smooth lies
 * beyond it). */
static double band_extend_smooth(const double* z, const unsigned char* valid, long nx, long ny,
                                 double xmin, double xmax, double ymin, double ymax,
                                 Plot3DHeightFn fn, void* ud,
                                 double bound, double span, int s, double edge) {
    size_t total = (size_t)nx * (size_t)ny;
    size_t* next = malloc(sizeof(size_t) * total);
    unsigned char* st = calloc(total, 1);    /* per extreme: 1 smooth, 2 spike */
    BandTerminal* ext = malloc(sizeof(BandTerminal) * total);
    if (!next || !st || !ext) { free(next); free(st); free(ext); return edge; }
    /* The steepest strictly higher (s z) valid 8-neighbour, or k itself. */
    for (long i = 0; i < nx; i++)
        for (long j = 0; j < ny; j++) {
            size_t k = (size_t)i * (size_t)ny + (size_t)j;
            next[k] = k;
            if (!valid[k]) continue;
            double best = s * z[k];
            for (long di = -1; di <= 1; di++)
                for (long dj = -1; dj <= 1; dj++) {
                    long ii = i + di, jj = j + dj;
                    if ((di == 0 && dj == 0) || ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
                    size_t q = (size_t)ii * (size_t)ny + (size_t)jj;
                    if (valid[q] && s * z[q] > best) { best = s * z[q]; next[k] = q; }
                }
        }
    /* Resolve each chain to its extreme (strictly increasing, so it ends),
     * compressing the path behind it. */
    for (size_t k = 0; k < total; k++) {
        if (!valid[k]) continue;
        size_t t = k;
        while (next[t] != t) t = next[t];
        for (size_t u = k; next[u] != u; ) { size_t w = next[u]; next[u] = t; u = w; }
    }
    /* The extremes beyond both the band and the current edge, most extreme
     * first: only their basins can move the edge. */
    size_t ne = 0;
    for (size_t k = 0; k < total; k++)
        if (valid[k] && next[k] == k && s * z[k] > s * bound && s * z[k] > s * edge)
            ext[ne].v = s * z[k], ext[ne++].k = k;
    qsort(ext, ne, sizeof(BandTerminal), cmp_terminal_desc);
    int probes = 0;
    double hx = (xmax - xmin) / (double)(nx - 1), hy = (ymax - ymin) / (double)(ny - 1);
    for (size_t e = 0; e < ne; e++) {
        size_t k = ext[e].k;
        long ci = (long)(k / (size_t)ny), cj = (long)(k % (size_t)ny);
        bool undefined_nb = false;
        for (long di = -1; di <= 1 && !undefined_nb; di++)
            for (long dj = -1; dj <= 1; dj++) {
                long ii = ci + di, jj = cj + dj;
                if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
                if (!valid[(size_t)ii * (size_t)ny + (size_t)jj]) { undefined_nb = true; break; }
            }
        if (undefined_nb || probes >= PR3_BASIN_PROBES
            || !extreme_resolved(z, valid, nx, ny, k, s, span)) { st[k] = 2; continue; }
        probes++;
        bool run = grid_runaway(fn, ud, grid_coord(xmin, xmax, ci, nx), grid_coord(ymin, ymax, cj, ny),
                                z[k], hx, hy, runaway_target(z, valid, nx, ny, k, span));
        if (eval_unwind_pending()) { free(next); free(st); free(ext); return edge; }
        st[k] = run ? 2 : 1;
    }
    for (size_t k = 0; k < total; k++)
        if (valid[k] && st[next[k]] == 1 && s * z[k] > s * edge) edge = z[k];
    free(next);
    free(st);
    free(ext);
    return edge;
}

bool plot3d_height_band(const double* z, const unsigned char* valid, long nx, long ny,
                        double xmin, double xmax, double ymin, double ymax,
                        Plot3DHeightFn fn, void* ud, double* out_lo, double* out_hi) {
    double lo = INFINITY, hi = -INFINITY;
    size_t total = (size_t)nx * (size_t)ny;
    size_t nvalid = 0;
    for (size_t k = 0; k < total; k++) {
        if (!valid[k]) continue;
        nvalid++;
        if (z[k] < lo) lo = z[k];
        if (z[k] > hi) hi = z[k];
    }
    *out_lo = lo;
    *out_hi = hi;
    if (!(lo < hi) || nx < 4 || ny < 4) return false;
    /* The robust band of the valid samples (grid_zrange's). */
    double a, b;
    {
        double* zs = malloc(sizeof(double) * nvalid);
        if (!zs) return false;
        size_t zc = 0;
        for (size_t k = 0; k < total; k++) if (valid[k]) zs[zc++] = z[k];
        plot_robust_yrange(zs, zc, &a, &b);
        free(zs);
        if (!(a < b)) return false;
    }
    double span = b - a;
    if (!(span > 0)) return false;
    double hx = (xmax - xmin) / (double)(nx - 1), hy = (ymax - ymin) / (double)(ny - 1);
    /* The candidates of each side (grid indices), most extreme first; at most
     * PR3_PROBES of them are probed. */
    size_t cand_hi[PR3_PROBES], cand_lo[PR3_PROBES];
    int nhi_c = 0, nlo_c = 0;
    for (long i = 0; i < nx; i++) {
        for (long j = 0; j < ny; j++) {
            size_t kp = (size_t)i * (size_t)ny + (size_t)j;
            double pz = z[kp];
            if (!valid[kp] || (pz >= a && pz <= b)) continue;
            bool high = pz > b;
            bool cand = false;
            for (int axis = 0; axis < 2 && !cand; axis++) {
                long i0 = axis ? i : i - 1, j0 = axis ? j - 1 : j;
                long i1 = axis ? i : i + 1, j1 = axis ? j + 1 : j;
                if (i0 < 0 || j0 < 0 || i1 >= nx || j1 >= ny) continue;
                size_t kq = (size_t)i0 * (size_t)ny + (size_t)j0;
                size_t kr = (size_t)i1 * (size_t)ny + (size_t)j1;
                if (!valid[kq] && !valid[kr]) continue;
                /* An extreme (ties allowed: a pole midway between two
                 * samples gives two equal spikes) with a jump of more than
                 * the band width to at least one side. */
                bool ok = true, jump = false;
                size_t nb[2] = { kq, kr };
                for (int k = 0; k < 2 && ok; k++) {
                    if (!valid[nb[k]]) { jump = true; continue; }
                    double dz = high ? pz - z[nb[k]] : z[nb[k]] - pz;
                    if (dz < 0) ok = false;
                    else if (dz > span) jump = true;
                }
                cand = ok && jump;
            }
            if (!cand) continue;
            size_t* list = high ? cand_hi : cand_lo;
            int* cnt = high ? &nhi_c : &nlo_c;
            /* Insert by extremeness, keeping the PR3_PROBES most extreme. */
            int at = *cnt;
            while (at > 0 && (high ? pz > z[list[at - 1]] : pz < z[list[at - 1]])) at--;
            if (at >= PR3_PROBES) continue;
            int last = *cnt < PR3_PROBES ? *cnt : PR3_PROBES - 1;
            for (int m = last; m > at; m--) list[m] = list[m - 1];
            list[at] = kp;
            if (*cnt < PR3_PROBES) (*cnt)++;
        }
    }
    /* A runaway exceeds 100 times every value around the candidate (its own
     * and its eight neighbours'): a pole does within a few evaluations of its
     * nearest samples, a bounded peak, whose values between samples stay
     * near theirs, does not. Local, not global: growth elsewhere on the grid
     * (Gamma[x + y] at x + y = 20) must not hide a pole. */
    bool trim_lo = false, trim_hi = false;
    for (int side = 0; side < 2; side++) {
        const size_t* list = side ? cand_lo : cand_hi;
        int cnt = side ? nlo_c : nhi_c;
        bool* trim = side ? &trim_lo : &trim_hi;
        for (int m = 0; m < cnt && !*trim; m++) {
            long ci = (long)(list[m] / (size_t)ny), cj = (long)(list[m] % (size_t)ny);
            *trim = grid_runaway(fn, ud, grid_coord(xmin, xmax, ci, nx), grid_coord(ymin, ymax, cj, ny),
                                 z[list[m]], hx, hy, runaway_target(z, valid, nx, ny, list[m], span));
            if (eval_unwind_pending()) return false;
        }
    }
    if (!trim_lo && !trim_hi) return false;
    double nlo = trim_lo ? a : lo, nhi = trim_hi ? b : hi;
    for (size_t k = 0; k < total; k++) {
        if (!valid[k]) continue;
        double v = z[k];
        if (trim_lo && v < nlo && v >= a - span) nlo = v;
        if (trim_hi && v > nhi && v <= b + span) nhi = v;
    }
    /* ... and keeps the smooth surface beyond that, clipping only around
     * the spikes (band_extend_smooth). */
    if (trim_hi)
        nhi = band_extend_smooth(z, valid, nx, ny, xmin, xmax, ymin, ymax, fn, ud, b, span, 1, nhi);
    if (trim_lo && !eval_unwind_pending())
        nlo = band_extend_smooth(z, valid, nx, ny, xmin, xmax, ymin, ymax, fn, ud, a, span, -1, nlo);
    if (eval_unwind_pending()) return false;
    *out_lo = nlo;
    *out_hi = nhi;
    return true;
}

/* plot3d_height_band's evaluator for Plot3D: f and the RegionFunction. */
static bool plot3d_height_fn(void* ud, double x, double y, double* z) {
    return plot3d_eval_fn(x, y, (Plot3DEvalCtx*)ud, z);
}

/* Plot3D's grid through plot3d_height_band: the n x n grid is x-major
 * (grid[i * n + j] at x_i, y_j), the layout plot3d_height_band reads. */
static bool grid_band_trim(Plot3DEvalCtx* ctx, const GridPt* grid, long n,
                           double xmin, double xmax, double ymin, double ymax,
                           double* out_lo, double* out_hi) {
    size_t total = (size_t)n * (size_t)n;
    double* z = malloc(sizeof(double) * (total ? total : 1));
    unsigned char* valid = malloc(total ? total : 1);
    if (!z || !valid) {
        free(z); free(valid);
        *out_lo = INFINITY; *out_hi = -INFINITY;
        return false;
    }
    for (size_t k = 0; k < total; k++) { z[k] = grid[k].z; valid[k] = grid[k].valid; }
    bool r = plot3d_height_band(z, valid, n, n, xmin, xmax, ymin, ymax,
                                plot3d_height_fn, ctx, out_lo, out_hi);
    free(z);
    free(valid);
    return r;
}

/* Whether the grid edge a-b crosses a pole: the values change sign with a jump
 * wider than the displayed band, and bisecting toward the sign change makes
 * |f| grow, where a steep but continuous surface falls toward its zero. Such
 * an edge is not drawn (grid_pole_cells), the 2-D counterpart of Plot breaking
 * a curve at a pole; without it the quad across x^2 + y^2 == 1 in
 * x^2/(1 - x^2 - y^2) stands as a wall from the top of the box to the bottom. */
static bool grid_pole_edge(Plot3DEvalCtx* ctx, const GridPt* a, const GridPt* b, double width) {
    if (!a->valid || !b->valid) return false;
    if ((a->z > 0) == (b->z > 0) || !(fabs(a->z - b->z) > width)) return false;
    double ta = 0.0, tb = 1.0, za = a->z, zb = b->z;
    double start = fmax(fabs(a->z), fabs(b->z));
    for (int it = 0; it < 12; it++) {
        double t = 0.5 * (ta + tb), z;
        if (!plot3d_eval_fn(a->x + t * (b->x - a->x), a->y + t * (b->y - a->y), ctx, &z))
            return !eval_unwind_pending();          /* undefined inside: a break */
        if (!isfinite(z)) return true;
        if ((z > 0) == (za > 0)) { ta = t; za = z; } else { tb = t; zb = z; }
    }
    return fmax(fabs(za), fabs(zb)) > start;
}

/* Flags the cells with an edge across a pole: cell (i, j) at i * (n - 1) + j.
 * NULL when there are none (or no memory, which only leaves the walls). */
static unsigned char* grid_pole_cells(Plot3DEvalCtx* ctx, const GridPt* grid, long n, double width) {
    unsigned char* cells = NULL;
    for (long i = 0; i < n; i++) {
        for (long j = 0; j < n; j++) {
            const GridPt* p = &grid[i * n + j];
            for (int axis = 0; axis < 2; axis++) {
                long ii = axis ? i : i + 1, jj = axis ? j + 1 : j;
                if (ii >= n || jj >= n) continue;
                if (!grid_pole_edge(ctx, p, &grid[ii * n + jj], width)) continue;
                if (eval_unwind_pending()) { free(cells); return NULL; }
                if (!cells && !(cells = calloc((size_t)(n - 1) * (size_t)(n - 1), 1))) return NULL;
                /* The cells on either side of the edge. */
                long ci[2], cj[2];
                if (axis) { ci[0] = i - 1; ci[1] = i; cj[0] = cj[1] = j; }
                else      { cj[0] = j - 1; cj[1] = j; ci[0] = ci[1] = i; }
                for (int k = 0; k < 2; k++)
                    if (ci[k] >= 0 && cj[k] >= 0 && ci[k] < n - 1 && cj[k] < n - 1)
                        cells[ci[k] * (n - 1) + cj[k]] = 1;
            }
        }
    }
    return cells;
}

/* Consecutive plain colours replace each other. Other directives (in
 * particular Opacity) can survive a colour change and need a list scope. */
static bool plain_color(const Expr* s) {
    if (!s || s->type != EXPR_FUNCTION) return false;
    size_t n = s->data.function.arg_count;
    return (head_is(s, SYM_RGBColor) && n == 3)
        || (head_is(s, SYM_GrayLevel) && n == 1)
        || (head_is(s, SYM_Hue) && (n == 1 || n == 3))
        || (head_is(s, SYM_CMYKColor) && (n == 3 || n == 4));
}

/* Sample every body over the grid and assemble the primitive
 * List[...] that becomes Graphics3D[...]'s first argument.
 *
 * Features implemented here:
 *   - Per-surface PlotStyle from single_color (List or direct color)
 *   - ColorFunction using full 3D (x, y, z) coordinates and z-range via
 *     eval_color_function3
 *   - Interior-only mesh lines: draw the perimeter separately in wire form,
 *     giving a smooth silhouette instead of the jagged sawtooth that appears
 *     when all four cell edges are drawn unconditionally
 *   - BoundaryStyle along the clipped rim, retaining ExclusionStyle for
 *     RegionFunction when no explicit boundary style is supplied */
static Expr* build_surface_primitives(Expr** bodies, size_t nfun, Expr* varx, Expr* vary,
                                       double xmin, double xmax, double ymin, double ymax,
                                       const Plot3DSampleOpts* sopts, Expr* single_color,
                                       Expr* style, Plot3DBand* band) {
    if (nfun == 0 || !(xmin < xmax) || !(ymin < ymax)) return NULL;

    IterShadow old_ownx = iter_spec_shadow(varx);
    IterShadow old_owny = iter_spec_shadow(vary);

    Expr** prims = NULL;
    size_t cap = 0, prim_count = 0;
    bool any = false;
    bool multi = (nfun > 1);

    /* Default single-surface colouring: a Viridis height gradient, keyed to z
     * (eval_color_function3's string-ramp path normalises z to [0,1]).  Multi-
     * surface plots keep the per-surface palette so the surfaces stay visually
     * distinct; an explicit ColorFunction takes precedence for filled faces. An explicit PlotStyle
     * (single_color != NULL) also suppresses the default gradient so the
     * surface renders in that solid colour — matching Mathematica, where
     * PlotStyle overrides Plot3D's automatic colouring. */
    /* None omits just the faces. Still classify and clip the grid so
     * the mesh and the outline end at the same points as on a filled plot. */
    bool wire = single_color && single_color->type == EXPR_SYMBOL &&
                single_color->data.symbol.name == SYM_None;
    Expr* eff_cf = wire ? NULL : sopts->color_function;
    Expr* eff_cf_owned = NULL;
    if (!eff_cf && !multi && !single_color) {
        eff_cf_owned = expr_new_string("Viridis");
        eff_cf = eff_cf_owned;
    }

#define PUSH(e) do { \
        if (prim_count == cap) { cap = cap ? cap * 2 : 256; prims = realloc(prims, sizeof(Expr*) * cap); } \
        prims[prim_count++] = (e); \
    } while (0)

    for (size_t fi = 0; fi < nfun; fi++) {
        const Expr* vars2[2] = { varx, vary };
        AutoCompiled* ac = autocompile_new(bodies[fi], vars2, 2);
        Plot3DEvalCtx ctx = { .varx = varx, .vary = vary, .body = bodies[fi],
                              .region_function = sopts->region_function, .ac = ac };
        long n;
        GridPt* grid = sample_surface(&ctx, xmin, xmax, ymin, ymax, sopts->plot_points, sopts->max_recursion,
                                       sopts->zclip_lo, sopts->zclip_hi, &n);
        Cuts cuts = {0};
        bool collapsed = false;
        unsigned char* pole_cells = NULL;  /* grid_pole_cells, when trimmed */
        double rim_lo = 0.0, rim_hi = -1.0;  /* the trimmed band, when trimmed */
        /* Edge cuts of the column of y-edges at x index i (left) and i+1
         * (right), indexed by j; swapped as i advances. */
        EdgeCut* edge_rows = NULL;
        if (!grid || eval_unwind_pending()) goto stop_surface;
        if (band) {
            double blo, bhi;
            if (grid_band_trim(&ctx, grid, n, xmin, xmax, ymin, ymax, &blo, &bhi)) {
                band->clipped = true;
                pole_cells = grid_pole_cells(&ctx, grid, n, bhi - blo);
                rim_lo = blo;
                rim_hi = bhi;
            }
            if (eval_unwind_pending()) goto stop_surface;
            if (blo <= bhi) {
                if (!band->any || blo < band->lo) band->lo = blo;
                if (!band->any || bhi > band->hi) band->hi = bhi;
                band->any = true;
            }
        }
        edge_rows = calloc(2 * (size_t)n, sizeof(EdgeCut));
        if (!edge_rows) goto out_of_memory;
        EdgeCut* left_edges = edge_rows;
        EdgeCut* right_edges = edge_rows + n;

        /* Per-surface color directive from PlotStyle (or palette fallback for
         * multi-surface plots). Each surface of several is closed into its
         * own List scope below, so its style (and ExclusionStyle) cannot
         * carry over to the next surface. */
        size_t surface_start = prim_count;
        bool styled = !wire && (multi || single_color);
        if (styled) PUSH(plot3d_style(single_color, fi, nfun));

        /* Compute z-range once per surface for ColorFunction3 scaling. */
        double zlo = 0.0, zhi = 1.0;
        if (eff_cf) grid_zrange(grid, n, &zlo, &zhi);

        /* ---- Fill polygons ---- */
        for (long i = 0; i + 1 < n; i++) {
            if (i > 0) {
                EdgeCut* t = left_edges; left_edges = right_edges; right_edges = t;
                memset(right_edges, 0, sizeof(EdgeCut) * (size_t)n);
            }
            EdgeCut below = {0};   /* x-edge under cell (i, j): the top of (i, j-1) */
            for (long j = 0; j + 1 < n; j++) {
                GridPt* p00 = &grid[i * n + j],     *p10 = &grid[(i + 1) * n + j];
                GridPt* p01 = &grid[i * n + j + 1], *p11 = &grid[(i + 1) * n + j + 1];
                EdgeCut above = {0};

                if (pole_cells && pole_cells[i * (n - 1) + j]) {
                    /* Across a pole: left out, as Plot breaks a curve. */
                } else if (p00->valid && p10->valid && p01->valid && p11->valid) {
                    /* Fast path: fully inside the region. */
                    p00->cell = CELL_FULL;
                    any = true;
                    if (wire) { below = above; continue; }
                    if (eff_cf) {
                        double cx = (p00->x + p10->x + p01->x + p11->x) / 4.0;
                        double cy = (p00->y + p10->y + p01->y + p11->y) / 4.0;
                        double cz = (p00->z + p10->z + p01->z + p11->z) / 4.0;
                        PUSH(eval_color_function3(eff_cf,
                                                  cx, cy, cz,
                                                  xmin, xmax, ymin, ymax, zlo, zhi,
                                                  sopts->color_function_scaling));
                    }
                    /* A cell leaving the trimmed band climbs toward a pole:
                     * one quad would be a sliver from its low corners to the
                     * runaway one, so the rim where the surface leaves the
                     * box is drawn from RIM_SUB x RIM_SUB sub-cells of real
                     * values instead. */
                    if (rim_lo < rim_hi
                        && (fmax(fmax(p00->z, p10->z), fmax(p01->z, p11->z)) > rim_hi
                            || fmin(fmin(p00->z, p10->z), fmin(p01->z, p11->z)) < rim_lo)) {
                        enum { RIM_SUB = 4 };
                        double zz[RIM_SUB + 1][RIM_SUB + 1];
                        bool ok[RIM_SUB + 1][RIM_SUB + 1];
                        double x0 = p00->x, x1 = p10->x, y0 = p00->y, y1 = p01->y;
                        for (int a = 0; a <= RIM_SUB; a++)
                            for (int b = 0; b <= RIM_SUB; b++) {
                                double xx = x0 + (x1 - x0) * a / RIM_SUB, yy = y0 + (y1 - y0) * b / RIM_SUB;
                                if (a % RIM_SUB == 0 && b % RIM_SUB == 0) {
                                    const GridPt* c = a ? (b ? p11 : p10) : (b ? p01 : p00);
                                    zz[a][b] = c->z; ok[a][b] = true;
                                } else {
                                    ok[a][b] = plot3d_eval_fn(xx, yy, &ctx, &zz[a][b]) && isfinite(zz[a][b]);
                                }
                            }
                        if (eval_unwind_pending()) goto stop_surface;
                        /* Values past the band are clipped from view anyway;
                         * held just beyond it, the linear faces cross the
                         * band's edge near where the surface does, not at the
                         * low corners of a quad whose other corner is 9604. */
                        double over = 0.05 * (rim_hi - rim_lo);
                        for (int a = 0; a <= RIM_SUB; a++)
                            for (int b = 0; b <= RIM_SUB; b++) {
                                if (zz[a][b] > rim_hi + over) zz[a][b] = rim_hi + over;
                                if (zz[a][b] < rim_lo - over) zz[a][b] = rim_lo - over;
                            }
                        for (int a = 0; a < RIM_SUB; a++)
                            for (int b = 0; b < RIM_SUB; b++) {
                                if (!ok[a][b] || !ok[a+1][b] || !ok[a][b+1] || !ok[a+1][b+1]) continue;
                                double xa = x0 + (x1 - x0) * a / RIM_SUB, xb = x0 + (x1 - x0) * (a + 1) / RIM_SUB;
                                double ya = y0 + (y1 - y0) * b / RIM_SUB, yb = y0 + (y1 - y0) * (b + 1) / RIM_SUB;
                                if (eff_cf)
                                    PUSH(eval_color_function3(eff_cf, (xa + xb) / 2, (ya + yb) / 2,
                                                              (zz[a][b] + zz[a+1][b] + zz[a][b+1] + zz[a+1][b+1]) / 4,
                                                              xmin, xmax, ymin, ymax, zlo, zhi,
                                                              sopts->color_function_scaling));
                                Expr* sv[4] = { gfx_point3(xa, ya, zz[a][b]), gfx_point3(xb, ya, zz[a+1][b]),
                                                gfx_point3(xb, yb, zz[a+1][b+1]), gfx_point3(xa, yb, zz[a][b+1]) };
                                Expr* sl = expr_new_function(expr_new_symbol(SYM_List), sv, 4);
                                Expr* sa[1] = { sl };
                                PUSH(expr_new_function(expr_new_symbol(SYM_Polygon), sa, 1));
                            }
                        below = above;
                        continue;
                    }
                    Expr* verts[4] = { gfx_point3(p00->x, p00->y, p00->z),
                                       gfx_point3(p10->x, p10->y, p10->z),
                                       gfx_point3(p11->x, p11->y, p11->z),
                                       gfx_point3(p01->x, p01->y, p01->z) };
                    Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), verts, 4);
                    Expr* poly_args[1] = { vlist };
                    PUSH(expr_new_function(expr_new_symbol(SYM_Polygon), poly_args, 1));

                } else if (p00->valid || p10->valid || p01->valid || p11->valid) {
                    ClipPt clipped[6];
                    EdgeCut* edges[4] = { &left_edges[j], &below, &right_edges[j], &above };
                    int second;
                    int nc = clip_quad(&ctx, p00, p10, p11, p01, edges, clipped, &second);
                    /* Three retained corners can be just two axes of a
                     * forbidden quadrant (Sqrt[x y]). Probe inside only
                     * when both cuts have collapsed onto those corners. */
                    if (nc == 3 && p00->valid + p10->valid + p11->valid + p01->valid == 3) {
                        double x = 0., y = 0., z;
                        for (int k = 0; k < 3; k++) {
                            x += clipped[k].x / 3.;
                            y += clipped[k].y / 3.;
                        }
                        if (!plot3d_eval_fn(x, y, &ctx, &z)) nc = 2;
                    }
                    if (eval_unwind_pending()) goto stop_surface;
                    if (nc == 2) {
                        p00->cell = CELL_COLLAPSED;
                        collapsed = true;
                    }
                    /* One polygon, or the two triangles of a split saddle. */
                    for (int part = 0; nc >= 3 && part < (second ? 2 : 1); part++) {
                        const ClipPt* poly = clipped + (part ? nc : 0);
                        int m = part ? second : nc;
                        if (!remember_cut(&cuts, i, j, m, poly)) goto out_of_memory;
                        p00->cell = CELL_PARTIAL;
                        any = true;
                        if (wire) continue;
                        if (eff_cf) {
                            double cx = 0.0, cy = 0.0, cz = 0.0;
                            for (int k = 0; k < m; k++) {
                                cx += poly[k].x;
                                cy += poly[k].y;
                                cz += poly[k].z;
                            }
                            cx /= m; cy /= m; cz /= m;
                            PUSH(eval_color_function3(eff_cf,
                                                      cx, cy, cz,
                                                      xmin, xmax, ymin, ymax, zlo, zhi,
                                                      sopts->color_function_scaling));
                        }
                        Expr* verts[6];
                        for (int k = 0; k < m; k++)
                            verts[k] = gfx_point3(poly[k].x, poly[k].y, poly[k].z);
                        Expr* vlist = expr_new_function(expr_new_symbol(SYM_List),
                                                         verts, (size_t)m);
                        Expr* poly_args[1] = { vlist };
                        PUSH(expr_new_function(expr_new_symbol(SYM_Polygon), poly_args, 1));
                    }
                }
                below = above;
            }
        }
        free(edge_rows);
        edge_rows = NULL;

        autocompiled_free(ac);

        size_t mesh_start = prim_count;
        /* Interpolate complete rows as before. At a cut, intersect the
         * mesh plane with the same partial polygon used for the fill. */
        if (gfx_mesh_any(&sopts->mesh)) {
            GfxGridPt* gg = malloc(sizeof(GfxGridPt) * (size_t)n * (size_t)n);
            for (long k = 0; k < n * n; k++)
                gg[k] = (GfxGridPt){ grid[k].x, grid[k].y, grid[k].z, grid[k].valid };
            /* A mesh line breaks at a pole too: the corners of a left-out
             * cell end the lines through it. */
            if (pole_cells)
                for (long i = 0; i + 1 < n; i++)
                    for (long j = 0; j + 1 < n; j++)
                        if (pole_cells[i * (n - 1) + j]) {
                            gg[i * n + j].valid = gg[(i + 1) * n + j].valid = false;
                            gg[i * n + j + 1].valid = gg[(i + 1) * n + j + 1].valid = false;
                        }
            Expr* ms = sopts->mesh_style ? evaluate(sopts->mesh_style) : NULL;
            size_t pcap = cap;
            gfx_mesh_grid_lines_clipped(&sopts->mesh, gg, n, n, xmin, xmax, ymin, ymax,
                                sopts->plot_points, sopts->plot_points, 3, ms,
                                &prims, &prim_count, &pcap, cuts.count ? mesh_cut : NULL, &cuts);
            cap = pcap;
            free(gg);
        }

        size_t rim_start = prim_count;
        /* Keep the existing RegionFunction perimeter and ExclusionStyle.
         * BoundaryStyle selects the outline of the cut itself. */
        bool hide = style && style->type == EXPR_SYMBOL && style->data.symbol.name == SYM_None;
        bool use_default = !style || (style->type == EXPR_SYMBOL &&
                                      style->data.symbol.name == SYM_Automatic);
        bool perimeter = wire || sopts->region_function;
        if (!hide && (perimeter || cuts.count || collapsed)) {
            bool started = false;
#define START_OUTLINE() do { \
    if (!started) { \
        if (!use_default) PUSH(expr_copy(style)); \
        else if (sopts->exclusion_style) PUSH(expr_copy(sopts->exclusion_style)); \
        else { \
            Expr* _a[1] = { expr_new_real(sopts->region_function ? 0.35 : 0.) }; \
            PUSH(expr_new_function(expr_new_symbol(SYM_GrayLevel), _a, 1)); \
        } \
        started = true; \
    } \
} while (0)
            /* A cut exactly on a grid line has no partial face. Emit it
             * once from the filled side, never for an isolated row. */
            if (perimeter || collapsed) {
                for (long i = 0; i + 1 < n; i++) {
                    for (long j = 0; j + 1 < n; j++) {
                        GridPt* a = &grid[i*n+j], *b = a+n, *c = b+1, *d = a+1;
                        if (a->cell != CELL_FULL && a->cell != CELL_PARTIAL) continue;
                        bool wall = perimeter && a->cell == CELL_FULL;
                        if (a->valid && b->valid && (j ? (a-1)->cell == CELL_COLLAPSED : wall)) {
                            START_OUTLINE(); PUSH(mesh_line(a, b));
                        }
                        if (d->valid && c->valid && (j+2 < n ? d->cell == CELL_COLLAPSED : wall)) {
                            START_OUTLINE(); PUSH(mesh_line(d, c));
                        }
                        if (a->valid && d->valid && (i ? (a-n)->cell == CELL_COLLAPSED : wall)) {
                            START_OUTLINE(); PUSH(mesh_line(a, d));
                        }
                        if (b->valid && c->valid && (i+2 < n ? b->cell == CELL_COLLAPSED : wall)) {
                            START_OUTLINE(); PUSH(mesh_line(b, c));
                        }
                    }
                }
            }
            for (size_t k = 0; k < cuts.count; k++) {
                const PartialCell* c = &cuts.cells[k];
                for (int j = 0; j < c->count; j++) {
                    const ClipPt* a = &c->vertices[j];
                    const ClipPt* b = &c->vertices[(j+1) % c->count];
                    /* Include the clipped part of a region's box wall.
                     * Walls of fully retained cells were handled above. */
                    bool wall = perimeter &&
                        ((a->x == b->x && (a->x == xmin || a->x == xmax)) ||
                         (a->y == b->y && (a->y == ymin || a->y == ymax)));
                    if ((a->is_crossing && b->is_crossing) || wall) {
                        START_OUTLINE();
                        GridPt ga = { a->x, a->y, a->z, true, true, CELL_EMPTY };
                        GridPt gb = { b->x, b->y, b->z, true, true, CELL_EMPTY };
                        PUSH(mesh_line(&ga, &gb));
                    }
                }
            }
#undef START_OUTLINE
        }
        free(cuts.cells);
        free(pole_cells);
        free(grid);

        /* Close the face, mesh and outline independently inside this body.
         * Keep the flat form when the only directives are plain colours. */
        if (mesh_start < prim_count &&
            ((styled && !plain_color(prims[surface_start])) ||
             (mesh_start < rim_start && !plain_color(prims[mesh_start])) ||
             (rim_start < prim_count && !plain_color(prims[rim_start])))) {
            size_t edge[] = { surface_start, mesh_start, rim_start, prim_count };
            prim_count = surface_start;
            for (size_t k = 0; k < 3; k++) {
                size_t nitems = edge[k + 1] - edge[k];
                if (!nitems) continue;
                Expr* group = expr_new_function(expr_new_symbol(SYM_List), prims + edge[k], nitems);
                PUSH(group);
            }
        }

        if (multi) {
            size_t m = prim_count - surface_start;
            if (!m || (styled && m == 1)) {
                /* nothing drawn: drop the lone style */
                for (size_t k = surface_start; k < prim_count; k++) expr_free(prims[k]);
                prim_count = surface_start;
            } else {
                Expr* scope = expr_new_function(expr_new_symbol(SYM_List), prims + surface_start, m);
                prim_count = surface_start;
                PUSH(scope);
            }
        }
        continue;

out_of_memory:
        {
            Expr* failure = mth_nomem_abort();
            eval_park_unwind(failure);
            expr_free(failure);
        }
stop_surface:
        /* Discard every surface, including any preceding complete ones.
         * Restore both iterator shadows on the ordinary exit path below. */
        autocompiled_free(ac);
        free(edge_rows);
        free(cuts.cells);
        free(pole_cells);
        free(grid);
        any = false;
        break;
    }
#undef PUSH

    if (eff_cf_owned) expr_free(eff_cf_owned);
    iter_spec_restore(varx, old_ownx);
    iter_spec_restore(vary, old_owny);

    /* `any` is set by a retained cell, even in wire form, but the per-surface colour
     * directive, the mesh lines and the ExclusionStyle edges are all pushed
     * independently of it.  A plot that produces those but no filled cell —
     * every cell clipped away by RegionFunction, or every sample excluded —
     * therefore arrives here with primitives already in the array, and freeing
     * only the array leaked every one of them. */
    if (!any) {
        for (size_t k = 0; k < prim_count; k++) expr_free(prims[k]);
        free(prims);
        return NULL;
    }
    Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, prim_count);
    free(prims);
    return prim_list;
}

/* ---- Entry point ---- */

Expr* builtin_plot3d(Expr* res) {
    size_t argc = res->data.function.arg_count;
    /* Plot3D[f], Plot3D[f, x, y], Plot3D[f, opts...]: no iterator ranges, so
     * estimate them (Plot3D`EstimatePlotRange) and plot over them. */
    if (argc == 1
        || (argc >= 2 && is_rule_arg(res->data.function.args[1]))
        || (argc >= 3 && res->data.function.args[1]->type == EXPR_SYMBOL
            && res->data.function.args[2]->type == EXPR_SYMBOL)) {
        Expr* rw = plot_auto_range_rewrite(res, 2, "Plot3D");
        if (!rw) return NULL;
        Expr* out = builtin_plot3d(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 3) return NULL;

    Expr* f = res->data.function.args[0];
    Expr* xspec = res->data.function.args[1];
    Expr* yspec = res->data.function.args[2];

    double xmin, xmax, ymin, ymax;
    if (!plot_range_bounds("Plot3D", xspec, &xmin, &xmax)
        || !plot_range_bounds("Plot3D", yspec, &ymin, &ymax)) return NULL;
    IterSpec ix, iy;
    if (!iter_spec_parse(xspec, &ix)) return NULL;
    if (ix.kind != ITER_KIND_RANGE || !ix.var) { iter_spec_free(&ix); return NULL; }
    if (!iter_spec_parse(yspec, &iy)) { iter_spec_free(&ix); return NULL; }
    if (iy.kind != ITER_KIND_RANGE || !iy.var) { iter_spec_free(&ix); iter_spec_free(&iy); return NULL; }


    Plot3DSampleOpts sopts;
    Expr** passthrough = NULL;
    size_t passthrough_count = 0;
    Expr* single_color = NULL;
    if (!plot3d_split_options(res, 2, &sopts, &passthrough, &passthrough_count, &single_color)) {
        iter_spec_free(&ix);
        iter_spec_free(&iy);
        return NULL;
    }
    /* PlotPoints is the user's: the first grid is n x n GridPts (later
     * refinements are capped at 200/axis).  A grid past memory, or whose
     * n*n overflows, aborts with General::nomem instead of an unchecked
     * malloc that wrapped to a tiny block (audit Plot3D#1). */
    if (!mth_alloc2_ok(sopts.plot_points, sopts.plot_points, sizeof(GridPt))) {
        iter_spec_free(&ix);
        iter_spec_free(&iy);
        expr_free(single_color);
        gfx_mesh_free(&sopts.mesh);
        for (size_t i = 0; i < passthrough_count; i++) expr_free(passthrough[i]);
        free(passthrough);
        return mth_nomem_abort();
    }

    /* One surface (Plot3D[f, …]) or several (Plot3D[{f1, f2, …}, …]). */
    Expr* single = f;
    Expr** bodies;
    size_t nfun;
    bool is_list = (f->type == EXPR_FUNCTION && f->data.function.head
                    && f->data.function.head->type == EXPR_SYMBOL
                    && f->data.function.head->data.symbol.name == SYM_List);
    if (is_list) {
        nfun = f->data.function.arg_count;
        bodies = f->data.function.args; /* borrowed */
    } else {
        nfun = 1;
        bodies = &single; /* borrowed */
    }

    /* Use the evaluated option already stored in Graphics3D. In particular,
     * do not evaluate a delayed style again for each component. */
    Expr* boundary = NULL;
    for (size_t i = 0; i < passthrough_count; i++) {
        Expr* lhs = passthrough[i]->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_BoundaryStyle) {
            boundary = passthrough[i]->data.function.args[1];
            break;
        }
    }

    /* An automatic PlotRange trims the vertical band at a pole (grid_band_trim),
     * as Plot does for a curve. An explicit z range is the user's. */
    Plot3DBand band = {0};
    size_t pr = 0;
    while (pr < passthrough_count) {
        Expr* lhs = passthrough[pr]->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_PlotRange) break;
        pr++;
    }
    Expr* range = pr < passthrough_count ? passthrough[pr]->data.function.args[1] : NULL;
    bool band_wanted = !range || (range->type == EXPR_SYMBOL && range->data.symbol.name == SYM_Automatic);

    /* Nothing plottable -- Plot3D[{}], an undefined f, a function with no
     * real values on the domain -- is an empty Graphics3D[{}, ...], as in the
     * reference (audit Plot3D#5), not an unevaluated call. */
    Expr* prim_list = nfun == 0 ? NULL
        : build_surface_primitives(bodies, nfun, ix.var, iy.var, xmin, xmax, ymin, ymax,
                                   &sopts, single_color, boundary, band_wanted ? &band : NULL);
    gfx_mesh_free(&sopts.mesh);
    iter_spec_free(&ix);
    iter_spec_free(&iy);
    if (!prim_list) {
        prim_list = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        if (nfun == 1 && single_color &&
            !(single_color->type == EXPR_SYMBOL && single_color->data.symbol.name == SYM_None))
            prim_list = gfx_style_scope(plot3d_style(single_color, 0, 1), prim_list);
    }
    expr_free(single_color);

    /* A numeric PlotRange is stored resolved over the x and y domain
     * (issues #197, #208). */
    {
        double dlo[2] = { xmin, ymin }, dhi[2] = { xmax, ymax };
        gfx_store_plot_range("Plot3D", passthrough, &passthrough_count, prim_list, 3, 2, dlo, dhi);
    }

    /* Only the displayed range changes; the complete surface is still there
     * for Show[..., PlotRange -> All]. */
    if (band.clipped && band.any && band.lo < band.hi) {
        double lo[3] = { xmin, ymin, band.lo }, hi[3] = { xmax, ymax, band.hi };
        Expr* a[2] = { expr_new_symbol(SYM_PlotRange), gfx_range_value(lo, hi, 3) };
        if (pr >= passthrough_count) {
            passthrough = realloc(passthrough, sizeof(Expr*) * (passthrough_count + 1));
            pr = passthrough_count++;
        } else {
            expr_free(passthrough[pr]);
        }
        passthrough[pr] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }

    size_t gargc = 1 + passthrough_count;
    Expr** gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = prim_list;
    for (size_t i = 0; i < passthrough_count; i++) gargs[1 + i] = passthrough[i];
    free(passthrough);

    Expr* graphics3d = expr_new_function(expr_new_symbol(SYM_Graphics3D), gargs, gargc);
    free(gargs);

    /* The REPL front end renders any top-level Graphics3D[...] result, just
     * like Graphics[...] -- see repl.c. */
    return graphics3d;
}
