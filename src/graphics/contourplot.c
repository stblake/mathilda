/* contourplot.c — ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]
 *
 * Generates iso-contour lines of a 2D function f(x, y) using the marching
 * squares algorithm and returns a Graphics[...] object auto-displayed by the
 * REPL.  ContourPlot is HoldAll: f and the iterator specs are held unevaluated
 * until x and y are bound to numeric values.
 *
 * Algorithm:
 *   1. Evaluate f on a (PlotPoints+1) × (PlotPoints+1) grid.
 *   2. Choose contour levels: explicit list, or N evenly spaced levels.
 *   3. Optionally shade each grid cell by its z value (ContourShading).
 *   4. For each level: run marching squares over the grid, emitting Line[]
 *      segments.  Saddle cells (states 5 and 10) use the bilinear centre
 *      value to pick the correct one of the two possible pairings.
 *   5. Optionally label each level at the midpoint of its first segment.
 *   6. Wrap everything in Graphics[...] with Plot's default options. */

#include "contourplot.h"
#include "graphics_options.h"
#include "sym_intern.h"
#include "internal.h"
#include "fem.h"                   /* ContourPlot over a region */
#include "plot_common.h"
#include "plotrange.h"
#include "graphics_options.h"
#include "compile/autocompile.h"   /* machine fast path for the grid body */
#include "show.h"
#include "iter.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "checked_alloc.h"
#include "print.h"
#include "message.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Build an RGBColor[] for a normalised z value t ∈ [0,1]. When a custom
 * ColorFunction is given it is tried 1-arg (t) then 2-arg (x,y); falls
 * back to the thermal ramp.  Caller owns the returned Expr. */
static Expr* contour_color(Expr* cfn, double t, double x, double y) {
    if (cfn) {
        if (cfn->type == EXPR_STRING) {
            Expr* c = named_color_ramp(cfn->data.string, t);
            if (c) return c;
        }
        /* Try f[t] then f[x,y,t] */
        static const int arities[] = { 1, 3 };
        double vals3[3] = { x, y, t };
        for (size_t ai = 0; ai < 2; ai++) {
            int ar = arities[ai];
            Expr** fargs = malloc(sizeof(Expr*) * (size_t)ar);
            if (ar == 1) fargs[0] = expr_new_real(t);
            else { fargs[0] = expr_new_real(x); fargs[1] = expr_new_real(y); fargs[2] = expr_new_real(vals3[2]); }
            Expr* fcall = expr_new_function(expr_copy(cfn), fargs, (size_t)ar);
            free(fargs);
            Expr* result = eval_and_free(fcall);
            bool is_color = (result->type == EXPR_FUNCTION
                             && result->data.function.head
                             && result->data.function.head->type == EXPR_SYMBOL
                             && (result->data.function.head->data.symbol.name == SYM_RGBColor
                              || result->data.function.head->data.symbol.name == SYM_GrayLevel
                              || result->data.function.head->data.symbol.name == SYM_Hue));
            if (is_color) return result;
            expr_free(result);
        }
    }
    /* Default ramp (Viridis). */
    double rv, gv, bv; default_ramp_rgb(t, &rv, &gv, &bv);
    Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
}

/* ------------------------------------------------------------------ */
/* Option parsing                                                       */
/* ------------------------------------------------------------------ */

typedef struct {
    int     plot_points;           /* grid cells along x, default 75 */
    int     plot_points_y;         /* grid cells along y, default 75 */
    int     n_contours;            /* number of auto-levels, default 10 */
    double* levels;                /* explicit contour values; NULL = auto */
    size_t  n_levels;
    bool    height_range;
    double  zlo, zhi;
    bool    contours_set;          /* true if Contours -> ... was given explicitly */
    bool    show_legend;           /* PlotLegends -> Automatic: color bar / swatches */
    Expr*   contour_style;         /* borrowed; NULL = Automatic (color by level) */
    bool    contour_style_none;    /* ContourStyle -> None: no lines */
    bool    contour_labels;        /* draw Text[level] at midpoint */
    int     shading;               /* 0 = off, 1 = on, -1 = Automatic */
    Expr*       color_function;        /* borrowed; NULL = none */
    bool        color_function_scaling;
    Expr*       region_function;       /* borrowed; NULL = none */
    ScaleFnType sf_x, sf_y;
} ContourOpts;

/* RegionPlot uses ContourPlot's scaled grid and level-set topology.
 * Only the conversion from occupied cells to filled faces is new. */
typedef struct {
    Expr* style;
    Expr* boundary;
    Expr* legends;
    Expr* mesh_style;
    GfxMesh mesh;
    int recursion;
    Expr** bodies;  /* borrowed, for automatic legend labels */
} RegionOpts;

static bool region_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

/* height_band: a two-element numeric PlotRange is the band of heights of a
 * scalar field.  For an equation (or a list of bodies) the plotted level is
 * the zero of lhs - rhs, so there the rule stays an ordinary Graphics
 * PlotRange instead of a band that would hide the curve. */
static bool split_contour_options(Expr* res, bool region, bool height_band, ContourOpts* co,
                                  Expr*** passthrough_out, size_t* pt_count_out) {
    /* 75, not the old 25: contours are plain marching-squares polylines (no
     * adaptive refinement), so the grid pitch is the facet size. At 25 a
     * circular level curve was visibly polygonal; 75 (facet ~ range/75) reads
     * as smooth. The body is autocompiled per grid, so even 75x75 = ~5.6k
     * evals stays well under ~0.1s; a non-compilable body falls to the
     * interpreter but that is the exception for a numeric contour plot. */
    co->plot_points = 75;
    co->plot_points_y = 75;
    co->n_contours = 10;
    co->levels = NULL;
    co->n_levels = 0;
    co->contours_set = false;
    co->height_range = false;
    co->show_legend = false;
    co->contour_style = NULL;
    co->contour_style_none = false;
    co->contour_labels = false;
    co->shading = -1; /* Automatic */
    co->color_function = NULL;
    co->color_function_scaling = true;
    co->region_function = NULL;
    co->sf_x = SF_NONE;
    co->sf_y = SF_NONE;

    size_t argc = res->data.function.arg_count;
    /* opts start at index 3 (after f, {x,...}, {y,...}) */
    size_t cap = (argc > 3 ? argc - 3 : 0) + 4;
    Expr** passthrough = malloc(sizeof(Expr*) * cap);
    size_t n = 0;

    bool have_axes = false, have_aspect = false, have_frame = false;

#define CP_FAIL() do { for (size_t k = 0; k < n; k++) expr_free(passthrough[k]); free(passthrough); free(co->levels); co->levels = NULL; return false; } while(0)

    for (size_t i = 3; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) CP_FAIL();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_PlotPoints) {
            /* n, {nx, ny} (audit ContourPlot#1), {n} or Automatic */
            long vx = co->plot_points, vy = co->plot_points_y;
            if (!parse_plot_points_pair(res->data.function.head->data.symbol.name, rhs, &vx, &vy)) CP_FAIL();
            co->plot_points = (int)vx; co->plot_points_y = (int)vy;
        } else if (name == SYM_Contours) {
            co->contours_set = true;
            Expr* v = evaluate(rhs);
            if (v->type == EXPR_INTEGER && v->data.integer >= 1) {
                co->n_contours = (int)(v->data.integer > 1000 ? 1000 : v->data.integer);
                expr_free(v);
            } else if (v->type == EXPR_INTEGER && v->data.integer == 0) {
                free(co->levels);                     /* Contours -> 0: none */
                co->levels = malloc(sizeof(double));
                co->n_levels = 0;
                expr_free(v);
            } else if (v->type == EXPR_FUNCTION
                       && v->data.function.head
                       && v->data.function.head->type == EXPR_SYMBOL
                       && v->data.function.head->data.symbol.name == SYM_List) {
                /* Explicit list of levels. */
                size_t nl = v->data.function.arg_count;
                free(co->levels);
                co->levels = malloc(sizeof(double) * (nl > 0 ? nl : 1));
                co->n_levels = 0;
                for (size_t k = 0; k < nl; k++) {
                    double lv;
                    if (numericize_bound(v->data.function.args[k], &lv))
                        co->levels[co->n_levels++] = lv;
                }
                expr_free(v);
            } else {
                /* Automatic / unknown → keep default. */
                if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)
                    co->contours_set = false;
                expr_free(v);
            }
        } else if (name == SYM_ContourStyle) {
            Expr* v = evaluate(rhs);
            if (v->type == EXPR_SYMBOL
                && (v->data.symbol.name == SYM_None || v->data.symbol.name == SYM_False)) {
                co->contour_style_none = true;
                expr_free(v);
            } else {
                expr_free(v);
                co->contour_style = rhs; /* borrow the unevaluated value */
            }
        } else if (name == SYM_ContourLabels) {
            Expr* v = evaluate(rhs);
            co->contour_labels = !(v->type == EXPR_SYMBOL
                                   && (v->data.symbol.name == SYM_False
                                    || v->data.symbol.name == SYM_None));
            expr_free(v);
        } else if (name == SYM_ContourShading) {
            Expr* v = evaluate(rhs);
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) {
                co->shading = -1;
            } else if (v->type == EXPR_SYMBOL
                       && (v->data.symbol.name == SYM_False || v->data.symbol.name == SYM_None)) {
                co->shading = 0;
            } else {
                co->shading = 1;
            }
            expr_free(v);
        } else if (name == SYM_ColorFunction) {
            co->color_function = rhs; /* borrowed */
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            co->color_function_scaling = !(v->type == EXPR_SYMBOL
                                           && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_RegionFunction) {
            co->region_function = rhs; /* borrowed */
        } else if (name == SYM_ScalingFunctions) {
            Expr* v = evaluate(rhs);
            parse_scaling_functions(v, &co->sf_x, &co->sf_y);
            expr_free(v);
        } else if (name == SYM_PlotLegends) {
            /* Automatic or True → show colour bar / swatches; None/False → off. */
            Expr* v = evaluate(rhs);
            co->show_legend = !(v->type == EXPR_SYMBOL
                                && (v->data.symbol.name == SYM_None
                                    || v->data.symbol.name == SYM_False));
            expr_free(v);
        } else {
            /* Pass through to Graphics[...] */
            if (name == SYM_Axes)        have_axes   = true;
            else if (name == SYM_AspectRatio) have_aspect = true;
            else if (name == SYM_Frame) {
                if (region || !(rhs->type == EXPR_SYMBOL
                      && (rhs->data.symbol.name == SYM_False || rhs->data.symbol.name == SYM_None)))
                    have_frame = true;
            }
            Expr* val = evaluate(rhs);
            /* A short numeric pair is the height band, not the y axis
             * of the resulting Graphics. Keep explicit x/y ranges. */
            if (height_band && name == SYM_PlotRange && val->type == EXPR_FUNCTION
                && val->data.function.head->type == EXPR_SYMBOL
                && val->data.function.head->data.symbol.name == SYM_List
                && val->data.function.arg_count == 2) {
                bool fixed[3];
                double lo[3], hi[3];
                if (gfx_plot_range_fixed_axes(val, 3, fixed, lo, hi) && fixed[2]) {
                    co->height_range = true;
                    co->zlo = lo[2];
                    co->zhi = hi[2];
                    expr_free(val);
                    continue;
                }
            }
            Expr* a[2] = { expr_copy(lhs), val };
            passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    if (!have_axes && !have_frame) {
        Expr* fa[2] = { expr_new_symbol(SYM_Frame), expr_new_symbol(SYM_True) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), fa, 2);
        Expr* aa[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_False) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), aa, 2);
    } else if (!have_axes) {
        Expr* aa[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_False) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), aa, 2);
    }
    if (!have_aspect) {
        Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), expr_new_integer(1) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }

    *passthrough_out = passthrough;
    *pt_count_out = n;
    return true;

#undef CP_FAIL
}

/* ------------------------------------------------------------------ */
/* Grid evaluation                                                      */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr* xvar;  /* borrowed */
    Expr* yvar;  /* borrowed */
    Expr* body;  /* borrowed */
    AutoCompiled* ac;   /* compiled f(x,y), or NULL → interpreter */
    bool  quiet;        /* RegionPlot: the predicate is a probe (see eval_at) */
} GridCtx;

/* Compile the body as f(x, y) once per grid.  NULL simply means the body is
 * outside the compilable subset and every sample goes through the interpreter,
 * exactly as before. */
static AutoCompiled* grid_compile(const GridCtx* ctx) {
    const Expr* vs[2] = { ctx->xvar, ctx->yvar };
    return autocompile_new(ctx->body, vs, 2);
}

/* Evaluate f at (x, y), returning NaN on failure. */
static double eval_at(const GridCtx* ctx, double x, double y) {
    if (ctx->ac) {
        double in[2] = { x, y }, v;
        if (plot_sample_compiled(ctx->ac, in, &v) && isfinite(v)) return v;
        /* Fall through rather than reporting a hole.  A compiled real program
         * declines both where the interpreter has no real value (the same
         * exclusion) and where a kernel is outside its covered domain — and only
         * the interpreter can tell those apart.  Re-evaluating the handful of
         * declining nodes costs no more than not compiling at all. */
    }
    Expr* xv = expr_new_real(x);
    Expr* yv = expr_new_real(y);
    symtab_add_own_value(ctx->xvar->data.symbol.name, ctx->xvar, xv);
    symtab_add_own_value(ctx->yvar->data.symbol.name, ctx->yvar, yv);
    /* A user callback: a Throw / Abort it raises is parked for this frame,
     * and every later sample returns at once without running user code. */
    /* A RegionPlot predicate is a probe whose answer is in or out: at a point
     * where a side is not real (0 < y < Sqrt[x], x < 0) the point is out,
     * and the Less::nord the comparison raises is sampling noise -- printed,
     * and seen by an enclosing Check[], it made Check[RegionPlot[...]] take
     * the failure branch.  So is a node the compiled program declined. */
    bool quiet = ctx->quiet || ctx->ac;
    unsigned long fired = quiet ? mth_msg_fired_count() : 0;
    if (quiet) mth_msg_suppress_push();
    Expr* result = eval_callback(ctx->body);
    if (quiet) { mth_msg_suppress_pop(); mth_msg_fired_restore(fired); }
    double v;
    bool ok = plot_sample_real(result, &v);
    expr_free(result);
    expr_free(xv);
    expr_free(yv);
    return ok ? v : NAN;
}

/* ------------------------------------------------------------------ */
/* Marching squares                                                     */
/* ------------------------------------------------------------------ */

/* Edge identifiers for a single cell. */
#define EDGE_B 0   /* bottom: (xi, yj) → (xi+dx, yj) */
#define EDGE_R 1   /* right:  (xi+dx, yj) → (xi+dx, yj+dy) */
#define EDGE_T 2   /* top:    (xi, yj+dy) → (xi+dx, yj+dy) */
#define EDGE_L 3   /* left:   (xi, yj) → (xi, yj+dy) */

typedef struct { double x, y; } Pt2;

/* Linearly interpolate the crossing point on an edge. */
static Pt2 edge_pt(int edge,
                   double xi, double yj, double dx, double dy,
                   double v00, double v10, double v11, double v01, double level) {
    double t;
    Pt2 p;
    switch (edge) {
        case EDGE_B:
            t = (v10 != v00) ? (level - v00) / (v10 - v00) : 0.5;
            t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
            p.x = xi + t * dx;  p.y = yj;
            break;
        case EDGE_R:
            t = (v11 != v10) ? (level - v10) / (v11 - v10) : 0.5;
            t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
            p.x = xi + dx;  p.y = yj + t * dy;
            break;
        case EDGE_T:
            t = (v11 != v01) ? (level - v01) / (v11 - v01) : 0.5;
            t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
            p.x = xi + t * dx;  p.y = yj + dy;
            break;
        case EDGE_L:
            t = (v01 != v00) ? (level - v00) / (v01 - v00) : 0.5;
            t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
            p.x = xi;  p.y = yj + t * dy;
            break;
        default: p.x = xi;  p.y = yj;  break;
    }
    return p;
}

/* Append a 2-point Line[{{x1,y1},{x2,y2}}] to prims[*n]. */
static void push_segment(Expr** prims, size_t* n, Pt2 a, Pt2 b) {
    Expr* ca[2] = { expr_new_real(a.x), expr_new_real(a.y) };
    Expr* cb[2] = { expr_new_real(b.x), expr_new_real(b.y) };
    Expr* pts[2] = {
        expr_new_function(expr_new_symbol(SYM_List), ca, 2),
        expr_new_function(expr_new_symbol(SYM_List), cb, 2),
    };
    Expr* plist = expr_new_function(expr_new_symbol(SYM_List), pts, 2);
    Expr* la[1] = { plist };
    prims[(*n)++] = expr_new_function(expr_new_symbol(SYM_Line), la, 1);
}

/* Run marching squares for one cell and emit the resulting segment(s) to
 * prims[].  Returns the count of segments appended (0, 1, or 2). */
static int march_edges(Expr** prims, size_t* n,
                      double xi, double yj, double dx, double dy,
                      double v00, double v10, double v11, double v01, double level,
                      const Pt2* cuts, unsigned reject) {
    /* Skip any cell with a NaN corner. */
    if (!isfinite(v00) || !isfinite(v10) || !isfinite(v11) || !isfinite(v01)) return 0;

    /* State: bit 0=BL, 1=BR, 2=TR, 3=TL */
    int s = (v00 >= level ? 1 : 0)
          | (v10 >= level ? 2 : 0)
          | (v11 >= level ? 4 : 0)
          | (v01 >= level ? 8 : 0);

    /* Bilinear centre for saddle disambiguation (states 5 and 10). */
    double ctr = (v00 + v10 + v11 + v01) * 0.25;

#define EP(e) (cuts ? cuts[e] : edge_pt((e), xi, yj, dx, dy, v00, v10, v11, v01, level))
    /* A segment with an end on a rejected edge (a sign change across a
     * pole, contour_pole_edges) is not drawn. */
#define SEG(e1, e2) do { if (!(reject & ((1u << (e1)) | (1u << (e2))))) { \
        push_segment(prims, n, EP(e1), EP(e2)); drawn++; } } while (0)

    int drawn = 0;
    switch (s) {
        case 0: case 15: return 0;
        /* Single-segment cases. */
        case  1: SEG(EDGE_B, EDGE_L); break;
        case  2: SEG(EDGE_B, EDGE_R); break;
        case  3: SEG(EDGE_L, EDGE_R); break;
        case  4: SEG(EDGE_R, EDGE_T); break;
        case  6: SEG(EDGE_B, EDGE_T); break;
        case  7: SEG(EDGE_T, EDGE_L); break;
        case  8: SEG(EDGE_T, EDGE_L); break;
        case  9: SEG(EDGE_B, EDGE_T); break;
        case 11: SEG(EDGE_R, EDGE_T); break;
        case 12: SEG(EDGE_L, EDGE_R); break;
        case 13: SEG(EDGE_B, EDGE_R); break;
        case 14: SEG(EDGE_B, EDGE_L); break;
        /* Saddle cases: bilinear centre decides which diagonal connects. */
        case  5: /* BL+TR above */
            if (ctr >= level) {
                SEG(EDGE_B, EDGE_L);
                SEG(EDGE_R, EDGE_T);
            } else {
                SEG(EDGE_B, EDGE_R);
                SEG(EDGE_L, EDGE_T);
            }
            break;
        case 10: /* BR+TL above */
            if (ctr >= level) {
                SEG(EDGE_B, EDGE_R);
                SEG(EDGE_L, EDGE_T);
            } else {
                SEG(EDGE_B, EDGE_L);
                SEG(EDGE_R, EDGE_T);
            }
            break;
    }
#undef SEG
#undef EP
    return drawn;
}

static int cell_march(Expr** prims, size_t* n,
                      double xi, double yj, double dx, double dy,
                      double v00, double v10, double v11, double v01, double level,
                      unsigned reject) {
    return march_edges(prims, n, xi, yj, dx, dy, v00, v10, v11, v01, level, NULL, reject);
}

/* ------------------------------------------------------------------ */
/* Sign changes across a pole                                           */
/* ------------------------------------------------------------------ */

/* The edges of the grid across which f changes sign (about a level) at a
 * pole rather than a zero: y == x + 1/x changes sign across x = 0, and
 * marching squares alone would draw that line as part of the curve.  Each
 * edge whose two values straddle a level is bisected (in world
 * coordinates) toward the sign change: at a zero |f - level| shrinks, at a
 * pole it grows past both end values (or the function is not real there).
 * The array holds one byte per edge, 1 for a pole: the horizontal edges
 * (ix, iy)-(ix+1, iy) first, (NY + 1) NX of them, then the vertical ones
 * (ix, iy)-(ix, iy+1), (NX + 1) NY.  The caller has shadowed the variables.
 * NULL when nothing is rejected. */
typedef struct {
    const GridCtx* ctx;
    const double* grid;
    int NX, NY;
    double u_xmin, du_x, u_ymin, du_y;
    ScaleFnType sf_x, sf_y;
} PoleScan;

static bool pole_edge(const PoleScan* P, int ix, int iy, bool vertical, double level) {
    int ix1 = vertical ? ix : ix + 1, iy1 = vertical ? iy + 1 : iy;
    double fa = P->grid[iy * (P->NX + 1) + ix] - level, fb = P->grid[iy1 * (P->NX + 1) + ix1] - level;
    if (!isfinite(fa) || !isfinite(fb) || !((fa > 0 && fb < 0) || (fa < 0 && fb > 0))) return false;
    double m0 = fmax(fabs(fa), fabs(fb)), a = 0, b = 1;
    double wx = P->u_xmin + ix * P->du_x, wy = P->u_ymin + iy * P->du_y;
    for (int it = 0; it < 12; it++) {
        double m = 0.5 * (a + b);
        double x = scale_invert(P->sf_x, wx + (vertical ? 0 : m * P->du_x));
        double y = scale_invert(P->sf_y, wy + (vertical ? m * P->du_y : 0));
        double fm = eval_at(P->ctx, x, y) - level;
        if (!isfinite(fm)) return true;              /* not real where it changes sign */
        if (fm == 0) return false;
        if ((fm > 0) == (fa > 0)) { a = m; fa = fm; } else { b = m; fb = fm; }
    }
    return fmin(fabs(fa), fabs(fb)) > m0;
}

static unsigned char* contour_pole_edges(const PoleScan* P, const double* levels, size_t nl) {
    size_t nh = (size_t)(P->NY + 1) * (size_t)P->NX, nv = (size_t)(P->NX + 1) * (size_t)P->NY;
    unsigned char* e = calloc(nh + nv, 1);
    bool any = false;
    for (int vert = 0; vert < 2; vert++)
        for (int iy = 0; iy < P->NY + (vert ? 0 : 1); iy++)
            for (int ix = 0; ix < P->NX + (vert ? 1 : 0); ix++) {
                int ix1 = vert ? ix : ix + 1, iy1 = vert ? iy + 1 : iy;
                double va = P->grid[iy * (P->NX + 1) + ix], vb = P->grid[iy1 * (P->NX + 1) + ix1];
                if (!isfinite(va) || !isfinite(vb)) continue;
                /* a level the edge straddles (the nearest its midpoint) */
                double lo = fmin(va, vb), hi = fmax(va, vb), best = NAN;
                for (size_t k = 0; k < nl; k++)
                    if (levels[k] > lo && levels[k] < hi
                        && (isnan(best) || fabs(levels[k] - 0.5 * (va + vb)) < fabs(best - 0.5 * (va + vb))))
                        best = levels[k];
                if (isnan(best) || !pole_edge(P, ix, iy, vert, best)) continue;
                e[vert ? nh + (size_t)iy * (size_t)(P->NX + 1) + (size_t)ix
                       : (size_t)iy * (size_t)P->NX + (size_t)ix] = 1;
                any = true;
            }
    if (!any) { free(e); return NULL; }
    return e;
}

/* The reject mask of cell (ix, iy) (bits EDGE_B .. EDGE_L). */
static unsigned cell_reject(const unsigned char* e, int NX, int NY, int ix, int iy) {
    if (!e) return 0;
    size_t nh = (size_t)(NY + 1) * (size_t)NX;
    unsigned r = 0;
    if (e[(size_t)iy * NX + ix]) r |= 1u << EDGE_B;
    if (e[(size_t)(iy + 1) * NX + ix]) r |= 1u << EDGE_T;
    if (e[nh + (size_t)iy * (NX + 1) + ix]) r |= 1u << EDGE_L;
    if (e[nh + (size_t)iy * (NX + 1) + ix + 1]) r |= 1u << EDGE_R;
    return r;
}

static Expr* region_polygon(const Pt2* points, size_t count) {
    Expr* pts[8];
    for (size_t i = 0; i < count; i++) {
        Expr* p[2] = { expr_new_real(points[i].x), expr_new_real(points[i].y) };
        pts[i] = expr_new_function(expr_new_symbol(SYM_List), p, 2);
    }
    Expr* vertices = expr_new_function(expr_new_symbol(SYM_List), pts, count);
    return expr_new_function(expr_new_symbol(SYM_Polygon), &vertices, 1);
}

/* Whether the data-space point (x, y) is in the plotted region: the
 * predicate holds there (its If-wrapped field is 1) and, under a
 * RegionFunction, that function is True there as well.  The grid and the
 * bisection of crossings both ask this, so a RegionFunction boundary is
 * refined exactly as a predicate boundary is. */
static bool region_inside(const ContourOpts* co,
                          double field, double x, double y) {
    if (!(field >= 0.5)) return false;
    return !co->region_function || eval_region(co->region_function, x, y);
}

/* Bisect only the edges on which the predicate changes. Adjacent cells
 * use the same cut for their fill and for the marching-squares boundary. */
static Pt2 region_cut(const GridCtx* ctx, const ContourOpts* co, int depth,
                      Pt2 a, Pt2 b, bool inside_a) {
    for (int k = 0; k < depth; k++) {
        Pt2 mid = { a.x + 0.5 * (b.x - a.x), a.y + 0.5 * (b.y - a.y) };
        double mx = scale_invert(co->sf_x, mid.x), my = scale_invert(co->sf_y, mid.y);
        bool yes = region_inside(co, eval_at(ctx, mx, my), mx, my);
        if (yes == inside_a) a = mid;
        else b = mid;
    }
    return (Pt2){ a.x + 0.5 * (b.x - a.x), a.y + 0.5 * (b.y - a.y) };
}

/* March a binary field at 1/2. A diagonal pair of occupied corners
 * yields two triangles, matching cell_march at a tied centre. */
static void region_cell(const GridCtx* ctx, const ContourOpts* co, int depth,
                        const Pt2 p[4], const bool in[4], const bool rim[4],
                        Expr** fill, size_t* nf, Expr** line, size_t* nl) {
    Pt2 cut[4] = {{0}}, poly[8];
    size_t n = 0;
    for (int i = 0; i < 4; i++) {
        int j = (i + 1) % 4;
        if (in[i]) poly[n++] = p[i];
        if (in[i] != in[j]) {
            cut[i] = region_cut(ctx, co, depth, p[i], p[j], in[i]);
            poly[n++] = cut[i];
        }
        /* Include the boundary along the edge of the plot domain. */
        if (line && rim[i] && (in[i] || in[j]))
            push_segment(line, nl, in[i] ? p[i] : cut[i], in[j] ? p[j] : cut[i]);
    }
    if (fill && n) {
        if (in[0] == in[2] && in[1] == in[3] && in[0] != in[1]) {
            for (int i = in[0] ? 0 : 1; i < 4; i += 2) {
                Pt2 tri[3] = { p[i], cut[i], cut[(i + 3) % 4] };
                fill[(*nf)++] = region_polygon(tri, 3);
            }
        } else fill[(*nf)++] = region_polygon(poly, n);
    }
    if (line)
        march_edges(line, nl, p[0].x, p[0].y, p[1].x - p[0].x, p[3].y - p[0].y,
                    in[0], in[1], in[2], in[3], 0.5, cut, 0);
}

/* A fill and its outline have independent styles. An explicit fill colour
 * replaces the translucent default. Never carry its opacity to the pen. */
static Expr* region_style(const Expr* option, size_t index, bool fill) {
    Expr* base = palette_color(index);
    bool scoped = false;
    Expr* style = plot_curve_style(option, index, base, &scoped);
    expr_free(base);

    /* Only a style that names a colour replaces the translucent default:
     * PlotStyle -> Dashed keeps the palette colour, so its 30% fill too. */
    bool automatic = !option || region_sym(option, SYM_Automatic);
    if (!automatic) {
        const Expr* chosen = option;
        if (chosen->type == EXPR_FUNCTION && region_sym(chosen->data.function.head, SYM_List)) {
            size_t len = chosen->data.function.arg_count;
            chosen = len ? chosen->data.function.args[index % len] : NULL;
        }
        Expr* none = expr_new_symbol(SYM_None);
        Expr* colour = chosen ? plot_style_color(chosen, none) : expr_copy(none);
        automatic = region_sym(colour, SYM_None);
        expr_free(colour);
        expr_free(none);
    }
    bool group = style->type == EXPR_FUNCTION && region_sym(style->data.function.head, SYM_Directive);
    size_t n = group ? style->data.function.arg_count : 1;
    Expr** parts = group ? style->data.function.args : &style;
    Expr** args = malloc((n + 2) * sizeof(*args));
    bool width = false, alpha = false;
    for (size_t i = 0; i < n; i++) {
        args[i] = expr_copy(parts[i]);
        if (parts[i]->type != EXPR_FUNCTION) continue;
        const Expr* h = parts[i]->data.function.head;
        if (region_sym(h, SYM_AbsoluteThickness) || region_sym(h, SYM_Thickness)) width = true;
        if (region_sym(h, SYM_Opacity)) alpha = true;
    }
    if (!width)
        args[n++] = expr_new_function(expr_new_symbol(SYM_AbsoluteThickness),
                                      (Expr*[]){ expr_new_real(2.0) }, 1);
    if (fill && !alpha)
        args[n++] = expr_new_function(expr_new_symbol(SYM_Opacity),
                                      (Expr*[]){ automatic ? expr_new_real(0.3) : expr_new_integer(1) }, 1);
    Expr* result = expr_new_function(expr_new_symbol(SYM_Directive), args, n);
    free(args);
    expr_free(style);
    return result;
}

static Expr* region_primitives(const GridCtx* ctx, const ContourOpts* co,
                               const RegionOpts* ro, size_t index, const double* grid,
                               double x0, double x1, double y0, double y1) {
    int nx = co->plot_points, ny = co->plot_points_y;
    double dx = (x1 - x0) / nx, dy = (y1 - y0) / ny;
    size_t cells = (size_t)nx * ny;
    size_t nf = 0, nl = 0;
    /* Sized by PlotPoints, which the user chose: a request past memory is
     * General::nomem (the system exception is parked for the frame and the
     * region is left empty), never an unchecked NULL. */
    bool want_fill = !region_sym(ro->style, SYM_None);
    bool want_line = !region_sym(ro->boundary, SYM_None);
    Expr** fill = want_fill ? mth_malloc_n(2 * (int64_t)cells, sizeof(*fill)) : NULL;
    Expr** line = want_line && (!want_fill || fill)
        ? mth_malloc_n(2 * (int64_t)cells + 2 * (int64_t)nx + 2 * (int64_t)ny, sizeof(*line)) : NULL;
    GfxGridPt* mesh = NULL;
    if (gfx_mesh_any(&ro->mesh) && (!want_fill || fill) && (!want_line || line))
        mesh = mth_malloc_n((int64_t)(nx + 1) * (ny + 1), sizeof(*mesh));
    if ((want_fill && !fill) || (want_line && !line) || (gfx_mesh_any(&ro->mesh) && !mesh)) {
        free(fill);
        free(line);
        free(mesh);
        Expr* t = mth_nomem_exception();
        eval_park_unwind(t);
        expr_free(t);
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }
    for (int j = 0; j < ny; j++) {
        double y = y0 + j * dy;
        for (int i = 0; i < nx; i++) {
            size_t k = (size_t)j * (nx + 1) + i;
            bool in[4] = { grid[k] >= 0.5, grid[k + 1] >= 0.5,
                           grid[k + nx + 2] >= 0.5, grid[k + nx + 1] >= 0.5 };
            if (!in[0] && !in[1] && !in[2] && !in[3]) continue;
            int end = i + 1;
            /* Merge full cells into horizontal strips. No interior edges
             * or seams, and a full rectangle costs only ny faces. */
            if (in[0] && in[1] && in[2] && in[3]) {
                while (end < nx && grid[k + 2] >= 0.5 && grid[k + nx + 3] >= 0.5) {
                    end++;
                    k++;
                }
            }
            double x = x0 + i * dx, right = x0 + end * dx;
            /* The next row computes this exact coordinate for its lower edge. */
            double top = y0 + (j + 1) * dy;
            Pt2 p[4] = { {x,y}, {right,y}, {right,top}, {x,top} };
            bool rim[4] = { j == 0, end == nx, j + 1 == ny, i == 0 };
            region_cell(ctx, co, ro->recursion, p, in, rim, fill, &nf, line, &nl);
            i = end - 1;
        }
    }

    size_t n = 0, cap = 2;
    Expr** out = malloc(cap * sizeof(*out));
    if (nf) {
        Expr* style = region_style(ro->style, index, true);
        out[n++] = gfx_style_scope(style, expr_new_function(expr_new_symbol(SYM_List), fill, nf));
    }
    if (nl) {
        Expr* style = region_style(ro->boundary, index, false);
        out[n++] = gfx_style_scope(style, expr_new_function(expr_new_symbol(SYM_List), line, nl));
    }
    free(fill);
    free(line);
    if (mesh) {
        for (int i = 0; i <= nx; i++)
            for (int j = 0; j <= ny; j++)
                mesh[(size_t)i * (ny + 1) + j] = (GfxGridPt){
                    x0 + i * dx, y0 + j * dy, 0.0, grid[(size_t)j * (nx + 1) + i] >= 0.5 };
        gfx_mesh_grid_lines(&ro->mesh, mesh, nx + 1, ny + 1, x0, x1, y0, y1,
                            nx + 1, ny + 1, 2, expr_copy(ro->mesh_style), &out, &n, &cap);
        free(mesh);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), out, n);
    free(out);
    return result;
}

/* ------------------------------------------------------------------ */
/* Contour-level label: Text[level, midpoint_of_first_segment]         */
/* ------------------------------------------------------------------ */

static Expr* make_contour_label(double level, Pt2 a, Pt2 b) {
    /* Format the level value as a short string. */
    char buf[48];
    snprintf(buf, sizeof(buf), "%.4g", level);
    Expr* label = expr_new_string(buf);

    double mx = (a.x + b.x) * 0.5;
    double my = (a.y + b.y) * 0.5;
    Expr* pos[2] = { expr_new_real(mx), expr_new_real(my) };
    Expr* pt = expr_new_function(expr_new_symbol(SYM_List), pos, 2);
    Expr* ta[2] = { label, pt };
    return expr_new_function(expr_new_symbol(SYM_Text), ta, 2);
}

/* ------------------------------------------------------------------ */
/* Main builtin                                                         */
/* ------------------------------------------------------------------ */

static Expr* contour_grid(Expr* res, const RegionOpts* region);

/* True when `key` names a rule in Options[head]. */
static bool region_option_listed(const char* head, const char* key) {
    const Expr* defs = symtab_get_options(head);
    if (!defs || defs->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < defs->data.function.arg_count; i++) {
        const Expr* r = defs->data.function.args[i];
        if (r->type == EXPR_FUNCTION && r->data.function.arg_count == 2
            && region_sym(r->data.function.args[0], key)) return true;
    }
    return false;
}

/* An option RegionPlot honours: its own (Options[RegionPlot], which lists
 * RegionFunction), a Graphics option it passes to the result, or a
 * renderer-level one the other plots also pass through.  ContourPlot's own
 * options (Contours, ContourStyle, ColorFunction, ...) are not among them:
 * the shared grid code would read them and draw nothing differently, so
 * they are reported rather than silently dropped.  A string key is taken as
 * given, as in ListPlot. */
static bool region_option_known(const Expr* key) {
    static const char* const extra[] = {
        "Ticks", "FrameTicksStyle", "ImagePadding", "ImageMargins", "BaseStyle",
        "PlotTheme", "PlotRangeClipping", "Method", "PerformanceGoal",
    };
    if (key->type == EXPR_STRING) return true;
    if (key->type != EXPR_SYMBOL) return false;
    const char* k = key->data.symbol.name;
    if (region_option_listed("RegionPlot", k) || region_option_listed("Graphics", k)) return true;
    for (size_t i = 0; i < sizeof(extra) / sizeof(extra[0]); i++)
        if (strcmp(k, extra[i]) == 0) return true;
    return false;
}

Expr* builtin_regionplot(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;
    /* RegionPlot[ineq], RegionPlot[ineq, x, y] (and with options): the ranges
     * are estimated (RegionPlot`EstimatePlotRange) and plotted over. */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_REGION)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_REGION, "RegionPlot");
        if (!rw) return NULL;
        Expr* out = builtin_regionplot(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 3) return NULL;
    Expr* flat = plot_splice_option_lists(res, 3);
    if (flat) return flat;
    bool list = a[0]->type == EXPR_FUNCTION && region_sym(a[0]->data.function.head, SYM_List);
    if (!list) {
        Expr* rd = plot_redispatch_list_body(res, 2);
        if (rd) return rd;
    }

    Expr* predicates = list ? internal_flatten((Expr*[]){ expr_copy(a[0]) }, 1) : NULL;
    RegionOpts ro = { .recursion = 4, .bodies = list ? predicates->data.function.args : a };
    Expr* result = NULL;
    Expr** args = malloc(argc * sizeof(*args));
    size_t n = 3;
    const char* boundary = SYM_BoundaryStyle;
    for (size_t i = 3; i < argc; i++) {
        if (!is_rule_arg(a[i])) goto done;
        Expr* lhs = a[i]->data.function.args[0];
        Expr* rhs = a[i]->data.function.args[1];
        Expr** slot = NULL;
        if (region_sym(lhs, SYM_PlotStyle)) slot = &ro.style;
        else if (region_sym(lhs, boundary)) slot = &ro.boundary;
        else if (region_sym(lhs, SYM_PlotLegends)) slot = &ro.legends;
        else if (region_sym(lhs, SYM_MeshStyle)) slot = &ro.mesh_style;
        else if (region_sym(lhs, SYM_Mesh)) gfx_mesh_option(rhs, 2, &ro.mesh);
        else if (region_sym(lhs, SYM_MaxRecursion)) {
            if (!gfx_max_recursion(rhs, 4, &ro.recursion)) goto done;
        } else if (region_option_known(lhs)) args[n++] = expr_copy(a[i]);
        else {
            /* Reported and declined, as ListPlot does, rather than carried
             * into the Graphics or ignored. */
            char* ks = expr_to_string(lhs);
            char* cs = expr_to_string(res);
            mth_message("RegionPlot", "optx", "Unknown option %s in %s.",
                        lhs->type == EXPR_STRING ? lhs->data.string : (ks ? ks : "?"),
                        cs ? cs : "?");
            free(ks);
            free(cs);
            goto done;
        }
        if (slot && !*slot) *slot = evaluate(rhs);
    }

    /* If preserves Boolean semantics in both the numeric compiler and
     * the interpreter. A non-Boolean value does not count as true. */
    size_t count = list ? predicates->data.function.arg_count : 1;
    Expr** fields = malloc(count * sizeof(*fields));
    for (size_t i = 0; i < count; i++) {
        Expr* branch[3] = { expr_copy(ro.bodies[i]), expr_new_real(1.0), expr_new_real(0.0) };
        fields[i] = expr_new_function(expr_new_symbol(SYM_If), branch, 3);
    }
    args[0] = expr_new_function(expr_new_symbol(SYM_List), fields, count);
    free(fields);
    args[1] = expr_copy(a[1]);
    args[2] = expr_copy(a[2]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), args, n);
    n = 3;   /* call owns all entries */
    result = contour_grid(call, &ro);
    expr_free(call);

done:
    for (size_t i = 3; i < n; i++) expr_free(args[i]);
    free(args);
    expr_free(predicates);
    expr_free(ro.style);
    expr_free(ro.boundary);
    expr_free(ro.legends);
    expr_free(ro.mesh_style);
    gfx_mesh_free(&ro.mesh);
    return result;
}

Expr* builtin_contourplot(Expr* res) {
    /* ContourPlot[f], ContourPlot[f, x, y] (and with options): the ranges
     * are estimated (ContourPlot`EstimatePlotRange) and plotted over. */
    if (res->data.function.arg_count >= 1 && plot_auto_range_form(res, PR_KIND_CONTOUR)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_CONTOUR, "ContourPlot");
        if (!rw) return NULL;
        Expr* out = contour_grid(rw, NULL);
        expr_free(rw);
        return out;
    }
    return contour_grid(res, NULL);
}

static Expr* contour_grid(Expr* res, const RegionOpts* region) {
    size_t argc = res->data.function.arg_count;
    /* ContourPlot[f, {x, y} \[Element] reg, opts]: contours on a mesh of the
     * region (numerical_calculus/fem.c) */
    if (!region && argc >= 2 && fem_is_region_spec(res->data.function.args[1])) return fem_contourplot(res);
    if (argc < 3) return NULL;

    Expr* body = res->data.function.args[0]; /* f(x,y) — held */

    /* Detect List body: ContourPlot[{eq1, eq2, ...}, {x,...}, {y,...}]
     * (handled as a separate multi-contour code path below). */
    bool is_list_body = (body->type == EXPR_FUNCTION
        && body->data.function.head
        && body->data.function.head->type == EXPR_SYMBOL
        && body->data.function.head->data.symbol.name == SYM_List);

    /* Support equation form: ContourPlot[lhs == rhs, ...]
     * Rewrite as body = lhs - rhs and plot the zero level set.
     * effective_body is non-NULL only when we own it and must free it. */
    Expr* effective_body = NULL;
    bool is_equation = false;
    if (!is_list_body
        && body->type == EXPR_FUNCTION
        && body->data.function.head
        && body->data.function.head->type == EXPR_SYMBOL
        && body->data.function.head->data.symbol.name == SYM_Equal
        && body->data.function.arg_count == 2) {
        is_equation = true;
        Expr* lhs = body->data.function.args[0];
        Expr* rhs = body->data.function.args[1];
        Expr* neg_args[2] = { expr_new_integer(-1), expr_copy(rhs) };
        Expr* neg_rhs = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
        Expr* diff_args[2] = { expr_copy(lhs), neg_rhs };
        effective_body = expr_new_function(expr_new_symbol(SYM_Plus), diff_args, 2);
    }
    Expr* eval_body = effective_body ? effective_body : body;

    /* {x, xmin, xmax} */
    IterSpec xspec;
    if (!iter_spec_parse(res->data.function.args[1], &xspec)) return NULL;
    if (xspec.kind != ITER_KIND_RANGE || !xspec.var) { iter_spec_free(&xspec); return NULL; }
    double xmin, xmax;
    if (!numericize_bound(xspec.imin, &xmin) || !numericize_bound(xspec.imax, &xmax)
        || !(xmin < xmax)) { iter_spec_free(&xspec); return NULL; }

    /* {y, ymin, ymax} */
    IterSpec yspec;
    if (!iter_spec_parse(res->data.function.args[2], &yspec)) {
        iter_spec_free(&xspec); return NULL; }
    if (yspec.kind != ITER_KIND_RANGE || !yspec.var) {
        iter_spec_free(&xspec); iter_spec_free(&yspec); return NULL; }
    double ymin, ymax;
    if (!numericize_bound(yspec.imin, &ymin) || !numericize_bound(yspec.imax, &ymax)
        || !(ymin < ymax)) { iter_spec_free(&xspec); iter_spec_free(&yspec); return NULL; }

    /* Options */
    ContourOpts co;
    Expr** passthrough = NULL;
    size_t pt_count = 0;
    if (!split_contour_options(res, region != NULL, !is_list_body && !is_equation,
                               &co, &passthrough, &pt_count)) {
        iter_spec_free(&xspec); iter_spec_free(&yspec);
        if (effective_body) expr_free(effective_body);
        return NULL; }

    /* Determine shading: Automatic → on if ColorFunction is set */
    bool do_shade = (co.shading == 1) || (co.shading == -1 && co.color_function != NULL);

    int NX = co.plot_points, NY = co.plot_points_y;   /* (NX+1)×(NY+1) points, NX×NY cells */

    /* World-space (scaled) bounds and step sizes.  When no scaling is active
     * these equal the data-space values, so the code below is uniform. */
    scale_domain_clip(co.sf_x, &xmin, &xmax);
    scale_domain_clip(co.sf_y, &ymin, &ymax);
    double u_xmin = scale_apply(co.sf_x, xmin), u_xmax = scale_apply(co.sf_x, xmax);
    double u_ymin = scale_apply(co.sf_y, ymin), u_ymax = scale_apply(co.sf_y, ymax);
    double du_x = (u_xmax - u_xmin) / NX;
    double du_y = (u_ymax - u_ymin) / NY;
    /* Keep legacy names for code that still uses them for data-space work. */
    double dx = (xmax - xmin) / NX;
    double dy = (ymax - ymin) / NY;
    (void)dx; (void)dy; /* suppress unused-variable warning when only world coords used */

    /* Allocate and evaluate the grid. */
    /* A grid past memory (PlotPoints -> 2^32 + 2) aborts with
     * General::nomem rather than being truncated (audit DensityPlot#2). */
    bool grid_ok = mth_alloc2_ok((int64_t)NX + 1, (int64_t)NY + 1, 64);
    double* grid = grid_ok ? malloc(sizeof(double) * (size_t)(NX + 1) * (size_t)(NY + 1)) : NULL;
    if (!grid) {
        iter_spec_free(&xspec); iter_spec_free(&yspec);
        free(co.levels);
        for (size_t i = 0; i < pt_count; i++) expr_free(passthrough[i]);
        free(passthrough);
        if (effective_body) expr_free(effective_body);
        return mth_nomem_abort();
    }

    /* ------------------------------------------------------------------ */
    /* Multi-equation List body: ContourPlot[{eq1, eq2, ...}, ...]        */
    /* Each element is plotted as its own zero-contour with a distinct     */
    /* cycling colour.  Returns early — does not fall through to the       */
    /* single-body path below.                                             */
    /* ------------------------------------------------------------------ */
    if (is_list_body) {
        size_t neq = body->data.function.arg_count;

        /* Muted cycling palette (matches Mathematica's default ContourPlot colours). */
        static const double CLR[5][3] = {
            {0.368, 0.507, 0.710},  /* blue   */
            {0.881, 0.407, 0.341},  /* red    */
            {0.560, 0.692, 0.194},  /* green  */
            {0.728, 0.426, 0.811},  /* purple */
            {0.923, 0.694, 0.122},  /* yellow */
        };

        size_t lprim_cap = region ? neq + 1
            : (neq > 0 ? neq : 1) * (size_t)NX * (size_t)NY * 3 + 16;
        Expr** lprims = malloc(sizeof(Expr*) * lprim_cap);
        size_t lnprim = 0;

#define LENSURE(extra) do { \
    if (lnprim + (extra) >= lprim_cap) { \
        lprim_cap = lprim_cap * 2 + (extra); \
        lprims = realloc(lprims, sizeof(Expr*) * lprim_cap); \
    } \
} while(0)

        for (size_t eq_i = 0; eq_i < neq; eq_i++) {
            Expr* elem = body->data.function.args[eq_i];
            Expr* sub_body = NULL;

            /* Element is lhs == rhs → evaluate lhs - rhs, seek level 0.
             * Any other expression is used verbatim (level 0 of that function). */
            if (elem->type == EXPR_FUNCTION
                && elem->data.function.head
                && elem->data.function.head->type == EXPR_SYMBOL
                && elem->data.function.head->data.symbol.name == SYM_Equal
                && elem->data.function.arg_count == 2) {
                Expr* elhs = elem->data.function.args[0];
                Expr* erhs = elem->data.function.args[1];
                Expr* na[2] = { expr_new_integer(-1), expr_copy(erhs) };
                Expr* nr = expr_new_function(expr_new_symbol(SYM_Times), na, 2);
                Expr* da[2] = { expr_copy(elhs), nr };
                sub_body = expr_new_function(expr_new_symbol(SYM_Plus), da, 2);
            } else {
                sub_body = expr_copy(elem);
            }

            /* Evaluate grid for this element (sample uniformly in world space). */
            GridCtx lctx = { .xvar = xspec.var, .yvar = yspec.var, .body = sub_body, .quiet = region != NULL };
            IterShadow lox = iter_spec_shadow(xspec.var);
            IterShadow loy = iter_spec_shadow(yspec.var);
            lctx.ac = grid_compile(&lctx);
            for (int iy = 0; iy <= NY; iy++) {
                double yj = scale_invert(co.sf_y, u_ymin + iy * du_y);
                for (int ix = 0; ix <= NX; ix++) {
                    double xi = scale_invert(co.sf_x, u_xmin + ix * du_x);
                    double v = eval_at(&lctx, xi, yj);
                    /* RegionPlot: 1 where the point is in the region, which a
                     * RegionFunction restricts further. */
                    if (region) v = region_inside(&co, v, xi, yj) ? 1.0 : 0.0;
                    grid[iy * (NX + 1) + ix] = v;
                }
            }
            /* A Throw / Abort in the predicate replaces the result: build
             * nothing more from a grid whose samples it cut short. */
            if (region && !eval_unwind_pending()) {
                LENSURE(1);
                lprims[lnprim++] = region_primitives(&lctx, &co, region, eq_i, grid,
                                                     u_xmin, u_xmax, u_ymin, u_ymax);
            }
            /* the sign changes across a pole, which are not the curve */
            unsigned char* poles = NULL;
            double zero_level = 0.0;
            if (!region && !eval_unwind_pending()) {
                PoleScan P = { &lctx, grid, NX, NY, u_xmin, du_x, u_ymin, du_y, co.sf_x, co.sf_y };
                bool user_levels = co.levels && co.n_levels > 0;
                poles = contour_pole_edges(&P, user_levels ? co.levels : &zero_level,
                                           user_levels ? co.n_levels : 1);
            }
            autocompiled_free(lctx.ac);
            iter_spec_restore(xspec.var, lox);
            iter_spec_restore(yspec.var, loy);
            expr_free(sub_body);
            if (region) continue;

            /* Emit colour directive for this equation. */
            const double* clr = CLR[eq_i % 5];
            Expr* ca[3] = { expr_new_real(clr[0]), expr_new_real(clr[1]),
                             expr_new_real(clr[2]) };
            LENSURE(1);
            lprims[lnprim++] = expr_new_function(expr_new_symbol(SYM_RGBColor), ca, 3);

            /* Determine contour levels for this element:
             * user-specified Contours override; otherwise single level at 0. */
            double  zero_lv  = 0.0;
            double* sub_lvs  = (co.levels && co.n_levels > 0) ? co.levels : &zero_lv;
            size_t  sub_nl   = (co.levels && co.n_levels > 0) ? co.n_levels : 1;

            /* Marching squares (cell corners in world space). */
            for (size_t li = 0; li < sub_nl; li++) {
                double level = sub_lvs[li];
                for (int iy = 0; iy < NY; iy++) {
                    double wy0 = u_ymin + iy * du_y;
                    for (int ix = 0; ix < NX; ix++) {
                        double wx0 = u_xmin + ix * du_x;
                        double v00 = grid[ iy      * (NX + 1) + ix    ];
                        double v10 = grid[ iy      * (NX + 1) + ix + 1];
                        double v11 = grid[(iy + 1) * (NX + 1) + ix + 1];
                        double v01 = grid[(iy + 1) * (NX + 1) + ix    ];
                        LENSURE(4);
                        cell_march(lprims, &lnprim, wx0, wy0, du_x, du_y,
                                   v00, v10, v11, v01, level, cell_reject(poles, NX, NY, ix, iy));
                    }
                }
            }
            free(poles);
        }

#undef LENSURE

        free(grid);
        free(co.levels);

        /* Embed PlotRange if not already in passthrough (world coords). */
        {
            bool have_pr = false;
            for (size_t i = 0; i < pt_count; i++) {
                const Expr* e = passthrough[i];
                if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
                    && e->data.function.args[0]->type == EXPR_SYMBOL
                    && e->data.function.args[0]->data.symbol.name == SYM_PlotRange)
                { have_pr = true; break; }
            }
            if (!have_pr) {
                passthrough = realloc(passthrough, sizeof(Expr*) * (pt_count + 1));
                Expr* xr[2] = { expr_new_real(u_xmin), expr_new_real(u_xmax) };
                Expr* yr[2] = { expr_new_real(u_ymin), expr_new_real(u_ymax) };
                Expr* xrng = expr_new_function(expr_new_symbol(SYM_List), xr, 2);
                Expr* yrng = expr_new_function(expr_new_symbol(SYM_List), yr, 2);
                Expr* rl[2] = { xrng, yrng };
                Expr* pr   = expr_new_function(expr_new_symbol(SYM_List), rl, 2);
                Expr* ra[2] = { expr_new_symbol(SYM_PlotRange), pr };
                passthrough[pt_count++] =
                    expr_new_function(expr_new_symbol(SYM_Rule), ra, 2);
            }
        }

        emit_scaling_meta(co.sf_x, co.sf_y, &passthrough, &pt_count);

        /* PlotLegends -> Automatic: one swatch per equation. */
        if (region && neq > 0) {
            Expr* legend = build_legend_meta_styled(region->legends, region->bodies,
                                                     neq, NULL, region->style);
            if (legend) {
                passthrough = realloc(passthrough, sizeof(Expr*) * (pt_count + 1));
                passthrough[pt_count++] = legend;
            }
        } else if (co.show_legend && neq > 0) {
            Expr** entries = malloc(sizeof(Expr*) * neq);
            for (size_t eq_i = 0; eq_i < neq; eq_i++) {
                const double* clr = CLR[eq_i % 5];
                Expr* ca[3] = { expr_new_real(clr[0]), expr_new_real(clr[1]),
                                 expr_new_real(clr[2]) };
                Expr* color = expr_new_function(expr_new_symbol(SYM_RGBColor), ca, 3);
                char lbuf[32];
                snprintf(lbuf, sizeof(lbuf), "%zu", eq_i + 1);
                Expr* en[2] = { color, expr_new_string(lbuf) };
                entries[eq_i] = expr_new_function(expr_new_symbol(SYM_List), en, 2);
            }
            Expr* legend_meta = expr_new_function(
                expr_new_symbol(SYM_PlotLegendData), entries, neq);
            free(entries);
            passthrough = realloc(passthrough, sizeof(Expr*) * (pt_count + 1));
            passthrough[pt_count++] = legend_meta;
        }

        Expr* plist = expr_new_function(expr_new_symbol(SYM_List), lprims, lnprim);
        free(lprims);

        size_t gargc = 1 + pt_count;
        Expr** gargs = malloc(sizeof(Expr*) * gargc);
        gargs[0] = plist;
        for (size_t i = 0; i < pt_count; i++) gargs[1 + i] = passthrough[i];
        free(passthrough);

        Expr* graphics = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, gargc);
        free(gargs);

        iter_spec_free(&xspec);
        iter_spec_free(&yspec);
        /* effective_body is always NULL for list bodies. */
        return graphics;
    }

    /* For equation bodies, default to a single contour at level 0.
     * The user can still override with an explicit Contours option. */
    if (is_equation && !co.contours_set) {
        free(co.levels);
        co.levels = malloc(sizeof(double));
        if (co.levels) { co.levels[0] = 0.0; co.n_levels = 1; }
    }

    GridCtx ctx = { .xvar = xspec.var, .yvar = yspec.var, .body = eval_body, .quiet = region != NULL };
    IterShadow old_x = iter_spec_shadow(xspec.var);
    IterShadow old_y = iter_spec_shadow(yspec.var);
    ctx.ac = grid_compile(&ctx);

    double zmin = 1e300, zmax = -1e300;
    for (int iy = 0; iy <= NY; iy++) {
        double yj = scale_invert(co.sf_y, u_ymin + iy * du_y);
        for (int ix = 0; ix <= NX; ix++) {
            double xi = scale_invert(co.sf_x, u_xmin + ix * du_x);
            double v = eval_at(&ctx, xi, yj);
            grid[iy * (NX + 1) + ix] = v;
            if (isfinite(v)) {
                if (v < zmin) zmin = v;
                if (v > zmax) zmax = v;
            }
        }
    }

    iter_spec_restore(xspec.var, old_x);
    iter_spec_restore(yspec.var, old_y);
    /* (ctx.ac is kept for the pole scan before the marching) */

    if (co.height_range) { zmin = co.zlo; zmax = co.zhi; }

    /* Build the contour levels. */
    double* levels;
    size_t n_levels;
    bool levels_owned = false;
    if (co.levels) {
        /* an explicit list -- Contours -> {} (or 0) draws none (audit ContourPlot#2) */
        levels = co.levels;
        n_levels = co.n_levels;
    } else if (!co.contours_set) {
        /* Use round interior levels. A 1/2/5 step spans at most twice
         * the requested number of intervals. Bound the loop even if
         * a large offset makes adjacent doubles indistinguishable. */
        double step = gfx_nice_step(zmax - zmin, co.n_contours);
        int cap = 2 * co.n_contours;
        levels = malloc(sizeof(double) * (size_t)cap);
        levels_owned = true;
        n_levels = 0;
        if (isfinite(step) && step > 0 && zmin < zmax) {
            double first = floor(zmin / step);
            for (int i = 1; i <= cap; i++) {
                double v = (first + i) * step;
                if (v >= zmax) break;
                if (v > zmin && (!n_levels || v > levels[n_levels - 1])) levels[n_levels++] = v;
            }
        }
    } else {
        /* An explicit count still requests equally spaced levels. */
        int nc = co.n_contours;
        levels = malloc(sizeof(double) * (size_t)nc);
        levels_owned = true;
        n_levels = (size_t)nc;
        double zspan = (zmax > zmin) ? (zmax - zmin) : 1.0;
        for (int k = 0; k < nc; k++)
            levels[k] = zmin + (k + 1) * zspan / (nc + 1);
    }

    /* Generous upper bound on primitive count:
     *   shading:       N*N rectangles × 2 (color + Rectangle)
     *   per level:     N*N cells × 2 segments + colour + optional label
     *   scale bar:     not used here
     */
    size_t prim_cap = (size_t)NX * NY * 2 + n_levels * ((size_t)NX * NY * 3 + 4) + 8;
    Expr** prims = malloc(sizeof(Expr*) * prim_cap);
    size_t nprim = 0;

#define ENSURE_CAP(extra) do { \
    if (nprim + (extra) >= prim_cap) { \
        prim_cap = prim_cap * 2 + (extra); \
        prims = realloc(prims, sizeof(Expr*) * prim_cap); \
    } \
} while(0)

    /* ---- Shading: colour each grid cell ---- */
    if (do_shade) {
        double zspan = (zmax > zmin) ? (zmax - zmin) : 1.0;
        for (int iy = 0; iy < NY; iy++) {
            double wy0 = u_ymin + iy * du_y;
            for (int ix = 0; ix < NX; ix++) {
                double wx0 = u_xmin + ix * du_x;
                double v00 = grid[iy       * (NX + 1) + ix    ];
                double v10 = grid[iy       * (NX + 1) + ix + 1];
                double v11 = grid[(iy + 1) * (NX + 1) + ix + 1];
                double v01 = grid[(iy + 1) * (NX + 1) + ix    ];

                /* Skip cells with any NaN corner. */
                if (!isfinite(v00) || !isfinite(v10) || !isfinite(v11) || !isfinite(v01))
                    continue;

                /* RegionFunction checked at original (data-space) cell centre. */
                double cx = scale_invert(co.sf_x, wx0 + du_x * 0.5);
                double cy = scale_invert(co.sf_y, wy0 + du_y * 0.5);
                if (co.region_function && !eval_region(co.region_function, cx, cy))
                    continue;

                double avg = (v00 + v10 + v11 + v01) * 0.25;
                if (co.height_range && (avg < zmin || avg > zmax)) continue;
                double t = co.color_function_scaling
                    ? (avg - zmin) / zspan : avg;
                t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);

                ENSURE_CAP(2);
                prims[nprim++] = contour_color(co.color_function, t, cx, cy);

                /* Rectangle corners in world space. The far corner overlaps one
                 * full cell into the +x/+y neighbours (drawn later, so they
                 * overdraw the overlap and each cell still shows its own colour),
                 * clamped at the plot edges — closes the sub-pixel seams that
                 * otherwise leave the background showing between adjacent fills. */
                double wx1 = wx0 + 2.0 * du_x; if (wx1 > u_xmax) wx1 = u_xmax;
                double wy1 = wy0 + 2.0 * du_y; if (wy1 > u_ymax) wy1 = u_ymax;
                Expr* p1[2] = { expr_new_real(wx0), expr_new_real(wy0) };
                Expr* p2[2] = { expr_new_real(wx1), expr_new_real(wy1) };
                Expr* ra[2] = {
                    expr_new_function(expr_new_symbol(SYM_List), p1, 2),
                    expr_new_function(expr_new_symbol(SYM_List), p2, 2),
                };
                prims[nprim++] = expr_new_function(expr_new_symbol(SYM_Rectangle), ra, 2);
            }
        }
        /* Restore full opacity / reset colour for contour lines drawn next. */
        ENSURE_CAP(1);
        Expr* op_arg[1] = { expr_new_integer(1) };
        prims[nprim++] = expr_new_function(expr_new_symbol(SYM_Opacity), op_arg, 1);
    }

    /* ---- Contour lines ---- */
    if (!co.contour_style_none) {
        bool have_custom_style = (co.contour_style != NULL);
        /* If a single style was given, emit it once before all levels. */
        if (have_custom_style && !(co.contour_style->type == EXPR_FUNCTION
              && co.contour_style->data.function.head
              && co.contour_style->data.function.head->type == EXPR_SYMBOL
              && co.contour_style->data.function.head->data.symbol.name == SYM_List)) {
            ENSURE_CAP(2);
            prims[nprim++] = evaluate(co.contour_style);
        }

        double zspan = (zmax > zmin) ? (zmax - zmin) : 1.0;

        /* The sign changes across a pole are not contours (y == x + 1/x
         * across x = 0).  An equation's single level is always scanned; the
         * levels of a function only when it compiled -- an interpreted body
         * would pay a bisection per crossing edge per level. */
        unsigned char* poles = NULL;
        if ((is_equation || ctx.ac) && !eval_unwind_pending()) {
            IterShadow px = iter_spec_shadow(xspec.var);
            IterShadow py = iter_spec_shadow(yspec.var);
            PoleScan P = { &ctx, grid, NX, NY, u_xmin, du_x, u_ymin, du_y, co.sf_x, co.sf_y };
            poles = contour_pole_edges(&P, levels, n_levels);
            iter_spec_restore(xspec.var, px);
            iter_spec_restore(yspec.var, py);
        }

        for (size_t li = 0; li < n_levels; li++) {
            double level = levels[li];
            if (co.height_range && (level < zmin || level > zmax)) continue;

            /* Per-level colour: from ContourStyle list or auto thermal. */
            if (have_custom_style
                && co.contour_style->type == EXPR_FUNCTION
                && co.contour_style->data.function.head
                && co.contour_style->data.function.head->type == EXPR_SYMBOL
                && co.contour_style->data.function.head->data.symbol.name == SYM_List) {
                /* Cycle through the list. */
                size_t list_len = co.contour_style->data.function.arg_count;
                if (list_len > 0) {
                    ENSURE_CAP(1);
                    prims[nprim++] = evaluate(
                        expr_copy(co.contour_style->data.function.args[li % list_len]));
                }
            } else if (!have_custom_style) {
                /* Auto: colour the lines by level height (dark lines over light shading). */
                double t = co.color_function_scaling
                    ? (level - zmin) / zspan : level;
                t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
                ENSURE_CAP(2);
                /* Draw slightly darkened version of the shading colour, or
                 * plain dark gray when not shading. */
                if (do_shade) {
                    double rv, gv, bv;
                    default_ramp_rgb(t, &rv, &gv, &bv);
                    rv *= 0.6; gv *= 0.6; bv *= 0.6;
                    Expr* ca[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
                    prims[nprim++] = expr_new_function(expr_new_symbol(SYM_RGBColor), ca, 3);
                } else {
                    /* Coloured lines matching the default palette — nice for plain contour. */
                    double rv, gv, bv;
                    default_ramp_rgb(t, &rv, &gv, &bv);
                    Expr* ca[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
                    prims[nprim++] = expr_new_function(expr_new_symbol(SYM_RGBColor), ca, 3);
                }
            }

            /* Marching squares over every cell (world-space coords). */
            bool label_done = false;
            for (int iy = 0; iy < NY; iy++) {
                double wy0 = u_ymin + iy * du_y;
                for (int ix = 0; ix < NX; ix++) {
                    double wx0 = u_xmin + ix * du_x;
                    double v00 = grid[iy       * (NX + 1) + ix    ];
                    double v10 = grid[iy       * (NX + 1) + ix + 1];
                    double v11 = grid[(iy + 1) * (NX + 1) + ix + 1];
                    double v01 = grid[(iy + 1) * (NX + 1) + ix    ];

                    ENSURE_CAP(4);
                    size_t before = nprim;
                    cell_march(prims, &nprim, wx0, wy0, du_x, du_y, v00, v10, v11, v01, level,
                               cell_reject(poles, NX, NY, ix, iy));

                    /* Capture first segment for the label. */
                    if (co.contour_labels && !label_done && nprim > before) {
                        /* The first emitted segment is a Line[{{x1,y1},{x2,y2}}]; decode it. */
                        Expr* seg = prims[before];
                        if (seg && seg->type == EXPR_FUNCTION
                            && seg->data.function.arg_count == 1
                            && seg->data.function.args[0]->type == EXPR_FUNCTION
                            && seg->data.function.args[0]->data.function.arg_count == 2) {
                            Expr* plist = seg->data.function.args[0];
                            Expr* pa = plist->data.function.args[0];
                            Expr* pb = plist->data.function.args[1];
                            Pt2 a = { 0, 0 }, b = { 0, 0 };
                            if (pa->data.function.arg_count == 2) {
                                expr_to_real_double(pa->data.function.args[0], &a.x);
                                expr_to_real_double(pa->data.function.args[1], &a.y);
                            }
                            if (pb->data.function.arg_count == 2) {
                                expr_to_real_double(pb->data.function.args[0], &b.x);
                                expr_to_real_double(pb->data.function.args[1], &b.y);
                            }
                            ENSURE_CAP(1);
                            prims[nprim++] = make_contour_label(level, a, b);
                            label_done = true;
                        }
                    }
                }
            }
        }
        free(poles);
    }

    autocompiled_free(ctx.ac);
    free(grid);
    if (levels_owned) free(levels);
    free(co.levels);

    /* Always embed an explicit PlotRange so the renderer uses the user's
     * domain, matching the behaviour of StreamPlot and Plot3D.
     * Use world (scaled) coords so the renderer maps correctly. */
    {
        bool have_pr = false;
        for (size_t i = 0; i < pt_count; i++) {
            const Expr* e = passthrough[i];
            if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
                && e->data.function.args[0]->type == EXPR_SYMBOL
                && e->data.function.args[0]->data.symbol.name == SYM_PlotRange)
                { have_pr = true; break; }
        }
        if (!have_pr) {
            passthrough = realloc(passthrough, sizeof(Expr*) * (pt_count + 1));
            Expr* xr[2] = { expr_new_real(u_xmin), expr_new_real(u_xmax) };
            Expr* yr[2] = { expr_new_real(u_ymin), expr_new_real(u_ymax) };
            Expr* xrange = expr_new_function(expr_new_symbol(SYM_List), xr, 2);
            Expr* yrange = expr_new_function(expr_new_symbol(SYM_List), yr, 2);
            Expr* rlist[2] = { xrange, yrange };
            Expr* pr = expr_new_function(expr_new_symbol(SYM_List), rlist, 2);
            Expr* ra[2] = { expr_new_symbol(SYM_PlotRange), pr };
            passthrough[pt_count++] = expr_new_function(expr_new_symbol(SYM_Rule), ra, 2);
        }
    }

    emit_scaling_meta(co.sf_x, co.sf_y, &passthrough, &pt_count);

    /* PlotLegends -> Automatic: embed a $StreamColorBar[zmin, zmax] metadata
     * node so the renderer draws a vertical colour-scale bar. */
    if (co.show_legend) {
        double bar_lo = isfinite(zmin) ? zmin : 0.0;
        double bar_hi = isfinite(zmax) ? zmax : 1.0;
        if (bar_lo == bar_hi) bar_hi = bar_lo + 1.0;
        passthrough = realloc(passthrough, sizeof(Expr*) * (pt_count + 1));
        Expr* cfn_copy = co.color_function
                         ? expr_copy(co.color_function)
                         : expr_new_symbol(SYM_Automatic);
        Expr* cb_args[3] = { expr_new_real(bar_lo), expr_new_real(bar_hi), cfn_copy };
        passthrough[pt_count++] =
            expr_new_function(expr_new_symbol(SYM_StreamColorBar), cb_args, 3);
    }

    Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, nprim);
    free(prims);

    size_t gargc = 1 + pt_count;
    Expr** gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = prim_list;
    for (size_t i = 0; i < pt_count; i++) gargs[1 + i] = passthrough[i];
    free(passthrough);

    Expr* graphics = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, gargc);
    free(gargs);

    iter_spec_free(&xspec);
    iter_spec_free(&yspec);
    if (effective_body) expr_free(effective_body);
    return graphics;
}
