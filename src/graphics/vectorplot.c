/* vectorplot.c — VectorPlot[{vx, vy}, {x,xmin,xmax}, {y,ymin,ymax}, opts...]
 *
 * Draws a grid of arrows showing the direction (and optionally magnitude) of
 * the 2-D vector field {vx, vy}. Returns a Graphics[...] object auto-
 * displayed by the REPL.
 *
 * VectorPlot is HoldAll: vx, vy, and the iterator specs are held unevaluated
 * until x and y are bound to numeric values (same semantics as ContourPlot).
 *
 * Options:
 *   VectorPoints    integer n → n × n grid (default 15); {nx, ny} → nx × ny;
 *                   Automatic = 15
 *   VectorScale     Automatic: normalise all arrows to equal display length
 *                   None:      proportional to magnitude
 *                   real f:    arrow length = f × grid_spacing
 *   VectorStyle     style directive(s) applied to all arrows
 *   ColorFunction   f[vx,vy,speed,x,y] (or fewer args) → color, or "Rainbow"
 *   ColorFunctionScaling  True (default): normalise speed to [0,1]
 *   RegionFunction  f[x,y] mask: skip grid points outside the region
 *   Standard Graphics options pass through (Axes, AspectRatio→1, Frame, …) */

#include "vectorplot.h"
#include "plotrange.h"
#include "plot_common.h"
#include "compile/autocompile.h"   /* machine fast path for the field components */
#include "iter.h"
#include "common.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- options ---- */

typedef enum { VS_AUTOMATIC, VS_NONE, VS_FRACTION } VecScaleMode;

typedef struct {
    int          vector_points;    /* grid points along x */
    int          vector_points_y;  /* grid points along y */
    VecScaleMode scale_mode;
    double       scale_frac;       /* VS_FRACTION only */
    Expr*        vector_style;     /* borrowed; NULL = default palette */
    Expr*        color_function;   /* borrowed; NULL = none */
    bool         color_function_scaling;
    Expr*        region_function;  /* borrowed; NULL = none */
    ScaleFnType  sf_x, sf_y;      /* ScalingFunctions */
} VecOpts;

static bool split_vector_options(Expr* res, VecOpts* o,
                                  Expr*** pt_out, size_t* pt_n_out) {
    o->vector_points          = 15;
    o->vector_points_y        = 15;
    o->scale_mode             = VS_AUTOMATIC;
    o->scale_frac             = 0.5;
    o->vector_style           = NULL;
    o->color_function         = NULL;
    o->color_function_scaling = true;
    o->region_function        = NULL;
    o->sf_x                   = SF_NONE;
    o->sf_y                   = SF_NONE;

    size_t argc = res->data.function.arg_count;
    size_t cap  = (argc > 3 ? argc - 3 : 0) + 4;
    Expr** pt   = malloc(sizeof(Expr*) * cap);
    size_t n    = 0;
    bool have_axes = false, have_aspect = false, have_frame = false;

#define VP_FAIL() do { free(pt); return false; } while(0)

    for (size_t i = 3; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) VP_FAIL();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_VectorPoints) {
            Expr* v = evaluate(rhs);
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) {
                o->vector_points = o->vector_points_y = 15; expr_free(v);
            } else if (head_is(v, SYM_List) && v->data.function.arg_count == 2) {
                /* VectorPoints -> {nx, ny} (audit VectorPlot#4) */
                const Expr* a = v->data.function.args[0];
                const Expr* b = v->data.function.args[1];
                bool ok = a->type == EXPR_INTEGER && b->type == EXPR_INTEGER
                          && a->data.integer >= 1 && b->data.integer >= 1
                          && a->data.integer <= 4096 && b->data.integer <= 4096;
                if (ok) {
                    o->vector_points = (int)a->data.integer;
                    o->vector_points_y = (int)b->data.integer;
                }
                expr_free(v);
                if (!ok) VP_FAIL();
            } else {
                long lv;
                expr_free(v);
                if (!parse_long_value(rhs, &lv) || lv < 1 || lv > 4096) VP_FAIL();
                o->vector_points = o->vector_points_y = (int)lv;
            }
        } else if (name == SYM_VectorScale) {
            Expr* v = evaluate(rhs);
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) {
                o->scale_mode = VS_AUTOMATIC;
            } else if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) {
                o->scale_mode = VS_NONE;
            } else {
                double f;
                if (expr_to_real_double(v, &f) && f > 0.0) {
                    o->scale_mode  = VS_FRACTION;
                    o->scale_frac  = f;
                } else {
                    o->scale_mode = VS_AUTOMATIC;
                }
            }
            expr_free(v);
        } else if (name == SYM_VectorStyle) {
            o->vector_style = rhs;   /* borrowed */
        } else if (name == SYM_ColorFunction) {
            o->color_function = rhs; /* borrowed */
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            o->color_function_scaling = !(v->type == EXPR_SYMBOL
                                          && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_RegionFunction) {
            o->region_function = rhs; /* borrowed */
        } else if (name == SYM_ScalingFunctions) {
            Expr* v = evaluate(rhs);
            parse_scaling_functions(v, &o->sf_x, &o->sf_y);
            expr_free(v);
        } else {
            if (name == SYM_Axes)        have_axes   = true;
            if (name == SYM_AspectRatio) have_aspect = true;
            if (name == SYM_Frame
                && !(rhs->type == EXPR_SYMBOL
                     && (rhs->data.symbol.name == SYM_False
                         || rhs->data.symbol.name == SYM_None)))
                have_frame = true;
            Expr* val  = evaluate(rhs);
            Expr* a[2] = { expr_copy(lhs), val };
            pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    if (!have_axes && !have_frame) {
        Expr* fa[2] = { expr_new_symbol(SYM_Frame), expr_new_symbol(SYM_True) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), fa, 2);
        Expr* aa[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_False) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), aa, 2);
    } else if (!have_axes) {
        Expr* aa[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_False) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), aa, 2);
    }
    if (!have_aspect) {
        Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), expr_new_integer(1) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }

    *pt_out   = pt;
    *pt_n_out = n;
    return true;
#undef VP_FAIL
}

/* ---- vector field evaluation at (x,y) ---- */

typedef struct { double vx, vy; bool ok; } Vec2;

/* Both field components compiled as f(x, y), or both NULL.  All-or-nothing: a
 * single interpreted component still costs the evaluator round-trip the fast
 * path exists to remove. */
typedef struct { AutoCompiled *x, *y; } VpField;

static VpField vp_compile(Expr* xvar, Expr* yvar, Expr* vx_body, Expr* vy_body) {
    const Expr* vars[2] = { xvar, yvar };
    VpField f;
    f.x = autocompile_new(vx_body, vars, 2);
    f.y = f.x ? autocompile_new(vy_body, vars, 2) : NULL;
    if (!f.y) { autocompiled_free(f.x); f.x = NULL; }
    return f;
}

static void vp_field_free(VpField* f) {
    autocompiled_free(f->x); f->x = NULL;
    autocompiled_free(f->y); f->y = NULL;
}

static Vec2 vp_eval(const VpField* f, Expr* xvar, Expr* yvar,
                     Expr* vx_body, Expr* vy_body,
                     double x, double y) {
    if (f->x) {
        double in[2] = { x, y }, vx_val, vy_val;
        if (plot_sample_compiled(f->x, in, &vx_val) && isfinite(vx_val)
            && plot_sample_compiled(f->y, in, &vy_val) && isfinite(vy_val))
            return (Vec2){ vx_val, vy_val, true };
        /* Fall through: a component that declines may still have a real value
         * the interpreter can produce. */
    }
    Expr* xv = expr_new_real(x);
    Expr* yv = expr_new_real(y);
    symtab_add_own_value(xvar->data.symbol.name, xvar, xv);
    symtab_add_own_value(yvar->data.symbol.name, yvar, yv);

    Expr* rvx = evaluate(vx_body);
    Expr* rvy = evaluate(vy_body);
    double vx_val = 0.0, vy_val = 0.0;
    bool ok = plot_sample_real(rvx, &vx_val)
           && plot_sample_real(rvy, &vy_val);
    expr_free(rvx); expr_free(rvy);
    expr_free(xv); expr_free(yv);
    return (Vec2){ vx_val, vy_val, ok };
}

/* ---- arrow color ---- */

static bool is_color_head_vp(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_RGBColor || h == SYM_GrayLevel || h == SYM_Hue || h == SYM_CMYKColor;
}

/* speed_norm is pre-normalised [0,1]; raw_vx/vy/speed are used when the
 * ColorFunction wants physical values. */
/* The reference's arguments f[x, y, vx, vy, n] (each scaled to [0, 1] under ColorFunctionScaling),
 * passed in `five`; NULL skips that form. */
static Expr* vp_color(Expr* cfn, double speed_norm,
                       double vx, double vy, double speed, const double* five) {
    if (!cfn) {
        /* Default: Viridis ramp based on speed. */
        double r, g, b;
        default_ramp_rgb(speed_norm, &r, &g, &b);
        Expr* a[3] = { expr_new_real(r), expr_new_real(g), expr_new_real(b) };
        return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
    }
    if (cfn->type == EXPR_STRING) {
        Expr* c = named_color_ramp(cfn->data.string, speed_norm);
        if (c) return c;
    }
    /* f[x, y, vx, vy, n] first (audit VectorPlot#1), then the older f[vx, vy, speed] and
     * f[speed_norm] forms. */
    if (five) {
        Expr* fa[5];
        for (int i = 0; i < 5; i++) fa[i] = expr_new_real(five[i]);
        Expr* call = expr_new_function(expr_copy(cfn), fa, 5);
        Expr* r = evaluate(call);
        expr_free(call);
        if (is_color_head_vp(r)) return r;
        expr_free(r);
    }
    static const int arities[] = { 3, 1 };
    for (size_t ai = 0; ai < 2; ai++) {
        int ar = arities[ai];
        Expr** fargs = malloc(sizeof(Expr*) * (size_t)ar);
        if (ar == 3) {
            fargs[0] = expr_new_real(vx);
            fargs[1] = expr_new_real(vy);
            fargs[2] = expr_new_real(speed);
        } else {
            fargs[0] = expr_new_real(speed_norm);
        }
        Expr* call = expr_new_function(expr_copy(cfn), fargs, (size_t)ar);
        free(fargs);
        Expr* r = evaluate(call);
        expr_free(call);
        if (is_color_head_vp(r)) return r;
        expr_free(r);
    }
    /* Fallback: mid-gray. */
    Expr* ga[1] = { expr_new_real(0.5) };
    return expr_new_function(expr_new_symbol(SYM_GrayLevel), ga, 1);
}

/* ---- main builtin ---- */

Expr* builtin_vectorplot(Expr* res) {
    size_t argc = res->data.function.arg_count;
    /* VectorPlot[{vx, vy}], VectorPlot[{vx, vy}, x, y] (and with options):
     * the ranges are estimated (VectorPlot`EstimatePlotRange, the phase
     * portrait's window). */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_VECTOR)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_VECTOR, "VectorPlot");
        if (!rw) return NULL;
        Expr* out = builtin_vectorplot(rw);
        expr_free(rw);
        return out;
    }
    /* VectorPlot[{vx, vy}, {x, xmin, xmax}, {y, ymin, ymax}] is the base form
     * (three arguments); options follow. */
    if (argc < 3) return NULL;

    /* A field given as a symbol or a call that evaluates to {vx, vy}
     * (audit StreamPlot#1, VectorPlot#2). */
    if (!(res->data.function.args[0]->type == EXPR_FUNCTION && res->data.function.args[0]->data.function.head->type == EXPR_SYMBOL && res->data.function.args[0]->data.function.head->data.symbol.name == SYM_List)) {
        Expr* rd = plot_redispatch_list_body(res, 2);
        if (rd) return rd;
    }

    /* args[0] must be a List[vx_body, vy_body] */
    Expr* field = res->data.function.args[0];
    if (!field || field->type != EXPR_FUNCTION
        || field->data.function.head->type != EXPR_SYMBOL
        || field->data.function.head->data.symbol.name != SYM_List
        || field->data.function.arg_count != 2)
        return NULL;

    Expr* vx_body = field->data.function.args[0];  /* held */
    Expr* vy_body = field->data.function.args[1];  /* held */

    IterSpec xspec;
    if (!iter_spec_parse(res->data.function.args[1], &xspec)) return NULL;
    if (xspec.kind != ITER_KIND_RANGE || !xspec.var) { iter_spec_free(&xspec); return NULL; }
    double xmin, xmax;
    if (!numericize_bound(xspec.imin, &xmin) || !numericize_bound(xspec.imax, &xmax)
        || !(xmin < xmax)) { iter_spec_free(&xspec); return NULL; }

    IterSpec yspec;
    if (!iter_spec_parse(res->data.function.args[2], &yspec)) {
        iter_spec_free(&xspec); return NULL; }
    if (yspec.kind != ITER_KIND_RANGE || !yspec.var) {
        iter_spec_free(&xspec); iter_spec_free(&yspec); return NULL; }
    double ymin, ymax;
    if (!numericize_bound(yspec.imin, &ymin) || !numericize_bound(yspec.imax, &ymax)
        || !(ymin < ymax)) { iter_spec_free(&xspec); iter_spec_free(&yspec); return NULL; }

    VecOpts opts;
    Expr** pt = NULL; size_t pt_n = 0;
    if (!split_vector_options(res, &opts, &pt, &pt_n)) {
        iter_spec_free(&xspec); iter_spec_free(&yspec); return NULL; }

    int    N   = opts.vector_points;     /* along x */
    int    NY  = opts.vector_points_y;   /* along y */

    /* For ScalingFunctions, sample uniformly in scaled (world) space so the
     * grid is evenly spaced on-screen.  u*/
    scale_domain_clip(opts.sf_x, &xmin, &xmax);
    scale_domain_clip(opts.sf_y, &ymin, &ymax);
    double u_xmin = scale_apply(opts.sf_x, xmin), u_xmax = scale_apply(opts.sf_x, xmax);
    double u_ymin = scale_apply(opts.sf_y, ymin), u_ymax = scale_apply(opts.sf_y, ymax);
    double du_x = (u_xmax - u_xmin) / (N - 1 > 0 ? N - 1 : 1);
    double du_y = (u_ymax - u_ymin) / (NY - 1 > 0 ? NY - 1 : 1);

    /* Evaluate the field on an N×N grid; collect vectors. */
    typedef struct { double wx, wy, vx, vy; } Arrow;  /* wx/wy are WORLD coords */
    Arrow* arrows  = malloc(sizeof(Arrow) * (size_t)N * (size_t)NY);
    size_t n_arr   = 0;
    double spd_max = 0.0;

    IterShadow old_x = iter_spec_shadow(xspec.var);
    IterShadow old_y = iter_spec_shadow(yspec.var);
    VpField vfield = vp_compile(xspec.var, yspec.var, vx_body, vy_body);

    for (int iy = 0; iy < NY; iy++) {
        double wy = u_ymin + iy * du_y;           /* world y */
        double y  = scale_invert(opts.sf_y, wy);  /* data y  */
        for (int ix = 0; ix < N; ix++) {
            double wx = u_xmin + ix * du_x;
            double x  = scale_invert(opts.sf_x, wx);
            if (opts.region_function && !eval_region(opts.region_function, x, y)) continue;
            Vec2 v = vp_eval(&vfield, xspec.var, yspec.var, vx_body, vy_body, x, y);
            if (!v.ok) continue;
            /* Apply Jacobian of the scaling transform to arrow direction so it
             * points correctly in world (rendered) coordinates.
             * For SF_LOG:  d(ln x)/dx = 1/x  →  world_vx = data_vx / x.
             * For SF_NONE: identity.  Division-by-zero guarded via |x| > 1e-12. */
            double world_vx = v.vx, world_vy = v.vy;
            if (opts.sf_x != SF_NONE && fabs(x) > 1e-12) {
                /* finite-difference approximation of the Jacobian */
                double wx2 = scale_apply(opts.sf_x, x + v.vx * 1e-6);
                world_vx = (wx2 - wx) / 1e-6;
            }
            if (opts.sf_y != SF_NONE && fabs(y) > 1e-12) {
                double wy2 = scale_apply(opts.sf_y, y + v.vy * 1e-6);
                world_vy = (wy2 - wy) / 1e-6;
            }
            double spd = sqrt(world_vx * world_vx + world_vy * world_vy);
            if (spd > spd_max) spd_max = spd;
            arrows[n_arr++] = (Arrow){ wx, wy, world_vx, world_vy };
        }
    }

    vp_field_free(&vfield);
    iter_spec_restore(xspec.var, old_x);
    iter_spec_restore(yspec.var, old_y);

    /* World axis ranges — needed for screen-normalised sizing. */
    double wu_x = u_xmax - u_xmin;
    double wu_y = u_ymax - u_ymin;
    if (wu_x <= 0.0) wu_x = 1.0;
    if (wu_y <= 0.0) wu_y = 1.0;

    /* Compute screen-normalised speed max for VS_NONE proportional arrows.
     * Screen-normalised speed = |(vx/wu_x, vy/wu_y)| — this reflects how
     * large the arrow looks on screen when axes have different ranges. */
    double sn_spd_max = 0.0;
    for (size_t k = 0; k < n_arr; k++) {
        double sn_vx = arrows[k].vx / wu_x;
        double sn_vy = arrows[k].vy / wu_y;
        double sn_spd = sqrt(sn_vx * sn_vx + sn_vy * sn_vy);
        if (sn_spd > sn_spd_max) sn_spd_max = sn_spd;
    }

    /* Desired arrow half-length in screen-normalised units [0,1].
     * 0.5/(N-1) ≈ half a grid cell on screen — matches the old behaviour
     * exactly when both axes have the same world range, and fixes the
     * visual-size collapse when one axis is log-scaled. */
    int nmax = N > NY ? N : NY;
    double half_len_screen = 0.5 / (nmax > 1 ? nmax - 1 : 1);

    /* 3 prims per arrow: color directive + Thickness + Arrow. */
    size_t cap   = n_arr * 4 + 4;
    Expr** prims = malloc(sizeof(Expr*) * cap);
    size_t np    = 0;

    /* Apply VectorStyle as a leading directive if set. */
    if (opts.vector_style) {
        Expr* vs = evaluate(opts.vector_style);
        prims[np++] = vs;
    } else {
        /* Default thin line weight so arrows don't look blocky. */
        Expr* th_a[1] = { expr_new_real(0.005) };
        prims[np++] = expr_new_function(expr_new_symbol(SYM_Thickness), th_a, 1);
    }

    double spd_range = (spd_max > 0.0) ? spd_max : 1.0;
    double vx_lo = 0.0, vx_hi = 0.0, vy_lo = 0.0, vy_hi = 0.0;
    for (size_t k = 0; k < n_arr; k++) {
        if (k == 0 || arrows[k].vx < vx_lo) vx_lo = arrows[k].vx;
        if (k == 0 || arrows[k].vx > vx_hi) vx_hi = arrows[k].vx;
        if (k == 0 || arrows[k].vy < vy_lo) vy_lo = arrows[k].vy;
        if (k == 0 || arrows[k].vy > vy_hi) vy_hi = arrows[k].vy;
    }

    for (size_t k = 0; k < n_arr; k++) {
        Arrow* a    = &arrows[k];
        double spd  = sqrt(a->vx * a->vx + a->vy * a->vy);
        double snorm = opts.color_function_scaling
                     ? (spd / spd_range) : spd;
        if (snorm < 0.0) snorm = 0.0;
        if (snorm > 1.0) snorm = 1.0;

        double five[5];
        if (opts.color_function_scaling) {
            five[0] = (a->wx - u_xmin) / wu_x;
            five[1] = (a->wy - u_ymin) / wu_y;
            five[2] = vx_hi > vx_lo ? (a->vx - vx_lo) / (vx_hi - vx_lo) : 0.0;
            five[3] = vy_hi > vy_lo ? (a->vy - vy_lo) / (vy_hi - vy_lo) : 0.0;
            five[4] = snorm;
        } else {
            five[0] = scale_invert(opts.sf_x, a->wx); five[1] = scale_invert(opts.sf_y, a->wy);
            five[2] = a->vx; five[3] = a->vy; five[4] = spd;
        }
        prims[np++] = vp_color(opts.color_function, snorm, a->vx, a->vy, spd, five);

        /* Screen-normalised direction: project world vector onto [0,1]² screen.
         * Normalising in screen space (not world space) gives equal visual
         * arrow lengths when x and y axes have very different ranges (e.g. log
         * x, linear y). */
        double sn_vx = a->vx / wu_x;
        double sn_vy = a->vy / wu_y;
        double sn_spd = sqrt(sn_vx * sn_vx + sn_vy * sn_vy);

        /* Screen-unit direction (normalised). */
        double nsx = 0.0, nsy = 0.0;
        if (sn_spd > 0.0) { nsx = sn_vx / sn_spd; nsy = sn_vy / sn_spd; }

        /* Arrow half-length in screen-normalised units. */
        double len_screen;
        if (opts.scale_mode == VS_NONE) {
            /* Proportional: arrow size ∝ screen-normalised field speed. */
            len_screen = (sn_spd_max > 0.0)
                         ? (sn_spd / sn_spd_max) * half_len_screen : 0.0;
        } else if (opts.scale_mode == VS_FRACTION) {
            /* VectorScale -> f: an arrow of length f grid spacings, so a
             * half-length of f half-spacings (audit VectorPlot#3) */
            len_screen = opts.scale_frac * half_len_screen;
        } else {
            /* Automatic: fixed screen size = half a grid cell. */
            len_screen = half_len_screen;
        }
        if (sn_spd <= 0.0) len_screen = 0.0;

        /* Convert screen-unit direction + screen length → world displacement. */
        double world_dx = nsx * wu_x * len_screen;
        double world_dy = nsy * wu_y * len_screen;

        /* Centre the arrow on the world-space grid point. */
        double tx = a->wx - world_dx, ty = a->wy - world_dy;
        double hx = a->wx + world_dx, hy = a->wy + world_dy;

        Expr* tail_pt[2] = { expr_new_real(tx), expr_new_real(ty) };
        Expr* head_pt[2] = { expr_new_real(hx), expr_new_real(hy) };
        Expr* tail = expr_new_function(expr_new_symbol(SYM_List), tail_pt, 2);
        Expr* head = expr_new_function(expr_new_symbol(SYM_List), head_pt, 2);
        Expr* seg[2] = { tail, head };
        Expr* seg_list = expr_new_function(expr_new_symbol(SYM_List), seg, 2);
        Expr* arr_args[1] = { seg_list };
        prims[np++] = expr_new_function(expr_new_symbol(SYM_Arrow), arr_args, 1);
    }

    free(arrows);

    /* Embed explicit PlotRange. */
    {
        bool have_pr = false;
        for (size_t i = 0; i < pt_n; i++) {
            const Expr* e = pt[i];
            if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
                && e->data.function.args[0]->type == EXPR_SYMBOL
                && e->data.function.args[0]->data.symbol.name == SYM_PlotRange)
                { have_pr = true; break; }
        }
        if (!have_pr) {
            pt = realloc(pt, sizeof(Expr*) * (pt_n + 1));
            /* PlotRange in world (scaled) coordinates */
            Expr* xr[2] = { expr_new_real(u_xmin), expr_new_real(u_xmax) };
            Expr* yr[2] = { expr_new_real(u_ymin), expr_new_real(u_ymax) };
            Expr* xrng  = expr_new_function(expr_new_symbol(SYM_List), xr, 2);
            Expr* yrng  = expr_new_function(expr_new_symbol(SYM_List), yr, 2);
            Expr* rl[2] = { xrng, yrng };
            Expr* pr    = expr_new_function(expr_new_symbol(SYM_List), rl, 2);
            Expr* ra[2] = { expr_new_symbol(SYM_PlotRange), pr };
            pt[pt_n++]  = expr_new_function(expr_new_symbol(SYM_Rule), ra, 2);
        }
    }

    emit_scaling_meta(opts.sf_x, opts.sf_y, &pt, &pt_n);

    Expr* plist = expr_new_function(expr_new_symbol(SYM_List), prims, np);
    free(prims);

    size_t  gargc = 1 + pt_n;
    Expr**  gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = plist;
    for (size_t i = 0; i < pt_n; i++) gargs[1 + i] = pt[i];
    free(pt);

    Expr* g = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, gargc);
    free(gargs);

    iter_spec_free(&xspec);
    iter_spec_free(&yspec);
    return g;
}
