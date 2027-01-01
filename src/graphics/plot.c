/* plot.c — Plot[f, {x, xmin, xmax}, opts...].
 *
 * HoldAll, like Table/Do: f and the iterator spec must not be
 * pre-evaluated (x has no value yet). Splits trailing options into the
 * sampler's own (PlotPoints/MaxRecursion/MaxPlotPoints/Mesh/RegionFunction/
 * Exclusions/ColorFunction/Filling/..., consumed here) and everything else
 * (PlotRange/AspectRatio/PlotStyle/Axes/.../ImageSize, copied through onto
 * the resulting Graphics[...] unevaluated -- render.c is the single place
 * that interprets those, whether reached via Plot's auto-display or a
 * later Show[]). */

#include "message.h"
#include "plot.h"
#include "plot_common.h"
#include "plotrange.h"
#include "graphics_options.h"
#include "show.h"
#include "sampling.h"
#include "iter.h"
#include "interp.h"
#include "common.h"
#include "eval.h"
#include "compile/autocompile.h"
#include "symtab.h"
#include "sym_names.h"
#include "print.h"
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* True if `e` is a 2-element List of numericizable values, returning them. */
static bool list2_nums(Expr* e, double* a, double* b) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && e->data.function.arg_count == 2
        && numericize_bound(e->data.function.args[0], a)
        && numericize_bound(e->data.function.args[1], b);
}

/* Extract an explicit numeric y-band from a PlotRange value, mirroring the
 * forms render.c honours: {{xmin,xmax},{ymin,ymax}} and {xspec,{ymin,ymax}}
 * fix y via the second sublist, while a bare {ymin,ymax} pins y directly.
 * Anything with a non-numeric (Automatic/All) y side leaves the outputs
 * untouched and returns false. The band is fed to the sampler as a clip frame;
 * see PlotSampleOpts. */
static bool plotrange_yband(Expr* rhs, double* lo, double* hi) {
    Expr* v = evaluate(rhs);
    double a, b;
    bool ok = false;
    if (v->type == EXPR_FUNCTION && v->data.function.head
        && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_List
        && v->data.function.arg_count == 2) {
        Expr* a1 = v->data.function.args[1];
        if (list2_nums(a1, &a, &b)) ok = true;                 /* {xspec, {ymin,ymax}} */
        else ok = numericize_bound(v->data.function.args[0], &a)
               && numericize_bound(a1, &b);                    /* {ymin, ymax} */
    } else if (v->type != EXPR_SYMBOL && numericize_bound(v, &b) && b > 0) {
        a = -b;                                                /* s: {-s, s} in y */
        ok = true;
    }
    expr_free(v);
    if (ok && a > b) { double t = a; a = b; b = t; }
    if (ok && a < b) { *lo = a; *hi = b; return true; }
    return false;
}

/* How far an extrapolated value may go (see plot_extrap_runaway).  Shared by
 * the sub-ranges of one curve; u_lo/u_hi/n are the grid to read it from. */
typedef struct {
    double u_lo, u_hi;
    long   n;
    bool   known;
    double limit;     /* largest |y| an extrapolated sample may have */
} PlotExtrap;

/* An interpolating function is extrapolated by its last polynomial piece.
 * Past the blow-up of an NDSolve solution that piece is as narrow as the
 * doubles allow, so its extrapolation reaches 10^163: no value of anything,
 * yet it set the vertical range and hid the solution (issue #358).  An
 * extrapolated sample more than PLOT_EXTRAP_MAX times the largest sample
 * inside the domain is a gap.  At that ratio the curve inside the domain would
 * be drawn flat, so nothing visible is lost; an ordinary extrapolation stays
 * far below it and is drawn. */
#define PLOT_EXTRAP_MAX 1e6

typedef struct {
    PlotExtrap*   extrap;          /* borrowed; NULL = draw every extrapolation */
    Expr*         var;             /* iterator symbol, borrowed */
    Expr*         body;            /* f, borrowed */
    Expr*         region_function; /* borrowed; NULL = none */
    ScaleFnType   sf_x;            /* x-axis scaling (sampler receives world x) */
    ScaleFnType   sf_y;            /* y-axis scaling applied to output */
    AutoCompiled* ac;              /* compiled body fast path; NULL = interpreter */
} PlotEvalCtx;

static bool plot_eval_raw(double u, void* ctx_, double* y_out) {
    PlotEvalCtx* ctx = (PlotEvalCtx*)ctx_;
    /* u is in world space; invert to get the original x for evaluation */
    double x = scale_invert(ctx->sf_x, u);

    /* Compiled fast path: evaluate the body over machine numbers with no Expr
     * allocation.  A point the program cannot answer falls through to the
     * interpreter, as in ParametricPlot and ContourPlot: a compiled program
     * declines both where there is no real value (the same exclusion) and
     * where a machine kernel is outside its covered domain -- PolyGamma[1, x]
     * for x < 0 is left to the arbitrary-precision path, and reading that as
     * "no value" dropped the whole left half of Plot[PolyGamma[1, x], {x, -3,
     * 3}].  Only the interpreter can tell the two apart; it is reached only at
     * the declining points. */
    if (ctx->ac) {
        double y;
        if (plot_sample_compiled(ctx->ac, &x, &y) && isfinite(y)) {
            if (ctx->region_function && !eval_region(ctx->region_function, x, y)) return false;
            double wy = scale_apply(ctx->sf_y, y);
            if (!isfinite(wy)) return false;
            *y_out = wy;
            return true;
        }
    }

    Expr* xval = expr_new_real(x);
    symtab_add_own_value(ctx->var->data.symbol.name, ctx->var, xval);
    /* A point the compiled program declined is a probe the fast path answers
     * silently: its overflow or 1/0 (Exp[1/x^2], x^(-1/3) at 0) is sampling
     * noise, neither printed nor seen by an enclosing Check[]. */
    unsigned long fired = ctx->ac ? mth_msg_fired_count() : 0;
    if (ctx->ac) mth_msg_suppress_push();
    Expr* result = evaluate(ctx->body);
    if (ctx->ac) { mth_msg_suppress_pop(); mth_msg_fired_restore(fired); }

    double y;
    bool ok = plot_sample_real(result, &y);
    expr_free(result);

    if (ok && ctx->region_function && !eval_region(ctx->region_function, x, y)) ok = false;

    expr_free(xval);
    if (ok) {
        /* Apply y-axis scaling; reject points with undefined scale (e.g. log(<=0)) */
        double wy = scale_apply(ctx->sf_y, y);
        if (!isfinite(wy)) ok = false;
        else *y_out = wy;
    }
    return ok;
}

/* Is the extrapolated value y beyond PLOT_EXTRAP_MAX times the largest sample
 * inside the domain?  That scale is read once per curve, silently, and only
 * when a first extrapolated sample asks for it: a body without an
 * interpolating function never pays for it.  A curve with no sample inside the
 * domain has no scale, and is drawn as it is. */
static bool plot_extrap_runaway(PlotEvalCtx* ctx, double y) {
    PlotExtrap* ex = ctx->extrap;
    if (!ex->known) {
        unsigned long fired = mth_msg_fired_count();
        double top = 0.0;
        bool any = false;
        mth_msg_suppress_push();
        for (long i = 0; i < ex->n; i++) {
            double v, u = ex->u_lo + (ex->u_hi - ex->u_lo) * ((double)i / (double)(ex->n - 1));
            unsigned long before = interp_dmval_count();
            if (!plot_eval_raw(u, ctx, &v) || interp_dmval_count() != before) continue;
            any = true;
            if (fabs(v) > top) top = fabs(v);
        }
        mth_msg_suppress_pop();
        mth_msg_fired_restore(fired);
        ex->limit = any && top > 0.0 ? PLOT_EXTRAP_MAX * top : INFINITY;
        ex->known = true;
    }
    return fabs(y) > ex->limit;
}

static bool plot_eval_fn(double u, void* ctx_, double* y_out) {
    PlotEvalCtx* ctx = (PlotEvalCtx*)ctx_;
    if (!ctx->extrap) return plot_eval_raw(u, ctx, y_out);
    unsigned long before = interp_dmval_count();
    if (!plot_eval_raw(u, ctx, y_out)) return false;
    return interp_dmval_count() == before || !plot_extrap_runaway(ctx, *y_out);
}

/* ---- Option parsing ---- */

typedef struct {
    GfxBox extent;
    bool clipped;
} PlotBand;

typedef struct {
    long plot_points;
    int  max_recursion;
    long max_plot_points; /* <= 0 means unbounded */
    GfxMesh mesh;         /* Mesh (shared grammar): All = the sample points as
                           * dots, n / positions / Full = points at those x */
    Expr* mesh_rhs;       /* borrowed; held Mesh value (kept for re-sampling) */
    Expr* mesh_style;     /* borrowed; held MeshStyle; NULL = the curve's style */
    Expr* region_function; /* borrowed; held; NULL = none */
    Expr* exclusions;      /* borrowed; held; NULL = none */
    bool  auto_exclusions; /* Exclusions -> Automatic (the default): break the
                            * curve at the jumps of Floor, UnitStep, ... */
    Expr* color_function;  /* borrowed; held (function, or string "Rainbow"); NULL = none */
    bool  color_function_scaling; /* default true */
    Expr* filling;         /* borrowed; held (Axis/Bottom/Top symbol, or a number); NULL = none */
    Expr* filling_style;   /* borrowed; held color; NULL = default (curve colour @ Opacity[0.3]) */
    /* Displayed y-band from an explicit numeric PlotRange, fed to the sampler
     * so a curve that dives off-screen (a divergent Taylor tail, a steep
     * asymptote) doesn't starve refinement of its on-screen body. A degenerate
     * band (lo >= hi) means "no explicit PlotRange y" -> sample full extent. */
    double yclip_lo, yclip_hi;
    ScaleFnType sf_x, sf_y;  /* ScalingFunctions: world = scale_apply(sf, data) */
    /* Explicit (evaluated) PlotStyle, borrowed; NULL when not given. The
     * per-curve styles of a multi-curve plot are baked from it (see
     * build_plot_primitives); a single curve is styled from the option. */
    const Expr* plot_style;
    PlotBand* band;         /* borrowed, initial automatic display only */
} PlotSampleOpts;

/* The colour a single curve is drawn in when no PlotStyle is given. */
static Expr* plot_default_color(void) {
    Expr* rgb_args[3] = { expr_new_real(0.2), expr_new_real(0.4), expr_new_real(0.8) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), rgb_args, 3);
}

/* Exclusions -> None | Automatic | a point or list of them.  An explicit list
 * replaces the automatic jump detection unless it lists Automatic itself
 * ({Automatic, x == 1}), as in the reference. */
static void set_exclusions(PlotSampleOpts* sopts, Expr* rhs) {
    sopts->exclusions = NULL;
    sopts->auto_exclusions = false;
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_None) return;
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) {
        sopts->auto_exclusions = true;
        return;
    }
    sopts->exclusions = rhs;
    if (head_is(rhs, SYM_List))
        for (size_t i = 0; i < rhs->data.function.arg_count; i++) {
            const Expr* it = rhs->data.function.args[i];
            if (it->type == EXPR_SYMBOL && it->data.symbol.name == SYM_Automatic)
                sopts->auto_exclusions = true;
        }
}

/* Splits res's trailing Rule args (starting at index 2) into the sampler
 * options above and a passthrough list of borrowed-then-copied Rule
 * expressions destined for the Graphics[...] result. `single_color_out`
 * receives a freshly owned copy of the resolved PlotStyle color (or the
 * default blue, if PlotStyle wasn't given) for single-curve Filling/
 * restore-after-fill use; caller must expr_free it. Returns false on a
 * malformed trailing argument (not a Rule, or a known option with a
 * badly-typed value) so the caller can decline evaluation entirely. */
static bool split_options(Expr* res, PlotSampleOpts* sopts,
                           Expr*** passthrough_out, size_t* passthrough_count_out,
                           Expr** single_color_out) {
    sopts->plot_points = 50;
    sopts->max_recursion = 6;
    sopts->max_plot_points = -1;
    gfx_mesh_parse(NULL, 1, &sopts->mesh);     /* None */
    sopts->mesh_rhs = NULL;
    sopts->mesh_style = NULL;
    sopts->region_function = NULL;
    sopts->exclusions = NULL;
    sopts->auto_exclusions = true;
    sopts->color_function = NULL;
    sopts->color_function_scaling = true;
    sopts->filling = NULL;
    sopts->filling_style = NULL;
    sopts->yclip_lo = 0.0;
    sopts->yclip_hi = -1.0; /* degenerate => no clip until an explicit PlotRange y is seen */
    sopts->sf_x = SF_NONE;
    sopts->sf_y = SF_NONE;
    sopts->plot_style = NULL;
    sopts->band = NULL;
    *single_color_out = NULL;

    size_t argc = res->data.function.arg_count;
    /* +3 headroom for the Axes/AspectRatio/PlotStyle defaults potentially
     * appended below when the caller didn't already supply them. */
    size_t cap = (argc > 2 ? argc - 2 : 0) + 3 + 1; /* PlotRangePadding */
    Expr** passthrough = malloc(sizeof(Expr*) * cap);
    size_t n = 0;

    bool have_axes = false, have_aspect = false, have_style = false, have_frame = false;

#define FAIL_CLEANUP() do { for (size_t k_ = 0; k_ < n; k_++) expr_free(passthrough[k_]); free(passthrough); \
        gfx_mesh_free(&sopts->mesh); expr_free(*single_color_out); *single_color_out = NULL; return false; } while (0)

    for (size_t i = 2; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) FAIL_CLEANUP();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_PlotPoints) {
            /* the shared grammar: n, {n}, Automatic (issue #206) */
            Expr* v = evaluate(rhs);
            long def = sopts->plot_points, out;
            bool ok = gfx_plot_points("Plot", v, 1, &def, &out);
            expr_free(v);
            if (!ok) FAIL_CLEANUP();
            sopts->plot_points = out;
        } else if (name == SYM_MaxRecursion) {
            /* n >= 0 or Automatic (the routine's default), as in Plot3D */
            if (!gfx_max_recursion(rhs, sopts->max_recursion, &sopts->max_recursion)) FAIL_CLEANUP();
        } else if (name == SYM_MaxPlotPoints) {
            Expr* v = evaluate(rhs);
            bool is_inf = (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Infinity);
            long lv = -1;
            bool ok = is_inf;
            if (!ok && v->type == EXPR_INTEGER && v->data.integer > 0) { lv = (long)v->data.integer; ok = true; }
            expr_free(v);
            if (!ok) FAIL_CLEANUP();
            sopts->max_plot_points = lv;
        } else if (name == SYM_Mesh) {
            /* The shared Mesh grammar: All (or True) overlays the evaluation
             * points as dots, n / {x1, ...} / Full draws points at those x,
             * None/False/Automatic (the default) the line only; an invalid
             * value is Mesh::ilevels and the default.  Consumed here, so it
             * never reaches the Graphics[...] result. */
            gfx_mesh_option(rhs, 1, &sopts->mesh);
            sopts->mesh_rhs = rhs;
        } else if (name == SYM_MeshStyle) {
            sopts->mesh_style = rhs;
        } else if (name == SYM_RegionFunction) {
            sopts->region_function = rhs;
        } else if (name == SYM_Exclusions) {
            set_exclusions(sopts, rhs);
        } else if (name == SYM_ColorFunction) {
            sopts->color_function = rhs;
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            sopts->color_function_scaling = !(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_Filling) {
            if (!(rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_None)) sopts->filling = rhs;
        } else if (name == SYM_FillingStyle) {
            sopts->filling_style = rhs;
        } else if (name == SYM_ScalingFunctions) {
            Expr* v = evaluate(rhs);
            parse_scaling_functions(v, &sopts->sf_x, &sopts->sf_y);
            expr_free(v);
        } else if (name == SYM_PlotStyle) {
            Expr* style = plot_style_checked(evaluate(rhs));
            if (!style) continue;
            have_style = true;
            if (*single_color_out) expr_free(*single_color_out);
            *single_color_out = style;
            Expr* a[2] = { expr_copy(lhs), expr_copy(*single_color_out) };
            passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        } else if (name == SYM_AspectRatio) {
            /* The renderer has no evaluator, so resolve the value here. The
             * symbolic settings Automatic and Full are interpreted downstream
             * and pass through verbatim; anything else (a plain ratio, or a
             * symbolic-numeric one like 1/GoldenRatio) is numericalized to a
             * real so render.c receives a machine number. A value that won't
             * reduce to a positive real falls back to Automatic. */
            have_aspect = true;
            if (rhs->type == EXPR_SYMBOL
                && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_Full
                    || rhs->data.symbol.name == SYM_None)) {
                passthrough[n++] = expr_copy(arg);
            } else {
                double v;
                Expr* val = (numericize_bound(rhs, &v) && v > 0)
                    ? expr_new_real(v) : expr_new_symbol(SYM_Automatic);
                Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), val };
                passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
            }
        } else {
            if (name == SYM_Axes) have_axes = true;
            else if (name == SYM_Frame) {
                /* A frame (Frame -> True or a per-edge spec) takes the place of
                 * the interior Axes cross, so suppress Plot's Axes -> True
                 * default below. Frame -> False/None leaves the axes default. */
                if (!(rhs->type == EXPR_SYMBOL
                      && (rhs->data.symbol.name == SYM_False || rhs->data.symbol.name == SYM_None)))
                    have_frame = true;
            }
            else if (name == SYM_PlotRange) {
                /* An explicit numeric y-range becomes the sampler's clip frame
                 * so refinement concentrates on the on-screen curve rather than
                 * an off-screen plunge. The value still passes through below to
                 * the Graphics[...] result, which clips the display to it. */
                plotrange_yband(rhs, &sopts->yclip_lo, &sopts->yclip_hi);
            }
            /* Plot is HoldAll, so this option's value would otherwise reach
             * the Graphics[...] result completely unevaluated -- e.g. a
             * named color constant like Red (an OwnValue -> RGBColor[...])
             * would never resolve. Evaluate it here, once, exactly as a
             * non-held Graphics[]'s own arguments already would. */
            Expr* val = evaluate(rhs);   /* borrows: no copy to leak */
            Expr* a[2] = { expr_copy(lhs), val };
            passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    /* Plot-specific defaults (distinct from bare Graphics[]'s defaults of
     * Axes->False / AspectRatio->Automatic): inject only what the caller
     * didn't already specify. */
    if (!have_axes && !have_frame) {
        Expr* a[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_True) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_aspect) {
        const double inv_phi = 2.0 / (1.0 + sqrt(5.0)); /* 1/GoldenRatio */
        Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), expr_new_real(inv_phi) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_style) {
        Expr* rgb = plot_default_color();
        Expr* a[2] = { expr_new_symbol(SYM_PlotStyle), expr_copy(rgb) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        *single_color_out = rgb;
    }

    if (have_style) sopts->plot_style = *single_color_out;

    *passthrough_out = passthrough;
    *passthrough_count_out = n;
    return true;
}
#undef FAIL_CLEANUP

/* ---- Exclusions: explicit forced discontinuities ---- */

typedef struct { double lo, hi; } Range1D;

/* Numericizes each element of `exclusions` (a number, an equation x == a,
 * or a List of either) into a sorted array of x-values. Unparseable
 * elements are silently skipped. */
static double* parse_exclusions(Expr* exclusions, Expr* var, size_t* out_count) {
    *out_count = 0;
    if (!exclusions) return NULL;

    Expr** items;
    size_t n;
    bool is_list = (exclusions->type == EXPR_FUNCTION && exclusions->data.function.head->type == EXPR_SYMBOL
                    && exclusions->data.function.head->data.symbol.name == SYM_List);
    if (is_list) { items = exclusions->data.function.args; n = exclusions->data.function.arg_count; }
    else { items = &exclusions; n = 1; }
    if (n == 0) return NULL;

    double* out = malloc(sizeof(double) * n);
    size_t cnt = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* it = items[i];
        Expr* value_expr = it;
        /* x == a (Equal[x, a]): take the side that isn't the iterator var. */
        if (it->type == EXPR_FUNCTION && it->data.function.head->type == EXPR_SYMBOL
            && it->data.function.head->data.symbol.name == SYM_Equal && it->data.function.arg_count == 2) {
            Expr* lhs = it->data.function.args[0];
            Expr* rhsv = it->data.function.args[1];
            value_expr = (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == var->data.symbol.name) ? rhsv : lhs;
        }
        double v;
        if (numericize_bound(value_expr, &v)) out[cnt++] = v;
    }
    /* Small insertion sort -- exclusion lists are always tiny. */
    for (size_t i = 1; i < cnt; i++) {
        double key = out[i];
        size_t j = i;
        while (j > 0 && out[j - 1] > key) { out[j] = out[j - 1]; j--; }
        out[j] = key;
    }
    *out_count = cnt;
    return out;
}

/* ---- Exclusions -> Automatic: step changes and poles ---- */

/* A jump-carrying subexpression of the body: h[g] for a head h whose value
 * is a step function of its argument g.  kind: 0 Floor-like (jumps where g
 * crosses an integer), 1 Ceiling, 2 Round (half-integers), 3 IntegerPart /
 * FractionalPart (integers, truncating), 4 UnitStep / HeavisideTheta (g = 0),
 * 5 Sign (g = 0), 6 Tan/Sec (half-integer multiples of Pi), 7 Cot/Csc
 * (integer multiples of Pi), 8 negative integer powers (zeros of g). */
#define PLOT_MAX_JUMP_ARGS 16
#define PLOT_MAX_JUMPS     4096

/* poles selects the pole kinds (6-8) instead of the step kinds (0-5).  The
 * two are collected into separate budgets, so a body with many reciprocals
 * cannot crowd its step functions out of the PLOT_MAX_JUMP_ARGS slots. */
void plot_collect_jump_args(const Expr* e, const char* var, bool poles,
                            PlotJumpArg* out, size_t* n, size_t cap) {
    if (e->type != EXPR_FUNCTION || *n >= cap) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* hn = h->data.symbol.name;
        int kind = -1;
        if (hn == SYM_Floor) kind = 0;
        else if (hn == SYM_Ceiling) kind = 1;
        else if (hn == SYM_Round) kind = 2;
        else if (hn == SYM_IntegerPart || hn == SYM_FractionalPart) kind = 3;
        else if (hn == SYM_UnitStep || hn == SYM_HeavisideTheta) kind = 4;
        else if (hn == SYM_Sign) kind = 5;
        else if (hn == SYM_Tan || hn == SYM_Sec) kind = 6;
        else if (hn == SYM_Cot || hn == SYM_Csc) kind = 7;
        if (kind >= 0 && (kind >= 6) == poles
            && iter_expr_mentions_symbol(e->data.function.args[0], var))
            out[(*n)++] = (PlotJumpArg){ e->data.function.args[0], kind };
    } else if (poles && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
               && e->data.function.arg_count == 2) {
        const Expr* power = e->data.function.args[1];
        if (power->type == EXPR_INTEGER && power->data.integer < 0
            && iter_expr_mentions_symbol(e->data.function.args[0], var))
            out[(*n)++] = (PlotJumpArg){ e->data.function.args[0], 8 };
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        plot_collect_jump_args(e->data.function.args[i], var, poles, out, n, cap);
}

/* The piece of the step function h[g] that g = v falls in. */
static double jump_key(int kind, double v) {
    switch (kind) {
    case 0: return floor(v);
    case 1: return ceil(v);
    case 2: return floor(v + 0.5);
    case 3: return trunc(v);
    case 4: return v >= 0.0 ? 1.0 : 0.0;
    case 6: return floor(v / acos(-1.0) + 0.5);
    case 7: return floor(v / acos(-1.0));
    default: return (v > 0.0) - (v < 0.0);
    }
}

/* Bisect [a, b] (keys ka != kb) down to every key change inside it. */
static void jump_bisect(int kind, PlotEvalCtx* ctx, double a, double ka, double b, double kb,
                        double tol, int depth, double** xs, size_t* n, size_t* cap) {
    if (ka == kb || *n >= PLOT_MAX_JUMPS) return;
    double m = 0.5 * (a + b), gm;
    if (b - a <= tol || depth > 60 || !plot_eval_fn(m, ctx, &gm)) {
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 16; *xs = realloc(*xs, sizeof(double) * *cap); }
        (*xs)[(*n)++] = m;
        return;
    }
    double km = jump_key(kind, gm);
    jump_bisect(kind, ctx, a, ka, m, km, tol, depth + 1, xs, n, cap);
    jump_bisect(kind, ctx, m, km, b, kb, tol, depth + 1, xs, n, cap);
}

/* Exclusions -> Automatic: append to excl[0 .. *nexcl) the x in [xmin, xmax]
 * where a step changes or a pole separates two branches. The curve is
 * drawn as separate pieces with no vertical connector (audit Plot#4).  A
 * body with no such head costs one tree walk. */
static double* collect_exclusions(Expr* body, Expr* var, double xmin, double xmax,
                                  double* excl, size_t* nexcl, bool steps) {
    PlotJumpArg ja[2 * PLOT_MAX_JUMP_ARGS];
    size_t nja = 0;
    if (steps) plot_collect_jump_args(body, var->data.symbol.name, false, ja, &nja, PLOT_MAX_JUMP_ARGS);
    plot_collect_jump_args(body, var->data.symbol.name, true, ja, &nja, 2 * PLOT_MAX_JUMP_ARGS);
    if (nja == 0) return excl;
    size_t cap = *nexcl;
    const int grid = 400;
    double tol = (xmax - xmin) * 1e-12;
    for (size_t k = 0; k < nja; k++) {
        double xa = xmin, ga, ka = 0.0;
        PlotEvalCtx ctx = { .var = var, .body = (Expr*)ja[k].g,
                            .sf_x = SF_NONE, .sf_y = SF_NONE };
        /* Do not probe arbitrary user calls in a denominator hundreds
         * of times. For poles, search only compiled arguments. */
        if (ja[k].kind >= 6) {
            ctx.ac = autocompile_new(ctx.body, (const Expr* const*)&var, 1);
            if (!ctx.ac) continue;
        }
        bool have = plot_eval_fn(xa, &ctx, &ga);
        if (have) ka = jump_key(ja[k].kind, ga);
        for (int i = 1; i <= grid; i++) {
            double xb = (i == grid) ? xmax : xmin + (xmax - xmin) * (double)i / grid, gb;
            if (!plot_eval_fn(xb, &ctx, &gb)) { have = false; continue; }
            double kb = jump_key(ja[k].kind, gb);
            if (have && kb != ka)
                jump_bisect(ja[k].kind, &ctx, xa, ka, xb, kb, tol, 0, &excl, nexcl, &cap);
            xa = xb; ka = kb; have = true;
        }
        autocompiled_free(ctx.ac);
    }
    for (size_t i = 1; i < *nexcl; i++) {       /* insertion sort, as above */
        double key = excl[i];
        size_t j = i;
        while (j > 0 && excl[j - 1] > key) { excl[j] = excl[j - 1]; j--; }
        excl[j] = key;
    }
    return excl;
}

static double* add_jump_exclusions(Expr* body, Expr* var, double xmin, double xmax,
                                   double* excl, size_t* nexcl) {
    return collect_exclusions(body, var, xmin, xmax, excl, nexcl, true);
}

double* plot_pole_exclusions(Expr* body, Expr* var, double xmin, double xmax,
                             double* excl, size_t* nexcl) {
    return collect_exclusions(body, var, xmin, xmax, excl, nexcl, false);
}

/* Splits [xmin,xmax] into sub-ranges at each in-range exclusion x, leaving a
 * tiny epsilon gap at each split so the curve doesn't visually rejoin. */
static Range1D* split_at_exclusions(double xmin, double xmax, const double* excl, size_t nexcl,
                                     size_t* out_count) {
    double eps = (xmax - xmin) * 1e-6;
    Range1D* ranges = malloc(sizeof(Range1D) * (nexcl + 1));
    size_t rc = 0;
    double lo = xmin, hi = xmax;
    for (size_t i = 0; i < nexcl; i++) {
        /* An exclusion at an end of the range trims that end, so a jump at
         * x = xmax (Floor[x] at 3 on {x, 0, 3}) is not drawn as a final
         * vertical connector. */
        if (fabs(excl[i] - xmin) <= eps) { if (lo < xmin + eps) lo = xmin + eps; continue; }
        if (fabs(excl[i] - xmax) <= eps) { if (hi > xmax - eps) hi = xmax - eps; continue; }
        if (excl[i] > lo + eps && excl[i] < xmax - eps) {
            ranges[rc++] = (Range1D){ lo, excl[i] - eps };
            lo = excl[i] + eps;
        }
    }
    ranges[rc++] = (Range1D){ lo, hi };
    *out_count = rc;
    return ranges;
}

/* ---- Filling: per-run fill polygon (the baseline comes from the shared
 * Filling grammar, gfx_filling_for_curve / gfx_fill_baseline) ---- */

/* One small quad Polygon[] per consecutive point pair in the run, each
 * (p_i, p_{i+1}, (x_{i+1},baseline), (x_i,baseline)) -- rather than one
 * big polygon tracing the whole run then back along the baseline.
 *
 * render.c's Polygon fill is a triangle *fan* from the first vertex, which
 * only renders correctly for a star-shaped-from-vertex-0 outline (convex
 * is the easy common case). A fill spanning an entire wavy run (e.g. a
 * full period of Sin[x]) is nowhere close to that and fans out into a
 * wedge of garbage triangles instead of hugging the curve. Each individual
 * quad between two adjacent (and thus close-together) sample points is
 * always simple regardless of the curve's overall shape, so this sidesteps
 * the fan's star-shaped requirement entirely. Returns the quad count via
 * *out_count (0 if run_len < 2); caller owns the returned array and Exprs. */
/* Appends a 4-vertex Polygon[] (x0,y0)-(x1,y1)-(x1,baseline)-(x0,baseline)
 * to `shapes` at *n, advancing *n by 1. */
static void push_fill_quad(Expr** shapes, size_t* n, double x0, double y0,
                            double x1, double y1, double baseline) {
    Expr* c0[2] = { expr_new_real(x0), expr_new_real(y0) };
    Expr* c1[2] = { expr_new_real(x1), expr_new_real(y1) };
    Expr* c2[2] = { expr_new_real(x1), expr_new_real(baseline) };
    Expr* c3[2] = { expr_new_real(x0), expr_new_real(baseline) };
    Expr* verts[4] = {
        expr_new_function(expr_new_symbol(SYM_List), c0, 2),
        expr_new_function(expr_new_symbol(SYM_List), c1, 2),
        expr_new_function(expr_new_symbol(SYM_List), c2, 2),
        expr_new_function(expr_new_symbol(SYM_List), c3, 2),
    };
    Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), verts, 4);
    Expr* poly_args[1] = { vlist };
    shapes[(*n)++] = expr_new_function(expr_new_symbol(SYM_Polygon), poly_args, 1);
}

/* Appends a 3-vertex Polygon[] (triangle) to `shapes` at *n. */
static void push_fill_triangle(Expr** shapes, size_t* n, double x0, double y0,
                                double x1, double y1, double x2, double y2) {
    Expr* a0[2] = { expr_new_real(x0), expr_new_real(y0) };
    Expr* a1[2] = { expr_new_real(x1), expr_new_real(y1) };
    Expr* a2[2] = { expr_new_real(x2), expr_new_real(y2) };
    Expr* verts[3] = {
        expr_new_function(expr_new_symbol(SYM_List), a0, 2),
        expr_new_function(expr_new_symbol(SYM_List), a1, 2),
        expr_new_function(expr_new_symbol(SYM_List), a2, 2),
    };
    Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), verts, 3);
    Expr* poly_args[1] = { vlist };
    shapes[(*n)++] = expr_new_function(expr_new_symbol(SYM_Polygon), poly_args, 1);
}

/* Shared with listplot.c (see plot.h). Builds a continuous Filling strip
 * between the polyline through (xs[i], ys[i]) and the horizontal `baseline`,
 * emitting one quad -- or two triangles across a baseline crossing -- per
 * segment, for the per-segment rather than one-big-polygon reasons explained
 * above push_fill_quad. Returns a malloc'd Expr* array (caller owns the array
 * and the Exprs); *out_count is the shape count (0, NULL returned, if n < 2). */
Expr** gfx_build_fill_quads(const double* xs, const double* ys, size_t n,
                            double baseline, size_t* out_count) {
    if (n < 2) { *out_count = 0; return NULL; }
    size_t nseg = n - 1;
    /* Worst case: every segment crosses the baseline and needs 2 triangles
     * instead of 1 quad. */
    Expr** shapes = malloc(sizeof(Expr*) * nseg * 2);
    size_t m = 0;
    for (size_t j = 0; j < nseg; j++) {
        double x0 = xs[j],     y0 = ys[j];
        double x1 = xs[j + 1], y1 = ys[j + 1];
        double d0 = y0 - baseline, d1 = y1 - baseline;

        if ((d0 > 0 && d1 < 0) || (d0 < 0 && d1 > 0)) {
            /* The segment crosses the baseline -- one quad here would be a
             * self-intersecting "bowtie" (its closing edge, lying exactly
             * along the baseline, crosses the curve edge at the very point
             * the curve crosses zero), which a triangle fan turns into a
             * stray sliver right at the crossing. Split into two simple,
             * always-fan-correct triangles instead, one on each side. */
            double t = d0 / (d0 - d1);
            double xc = x0 + t * (x1 - x0);
            push_fill_triangle(shapes, &m, x0, y0, xc, baseline, x0, baseline);
            push_fill_triangle(shapes, &m, xc, baseline, x1, y1, x1, baseline);
        } else {
            push_fill_quad(shapes, &m, x0, y0, x1, y1, baseline);
        }
    }
    *out_count = m;
    return shapes;
}

static Expr** build_fill_quads(const PlotPoint* pts, size_t run_start, size_t run_len,
                                double baseline, size_t* out_count) {
    if (run_len < 2) { *out_count = 0; return NULL; }
    double* xs = malloc(sizeof(double) * run_len);
    double* ys = malloc(sizeof(double) * run_len);
    for (size_t j = 0; j < run_len; j++) {
        xs[j] = pts[run_start + j].x;
        ys[j] = pts[run_start + j].y;
    }
    Expr** shapes = gfx_build_fill_quads(xs, ys, run_len, baseline, out_count);
    free(xs);
    free(ys);
    return shapes;
}

/* Adaptive samples cluster near a pole. Estimate the visible band from
 * the samples nearest evenly spaced x positions instead, without another
 * evaluation. Only trim a tail that runs away INTO a singularity: at a break,
 * or at an open end (open_lo / open_hi: the curve stops short of that end of
 * the range because the function is undefined or excluded there).
 *
 * A side "runs away" when its last sample before the singularity lies far
 * outside the robust band AND jumps by more than the band's span from its
 * inward neighbour: the samples cluster at the singularity, so a divergence
 * shows up as consecutive samples whose values explode.  Each side is judged
 * on its own.  A pole (1/x, Tan) runs away on both sides; an essential
 * singularity such as Exp[1/x] at 0 runs away on one side only, its other
 * side tending to a finite limit (0 from the left), and is trimmed all the
 * same -- requiring a runaway on both sides is what let its 10^226 spike set
 * the range.  A steep continuous curve (Exp[x] up to its closed right end), a
 * slow divergence (Log[x] at 0: the step between samples stays small) or a
 * bounded step keeps its full extent.  Shared with ParametricPlot, which
 * reads each coordinate against t. */
bool plot_band_trim(const PlotPoint* p, size_t n, bool open_lo, bool open_hi,
                    double* out_lo, double* out_hi) {
    /* The extent of what is DRAWN: a sample isolated between two breaks (a
     * run of one point -- the sampler cut a pole off on both sides of it, as
     * Tan[x] at a range end of -Pi/2, where it is -1.6*10^16) is no line. */
    double lo = INFINITY, hi = -INFINITY;
    bool gap = false, clipped = false;
    for (size_t i = 0; i < n; i++) {
        if (i > 0 && p[i].break_before) gap = true;
        bool alone = (i == 0 || p[i].break_before) && (i + 1 == n || p[i+1].break_before);
        if (alone && n > 1) continue;
        if (p[i].y < lo) lo = p[i].y;
        if (p[i].y > hi) hi = p[i].y;
    }
    if (lo > hi) { lo = hi = p[0].y; }
    if ((gap || open_lo || open_hi) && n >= 8) {
        enum { BINS = 100 };
        double ys[BINS];
        size_t k = 0;
        for (int j = 0; j < BINS; j++) {
            double x = p[0].x + (p[n-1].x - p[0].x) * ((j + 0.5) / BINS);
            while (k + 1 < n && fabs(p[k+1].x - x) < fabs(p[k].x - x)) k++;
            ys[j] = p[k].y;
        }
        double a, b;
        plot_robust_yrange(ys, BINS, &a, &b);
        double span = b - a;
        bool trim_lo = false, trim_hi = false;
#define PBT_RUNAWAY(v, w) (fabs((v) - (w)) > span && ((v) < a - span || (v) > b + span))
#define PBT_MARK(v) do { if ((v) == lo) trim_lo = true; if ((v) == hi) trim_hi = true; } while (0)
        /* The first and last drawn samples (an isolated one is no line). */
        size_t f = 0, g = n - 1;
        while (f + 1 < n && p[f+1].break_before) f++;
        while (g > 0 && p[g].break_before) g--;
        /* Each side of every break, judged on its own: the side's end sample
         * against its inward neighbour, when that side is drawn (two or more
         * samples; a lone sample between breaks is skipped). */
        bool end_lo = false, end_hi = false;   /* an outer end that runs away */
        for (size_t i = 1; i < n && span > 0; i++) {
            if (!p[i].break_before) continue;
            if (i >= 2 && !p[i-1].break_before && PBT_RUNAWAY(p[i-1].y, p[i-2].y)) {
                PBT_MARK(p[i-1].y);
                if (i - 1 == g) end_hi = true;
            }
            if (i + 1 < n && !p[i+1].break_before && PBT_RUNAWAY(p[i].y, p[i+1].y)) {
                PBT_MARK(p[i].y);
                if (i == f) end_lo = true;
            }
        }
        if (span > 0 && open_lo && f + 1 < n && !p[f+1].break_before
            && PBT_RUNAWAY(p[f].y, p[f+1].y)) {
            PBT_MARK(p[f].y);
            end_lo = true;
        }
        if (span > 0 && open_hi && g > 0 && !p[g].break_before
            && PBT_RUNAWAY(p[g].y, p[g-1].y)) {
            PBT_MARK(p[g].y);
            end_hi = true;
        }
#undef PBT_MARK
#undef PBT_RUNAWAY
        if (trim_lo || trim_hi) {
            /* A pole and a finite peak can occur on the same curve. Keep
             * both outer endpoints (unless one IS the runaway) and every
             * interior turning point, of either kind: a branch between two
             * even-order poles is a U whose bottom is its one feature, so a
             * minimum above the band widens the top (PolyGamma[1, x] on
             * {-3, 3}: the branches on the left bottom out near 9, above the
             * band of the right half), and a maximum below it the bottom. */
            double e_lo = a, e_hi = b;
            if (!end_lo) { e_lo = fmin(e_lo, p[f].y); e_hi = fmax(e_hi, p[f].y); }
            if (!end_hi) { e_lo = fmin(e_lo, p[g].y); e_hi = fmax(e_hi, p[g].y); }
            if (trim_lo) lo = e_lo;
            if (trim_hi) hi = e_hi;
            for (size_t i = 1; i + 1 < n; i++) {
                if (p[i].break_before || p[i+1].break_before) continue;
                double y = p[i].y;
                bool turn = (y <= p[i-1].y && y <= p[i+1].y)
                         || (y >= p[i-1].y && y >= p[i+1].y);
                if (turn && y < lo) lo = y;
                if (turn && y > hi) hi = y;
            }
            clipped = true;
        }
    }
    *out_lo = lo;
    *out_hi = hi;
    return clipped;
}

/* `open_lo` / `open_hi`: the curve does not reach that end of the sampled
 * range (see plot_band_trim). */
static void add_plot_band(PlotBand* band, const PlotPoint* p, size_t n, bool open_lo, bool open_hi) {
    double lo, hi;
    if (plot_band_trim(p, n, open_lo, open_hi, &lo, &hi)) band->clipped = true;
    gfx_box_add(&band->extent, &lo, 1);
    gfx_box_add(&band->extent, &hi, 1);
}

/* Sample one function `body` over [xmin,xmax] (split at any in-range
 * Exclusions, each sub-range subject to RegionFunction) and return its
 * primitives: an optional Filling Polygon[] per run, then either one plain
 * Line[run] (no ColorFunction) or one color-directive + 2-point Line[] pair
 * per segment (ColorFunction set), plus the optional Mesh dot overlay.
 * `curve_color` (borrowed, may be NULL) is the color this curve is drawn in
 * -- used only to restore it after a Filling polygon when ColorFunction
 * isn't also overriding every segment's color anyway. Returns NULL with
 * *out_count == 0 when nothing is plottable. The caller must already have
 * shadowed the iterator variable. */
static Expr** sample_lines(Expr* body, Expr* var, double xmin, double xmax,
                            const PlotSampleOpts* sopts, Expr* curve_color,
                            size_t curve_index, size_t* out_count) {
    *out_count = 0;

    size_t nexcl = 0;
    double* excl = parse_exclusions(sopts->exclusions, var, &nexcl);
    if (sopts->auto_exclusions) excl = add_jump_exclusions(body, var, xmin, xmax, excl, &nexcl);
    size_t nranges = 0;
    Range1D* ranges = split_at_exclusions(xmin, xmax, excl, nexcl, &nranges);
    free(excl);

    /* Compile the body once as f(var); shared read-only across all sub-ranges.
     * NULL (uncompilable body) leaves every sample on the interpreter path. */
    AutoCompiled* ac = autocompile_new(body, (const Expr* const*)&var, 1);

    PlotPoint* pts = NULL;
    size_t npts = 0, cap = 0;
    double wslo = scale_apply(sopts->sf_x, xmin), wshi = scale_apply(sopts->sf_x, xmax);
    PlotExtrap extrap = { .u_lo = wslo, .u_hi = wshi,
                          .n = sopts->plot_points > 2 ? sopts->plot_points : 2 };
    for (size_t r = 0; r < nranges; r++) {
        if (!(ranges[r].lo < ranges[r].hi)) continue;
        PlotEvalCtx ctx = { .var = var, .body = body, .region_function = sopts->region_function,
                            .sf_x = sopts->sf_x, .sf_y = sopts->sf_y, .ac = ac,
                            .extrap = isfinite(wslo) && isfinite(wshi) ? &extrap : NULL };
        /* Sample in world (scaled) space so the grid is uniform on-screen */
        double slo = scale_apply(sopts->sf_x, ranges[r].lo);
        double shi = scale_apply(sopts->sf_x, ranges[r].hi);
        if (!isfinite(slo) || !isfinite(shi) || slo >= shi) continue;
        /* Many exclusions (Tan[1000 x] has thousands of poles) must not give
         * every sliver the full PlotPoints grid: that multiplied the cost by
         * the number of pieces.  A piece at least a quarter of the range keeps
         * the full grid, so a few exclusions sample exactly as before; narrower
         * pieces share a total budget of four grids, with at least 4 points. */
        long rpp = sopts->plot_points;
        double wtot = wshi - wslo;
        if (nranges > 4 && wtot > 0) {
            double share = ceil(4.0 * (double)rpp * (shi - slo) / wtot);
            if (share < (double)rpp) rpp = share < 4.0 ? 4 : (long)share;
        }
        size_t rn;
        /* Exclusions -> None (or a list without Automatic) joins the curve
         * across a pole it passes, as before automatic detection */
        PlotPoint* rpts = plot_sample_adaptive_ex(plot_eval_fn, &ctx, slo, shi,
                                                   rpp, sopts->max_recursion,
                                                   sopts->max_plot_points,
                                                   sopts->yclip_lo, sopts->yclip_hi,
                                                   sopts->auto_exclusions, &rn);
        if (!rpts || rn == 0) { plot_points_free(rpts); continue; }
        for (size_t i = 0; i < rn; i++) {
            if (npts == cap) { cap = cap ? cap * 2 : 64; pts = realloc(pts, sizeof(PlotPoint) * cap); }
            PlotPoint p = rpts[i];
            if (i == 0 && npts > 0) p.break_before = true; /* force a gap between sub-ranges */
            pts[npts++] = p;
        }
        plot_points_free(rpts);
    }
    free(ranges);
    autocompiled_free(ac);

    if (!pts || npts == 0) { free(pts); return NULL; }
    if (sopts->band) {
        /* An end the samples stop short of (the function undefined there, as
         * Exp[1/x] at x = 0, or an exclusion trimmed it, as 1/x) is a
         * singularity the band may trim; a sampled end is a genuine value. */
        double tol = (xmax - xmin) * 1e-9;
        add_plot_band(sopts->band, pts, npts,
                      pts[0].x > xmin + tol, pts[npts-1].x < xmax - tol);
    }

    /* Worst case: every point becomes its own colored 2-point segment (2
     * primitives each, ~2*npts) plus Filling's strip (up to 2*(npts-1)
     * shapes, since a baseline-crossing segment becomes 2 triangles, plus
     * 2 Opacity brackets and a color restore per run) plus the Mesh
     * overlay's PointSize/Point pair. Generous on purpose -- a malloc
     * over-allocation here is harmless, unlike under-allocating. */
    Expr** prims = malloc(sizeof(Expr*) * (npts * 6 + 24));
    size_t prim_count = 0;
    /* This curve's fill: the shared Filling grammar, so {i -> {Axis, style}}
     * fills curve i only, in its own style (issue #200). */
    GfxFill fill;
    gfx_filling_for_curve(sopts->filling, sopts->filling_style, curve_index, &fill);
    size_t run_start = 0;
    for (size_t i = 1; i <= npts; i++) {
        bool end_of_run = (i == npts) || pts[i].break_before;
        if (end_of_run) {
            size_t run_len = i - run_start;
            if (run_len >= 2) {
                if (fill.kind != GFX_FILL_NONE) {
                    double run_ymin = pts[run_start].y, run_ymax = pts[run_start].y;
                    for (size_t j = 1; j < run_len; j++) {
                        double yy = pts[run_start + j].y;
                        if (yy < run_ymin) run_ymin = yy;
                        if (yy > run_ymax) run_ymax = yy;
                    }
                    double baseline = gfx_fill_baseline(&fill, run_ymin, run_ymax);
                    if (fill.style) {
                        prims[prim_count++] = expr_copy(fill.style);
                    } else {
                        Expr* op_arg[1] = { expr_new_real(0.3) };
                        prims[prim_count++] = expr_new_function(expr_new_symbol(SYM_Opacity), op_arg, 1);
                    }
                    size_t nquads;
                    Expr** quads = build_fill_quads(pts, run_start, run_len, baseline, &nquads);
                    for (size_t qi = 0; qi < nquads; qi++) prims[prim_count++] = quads[qi];
                    free(quads);
                    if (!fill.style) {
                        Expr* op_arg2[1] = { expr_new_integer(1) };
                        prims[prim_count++] = expr_new_function(expr_new_symbol(SYM_Opacity), op_arg2, 1);
                    }
                    if (curve_color && !sopts->color_function) prims[prim_count++] = expr_copy(curve_color);
                }

                if (sopts->color_function) {
                    for (size_t j = 0; j + 1 < run_len; j++) {
                        size_t a = run_start + j, b = a + 1;
                        double midx = (pts[a].x + pts[b].x) / 2.0;
                        double midy = (pts[a].y + pts[b].y) / 2.0;
                        prims[prim_count++] = eval_color_function(sopts->color_function, midx, midy,
                                                                   xmin, xmax, sopts->color_function_scaling);
                        Expr* xyA[2] = { expr_new_real(pts[a].x), expr_new_real(pts[a].y) };
                        Expr* xyB[2] = { expr_new_real(pts[b].x), expr_new_real(pts[b].y) };
                        Expr* seg_pts[2] = {
                            expr_new_function(expr_new_symbol(SYM_List), xyA, 2),
                            expr_new_function(expr_new_symbol(SYM_List), xyB, 2),
                        };
                        Expr* seg_list = expr_new_function(expr_new_symbol(SYM_List), seg_pts, 2);
                        Expr* line_args[1] = { seg_list };
                        prims[prim_count++] = expr_new_function(expr_new_symbol(SYM_Line), line_args, 1);
                    }
                } else {
                    Expr** line_pts = malloc(sizeof(Expr*) * run_len);
                    for (size_t j = 0; j < run_len; j++) {
                        Expr* xy[2] = { expr_new_real(pts[run_start + j].x), expr_new_real(pts[run_start + j].y) };
                        line_pts[j] = expr_new_function(expr_new_symbol(SYM_List), xy, 2);
                    }
                    Expr* pts_list2 = expr_new_function(expr_new_symbol(SYM_List), line_pts, run_len);
                    free(line_pts);
                    Expr* line_args[1] = { pts_list2 };
                    prims[prim_count++] = expr_new_function(expr_new_symbol(SYM_Line), line_args, 1);
                }
            }
            run_start = i;
        }
    }

    /* Mesh -> All: overlay one dot per evaluation point, in the curve's colour
     * (the directives precede these so the dots inherit it). Sized as a small
     * fraction of the x-span, which render scales by the same zoom as the
     * curve, so dots stay ~constant on screen regardless of the plot range. */
    if (gfx_mesh_any(&sopts->mesh) && npts > 0) {
        double* xs = malloc(sizeof(double) * npts);
        double* ys = malloc(sizeof(double) * npts);
        bool* brk = malloc(sizeof(bool) * npts);
        for (size_t j = 0; j < npts; j++) { xs[j] = pts[j].x; ys[j] = pts[j].y; brk[j] = pts[j].break_before; }
        Expr* dots = gfx_mesh_curve_points(&sopts->mesh.axis[0], xs, xs, ys, NULL, brk, npts,
                                           scale_apply(sopts->sf_x, xmin), scale_apply(sopts->sf_x, xmax),
                                           sopts->plot_points, 2);
        free(xs); free(ys); free(brk);
        if (dots) {
            /* PointSize is a diameter as a fraction of the plot width. */
            Expr* ps_arg[1] = { expr_new_real(0.005) };
            Expr* psz = expr_new_function(expr_new_symbol(SYM_PointSize), ps_arg, 1);
            if (sopts->mesh_style) {
                /* MeshStyle: the dots in their own scope, so the style does
                 * not reach the next curve */
                Expr* sc[3] = { evaluate(sopts->mesh_style), psz, dots };
                prims[prim_count++] = expr_new_function(expr_new_symbol(SYM_List), sc, 3);
            } else {
                prims[prim_count++] = psz;
                prims[prim_count++] = dots;
            }
        }
    }

    plot_points_free(pts);
    gfx_fill_clear(&fill);
    if (prim_count == 0) { free(prims); return NULL; }
    *out_count = prim_count;
    return prims;
}

/* Sample every body over [xmin,xmax] and assemble the flat primitive
 * List[...] that becomes the first argument of Graphics[...]: palette colour
 * directives interleaved for multi-curve plots, plain Line runs for a single
 * curve (which inherits the PlotStyle colour at render time). Shadows `var`
 * internally. `single_color` (borrowed, may be NULL) is the resolved
 * PlotStyle color used for single-curve Filling/colour-restore. Returns NULL
 * when nothing is plottable. Shared by builtin_plot (initial draw) and
 * plot_resample (re-draw on zoom). */
static Expr* build_plot_primitives(Expr** bodies, size_t nfun, Expr* var,
                                    double xmin, double xmax,
                                    const PlotSampleOpts* sopts, Expr* single_color) {
    if (nfun == 0 || !(xmin < xmax)) return NULL;

    IterShadow old_own = iter_spec_shadow(var);
    Expr*** per = malloc(sizeof(Expr**) * nfun);
    size_t* per_count = malloc(sizeof(size_t) * nfun);
    Expr** styles = malloc(sizeof(Expr*) * nfun);   /* owned; NULL = none */
    bool* scoped = malloc(sizeof(bool) * nfun);
    size_t total = 0;
    bool any = false;
    /* multi: each curve's style is baked into the primitives.  A single curve
     * with a List of several styles is baked too, since the renderer applies
     * no base style for such a List (audit Directive#1). */
    bool multi = (nfun > 1)
        || (sopts->plot_style && head_is(sopts->plot_style, SYM_List)
            && sopts->plot_style->data.function.arg_count > 1);
    for (size_t fi = 0; fi < nfun; fi++) {
        /* Curve fi's style: the palette colour, or its PlotStyle entry (a
         * List of styles cycles). A style with non-colour directives
         * (Dashed, Thick, ...) gets its own List scope below so it cannot
         * restyle the next curve. A single curve's style comes from the
         * PlotStyle option at render time; it is only needed here to
         * restore the colour after a Filling polygon. */
        scoped[fi] = false;
        styles[fi] = NULL;
        Expr* curve_color = single_color;
        if (multi || sopts->plot_style) {
            Expr* base = multi ? palette_color(fi) : plot_default_color();
            styles[fi] = plot_series_style(sopts->plot_style, fi, nfun, base, &scoped[fi]);
            expr_free(base);
            curve_color = styles[fi];
        }
        per[fi] = sample_lines(bodies[fi], var, xmin, xmax, sopts, curve_color, fi, &per_count[fi]);
        total += per_count[fi];
        if (per_count[fi] > 0) any = true;
    }
    iter_spec_restore(var, old_own);

    if (!any) {
        for (size_t fi = 0; fi < nfun; fi++) { expr_free(styles[fi]); free(per[fi]); }
        free(styles); free(scoped); free(per); free(per_count);
        return NULL;
    }

    size_t cap = total + (multi ? nfun : 0);
    Expr** prims = malloc(sizeof(Expr*) * (cap > 0 ? cap : 1));
    size_t prim_count = 0;
    for (size_t fi = 0; fi < nfun; fi++) {
        if (multi && scoped[fi]) {
            /* {Directive[...], lines...}: the directive's scope ends here. */
            Expr** sub = malloc(sizeof(Expr*) * (per_count[fi] + 1));
            sub[0] = styles[fi]; styles[fi] = NULL;
            for (size_t j = 0; j < per_count[fi]; j++) sub[1 + j] = per[fi][j];
            prims[prim_count++] = expr_new_function(expr_new_symbol(SYM_List), sub, per_count[fi] + 1);
            free(sub);
        } else {
            if (multi) { prims[prim_count++] = styles[fi]; styles[fi] = NULL; }
            for (size_t j = 0; j < per_count[fi]; j++) prims[prim_count++] = per[fi][j];
        }
        expr_free(styles[fi]);
        free(per[fi]);
    }
    free(styles); free(scoped); free(per); free(per_count);

    Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, prim_count);
    free(prims);
    return prim_list;
}

/* The Mesh entry of $PlotResample: {Mesh value, MeshStyle}, None for an
 * option not given. */
static Expr* mesh_meta(const PlotSampleOpts* sopts) {
    Expr* a[2] = { sopts->mesh_rhs ? expr_copy(sopts->mesh_rhs) : expr_new_symbol(SYM_None),
                   sopts->mesh_style ? expr_copy(sopts->mesh_style) : expr_new_symbol(SYM_None) };
    return expr_new_function(expr_new_symbol(SYM_List), a, 2);
}

/* Build the hidden $PlotResample[var, {bodies}, {opts...}] node embedded in
 * the returned Graphics[...], capturing everything plot_resample needs to
 * re-sample later -- including ColorFunction/Filling/RegionFunction/
 * Exclusions, so zooming doesn't silently drop them. $PlotResample is
 * HoldAll, so the bodies and held option values survive the Graphics
 * re-evaluation unevaluated. */
static Expr* build_resample_meta(Expr** bodies, size_t nfun, Expr* var,
                                  const PlotSampleOpts* sopts) {
    Expr** bcopies = malloc(sizeof(Expr*) * (nfun > 0 ? nfun : 1));
    for (size_t i = 0; i < nfun; i++) bcopies[i] = expr_copy(bodies[i]);
    Expr* blist = expr_new_function(expr_new_symbol(SYM_List), bcopies, nfun);
    free(bcopies);

    Expr* none_expr = expr_new_symbol(SYM_None);
    Expr* oargs[10] = {
        expr_new_integer(sopts->plot_points),
        expr_new_integer(sopts->max_recursion),
        expr_new_integer(sopts->max_plot_points),
        /* Mesh as {held value, held MeshStyle}, re-read on re-sampling */
        mesh_meta(sopts),
        sopts->region_function ? expr_copy(sopts->region_function) : expr_copy(none_expr),
        sopts->exclusions ? expr_copy(sopts->exclusions)
            : (sopts->auto_exclusions ? expr_new_symbol(SYM_Automatic) : expr_copy(none_expr)),
        sopts->color_function ? expr_copy(sopts->color_function) : expr_copy(none_expr),
        expr_new_integer(sopts->color_function_scaling ? 1 : 0),
        sopts->filling ? expr_copy(sopts->filling) : expr_copy(none_expr),
        sopts->filling_style ? expr_copy(sopts->filling_style) : expr_copy(none_expr),
    };
    expr_free(none_expr);
    Expr* opts_list = expr_new_function(expr_new_symbol(SYM_List), oargs, 10);

    Expr* margs[3] = { expr_copy(var), blist, opts_list };
    return expr_new_function(expr_new_symbol(SYM_PlotResample), margs, 3);
}

static Expr* opt_or_none(Expr* e) {
    return (e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_None) ? NULL : e;
}

/* Re-read a stored Mesh: the {value, style} pair of mesh_meta (a 0/1
 * integer from an older result is None/All). */
static void mesh_from_meta(PlotSampleOpts* sopts, Expr* m) {
    gfx_mesh_parse(NULL, 1, &sopts->mesh);
    if (m->type == EXPR_INTEGER) {
        if (m->data.integer != 0) sopts->mesh.axis[0].kind = GFX_MESH_ALL;
        return;
    }
    if (m->type != EXPR_FUNCTION || m->data.function.arg_count != 2) return;
    Expr* v = opt_or_none(m->data.function.args[0]);
    if (v) { gfx_mesh_option(v, 1, &sopts->mesh); sopts->mesh_rhs = v; }
    sopts->mesh_style = opt_or_none(m->data.function.args[1]);
}

Expr* plot_resample(const Expr* graphics_expr, double xmin, double xmax,
                    double yclip_lo, double yclip_hi) {
    if (!graphics_expr || graphics_expr->type != EXPR_FUNCTION || !(xmin < xmax)) return NULL;

    /* Locate the $PlotResample[var, {bodies}, {opts...}] metadata arg. */
    const Expr* meta = NULL;
    size_t argc = graphics_expr->data.function.arg_count;
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = graphics_expr->data.function.args[i];
        if (a && a->type == EXPR_FUNCTION && a->data.function.head
            && a->data.function.head->type == EXPR_SYMBOL
            && a->data.function.head->data.symbol.name == SYM_PlotResample
            && a->data.function.arg_count == 3) { meta = a; break; }
    }
    if (!meta) return NULL;

    Expr* var = meta->data.function.args[0];
    Expr* blist = meta->data.function.args[1];
    Expr* olist = meta->data.function.args[2];
    if (!var || var->type != EXPR_SYMBOL) return NULL;
    if (!blist || blist->type != EXPR_FUNCTION || !blist->data.function.head
        || blist->data.function.head->type != EXPR_SYMBOL
        || blist->data.function.head->data.symbol.name != SYM_List) return NULL;
    if (!olist || olist->type != EXPR_FUNCTION || olist->data.function.arg_count != 10) return NULL;

    PlotSampleOpts sopts = {
        .plot_points = 50, .max_recursion = 6, .max_plot_points = -1,
        .region_function = NULL, .exclusions = NULL, .color_function = NULL,
        .color_function_scaling = true, .filling = NULL, .filling_style = NULL,
        /* Re-sample against the current zoom's visible band so detail tracks
         * what's on screen (a degenerate band from the caller disables it). */
        .yclip_lo = yclip_lo, .yclip_hi = yclip_hi,
    };
    /* The Graphics' PlotStyle is the one the original draw was styled with. */
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = graphics_expr->data.function.args[i];
        if (is_rule_arg((Expr*)a) && a->data.function.args[0]->type == EXPR_SYMBOL
            && a->data.function.args[0]->data.symbol.name == SYM_PlotStyle) {
            sopts.plot_style = a->data.function.args[1];
            break;
        }
    }
    Expr** o = olist->data.function.args;
    if (o[0]->type == EXPR_INTEGER && o[0]->data.integer >= 2) sopts.plot_points = (long)o[0]->data.integer;
    if (o[1]->type == EXPR_INTEGER && o[1]->data.integer >= 0) sopts.max_recursion = (int)o[1]->data.integer;
    if (o[2]->type == EXPR_INTEGER) sopts.max_plot_points = (long)o[2]->data.integer;
    mesh_from_meta(&sopts, o[3]);
    sopts.region_function = opt_or_none(o[4]);
    set_exclusions(&sopts, o[5]);
    sopts.color_function = opt_or_none(o[6]);
    if (o[7]->type == EXPR_INTEGER) sopts.color_function_scaling = (o[7]->data.integer != 0);
    sopts.filling = opt_or_none(o[8]);
    sopts.filling_style = opt_or_none(o[9]);

    /* Re-sampling has no single-curve PlotStyle handy here; NULL just skips
     * the Filling restore-color step (the original draw's colour directive,
     * already in the static primitive list's defaults, stays in force). */
    Expr* out = build_plot_primitives(blist->data.function.args, blist->data.function.arg_count,
                                      var, xmin, xmax, &sopts, NULL);
    gfx_mesh_free(&sopts.mesh);
    return out;
}

Expr* builtin_plot(Expr* res) {
    size_t argc = res->data.function.arg_count;
    /* Plot[f], Plot[f, x], Plot[f, opts...]: no iterator range, so estimate
     * one (Plot`EstimatePlotRange) and plot over it. */
    if (argc == 1 || (argc >= 2 && (res->data.function.args[1]->type == EXPR_SYMBOL
                                    || is_rule_arg(res->data.function.args[1])))) {
        Expr* rw = plot_auto_range_rewrite(res, 1, "Plot");
        if (!rw) return NULL;
        Expr* out = builtin_plot(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 2) return NULL;

    Expr* f = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];

    /* A body that evaluates to a list (Table[x^n, {n, 3}], a symbol holding
     * {f1, f2}) plots each element (audit Plot#1). */
    if (!(f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL && f->data.function.head->data.symbol.name == SYM_List)) {
        Expr* rd = plot_redispatch_list_body(res, 1);
        if (rd) return rd;
    }

    double xmin, xmax;
    if (!plot_range_bounds("Plot", spec, &xmin, &xmax)) return NULL;
    IterSpec ispec;
    if (!iter_spec_parse(spec, &ispec)) return NULL;
    if (ispec.kind != ITER_KIND_RANGE || !ispec.var) { iter_spec_free(&ispec); return NULL; }

    /* PlotLegends is consumed directly here (not via split_options/sopts)
     * since it only affects the separate $PlotLegendData metadata, not
     * sampling. Scan for it (and validate/evaluate it) before split_options
     * runs so a malformed value can still decline the whole call cleanly. */
    Expr* legends = NULL;
    for (size_t i = 2; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) continue;
        Expr* lhs = arg->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_PlotLegends) {
            legends = evaluate(arg->data.function.args[1]);
        }
    }

    PlotSampleOpts sopts;
    Expr** passthrough = NULL;
    size_t passthrough_count = 0;
    Expr* single_color = NULL;
    if (!split_options(res, &sopts, &passthrough, &passthrough_count, &single_color)) {
        iter_spec_free(&ispec);
        expr_free(legends);
        return NULL;
    }

    /* One curve (Plot[f, …]) or several (Plot[{f1, f2, …}, …]). A List head
     * on the first argument is the multi-curve form. */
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
        bodies = &single;               /* borrowed */
    }

    /* Sample every curve (shadowing the iterator variable) into the initial
     * primitive list shown at the home view.  Nothing plottable -- Plot[{}],
     * a body never real on the range (I x, Indeterminate, an undefined f) --
     * is an empty plot, Graphics[{}, ...], as in the reference (audit
     * Plot#2/#3), not an unevaluated call. */
    PlotBand band = {0};
    size_t pr = 0;
    while (pr < passthrough_count) {
        Expr* lhs = passthrough[pr]->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_PlotRange) break;
        pr++;
    }
    Expr* range = pr < passthrough_count ? passthrough[pr]->data.function.args[1] : NULL;
    if ((!range || (range->type == EXPR_SYMBOL && range->data.symbol.name == SYM_Automatic))
        && sopts.sf_x == SF_NONE && sopts.sf_y == SF_NONE && !sopts.region_function
        && !sopts.filling && sopts.auto_exclusions && !sopts.exclusions)
        sopts.band = &band;

    Expr* prim_list = build_plot_primitives(bodies, nfun, ispec.var, xmin, xmax, &sopts, single_color);
    if (!prim_list) prim_list = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);

    Expr* legend_meta = NULL;
    if (legends && nfun == 1 && sopts.plot_style) {
        bool scoped;
        Expr* base = head_is(sopts.plot_style, SYM_List) && sopts.plot_style->data.function.arg_count > 1
                   ? palette_color(0) : plot_default_color();
        Expr* style = plot_series_style(sopts.plot_style, 0, 1, base, &scoped);
        legend_meta = build_legend_meta_resolved(legends, bodies, 1, &style);
        expr_free(style);
        expr_free(base);
    } else {
        legend_meta = build_legend_meta_styled(legends, bodies, nfun, single_color, sopts.plot_style);
    }
    expr_free(legends);
    expr_free(single_color);

    /* Capture f/var/options so the renderer can re-sample at the current
     * zoom (see plot_resample) -- this is what keeps a magnified Sin[1/x^2]
     * smooth rather than revealing the original coarse grid. */
    Expr* meta = build_resample_meta(bodies, nfun, ispec.var, &sopts);
    gfx_mesh_free(&sopts.mesh);
    iter_spec_free(&ispec);

    /* A numeric PlotRange is stored resolved: PlotRange -> s is {-s, s} in y
     * over the whole x domain here, but {-s, s} on every axis of a Graphics,
     * so the bare value would change meaning in Show (issue #208).  Under
     * ScalingFunctions the primitives are in scaled coordinates and the value
     * is left as given. */
    if (sopts.sf_x == SF_NONE && sopts.sf_y == SF_NONE)
        gfx_store_plot_range("Plot", passthrough, &passthrough_count, prim_list, 2, 1, &xmin, &xmax);

    /* Only the display range changes. The complete lines are still available
     * to Show[..., PlotRange -> All]. The spare padding slot is unused for
     * an automatic range. */
    if (band.clipped) {
        double lo[2] = { xmin, band.extent.lo[0] }, hi[2] = { xmax, band.extent.hi[0] };
        Expr* a[2] = { expr_new_symbol(SYM_PlotRange), gfx_range_value(lo, hi, 2) };
        if (pr < passthrough_count) expr_free(passthrough[pr]);
        else passthrough_count++;
        passthrough[pr] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }

    /* Emit $ScalingMeta when at least one axis uses a non-identity scale so
     * the renderer can draw logarithmic tick labels. */
    emit_scaling_meta(sopts.sf_x, sopts.sf_y, &passthrough, &passthrough_count);

    size_t gargc = 1 + passthrough_count + 1 + (legend_meta ? 1 : 0);
    Expr** gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = prim_list;
    for (size_t i = 0; i < passthrough_count; i++) gargs[1 + i] = passthrough[i];
    gargs[1 + passthrough_count] = meta;
    if (legend_meta) gargs[gargc - 1] = legend_meta;
    free(passthrough);

    Expr* graphics = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, gargc);
    free(gargs);

    /* The REPL front end renders any top-level Graphics[...] result, so
     * we just return the object (no graphics_show here). See repl.c. */
    return graphics;
}
