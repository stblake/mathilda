/* plot_common.c — see plot_common.h. Extracted from plot.c so Plot3D
 * (plot3d.c) reuses the exact same option/evaluation idioms as Plot. */

#include "plot_common.h"
#include "graphics_options.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "print.h"
#include "numeric.h"
#include "message.h"
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

bool expr_to_real_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real; return true; }
    if (e->type == EXPR_BIGINT)  { *out = numeric_mpz_to_double(e->data.bigint); return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)   { *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true; }
#endif
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational) {
        Expr* n = e->data.function.args[0];
        Expr* d = e->data.function.args[1];
        if (n->type == EXPR_INTEGER && d->type == EXPR_INTEGER && d->data.integer != 0) {
            *out = (double)n->data.integer / (double)d->data.integer;
            return true;
        }
    }
    return false;
}

/* "Nice" tick step (1/2/5 x 10^k) for a range and a target count. */
double gfx_nice_step(double range, int target) {
    if (range <= 0 || target < 1) return 1.0;
    double raw = range / target;
    double mag = pow(10.0, floor(log10(raw)));
    double n = raw / mag;
    double nice = (n < 1.5) ? 1 : (n < 3) ? 2 : (n < 7) ? 5 : 10;
    return nice * mag;
}

bool numericize_bound(Expr* e, double* out) {
    Expr* n_arg[1] = { expr_copy(e) };
    Expr* n_call = expr_new_function(expr_new_symbol(SYM_N), n_arg, 1);
    Expr* result = evaluate(n_call);
    expr_free(n_call);
    bool ok = expr_to_real_double(result, out) && isfinite(*out);
    expr_free(result);
    return ok;
}

bool plot_range_bounds(const char* head, const Expr* spec, double* lo, double* hi) {
    bool shape = spec && spec->type == EXPR_FUNCTION
                 && spec->data.function.head->type == EXPR_SYMBOL
                 && spec->data.function.head->data.symbol.name == SYM_List
                 && spec->data.function.arg_count == 3
                 && spec->data.function.args[0]->type == EXPR_SYMBOL;
    char* ss = NULL;
    if (!shape) {
        ss = expr_to_string((Expr*)spec);
        mth_message(head, "pllim", "Range specification %s is not of the form {x, xmin, xmax}.",
                    ss ? ss : "?");
        free(ss);
        return false;
    }
    const char* var = spec->data.function.args[0]->data.symbol.name;
    for (int k = 1; k <= 2; k++) {
        Expr* b = spec->data.function.args[k];
        double v;
        if (!numericize_bound(b, &v)) {
            char* bs = expr_to_string(b);
            ss = expr_to_string((Expr*)spec);
            mth_message(head, "plln", "Limiting value %s in %s is not a machine-sized real number.",
                        bs ? bs : "?", ss ? ss : "?");
            free(bs); free(ss);
            return false;
        }
        if (k == 1) *lo = v; else *hi = v;
    }
    if (*lo == *hi) {
        ss = expr_to_string((Expr*)spec);
        mth_message(head, "plld", "Endpoints for %s in %s must have distinct machine-precision numerical values.",
                    var, ss ? ss : "?");
        free(ss);
        return false;
    }
    if (*lo > *hi) { double t = *lo; *lo = *hi; *hi = t; }
    return true;
}

/* A non-empty List whose every element is a rule or such a List. */
static bool is_option_list(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.head->data.symbol.name != SYM_List || e->data.function.arg_count == 0)
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* a = e->data.function.args[i];
        if (!is_rule_arg(a) && !is_option_list(a)) return false;
    }
    return true;
}

static void splice_rules(const Expr* e, Expr** out, size_t* n) {
    if (is_option_list(e)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            splice_rules(e->data.function.args[i], out, n);
    } else {
        out[(*n)++] = expr_copy((Expr*)e);
    }
}

static size_t count_rules(const Expr* e) {
    if (!is_option_list(e)) return 1;
    size_t k = 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) k += count_rules(e->data.function.args[i]);
    return k;
}

Expr* plot_splice_option_lists(const Expr* res, size_t from) {
    size_t argc = res->data.function.arg_count;
    bool any = false;
    size_t total = 0;
    for (size_t i = 0; i < argc; i++) {
        const Expr* a = res->data.function.args[i];
        if (i >= from && is_option_list(a)) { any = true; total += count_rules(a); }
        else total++;
    }
    if (!any) return NULL;
    Expr** args = malloc(sizeof(Expr*) * total);
    size_t n = 0;
    for (size_t i = 0; i < argc; i++) {
        const Expr* a = res->data.function.args[i];
        if (i >= from) splice_rules(a, args, &n);
        else args[n++] = expr_copy((Expr*)a);
    }
    Expr* out = expr_new_function(expr_copy(res->data.function.head), args, n);
    free(args);
    return out;
}

bool is_rule_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    return (h->data.symbol.name == SYM_Rule || h->data.symbol.name == SYM_RuleDelayed)
        && e->data.function.arg_count == 2;
}

bool parse_long_value(Expr* rhs, long* out) {
    Expr* v = evaluate(rhs);
    bool ok = (v->type == EXPR_INTEGER);
    if (ok) *out = (long)v->data.integer;
    expr_free(v);
    return ok;
}

Expr* palette_color(size_t i) {
    static const double pal[][3] = {
        { 0.368417, 0.506779, 0.709798 },
        { 0.880722, 0.611041, 0.142051 },
        { 0.560181, 0.691569, 0.194885 },
        { 0.922526, 0.385626, 0.209179 },
        { 0.528488, 0.470624, 0.701351 },
        { 0.772079, 0.431554, 0.102387 },
        { 0.363898, 0.618501, 0.782349 },
        { 1.000000, 0.750000, 0.000000 },
        { 0.647624, 0.378160, 0.614037 },
        { 0.571589, 0.586483, 0.000000 },
    };
    size_t k = i % (sizeof(pal) / sizeof(pal[0]));
    Expr* a[3] = { expr_new_real(pal[k][0]), expr_new_real(pal[k][1]), expr_new_real(pal[k][2]) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
}

bool eval_region(Expr* region_fn, double x, double y) {
    Expr* args2[2] = { expr_new_real(x), expr_new_real(y) };
    Expr* call2 = expr_new_function(expr_copy(region_fn), args2, 2);
    /* A user callback: a Throw / Abort it raises is parked for the plot's
     * frame (eval_callback), not dropped with the non-Boolean value. */
    Expr* r2 = eval_callback(call2);
    expr_free(call2); /* evaluate() borrows its argument; the call node is ours to free */
    bool true2 = (r2->type == EXPR_SYMBOL && r2->data.symbol.name == SYM_True);
    bool false2 = (r2->type == EXPR_SYMBOL && r2->data.symbol.name == SYM_False);
    expr_free(r2);
    if (true2) return true;
    if (false2) return false;

    /* The 2-arg call didn't resolve to a boolean (likely a 1-arg function,
     * e.g. Function[x, x > 0]) -- retry with just x. */
    Expr* args1[1] = { expr_new_real(x) };
    Expr* call1 = expr_new_function(expr_copy(region_fn), args1, 1);
    Expr* r1 = eval_callback(call1);
    expr_free(call1);
    bool ok = (r1->type == EXPR_SYMBOL && r1->data.symbol.name == SYM_True);
    expr_free(r1);
    return ok;
}

static bool is_color_head(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && (e->data.function.head->data.symbol.name == SYM_RGBColor
            || e->data.function.head->data.symbol.name == SYM_GrayLevel
            || e->data.function.head->data.symbol.name == SYM_Hue
            || e->data.function.head->data.symbol.name == SYM_CMYKColor);
}

Expr* eval_color_function(Expr* color_fn, double x, double y,
                           double xmin, double xmax, bool scaling) {
    if (color_fn->type == EXPR_STRING) {
        double t = (xmax > xmin) ? (x - xmin) / (xmax - xmin) : 0.0;
        Expr* c = named_color_ramp(color_fn->data.string, t);
        if (c) return c;
    }

    double cx = (scaling && xmax > xmin) ? (x - xmin) / (xmax - xmin) : x;

    Expr* args2[2] = { expr_new_real(cx), expr_new_real(y) };
    Expr* call2 = expr_new_function(expr_copy(color_fn), args2, 2);
    Expr* r2 = evaluate(call2);
    expr_free(call2);
    if (is_color_head(r2)) return r2;
    expr_free(r2);

    Expr* args1[1] = { expr_new_real(cx) };
    Expr* call1 = expr_new_function(expr_copy(color_fn), args1, 1);
    Expr* r1 = evaluate(call1);
    expr_free(call1);
    if (is_color_head(r1)) return r1;
    expr_free(r1);

    Expr* a[1] = { expr_new_real(0.5) };
    return expr_new_function(expr_new_symbol(SYM_GrayLevel), a, 1);
}

Expr* eval_color_function3(Expr* color_fn,
                            double x,    double y,    double z,
                            double xmin, double xmax,
                            double ymin, double ymax,
                            double zmin, double zmax,
                            bool scaling) {
    if (color_fn->type == EXPR_STRING) {
        double t = (zmax > zmin) ? (z - zmin) / (zmax - zmin) : 0.0;
        if (strcmp(color_fn->data.string, "Rainbow") == 0) {
            /* 3D Rainbow: inverted height-based sweep (cold blue at top → red at bottom). */
            Expr* a[1] = { expr_new_real((1.0 - t) * 0.8) };
            return expr_new_function(expr_new_symbol(SYM_Hue), a, 1);
        }
        Expr* c = named_color_ramp(color_fn->data.string, t);
        if (c) return c;
    }

    double xs = (scaling && xmax > xmin) ? (x - xmin) / (xmax - xmin) : x;
    double ys = (scaling && ymax > ymin) ? (y - ymin) / (ymax - ymin) : y;
    double zs = (scaling && zmax > zmin) ? (z - zmin) / (zmax - zmin) : z;

    /* Try f[xs, ys, zs] first (Mathematica's Plot3D ColorFunction convention). */
    Expr* args3[3] = { expr_new_real(xs), expr_new_real(ys), expr_new_real(zs) };
    Expr* call3 = expr_new_function(expr_copy(color_fn), args3, 3);
    Expr* r3 = evaluate(call3);
    expr_free(call3);
    if (is_color_head(r3)) return r3;
    expr_free(r3);

    /* Fall back to f[xs, zs] — common for height-coloured ramps. */
    Expr* args2[2] = { expr_new_real(xs), expr_new_real(zs) };
    Expr* call2 = expr_new_function(expr_copy(color_fn), args2, 2);
    Expr* r2 = evaluate(call2);
    expr_free(call2);
    if (is_color_head(r2)) return r2;
    expr_free(r2);

    /* Last resort: f[zs] — a univariate colour ramp indexed by height. */
    Expr* args1[1] = { expr_new_real(zs) };
    Expr* call1 = expr_new_function(expr_copy(color_fn), args1, 1);
    Expr* r1 = evaluate(call1);
    expr_free(call1);
    if (is_color_head(r1)) return r1;
    expr_free(r1);

    Expr* a[1] = { expr_new_real(0.5) };
    return expr_new_function(expr_new_symbol(SYM_GrayLevel), a, 1);
}

/* build_legend_meta — shared by Plot, ParametricPlot, and Plot3D.
 *
 * `legends`: already-evaluated PlotLegends value (Automatic, "Expressions",
 *   or an explicit {label1, label2, ...} List).  If NULL or resolves to None,
 *   returns NULL (no legend).
 * `bodies`: the nfun body/curve-spec expressions used as auto-labels.
 * `single_color`: the resolved PlotStyle color for single-curve plots
 *   (NULL falls back to palette_color(0)).
 *
 * Returns a fresh $PlotLegendData[{color1,label1}, ...] node, or NULL.
 * The renderer (render.c: draw_legend) reads it at display time. */
static Expr* legend_meta_from_colors(Expr* legends, Expr** bodies, size_t nfun, Expr** colors);

Expr* build_legend_meta(Expr* legends, Expr** bodies, size_t nfun, Expr* single_color) {
    return build_legend_meta_styled(legends, bodies, nfun, single_color, NULL);
}

Expr* build_legend_meta_styled(Expr* legends, Expr** bodies, size_t nfun,
                               Expr* single_color, const Expr* style) {
    if (!legends) return NULL;
    if (legends->type == EXPR_SYMBOL && legends->data.symbol.name == SYM_None) return NULL;
    if (nfun == 0) return NULL;

    bool multi = (nfun > 1);
    Expr** colors = malloc(sizeof(Expr*) * nfun);
    for (size_t i = 0; i < nfun; i++) {
        Expr* color = multi ? palette_color(i)
                            : (single_color ? expr_copy(single_color) : palette_color(0));
        if (style) {
            /* The swatch shows the colour the curve is actually drawn in. */
            bool scoped;
            Expr* cs = plot_curve_style(style, i, color, &scoped);
            Expr* c2 = plot_style_color(cs, color);
            expr_free(cs);
            expr_free(color);
            color = c2;
        }
        colors[i] = color;
    }
    Expr* result = legend_meta_from_colors(legends, bodies, nfun, colors);
    free(colors);
    return result;
}

Expr* build_legend_meta_resolved(Expr* legends, Expr** bodies, size_t nfun,
                                 Expr* const* styles) {
    if (!legends) return NULL;
    if (legends->type == EXPR_SYMBOL && legends->data.symbol.name == SYM_None) return NULL;
    if (nfun == 0) return NULL;
    Expr** colors = malloc(sizeof(Expr*) * nfun);
    for (size_t i = 0; i < nfun; i++) {
        Expr* base = palette_color(i);
        colors[i] = styles && styles[i] ? plot_style_color(styles[i], base) : expr_copy(base);
        expr_free(base);
    }
    Expr* result = legend_meta_from_colors(legends, bodies, nfun, colors);
    free(colors);
    return result;
}

/* $PlotLegendData[{colors[i], label_i}, ...]; takes ownership of each colors[i]
 * (not of the array). Labels come from an explicit list, else the bodies. */
static Expr* legend_meta_from_colors(Expr* legends, Expr** bodies, size_t nfun, Expr** colors) {
    bool explicit_list = (legends->type == EXPR_FUNCTION
                          && legends->data.function.head->type == EXPR_SYMBOL
                          && legends->data.function.head->data.symbol.name == SYM_List);
    Expr** entries = malloc(sizeof(Expr*) * nfun);
    for (size_t i = 0; i < nfun; i++) {
        Expr* color = colors[i];
        Expr* label;
        if (explicit_list && i < legends->data.function.arg_count) {
            label = expr_copy(legends->data.function.args[i]);
        } else {
            char* s = (bodies && bodies[i]) ? expr_to_string(bodies[i]) : NULL;
            label = expr_new_string(s ? s : "");
            free(s);
        }
        Expr* a[2] = { color, label };
        entries[i] = expr_new_function(expr_new_symbol(SYM_List), a, 2);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_PlotLegendData), entries, nfun);
    free(entries);
    return result;
}

/* thermal_rgb — 5-stop RGB interpolation approximating Mathematica's default
 * StreamPlot speed colormap: dark blue-purple at t=0, bright yellow at t=1. */
void thermal_rgb(double t, double* r, double* g, double* b) {
    static const double stops[5][3] = {
        { 0.04, 0.00, 0.30 }, /* dark blue-purple */
        { 0.40, 0.00, 0.60 }, /* purple           */
        { 0.80, 0.10, 0.20 }, /* red              */
        { 1.00, 0.55, 0.00 }, /* orange           */
        { 1.00, 0.95, 0.20 }, /* bright yellow    */
    };
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    double idx = t * 4.0;
    int    i   = (int)idx;
    if (i > 3) i = 3;
    double f = idx - (double)i;
    *r = stops[i][0] + f * (stops[i + 1][0] - stops[i][0]);
    *g = stops[i][1] + f * (stops[i + 1][1] - stops[i][1]);
    *b = stops[i][2] + f * (stops[i + 1][2] - stops[i][2]);
}

/* cool_tones_rgb — near-white ice blue (t=0) → deep navy/indigo (t=1). */
void cool_tones_rgb(double t, double* r, double* g, double* b) {
    static const double stops[5][3] = {
        { 0.91, 0.96, 1.00 }, /* near-white, ice-blue tint */
        { 0.53, 0.78, 0.96 }, /* light sky blue            */
        { 0.18, 0.50, 0.83 }, /* cornflower blue           */
        { 0.07, 0.23, 0.60 }, /* royal/cobalt blue         */
        { 0.02, 0.08, 0.35 }, /* deep navy/indigo          */
    };
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    double idx = t * 4.0;
    int    i   = (int)idx;
    if (i > 3) i = 3;
    double f = idx - (double)i;
    *r = stops[i][0] + f * (stops[i + 1][0] - stops[i][0]);
    *g = stops[i][1] + f * (stops[i + 1][1] - stops[i][1]);
    *b = stops[i][2] + f * (stops[i + 1][2] - stops[i][2]);
}

/* warm_tones_rgb — pale cream (t=0) → amber → orange → deep crimson (t=1). */
void warm_tones_rgb(double t, double* r, double* g, double* b) {
    static const double stops[5][3] = {
        { 1.00, 0.97, 0.80 }, /* pale cream/yellow */
        { 1.00, 0.80, 0.38 }, /* warm amber        */
        { 0.95, 0.48, 0.08 }, /* orange            */
        { 0.78, 0.14, 0.06 }, /* red-orange        */
        { 0.45, 0.03, 0.03 }, /* deep crimson      */
    };
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    double idx = t * 4.0;
    int    i   = (int)idx;
    if (i > 3) i = 3;
    double f = idx - (double)i;
    *r = stops[i][0] + f * (stops[i + 1][0] - stops[i][0]);
    *g = stops[i][1] + f * (stops[i + 1][1] - stops[i][1]);
    *b = stops[i][2] + f * (stops[i + 1][2] - stops[i][2]);
}

/* ---------------------------------------------------------------------- */
/* Perceptually-uniform colormaps (matplotlib/viridisLite) + "Haze".       */
/*                                                                          */
/* Each of viridis/magma/plasma/inferno/cividis is a 32-stop resampling of  */
/* the authoritative 256-entry matplotlib table (linear-interp error is     */
/* sub-perceptual). "Haze" is Sam Blake's palette, reproduced exactly from  */
/* its LinearSegmentedColormap definition: 7 anchors at non-uniform         */
/* positions (white→pink→blue→green→yellow→orange→red).                     */
/* ---------------------------------------------------------------------- */

static const double viridis_stops[32][3] = {
    { 0.267004, 0.004874, 0.329415 }, { 0.277018, 0.050344, 0.375715 },
    { 0.282327, 0.094955, 0.417331 }, { 0.282623, 0.140926, 0.457517 },
    { 0.278012, 0.180367, 0.486697 }, { 0.269308, 0.218818, 0.509577 },
    { 0.257322, 0.256130, 0.526563 }, { 0.241237, 0.296485, 0.539709 },
    { 0.225863, 0.330805, 0.547314 }, { 0.210503, 0.363727, 0.552206 },
    { 0.195860, 0.395433, 0.555276 }, { 0.182256, 0.426184, 0.557120 },
    { 0.168126, 0.459988, 0.558082 }, { 0.156270, 0.489624, 0.557936 },
    { 0.144759, 0.519093, 0.556572 }, { 0.133743, 0.548535, 0.553541 },
    { 0.123463, 0.581687, 0.547445 }, { 0.119423, 0.611141, 0.538982 },
    { 0.124780, 0.640461, 0.527068 }, { 0.143303, 0.669459, 0.511215 },
    { 0.180653, 0.701402, 0.488189 }, { 0.226397, 0.728888, 0.462789 },
    { 0.281477, 0.755203, 0.432552 }, { 0.344074, 0.780029, 0.397381 },
    { 0.412913, 0.803041, 0.357269 }, { 0.496615, 0.826376, 0.306377 },
    { 0.575563, 0.844566, 0.256415 }, { 0.657642, 0.860219, 0.203082 },
    { 0.741388, 0.873449, 0.149561 }, { 0.835270, 0.886029, 0.102646 },
    { 0.916242, 0.896091, 0.100717 }, { 0.993248, 0.906157, 0.143936 },
};

static const double magma_stops[32][3] = {
    { 0.001462, 0.000466, 0.013866 }, { 0.013708, 0.011771, 0.068667 },
    { 0.039608, 0.031090, 0.133515 }, { 0.078815, 0.054184, 0.211667 },
    { 0.118405, 0.066479, 0.286321 }, { 0.165308, 0.067911, 0.361816 },
    { 0.218512, 0.061158, 0.425392 }, { 0.278493, 0.061978, 0.469190 },
    { 0.329114, 0.075972, 0.489287 }, { 0.378211, 0.095332, 0.500067 },
    { 0.426877, 0.115395, 0.505714 }, { 0.475780, 0.134577, 0.507921 },
    { 0.531507, 0.154739, 0.506895 }, { 0.581819, 0.171596, 0.502777 },
    { 0.632805, 0.187893, 0.495332 }, { 0.684224, 0.204286, 0.484219 },
    { 0.742004, 0.224025, 0.467018 }, { 0.792427, 0.244242, 0.447543 },
    { 0.840636, 0.268953, 0.424666 }, { 0.884651, 0.300530, 0.400047 },
    { 0.925937, 0.346844, 0.374959 }, { 0.953099, 0.397563, 0.361438 },
    { 0.971582, 0.454210, 0.361030 }, { 0.983485, 0.513280, 0.374198 },
    { 0.990871, 0.572706, 0.398714 }, { 0.995480, 0.639027, 0.436607 },
    { 0.997186, 0.697349, 0.477182 }, { 0.997138, 0.755190, 0.522806 },
    { 0.995680, 0.812706, 0.572645 }, { 0.992831, 0.877168, 0.633109 },
    { 0.989815, 0.934329, 0.690198 }, { 0.987053, 0.991438, 0.749504 },
};

static const double plasma_stops[32][3] = {
    { 0.050383, 0.029803, 0.527975 }, { 0.132381, 0.022258, 0.563250 },
    { 0.193374, 0.018354, 0.590330 }, { 0.254627, 0.013882, 0.615419 },
    { 0.306210, 0.008902, 0.633694 }, { 0.356359, 0.003798, 0.647810 },
    { 0.405503, 0.000678, 0.656977 }, { 0.459623, 0.003574, 0.660277 },
    { 0.506454, 0.016333, 0.656202 }, { 0.551715, 0.043136, 0.645277 },
    { 0.595011, 0.077190, 0.627917 }, { 0.636008, 0.112092, 0.605205 },
    { 0.679160, 0.151848, 0.575189 }, { 0.714883, 0.187299, 0.546338 },
    { 0.748289, 0.222711, 0.516834 }, { 0.779604, 0.258078, 0.487539 },
    { 0.812612, 0.297928, 0.455338 }, { 0.840155, 0.333580, 0.427455 },
    { 0.866078, 0.369660, 0.400126 }, { 0.890340, 0.406398, 0.373130 },
    { 0.915471, 0.448807, 0.342890 }, { 0.935630, 0.487712, 0.315952 },
    { 0.953428, 0.527960, 0.288883 }, { 0.968526, 0.569700, 0.261721 },
    { 0.980556, 0.613039, 0.234646 }, { 0.989935, 0.663787, 0.204859 },
    { 0.994103, 0.710698, 0.180097 }, { 0.993851, 0.759304, 0.159092 },
    { 0.988648, 0.809579, 0.145357 }, { 0.976265, 0.868016, 0.143351 },
    { 0.959276, 0.921407, 0.151566 }, { 0.940015, 0.975158, 0.131326 },
};

static const double inferno_stops[32][3] = {
    { 0.001462, 0.000466, 0.013866 }, { 0.013995, 0.011225, 0.071862 },
    { 0.042253, 0.028139, 0.141141 }, { 0.087411, 0.044556, 0.224813 },
    { 0.135778, 0.046856, 0.299776 }, { 0.190367, 0.039309, 0.361447 },
    { 0.244967, 0.037055, 0.400007 }, { 0.303568, 0.049396, 0.422182 },
    { 0.354032, 0.066925, 0.430906 }, { 0.403894, 0.085580, 0.433179 },
    { 0.453651, 0.103848, 0.430498 }, { 0.503493, 0.121575, 0.423356 },
    { 0.559624, 0.141346, 0.410078 }, { 0.609330, 0.159474, 0.393589 },
    { 0.658463, 0.178962, 0.372748 }, { 0.706500, 0.200728, 0.347777 },
    { 0.758422, 0.229097, 0.315266 }, { 0.801871, 0.258674, 0.283099 },
    { 0.841969, 0.292933, 0.248564 }, { 0.878001, 0.332060, 0.212268 },
    { 0.912966, 0.381636, 0.169755 }, { 0.938675, 0.430091, 0.130438 },
    { 0.959114, 0.482014, 0.089499 }, { 0.974176, 0.536780, 0.048392 },
    { 0.983779, 0.593849, 0.023770 }, { 0.987926, 0.660250, 0.051750 },
    { 0.985566, 0.720782, 0.112229 }, { 0.977497, 0.782258, 0.185923 },
    { 0.964394, 0.843848, 0.273391 }, { 0.948683, 0.910473, 0.395289 },
    { 0.951740, 0.960587, 0.524203 }, { 0.988362, 0.998364, 0.644924 },
};

static const double cividis_stops[32][3] = {
    { 0.000000, 0.135112, 0.304751 }, { 0.000000, 0.157932, 0.357521 },
    { 0.000000, 0.178802, 0.414764 }, { 0.032110, 0.201199, 0.440785 },
    { 0.110658, 0.223170, 0.435067 }, { 0.159733, 0.245221, 0.429528 },
    { 0.199764, 0.267099, 0.425497 }, { 0.239312, 0.291562, 0.423167 },
    { 0.271639, 0.313253, 0.422837 }, { 0.302169, 0.334963, 0.424213 },
    { 0.331474, 0.356744, 0.427144 }, { 0.359916, 0.378641, 0.431501 },
    { 0.391151, 0.403464, 0.438096 }, { 0.418383, 0.425733, 0.445560 },
    { 0.445148, 0.448226, 0.454885 }, { 0.471501, 0.470960, 0.466357 },
    { 0.503185, 0.496851, 0.472305 }, { 0.532829, 0.520135, 0.472401 },
    { 0.562972, 0.543741, 0.470488 }, { 0.593622, 0.567697, 0.466401 },
    { 0.628576, 0.595104, 0.459641 }, { 0.660082, 0.619904, 0.451534 },
    { 0.691971, 0.645145, 0.441491 }, { 0.724274, 0.670859, 0.429194 },
    { 0.756975, 0.697071, 0.414659 }, { 0.794298, 0.727190, 0.395016 },
    { 0.827959, 0.754553, 0.374292 }, { 0.862105, 0.782494, 0.350011 },
    { 0.896818, 0.811030, 0.320982 }, { 0.936660, 0.843841, 0.280876 },
    { 0.973114, 0.873550, 0.234677 }, { 0.995737, 0.909344, 0.217772 },
};

/* Haze — 7 anchors at non-uniform positions (LinearSegmentedColormap). */
static const double haze_stops[7][3] = {
    { 1.000, 1.000, 1.000 },  /* white  */
    { 0.954, 0.752, 0.958 },  /* pink   */
    { 0.316, 0.713, 0.938 },  /* blue   */
    { 0.260, 0.818, 0.484 },  /* green  */
    { 0.944, 0.955, 0.277 },  /* yellow */
    { 0.991, 0.544, 0.051 },  /* orange */
    { 0.914, 0.000, 0.097 },  /* red    */
};
static const double haze_pos[7] = { 0.0, 0.158, 0.438, 0.543, 0.657, 0.845, 1.0 };

/* ramp_lerp — linear interpolation over an n-stop table. When `pos` is NULL the
 * stops are treated as evenly spaced; otherwise pos[] gives each stop's
 * position in [0,1] (must be ascending, pos[0]=0, pos[n-1]=1). */
static void ramp_lerp(double t, const double (*stops)[3], const double* pos,
                      int n, double* r, double* g, double* b) {
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    int i; double f;
    if (pos) {
        i = 0;
        while (i < n - 2 && t > pos[i + 1]) i++;
        double span = pos[i + 1] - pos[i];
        f = (span > 0.0) ? (t - pos[i]) / span : 0.0;
    } else {
        double idx = t * (double)(n - 1);
        i = (int)idx;
        if (i > n - 2) i = n - 2;
        f = idx - (double)i;
    }
    *r = stops[i][0] + f * (stops[i + 1][0] - stops[i][0]);
    *g = stops[i][1] + f * (stops[i + 1][1] - stops[i][1]);
    *b = stops[i][2] + f * (stops[i + 1][2] - stops[i][2]);
}

/* $RaylibVerbose backing flag (see plot_common.h / eval.c sysflag table). */
static bool g_raylib_verbose = false;
void raylib_verbose_set(bool on)  { g_raylib_verbose = on; }
bool raylib_verbose_enabled(void) { return g_raylib_verbose; }

void viridis_rgb(double t, double* r, double* g, double* b) {
    ramp_lerp(t, viridis_stops, NULL, 32, r, g, b);
}

/* The single place the system default colormap is chosen. */
void default_ramp_rgb(double t, double* r, double* g, double* b) {
    viridis_rgb(t, r, g, b);
}

/* Cyclic phase colormap — a soft/pastel cyclic rainbow (the HSV family but
 * desaturated), the default ComplexPlot phase colouring and the "Cyclic" named
 * ramp. 32-stop resampling of the reference bar (docs/design palette.png): a
 * full hue loop cyan→green→yellow→red→magenta→blue→cyan with cyclic endpoints
 * (stop[0] ≈ stop[31]), so the arg=±π wrap has no colour seam. t ∈ [0,1] is the
 * normalised argument, t = (arg+π)/(2π): t=0.5 (arg=0) is red, t=0/1 (arg=±π)
 * is cyan. Softer than pure HSV — the low channels are lifted, which is exactly
 * what makes it read as "nicer" than a saturated hue sweep. */
static const double cyclic_phase_stops[32][3] = {
    { 0.4196, 0.9216, 0.9333 }, { 0.3346, 0.7548, 0.9222 },
    { 0.2378, 0.5763, 0.9175 }, { 0.1371, 0.4058, 0.9216 },
    { 0.0025, 0.2429, 0.9149 }, { 0.0000, 0.1404, 0.9137 },
    { 0.1061, 0.1333, 0.9098 }, { 0.3004, 0.1451, 0.9108 },
    { 0.4644, 0.1636, 0.9126 }, { 0.6414, 0.1922, 0.9194 },
    { 0.8163, 0.2235, 0.9185 }, { 0.8706, 0.2196, 0.7961 },
    { 0.8745, 0.2078, 0.6240 }, { 0.8713, 0.1965, 0.4525 },
    { 0.8716, 0.1892, 0.2951 }, { 0.8745, 0.1882, 0.1680 },
    { 0.8745, 0.2118, 0.1333 }, { 0.8843, 0.3197, 0.1490 },
    { 0.8941, 0.4792, 0.1843 }, { 0.9090, 0.6576, 0.2309 },
    { 0.9333, 0.8218, 0.2775 }, { 0.9026, 0.9436, 0.3098 },
    { 0.7615, 0.9355, 0.2980 }, { 0.6392, 0.9278, 0.2902 },
    { 0.5289, 0.9294, 0.2863 }, { 0.4590, 0.9295, 0.2825 },
    { 0.4353, 0.9255, 0.2855 }, { 0.4353, 0.9294, 0.3437 },
    { 0.4353, 0.9333, 0.4706 }, { 0.4314, 0.9294, 0.6143 },
    { 0.4275, 0.9294, 0.7810 }, { 0.4235, 0.9294, 0.9373 },
};

void cyclic_phase_rgb(double t, double* r, double* g, double* b) {
    ramp_lerp(t, cyclic_phase_stops, NULL, 32, r, g, b);
}

/* jet_channel — piecewise-linear interpolation of one Jet colour channel over
 * its own anchor positions (xs ascending, xs[0]=0, xs[n-1]=1). */
static double jet_channel(double t, const double* xs, const double* ys, int n) {
    if (t <= xs[0])     return ys[0];
    if (t >= xs[n - 1]) return ys[n - 1];
    int i = 0;
    while (i < n - 1 && t > xs[i + 1]) i++;
    double span = xs[i + 1] - xs[i];
    double f = (span > 0.0) ? (t - xs[i]) / span : 0.0;
    return ys[i] + f * (ys[i + 1] - ys[i]);
}

/* jet_rgb — the classic "Jet" colormap (MATLAB / matplotlib `jet`), evaluated
 * exactly from its piecewise-linear per-channel segment definition. Unlike the
 * perceptually-uniform maps, Jet's three channels break at independent positions
 * (that is precisely why it is *not* perceptually uniform), so it is evaluated
 * channel-by-channel rather than from a single shared stop table.
 * Sweep: dark blue → blue → cyan → green → yellow → red → dark red. */
static void jet_rgb(double t, double* r, double* g, double* b) {
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    static const double rx[5] = { 0.00, 0.35, 0.66, 0.89, 1.00 };
    static const double ry[5] = { 0.00, 0.00, 1.00, 1.00, 0.50 };
    static const double gx[6] = { 0.000, 0.125, 0.375, 0.640, 0.910, 1.000 };
    static const double gy[6] = { 0.000, 0.000, 1.000, 1.000, 0.000, 0.000 };
    static const double bx[5] = { 0.00, 0.11, 0.34, 0.65, 1.00 };
    static const double by[5] = { 0.50, 1.00, 1.00, 0.00, 0.00 };
    *r = jet_channel(t, rx, ry, 5);
    *g = jet_channel(t, gx, gy, 6);
    *b = jet_channel(t, bx, by, 5);
}

/* The seven equally spaced stops of ColorData["BlueGreenYellow"]. */
static const double blue_green_yellow_stops[][3] = {
    {0.122103,  0.00901808, 0.398260},
    {0.0839935, 0.279645,   0.510102},
    {0.097699,  0.498132,   0.548165},
    {0.175507,  0.652273,   0.528496},
    {0.329526,  0.762208,   0.474596},
    {0.571909,  0.839991,   0.408102},
    {0.914809,  0.897673,   0.350652}
};

/* Resolve a table/formula-driven RGB ramp by name to raw
 * RGB. Returns 1 on a hit, 0 otherwise. Shared by both named_color_ramp (Expr)
 * and resolve_ramp_to_rgb (raw) so the plot and its legend bar cannot drift. */
static int table_or_formula_rgb(const char* name, double t,
                                 double* r, double* g, double* b) {
    if (strcmp(name, "Viridis") == 0) { ramp_lerp(t, viridis_stops, NULL, 32, r, g, b); return 1; }
    if (strcmp(name, "Magma")   == 0) { ramp_lerp(t, magma_stops,   NULL, 32, r, g, b); return 1; }
    if (strcmp(name, "Plasma")  == 0) { ramp_lerp(t, plasma_stops,  NULL, 32, r, g, b); return 1; }
    if (strcmp(name, "Inferno") == 0) { ramp_lerp(t, inferno_stops, NULL, 32, r, g, b); return 1; }
    if (strcmp(name, "Cividis") == 0) { ramp_lerp(t, cividis_stops, NULL, 32, r, g, b); return 1; }
    if (strcmp(name, "Haze")    == 0) { ramp_lerp(t, haze_stops,    haze_pos, 7, r, g, b); return 1; }
    if (strcmp(name, "BlueGreenYellow") == 0) {
        ramp_lerp(t, blue_green_yellow_stops, NULL, 7, r, g, b);
        return 1;
    }
    if (strcmp(name, "Jet")     == 0) { jet_rgb(t, r, g, b); return 1; }
    if (strcmp(name, "Cyclic") == 0) { cyclic_phase_rgb(t, r, g, b); return 1; }
    return 0;
}

/* named_color_ramp — resolve a ColorFunction name string and a normalised
 * parameter t ∈ [0,1] to a concrete color expression (caller owns).
 * Returns NULL when the name is not recognised.
 *
 * Recognised names:
 *   "Rainbow"               — Hue sweep (red→violet, stops short of wrap)
 *   "Temperature"/"Thermal" — thermal blue-purple→yellow ramp
 *   "CoolTones"/"Cool"      — ice-white → sky-blue → deep navy
 *   "WarmTones"/"Warm"      — cream → amber → orange → crimson
 *   "Greyscale"/"Grayscale" — white (t=0) → black (t=1)
 */
Expr* named_color_ramp(const char* name, double t) {
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;

    {   /* RGBColor ramps shared with the legend. */
        double rv, gv, bv;
        if (table_or_formula_rgb(name, t, &rv, &gv, &bv)) {
            Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
            return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
        }
    }

    if (strcmp(name, "Rainbow") == 0) {
        Expr* a[1] = { expr_new_real(t * 0.8) };
        return expr_new_function(expr_new_symbol(SYM_Hue), a, 1);
    }
    if (strcmp(name, "Temperature") == 0 || strcmp(name, "Thermal") == 0) {
        double rv, gv, bv; thermal_rgb(t, &rv, &gv, &bv);
        Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
        return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
    }
    if (strcmp(name, "CoolTones") == 0 || strcmp(name, "Cool") == 0) {
        double rv, gv, bv; cool_tones_rgb(t, &rv, &gv, &bv);
        Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
        return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
    }
    if (strcmp(name, "WarmTones") == 0 || strcmp(name, "Warm") == 0) {
        double rv, gv, bv; warm_tones_rgb(t, &rv, &gv, &bv);
        Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
        return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
    }
    if (strcmp(name, "Greyscale") == 0 || strcmp(name, "Grayscale") == 0
        || strcmp(name, "GrayScale") == 0 || strcmp(name, "GreyScale") == 0
        || strcmp(name, "Grey") == 0 || strcmp(name, "Gray") == 0) {
        Expr* a[1] = { expr_new_real(1.0 - t) }; /* white at t=0, black at t=1 */
        return expr_new_function(expr_new_symbol(SYM_GrayLevel), a, 1);
    }
    /* "PhaseRings" — 1-D bar variant: pure hue sweep at full brightness.
     * The modulus-ring brightness oscillation cannot be shown in 1-D; the bar
     * label range (−π to π) already conveys the phase mapping. */
    if (strcmp(name, "PhaseRings") == 0) {
        Expr* a[1] = { expr_new_real(t) };
        return expr_new_function(expr_new_symbol(SYM_Hue), a, 1);
    }
    return NULL;
}

/* phase_rings_rgb — domain-colouring ramp for complex functions.
 *
 * Hue = Arg(re + i·im) / (2π)  maps phase continuously around the color wheel.
 * Value (brightness) = 0.1 + 0.9 · (1 + cos(2π · log|w|)) / 2  creates one
 * bright/dark ring per e-fold of |w|, compressing near poles (|w|→∞) and zeros
 * (|w|→0) to make them instantly visible as concentric ring clusters.
 *
 * Used by ComplexPlot when ColorFunction → "PhaseRings"; the color bar path
 * (which only has a 1-D t parameter) uses hue_to_rgb instead, showing the phase
 * sweep at full brightness so the bar tick labels (−π to π) are legible. */
void phase_rings_rgb(double re, double im, double* r, double* g, double* b) {
    double arg   = atan2(im, re);
    double hue   = (arg + M_PI) / (2.0 * M_PI);   /* phase → [0, 1] */
    double mod   = sqrt(re * re + im * im);
    double bright;
    if (mod < 1e-300) {
        bright = 0.0;
    } else {
        double lmod = log(mod);
        bright = (1.0 + cos(2.0 * M_PI * lmod)) * 0.5;
        bright = 0.1 + 0.9 * bright;               /* floor at 0.1 */
    }
    /* HSV → RGB: S = 1, V = bright */
    double h6 = hue * 6.0;
    h6 -= floor(h6 / 6.0) * 6.0;                  /* wrap to [0, 6) */
    int    sec = (int)h6;
    double f   = h6 - (double)sec;
    double q   = bright * (1.0 - f);
    double tv  = bright * f;
    switch (sec % 6) {
        case 0: *r = bright; *g = tv;    *b = 0.0;   break;
        case 1: *r = q;      *g = bright; *b = 0.0;  break;
        case 2: *r = 0.0;    *g = bright; *b = tv;   break;
        case 3: *r = 0.0;    *g = q;     *b = bright; break;
        case 4: *r = tv;     *g = 0.0;   *b = bright; break;
        default: *r = bright; *g = 0.0;  *b = q;     break;
    }
}

/* hue_to_rgb — HSV → RGB with s=v=1 (pure saturated hue sweep). */
static void hue_to_rgb(double h, double* r, double* g, double* b) {
    h = h - floor(h);
    double hh = h * 6.0;
    int    i  = (int)floor(hh);
    double f  = hh - (double)i;
    double q  = 1.0 - f;
    switch (((i % 6) + 6) % 6) {
        case 0: *r = 1.0; *g = f;   *b = 0.0; break;
        case 1: *r = q;   *g = 1.0; *b = 0.0; break;
        case 2: *r = 0.0; *g = 1.0; *b = f;   break;
        case 3: *r = 0.0; *g = q;   *b = 1.0; break;
        case 4: *r = f;   *g = 0.0; *b = 1.0; break;
        default: *r = 1.0; *g = 0.0; *b = q;  break;
    }
}

/* resolve_ramp_to_rgb — same lookup table as named_color_ramp but writes raw
 * RGB doubles instead of constructing an Expr.  Returns 1 on success, 0 if
 * the name is not recognised. */
int resolve_ramp_to_rgb(const char* name, double t, double* r, double* g, double* b) {
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    if (table_or_formula_rgb(name, t, r, g, b)) return 1;
    if (strcmp(name, "Rainbow") == 0) {
        hue_to_rgb(t * 0.8, r, g, b); return 1;
    }
    if (strcmp(name, "Temperature") == 0 || strcmp(name, "Thermal") == 0) {
        thermal_rgb(t, r, g, b); return 1;
    }
    if (strcmp(name, "CoolTones") == 0 || strcmp(name, "Cool") == 0) {
        cool_tones_rgb(t, r, g, b); return 1;
    }
    if (strcmp(name, "WarmTones") == 0 || strcmp(name, "Warm") == 0) {
        warm_tones_rgb(t, r, g, b); return 1;
    }
    if (strcmp(name, "Greyscale") == 0 || strcmp(name, "Grayscale") == 0
        || strcmp(name, "GrayScale") == 0 || strcmp(name, "GreyScale") == 0
        || strcmp(name, "Grey") == 0 || strcmp(name, "Gray") == 0) {
        *r = *g = *b = 1.0 - t; return 1;
    }
    if (strcmp(name, "PhaseRings") == 0) {
        hue_to_rgb(t, r, g, b); return 1;
    }
    return 0;
}

/* ---------------------------------------------------------------------- */
/* Axis scaling helpers (ScalingFunctions)                                 */
/* ---------------------------------------------------------------------- */

double scale_apply(ScaleFnType sf, double x) {
    switch (sf) {
        case SF_LOG:     return (x > 0.0) ? log(x)   : -1e30;
        case SF_LOG2:    return (x > 0.0) ? log2(x)  : -1e30;
        case SF_LOG10:   return (x > 0.0) ? log10(x) : -1e30;
        case SF_REVERSE: return -x;
        default:         return x;
    }
}

void scale_domain_clip(ScaleFnType sf, double* lo, double* hi) {
    if (sf != SF_LOG && sf != SF_LOG2 && sf != SF_LOG10) return;
    if (!(*hi > 0.0) || *lo > 0.0) return;
    *lo = *hi * 1e-3;
}

double scale_invert(ScaleFnType sf, double w) {
    switch (sf) {
        case SF_LOG:     return exp(w);
        case SF_LOG2:    return pow(2.0, w);
        case SF_LOG10:   return pow(10.0, w);
        case SF_REVERSE: return -w;
        default:         return w;
    }
}

ScaleFnType parse_scale_fn(Expr* e) {
    if (!e) return SF_NONE;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == SYM_None || e->data.symbol.name == SYM_Automatic) return SF_NONE;
    }
    if (e->type == EXPR_STRING) {
        const char* s = e->data.string;
        if (strcmp(s, "Log")     == 0) return SF_LOG;
        if (strcmp(s, "Log2")    == 0) return SF_LOG2;
        if (strcmp(s, "Log10")   == 0) return SF_LOG10;
        if (strcmp(s, "Reverse") == 0 || strcmp(s, "Reversed") == 0) return SF_REVERSE;
    }
    return SF_NONE;
}

void parse_scaling_functions(Expr* rhs, ScaleFnType* sf_x, ScaleFnType* sf_y) {
    *sf_x = SF_NONE; *sf_y = SF_NONE;
    if (!rhs) return;
    /* {sfx, sfy} two-element List */
    if (rhs->type == EXPR_FUNCTION
        && rhs->data.function.head->type == EXPR_SYMBOL
        && rhs->data.function.head->data.symbol.name == SYM_List
        && rhs->data.function.arg_count == 2) {
        *sf_x = parse_scale_fn(rhs->data.function.args[0]);
        *sf_y = parse_scale_fn(rhs->data.function.args[1]);
    } else {
        /* Single spec applies to both axes */
        *sf_x = *sf_y = parse_scale_fn(rhs);
    }
}

void emit_scaling_meta(ScaleFnType sf_x, ScaleFnType sf_y,
                       Expr*** pt, size_t* pt_n) {
    if (sf_x == SF_NONE && sf_y == SF_NONE) return;
    *pt = realloc(*pt, sizeof(Expr*) * (*pt_n + 1));
    Expr* sm_args[2] = { expr_new_integer((int64_t)sf_x),
                         expr_new_integer((int64_t)sf_y) };
    (*pt)[(*pt_n)++] = expr_new_function(expr_new_symbol(SYM_ScalingMeta), sm_args, 2);
}

/* ---------------------------------------------------------------------- */
/* Style directives shared by the Raylib and PDF back ends (see header).  */

static bool head_named(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

static bool sym_named(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}

bool gfx_coerce_double(const Expr* e, double* out) {
    if (!e) return false;
    if (expr_to_real_double(e, out)) return isfinite(*out);
    /* Only a symbol or a non-List compound can be an exact numeric value
     * (Pi, Sqrt[2], Rational with bigint parts, 3/4 Pi, ...); anything else
     * is skipped without paying for an evaluation. */
    if (e->type != EXPR_SYMBOL && e->type != EXPR_FUNCTION) return false;
    if (head_named(e, SYM_List)) return false;
    Expr* n_arg[1] = { expr_copy((Expr*)e) };
    Expr* n_call = expr_new_function(expr_new_symbol(SYM_N), n_arg, 1);
    Expr* result = evaluate(n_call);
    expr_free(n_call);
    bool ok = expr_to_real_double(result, out) && isfinite(*out);
    expr_free(result);
    return ok;
}

/* Relative to the real part, with no absolute floor: a small pure
 * imaginary value is still imaginary. Only real-valued plots use this
 * test, never option parsing or a complex-valued plot. */
static bool sample_real_part(double re, double im, double* out) {
    if (!isfinite(re) || !isfinite(im) || fabs(im) > 1e-14 * fabs(re)) return false;
    *out = re;
    return true;
}

bool plot_sample_compiled(const AutoCompiled* ac, const double* args, double* out) {
    double _Complex z;
    return autocompiled_eval_complex(ac, args, &z)
        && sample_real_part(creal(z), cimag(z), out);
}

bool plot_sample_real(const Expr* e, double* out) {
    if (head_named(e, SYM_Complex) && e->data.function.arg_count == 2) {
        double re, im;
        return gfx_coerce_double(e->data.function.args[0], &re)
            && gfx_coerce_double(e->data.function.args[1], &im)
            && sample_real_part(re, im, out);
    }
    /* The body was already evaluated at the sample point. Do not
     * evaluate a residual user call again under N. */
    if (expr_to_real_double(e, out)) return isfinite(*out);
    return expr_is_numeric_quantity(e) && gfx_coerce_double(e, out);
}

bool gfx_named_size(const Expr* e, GfxSizeKind kind, double* pts) {
    if (!e || e->type != EXPR_SYMBOL) return false;
    /* Tiny, Small, Medium, Large. Thickness in points; PointSize as a
     * DIAMETER in points; Dashing segment lengths in points. */
    static const double thick[4] = { 0.5, 1.0, 2.0, 3.0 };
    static const double point[4] = { 2.0, 3.0, 5.0, 8.0 };
    static const double dash[4]  = { 2.0, 4.0, 7.0, 12.0 };
    const double* t = kind == GFX_SIZE_THICKNESS ? thick
                    : kind == GFX_SIZE_POINT ? point : dash;
    const char* n = e->data.symbol.name;
    if (n == SYM_Tiny)   { *pts = t[0]; return true; }
    if (n == SYM_Small)  { *pts = t[1]; return true; }
    if (n == SYM_Medium) { *pts = t[2]; return true; }
    if (n == SYM_Large)  { *pts = t[3]; return true; }
    return false;
}

bool gfx_thickness_pts(const Expr* d, double plot_w, double* pts) {
    double v;
    /* The bare named directives, should they reach a back end unevaluated. */
    if (sym_named(d, SYM_Thick)) { *pts = 3.0; return true; }   /* Thickness[Large] */
    if (sym_named(d, SYM_Thin))  { *pts = 0.5; return true; }   /* Thickness[Tiny] */
    bool rel = head_named(d, SYM_Thickness), abs_ = head_named(d, SYM_AbsoluteThickness);
    if ((!rel && !abs_) || d->data.function.arg_count < 1) return false;
    const Expr* a = d->data.function.args[0];
    if (gfx_named_size(a, GFX_SIZE_THICKNESS, pts)) return true;
    if (!gfx_coerce_double(a, &v) || v < 0) return false;
    *pts = rel ? v * plot_w : v;
    return true;
}

bool gfx_point_radius_pts(const Expr* d, double plot_w, double* pts) {
    double v;
    bool rel = head_named(d, SYM_PointSize), abs_ = head_named(d, SYM_AbsolutePointSize);
    if ((!rel && !abs_) || d->data.function.arg_count < 1) return false;
    const Expr* a = d->data.function.args[0];
    if (gfx_named_size(a, GFX_SIZE_POINT, &v)) { *pts = 0.5 * v; return true; }
    if (!gfx_coerce_double(a, &v) || v < 0) return false;
    *pts = 0.5 * (rel ? v * plot_w : v);
    return true;
}

bool gfx_dash_pts(const Expr* d, double plot_w, double* out, int max, int* n) {
    *n = 0;
    /* Dashed / Dotted / DotDashed, should they reach a back end unevaluated:
     * the same patterns their OwnValues evaluate to. */
    if (sym_named(d, SYM_Dashed))    { if (max >= 2) { out[0] = out[1] = 4.0; *n = 2; } return true; }
    if (sym_named(d, SYM_Dotted))    { if (max >= 2) { out[0] = 0.0; out[1] = 4.0; *n = 2; } return true; }
    if (sym_named(d, SYM_DotDashed)) {
        if (max >= 4) { out[0] = 0.0; out[1] = 4.0; out[2] = 4.0; out[3] = 4.0; *n = 4; }
        return true;
    }
    bool rel = head_named(d, SYM_Dashing), abs_ = head_named(d, SYM_AbsoluteDashing);
    if (!rel && !abs_) return false;
    if (d->data.function.arg_count < 1) return true;             /* Dashing[] = solid */
    const Expr* spec = d->data.function.args[0];
    if (sym_named(spec, SYM_None)) return true;
    const Expr* const* items = (const Expr* const*)&spec;
    size_t cnt = 1;
    bool single = true;
    if (head_named(spec, SYM_List)) {
        items = (const Expr* const*)spec->data.function.args;
        cnt = spec->data.function.arg_count;
        single = false;
    }
    int k = 0;
    for (size_t i = 0; i < cnt && k < max; i++) {
        double v;
        if (gfx_named_size(items[i], GFX_SIZE_DASH, &v)) out[k++] = v;
        else if (gfx_coerce_double(items[i], &v) && v >= 0) out[k++] = rel ? v * plot_w : v;
        else return false;
    }
    /* Dashing[r] is Dashing[{r, r}]; an odd-length list repeats, as in
     * PostScript, so it is doubled to keep on/off phases alternating. */
    if (single && k == 1 && max >= 2) out[k++] = out[0];
    else if (k % 2 == 1 && 2 * k <= max) { for (int i = 0; i < k; i++) out[k + i] = out[i]; k *= 2; }
    /* All-zero pattern is degenerate (nothing would ever be drawn). */
    double sum = 0.0;
    for (int i = 0; i < k; i++) sum += out[i];
    *n = sum > 0.0 ? k : 0;
    return true;
}

/* After evaluation a named colour or line style has its directive form.
 * Inspect only the containers, never the numbers inside Thickness, etc. */
static bool style_leaf(Expr* s) {
    if (is_color_head(s) || is_rule_arg(s) ||
        sym_named(s, SYM_Automatic) || sym_named(s, SYM_None) ||
        sym_named(s, SYM_Thick) || sym_named(s, SYM_Thin) ||
        sym_named(s, SYM_Dashed) || sym_named(s, SYM_Dotted) || sym_named(s, SYM_DotDashed))
        return true;
    if (s->type != EXPR_FUNCTION || s->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = s->data.function.head->data.symbol.name;
    if (h == SYM_Thickness || h == SYM_AbsoluteThickness || h == SYM_Opacity ||
        h == SYM_PointSize || h == SYM_AbsolutePointSize || h == SYM_Arrowheads ||
        h == SYM_Dashing || h == SYM_AbsoluteDashing)
        return true;
    /* Some graphics directives have no interned SYM_ constant. */
    static const char* const other[] = {
        "EdgeForm", "FaceForm", "CapForm", "JoinForm", "Glow", "Specularity",
        "Texture", "VertexColors", "SurfaceAppearance", "MaterialShading",
        "LABColor", "LCHColor", "LUVColor", "XYZColor", "Darker", "Lighter",
        "ColorData", "HatchFilling", "PatternFilling", "AbsoluteArrowheads"
    };
    for (size_t i = 0; i < sizeof other / sizeof other[0]; ++i)
        if (strcmp(h, other[i]) == 0) return true;
    return false;
}

/* Borrow s and return an owned style. A bad entry invalidates a whole
 * style list, but Directive silently ignores bad entries. Never mutate
 * the option value: it may still belong to a stored definition. */
static Expr* clean_style(Expr* s, bool in_directive) {
    bool directive = head_named(s, SYM_Directive);
    if (!directive && !head_named(s, SYM_List))
        return style_leaf(s) ? expr_copy(s) : NULL;
    size_t count = s->data.function.arg_count;
    if (!count) return expr_copy(s);
    Expr** items = malloc(count * sizeof(*items));
    if (!items) return NULL;
    size_t n = 0;
    for (size_t i = 0; i < count; ++i) {
        Expr* item = clean_style(s->data.function.args[i], in_directive || directive);
        if (item) items[n++] = item;
        else if (!in_directive && !directive) {
            while (n) expr_free(items[--n]);
            free(items);
            return NULL;
        }
    }
    Expr* result = expr_new_function(expr_copy(s->data.function.head), items, n);
    free(items);
    return result;
}

Expr* plot_style_checked(Expr* style) {
    if (!style) return NULL;
    Expr* result = clean_style(style, false);
    if (!result) {
        char* text = expr_to_string(style);
        mth_message("General", "plsty",
                    "The value of the option PlotStyle -> %s is not a style or set of styles.",
                    text ? text : "?");
        free(text);
    }
    expr_free(style);
    return result;
}

/* Append style `s` to the directive list, flattening List/Directive. */
static void style_collect(const Expr* s, Expr*** items, size_t* n, size_t* cap,
                          bool* has_color, bool* has_other) {
    if (!s) return;
    if (head_named(s, SYM_List) || head_named(s, SYM_Directive)) {
        for (size_t i = 0; i < s->data.function.arg_count; i++)
            style_collect(s->data.function.args[i], items, n, cap, has_color, has_other);
        return;
    }
    if (sym_named(s, SYM_None) || sym_named(s, SYM_Automatic)) return;
    if (*n == *cap) {
        *cap = *cap ? *cap * 2 : 4;
        *items = realloc(*items, sizeof(Expr*) * *cap);
    }
    (*items)[(*n)++] = expr_copy((Expr*)s);
    if (is_color_head(s)) *has_color = true; else *has_other = true;
}

/* Resolve one selected style for either a 2D or a 3D plot. */
static Expr* resolve_style(const Expr* s, const Expr* base, bool* scoped) {
    *scoped = false;
    if (!s || sym_named(s, SYM_None) || sym_named(s, SYM_Automatic))
        return expr_copy((Expr*)base);
    if (is_color_head(s)) return expr_copy((Expr*)s);

    Expr** items = NULL;
    size_t n = 0, cap = 0;
    bool has_color = false, has_other = false;
    style_collect(s, &items, &n, &cap, &has_color, &has_other);
    if (n == 0) { free(items); return expr_copy((Expr*)base); }
    if (!has_other && n == 1) { Expr* only = items[0]; free(items); return only; }

    size_t m = n + (has_color ? 0 : 1);
    Expr** args = malloc(sizeof(Expr*) * m);
    size_t k = 0;
    if (!has_color) args[k++] = expr_copy((Expr*)base);
    for (size_t j = 0; j < n; j++) args[k++] = items[j];
    free(items);
    Expr* d = expr_new_function(expr_new_symbol(SYM_Directive), args, m);
    free(args);
    *scoped = has_other;
    return d;
}

Expr* plot_curve_style(const Expr* style, size_t i, const Expr* base, bool* scoped) {
    const Expr* s = style;
    if (head_named(s, SYM_List)) {
        size_t len = s->data.function.arg_count;
        s = len ? s->data.function.args[i % len] : NULL;
    }
    return resolve_style(s, base, scoped);
}

Expr* plot_series_style(const Expr* style, size_t i, size_t count, const Expr* base, bool* scoped) {
    if (count == 1 && head_named(style, SYM_List) && style->data.function.arg_count
        && !head_named(style->data.function.args[0], SYM_List))
        return resolve_style(style, base, scoped);
    return plot_curve_style(style, i, base, scoped);
}

static Expr* plot3d_base_color(size_t i, size_t count) {
    if (count > 1) return palette_color(i);
    Expr* rgb[3] = { expr_new_real(0.4), expr_new_real(0.7), expr_new_real(1.0) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), rgb, 3);
}

Expr* plot3d_style(Expr* style, size_t i, size_t count) {
    if (!style) return plot3d_base_color(i, count);
    if (head_named(style, SYM_List)) {
        size_t len = style->data.function.arg_count;
        if (len == 0) return plot3d_base_color(i, count);
        /* A flat list styles one body together. For several bodies, or a
         * list of style lists, take one entry per body, cycling if short. */
        if (count > 1 || head_named(style->data.function.args[0], SYM_List))
            style = style->data.function.args[i % len];
    }

    /* A bare List would end its scope before the primitives. As in 2D,
     * keep the body's colour when the style gives only e.g. thickness. */
    Expr* base = plot3d_base_color(i, count);
    bool scoped;
    Expr* out = resolve_style(style, base, &scoped);
    expr_free(base);
    return out;
}

Expr* plot_style_color(const Expr* directive, const Expr* base) {
    if (is_color_head(directive)) return expr_copy((Expr*)directive);
    if (head_named(directive, SYM_Directive) || head_named(directive, SYM_List)) {
        for (size_t i = directive->data.function.arg_count; i > 0; i--) {
            const Expr* a = directive->data.function.args[i - 1];
            if (is_color_head(a)) return expr_copy((Expr*)a);
        }
    }
    return expr_copy((Expr*)base);
}

static Expr* with_plot_body(const Expr* res, Expr* ev) {
    /* a fresh node: expr_copy is a refcount bump and must not be written through */
    size_t n = res->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * n);
    a[0] = ev;
    for (size_t i = 1; i < n; i++) a[i] = expr_copy(res->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(res->data.function.head), a, n);
    free(a);
    return out;
}

Expr* plot_eval_body_blocked(const Expr* res, size_t nspecs) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 + nspecs) return NULL;
    const Expr* body = res->data.function.args[0];
    Expr** vars = malloc(sizeof(Expr*) * (nspecs ? nspecs : 1));
    size_t nv = 0;
    for (size_t i = 1; i <= nspecs; i++) {
        const Expr* sp = res->data.function.args[i];
        if (sp->type != EXPR_FUNCTION || sp->data.function.head->type != EXPR_SYMBOL
            || sp->data.function.head->data.symbol.name != SYM_List
            || sp->data.function.arg_count < 1
            || sp->data.function.args[0]->type != EXPR_SYMBOL) {
            for (size_t k = 0; k < nv; k++) expr_free(vars[k]);
            free(vars);
            return NULL;
        }
        vars[nv++] = expr_copy(sp->data.function.args[0]);
    }
    Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), vars, nv);
    free(vars);
    /* Block[{vars}, Quiet[Hold[Evaluate[body]]]]: the value is taken INSIDE
     * the Block and held, because Block's result is evaluated again after the
     * Block has restored the variables -- without the Hold a variable with a
     * global value (x = 5, or a graphic left in s) was substituted back into
     * the body, which then differed from the held one and was plotted as the
     * new body: an empty plot. */
    Expr* evl = expr_new_function(expr_new_symbol(SYM_Evaluate), (Expr*[]){ expr_copy((Expr*)body) }, 1);
    Expr* hold = expr_new_function(expr_new_symbol(SYM_Hold), (Expr*[]){ evl }, 1);
    Expr* quiet = expr_new_function(expr_new_symbol("Quiet"), (Expr*[]){ hold }, 1);
    Expr* blk = expr_new_function(expr_new_symbol(SYM_Block), (Expr*[]){ vlist, quiet }, 2);
    Expr* held = evaluate(blk);
    expr_free(blk);
    /* The body is user code the plot evaluates anyway: a Throw / Abort it
     * raises here (Throw["t"] on its own, k++; Abort[]) ends the plot now,
     * rather than being dropped with the probe and raised again -- after the
     * side effects have run a second time -- by the first sample. */
    eval_park_unwind(held);
    if (eval_unwind_pending()) return held;
    Expr* ev = NULL;
    if (held->type == EXPR_FUNCTION && held->data.function.head->type == EXPR_SYMBOL
        && held->data.function.head->data.symbol.name == SYM_Hold && held->data.function.arg_count == 1)
        ev = expr_copy(held->data.function.args[0]);
    expr_free(held);
    return ev;
}

Expr* plot_redispatch_list_body(const Expr* res, size_t nspecs) {
    Expr* ev = plot_eval_body_blocked(res, nspecs);
    if (!ev) return NULL;
    if (eval_unwind_pending()) return ev;   /* the body threw: propagate it */
    const Expr* body = res->data.function.args[0];
    bool is_list = ev->type == EXPR_FUNCTION && ev->data.function.head->type == EXPR_SYMBOL
                   && ev->data.function.head->data.symbol.name == SYM_List;
    if (expr_eq(ev, body)) { expr_free(ev); return NULL; }
    if (!is_list) {
#if UP_VALUES
        /* A held field can evaluate to a custom vector. Give its tag the
         * same chance to supply components as for a literal vector before
         * the plot splits the field. Keep the iterator scope above. */
        if (symtab_up_value_count && ev->type == EXPR_FUNCTION &&
            (head_named(res, SYM_VectorPlot) || head_named(res, SYM_StreamPlot))) {
            Expr* call = with_plot_body(res, ev);
            Expr* result = apply_before_threading(call);
            expr_free(call);
            return result;
        }
#endif
        expr_free(ev);
        return NULL;
    }
    return with_plot_body(res, ev);
}

static bool list_of_lists(const Expr* e) {
    if (!head_named(e, SYM_List) || !e->data.function.arg_count) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!head_named(e->data.function.args[i], SYM_List)) return false;
    return true;
}

/* A computed table can give several curves per row, as lists of
 * tuples or as consecutive coordinates. Unpack before styling and
 * compilation so every curve takes the usual single-tuple path. */
Expr* plot_parametric_body(const Expr* res, bool two_iter, size_t dim) {
    const Expr* body = res->data.function.args[0];
    Expr* rd = NULL;
    if (!list_of_lists(body)) {
        rd = plot_redispatch_list_body(res, two_iter ? 2 : 1);
        if (!rd) return NULL;
        body = rd->data.function.args[0];
        if (!list_of_lists(body)) return rd;
    }
    size_t rows = body->data.function.arg_count;
    bool table = head_named(res->data.function.args[0], SYM_Table);
    if (two_iter || (!table && rows == 1 && !list_of_lists(body->data.function.args[0]))) return rd;
    bool nested = table || rows == 1;

    Expr** row = body->data.function.args;
    size_t count = 0;
    /* unwrap: some row is not already a single tuple.  A table with one
     * curve per row ({{t, a}} for each a) has count == rows and must still
     * be unwrapped, so the test is on the rows' shape, not on the count. */
    bool unwrap = false;
    for (size_t i = 0; i < rows; i++) {
        size_t n = row[i]->data.function.arg_count;
        if (nested && list_of_lists(row[i])) {
            for (size_t j = 0; j < n; j++)
                if (row[i]->data.function.args[j]->data.function.arg_count != dim) return rd;
            count += n;
            unwrap = true;
        } else {
            if (!n || n % dim) return rd;
            count += n / dim;
            if (n != dim) unwrap = true;
        }
    }
    if (!unwrap) return rd;

    Expr** tuples = malloc(count * sizeof(*tuples));
    size_t k = 0;
    for (size_t i = 0; i < rows; i++) {
        Expr** items = row[i]->data.function.args;
        size_t n = row[i]->data.function.arg_count;
        if (nested && list_of_lists(row[i])) {
            for (size_t j = 0; j < n; j++) tuples[k++] = expr_copy(items[j]);
        } else {
            for (size_t j = 0; j < n; j += dim) {
                Expr* coords[3];
                for (size_t d = 0; d < dim; d++) coords[d] = expr_copy(items[j + d]);
                tuples[k++] = expr_new_function(expr_new_symbol(SYM_List), coords, dim);
            }
        }
    }
    Expr* curves = expr_new_function(expr_new_symbol(SYM_List), tuples, count);
    free(tuples);
    expr_free(rd);
    return with_plot_body(res, curves);
}

bool parse_plot_points_pair(const char* head, Expr* rhs, long* nx, long* ny) {
    /* The shared PlotPoints grammar (graphics_options.c): n, Automatic,
     * {n1, n2}, a short list padded with the defaults (issue #206). */
    Expr* v = evaluate(rhs);
    long def[2] = { *nx, *ny }, out[2];
    bool ok = gfx_plot_points(head, v, 2, def, out);
    expr_free(v);
    if (ok) { *nx = out[0]; *ny = out[1]; }
    return ok;
}

static bool pc_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
           && e->data.function.head->data.symbol.name == SYM_List;
}

Expr* eval_control_spec(const Expr* spec) {
    if (!pc_is_list(spec) || spec->data.function.arg_count == 0) return evaluate((Expr*)spec);
    size_t n = spec->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        const Expr* x = spec->data.function.args[i];
        if (i == 0 && x->type == EXPR_SYMBOL) {
            a[i] = expr_copy((Expr*)x);
        } else if (i == 0 && pc_is_list(x) && x->data.function.arg_count >= 1
                   && x->data.function.args[0]->type == EXPR_SYMBOL) {
            size_t m = x->data.function.arg_count;
            Expr** b = malloc(sizeof(Expr*) * m);
            b[0] = expr_copy(x->data.function.args[0]);
            for (size_t j = 1; j < m; j++) b[j] = evaluate(x->data.function.args[j]);
            a[i] = expr_new_function(expr_new_symbol(SYM_List), b, m);
            free(b);
        } else {
            a[i] = evaluate((Expr*)x);
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, n);
    free(a);
    return out;
}
