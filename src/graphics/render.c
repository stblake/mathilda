/* render.c — Raylib backend: graphics_show() (see show.h).
 *
 * Coordinate convention used throughout this file: math-space is y-up;
 * Raylib draw-space is y-down. Every world point's y is negated exactly
 * once, right where it's converted to a Vector2 for a draw call -- there
 * are no other sign flips anywhere else in this file. */

#include "show.h"
#include "plot.h"
#include "render.h"
#include "render_common.h"
#include "sampling.h"
#include "label_font.h"
#include "primitives.h"
#include "sym_names.h"
#include "common.h"   /* head_is */
#include "print.h"
#include "eval.h"
#include "plot_common.h"
#include "graphics_export.h"
#include <raylib.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include <stdbool.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "term/term_interrupt.h"   /* a Ctrl-C closes the window loop */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------- Expr coercion ---------------- */

bool expr_to_d(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real; return true; }
    if (e->type == EXPR_BIGINT)  { *out = mpz_get_d(e->data.bigint); return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true; }
#endif
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational) {
        double n, d;
        if (expr_to_d(e->data.function.args[0], &n) && expr_to_d(e->data.function.args[1], &d) && d != 0) {
            *out = n / d;
            return true;
        }
    }
    /* A symbolic-but-numeric coordinate (Pi/2, Sqrt[2], E, GoldenRatio, or
     * arithmetic of these) isn't a plain literal -- plain evaluate() alone
     * never reduces Pi to a number, only N[] does (e.g. Point[{Pi/2, 1}]
     * would otherwise silently fail to draw at all). Numericize it the same
     * way plot.c's numericize_bound resolves Plot's iterator bounds. Hand-
     * authored Graphics[]/Epilog/Prolog content is typically small, so the
     * extra evaluate() call here (vs. the sampler's already-literal curve
     * points, which never reach this fallback) is not a hot-path concern. */
    if (e->type == EXPR_SYMBOL || e->type == EXPR_FUNCTION) {
        Expr* n_arg[1] = { expr_copy((Expr*)e) };
        Expr* n_call = expr_new_function(expr_new_symbol(SYM_N), n_arg, 1);
        Expr* result = evaluate(n_call);
        expr_free(n_call);
        bool ok = false;
        if (result->type == EXPR_REAL) { *out = result->data.real; ok = true; }
        else if (result->type == EXPR_INTEGER) { *out = (double)result->data.integer; ok = true; }
#ifdef USE_MPFR
        else if (result->type == EXPR_MPFR) { *out = mpfr_get_d(result->data.mpfr, MPFR_RNDN); ok = true; }
#endif
        expr_free(result);
        if (ok && isfinite(*out)) return true;
    }
    return false;
}

static bool expr_point(const Expr* e, double* x, double* y) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    return expr_to_d(e->data.function.args[0], x) && expr_to_d(e->data.function.args[1], y);
}

static bool looks_like_point(const Expr* e) {
    double x, y;
    return expr_point(e, &x, &y);
}

double polygon_signed_area(const double* xs, const double* ys, int count) {
    double sum = 0.0;
    for (int i = 0; i < count; i++) {
        int j = (i + 1) % count;
        sum += xs[i] * ys[j] - xs[j] * ys[i];
    }
    return sum;
}

/* Resolve a Circle[...]/Disk[...] node's centre and radius, applying
 * Mathematica's defaults: Circle[] is the unit circle at the origin,
 * Circle[{x,y}] takes radius 1, Circle[{x,y}, r] is fully explicit.
 * Returns false only when a supplied argument is present but unreadable. */
static bool circle_params(const Expr* e, double* cx, double* cy, double* r) {
    size_t n = e->data.function.arg_count;
    *cx = 0; *cy = 0; *r = 1;
    if (n >= 1 && !expr_point(e->data.function.args[0], cx, cy)) return false;
    if (n >= 2 && !expr_to_d(e->data.function.args[1], r)) return false;
    return true;
}

static bool expr_is_sym(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}

/* ---------------- Color helpers ---------------- */

static RGBA8 rgba_from_rgbcolor(const Expr* e) {
    double r = 0, g = 0, b = 0, a = 1;
    size_t n = e->data.function.arg_count;
    if (n >= 3) {
        expr_to_d(e->data.function.args[0], &r);
        expr_to_d(e->data.function.args[1], &g);
        expr_to_d(e->data.function.args[2], &b);
    }
    if (n >= 4) expr_to_d(e->data.function.args[3], &a);
    RGBA8 c = { (unsigned char)(r * 255), (unsigned char)(g * 255), (unsigned char)(b * 255), (unsigned char)(a * 255) };
    return c;
}

static RGBA8 rgba_from_graylevel(const Expr* e) {
    double g = 0, a = 1;
    size_t n = e->data.function.arg_count;
    if (n >= 1) expr_to_d(e->data.function.args[0], &g);
    if (n >= 2) expr_to_d(e->data.function.args[1], &a);
    RGBA8 c = { (unsigned char)(g * 255), (unsigned char)(g * 255), (unsigned char)(g * 255), (unsigned char)(a * 255) };
    return c;
}

/* Hue[h] (s=v=1), Hue[h,s,v], Hue[h,s,v,a] -- standard HSB/HSV to RGB. */
static RGBA8 rgba_from_hue(const Expr* e) {
    double h = 0, s = 1, v = 1, a = 1;
    size_t n = e->data.function.arg_count;
    if (n >= 1) expr_to_d(e->data.function.args[0], &h);
    if (n >= 3) { expr_to_d(e->data.function.args[1], &s); expr_to_d(e->data.function.args[2], &v); }
    if (n >= 4) expr_to_d(e->data.function.args[3], &a);
    h = h - floor(h); /* wrap to [0,1), matching Mathematica's Hue */
    if (s < 0) s = 0;
    if (s > 1) s = 1;
    if (v < 0) v = 0;
    if (v > 1) v = 1;
    double r, g, b;
    if (s <= 0.0) {
        r = g = b = v;
    } else {
        double hh = h * 6.0;
        int i = (int)floor(hh);
        double f = hh - i;
        double p = v * (1.0 - s);
        double q = v * (1.0 - f * s);
        double t = v * (1.0 - (1.0 - f) * s);
        switch (((i % 6) + 6) % 6) {
            case 0: r = v; g = t; b = p; break;
            case 1: r = q; g = v; b = p; break;
            case 2: r = p; g = v; b = t; break;
            case 3: r = p; g = q; b = v; break;
            case 4: r = t; g = p; b = v; break;
            default: r = v; g = p; b = q; break;
        }
    }
    RGBA8 c = { (unsigned char)(r * 255), (unsigned char)(g * 255), (unsigned char)(b * 255), (unsigned char)(a * 255) };
    return c;
}

static double clip01(double v) { return v < 0 ? 0 : (v > 1 ? 1 : v); }

void cmyk_to_rgb(double c, double m, double y, double k,
                        double* r, double* g, double* b) {
    c = clip01(c); m = clip01(m); y = clip01(y); k = clip01(k);
    double w = 1.0 - k;
    *r = (1.0 - c) * w;
    *g = (1.0 - m) * w;
    *b = (1.0 - y) * w;
}

/* CMYKColor[c,m,y], [c,m,y,k], [c,m,y,k,a], and list forms. */
static RGBA8 rgba_from_cmyk(const Expr* e) {
    Expr** args = e->data.function.args;
    size_t n = e->data.function.arg_count;
    if (n == 1 && args[0] && args[0]->type == EXPR_FUNCTION
        && args[0]->data.function.head->type == EXPR_SYMBOL
        && args[0]->data.function.head->data.symbol.name == SYM_List) {
        n = args[0]->data.function.arg_count;
        args = args[0]->data.function.args;
    }
    double c = 0, m = 0, y = 0, k = 0, a = 1;
    if (n >= 3) { expr_to_d(args[0], &c); expr_to_d(args[1], &m); expr_to_d(args[2], &y); }
    if (n >= 4) expr_to_d(args[3], &k);
    if (n >= 5) expr_to_d(args[4], &a);
    double r, g, b;
    cmyk_to_rgb(c, m, y, k, &r, &g, &b);
    a = clip01(a);
    RGBA8 col = { (unsigned char)(r * 255), (unsigned char)(g * 255),
                  (unsigned char)(b * 255), (unsigned char)(a * 255) };
    return col;
}

Color to_raylib(RGBA8 c) { Color out = { c.r, c.g, c.b, c.a }; return out; }

/* Resolves any recognized color-literal head (RGBColor, GrayLevel, Hue,
 * CMYKColor) to an RGBA8, leaving *out untouched (returning false) for
 * anything else. */
bool resolve_color(const Expr* e, RGBA8* out) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_RGBColor)  { *out = rgba_from_rgbcolor(e); return true; }
    if (h == SYM_GrayLevel) { *out = rgba_from_graylevel(e); return true; }
    if (h == SYM_Hue)       { *out = rgba_from_hue(e); return true; }
    if (h == SYM_CMYKColor) { *out = rgba_from_cmyk(e); return true; }
    return false;
}

/* ---------------- Option parsing ---------------- */

/* Frame edge indices, used for the per-edge frame_edge[]/frame_ticks[]
 * arrays. The order matches Mathematica's Frame -> {{left, right},
 * {bottom, top}} once flattened. */
enum { FR_LEFT = 0, FR_RIGHT = 1, FR_BOTTOM = 2, FR_TOP = 3 };

typedef struct {
    bool axes;
    bool frame;             /* any frame edge drawn at all */
    bool frame_edge[4];     /* per edge: draw this frame line (L,R,B,T) */
    bool frame_ticks[4];    /* per edge: draw ticks/labels (gated by frame_edge) */
    RGBA8 frame_color;      /* FrameStyle colour for the box, ticks and labels */
    bool x_auto;        /* x extent auto-computed from the data */
    bool y_auto;        /* y extent auto-computed from the data */
    bool clip_outliers; /* on the auto y-axis, clamp sparse asymptote spikes */
    PlotRange2D range;  /* explicit bounds; only the non-auto axes are read */
    double aspect_ratio; /* height/width; <= 0 means Automatic (true geometry) */
    bool aspect_full;    /* AspectRatio -> Full: stretch to fill the window */
    bool height_pinned;  /* ImageSize -> {w,h}: height is fixed, AspectRatio
                          * shapes the data within rather than the window */
    RGBA8 style_color;
    RGBA8 background;
    long width, height;
    const Expr* axes_label; /* borrowed */
    const Expr* plot_label; /* borrowed */

    bool axes_origin_set;     /* AxesOrigin given explicitly */
    double axes_origin_x, axes_origin_y;
    RGBA8 axes_color;         /* AxesStyle: axis lines + tick marks */
    RGBA8 ticks_color;        /* TicksStyle: tick label text */
    const Expr* frame_label;  /* borrowed; FrameLabel -> {xlabel, ylabel} */
    bool rotate_label;        /* RotateLabel: FrameLabel y-label orientation */
    double pad_x_frac, pad_y_frac; /* PlotRangePadding (auto-fit only) */
    bool grid_x_on, grid_y_on;     /* GridLines: draw vertical/horizontal lines at all */
    const Expr* grid_x_list;  /* borrowed explicit x positions; NULL = Automatic majors */
    const Expr* grid_y_list;  /* borrowed explicit y positions; NULL = Automatic majors */
    RGBA8 grid_color;         /* GridLinesStyle */
    const Expr* prolog;       /* borrowed; drawn first, in data space */
    const Expr* epilog;       /* borrowed; drawn last, in data space */
    const Expr* plot_style;   /* borrowed PlotStyle value (see apply_plot_style) */
    ScaleFnType sf_x, sf_y;  /* ScalingFunctions; SF_NONE = linear (default) */
} GfxOptions;

/* True when `e` is the symbol True or All (the "on" forms for Frame and
 * FrameTicks edge settings); False/None/anything else reads as "off". */
static bool frame_edge_on(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && (e->data.symbol.name == SYM_True || e->data.symbol.name == SYM_All);
}

/* True for the "show ticks" forms of a FrameTicks edge setting. Automatic and
 * True request ticks; None and False suppress them. */
static bool frame_ticks_on(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && (e->data.symbol.name == SYM_Automatic || e->data.symbol.name == SYM_True);
}

/* Read a nested {{left, right}, {bottom, top}} option value into per-edge
 * results via `pred`. Returns false if the value isn't that 2x2 List shape,
 * leaving `out` untouched so the caller can keep its default. */
static bool parse_edge_pairs(const Expr* rhs, bool (*pred)(const Expr*), bool out[4]) {
    if (!rhs || rhs->type != EXPR_FUNCTION || rhs->data.function.head->type != EXPR_SYMBOL
        || rhs->data.function.head->data.symbol.name != SYM_List || rhs->data.function.arg_count != 2)
        return false;
    const Expr* lr = rhs->data.function.args[0];
    const Expr* bt = rhs->data.function.args[1];
    if (lr->type != EXPR_FUNCTION || lr->data.function.arg_count != 2
        || bt->type != EXPR_FUNCTION || bt->data.function.arg_count != 2)
        return false;
    out[FR_LEFT]   = pred(lr->data.function.args[0]);
    out[FR_RIGHT]  = pred(lr->data.function.args[1]);
    out[FR_BOTTOM] = pred(bt->data.function.args[0]);
    out[FR_TOP]    = pred(bt->data.function.args[1]);
    return true;
}

static void gfx_options_parse(const Expr* graphics, GfxOptions* o) {
    o->axes = false;
    o->frame = false;
    for (int e = 0; e < 4; e++) { o->frame_edge[e] = false; o->frame_ticks[e] = true; }
    o->frame_color = (RGBA8){ 90, 90, 90, 255 }; /* matches DARKGRAY-ish axis tone */
    o->x_auto = true;
    o->y_auto = true;
    o->clip_outliers = true;
    o->aspect_ratio = -1.0;
    o->aspect_full = false;
    o->height_pinned = false;
    o->style_color = (RGBA8){ 30, 80, 180, 255 };
    o->background = (RGBA8){ 255, 255, 255, 255 };
    o->width = 800;
    o->height = 600;
    o->axes_label = NULL;
    o->plot_label = NULL;

    o->axes_origin_set = false;
    o->axes_origin_x = 0.0; o->axes_origin_y = 0.0;
    o->axes_color = (RGBA8){ 90, 90, 90, 255 };
    o->ticks_color = (RGBA8){ 90, 90, 90, 255 };
    o->frame_label = NULL;
    o->rotate_label = true;
    o->pad_x_frac = 0.08; o->pad_y_frac = 0.08;
    o->grid_x_on = false; o->grid_y_on = false;
    o->grid_x_list = NULL; o->grid_y_list = NULL;
    o->grid_color = (RGBA8){ 210, 210, 210, 255 };
    o->prolog = NULL;
    o->epilog = NULL;
    o->plot_style = NULL;
    o->sf_x = SF_NONE;
    o->sf_y = SF_NONE;

    size_t argc = graphics->data.function.arg_count;

    /* LabelStyle -> color seeds the axis/ticks/frame text-and-line defaults
     * before the main pass below runs, so any of AxesStyle/TicksStyle/
     * FrameStyle the caller also gives still overrides it, regardless of
     * each option's position in the argument list. */
    for (size_t i = 1; i < argc; i++) {
        const Expr* opt = graphics->data.function.args[i];
        if (!opt || opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2) continue;
        const Expr* h0 = opt->data.function.head;
        if (!h0 || h0->type != EXPR_SYMBOL || (h0->data.symbol.name != SYM_Rule && h0->data.symbol.name != SYM_RuleDelayed)) continue;
        const Expr* lhs0 = opt->data.function.args[0];
        if (lhs0->type == EXPR_SYMBOL && lhs0->data.symbol.name == SYM_LabelStyle) {
            RGBA8 c;
            if (resolve_color(opt->data.function.args[1], &c)) {
                o->axes_color = c; o->ticks_color = c; o->frame_color = c;
            }
        }
    }

    for (size_t i = 1; i < argc; i++) {
        const Expr* opt = graphics->data.function.args[i];
        if (!opt || opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2) continue;
        const Expr* h = opt->data.function.head;
        if (!h || h->type != EXPR_SYMBOL) continue;
        if (h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed) continue;
        const Expr* lhs = opt->data.function.args[0];
        const Expr* rhs = opt->data.function.args[1];
        if (lhs->type != EXPR_SYMBOL) continue;
        const char* name = lhs->data.symbol.name;

        if (name == SYM_Axes) {
            o->axes = expr_is_sym(rhs, SYM_True);
        } else if (name == SYM_Frame) {
            /* Frame -> True       : box on all four edges.
             * Frame -> False/None : no frame.
             * Frame -> {{l,r},{b,t}} : per-edge, each True/False. */
            if (frame_edge_on(rhs)) {
                for (int e = 0; e < 4; e++) o->frame_edge[e] = true;
            } else if (rhs->type == EXPR_SYMBOL
                       && (rhs->data.symbol.name == SYM_False || rhs->data.symbol.name == SYM_None)) {
                for (int e = 0; e < 4; e++) o->frame_edge[e] = false;
            } else {
                parse_edge_pairs(rhs, frame_edge_on, o->frame_edge);
            }
            o->frame = o->frame_edge[0] || o->frame_edge[1] || o->frame_edge[2] || o->frame_edge[3];
        } else if (name == SYM_FrameTicks) {
            /* FrameTicks -> Automatic/True : ticks on every drawn edge (default).
             * FrameTicks -> None/False     : frame box but no ticks or labels.
             * FrameTicks -> {{l,r},{b,t}}  : per-edge, each Automatic/None. */
            if (rhs->type == EXPR_SYMBOL
                && (rhs->data.symbol.name == SYM_None || rhs->data.symbol.name == SYM_False)) {
                for (int e = 0; e < 4; e++) o->frame_ticks[e] = false;
            } else if (frame_ticks_on(rhs)) {
                for (int e = 0; e < 4; e++) o->frame_ticks[e] = true;
            } else {
                parse_edge_pairs(rhs, frame_ticks_on, o->frame_ticks);
            }
        } else if (name == SYM_FrameStyle) {
            resolve_color(rhs, &o->frame_color);
        } else if (name == SYM_AspectRatio) {
            /* Automatic (default): keep the <=0 sentinel -> true geometry.
             * Full: fill the window; resolved to height/width after the loop
             * since ImageSize may follow AspectRatio in the option list.
             * Numeric a>0: explicit height-to-width ratio. */
            if (expr_is_sym(rhs, SYM_Automatic)) {
                o->aspect_ratio = -1.0; o->aspect_full = false;
            } else if (expr_is_sym(rhs, SYM_Full)) {
                o->aspect_full = true;
            } else {
                double v;
                if (expr_to_d(rhs, &v) && v > 0) { o->aspect_ratio = v; o->aspect_full = false; }
            }
        } else if (name == SYM_PlotStyle) {
            resolve_color(rhs, &o->style_color);
            o->plot_style = rhs;
        } else if (name == SYM_Background) {
            resolve_color(rhs, &o->background);
        } else if (name == SYM_ImageSize) {
            if (rhs->type == EXPR_FUNCTION && rhs->data.function.head->type == EXPR_SYMBOL
                && rhs->data.function.head->data.symbol.name == SYM_List && rhs->data.function.arg_count == 2) {
                double w, hh;
                if (expr_to_d(rhs->data.function.args[0], &w)) o->width = (long)w;
                if (expr_to_d(rhs->data.function.args[1], &hh)) { o->height = (long)hh; o->height_pinned = true; }
            } else {
                double s;
                if (expr_to_d(rhs, &s) && s > 0) { o->width = (long)s; o->height = (long)(s * 0.75); }
            }
        } else if (name == SYM_PlotRange) {
            /* Symbol forms first, mirroring Wolfram:
             *   Automatic -- data-driven y with spike clipping (the default)
             *   All       -- show every sampled point, no spike clipping */
            if (rhs->type == EXPR_SYMBOL
                && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_All)) {
                o->clip_outliers = (rhs->data.symbol.name != SYM_All);
            }
            /* Two numeric forms:
             *   {{xmin, xmax}, {ymin, ymax}}  -- fix both axes
             *   {ymin, ymax}                  -- fix y only, x stays automatic */
            else if (rhs->type == EXPR_FUNCTION && rhs->data.function.head->type == EXPR_SYMBOL
                && rhs->data.function.head->data.symbol.name == SYM_List
                && rhs->data.function.arg_count == 2) {
                const Expr* a0 = rhs->data.function.args[0];
                const Expr* a1 = rhs->data.function.args[1];
                double xmin, xmax, ymin, ymax;
                if (a0->type == EXPR_FUNCTION && a0->data.function.arg_count == 2
                    && a1->type == EXPR_FUNCTION && a1->data.function.arg_count == 2
                    && expr_to_d(a0->data.function.args[0], &xmin) && expr_to_d(a0->data.function.args[1], &xmax)
                    && expr_to_d(a1->data.function.args[0], &ymin) && expr_to_d(a1->data.function.args[1], &ymax)) {
                    o->x_auto = false; o->y_auto = false;
                    o->range.xmin = xmin; o->range.xmax = xmax;
                    o->range.ymin = ymin; o->range.ymax = ymax;
                } else if (expr_to_d(a0, &ymin) && expr_to_d(a1, &ymax)) {
                    o->y_auto = false;
                    o->range.ymin = ymin; o->range.ymax = ymax;
                }
            }
        } else if (name == SYM_AxesLabel) {
            o->axes_label = rhs;
        } else if (name == SYM_PlotLabel) {
            o->plot_label = rhs;
        } else if (name == SYM_AxesOrigin) {
            double ox, oy;
            if (expr_point(rhs, &ox, &oy)) {
                o->axes_origin_set = true;
                o->axes_origin_x = ox; o->axes_origin_y = oy;
            }
        } else if (name == SYM_AxesStyle) {
            resolve_color(rhs, &o->axes_color);
        } else if (name == SYM_TicksStyle) {
            resolve_color(rhs, &o->ticks_color);
        } else if (name == SYM_FrameLabel) {
            o->frame_label = rhs;
        } else if (name == SYM_RotateLabel) {
            if (expr_is_sym(rhs, SYM_False)) o->rotate_label = false;
            else if (expr_is_sym(rhs, SYM_True)) o->rotate_label = true;
        } else if (name == SYM_PlotRangePadding) {
            if (expr_is_sym(rhs, SYM_None)) {
                o->pad_x_frac = 0.0; o->pad_y_frac = 0.0;
            } else if (rhs->type == EXPR_FUNCTION && rhs->data.function.head->type == EXPR_SYMBOL
                       && rhs->data.function.head->data.symbol.name == SYM_List && rhs->data.function.arg_count == 2) {
                double px, py;
                if (expr_to_d(rhs->data.function.args[0], &px)) o->pad_x_frac = px;
                if (expr_to_d(rhs->data.function.args[1], &py)) o->pad_y_frac = py;
            } else {
                double p;
                if (expr_to_d(rhs, &p)) { o->pad_x_frac = p; o->pad_y_frac = p; }
            }
        } else if (name == SYM_GridLines) {
            /* None (default) : no grid.
             * Automatic       : both axes, at the same major ticks as Axes/Frame.
             * {xspec, yspec}  : independently None/Automatic/an explicit List[...]
             *                   of positions per axis. */
            if (expr_is_sym(rhs, SYM_None)) {
                o->grid_x_on = false; o->grid_y_on = false;
            } else if (expr_is_sym(rhs, SYM_Automatic)) {
                o->grid_x_on = true; o->grid_y_on = true;
                o->grid_x_list = NULL; o->grid_y_list = NULL;
            } else if (rhs->type == EXPR_FUNCTION && rhs->data.function.head->type == EXPR_SYMBOL
                       && rhs->data.function.head->data.symbol.name == SYM_List && rhs->data.function.arg_count == 2) {
                const Expr* xs = rhs->data.function.args[0];
                const Expr* ys = rhs->data.function.args[1];
                if (expr_is_sym(xs, SYM_None)) o->grid_x_on = false;
                else if (expr_is_sym(xs, SYM_Automatic)) { o->grid_x_on = true; o->grid_x_list = NULL; }
                else if (xs->type == EXPR_FUNCTION && xs->data.function.head->type == EXPR_SYMBOL
                         && xs->data.function.head->data.symbol.name == SYM_List) { o->grid_x_on = true; o->grid_x_list = xs; }
                if (expr_is_sym(ys, SYM_None)) o->grid_y_on = false;
                else if (expr_is_sym(ys, SYM_Automatic)) { o->grid_y_on = true; o->grid_y_list = NULL; }
                else if (ys->type == EXPR_FUNCTION && ys->data.function.head->type == EXPR_SYMBOL
                         && ys->data.function.head->data.symbol.name == SYM_List) { o->grid_y_on = true; o->grid_y_list = ys; }
            }
        } else if (name == SYM_GridLinesStyle) {
            resolve_color(rhs, &o->grid_color);
        } else if (name == SYM_Prolog) {
            o->prolog = rhs;
        } else if (name == SYM_Epilog) {
            o->epilog = rhs;
        }
    }

    /* Second pass: scan for the $ScalingMeta[sf_x_int, sf_y_int] metadata
     * node emitted by plotters that support ScalingFunctions.  It is not a
     * Rule, so the main option loop above skips it. */
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = graphics->data.function.args[i];
        if (!a || a->type != EXPR_FUNCTION || a->data.function.arg_count != 2) continue;
        const Expr* ah = a->data.function.head;
        if (!ah || ah->type != EXPR_SYMBOL || ah->data.symbol.name != SYM_ScalingMeta) continue;
        const Expr* sx = a->data.function.args[0];
        const Expr* sy = a->data.function.args[1];
        if (sx->type == EXPR_INTEGER) o->sf_x = (ScaleFnType)sx->data.integer;
        if (sy->type == EXPR_INTEGER) o->sf_y = (ScaleFnType)sy->data.integer;
        break;
    }

    if (o->width < 100) o->width = 100;
    if (o->height < 100) o->height = 100;

    /* AspectRatio -> Full: a height-to-width ratio equal to the window's own
     * ratio makes the data fill it edge to edge (fit_by_width == fit_by_height
     * in the scaling below). Resolved here so it tracks the final ImageSize. */
    if (o->aspect_full) o->aspect_ratio = (double)o->height / (double)o->width;
}

long gfx_window_height(long width, long height, double aspect_ratio,
                       bool aspect_full, bool height_pinned,
                       double data_w, double data_h) {
    if (height_pinned || aspect_full) return height; /* keep the ImageSize box */
    double a = aspect_ratio > 0 ? aspect_ratio : (data_h / data_w);
    if (!isfinite(a) || a <= 0) return height;
    long h = (long)(width * a + 0.5);
    if (h < 100)  h = 100;
    if (h > 2000) h = 2000;
    return h;
}

/* ---------------- Bounding box ---------------- */

static void update_bbox(PlotRange2D* bb, double x, double y) {
    if (x < bb->xmin) bb->xmin = x;
    if (x > bb->xmax) bb->xmax = x;
    if (y < bb->ymin) bb->ymin = y;
    if (y > bb->ymax) bb->ymax = y;
}

static void compute_bbox(const Expr* node, PlotRange2D* bb) {
    if (!node || node->type != EXPR_FUNCTION) return;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_List) {
        double x, y;
        if (n == 2 && expr_to_d(node->data.function.args[0], &x) && expr_to_d(node->data.function.args[1], &y)) {
            update_bbox(bb, x, y);
            return;
        }
        for (size_t i = 0; i < n; i++) compute_bbox(node->data.function.args[i], bb);
    } else if ((name == SYM_Point || name == SYM_Line || name == SYM_Polygon) && n >= 1) {
        compute_bbox(node->data.function.args[0], bb);
    } else if (name == SYM_Rectangle && n >= 2) {
        compute_bbox(node->data.function.args[0], bb);
        compute_bbox(node->data.function.args[1], bb);
    } else if (name == SYM_Circle || name == SYM_Disk) {
        double cx, cy, r;
        if (circle_params(node, &cx, &cy, &r)) {
            update_bbox(bb, cx - r, cy - r);
            update_bbox(bb, cx + r, cy + r);
        }
    } else if (name == SYM_Text && n >= 2) {
        compute_bbox(node->data.function.args[1], bb);
    }
}

/* Append a y-value to a growable buffer, doubling capacity as needed. */
static void ybuf_push(double y, double** buf, size_t* len, size_t* cap) {
    if (*len == *cap) {
        *cap = *cap ? *cap * 2 : 64;
        *buf = realloc(*buf, sizeof(double) * *cap);
    }
    (*buf)[(*len)++] = y;
}

static int cmp_double_asc(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x < y) ? -1 : (x > y) ? 1 : 0;
}

/* Append the absolute slope |dy/dx| of each segment of one polyline. */
static void polyline_slopes(const Expr* pts, double** buf, size_t* len, size_t* cap) {
    size_t n = pts->data.function.arg_count;
    double px = 0, py = 0; bool have = false;
    for (size_t i = 0; i < n; i++) {
        double x, y;
        if (!expr_point(pts->data.function.args[i], &x, &y)) { have = false; continue; }
        if (have) { double dx = x - px; if (dx != 0.0) ybuf_push(fabs((y - py) / dx), buf, len, cap); }
        px = x; py = y; have = true;
    }
}

/* Gather every Line segment's |slope| (recursing through List wrappers and
 * both Line point-list shapes), mirroring draw_polyline's structure walk. */
static void collect_slopes(const Expr* node, double** buf, size_t* len, size_t* cap) {
    if (!node || node->type != EXPR_FUNCTION) return;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_Line && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        const Expr* arg = node->data.function.args[0];
        size_t m = arg->data.function.arg_count;
        if (m > 0 && looks_like_point(arg->data.function.args[0])) {
            polyline_slopes(arg, buf, len, cap);
        } else {
            for (size_t i = 0; i < m; i++)
                if (arg->data.function.args[i]->type == EXPR_FUNCTION)
                    polyline_slopes(arg->data.function.args[i], buf, len, cap);
        }
    } else if (name == SYM_List) {
        for (size_t i = 0; i < n; i++) collect_slopes(node->data.function.args[i], buf, len, cap);
    }
}

/* True when a curve in `prims` contains a near-vertical runaway -- the
 * signature of an asymptote. tan(x) never lands exactly on a pole, so it has
 * no break to key off; instead its climb produces a segment whose |slope| is
 * astronomically larger than the curve's typical slope. A max-to-median slope
 * ratio above ~1000 cleanly separates poles (Tan ~1e17, 1/x ~1e4, Gamma ~1e5)
 * from merely steep smooth curves (x^5 ~200, x^3 ~16, Exp ~4), which the
 * adaptive sampler keeps slope-bounded by refining. Only such curves get the
 * spike-clipping band; everything smooth keeps its full, legitimate extent. */
static bool prims_have_runaway(const Expr* prims) {
    double* sl = NULL; size_t n = 0, cap = 0;
    collect_slopes(prims, &sl, &n, &cap);
    bool runaway = false;
    if (n >= 4) {
        qsort(sl, n, sizeof(double), cmp_double_asc);
        double med = sl[n / 2], mx = sl[n - 1];
        if (med > 0.0 && mx > 1000.0 * med) runaway = true;
    }
    free(sl);
    return runaway;
}

/* Collect every primitive y-value into `buf` (same node set compute_bbox
 * visits), so plot_robust_yrange can pick a spike-resistant vertical band.
 * Mirrors compute_bbox's traversal exactly to stay consistent with it. */
static void gather_ys(const Expr* node, double** buf, size_t* len, size_t* cap) {
    if (!node || node->type != EXPR_FUNCTION) return;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_List) {
        double x, y;
        if (n == 2 && expr_to_d(node->data.function.args[0], &x) && expr_to_d(node->data.function.args[1], &y)) {
            ybuf_push(y, buf, len, cap);
            return;
        }
        for (size_t i = 0; i < n; i++) gather_ys(node->data.function.args[i], buf, len, cap);
    } else if ((name == SYM_Point || name == SYM_Line || name == SYM_Polygon) && n >= 1) {
        gather_ys(node->data.function.args[0], buf, len, cap);
    } else if (name == SYM_Rectangle && n >= 2) {
        gather_ys(node->data.function.args[0], buf, len, cap);
        gather_ys(node->data.function.args[1], buf, len, cap);
    } else if (name == SYM_Circle || name == SYM_Disk) {
        double cx, cy, r;
        if (circle_params(node, &cx, &cy, &r)) { ybuf_push(cy - r, buf, len, cap); ybuf_push(cy + r, buf, len, cap); }
    } else if (name == SYM_Text && n >= 2) {
        gather_ys(node->data.function.args[1], buf, len, cap);
    }
}

/* Hover trace cursor: given a single Line[] point-list run (world-space
 * coordinates, i.e. post-ScalingFunctions, pre-yscale -- exactly what
 * expr_point reads straight off the primitive), find the segment whose x
 * range brackets `want_x` and linearly interpolate y there. This traces
 * *along* the curve rather than snapping to the nearest sample point. */
static bool trace_point_list(const Expr* pts_list, double want_x, double* out_y) {
    size_t n = pts_list->data.function.arg_count;
    double px = 0.0, py = 0.0;
    bool have_prev = false;
    for (size_t i = 0; i < n; i++) {
        double x, y;
        if (!expr_point(pts_list->data.function.args[i], &x, &y)) { have_prev = false; continue; }
        if (have_prev) {
            double lo = px < x ? px : x, hi = px < x ? x : px;
            if (hi > lo && want_x >= lo && want_x <= hi) {
                double f = (want_x - px) / (x - px);
                *out_y = py + (y - py) * f;
                return true;
            }
        }
        px = x; py = y; have_prev = true;
    }
    return false;
}

/* Walk `node` (mirrors draw_primitive's/collect_slopes's List/Line
 * traversal) and, among every Line[] run whose x-range brackets `want_x`,
 * return the one whose interpolated y is closest to `want_y` -- i.e. the
 * curve visually nearest the mouse when several overlap in x (a
 * multi-function Plot[{f,g,...}]). */
static bool trace_nearest_curve_point(const Expr* node, double want_x, double want_y,
                                       double* out_y, bool* have_best, double* best_dy) {
    if (!node || node->type != EXPR_FUNCTION) return false;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_List) {
        for (size_t i = 0; i < n; i++)
            trace_nearest_curve_point(node->data.function.args[i], want_x, want_y, out_y, have_best, best_dy);
        return *have_best;
    }
    if (name == SYM_Line && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        const Expr* arg = node->data.function.args[0];
        size_t m = arg->data.function.arg_count;
        if (m > 0 && looks_like_point(arg->data.function.args[0])) {
            double y;
            if (trace_point_list(arg, want_x, &y)) {
                double dy = fabs(y - want_y);
                if (!*have_best || dy < *best_dy) { *have_best = true; *best_dy = dy; *out_y = y; }
            }
        } else {
            for (size_t i = 0; i < m; i++) {
                const Expr* sub = arg->data.function.args[i];
                if (sub->type != EXPR_FUNCTION) continue;
                double y;
                if (trace_point_list(sub, want_x, &y)) {
                    double dy = fabs(y - want_y);
                    if (!*have_best || dy < *best_dy) { *have_best = true; *best_dy = dy; *out_y = y; }
                }
            }
        }
        return *have_best;
    }
    return *have_best;
}

/* Screen-position hover trace: converts `mouse` to world space via the
 * active camera, finds the nearest on-curve point, and reports it back in
 * world space (post-ScalingFunctions, pre-yscale -- ready to feed straight
 * into DrawCircleV/DrawLineV inside BeginMode2D, or through
 * GetWorldToScreen2D for a screen-space label). Returns false (leaving
 * world_x/world_y untouched) when no curve brackets the cursor. */
static bool hover_trace_find(const Expr* prims, Camera2D camera, double ysc,
                              Vector2 mouse, double* world_x, double* world_y) {
    Vector2 w = GetScreenToWorld2D(mouse, camera);
    double want_x = w.x;
    double want_y = (ysc > 0.0) ? (-w.y / ysc) : -w.y;
    double traced_y = 0.0;
    bool have_best = false;
    double best_dy = 0.0;
    if (!trace_nearest_curve_point(prims, want_x, want_y, &traced_y, &have_best, &best_dy))
        return false;
    *world_x = want_x;
    *world_y = traced_y;
    return true;
}

/* Auto-annotate: roots, local extrema, and inflection points, detected
 * purely numerically from a Line[] run's already-rendered samples (there is
 * no symbolic function available at render time -- see module doc). Each
 * detection is recorded in render space (x, -y*ysc), the same space
 * BeginMode2D draws in and GetWorldToScreen2D expects, so the caller can
 * both plot a dot directly (inside BeginMode2D) and, from the same array,
 * project a screen-space text label afterward (outside BeginMode2D) --
 * mirroring how the hover-trace marker/label split works. */

typedef struct { float x, y; const char* tag; Color col; } Annot;

static void annot_push(Annot** buf, size_t* len, size_t* cap,
                        float x, float y, const char* tag, Color col) {
    if (*len == *cap) {
        *cap = *cap ? *cap * 2 : 32;
        *buf = (Annot*)realloc(*buf, sizeof(Annot) * (*cap));
    }
    Annot* a = &(*buf)[(*len)++];
    a->x = x; a->y = y; a->tag = tag; a->col = col;
}

static void annotate_polyline(const Expr* pts_list, double ysc,
                               Annot** buf, size_t* len, size_t* cap) {
    size_t n = pts_list->data.function.arg_count;
    if (n < 2) return;
    double* xs = (double*)malloc(sizeof(double) * n);
    double* ys = (double*)malloc(sizeof(double) * n);
    size_t m = 0;
    for (size_t i = 0; i < n; i++) {
        double x, y;
        if (expr_point(pts_list->data.function.args[i], &x, &y)) { xs[m] = x; ys[m] = y; m++; }
    }
    const Color root_col = { 20, 140, 20, 255 };
    const Color max_col  = { 200, 40, 40, 255 };
    const Color min_col  = { 40, 90, 200, 255 };
    const Color infl_col = { 160, 100, 20, 255 };

    /* Roots: consecutive samples with a y sign change, x interpolated at y=0. */
    for (size_t i = 0; i + 1 < m; i++) {
        bool cross = (ys[i] <= 0.0 && ys[i + 1] > 0.0) || (ys[i] >= 0.0 && ys[i + 1] < 0.0);
        if (cross && ys[i] != ys[i + 1]) {
            double f = -ys[i] / (ys[i + 1] - ys[i]);
            double rx = xs[i] + (xs[i + 1] - xs[i]) * f;
            annot_push(buf, len, cap, (float)rx, 0.0f, "root", root_col);
        }
    }
    /* Local extrema: consecutive slope-sign changes. */
    for (size_t i = 1; i + 1 < m; i++) {
        double s1 = ys[i] - ys[i - 1], s2 = ys[i + 1] - ys[i];
        if (s1 == 0.0 || s2 == 0.0) continue;
        bool sign1 = s1 > 0.0, sign2 = s2 > 0.0;
        if (sign1 != sign2) {
            bool is_max = sign1 && !sign2;
            annot_push(buf, len, cap, (float)xs[i], (float)(-ys[i] * ysc),
                       is_max ? "max" : "min", is_max ? max_col : min_col);
        }
    }
    /* Inflection points: sign changes in the discrete second difference.
     * d2a is the curvature estimate centered at sample i-1 (from
     * i-2,i-1,i); d2b at sample i (from i-1,i,i+1). A sign change means
     * the true zero-curvature point lies between x[i-1] and x[i] -- so
     * interpolate there the same way roots are interpolated, rather than
     * reporting the sample index i outright. Without this, an inflection
     * that's mathematically coincident with a root (e.g. Sin[x] at
     * x = 0, Pi, 2 Pi, where Sin'' = -Sin) lands one sample over from the
     * root marker instead of on top of it. */
    for (size_t i = 2; i + 1 < m; i++) {
        double d2a = (ys[i] - ys[i - 1]) - (ys[i - 1] - ys[i - 2]);
        double d2b = (ys[i + 1] - ys[i]) - (ys[i] - ys[i - 1]);
        if ((d2a > 0.0) != (d2b > 0.0) && d2a != d2b) {
            double f = d2a / (d2a - d2b);
            double ix = xs[i - 1] + (xs[i] - xs[i - 1]) * f;
            double iy = ys[i - 1] + (ys[i] - ys[i - 1]) * f;
            annot_push(buf, len, cap, (float)ix, (float)(-iy * ysc), "infl", infl_col);
        }
    }
    free(xs); free(ys);
}

static void collect_annotations(const Expr* node, double ysc,
                                 Annot** buf, size_t* len, size_t* cap) {
    if (!node || node->type != EXPR_FUNCTION) return;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_List) {
        for (size_t i = 0; i < n; i++) collect_annotations(node->data.function.args[i], ysc, buf, len, cap);
        return;
    }
    if (name == SYM_Line && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        const Expr* arg = node->data.function.args[0];
        size_t m = arg->data.function.arg_count;
        if (m > 0 && looks_like_point(arg->data.function.args[0])) {
            annotate_polyline(arg, ysc, buf, len, cap);
        } else {
            for (size_t i = 0; i < m; i++) {
                const Expr* sub = arg->data.function.args[i];
                if (sub->type == EXPR_FUNCTION) annotate_polyline(sub, ysc, buf, len, cap);
            }
        }
    }
}

/* Total number of dots a scatter renders: every coordinate inside a Point[...]
 * primitive (the single-point Point[{x,y}] and the cloud Point[{{x,y},...}]
 * shapes draw_primitive handles), recursing through List wrappers. Mirrors the
 * Point branch of draw_primitive so the count matches what is actually drawn.
 * Drives the adaptive marker-size shrink at the home zoom. */
static size_t count_points(const Expr* node) {
    if (!node || node->type != EXPR_FUNCTION) return 0;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return 0;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_Point && n >= 1) {
        const Expr* arg = node->data.function.args[0];
        double x, y;
        if (expr_point(arg, &x, &y)) return 1;
        size_t c = 0;
        if (arg->type == EXPR_FUNCTION)
            for (size_t i = 0; i < arg->data.function.arg_count; i++) {
                double px, py;
                if (expr_point(arg->data.function.args[i], &px, &py)) c++;
            }
        return c;
    }
    if (name == SYM_List) {
        size_t c = 0;
        for (size_t i = 0; i < n; i++) c += count_points(node->data.function.args[i]);
        return c;
    }
    return 0;
}

/* ---------------- Drawing ---------------- */

typedef struct {
    Color color;
    float thickness;  /* world units; <= 0 means hairline */
    float point_size; /* world units (radius) */
    float text_scale; /* world units per label cap-height unit, for Text[] */
    float yscale;     /* data-y -> render-y factor (non-uniform PlotRange/AspectRatio) */
    /* Size bases for the style directives, fixed at the home view so a
     * directive means the same on screen, in a PNG and in the PDF writer:
     * Thickness/PointSize/Dashing fractions are of the plot-region width in
     * pixels (plot_w_px), and a pixel is px world units. */
    float plot_w_px;
    float px;
    float dash[GFX_MAX_DASH]; /* Dashing pattern, world units; ndash 0 = solid */
    int   ndash;
} DrawState;

static void stroke_segment(Vector2 a, Vector2 b, const DrawState* state) {
    if (state->thickness > 0.0001f) DrawLineEx(a, b, state->thickness, state->color);
    else DrawLineV(a, b, state->color);
}

/* Dash-pattern cursor carried along a polyline so the pattern runs on
 * across vertices (as a PDF dash does) instead of restarting per segment. */
typedef struct { int idx; float rem; } DashCursor;

/* Step to the next pattern element(s). A zero-length "on" element is a dot
 * (a round cap of the line's width), drawn at `at`. */
static void dash_advance(DashCursor* dc, const DrawState* st, Vector2 at) {
    for (int guard = 0; dc->rem <= 1e-9f && guard < 2 * GFX_MAX_DASH; guard++) {
        if (dc->idx % 2 == 0 && st->dash[dc->idx] <= 0.0f) {
            float r = st->thickness * 0.5f;
            if (r < st->px) r = st->px;
            DrawCircleV(at, r, st->color);
        }
        dc->idx = (dc->idx + 1) % st->ndash;
        dc->rem = st->dash[dc->idx];
    }
}

static void dashed_segment(Vector2 a, Vector2 b, const DrawState* st, DashCursor* dc) {
    float dx = b.x - a.x, dy = b.y - a.y;
    float len = sqrtf(dx * dx + dy * dy);
    if (len <= 0.0f) return;
    float t = 0.0f;
    while (t < len) {
        float step = fminf(dc->rem, len - t);
        if (dc->idx % 2 == 0 && step > 0.0f) {
            Vector2 p = { a.x + dx * (t / len), a.y + dy * (t / len) };
            Vector2 q = { a.x + dx * ((t + step) / len), a.y + dy * ((t + step) / len) };
            stroke_segment(p, q, st);
        }
        t += step;
        dc->rem -= step;
        if (dc->rem <= 1e-9f)
            dash_advance(dc, st, (Vector2){ a.x + dx * (t / len), a.y + dy * (t / len) });
    }
}

static void draw_polyline(const Expr* pts_list, const DrawState* state) {
    size_t n = pts_list->data.function.arg_count;
    Vector2 prev = { 0, 0 };
    bool have_prev = false;
    DashCursor dc = { 0, state->ndash > 0 ? state->dash[0] : 0.0f };
    for (size_t i = 0; i < n; i++) {
        double x, y;
        if (!expr_point(pts_list->data.function.args[i], &x, &y)) { have_prev = false; continue; }
        Vector2 cur = { (float)x, (float)(-y * state->yscale) };
        if (state->ndash > 0 && !have_prev) {
            /* Each run restarts the pattern (a leading dot included). */
            dc.idx = 0; dc.rem = state->dash[0];
            dash_advance(&dc, state, cur);
        }
        if (have_prev) {
            if (state->ndash > 0) dashed_segment(prev, cur, state, &dc);
            else stroke_segment(prev, cur, state);
        }
        prev = cur;
        have_prev = true;
    }
}

/* Draw a handful of dots walking `pts_list` (a List of {x,y} points, same
 * shape draw_polyline takes) by arc length, phase-driven by GetTime() --
 * see the SYM_AnimatedStreamline case in draw_primitive. Recomputes arc
 * length fresh every call; cheap (O(points-per-streamline)) and consistent
 * with the rest of this render pass never caching across frames. */
static void draw_stream_particles(const Expr* pts_list, const DrawState* state) {
    size_t m = pts_list->data.function.arg_count;
    if (m < 2) return;

    Vector2* rp = (Vector2*)malloc(sizeof(Vector2) * m);
    size_t rn = 0;
    for (size_t i = 0; i < m; i++) {
        double x, y;
        if (expr_point(pts_list->data.function.args[i], &x, &y))
            rp[rn++] = (Vector2){ (float)x, (float)(-y * state->yscale) };
    }
    if (rn < 2) { free(rp); return; }

    float* cum = (float*)malloc(sizeof(float) * rn);
    cum[0] = 0.0f;
    for (size_t i = 1; i < rn; i++) {
        float dx = rp[i].x - rp[i - 1].x, dy = rp[i].y - rp[i - 1].y;
        cum[i] = cum[i - 1] + sqrtf(dx * dx + dy * dy);
    }
    float total = cum[rn - 1];
    if (total > 1e-9f) {
        const int K = 4;              /* particles per streamline */
        const double speed = 0.15;    /* full traversals per second */
        double t = GetTime();
        float radius = (state->point_size > 0.001f) ? state->point_size * 1.4f
                                                      : total * 0.01f;
        for (int k = 0; k < K; k++) {
            double phase = fmod(t * speed + (double)k / (double)K, 1.0);
            float target = (float)phase * total;
            size_t seg = 0;
            while (seg + 1 < rn && cum[seg + 1] < target) seg++;
            Vector2 p;
            if (seg + 1 < rn) {
                float span = cum[seg + 1] - cum[seg];
                float f = (span > 1e-9f) ? (target - cum[seg]) / span : 0.0f;
                p.x = rp[seg].x + (rp[seg + 1].x - rp[seg].x) * f;
                p.y = rp[seg].y + (rp[seg + 1].y - rp[seg].y) * f;
            } else {
                p = rp[rn - 1];
            }
            DrawCircleV(p, radius, state->color);
        }
    }
    free(cum);
    free(rp);
}

static void draw_primitive(const Expr* node, DrawState* state) {
    if (!node || node->type != EXPR_FUNCTION) return;
    const Expr* h = node->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return;
    const char* name = h->data.symbol.name;
    size_t n = node->data.function.arg_count;

    if (name == SYM_List) {
        /* A List is a directive scope, as in Mathematica: styles set inside
         * {...} do not leak past it (Show[g1, g2]'s inputs, a dashed curve
         * among several). The PDF writer scopes identically. */
        DrawState saved = *state;
        for (size_t i = 0; i < n; i++) draw_primitive(node->data.function.args[i], state);
        *state = saved;
        return;
    }
    if (name == SYM_Directive) {
        for (size_t i = 0; i < n; i++) draw_primitive(node->data.function.args[i], state);
        return;
    }
    {
        RGBA8 c;
        if (resolve_color(node, &c)) { state->color = to_raylib(c); return; }
    }
    {
        /* Thickness/AbsoluteThickness, PointSize/AbsolutePointSize and
         * Dashing/AbsoluteDashing, resolved by the helpers the PDF writer
         * shares: points -> pixels -> world units. */
        double v, d[GFX_MAX_DASH];
        int nd;
        if (gfx_thickness_pts(node, state->plot_w_px, &v)) {
            state->thickness = (float)(v * state->px);
            return;
        }
        if (gfx_point_radius_pts(node, state->plot_w_px, &v)) {
            state->point_size = (float)(v * state->px);
            return;
        }
        if (gfx_dash_pts(node, state->plot_w_px, d, GFX_MAX_DASH, &nd)) {
            state->ndash = nd;
            /* Floor a positive length at a quarter pixel so a vanishingly
             * small Dashing cannot turn one segment into millions of draws. */
            for (int i = 0; i < nd; i++)
                state->dash[i] = (float)((d[i] > 0.0 && d[i] < 0.25 ? 0.25 : d[i]) * state->px);
            return;
        }
    }
    if (name == SYM_Opacity) {
        double a;
        RGBA8 c;
        /* Opacity[a, color]: the colour first, then its alpha (audit Opacity#1) */
        if (n >= 2 && resolve_color(node->data.function.args[1], &c)) state->color = to_raylib(c);
        if (n >= 1 && expr_to_d(node->data.function.args[0], &a)) state->color.a = (unsigned char)(a * 255);
        return;
    }
    if (name == SYM_Point && n >= 1) {
        const Expr* arg = node->data.function.args[0];
        double x, y;
        if (expr_point(arg, &x, &y)) {
            DrawCircleV((Vector2){ (float)x, (float)(-y * state->yscale) }, state->point_size, state->color);
        } else if (arg->type == EXPR_FUNCTION) {
            for (size_t i = 0; i < arg->data.function.arg_count; i++) {
                double px, py;
                if (expr_point(arg->data.function.args[i], &px, &py))
                    DrawCircleV((Vector2){ (float)px, (float)(-py * state->yscale) }, state->point_size, state->color);
            }
        }
        return;
    }
    if (name == SYM_Line && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        const Expr* arg = node->data.function.args[0];
        size_t m = arg->data.function.arg_count;
        if (m > 0 && looks_like_point(arg->data.function.args[0])) {
            draw_polyline(arg, state);
        } else {
            for (size_t i = 0; i < m; i++) {
                const Expr* sub = arg->data.function.args[i];
                if (sub->type == EXPR_FUNCTION) draw_polyline(sub, state);
            }
        }
        return;
    }
    if (name == SYM_AnimatedStreamline && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        /* AnimatedStreamline[{{x1,y1},...,{xn,yn}}]: draw the shaft exactly
         * like Line[...], then walk it with a few particle dots advancing
         * by arc length over time. GetTime() (wall clock since InitWindow)
         * drives the phase directly -- no per-primitive persistent state,
         * consistent with this whole draw pass being recomputed every
         * frame from scratch. */
        const Expr* arg = node->data.function.args[0];
        draw_polyline(arg, state);
        draw_stream_particles(arg, state);
        return;
    }
    if (name == SYM_Rectangle && n >= 2) {
        double x1, y1, x2, y2;
        if (expr_point(node->data.function.args[0], &x1, &y1) && expr_point(node->data.function.args[1], &x2, &y2)) {
            double xmin = x1 < x2 ? x1 : x2, xmax = x1 < x2 ? x2 : x1;
            double ymin = y1 < y2 ? y1 : y2, ymax = y1 < y2 ? y2 : y1;
            Rectangle r = { (float)xmin, (float)(-ymax * state->yscale),
                            (float)(xmax - xmin), (float)((ymax - ymin) * state->yscale) };
            DrawRectangleRec(r, state->color);
        }
        return;
    }
    if (name == SYM_Circle || name == SYM_Disk) {
        double cx, cy, r;
        if (circle_params(node, &cx, &cy, &r)) {
            Vector2 center = { (float)cx, (float)(-cy * state->yscale) };
            if (name == SYM_Disk) DrawCircleV(center, (float)r, state->color);
            else if (state->thickness > 1.5f * state->px) {
                /* An explicit Thickness/Thick outline, as the PDF strokes it. */
                float h = state->thickness * 0.5f;
                DrawRing(center, (float)r - h, (float)r + h, 0.0f, 360.0f, 96, state->color);
            }
            else DrawCircleLinesV(center, (float)r, state->color);
        }
        return;
    }
    if (name == SYM_Polygon && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        const Expr* arg = node->data.function.args[0];
        size_t m = arg->data.function.arg_count;
        if (m >= 3) {
            Vector2* poly = malloc(sizeof(Vector2) * m);
            size_t cnt = 0;
            for (size_t i = 0; i < m; i++) {
                double x, y;
                if (expr_point(arg->data.function.args[i], &x, &y)) poly[cnt++] = (Vector2){ (float)x, (float)(-y * state->yscale) };
            }
            if (cnt >= 3) {
                /* DrawTriangleFan requires counter-clockwise vertices (per
                 * raylib's own doc comment), but Mathematica's Polygon[]
                 * imposes no winding convention on the user -- a clockwise
                 * list (e.g. the natural reading order for a rectangle's
                 * corners) would otherwise render nothing at all. */
                double* xs = malloc(sizeof(double) * cnt);
                double* ys = malloc(sizeof(double) * cnt);
                for (size_t i = 0; i < cnt; i++) { xs[i] = poly[i].x; ys[i] = poly[i].y; }
                bool reverse = polygon_signed_area(xs, ys, (int)cnt) > 0.0;
                free(xs); free(ys);
                if (reverse) {
                    for (size_t i = 0, j = cnt - 1; i < j; i++, j--) {
                        Vector2 t = poly[i]; poly[i] = poly[j]; poly[j] = t;
                    }
                }
                DrawTriangleFan(poly, (int)cnt, state->color);
            }
            free(poly);
        }
        return;
    }
    if (name == SYM_Arrow && n >= 1 && head_is(node->data.function.args[0], SYM_List)
        && node->data.function.args[0]->data.function.arg_count > 0
        && head_is(node->data.function.args[0]->data.function.args[0], SYM_List)
        && node->data.function.args[0]->data.function.args[0]->data.function.arg_count > 0
        && head_is(node->data.function.args[0]->data.function.args[0]->data.function.args[0], SYM_List)) {
        /* Arrow[{line1, line2, ...}]: one arrow each (audit Arrow#1) */
        const Expr* lines = node->data.function.args[0];
        for (size_t i = 0; i < lines->data.function.arg_count; i++) {
            Expr* one = expr_new_function(expr_new_symbol(SYM_Arrow),
                                          (Expr*[]){ expr_copy(lines->data.function.args[i]) }, 1);
            draw_primitive(one, state);
            expr_free(one);
        }
        return;
    }
    if (name == SYM_Arrow && n >= 1 && node->data.function.args[0]->type == EXPR_FUNCTION) {
        /* Arrow[{{x1,y1},...,{xn,yn}}]: polyline shaft + filled arrowhead triangle.
         * All sizing is in plot coordinates — no viewport-pixel dependency — so
         * the head stays proportional to the segment at any zoom level. */
        const Expr* arg = node->data.function.args[0];
        size_t m = arg->data.function.arg_count;
        if (m < 2) return;
        double* px = malloc(sizeof(double) * m);
        double* py = malloc(sizeof(double) * m);
        size_t cnt = 0;
        for (size_t i = 0; i < m; i++) {
            double x, y;
            if (expr_point(arg->data.function.args[i], &x, &y))
                { px[cnt] = x; py[cnt++] = -y * state->yscale; }
        }
        if (cnt >= 2) {
            double dx = px[cnt - 1] - px[cnt - 2];
            double dy = py[cnt - 1] - py[cnt - 2];
            double seg_len = sqrt(dx * dx + dy * dy);
            if (seg_len < 1e-30) { free(px); free(py); return; }

            /* head_len = 40% of the segment, capped at 12× line thickness so
             * long arrows don't get disproportionately large heads. */
            double head_len = seg_len * 0.40;
            double thick_cap = (double)state->thickness * 12.0;
            if (thick_cap > 0 && head_len > thick_cap) head_len = thick_cap;
            if (head_len > seg_len) head_len = seg_len;

            double ux = dx / seg_len;
            double uy = dy / seg_len;
            double shaft_ex = px[cnt - 1] - ux * head_len;
            double shaft_ey = py[cnt - 1] - uy * head_len;

            for (size_t i = 0; i + 1 < cnt; i++) {
                double ex = (i + 2 == cnt) ? shaft_ex : px[i + 1];
                double ey = (i + 2 == cnt) ? shaft_ey : py[i + 1];
                DrawLineEx((Vector2){ (float)px[i], (float)py[i] },
                           (Vector2){ (float)ex, (float)ey },
                           state->thickness, state->color);
            }

            double hw = head_len * 0.40; /* half-width */
            double nx = -uy, ny = ux;
            Vector2 tip   = { (float)px[cnt - 1], (float)py[cnt - 1] };
            Vector2 base1 = { (float)(shaft_ex + nx * hw), (float)(shaft_ey + ny * hw) };
            Vector2 base2 = { (float)(shaft_ex - nx * hw), (float)(shaft_ey - ny * hw) };
            DrawTriangle(base2, base1, tip, state->color);
        }
        free(px); free(py);
        return;
    }
    if (name == SYM_Text && n >= 2) {
        double x, y;
        if (!expr_point(node->data.function.args[1], &x, &y)) return;
        const Expr* content = node->data.function.args[0];
        char* owned = NULL;
        const char* label;
        if (content->type == EXPR_STRING) {
            label = content->data.string;
        } else {
            owned = expr_to_string((Expr*)content);
            label = owned ? owned : "";
        }
        float w = label_font_width(label, state->text_scale);
        label_font_draw(label, (float)x - w / 2.0f, (float)(-y * state->yscale),
                        state->text_scale, 0.0f, state->color);
        if (owned) free(owned);
        return;
    }
}

/* Apply a style spec without opening a scope (a List's members all apply). */
static void apply_style_spec(const Expr* s, DrawState* st) {
    if (s && s->type == EXPR_FUNCTION && s->data.function.head->type == EXPR_SYMBOL
        && s->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < s->data.function.arg_count; i++)
            apply_style_spec(s->data.function.args[i], st);
        return;
    }
    draw_primitive(s, st);
}

/* The starting style of the plot's own primitives from its PlotStyle option:
 * a single-curve Plot/ListPlot/ParametricPlot is drawn in it (Directive,
 * Dashed, Thick, PointSize, ... as well as a plain colour). A List of styles
 * is per curve -- the multi-curve builders bake those into the primitives --
 * so only its first entry applies here. Mirrors the PDF writer. */
static void apply_plot_style(const Expr* ps, DrawState* st) {
    if (!ps) return;
    if (ps->type == EXPR_FUNCTION && ps->data.function.head->type == EXPR_SYMBOL
        && ps->data.function.head->data.symbol.name == SYM_List) {
        /* Several styles: every curve's own is baked into the primitives, so
         * none is a base -- the first curve's Thickness must not reach the
         * second (audit Directive#1). */
        if (ps->data.function.arg_count != 1) return;
        ps = ps->data.function.args[0];
    }
    apply_style_spec(ps, st);
}

/* ---------------- Axes ---------------- */

double nice_step(double range, int target_ticks) {
    if (range <= 0) return 1.0;
    double raw = range / target_ticks;
    double mag = pow(10.0, floor(log10(raw)));
    double norm = raw / mag;
    double step;
    if (norm < 1.5) step = 1.0;
    else if (norm < 3.0) step = 2.0;
    else if (norm < 7.0) step = 5.0;
    else step = 10.0;
    return step * mag;
}

/* The portion of world-space currently visible through `camera` in a
 * `win_w` x `win_h` window -- axes are drawn against this (recomputed
 * every frame) rather than the data's original bounding box, so they
 * always reach the window edges and their tick spacing adapts as you
 * zoom, instead of staying pinned to a fixed world-space length. */
static PlotRange2D compute_visible_range(Camera2D camera, int win_w, int win_h) {
    Vector2 corners[4] = {
        GetScreenToWorld2D((Vector2){ 0, 0 }, camera),
        GetScreenToWorld2D((Vector2){ (float)win_w, 0 }, camera),
        GetScreenToWorld2D((Vector2){ 0, (float)win_h }, camera),
        GetScreenToWorld2D((Vector2){ (float)win_w, (float)win_h }, camera),
    };
    PlotRange2D r = { DBL_MAX, -DBL_MAX, DBL_MAX, -DBL_MAX };
    for (int i = 0; i < 4; i++) {
        double x = corners[i].x, y = -corners[i].y; /* undo the y-flip convention */
        if (x < r.xmin) r.xmin = x;
        if (x > r.xmax) r.xmax = x;
        if (y < r.ymin) r.ymin = y;
        if (y > r.ymax) r.ymax = y;
    }
    return r;
}

/* Resolve where the axes cross: the explicit AxesOrigin override (its
 * data-space y converted to render-space via ysc), or the default (0 if in
 * range, else clamp to the near edge) when unset. */
static void axes_origin(const PlotRange2D* range, double ysc, const GfxOptions* o,
                         double* ox, double* oy) {
    if (o->axes_origin_set) {
        *ox = o->axes_origin_x;
        *oy = o->axes_origin_y * ysc;
        return;
    }
    *ox = (range->xmin <= 0 && range->xmax >= 0) ? 0.0 : range->xmin;
    *oy = (range->ymin <= 0 && range->ymax >= 0) ? 0.0 : range->ymin;
}

/* Axis crossing for the default (unset AxesOrigin) case, but clamped into the
 * data region rather than the visible window. `vis` is the visible render-space
 * range (so the cross defaults track the viewport as you pan); `drange` is the
 * data-space plot range (the rectangle the data is fitted to, inset from the
 * window by the reserved label margin). Without this clamp, a 0-off-screen axis
 * sticks to the window edge, where its outward tick labels — drawn just outside
 * the axis — fall past the border and get cropped. Clamping pins the axis to
 * the data's edge instead, so those labels land in the reserved margin. `oy` is
 * returned in render space (×ysc), matching axes_origin. An explicit AxesOrigin
 * is honoured verbatim (no clamp). */
static void axes_origin_in_region(const PlotRange2D* vis, const PlotRange2D* drange,
                                  double ysc, const GfxOptions* o, double* ox, double* oy) {
    axes_origin(vis, ysc, o, ox, oy);
    if (o->axes_origin_set) return;
    double rylo = drange->ymin * ysc, ryhi = drange->ymax * ysc;
    if (*ox < drange->xmin) *ox = drange->xmin;
    if (*ox > drange->xmax) *ox = drange->xmax;
    if (*oy < rylo) *oy = rylo;
    if (*oy > ryhi) *oy = ryhi;
}

/* World-space axis/tick lines -- call inside BeginMode2D so they pan and
 * zoom with the data. */
/* `range` is in render space (post y-scale). `ysc` maps data-y -> render-y;
 * y ticks are placed at nice *data* values (data*ysc), so labels read true.
 * `zoom` is the camera zoom: the strokes are drawn 1.5 px wide on screen (to
 * match the frame's weight) by expressing the world-space width as 1.5/zoom. */
/* Generate "nice" log-scale tick positions for a scaled axis.
 * world_min/world_max are in world (scaled) space; sf is the active scale.
 * Writes up to max_n ticks: world positions into ticks_w[], original
 * (data-space) values into ticks_v[].  Returns the count.
 *
 * Ticks are placed at 1×, 2×, 5× per decade in the original domain when
 * the visible span covers ≤4 decades; only at decade powers otherwise.
 * This mirrors Mathematica's logarithmic tick placement. */
static int gen_log_ticks(double world_min, double world_max, ScaleFnType sf,
                          double* ticks_w, double* ticks_v, int max_n) {
    double orig_min = scale_invert(sf, world_min);
    double orig_max = scale_invert(sf, world_max);
    if (orig_min <= 0.0 || orig_max <= 0.0 || orig_min >= orig_max) return 0;

    double l10_min = floor(log10(orig_min));
    double l10_max = ceil(log10(orig_max));
    int n_decades = (int)(l10_max - l10_min);
    if (n_decades < 1) n_decades = 1;

    /* Sub-decade candidates per decade: 1, 2, 5 for narrow spans; 1 only wide */
    static const double sub_narrow[] = { 1.0, 2.0, 5.0 };
    static const double sub_wide[]   = { 1.0 };
    const double* sub  = (n_decades <= 4) ? sub_narrow : sub_wide;
    int           nsub = (n_decades <= 4) ? 3          : 1;

    int n = 0;
    for (int d = (int)l10_min - 1; d <= (int)l10_max; d++) {
        double decade = pow(10.0, (double)d);
        for (int s = 0; s < nsub; s++) {
            double v = sub[s] * decade;
            if (v < orig_min * (1.0 - 1e-9)) continue;
            if (v > orig_max * (1.0 + 1e-9)) break;
            double w = scale_apply(sf, v);
            if (n < max_n) { ticks_w[n] = w; ticks_v[n] = v; n++; }
        }
    }
    return n;
}

static void draw_axes_lines(const PlotRange2D* range, const PlotRange2D* drange,
                            double ysc, float zoom, const GfxOptions* o) {
    double ox, oy;
    axes_origin_in_region(range, drange, ysc, o, &ox, &oy);
    float w = (zoom > 0.0f) ? 1.5f / zoom : 1.5f;
    Color col = to_raylib(o->axes_color);

    DrawLineEx((Vector2){ (float)range->xmin, (float)-oy }, (Vector2){ (float)range->xmax, (float)-oy }, w, col);
    DrawLineEx((Vector2){ (float)ox, (float)-range->ymin }, (Vector2){ (float)ox, (float)-range->ymax }, w, col);

    double xtick = (range->ymax - range->ymin) * 0.015;
    double ytick = (range->xmax - range->xmin) * 0.015;

    if (o->sf_x != SF_NONE) {
        double tw[128]; double tv[128];
        int nt = gen_log_ticks(range->xmin, range->xmax, o->sf_x, tw, tv, 128);
        for (int i = 0; i < nt; i++)
            DrawLineEx((Vector2){ (float)tw[i], (float)-(oy - xtick) },
                       (Vector2){ (float)tw[i], (float)-(oy + xtick) }, w, col);
    } else {
        double xstep = nice_step(range->xmax - range->xmin, 8);
        for (double tx = ceil(range->xmin / xstep) * xstep; tx <= range->xmax + 1e-9; tx += xstep)
            DrawLineEx((Vector2){ (float)tx, (float)-(oy - xtick) },
                       (Vector2){ (float)tx, (float)-(oy + xtick) }, w, col);
    }

    double dymin = range->ymin / ysc, dymax = range->ymax / ysc;
    if (o->sf_y != SF_NONE) {
        double tw[128]; double tv[128];
        int nt = gen_log_ticks(dymin, dymax, o->sf_y, tw, tv, 128);
        for (int i = 0; i < nt; i++) {
            double ry = tw[i] * ysc;
            DrawLineEx((Vector2){ (float)(ox - ytick), (float)-ry },
                       (Vector2){ (float)(ox + ytick), (float)-ry }, w, col);
        }
    } else {
        double ystep = nice_step(dymax - dymin, 6);
        for (double ty = ceil(dymin / ystep) * ystep; ty <= dymax + 1e-9; ty += ystep) {
            double ry = ty * ysc;
            DrawLineEx((Vector2){ (float)(ox - ytick), (float)-ry },
                       (Vector2){ (float)(ox + ytick), (float)-ry }, w, col);
        }
    }
}

/* Light grid lines at major tick positions (GridLines -> Automatic) or
 * explicit numeric positions (GridLines -> {xlist, ylist}). Call inside
 * BeginMode2D, before the axes/curve, so they sit underneath everything. */
static void draw_gridlines(const PlotRange2D* range, double ysc, float zoom, const GfxOptions* o) {
    if (!o->grid_x_on && !o->grid_y_on) return;
    float w = (zoom > 0.0f) ? 1.0f / zoom : 1.0f;
    Color col = to_raylib(o->grid_color);

    if (o->grid_x_on) {
        if (o->grid_x_list) {
            size_t n = o->grid_x_list->data.function.arg_count;
            for (size_t i = 0; i < n; i++) {
                double tx;
                if (expr_to_d(o->grid_x_list->data.function.args[i], &tx))
                    DrawLineEx((Vector2){ (float)tx, (float)-range->ymin }, (Vector2){ (float)tx, (float)-range->ymax }, w, col);
            }
        } else {
            double xstep = nice_step(range->xmax - range->xmin, 8);
            for (double tx = ceil(range->xmin / xstep) * xstep; tx <= range->xmax + 1e-9; tx += xstep)
                DrawLineEx((Vector2){ (float)tx, (float)-range->ymin }, (Vector2){ (float)tx, (float)-range->ymax }, w, col);
        }
    }
    if (o->grid_y_on) {
        if (o->grid_y_list) {
            size_t n = o->grid_y_list->data.function.arg_count;
            for (size_t i = 0; i < n; i++) {
                double ty;
                if (expr_to_d(o->grid_y_list->data.function.args[i], &ty)) {
                    double ry = ty * ysc;
                    DrawLineEx((Vector2){ (float)range->xmin, (float)-ry }, (Vector2){ (float)range->xmax, (float)-ry }, w, col);
                }
            }
        } else {
            double dymin = range->ymin / ysc, dymax = range->ymax / ysc;
            double ystep = nice_step(dymax - dymin, 6);
            for (double ty = ceil(dymin / ystep) * ystep; ty <= dymax + 1e-9; ty += ystep) {
                double ry = ty * ysc;
                DrawLineEx((Vector2){ (float)range->xmin, (float)-ry }, (Vector2){ (float)range->xmax, (float)-ry }, w, col);
            }
        }
    }
}

/* Screen-space tick labels -- call after EndMode2D with the same camera
 * so labels stay a crisp, fixed pixel size regardless of zoom.
 *
 * Each label is anchored to the *outer* end of its tick mark (not the axis
 * line) plus a small screen-pixel gap, so the digits sit clear of the ticks
 * instead of overprinting them. The label baseline grows upward by
 * `cap = LABEL_FONT_CAP_HEIGHT * scale` px, which the offsets account for:
 * x-labels drop the baseline a full cap-height below the tick so the whole
 * glyph clears it; y-labels recentre vertically on the tick by half a cap. */
static void draw_axes_labels(const PlotRange2D* range, const PlotRange2D* drange,
                             Camera2D camera, double ysc, const GfxOptions* o) {
    double ox, oy;
    axes_origin_in_region(range, drange, ysc, o, &ox, &oy);
    Color col = to_raylib(o->ticks_color);
    double dymin = range->ymin / ysc, dymax = range->ymax / ysc;
    double xtick = (range->ymax - range->ymin) * 0.015;
    double ytick = (range->xmax - range->xmin) * 0.015;
    const float scale = 1.5f;
    const float cap = LABEL_FONT_CAP_HEIGHT * scale;
    const float gap = 5.0f;
    char buf[64];

    /* X tick labels */
    if (o->sf_x != SF_NONE) {
        double tw[128]; double tv[128];
        int nt = gen_log_ticks(range->xmin, range->xmax, o->sf_x, tw, tv, 128);
        for (int i = 0; i < nt; i++) {
            snprintf(buf, sizeof(buf), "%g", tv[i]);
            Vector2 tip = GetWorldToScreen2D((Vector2){ (float)tw[i], (float)-(oy - xtick) }, camera);
            float lw = label_font_width(buf, scale);
            label_font_draw_ex(buf, tip.x - lw / 2.0f, tip.y + gap + cap, scale, 0.0f, col, 1.5f);
        }
    } else {
        double xstep = nice_step(range->xmax - range->xmin, 8);
        for (double tx = ceil(range->xmin / xstep) * xstep; tx <= range->xmax + 1e-9; tx += xstep) {
            if (fabs(tx) < 1e-9) tx = 0.0;
            snprintf(buf, sizeof(buf), "%g", tx);
            Vector2 tip = GetWorldToScreen2D((Vector2){ (float)tx, (float)-(oy - xtick) }, camera);
            float lw = label_font_width(buf, scale);
            label_font_draw_ex(buf, tip.x - lw / 2.0f, tip.y + gap + cap, scale, 0.0f, col, 1.5f);
        }
    }

    /* Y tick labels */
    if (o->sf_y != SF_NONE) {
        double tw[128]; double tv[128];
        int nt = gen_log_ticks(dymin, dymax, o->sf_y, tw, tv, 128);
        for (int i = 0; i < nt; i++) {
            snprintf(buf, sizeof(buf), "%g", tv[i]);
            Vector2 tip = GetWorldToScreen2D((Vector2){ (float)(ox - ytick), (float)(-tw[i] * ysc) }, camera);
            float lw = label_font_width(buf, scale);
            label_font_draw_ex(buf, tip.x - lw - gap, tip.y + cap / 2.0f, scale, 0.0f, col, 1.5f);
        }
    } else {
        double ystep = nice_step(dymax - dymin, 6);
        for (double ty = ceil(dymin / ystep) * ystep; ty <= dymax + 1e-9; ty += ystep) {
            if (fabs(ty) < 1e-9) ty = 0.0;
            snprintf(buf, sizeof(buf), "%g", ty);
            Vector2 tip = GetWorldToScreen2D((Vector2){ (float)(ox - ytick), (float)(-ty * ysc) }, camera);
            float lw = label_font_width(buf, scale);
            label_font_draw_ex(buf, tip.x - lw - gap, tip.y + cap / 2.0f, scale, 0.0f, col, 1.5f);
        }
    }
}

/* ---------------- Frame ----------------
 *
 * A Frame (Frame -> True) rules the plot with a rectangle along its edges,
 * replacing the through-the-origin cross of Axes. Unlike the axes, the frame
 * is a *fixed screen-space rectangle* inset from the window by a reserved
 * margin (see graphics_show): the data is fitted to and clipped against this
 * interior, so the curve never spills past the frame. The frame stays put
 * while the data pans/zooms within it, and the tick values -- read from the
 * data coordinates at the current frame edges -- update live, like a ruler.
 *
 * Ticks point inward; numeric labels for the major ticks sit just *outside*
 * the frame, in the reserved margin (bottom & left edges by default, falling
 * back to top & right). Major ticks land on the same "nice" values as the
 * axes; minor (sub-)ticks subdivide each major interval, the count chosen from
 * the leading digit of the major step so they always fall on round values: a
 * step of 1 splits into 5 (minors every 0.2), 2 into 4 (every 0.5), 5 into 5
 * (every 1). Minor ticks are half-length and unlabeled. */

/* Minor-tick subdivisions per major interval, from the step's leading digit.
 * Declared in render.h so the policy is unit-testable headless. */
int frame_minor_divs(double step) {
    if (step <= 0) return 5;
    double mag = pow(10.0, floor(log10(step)));
    double lead = step / mag;            /* ~1, 2 or 5 from nice_step */
    if (lead < 1.5) return 5;            /* 1 -> 0.2 minors */
    if (lead < 3.5) return 4;            /* 2 -> 0.5 minors */
    return 5;                            /* 5 -> 1   minors */
}

/* Draw the frame box, ticks and labels in screen space. The frame occupies the
 * fixed rectangle [rx, ry, rw, rh] (the reserved interior); `camera`/`ysc` map
 * data coordinates to that rectangle. Call after EndMode2D so the numbers stay
 * a crisp fixed size and the labels land in the margin outside the box. */
static void draw_frame(float rx, float ry, float rw, float rh,
                       Camera2D camera, double ysc, const GfxOptions* o) {
    Color col = to_raylib(o->frame_color);
    float L = rx, R = rx + rw, T = ry, B = ry + rh;
    /* 1.5x the 1px hairline default used by the axes, applied uniformly to the
     * frame box, its ticks and its labels. */
    const float lw = 1.5f;

    if (o->frame_edge[FR_BOTTOM]) DrawLineEx((Vector2){ L, B }, (Vector2){ R, B }, lw, col);
    if (o->frame_edge[FR_TOP])    DrawLineEx((Vector2){ L, T }, (Vector2){ R, T }, lw, col);
    if (o->frame_edge[FR_LEFT])   DrawLineEx((Vector2){ L, T }, (Vector2){ L, B }, lw, col);
    if (o->frame_edge[FR_RIGHT])  DrawLineEx((Vector2){ R, T }, (Vector2){ R, B }, lw, col);

    /* Data coordinates currently shown at the frame corners. wTL/wBR are in
     * draw space (y-down, negated render-y); undo that to get data-y. */
    Vector2 wTL = GetScreenToWorld2D((Vector2){ L, T }, camera);
    Vector2 wBR = GetScreenToWorld2D((Vector2){ R, B }, camera);
    double xL = wTL.x, xR = wBR.x;
    double dymax = (-wTL.y) / ysc, dymin = (-wBR.y) / ysc;
    if (!(xR > xL) || !(dymax > dymin) || !isfinite(xL) || !isfinite(dymax)) return;

    const float scale = 1.5f;
    const float cap = LABEL_FONT_CAP_HEIGHT * scale;
    const float gap = 5.0f;
    const float maj = 6.0f, minr = 3.0f; /* inward tick pixel lengths */
    char buf[64];

    /* Which edge carries labels: bottom/left preferred, else top/right. */
    int xlab = (o->frame_edge[FR_BOTTOM] && o->frame_ticks[FR_BOTTOM]) ? FR_BOTTOM
             : (o->frame_edge[FR_TOP] && o->frame_ticks[FR_TOP]) ? FR_TOP : -1;
    int ylab = (o->frame_edge[FR_LEFT] && o->frame_ticks[FR_LEFT]) ? FR_LEFT
             : (o->frame_edge[FR_RIGHT] && o->frame_ticks[FR_RIGHT]) ? FR_RIGHT : -1;

    /* X ticks along the bottom and/or top edges. */
    if (o->sf_x != SF_NONE) {
        double tw[128]; double tv[128];
        int nt = gen_log_ticks(xL, xR, o->sf_x, tw, tv, 128);
        for (int i = 0; i < nt; i++) {
            float sx = GetWorldToScreen2D((Vector2){ (float)tw[i], 0.0f }, camera).x;
            if (sx < L - 0.5f || sx > R + 0.5f) continue;
            if (o->frame_edge[FR_BOTTOM] && o->frame_ticks[FR_BOTTOM])
                DrawLineEx((Vector2){ sx, B }, (Vector2){ sx, B - maj }, lw, col);
            if (o->frame_edge[FR_TOP] && o->frame_ticks[FR_TOP])
                DrawLineEx((Vector2){ sx, T }, (Vector2){ sx, T + maj }, lw, col);
            if (xlab >= 0) {
                snprintf(buf, sizeof(buf), "%g", tv[i]);
                float fw = label_font_width(buf, scale);
                float baseline = (xlab == FR_BOTTOM) ? (B + gap + cap) : (T - gap);
                label_font_draw_ex(buf, sx - fw / 2.0f, baseline, scale, 0.0f, col, lw);
            }
        }
    } else {
        double xstep = nice_step(xR - xL, 8);
        int xsub = frame_minor_divs(xstep);
        double xm = xstep / xsub;
        if (xm > 0) {
            long i0 = (long)ceil(xL / xm - 1e-9), i1 = (long)floor(xR / xm + 1e-9);
            for (long i = i0; i <= i1; i++) {
                double tx = i * xm;
                bool major = (i % xsub == 0);
                float len = major ? maj : minr;
                float sx = GetWorldToScreen2D((Vector2){ (float)tx, 0.0f }, camera).x;
                if (sx < L - 0.5f || sx > R + 0.5f) continue;
                if (o->frame_edge[FR_BOTTOM] && o->frame_ticks[FR_BOTTOM])
                    DrawLineEx((Vector2){ sx, B }, (Vector2){ sx, B - len }, lw, col);
                if (o->frame_edge[FR_TOP] && o->frame_ticks[FR_TOP])
                    DrawLineEx((Vector2){ sx, T }, (Vector2){ sx, T + len }, lw, col);
                if (major && xlab >= 0) {
                    snprintf(buf, sizeof(buf), "%g", fabs(tx) < 1e-9 ? 0.0 : tx);
                    float fw = label_font_width(buf, scale);
                    float baseline = (xlab == FR_BOTTOM) ? (B + gap + cap) : (T - gap);
                    label_font_draw_ex(buf, sx - fw / 2.0f, baseline, scale, 0.0f, col, lw);
                }
            }
        }
    }

    /* Y ticks along the left and/or right edges. */
    if (o->sf_y != SF_NONE) {
        double tw[128]; double tv[128];
        int nt = gen_log_ticks(dymin, dymax, o->sf_y, tw, tv, 128);
        for (int i = 0; i < nt; i++) {
            float sy = GetWorldToScreen2D((Vector2){ 0.0f, (float)(-tw[i] * ysc) }, camera).y;
            if (sy < T - 0.5f || sy > B + 0.5f) continue;
            if (o->frame_edge[FR_LEFT] && o->frame_ticks[FR_LEFT])
                DrawLineEx((Vector2){ L, sy }, (Vector2){ L + maj, sy }, lw, col);
            if (o->frame_edge[FR_RIGHT] && o->frame_ticks[FR_RIGHT])
                DrawLineEx((Vector2){ R, sy }, (Vector2){ R - maj, sy }, lw, col);
            if (ylab >= 0) {
                snprintf(buf, sizeof(buf), "%g", tv[i]);
                float fw = label_font_width(buf, scale);
                float ftx = (ylab == FR_LEFT) ? (L - gap - fw) : (R + gap);
                label_font_draw_ex(buf, ftx, sy + cap / 2.0f, scale, 0.0f, col, lw);
            }
        }
    } else {
        double ystep = nice_step(dymax - dymin, 6);
        int ysub = frame_minor_divs(ystep);
        double ym = ystep / ysub;
        if (ym > 0) {
            long i0 = (long)ceil(dymin / ym - 1e-9), i1 = (long)floor(dymax / ym + 1e-9);
            for (long i = i0; i <= i1; i++) {
                double ty = i * ym;
                bool major = (i % ysub == 0);
                float len = major ? maj : minr;
                float sy = GetWorldToScreen2D((Vector2){ 0.0f, (float)(-ty * ysc) }, camera).y;
                if (sy < T - 0.5f || sy > B + 0.5f) continue;
                if (o->frame_edge[FR_LEFT] && o->frame_ticks[FR_LEFT])
                    DrawLineEx((Vector2){ L, sy }, (Vector2){ L + len, sy }, lw, col);
                if (o->frame_edge[FR_RIGHT] && o->frame_ticks[FR_RIGHT])
                    DrawLineEx((Vector2){ R, sy }, (Vector2){ R - len, sy }, lw, col);
                if (major && ylab >= 0) {
                    snprintf(buf, sizeof(buf), "%g", fabs(ty) < 1e-9 ? 0.0 : ty);
                    float fw = label_font_width(buf, scale);
                    float ftx = (ylab == FR_LEFT) ? (L - gap - fw) : (R + gap);
                    label_font_draw_ex(buf, ftx, sy + cap / 2.0f, scale, 0.0f, col, lw);
                }
            }
        }
    }
}

/* Frame-mode equivalent of AxesLabel: xlabel centered below the frame's
 * bottom edge, ylabel beside the left edge -- rotated 90 deg unless
 * RotateLabel -> False. Call alongside draw_frame, in screen space. */
static void draw_frame_label(float rx, float ry, float rw, float rh, const GfxOptions* o) {
    if (!o->frame_label || o->frame_label->type != EXPR_FUNCTION || o->frame_label->data.function.arg_count != 2) return;
    const Expr* xl = o->frame_label->data.function.args[0];
    const Expr* yl = o->frame_label->data.function.args[1];

    char* ox = NULL;
    const char* xlabel = (xl->type == EXPR_STRING) ? xl->data.string : (ox = expr_to_string((Expr*)xl));
    if (xlabel) {
        float w = label_font_width(xlabel, 1.8f);
        label_font_draw(xlabel, rx + rw / 2.0f - w / 2.0f, ry + rh + 40.0f, 1.8f, 0.0f, BLACK);
    }
    free(ox);

    char* oy = NULL;
    const char* ylabel = (yl->type == EXPR_STRING) ? yl->data.string : (oy = expr_to_string((Expr*)yl));
    if (ylabel) {
        if (o->rotate_label) {
            label_font_draw(ylabel, rx - 32.0f, ry + rh / 2.0f, 1.8f, 90.0f, BLACK);
        } else {
            float w = label_font_width(ylabel, 1.8f);
            label_font_draw(ylabel, rx - 16.0f - w, ry + rh / 2.0f, 1.8f, 0.0f, BLACK);
        }
    }
    free(oy);
}

static void draw_extra_labels(const GfxOptions* opts, int win_w, int win_h) {
    if (opts->plot_label) {
        char* owned = NULL;
        const char* label = NULL;
        if (opts->plot_label->type == EXPR_STRING) label = opts->plot_label->data.string;
        else { owned = expr_to_string((Expr*)opts->plot_label); label = owned; }
        if (label) {
            float w = label_font_width(label, 2.0f);
            label_font_draw(label, win_w / 2.0f - w / 2.0f, 28.0f, 2.0f, 0.0f, BLACK);
        }
        free(owned);
    }
    if (opts->axes_label && opts->axes_label->type == EXPR_FUNCTION && opts->axes_label->data.function.arg_count == 2) {
        const Expr* xl = opts->axes_label->data.function.args[0];
        const Expr* yl = opts->axes_label->data.function.args[1];

        char* ox = NULL;
        const char* xlabel = (xl->type == EXPR_STRING) ? xl->data.string : (ox = expr_to_string((Expr*)xl));
        if (xlabel) {
            float w = label_font_width(xlabel, 1.8f);
            label_font_draw(xlabel, win_w / 2.0f - w / 2.0f, win_h - 36.0f, 1.8f, 0.0f, BLACK);
        }
        free(ox);

        char* oy = NULL;
        const char* ylabel = (yl->type == EXPR_STRING) ? yl->data.string : (oy = expr_to_string((Expr*)yl));
        if (ylabel) label_font_draw(ylabel, 18.0f, (float)win_h / 2.0f, 1.8f, 90.0f, BLACK);
        free(oy);
    }
}

/* ---------------- Toolbar (Plotly-style modebar) ----------------
 *
 * A row of icon buttons in the top-right corner whose actions mirror
 * Plotly's 2D modebar. Everything here is screen-space UI chrome drawn
 * after EndMode2D; the icons are hand-drawn vector glyphs (no image
 * assets) drawn directly with line/triangle primitives, independent of
 * whatever text font is in use elsewhere.
 *
 * Plotly's Box-Select / Lasso-Select are intentionally omitted: Mathilda
 * renders continuous primitives, not a discrete dataset, so there is
 * nothing to "select". */

typedef enum { TOOL_PAN = 0, TOOL_ZOOM = 1 } ToolMode;

typedef enum {
    TB_SAVE = 0, TB_ZOOMBOX, TB_PAN, TB_ZOOMIN, TB_ZOOMOUT,
    TB_AUTOSCALE, TB_ANNOTATE, TB_RESET, TB_CLOSE, TB_COUNT
} ToolButton;

#define TB_BTN    30.0f   /* button edge (px)            */
#define TB_GAP     4.0f   /* gap between buttons (px)    */
#define TB_MARGIN 10.0f   /* inset from window top/right */

/* Screen rect of button i, laid left-to-right ending TB_MARGIN from the
 * window's right edge. */
static Rectangle tb_rect(int i, int win_w) {
    float total = TB_COUNT * TB_BTN + (TB_COUNT - 1) * TB_GAP;
    float x0 = (float)win_w - TB_MARGIN - total;
    return (Rectangle){ x0 + i * (TB_BTN + TB_GAP), TB_MARGIN, TB_BTN, TB_BTN };
}

static int tb_hit(Vector2 m, int win_w) {
    for (int i = 0; i < TB_COUNT; i++)
        if (CheckCollisionPointRec(m, tb_rect(i, win_w))) return i;
    return -1;
}

static const char* tb_tip(int k) {
    switch (k) {
        case TB_SAVE:      return "Download plot as PNG";
        case TB_ZOOMBOX:   return "Zoom (drag a box)";
        case TB_PAN:       return "Pan (drag to move)";
        case TB_ZOOMIN:    return "Zoom in";
        case TB_ZOOMOUT:   return "Zoom out";
        case TB_AUTOSCALE: return "Autoscale to fit";
        case TB_ANNOTATE:  return "Toggle roots/extrema/inflection markers";
        case TB_RESET:     return "Reset axes";
        case TB_CLOSE:     return "Close window";
        default:           return "";
    }
}

/* Keep the camera's zoom within the same bounds the scroll-wheel uses. */
static void clamp_zoom(Camera2D* c, float base) {
    if (c->zoom < base * 0.05f) c->zoom = base * 0.05f;
    if (c->zoom > base * 50.0f) c->zoom = base * 50.0f;
}

/* --- glyph drawing helpers --------------------------------------------- *
 * Raylib's DrawLineEx draws a bare quad with butt caps, so polylines show
 * notches where segments meet and bare ends look chopped. These helpers
 * give every glyph rounded caps (a disc at each endpoint closes the joints)
 * and solid arrowheads, for a clean modebar-style finish. */

#define TB_LW 2.2f   /* shared stroke width for all glyphs */

/* A line segment with rounded end-caps. */
static void stroke(Vector2 a, Vector2 b, Color c) {
    DrawLineEx(a, b, TB_LW, c);
    DrawCircleV(a, TB_LW * 0.5f, c);
    DrawCircleV(b, TB_LW * 0.5f, c);
}

/* A filled triangle, winding-agnostic (raylib back-face culls one order, so
 * drawing both guarantees it shows regardless of vertex orientation). */
static void tri(Vector2 a, Vector2 b, Vector2 c, Color col) {
    DrawTriangle(a, b, c, col);
    DrawTriangle(a, c, b, col);
}

/* A solid arrowhead whose point sits at `tip`, opening back along unit
 * direction `dir` (pointing toward the tip): `len` deep, `half` to a side. */
static void arrowhead(Vector2 tip, Vector2 dir, float len, float half, Color c) {
    Vector2 back = { tip.x - dir.x * len, tip.y - dir.y * len };
    Vector2 perp = { -dir.y, dir.x };
    Vector2 l = { back.x + perp.x * half, back.y + perp.y * half };
    Vector2 r = { back.x - perp.x * half, back.y - perp.y * half };
    tri(tip, l, r, c);
}

/* --- icon glyphs: each fills the inset content box `b` with colour `c` --- */

static void icon_save(Rectangle b, Color c) {            /* camera */
    DrawRectangleRoundedLinesEx((Rectangle){ b.x, b.y + b.height * 0.30f, b.width, b.height * 0.52f },
                                0.25f, 8, TB_LW, c);
    DrawRectangleRoundedLinesEx((Rectangle){ b.x + b.width * 0.32f, b.y + b.height * 0.12f,
                                             b.width * 0.30f, b.height * 0.20f }, 0.4f, 6, TB_LW, c);
    float lr = b.width * 0.16f;
    DrawRing((Vector2){ b.x + b.width * 0.5f, b.y + b.height * 0.56f },
             lr - TB_LW * 0.5f, lr + TB_LW * 0.5f, 0.0f, 360.0f, 32, c);
}

static void icon_magnifier(Rectangle b, Color c, int sign) { /* glass; sign: 0 plain, + in, - out */
    Vector2 ctr = { b.x + b.width * 0.40f, b.y + b.height * 0.40f };
    float r = b.width * 0.30f;
    /* a filled annulus, half the stroke width to a side -- same visual
     * weight as the strokes used by every other glyph */
    DrawRing(ctr, r - TB_LW * 0.5f, r + TB_LW * 0.5f, 0.0f, 360.0f, 48, c);
    stroke((Vector2){ ctr.x + r * 0.72f, ctr.y + r * 0.72f },
           (Vector2){ b.x + b.width * 0.96f, b.y + b.height * 0.96f }, c);
    if (sign != 0) {
        float s = r * 0.5f;
        stroke((Vector2){ ctr.x - s, ctr.y }, (Vector2){ ctr.x + s, ctr.y }, c);
        if (sign > 0) stroke((Vector2){ ctr.x, ctr.y - s }, (Vector2){ ctr.x, ctr.y + s }, c);
    }
}

static void icon_move(Rectangle b, Color c) {            /* four-way arrows */
    float cx = b.x + b.width * 0.5f, cy = b.y + b.height * 0.5f;
    float L = b.width * 0.48f;
    float hl = b.width * 0.22f, hw = b.width * 0.15f;   /* head length / half-width */
    /* shafts stop just short of each tip so the solid heads cap them */
    float s = L - hl * 0.5f;
    stroke((Vector2){ cx - s, cy }, (Vector2){ cx + s, cy }, c);
    stroke((Vector2){ cx, cy - s }, (Vector2){ cx, cy + s }, c);
    arrowhead((Vector2){ cx - L, cy }, (Vector2){ -1, 0 }, hl, hw, c);
    arrowhead((Vector2){ cx + L, cy }, (Vector2){ +1, 0 }, hl, hw, c);
    arrowhead((Vector2){ cx, cy - L }, (Vector2){ 0, -1 }, hl, hw, c);
    arrowhead((Vector2){ cx, cy + L }, (Vector2){ 0, +1 }, hl, hw, c);
}

static void icon_expand(Rectangle b, Color c) {          /* outward diagonal arrows */
    float cx = b.x + b.width * 0.5f, cy = b.y + b.height * 0.5f;
    float hl = b.width * 0.24f, hw = b.width * 0.15f;
    Vector2 corner[4] = {
        { b.x,           b.y           },
        { b.x + b.width, b.y           },
        { b.x,           b.y + b.height },
        { b.x + b.width, b.y + b.height },
    };
    for (int i = 0; i < 4; i++) {
        Vector2 e = corner[i];
        Vector2 d = { e.x - cx, e.y - cy };
        float len = sqrtf(d.x * d.x + d.y * d.y);
        if (len > 0) { d.x /= len; d.y /= len; }
        stroke((Vector2){ cx, cy },
               (Vector2){ e.x - d.x * hl * 0.5f, e.y - d.y * hl * 0.5f }, c);
        arrowhead(e, d, hl, hw, c);
    }
}

static void icon_home(Rectangle b, Color c) {            /* house */
    float cx = b.x + b.width * 0.5f;
    float roofY = b.y + b.height * 0.12f, eaveY = b.y + b.height * 0.45f, baseY = b.y + b.height * 0.88f;
    float lx = b.x + b.width * 0.16f, rx = b.x + b.width * 0.84f;
    stroke((Vector2){ lx, eaveY }, (Vector2){ cx, roofY }, c);
    stroke((Vector2){ cx, roofY }, (Vector2){ rx, eaveY }, c);
    float wlx = b.x + b.width * 0.26f, wrx = b.x + b.width * 0.74f;
    stroke((Vector2){ wlx, eaveY }, (Vector2){ wlx, baseY }, c);
    stroke((Vector2){ wrx, eaveY }, (Vector2){ wrx, baseY }, c);
    stroke((Vector2){ wlx, baseY }, (Vector2){ wrx, baseY }, c);
    float dlx = b.x + b.width * 0.44f, drx = b.x + b.width * 0.56f, dY = b.y + b.height * 0.62f;
    stroke((Vector2){ dlx, baseY }, (Vector2){ dlx, dY }, c);
    stroke((Vector2){ drx, baseY }, (Vector2){ drx, dY }, c);
    stroke((Vector2){ dlx, dY }, (Vector2){ drx, dY }, c);
}

static void icon_target(Rectangle b, Color c) {          /* ring + dot: "mark points" */
    Vector2 ctr = { b.x + b.width * 0.5f, b.y + b.height * 0.5f };
    float r = b.width * 0.36f;
    DrawRing(ctr, r - TB_LW * 0.5f, r + TB_LW * 0.5f, 0.0f, 360.0f, 32, c);
    DrawCircleV(ctr, b.width * 0.10f, c);
    float t = r * 1.35f;
    stroke((Vector2){ ctr.x - t, ctr.y }, (Vector2){ ctr.x - r * 1.05f, ctr.y }, c);
    stroke((Vector2){ ctr.x + r * 1.05f, ctr.y }, (Vector2){ ctr.x + t, ctr.y }, c);
    stroke((Vector2){ ctr.x, ctr.y - t }, (Vector2){ ctr.x, ctr.y - r * 1.05f }, c);
    stroke((Vector2){ ctr.x, ctr.y + r * 1.05f }, (Vector2){ ctr.x, ctr.y + t }, c);
}

static void icon_close(Rectangle b, Color c) {           /* an X */
    float m = b.width * 0.18f;
    stroke((Vector2){ b.x + m, b.y + m },
           (Vector2){ b.x + b.width - m, b.y + b.height - m }, c);
    stroke((Vector2){ b.x + b.width - m, b.y + m },
           (Vector2){ b.x + m, b.y + b.height - m }, c);
}

/* Draw the whole toolbar. `tool` highlights the active mode button;
 * `hover` (a button index or -1) gets a hover background + tooltip;
 * `annotate` highlights the roots/extrema/inflection toggle when on. */
static void draw_toolbar(int win_w, int tool, int hover, bool annotate) {
    float total = TB_COUNT * TB_BTN + (TB_COUNT - 1) * TB_GAP;
    Rectangle panel = { (float)win_w - TB_MARGIN - total - 5.0f, TB_MARGIN - 5.0f,
                        total + 10.0f, TB_BTN + 10.0f };
    DrawRectangleRounded(panel, 0.3f, 6, (Color){ 248, 248, 248, 225 });

    /* All glyphs share one gray; the active mode is shown by the button's
     * background tint, not by recolouring its icon. */
    const Color icol = { 90, 90, 90, 255 };
    for (int i = 0; i < TB_COUNT; i++) {
        Rectangle r = tb_rect(i, win_w);
        bool active = (i == TB_PAN && tool == TOOL_PAN) || (i == TB_ZOOMBOX && tool == TOOL_ZOOM)
                    || (i == TB_ANNOTATE && annotate);
        /* Close gets a red hover tint to flag its destructive action; every
         * other button shares the neutral blue-gray highlight. */
        if (i == hover) {
            Color hb = (i == TB_CLOSE) ? (Color){ 240, 205, 205, 255 } : (Color){ 220, 227, 236, 255 };
            DrawRectangleRounded(r, 0.3f, 6, hb);
        }
        else if (active)     DrawRectangleRounded(r, 0.3f, 6, (Color){ 205, 222, 245, 255 });
        Rectangle ic = { r.x + 6, r.y + 6, r.width - 12, r.height - 12 };
        switch (i) {
            case TB_SAVE:      icon_save(ic, icol);          break;
            case TB_ZOOMBOX:   icon_magnifier(ic, icol, 0);  break;
            case TB_PAN:       icon_move(ic, icol);          break;
            case TB_ZOOMIN:    icon_magnifier(ic, icol, +1); break;
            case TB_ZOOMOUT:   icon_magnifier(ic, icol, -1); break;
            case TB_AUTOSCALE: icon_expand(ic, icol);        break;
            case TB_ANNOTATE:  icon_target(ic, icol);        break;
            case TB_RESET:     icon_home(ic, icol);          break;
            case TB_CLOSE:     icon_close(ic, (i == hover) ? (Color){ 190, 60, 60, 255 } : icol); break;
            default: break;
        }
    }

    if (hover >= 0) {
        const char* t = tb_tip(hover);
        int tw = label_font_measure_px(t, 12);
        Rectangle r = tb_rect(hover, win_w);
        float tx = r.x + r.width * 0.5f - tw * 0.5f;
        if (tx + tw + 6 > win_w) tx = (float)win_w - tw - 6;
        if (tx < 4) tx = 4;
        float ty = r.y + r.height + 7;
        DrawRectangle((int)tx - 5, (int)ty - 3, tw + 10, 19, (Color){ 40, 40, 40, 235 });
        label_font_draw_px(t, (int)tx, (int)ty, 12, RAYWHITE);
    }
}

/* Finds the $PlotLegendData[{color,label}, ...] metadata arg on
 * graphics_expr's option list, if present (built by plot.c's
 * build_legend_meta when PlotLegends was given). Borrowed; NULL if absent. */
static const Expr* find_legend_data(const Expr* graphics_expr) {
    size_t argc = graphics_expr->data.function.arg_count;
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = graphics_expr->data.function.args[i];
        if (a && a->type == EXPR_FUNCTION && a->data.function.head
            && a->data.function.head->type == EXPR_SYMBOL
            && a->data.function.head->data.symbol.name == SYM_PlotLegendData) return a;
    }
    return NULL;
}

/* Finds $BarChartLabels[{x1,label1},...] in the Graphics option list.
 * Returns the node (borrowed) or NULL if absent. */
static const Expr* find_bar_labels(const Expr* graphics_expr) {
    size_t argc = graphics_expr->data.function.arg_count;
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = graphics_expr->data.function.args[i];
        if (a && a->type == EXPR_FUNCTION && a->data.function.head
            && a->data.function.head->type == EXPR_SYMBOL
            && a->data.function.head->data.symbol.name == SYM_BarChartLabels)
            return a;
    }
    return NULL;
}

/* Finds $StreamColorBar[spd_min, spd_max] in the Graphics option list.
 * Returns the node (borrowed) or NULL if absent. */
const Expr* find_color_bar(const Expr* graphics_expr) {
    size_t argc = graphics_expr->data.function.arg_count;
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = graphics_expr->data.function.args[i];
        if (a && a->type == EXPR_FUNCTION && a->data.function.head
            && a->data.function.head->type == EXPR_SYMBOL
            && a->data.function.head->data.symbol.name == SYM_StreamColorBar
            && a->data.function.arg_count >= 2)
            return a;
    }
    return NULL;
}

/* Screen-space category labels for BarChart/Histogram — drawn after EndMode2D
 * so they are crisp (pixel-fixed size) and sit clearly below the axis ticks.
 * Each element of bar_labels is {world_x, label_string_or_expr}.
 *
 * Placement: project world y=0 (bar baseline) to screen.  The axis tick
 * numbers sit ~(gap + tick_cap) pixels below that; the category labels sit
 * a further (label_gap + label_cap) pixels below the tick numbers. */
static void draw_bar_chart_labels(const Expr* bar_labels, Camera2D camera) {
    if (!bar_labels) return;
    size_t n = bar_labels->data.function.arg_count;

    /* tick row: scale=1.5, cap=10.5 px, gap=5 px → tick row bottom ≈ +15 px */
    const float tick_scale = 1.5f;
    const float tick_cap   = LABEL_FONT_CAP_HEIGHT * tick_scale; /* ~10.5 px */
    const float tick_gap   = 5.0f;

    /* category label row: scale=2.0, cap=14 px */
    const float scale  = 2.0f;
    const float cap    = LABEL_FONT_CAP_HEIGHT * scale; /* 14 px */
    const float label_gap = 6.0f;

    /* Screen y of the x-axis (world y=0, render y=0). */
    Vector2 axis_screen = GetWorldToScreen2D((Vector2){ 0.0f, 0.0f }, camera);
    /* Baseline of the tick-number row, then the category-label baseline. */
    float tick_baseline = axis_screen.y + tick_gap + tick_cap;
    float label_y = tick_baseline + label_gap + cap;

    Color col = (Color){ 30, 30, 30, 255 };
    for (size_t i = 0; i < n; i++) {
        const Expr* pair = bar_labels->data.function.args[i];
        if (!pair || pair->type != EXPR_FUNCTION || pair->data.function.arg_count < 2) continue;
        double wx;
        if (!expr_to_d(pair->data.function.args[0], &wx)) continue;
        const Expr* lbl = pair->data.function.args[1];
        char* owned = NULL;
        const char* text;
        if (lbl->type == EXPR_STRING) {
            text = lbl->data.string;
        } else {
            owned = expr_to_string((Expr*)lbl);
            text = owned ? owned : "?";
        }
        Vector2 sp = GetWorldToScreen2D((Vector2){ (float)wx, 0.0f }, camera);
        float w = label_font_width(text, scale);
        label_font_draw_ex(text, sp.x - w / 2.0f, label_y, scale, 0.0f, col, 1.5f);
        if (owned) free(owned);
    }
}

/* Screen-space vertical color scale bar.
 * bar_x/y: top-left of the strip; bar_w/bar_h: dimensions in pixels.
 * cfn: the ColorFunction option Expr (string name, pure function, or NULL/
 * Automatic meaning the default ramp, Viridis). Labels are drawn to the right. */
void draw_color_bar(float bar_x, float bar_y, float bar_w, float bar_h,
                    double spd_min, double spd_max, const Expr* cfn) {
    int bands = (int)bar_h;
    if (bands < 1) bands = 1;

    /* Determine whether cfn is a usable string name or a callable Expr. */
    const char* cfn_name = NULL;
    bool cfn_is_callable = false;
    if (cfn && cfn->type == EXPR_STRING) {
        cfn_name = cfn->data.string;
    } else if (cfn && cfn->type == EXPR_FUNCTION) {
        /* Pure function or other callable — evaluated per band below. */
        cfn_is_callable = true;
    }

    /* Gradient strip — top = spd_max (t=1), bottom = spd_min (t=0). */
    for (int i = 0; i < bands; i++) {
        double t = 1.0 - (double)i / (double)(bands > 1 ? bands - 1 : 1);
        double rv, gv, bv;
        bool colored = false;

        if (cfn_name && resolve_ramp_to_rgb(cfn_name, t, &rv, &gv, &bv)) {
            colored = true;
        } else if (cfn_is_callable) {
            /* Evaluate cfn[t] and resolve the resulting color expression. */
            Expr* targ[1] = { expr_new_real(t) };
            Expr* call = expr_new_function(expr_copy((Expr*)cfn), targ, 1);
            Expr* result = eval_and_free(call);
            RGBA8 col;
            if (result && resolve_color(result, &col)) {
                rv = col.r / 255.0;
                gv = col.g / 255.0;
                bv = col.b / 255.0;
                colored = true;
            }
            expr_free(result);
        }
        if (!colored) default_ramp_rgb(t, &rv, &gv, &bv);

        Color c = { (unsigned char)(rv * 255.0 + 0.5),
                    (unsigned char)(gv * 255.0 + 0.5),
                    (unsigned char)(bv * 255.0 + 0.5), 255 };
        DrawRectangle((int)bar_x, (int)(bar_y + (float)i), (int)bar_w, 1, c);
    }
    DrawRectangleLinesEx((Rectangle){ bar_x, bar_y, bar_w, bar_h }, 1.0f,
                         (Color){ 80, 80, 80, 255 });

    /* 9 tick marks with numeric labels. */
    const int nticks = 9;
    const float scale = 1.2f;
    float text_x = bar_x + bar_w + 5.0f;
    for (int k = 0; k < nticks; k++) {
        double frac = (double)k / (double)(nticks - 1);
        double spd  = spd_min + frac * (spd_max - spd_min);
        float  ty   = bar_y + (float)(bar_h * (1.0 - frac));

        /* Tick line */
        DrawLine((int)(bar_x + bar_w), (int)ty,
                 (int)(bar_x + bar_w + 4), (int)ty,
                 (Color){ 80, 80, 80, 255 });

        /* Label: integer when round, else 1 decimal */
        char buf[32];
        double rounded = (double)(int)(spd + 0.5);
        if (spd >= 0.0 && spd - rounded < 0.05 && rounded - spd < 0.05)
            snprintf(buf, sizeof(buf), "%d", (int)rounded);
        else
            snprintf(buf, sizeof(buf), "%.1f", spd);

        label_font_draw(buf, text_x, ty + 3.0f, scale, 0.0f,
                          (Color){ 60, 60, 60, 255 });
    }
}

/* Screen-space legend box: one swatch+label row per curve. Anchored
 * top-right, like the toolbar, but below it (the toolbar already owns
 * that corner) so the two never collide. */
static void draw_legend(const Expr* legend_data, int win_w) {
    size_t n = legend_data->data.function.arg_count;
    if (n == 0) return;

    const float row_h = 22.0f, swatch_w = 22.0f, pad = 8.0f, scale = 1.5f;
    const float top = TB_MARGIN + TB_BTN + 10.0f;

    float max_label_w = 0.0f;
    for (size_t i = 0; i < n; i++) {
        const Expr* entry = legend_data->data.function.args[i];
        if (entry->type != EXPR_FUNCTION || entry->data.function.arg_count != 2) continue;
        const Expr* label = entry->data.function.args[1];
        if (label->type != EXPR_STRING) continue;
        float w = label_font_width(label->data.string, scale);
        if (w > max_label_w) max_label_w = w;
    }
    float box_w = swatch_w + pad * 3 + max_label_w;
    float box_h = pad * 2 + n * row_h;
    float box_x = (float)win_w - TB_MARGIN - box_w;
    float box_y = top;

    DrawRectangleRec((Rectangle){ box_x, box_y, box_w, box_h }, (Color){ 255, 255, 255, 230 });
    DrawRectangleLinesEx((Rectangle){ box_x, box_y, box_w, box_h }, 1.0f, (Color){ 150, 150, 150, 255 });

    for (size_t i = 0; i < n; i++) {
        const Expr* entry = legend_data->data.function.args[i];
        if (entry->type != EXPR_FUNCTION || entry->data.function.arg_count != 2) continue;
        RGBA8 c = { 0, 0, 0, 255 };
        resolve_color(entry->data.function.args[0], &c);

        float ry = box_y + pad + (float)i * row_h;
        DrawRectangleRec((Rectangle){ box_x + pad, ry + 3.0f, swatch_w, row_h - 8.0f }, to_raylib(c));

        const Expr* label = entry->data.function.args[1];
        if (label->type == EXPR_STRING) {
            label_font_draw(label->data.string, box_x + pad * 2 + swatch_w, ry + row_h - 6.0f,
                               scale, 0.0f, BLACK);
        }
    }
}

/* ---------------- Frame/Axes margin policy ---------------- *
 *
 * mL/mR depend only on window width, mT/mB only on window height, so the
 * two axes are computed independently -- shared by the up-front window
 * sizing below (which needs mT/mB to size the window so the DATA REGION,
 * not just the outer window, hits the target AspectRatio) and the actual
 * region layout right after InitWindow. One definition keeps the two from
 * drifting apart. */
void gfx_horizontal_margins(float width, bool frame, bool axes,
                            bool frame_label, float* mL, float* mR) {
    if (frame) {
        float labelL = frame_label ? 26.0f : 0.0f;
        *mL = width * 0.05f; if (*mL < 50.0f + labelL) *mL = 50.0f + labelL;
        *mR = width * 0.05f; if (*mR < 20.0f) *mR = 20.0f;
    } else if (axes) {
        *mL = width * 0.06f; if (*mL < 52.0f) *mL = 52.0f;
        *mR = width * 0.03f; if (*mR < 22.0f) *mR = 22.0f;
    } else {
        *mL = 0.0f; *mR = 0.0f;
    }
}

void gfx_vertical_margins(float height, bool frame, bool axes,
                          bool frame_label, float* mT, float* mB) {
    if (frame) {
        float labelB = frame_label ? 26.0f : 0.0f;
        float mT_floor = TB_MARGIN + TB_BTN + 8.0f;
        *mT = height * 0.05f; if (*mT < mT_floor) *mT = mT_floor;
        *mB = height * 0.05f; if (*mB < 48.0f + labelB) *mB = 48.0f + labelB;
    } else if (axes) {
        *mT = height * 0.05f; if (*mT < 34.0f) *mT = 34.0f;
        *mB = height * 0.07f; if (*mB < 52.0f) *mB = 52.0f;
    } else {
        *mT = 0.0f; *mB = 0.0f;
    }
}

/* gfx_window_height() sizes the OUTER window to the target AspectRatio, but
 * the frame/axes margins above are fixed pixel amounts (partly floored),
 * not proportional to the window -- so the margin-reduced DATA REGION ends
 * up at a different aspect ratio than the window, and AspectRatio-driven
 * plots (ArrayPlot's rows/cols default, DensityPlot's 1, ...) letterbox
 * inside their own frame instead of filling it edge-to-edge. This solves
 * for the height whose REGION (not window) hits the target ratio: reg_w
 * depends only on width (known already), so reg_h = a * reg_w is the fixed
 * point of `h = a*reg_w + mT(h) + mB(h)`, a contraction (mT/mB are each
 * either a height-independent floor or <= 7% of h) that a handful of
 * iterations converges to float precision. Skipped in the same cases
 * gfx_window_height itself skips (ImageSize pinned, AspectRatio -> Full),
 * and whenever there isn't room for both margins to fit. */
long gfx_window_height_fit_region(long width, long height, double aspect_ratio,
                                  bool aspect_full, bool height_pinned,
                                  double data_w, double data_h,
                                  bool frame, bool axes, bool frame_label) {
    if (height_pinned || aspect_full) return height;
    double a = aspect_ratio > 0 ? aspect_ratio : (data_h / data_w);
    if (!isfinite(a) || a <= 0) return height;
    if (!frame && !axes) return height;   /* nothing to correct for */

    float mL, mR;
    gfx_horizontal_margins((float)width, frame, axes, frame_label, &mL, &mR);
    float reg_w = (float)width - mL - mR;
    if (reg_w < 40.0f) return height;

    double h = (double)height;
    for (int iter = 0; iter < 8; iter++) {
        float mT, mB;
        gfx_vertical_margins((float)h, frame, axes, frame_label, &mT, &mB);
        if (mT + mB >= h - 40.0) return height;   /* margins would swallow the window */
        double h_next = a * (double)reg_w + mT + mB;
        if (h_next < 100.0) h_next = 100.0;
        if (h_next > 2000.0) h_next = 2000.0;
        h = h_next;
    }
    return (long)(h + 0.5);
}

/* Resolve the plot's world-coordinate range. When PlotRange pins both axes the
 * stored range is used verbatim; otherwise the data bounding box is taken and
 * grown by PlotRangePadding, with a spike-resistant y-band for runaway curves
 * (Tan near its asymptotes) and either axis overridden where PlotRange pinned
 * only that one. Shared by graphics_show, graphics_render_in_region and
 * graphics_raster_dims so the three never disagree on the extent. */
static void gfx_resolve_range(const Expr* prims, const GfxOptions* o,
                              PlotRange2D* range) {
    range->xmin = DBL_MAX; range->xmax = -DBL_MAX;
    range->ymin = DBL_MAX; range->ymax = -DBL_MAX;
    if (!o->x_auto && !o->y_auto) { *range = o->range; return; }

    compute_bbox(prims, range);
    if (range->xmin > range->xmax) { range->xmin = -1; range->xmax = 1; }
    if (range->ymin > range->ymax) { range->ymin = -1; range->ymax = 1; }
    /* Replace the raw y-extent with a spike-resistant band so a curve like
     * Tan[x] frames its visible body instead of collapsing to a flat line;
     * gated on prims_have_runaway so smooth steep curves keep their full
     * extent, and skipped under PlotRange -> All. */
    if (o->y_auto && o->clip_outliers && prims_have_runaway(prims)) {
        double* ys = NULL; size_t yn = 0, ycap = 0;
        gather_ys(prims, &ys, &yn, &ycap);
        if (yn > 0) {
            double lo, hi;
            plot_robust_yrange(ys, yn, &lo, &hi);
            if (lo <= hi) { range->ymin = lo; range->ymax = hi; }
        }
        free(ys);
    }
    double xpad = (range->xmax - range->xmin) * o->pad_x_frac;
    double ypad = (range->ymax - range->ymin) * o->pad_y_frac;
    if (xpad <= 0 && o->pad_x_frac > 0) xpad = 1.0;
    if (ypad <= 0 && o->pad_y_frac > 0) ypad = 1.0;
    range->xmin -= xpad; range->xmax += xpad;
    range->ymin -= ypad; range->ymax += ypad;
    if (!o->x_auto) { range->xmin = o->range.xmin; range->xmax = o->range.xmax; }
    if (!o->y_auto) { range->ymin = o->range.ymin; range->ymax = o->range.ymax; }
}

/* Pixel dimensions for a rasterised 2D Graphics[...] export, sized exactly the
 * way graphics_show sizes its on-screen window: the width from ImageSize
 * (default 800), then the height from AspectRatio via gfx_window_height and the
 * margin-aware gfx_window_height_fit_region. Without this the offscreen
 * RenderTexture kept a fixed 4:3 shape, so graphics_render_in_region
 * letterboxed every aspect-driven plot (ArrayPlot's rows/cols, DensityPlot's
 * 1, ContourPlot, ...) with wide left/right padding while the top and bottom
 * filled -- the reported "horizontal padding far too large" bug. Sizing the
 * canvas to the plot's own aspect makes the data region fill the frame in both
 * directions, exactly as the interactive window already does. */
void graphics_raster_dims(const Expr* g, int* out_w, int* out_h) {
    *out_w = 800; *out_h = 600;
    if (!g || g->type != EXPR_FUNCTION || g->data.function.arg_count < 1) return;

    GfxOptions opts;
    gfx_options_parse(g, &opts);
    const Expr* prims = g->data.function.args[0];

    PlotRange2D range;
    gfx_resolve_range(prims, &opts, &range);
    double data_w = range.xmax - range.xmin;
    double data_h = range.ymax - range.ymin;
    if (data_w <= 0) data_w = 1;
    if (data_h <= 0) data_h = 1;

    long h = gfx_window_height(opts.width, opts.height, opts.aspect_ratio,
                               opts.aspect_full, opts.height_pinned, data_w, data_h);
    h = gfx_window_height_fit_region(opts.width, h, opts.aspect_ratio,
                                     opts.aspect_full, opts.height_pinned,
                                     data_w, data_h, opts.frame, opts.axes,
                                     opts.frame_label != NULL);

    long w = opts.width;
    if (w < 16) w = 16;
    if (w > 8000) w = 8000;
    if (h < 16) h = 16;
    if (h > 8000) h = 8000;
    *out_w = (int)w; *out_h = (int)h;
}

/* ---------------- Main entry point ---------------- */

void graphics_show(const Expr* graphics_expr) {
    if (!graphics_expr || graphics_expr->type != EXPR_FUNCTION || graphics_expr->data.function.arg_count < 1) return;

    /* Escape hatch for headless test/CI runs: even when USE_GRAPHICS is
     * compiled in, a window must never pop up and block during automated
     * test execution. tests/test_graphics.c sets this before evaluating
     * anything. */
    const char* no_window = getenv("MATHILDA_NO_GRAPHICS_WINDOW");
    if (no_window && no_window[0] != '\0') {
        printf("Show: graphics window suppressed (MATHILDA_NO_GRAPHICS_WINDOW set).\n");
        return;
    }

    GfxOptions opts;
    gfx_options_parse(graphics_expr, &opts);
    const Expr* prims = graphics_expr->data.function.args[0];
    const Expr* legend_data = find_legend_data(graphics_expr);

    /* Live re-sampling: a Plot-produced Graphics carries its function so we
     * can re-sample at the current zoom (plot_resample), keeping curves like
     * Sin[1/x^2] smooth when magnified instead of exposing the home grid.
     * draw_prims is what the loop draws; it starts as the static `prims` and
     * is swapped for freshly sampled ones, which dyn_prims owns. */
    const Expr* draw_prims = prims;
    Expr* dyn_prims = NULL;
    bool resample_ok = true;          /* cleared if this isn't a Plot object */
    const Expr* color_bar_data = find_color_bar(graphics_expr);
    const Expr* bar_labels_data = find_bar_labels(graphics_expr);
    /* The x-span currently sampled (with margin) and the visible width at the
     * last re-sample -- the loop re-samples once the view leaves either. */
    double cov_lo = 0.0, cov_hi = 0.0, ref_vw = -1.0;

    PlotRange2D range;
    gfx_resolve_range(prims, &opts, &range);

    double data_w = range.xmax - range.xmin;
    double data_h = range.ymax - range.ymin;
    if (data_w <= 0) data_w = 1;
    if (data_h <= 0) data_h = 1;

    /* AspectRatio sets the *window's* height-to-width ratio, not merely the
     * internal y-scale: a wide-screen Plot (default 1/GoldenRatio) opens a
     * short, wide window with the curve filling it edge to edge, rather than
     * a fixed box with the curve letterboxed inside. See gfx_window_height. */
    opts.height = gfx_window_height(opts.width, opts.height, opts.aspect_ratio,
                                    opts.aspect_full, opts.height_pinned,
                                    data_w, data_h);
    /* Refine against the margin-reduced DATA REGION rather than the outer
     * window, so a Frame/Axes plot with an explicit AspectRatio (ArrayPlot's
     * rows/cols default, DensityPlot's 1, ...) fills its frame edge-to-edge
     * instead of letterboxing inside it. See gfx_window_height_fit_region. */
    opts.height = gfx_window_height_fit_region(opts.width, opts.height, opts.aspect_ratio,
                                               opts.aspect_full, opts.height_pinned,
                                               data_w, data_h,
                                               opts.frame, opts.axes, opts.frame_label != NULL);

    /* 4x MSAA smooths every vector stroke -- the plot curves, the axes, and
     * the hand-drawn toolbar glyphs all read as crisp anti-aliased lines
     * rather than the stair-stepped default. Must precede InitWindow. */
    SetTraceLogLevel(raylib_verbose_enabled() ? LOG_ALL : LOG_NONE); /* $RaylibVerbose */
    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow((int)opts.width, (int)opts.height, "Mathilda");
    SetTargetFPS(60);
    label_font_load();

    /* Plot region: the rectangle the data is fitted to and clipped against.
     * A frame reserves a margin (~5% of each window dimension) around the
     * region so the box, its outward tick labels and the bottom help line sit
     * outside the data; the bottom/left margins are floored a little larger so
     * multi-digit labels and the help text always fit. Plain Axes (no frame)
     * reserve a smaller margin for the same reason: an axis can land on the
     * data's edge (e.g. all-positive data puts the y-axis at the left edge),
     * and its tick labels — and any AxesLabel/PlotLabel — are drawn just
     * outside the data, so without a margin they fall off the window. With
     * neither Axes nor Frame there is nothing outside the data to protect, so
     * the data fills the whole window (unchanged behaviour). The data always
     * fits *inside* the region. */
    float reg_x = 0.0f, reg_y = 0.0f;
    float reg_w = (float)opts.width, reg_h = (float)opts.height;
    if (opts.frame || opts.axes) {
        bool has_label = opts.frame_label != NULL;
        float mL, mR, mT, mB;
        gfx_horizontal_margins((float)opts.width, opts.frame, opts.axes, has_label, &mL, &mR);
        gfx_vertical_margins((float)opts.height, opts.frame, opts.axes, has_label, &mT, &mB);
        /* Never let the margins swallow the whole window. */
        if (mL + mR < (float)opts.width  - 40.0f && mT + mB < (float)opts.height - 40.0f) {
            reg_x = mL; reg_y = mT;
            reg_w = (float)opts.width - mL - mR;
            reg_h = (float)opts.height - mT - mB;
        }
    }

    double aspect = opts.aspect_ratio > 0 ? opts.aspect_ratio : (data_h / data_w);
    double fit_by_width  = reg_w / data_w;
    double fit_by_height = reg_h / (data_w * aspect);
    float base_zoom = (float)(fit_by_width < fit_by_height ? fit_by_width : fit_by_height);
    if (base_zoom <= 0 || !isfinite(base_zoom)) base_zoom = 1.0f;

    /* Non-uniform vertical scale: stretch data-y into "render space" so the
     * x-range fills the width and the y-range fills its aspect-determined share
     * of the height independently. With AspectRatio Automatic this collapses to
     * 1 (true geometry); a forced AspectRatio (e.g. Plot's 1/GoldenRatio) makes
     * PlotRange -> {ymin,ymax} actually frame the requested band, which a single
     * uniform zoom cannot. The camera, mouse, and re-sampler all live in render
     * space; only primitive y-coords and y-tick labels convert. */
    double ysc = aspect * data_w / data_h;
    if (!isfinite(ysc) || ysc <= 0) ysc = 1.0;

    Camera2D camera = { 0 };
    /* Anchor the camera on the region centre (window centre when unframed) so
     * the data fills the region rather than the whole window. */
    camera.offset = (Vector2){ reg_x + reg_w / 2.0f, reg_y + reg_h / 2.0f };
    camera.target = (Vector2){ (float)((range.xmin + range.xmax) / 2.0), (float)(-(range.ymin + range.ymax) / 2.0 * ysc) };
    camera.rotation = 0.0f;
    camera.zoom = base_zoom;
    const Camera2D home = camera;

    DrawState init_state;
    init_state.color = to_raylib(opts.style_color);
    /* Default stroke renders 1.5 px wide at the home zoom (1.5x the former
     * 1-px hairline). Expressed in world units (= screen px / zoom) so the
     * line scales with zoom like point_size, rather than staying pinned to
     * a single pixel. base_zoom is guaranteed positive and finite above. */
    init_state.thickness = 1.5f / base_zoom;
    /* Default marker radius for bare Point[] (e.g. ListPlot's scatter), sized in
     * SCREEN px and converted to world units via base_zoom. Tying it to the
     * rendered region (not the raw data extent) is essential: with the old
     * fmax(data_w, data_h) basis, data with an extreme aspect ratio -- e.g. a
     * tall Prime[n] sequence (y up to ~1583, x only 250) -- blew the dot up to
     * ~6 px radius / ~12 px diameter, because the marker tracked data_h while
     * the y-axis was visually compressed by yscale. As a fraction of the
     * smaller region dimension the dot is now a stable on-screen size
     * regardless of the data's shape. Callers wanting bigger dots set PointSize.
     *
     * Adaptive shrink: a dense scatter merges into an ink blob, so also cap the
     * dot at a small fraction (0.12) of the mean inter-point pitch (~sqrt(area/N)
     * px for N points over the reg_w x reg_h px region). The radius is the
     * smaller of the default and that density limit, floored at a sub-pixel
     * minimum so a huge scatter never vanishes. This is the home-zoom size;
     * point_size is world units, so zooming in still enlarges dots. Honours all
     * three knobs: point count N, window size (region px), and pixel resolution
     * (px floor, converted back through base_zoom). */
    double region_px = fmin((double)reg_w, (double)reg_h);
    double r_px = 0.0067 * region_px;                   /* sparse-scatter default radius */
    size_t npts = count_points(prims);
    if (npts > 1) {
        double area_px = (double)reg_w * (double)reg_h; /* plot region area, px^2 */
        double dens_px = 0.12 * sqrt(area_px / (double)npts);
        if (dens_px < r_px) r_px = dens_px;             /* never exceed default */
    }
    if (r_px < 0.6) r_px = 0.6;                         /* never sub-pixel-invisible */
    init_state.point_size = (base_zoom > 0) ? (float)(r_px / base_zoom) : (float)r_px;
    init_state.text_scale = (float)(fmax(data_w, data_h) * 0.03 / LABEL_FONT_CAP_HEIGHT);
    init_state.yscale = (float)ysc;
    init_state.plot_w_px = reg_w;
    init_state.px = 1.0f / base_zoom;
    init_state.ndash = 0;
    /* Prolog/Epilog start from black at default sizes (Mathematica's
     * defaults), not from the plot's style. */
    DrawState extra_state = init_state;
    extra_state.color = BLACK;
    apply_plot_style(opts.plot_style, &init_state);

    int tool = TOOL_PAN;          /* active left-drag tool (toolbar-selected) */
    bool annotate = false;        /* roots/extrema/inflection toggle (toolbar) */
    bool selecting = false;       /* mid box-zoom drag */
    bool left_drag_canvas = false;/* current left drag began on the canvas, not the toolbar */
    Vector2 sel_start = { 0, 0 };
    bool shot = false;            /* this frame renders chrome-free for a capture */
    int toast = 0;                /* frames left to flash the "saved" confirmation */

    /* Seed the sampled span from the curve's actual x-extent. */
    {
        PlotRange2D dbb = { DBL_MAX, -DBL_MAX, DBL_MAX, -DBL_MAX };
        compute_bbox(prims, &dbb);
        if (dbb.xmin < dbb.xmax) { cov_lo = dbb.xmin; cov_hi = dbb.xmax; }
        else { cov_lo = range.xmin; cov_hi = range.xmax; }
    }

    while (!WindowShouldClose() && !mth_interrupt_pending()) {
        Vector2 mouse = GetMousePosition();
        int hover = tb_hit(mouse, (int)opts.width);

        /* Scroll zoom, except while pointing at the toolbar. Zoom *about the
         * cursor*: the world point under the mouse stays fixed, so scrolling
         * magnifies wherever the user points instead of always diving toward
         * the plot centre. This matters for any plot whose centre is the worst
         * place to land -- e.g. Plot[Sin[1/x^2], {x, -2 Pi, 2 Pi}], where the
         * centre is the x=0 essential singularity that no sampling can resolve;
         * cursor-anchored zoom lets the user reach the resolvable detail the
         * live re-sampler then refines. */
        float wheel = GetMouseWheelMove();
        if (wheel != 0.0f && hover < 0) {
            Vector2 before = GetScreenToWorld2D(mouse, camera);
            camera.zoom *= (wheel > 0) ? 1.1f : (1.0f / 1.1f);
            clamp_zoom(&camera, base_zoom);
            Vector2 after = GetScreenToWorld2D(mouse, camera);
            camera.target.x += before.x - after.x;
            camera.target.y += before.y - after.y;
        }

        /* Left-press: a toolbar button fires its action; otherwise the press
         * begins a canvas gesture (pan or box-zoom, per the active tool). */
        if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
            if (hover >= 0) {
                left_drag_canvas = false;
                switch (hover) {
                    case TB_SAVE:      shot = true; break;
                    case TB_ZOOMBOX:   tool = TOOL_ZOOM; break;
                    case TB_PAN:       tool = TOOL_PAN; break;
                    case TB_ZOOMIN:    camera.zoom *= 1.3f;          clamp_zoom(&camera, base_zoom); break;
                    case TB_ZOOMOUT:   camera.zoom *= (1.0f / 1.3f); clamp_zoom(&camera, base_zoom); break;
                    case TB_AUTOSCALE: camera = home; break;
                    case TB_ANNOTATE:  annotate = !annotate; break;
                    case TB_RESET:     camera = home; break;
                    case TB_CLOSE:     goto close_window;
                    default: break;
                }
            } else {
                left_drag_canvas = true;
                if (tool == TOOL_ZOOM) { selecting = true; sel_start = mouse; }
            }
        }

        /* Left-release: finish a box-zoom by fitting the camera to the drawn
         * rectangle (ignored if it was really just a click). */
        if (IsMouseButtonReleased(MOUSE_BUTTON_LEFT)) {
            if (selecting) {
                if (fabsf(mouse.x - sel_start.x) > 4.0f && fabsf(mouse.y - sel_start.y) > 4.0f) {
                    Vector2 a = GetScreenToWorld2D(sel_start, camera);
                    Vector2 b = GetScreenToWorld2D(mouse, camera);
                    float rw = fabsf(b.x - a.x), rh = fabsf(b.y - a.y);
                    if (rw > 1e-9f && rh > 1e-9f) {
                        camera.target = (Vector2){ (a.x + b.x) * 0.5f, (a.y + b.y) * 0.5f };
                        float zx = reg_w / rw, zy = reg_h / rh;
                        camera.zoom = zx < zy ? zx : zy;
                        clamp_zoom(&camera, base_zoom);
                    }
                }
                selecting = false;
            }
            left_drag_canvas = false;
        }

        /* Pan: right/middle drag always; left drag only in Pan mode and only
         * when the drag started on the canvas. */
        bool panning = IsMouseButtonDown(MOUSE_BUTTON_RIGHT) || IsMouseButtonDown(MOUSE_BUTTON_MIDDLE)
                    || (tool == TOOL_PAN && left_drag_canvas && IsMouseButtonDown(MOUSE_BUTTON_LEFT));
        if (panning) {
            Vector2 delta = GetMouseDelta();
            float ang = -camera.rotation * (float)M_PI / 180.0f;
            float dx = delta.x * cosf(ang) - delta.y * sinf(ang);
            float dy = delta.x * sinf(ang) + delta.y * cosf(ang);
            camera.target.x -= dx / camera.zoom;
            camera.target.y -= dy / camera.zoom;
        }

        if (IsKeyDown(KEY_Q)) camera.rotation -= 60.0f * GetFrameTime();
        if (IsKeyDown(KEY_E)) camera.rotation += 60.0f * GetFrameTime();
        if (IsKeyPressed(KEY_R)) camera = home;
        if (IsKeyPressed(KEY_ESCAPE)) break;

        PlotRange2D visible = compute_visible_range(camera, (int)opts.width, (int)opts.height);

        /* Flush any OS events (window-close button, Escape) that may have
         * arrived since the last EndDrawing().  Without this, the window can
         * feel stuck: if the user clicks close while a previous frame's
         * plot_resample() was still running, the close event sits in the OS
         * queue until the next EndDrawing() – which may be several seconds
         * away for a complex function.  Polling here lets us break before we
         * commit to another potentially-long resample. */
        PollInputEvents();
        if (WindowShouldClose() || mth_interrupt_pending()) break;
        if (IsKeyPressed(KEY_ESCAPE)) break;

        /* Re-sample the curve for the current x-window when the view has
         * moved enough -- zoomed past ~30% (resolution change) or panned to
         * the edge of what we last sampled (new territory). Held off while a
         * drag is in flight so gestures stay smooth: the resample lands on
         * release; discrete scroll/zoom-button steps resample next frame.
         * plot_resample returns NULL for a non-Plot Graphics, after which we
         * stop trying and keep the static primitives. */
        if (ref_vw < 0.0) ref_vw = visible.xmax - visible.xmin;
        if (resample_ok
            && !IsMouseButtonDown(MOUSE_BUTTON_LEFT)
            && !IsMouseButtonDown(MOUSE_BUTTON_RIGHT)
            && !IsMouseButtonDown(MOUSE_BUTTON_MIDDLE)) {
            double vw = visible.xmax - visible.xmin;
            bool zoom_changed = vw < ref_vw * 0.7 || vw > ref_vw * 1.4;
            double edge = vw * 0.02;
            bool panned_off = visible.xmin < cov_lo + edge || visible.xmax > cov_hi - edge;
            if (vw > 0.0 && isfinite(vw) && (zoom_changed || panned_off)) {
                double margin = vw * 0.25;
                double nx0 = visible.xmin - margin, nx1 = visible.xmax + margin;
                /* Clip refinement to the on-screen y-band so a curve that
                 * dives out of frame doesn't waste detail off-screen. NOTE:
                 * `visible` is in render space, where y is compressed by `ysc`
                 * (the non-uniform vertical scale). The sampler works in data
                 * coordinates, so undo that scale -- otherwise the clip band is
                 * ysc-times too narrow and starves the steep, large-|y| parts of
                 * the curve while the gentle middle is over-sampled. */
                Expr* np = plot_resample(graphics_expr, nx0, nx1,
                                         visible.ymin / ysc, visible.ymax / ysc);
                if (np) {
                    if (dyn_prims) expr_free(dyn_prims);
                    dyn_prims = np;
                    draw_prims = dyn_prims;
                    cov_lo = nx0; cov_hi = nx1; ref_vw = vw;
                } else {
                    resample_ok = false;
                }
            }
        }

        /* Hover trace: find the on-curve point under the cursor once per
         * frame, before drawing, so both the world-space marker (inside
         * BeginMode2D) and the screen-space label (after EndMode2D) use the
         * same traced point. Suppressed over the toolbar and mid-gesture so
         * it doesn't fight box-zoom/pan feedback. */
        bool hv_found = false;
        double hv_wx = 0.0, hv_wy = 0.0;
        if (hover < 0 && !selecting && !panning)
            hv_found = hover_trace_find(draw_prims, camera, ysc, mouse, &hv_wx, &hv_wy);

        /* Auto-annotate: recomputed fresh each frame draw_prims might change
         * (live resample on zoom/pan) -- cheap relative to the resample
         * itself, and only paid when the toolbar toggle is on. */
        Annot* annots = NULL; size_t n_annots = 0, annot_cap = 0;
        if (annotate) collect_annotations(draw_prims, ysc, &annots, &n_annots, &annot_cap);

        BeginDrawing();
        ClearBackground(to_raylib(opts.background));

        /* With a frame, clip the data (and axes) to the region so nothing
         * spills past the box; the frame, labels and chrome draw unclipped. */
        if (opts.frame) BeginScissorMode((int)reg_x, (int)reg_y, (int)reg_w, (int)reg_h);
        BeginMode2D(camera);
        if (opts.prolog) { DrawState ps = extra_state; draw_primitive(opts.prolog, &ps); }
        draw_gridlines(&visible, ysc, camera.zoom, &opts);
        if (opts.axes) draw_axes_lines(&visible, &range, ysc, camera.zoom, &opts);
        DrawState state = init_state;
        draw_primitive(draw_prims, &state);
        if (opts.epilog) { DrawState es = extra_state; draw_primitive(opts.epilog, &es); }
        if (hv_found) {
            Vector2 mk = { (float)hv_wx, (float)(-hv_wy * ysc) };
            float r = 4.0f / camera.zoom;
            DrawCircleV(mk, r, (Color){ 230, 60, 60, 255 });
            DrawCircleLinesV(mk, r, (Color){ 120, 20, 20, 255 });
        }
        for (size_t i = 0; i < n_annots; i++) {
            float r = 3.5f / camera.zoom;
            DrawCircleV((Vector2){ annots[i].x, annots[i].y }, r, annots[i].col);
        }
        EndMode2D();
        if (opts.frame) EndScissorMode();

        if (opts.axes) draw_axes_labels(&visible, &range, camera, ysc, &opts);
        if (bar_labels_data) draw_bar_chart_labels(bar_labels_data, camera);
        if (opts.frame) draw_frame(reg_x, reg_y, reg_w, reg_h, camera, ysc, &opts);
        if (opts.frame) draw_frame_label(reg_x, reg_y, reg_w, reg_h, &opts);
        draw_extra_labels(&opts, (int)opts.width, (int)opts.height);
        if (legend_data) draw_legend(legend_data, (int)opts.width);

        /* Vertical color-scale bar for StreamPlot speed gradients. */
        if (color_bar_data) {
            double cb_spd_min = 0.0, cb_spd_max = 1.0;
            const Expr* a0 = color_bar_data->data.function.args[0];
            const Expr* a1 = color_bar_data->data.function.args[1];
            if (a0->type == EXPR_REAL) cb_spd_min = a0->data.real;
            if (a1->type == EXPR_REAL) cb_spd_max = a1->data.real;
            /* 3rd arg (optional): the ColorFunction expression. */
            const Expr* cb_cfn = (color_bar_data->data.function.arg_count >= 3)
                                 ? color_bar_data->data.function.args[2] : NULL;
            const float cb_margin = 50.0f;
            const float cb_w = 18.0f;
            float cb_h = opts.height - 2.0f * cb_margin;
            if (cb_h < 20.0f) cb_h = 20.0f;
            float cb_x = opts.width - 70.0f;
            float cb_y = cb_margin;
            draw_color_bar(cb_x, cb_y, cb_w, cb_h, cb_spd_min, cb_spd_max, cb_cfn);
        }

        /* On a capture frame suppress every bit of UI chrome so the saved
         * PNG holds only the plot; the capture happens just after the swap. */
        if (!shot) {
            if (selecting) {
                Rectangle sel = { fminf(sel_start.x, mouse.x), fminf(sel_start.y, mouse.y),
                                  fabsf(mouse.x - sel_start.x), fabsf(mouse.y - sel_start.y) };
                DrawRectangleRec(sel, (Color){ 30, 80, 180, 40 });
                DrawRectangleLinesEx(sel, 1.0f, (Color){ 30, 80, 180, 180 });
            }
            draw_toolbar((int)opts.width, tool, hover, annotate);
            for (size_t i = 0; i < n_annots; i++) {
                Vector2 spos = GetWorldToScreen2D((Vector2){ annots[i].x, annots[i].y }, camera);
                int tw = label_font_measure_px(annots[i].tag, 10);
                label_font_draw_px(annots[i].tag, (int)spos.x - tw / 2, (int)spos.y - 16, 10, annots[i].col);
            }
            if (hv_found) {
                Vector2 spos = GetWorldToScreen2D(
                    (Vector2){ (float)hv_wx, (float)(-hv_wy * ysc) }, camera);
                double dx = scale_invert(opts.sf_x, hv_wx);
                double dy = scale_invert(opts.sf_y, hv_wy);
                char lbl[64];
                snprintf(lbl, sizeof(lbl), "(%.4g, %.4g)", dx, dy);
                int tw = label_font_measure_px(lbl, 13);
                float lx = spos.x + 10.0f, ly = spos.y - 18.0f;
                DrawRectangle((int)lx - 4, (int)ly - 3, tw + 8, 19, (Color){ 40, 40, 40, 215 });
                label_font_draw_px(lbl, (int)lx, (int)ly, 13, RAYWHITE);
            }
            label_font_draw_px("drag: pan/zoom per tool   scroll: zoom   right-drag: pan   Q/E: rotate   R: reset   Esc: close",
                     10, (int)opts.height - 22, 14, GRAY);
            if (toast > 0) {
                const char* msg = "Saved mathilda_plot.png";
                int tw = label_font_measure_px(msg, 16);
                DrawRectangle(10, 10, tw + 16, 26, (Color){ 40, 40, 40, 220 });
                label_font_draw_px(msg, 18, 15, 16, RAYWHITE);
                toast--;
            }
        }

        EndDrawing();
        free(annots);

        /* EndDrawing has swapped buffers, so the chrome-free frame is now
         * presented -- capture it here (raylib's own F12 capture uses this
         * exact point), then clear the flag and flash a confirmation. */
        if (shot) {
            TakeScreenshot("mathilda_plot.png");
            shot = false;
            toast = 120;
        }
    }

close_window:
    if (dyn_prims) expr_free(dyn_prims);
    label_font_unload();
    CloseWindow();
}

/* Render a 2D Graphics[...] expression into the screen region [rx,ry,rw,rh].
 * Must be called inside BeginDrawing()/EndDrawing() of an open Raylib window.
 * Does not clear the background outside the region; does paint the region with
 * the graphics object's Background color. Used by Animate's per-frame draw. */
void graphics_render_in_region(const Expr* graphics_expr,
                                float rx, float ry, float rw, float rh) {
    if (!graphics_expr || graphics_expr->type != EXPR_FUNCTION
        || graphics_expr->data.function.arg_count < 1) return;
    if (rw <= 0.0f || rh <= 0.0f) return;

    GfxOptions opts;
    gfx_options_parse(graphics_expr, &opts);
    /* Override the stored window size to match the region. */
    opts.width  = (long)rw;
    opts.height = (long)rh;

    const Expr* prims           = graphics_expr->data.function.args[0];
    const Expr* legend_data     = find_legend_data(graphics_expr);
    const Expr* color_bar_data  = find_color_bar(graphics_expr);
    const Expr* bar_labels_data = find_bar_labels(graphics_expr);

    /* Background fill for the content region. */
    DrawRectangle((int)rx, (int)ry, (int)rw, (int)rh, to_raylib(opts.background));

    PlotRange2D range;
    gfx_resolve_range(prims, &opts, &range);

    double data_w = range.xmax - range.xmin;
    double data_h = range.ymax - range.ymin;
    if (data_w <= 0) data_w = 1;
    if (data_h <= 0) data_h = 1;

    /* Plot sub-region inside the content region (accounts for margins). Uses
     * the same gfx_horizontal/vertical_margins policy as graphics_show and the
     * export sizing in graphics_raster_dims, so the region the data renders
     * into matches the aspect-corrected canvas exactly and the plot fills its
     * frame edge-to-edge with no letterboxing. */
    float preg_x = rx, preg_y = ry, preg_w = rw, preg_h = rh;
    if (opts.frame || opts.axes) {
        bool has_label = opts.frame_label != NULL;
        float mL, mR, mT, mB;
        gfx_horizontal_margins(rw, opts.frame, opts.axes, has_label, &mL, &mR);
        gfx_vertical_margins(rh, opts.frame, opts.axes, has_label, &mT, &mB);
        if (mL + mR < rw - 40.0f && mT + mB < rh - 40.0f) {
            preg_x = rx + mL; preg_y = ry + mT;
            preg_w = rw - mL - mR; preg_h = rh - mT - mB;
        }
    }

    double aspect = opts.aspect_ratio > 0 ? opts.aspect_ratio : (data_h / data_w);
    double fit_by_width  = (double)preg_w / data_w;
    double fit_by_height = (double)preg_h / (data_w * aspect);
    float base_zoom = (float)(fit_by_width < fit_by_height ? fit_by_width : fit_by_height);
    if (base_zoom <= 0 || !isfinite(base_zoom)) base_zoom = 1.0f;

    double ysc = aspect * data_w / data_h;
    if (!isfinite(ysc) || ysc <= 0) ysc = 1.0;

    Camera2D camera = { 0 };
    camera.offset   = (Vector2){ preg_x + preg_w / 2.0f, preg_y + preg_h / 2.0f };
    camera.target   = (Vector2){ (float)((range.xmin + range.xmax) / 2.0),
                                  (float)(-(range.ymin + range.ymax) / 2.0 * ysc) };
    camera.rotation = 0.0f;
    camera.zoom     = base_zoom;

    DrawState init_state;
    init_state.color      = to_raylib(opts.style_color);
    init_state.thickness  = 1.5f / base_zoom;
    double region_px      = (double)(preg_w < preg_h ? preg_w : preg_h);
    double r_px           = 0.0067 * region_px;
    size_t npts           = count_points(prims);
    if (npts > 1) {
        double area_px  = (double)preg_w * (double)preg_h;
        double dens_px  = 0.12 * sqrt(area_px / (double)npts);
        if (dens_px < r_px) r_px = dens_px;
    }
    if (r_px < 0.6) r_px = 0.6;
    init_state.point_size = (base_zoom > 0) ? (float)(r_px / base_zoom) : (float)r_px;
    init_state.text_scale = (float)(fmax(data_w, data_h) * 0.03 / LABEL_FONT_CAP_HEIGHT);
    init_state.yscale     = (float)ysc;
    init_state.plot_w_px  = preg_w;
    init_state.px         = 1.0f / base_zoom;
    init_state.ndash      = 0;
    DrawState extra_state = init_state;   /* Prolog/Epilog: see graphics_show */
    extra_state.color     = BLACK;
    apply_plot_style(opts.plot_style, &init_state);

    PlotRange2D visible = { range.xmin, range.xmax, range.ymin * ysc, range.ymax * ysc };

    /* Hover trace: same as graphics_show, gated to the mouse being inside
     * this content region (there's no toolbar/drag state here to fight --
     * Animate/Manipulate's own controls live in a spatially disjoint area). */
    Vector2 mouse = GetMousePosition();
    bool hv_found = false;
    double hv_wx = 0.0, hv_wy = 0.0;
    bool mouse_in_region = mouse.x >= rx && mouse.x <= rx + rw && mouse.y >= ry && mouse.y <= ry + rh;
    if (mouse_in_region && !IsMouseButtonDown(MOUSE_BUTTON_LEFT))
        hv_found = hover_trace_find(prims, camera, ysc, mouse, &hv_wx, &hv_wy);

    if (opts.frame) BeginScissorMode((int)preg_x, (int)preg_y, (int)preg_w, (int)preg_h);
    BeginMode2D(camera);
    if (opts.prolog) { DrawState ps = extra_state; draw_primitive(opts.prolog, &ps); }
    draw_gridlines(&visible, ysc, camera.zoom, &opts);
    if (opts.axes) draw_axes_lines(&visible, &range, ysc, camera.zoom, &opts);
    DrawState state = init_state;
    draw_primitive(prims, &state);
    if (opts.epilog) { DrawState es = extra_state; draw_primitive(opts.epilog, &es); }
    if (hv_found) {
        Vector2 mk = { (float)hv_wx, (float)(-hv_wy * ysc) };
        float r = 4.0f / camera.zoom;
        DrawCircleV(mk, r, (Color){ 230, 60, 60, 255 });
        DrawCircleLinesV(mk, r, (Color){ 120, 20, 20, 255 });
    }
    EndMode2D();
    if (opts.frame) EndScissorMode();

    if (hv_found) {
        Vector2 spos = GetWorldToScreen2D((Vector2){ (float)hv_wx, (float)(-hv_wy * ysc) }, camera);
        double dx = scale_invert(opts.sf_x, hv_wx);
        double dy = scale_invert(opts.sf_y, hv_wy);
        char lbl[64];
        snprintf(lbl, sizeof(lbl), "(%.4g, %.4g)", dx, dy);
        int tw = label_font_measure_px(lbl, 13);
        float lx = spos.x + 10.0f, ly = spos.y - 18.0f;
        DrawRectangle((int)lx - 4, (int)ly - 3, tw + 8, 19, (Color){ 40, 40, 40, 215 });
        label_font_draw_px(lbl, (int)lx, (int)ly, 13, RAYWHITE);
    }

    if (opts.axes) draw_axes_labels(&visible, &range, camera, ysc, &opts);
    if (bar_labels_data) draw_bar_chart_labels(bar_labels_data, camera);
    if (opts.frame) draw_frame(preg_x, preg_y, preg_w, preg_h, camera, ysc, &opts);
    if (opts.frame) draw_frame_label(preg_x, preg_y, preg_w, preg_h, &opts);
    /* Extra labels use region dimensions (not full window) for centering. */
    draw_extra_labels(&opts, (int)(rx + rw), (int)(ry + rh));
    if (legend_data) draw_legend(legend_data, (int)(rx + rw));

    if (color_bar_data) {
        double cb_spd_min = 0.0, cb_spd_max = 1.0;
        const Expr* a0 = color_bar_data->data.function.args[0];
        const Expr* a1 = color_bar_data->data.function.args[1];
        if (a0->type == EXPR_REAL) cb_spd_min = a0->data.real;
        if (a1->type == EXPR_REAL) cb_spd_max = a1->data.real;
        const Expr* cb_cfn = (color_bar_data->data.function.arg_count >= 3)
                             ? color_bar_data->data.function.args[2] : NULL;
        const float cb_margin = 50.0f;
        const float cb_w = 18.0f;
        float cb_h = rh - 2.0f * cb_margin;
        if (cb_h < 20.0f) cb_h = 20.0f;
        float cb_x = rx + rw - 70.0f;
        float cb_y = ry + cb_margin;
        draw_color_bar(cb_x, cb_y, cb_w, cb_h, cb_spd_min, cb_spd_max, cb_cfn);
    }
}

/* Can this process open a window at all? Raylib's InitWindow does not fail
 * gracefully when there is no usable GUI session -- it aborts inside GLFW
 * (segfault) rather than returning -- so the caller MUST screen for a session
 * before ever reaching it. macOS: CGSessionCopyCurrentDictionary() is NULL
 * outside an Aqua session (ssh, launchd, a headless CI box). Linux: the X11 /
 * Wayland display env vars. The CoreGraphics symbols are declared by hand
 * rather than via <CoreGraphics/...> because those headers redefine `Rectangle`
 * and collide with raylib's own type. */
#if defined(__APPLE__)
extern const void* CGSessionCopyCurrentDictionary(void);
extern void        CFRelease(const void*);
bool gui_session_available(void) {
    static int cached = -1;          /* the answer cannot change within a process */
    if (cached >= 0) return cached != 0;
    /* No Aqua session is a cheap, certain "no". A session is NOT a "yes": the window or its GL
     * context can still be unusable, and raylib then crashes inside InitWindow. So the yes comes
     * only from actually rendering, in a throwaway child (gl_probe.c). */
    const void* d = CGSessionCopyCurrentDictionary();
    bool ok = d != NULL;
    if (d) CFRelease(d);
    if (ok) ok = gl_probe_usable();
    cached = ok ? 1 : 0;
    return ok;
}
#elif defined(__linux__)
bool gui_session_available(void) {
    return getenv("DISPLAY") != NULL || getenv("WAYLAND_DISPLAY") != NULL;
}
#else
bool gui_session_available(void) { return true; }
#endif

/* Render a 2D Graphics[...] to a fresh RGBA8 buffer via an offscreen
 * RenderTexture. Reuses graphics_render_in_region so the pixels are identical
 * to the on-screen plot -- same axes, ticks, labels and text. Opens a window
 * only if no GL context is live (so it also works while a plot window is up),
 * and returns NULL instead of aborting when no display is available. The caller
 * owns the returned buffer (free()) and encodes it with the stb writers. */
unsigned char* graphics_render_rgba(const Expr* g, int w, int h,
                                     int* out_w, int* out_h) {
    if (!g || w <= 0 || h <= 0) return NULL;
    if (w > 8000) w = 8000;
    if (h > 8000) h = 8000;

    bool opened = false;
    if (!IsWindowReady()) {
        if (!gui_session_available()) return NULL;  /* headless: fail, do not crash */
        SetTraceLogLevel(raylib_verbose_enabled() ? LOG_ALL : LOG_NONE); /* $RaylibVerbose */
        /* Match graphics_show's flags. FLAG_WINDOW_HIDDEN faults inside GLFW on
         * macOS when no usable monitor is present (whereas a normal window fails
         * gracefully -- IsWindowReady() then returns false), so we open a normal
         * MSAA window and close it immediately after the offscreen render. */
        SetConfigFlags(FLAG_MSAA_4X_HINT);
        InitWindow(w, h, "mathilda-export");
        if (!IsWindowReady()) return NULL;          /* no GL context: caller errors */
        /* Hiding AFTER creation is safe (only creation-with-hidden faults) and
         * keeps the export window from flashing on screen. */
        SetWindowState(FLAG_WINDOW_HIDDEN);
        opened = true;
    }

    label_font_load();
    RenderTexture2D rt = LoadRenderTexture(w, h);

    BeginTextureMode(rt);
    ClearBackground(RAYWHITE);
    graphics_render_in_region(g, 0.0f, 0.0f, (float)w, (float)h);
    EndTextureMode();

    Image img = LoadImageFromTexture(rt.texture);
    ImageFlipVertical(&img);                         /* render textures are y-flipped */
    ImageFormat(&img, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);

    unsigned char* out = NULL;
    size_t n = (size_t)img.width * (size_t)img.height * 4;
    if (img.data && n > 0) {
        out = (unsigned char*)malloc(n);
        if (out) {
            memcpy(out, img.data, n);
            *out_w = img.width;
            *out_h = img.height;
        }
    }

    UnloadImage(img);
    UnloadRenderTexture(rt);
    label_font_unload();
    if (opened) CloseWindow();
    return out;
}
