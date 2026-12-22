/* graphics_export.c -- vector PDF export for 2D Graphics[...] expressions.
 *
 * This is the dependency-free, headless half of graphics export (the raster
 * half lives in render.c behind USE_GRAPHICS). It walks the same primitive
 * tree the Raylib renderer and graphics_json.c walk -- see the shape summary
 * in graphics_json.c -- and emits a single-page PDF whose content stream maps
 * one-to-one onto the primitives:
 *
 *     Line       -> polyline stroke (m/l/S)
 *     Polygon    -> filled path      (m/l/h/f)
 *     Disk       -> filled circle    (4 Beziers, f)
 *     Circle     -> stroked circle   (4 Beziers, S)
 *     Point      -> filled dot
 *     Rectangle  -> filled + stroked box
 *     Arrow      -> polyline + solid arrowhead
 *     Text       -> Helvetica string (BT .. Tj .. ET); Text[s, pos, {ox, oy}]
 *                   aligns as Mathematica does ({-1, 0}: left end at pos), and
 *                   Text[Style[s, n | FontSize -> n | colour ...], ...] sets
 *                   the size and colour of that one string
 *
 * plus the RGBColor/GrayLevel/Hue/CMYKColor/Opacity/Thickness/PointSize/
 * Arrowheads directives. AspectRatio -> Automatic maps world units with equal
 * x and y scale (centred on the page) instead of stretching to fill it. PDF's coordinate system is y-up with the origin at the lower
 * left, which is exactly the mathematical convention, so world y needs no
 * flip. Colour, opacity and the "nice" tick policy mirror the renderer so the
 * PDF and the on-screen/PNG output agree.
 *
 * The writer needs no third-party code: text uses the PDF base-14 Helvetica
 * font (present in every conforming viewer), so no font file is embedded.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <math.h>

#include "expr.h"
#include "sym_names.h"
#include "print.h"          /* expr_to_string, for non-string labels */
#include "graphics_export.h"
#include "plot_common.h"    /* gfx_coerce_double + shared style directives */
#include "graphics_options.h" /* gfx_plot_range_fixed_axes: one PlotRange reader */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Bezier "magic" constant for approximating a quarter circle. */
#define KAPPA 0.5522847498307936

/* ------------------------------------------------------------------ Buf --- */
/* A growable byte buffer. PDF content is ASCII, so a plain char buffer is
 * enough; we never embed binary. */
typedef struct { char* p; size_t len, cap; } Buf;

static void buf_init(Buf* b) { b->p = NULL; b->len = 0; b->cap = 0; }
static void buf_free(Buf* b) { free(b->p); b->p = NULL; b->len = b->cap = 0; }

static int buf_reserve(Buf* b, size_t extra) {
    if (b->len + extra + 1 <= b->cap) return 1;
    size_t ncap = b->cap ? b->cap * 2 : 1024;
    while (ncap < b->len + extra + 1) ncap *= 2;
    char* np = (char*)realloc(b->p, ncap);
    if (!np) return 0;
    b->p = np; b->cap = ncap;
    return 1;
}

static void buf_cat(Buf* b, const char* s) {
    size_t n = strlen(s);
    if (!buf_reserve(b, n)) return;
    memcpy(b->p + b->len, s, n);
    b->len += n; b->p[b->len] = '\0';
}

/* printf into the buffer (bounded scratch; content lines are short). */
static void buf_catf(Buf* b, const char* fmt, ...) {
    char tmp[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(tmp, sizeof(tmp), fmt, ap);
    va_end(ap);
    buf_cat(b, tmp);
}

/* ------------------------------------------------------- Expr helpers ----- */

static int head_is(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* Every coordinate, radius and directive argument is read through here, so
 * exact values (1/2, Pi/4, Sqrt[2]) are drawn exactly where the Raylib
 * renderer draws them instead of being skipped: literals convert directly
 * and exact symbolic numbers go through N[]. */
static int to_double(const Expr* e, double* out) {
    double v;
    if (!gfx_coerce_double(e, &v)) return 0;
    *out = v;
    return 1;
}

static double clip01(double v) { return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v); }

/* Resolve a colour directive to RGBA in [0,1]. Mirrors graphics_json.c's
 * resolve_color_rgb so PDF colours match the renderer for all four forms. */
static int resolve_color(const Expr* e, double* r, double* g, double* b, double* a) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head
        || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char*  h    = e->data.function.head->data.symbol.name;
    const Expr** args = (const Expr**)e->data.function.args;
    size_t       n    = e->data.function.arg_count;
    double rr = 0, gg = 0, bb = 0, aa = 1;

    if (h == SYM_RGBColor) {
        if (n < 3) return 0;
        if (!to_double(args[0], &rr) || !to_double(args[1], &gg) || !to_double(args[2], &bb))
            return 0;
        if (n >= 4) to_double(args[3], &aa);
    } else if (h == SYM_GrayLevel) {
        if (n < 1 || !to_double(args[0], &rr)) return 0;
        gg = bb = rr;
        if (n >= 2) to_double(args[1], &aa);
    } else if (h == SYM_Hue) {
        double hh = 0, s = 1, v = 1;
        if (n >= 1) to_double(args[0], &hh);
        if (n >= 3) { to_double(args[1], &s); to_double(args[2], &v); }
        if (n >= 4) to_double(args[3], &aa);
        hh -= floor(hh); s = clip01(s); v = clip01(v);
        if (s <= 0.0) { rr = gg = bb = v; }
        else {
            double h6 = hh * 6.0; int qi = (int)floor(h6); double f = h6 - qi;
            double p = v*(1-s), q = v*(1-f*s), t = v*(1-(1-f)*s);
            switch (((qi % 6) + 6) % 6) {
                case 0: rr=v;  gg=t;  bb=p;  break;
                case 1: rr=q;  gg=v;  bb=p;  break;
                case 2: rr=p;  gg=v;  bb=t;  break;
                case 3: rr=p;  gg=q;  bb=v;  break;
                case 4: rr=t;  gg=p;  bb=v;  break;
                default: rr=v; gg=p;  bb=q;  break;
            }
        }
    } else if (h == SYM_CMYKColor) {
        const Expr** ca = args; size_t cn = n;
        if (cn == 1 && head_is(args[0], SYM_List)) {
            cn = args[0]->data.function.arg_count;
            ca = (const Expr**)args[0]->data.function.args;
        }
        double c=0,m=0,y=0,k=0;
        if (cn >= 3) { to_double(ca[0],&c); to_double(ca[1],&m); to_double(ca[2],&y); }
        if (cn >= 4) to_double(ca[3],&k);
        if (cn >= 5) to_double(ca[4],&aa);
        double w = 1.0 - clip01(k);
        rr = (1-clip01(c))*w; gg = (1-clip01(m))*w; bb = (1-clip01(y))*w;
    } else {
        return 0;
    }
    *r = clip01(rr); *g = clip01(gg); *b = clip01(bb); *a = clip01(aa);
    return 1;
}

/* {cx,cy} from a 2-element numeric List. */
static int get_pt(const Expr* e, double* x, double* y) {
    if (!head_is(e, SYM_List) || e->data.function.arg_count != 2) return 0;
    return to_double(e->data.function.args[0], x)
        && to_double(e->data.function.args[1], y);
}

/* --------------------------------------------------- Bounding box pass ---- */

typedef struct { double xmin, xmax, ymin, ymax; } Range;

static void bb_pt(Range* r, double x, double y) {
    if (x < r->xmin) r->xmin = x;
    if (x > r->xmax) r->xmax = x;
    if (y < r->ymin) r->ymin = y;
    if (y > r->ymax) r->ymax = y;
}

/* Accumulate all point coordinates that contribute to the plot extent. */
static void bbox_walk(const Expr* p, Range* r) {
    if (!p) return;
    if (head_is(p, SYM_List)) {
        for (size_t i = 0; i < p->data.function.arg_count; i++)
            bbox_walk(p->data.function.args[i], r);
        return;
    }
    if ((head_is(p, SYM_Line) || head_is(p, SYM_Polygon) || head_is(p, SYM_Arrow))
        && p->data.function.arg_count >= 1) {
        const Expr* pts = p->data.function.args[0];
        if (head_is(pts, SYM_List))
            for (size_t i = 0; i < pts->data.function.arg_count; i++) {
                double x, y;
                if (get_pt(pts->data.function.args[i], &x, &y)) bb_pt(r, x, y);
            }
        return;
    }
    if (head_is(p, SYM_Point) && p->data.function.arg_count >= 1) {
        const Expr* a = p->data.function.args[0];
        double x, y;
        if (get_pt(a, &x, &y)) { bb_pt(r, x, y); return; }
        if (head_is(a, SYM_List))
            for (size_t i = 0; i < a->data.function.arg_count; i++)
                if (get_pt(a->data.function.args[i], &x, &y)) bb_pt(r, x, y);
        return;
    }
    if (head_is(p, SYM_Disk) || head_is(p, SYM_Circle)) {
        double cx = 0, cy = 0, rad = 1;     /* Circle[] is the unit circle */
        if (p->data.function.arg_count >= 1) get_pt(p->data.function.args[0], &cx, &cy);
        if (p->data.function.arg_count >= 2) to_double(p->data.function.args[1], &rad);
        bb_pt(r, cx - rad, cy - rad); bb_pt(r, cx + rad, cy + rad);
        return;
    }
    if (head_is(p, SYM_Rectangle) && p->data.function.arg_count >= 2) {
        double x1, y1, x2, y2;
        if (get_pt(p->data.function.args[0], &x1, &y1)
            && get_pt(p->data.function.args[1], &x2, &y2)) {
            bb_pt(r, x1, y1); bb_pt(r, x2, y2);
        }
        return;
    }
    if (head_is(p, SYM_Text) && p->data.function.arg_count >= 2) {
        double x, y;
        if (get_pt(p->data.function.args[1], &x, &y)) bb_pt(r, x, y);
        return;
    }
}

/* -------------------------------------------------------- Options parse --- */

typedef struct {
    Range range;          /* plot range in world coords */
    int   have_range;     /* PlotRange gave explicit numeric bounds */
    int   fix_x, fix_y;   /* PlotRange fixed this axis (range.* holds it) */
    int   frame;          /* Frame -> True */
    int   axes;           /* Axes -> True (default for Plot) */
    int   axes_set;       /* Axes option was present */
    double bg_r, bg_g, bg_b; int have_bg;
    double width, height; /* page size in points (from ImageSize) */
    int   equal_aspect;   /* AspectRatio -> Automatic: equal x/y scale */
    int   size_pair;      /* ImageSize -> {w, h} fixed both dimensions */
} Opts;

/* Look for option `sym -> value` among the Graphics args (index >= 1). */
static const Expr* find_option(const Expr* g, const char* sym) {
    for (size_t i = 1; i < g->data.function.arg_count; i++) {
        const Expr* a = g->data.function.args[i];
        if (head_is(a, SYM_Rule) && a->data.function.arg_count == 2) {
            const Expr* lhs = a->data.function.args[0];
            if (lhs && lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == sym)
                return a->data.function.args[1];
        }
    }
    return NULL;
}

static int opt_is_true(const Expr* v) {
    return v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
}

/* PlotRange through the shared resolver (graphics_options.h): the axes the
 * value fixes (s, {ymin, ymax}, per-axis {min, max} or s); the others are
 * fitted to the primitives when the page is laid out. */
static void parse_range(const Expr* v, Opts* o) {
    bool fx[2];
    double lo[2], hi[2];
    o->fix_x = o->fix_y = 0;
    if (!gfx_plot_range_fixed_axes(v, 2, fx, lo, hi)) return;
    if (fx[0]) { o->fix_x = 1; o->range.xmin = lo[0]; o->range.xmax = hi[0]; }
    if (fx[1]) { o->fix_y = 1; o->range.ymin = lo[1]; o->range.ymax = hi[1]; }
    o->have_range = fx[0] && fx[1];
}

static void parse_opts(const Expr* g, Opts* o) {
    o->have_range = 0; o->fix_x = o->fix_y = 0; o->frame = 0; o->axes = 1; o->axes_set = 0;
    o->have_bg = 0; o->width = 504.0; o->height = 360.0; /* 7in x 5in default */
    o->equal_aspect = 0; o->size_pair = 0;

    const Expr* v;
    if ((v = find_option(g, SYM_PlotRange))) parse_range(v, o);
    if ((v = find_option(g, SYM_Frame)))     o->frame = opt_is_true(v);
    if ((v = find_option(g, SYM_Axes)))      { o->axes = opt_is_true(v); o->axes_set = 1; }
    if ((v = find_option(g, SYM_Background))) {
        double r, gg, b, a;
        if (resolve_color(v, &r, &gg, &b, &a)) { o->bg_r=r; o->bg_g=gg; o->bg_b=b; o->have_bg=1; }
    }
    if ((v = find_option(g, SYM_ImageSize))) {
        double w, h;
        if (to_double(v, &w) && w > 0) { o->width = w; o->height = w * 0.7; }
        else if (head_is(v, SYM_List) && v->data.function.arg_count == 2
                 && to_double(v->data.function.args[0], &w)
                 && to_double(v->data.function.args[1], &h) && w > 0 && h > 0) {
            o->width = w; o->height = h; o->size_pair = 1;
        }
    }
    if ((v = find_option(g, SYM_AspectRatio)) && v->type == EXPR_SYMBOL
        && v->data.symbol.name == SYM_Automatic)
        o->equal_aspect = 1;
}

/* ---------------------------------------------------------- tick policy --- */

/* "Nice" tick step (1/2/5 x 10^k) for a range and a target count. */
static double nice_step(double range, int target) {
    if (range <= 0 || target < 1) return 1.0;
    double raw = range / target;
    double mag = pow(10.0, floor(log10(raw)));
    double n = raw / mag;
    double nice = (n < 1.5) ? 1 : (n < 3) ? 2 : (n < 7) ? 5 : 10;
    return nice * mag;
}

/* Format a tick label without trailing zero noise. */
static void fmt_tick(char* out, size_t sz, double v, double step) {
    if (fabs(v) < step * 1e-6) v = 0.0;               /* kill -0 / fuzz */
    int dec = 0; double s = step;
    while (s < 1.0 - 1e-9 && dec < 8) { s *= 10.0; dec++; }
    snprintf(out, sz, "%.*f", dec, v);
}

/* ---------------------------------------------------- content emission ---- */

/* Opacity is applied through PDF ExtGState objects, one per distinct alpha<1,
 * collected here and referenced from the content as /GSk inside a q..Q pair. */
#define MAX_ALPHA 16
typedef struct {
    Buf*   c;                     /* content stream */
    double alphas[MAX_ALPHA];
    int    nalpha;
    int    used_text;             /* did we emit any text? (font resource) */
    /* current graphics state; thickness and point_size (a radius) are in
     * points, <= 0 meaning the default; dash is the Dashing pattern */
    double r, g, b, opacity, thickness, point_size;
    double dash[GFX_MAX_DASH];
    int    ndash;
    int    dash_emitted;          /* a non-solid dash pattern is in force */
    double arrowhead;             /* Arrowheads[s]: s (fraction of width), 0 = auto */
    /* world->page transform */
    double ox, oy, sx, sy;
} Emit;

static double X(const Emit* e, double wx) { return e->ox + (wx) * e->sx; }
static double Y(const Emit* e, double wy) { return e->oy + (wy) * e->sy; }

static int gs_for_alpha(Emit* e, double a) {
    for (int i = 0; i < e->nalpha; i++)
        if (fabs(e->alphas[i] - a) < 1e-6) return i;
    if (e->nalpha < MAX_ALPHA) { e->alphas[e->nalpha] = a; return e->nalpha++; }
    return -1;
}

static void set_fill(Emit* e)   { buf_catf(e->c, "%.4f %.4f %.4f rg\n", e->r, e->g, e->b); }
static void set_stroke(Emit* e) {
    buf_catf(e->c, "%.4f %.4f %.4f RG\n", e->r, e->g, e->b);
    /* Dash pattern (Dashing/Dashed/Dotted...). A zero-length dash is a dot,
     * which only shows with round caps, so those patterns switch caps too. */
    if (e->ndash > 0) {
        int dots = 0;
        buf_cat(e->c, "[");
        for (int i = 0; i < e->ndash; i++) {
            buf_catf(e->c, i ? " %.3f" : "%.3f", e->dash[i]);
            if (e->dash[i] <= 0.0) dots = 1;
        }
        buf_catf(e->c, "] 0 d %d J\n", dots ? 1 : 0);
        e->dash_emitted = 1;
    } else if (e->dash_emitted) {
        buf_cat(e->c, "[] 0 d 0 J\n");
        e->dash_emitted = 0;
    }
}

/* Stroke width in points (Thickness was resolved against the plot width
 * when the directive was read, see apply_directive). */
static double stroke_w(const Emit* e, double plot_w) {
    (void)plot_w;
    double w = e->thickness > 0 ? e->thickness : 1.0;
    if (w < 0.4) w = 0.4;
    return w;
}

/* Emit a circle centred at page (cx,cy), radius rp, as four Beziers. */
static void path_circle(Emit* e, double cx, double cy, double rp) {
    double k = KAPPA * rp;
    buf_catf(e->c, "%.3f %.3f m\n", cx + rp, cy);
    buf_catf(e->c, "%.3f %.3f %.3f %.3f %.3f %.3f c\n", cx+rp, cy+k, cx+k, cy+rp, cx, cy+rp);
    buf_catf(e->c, "%.3f %.3f %.3f %.3f %.3f %.3f c\n", cx-k, cy+rp, cx-rp, cy+k, cx-rp, cy);
    buf_catf(e->c, "%.3f %.3f %.3f %.3f %.3f %.3f c\n", cx-rp, cy-k, cx-k, cy-rp, cx, cy-rp);
    buf_catf(e->c, "%.3f %.3f %.3f %.3f %.3f %.3f c\n", cx+k, cy-rp, cx+rp, cy-k, cx+rp, cy);
}

/* Escape a string for a PDF literal ( ). */
static void emit_pdf_string(Buf* c, const char* s) {
    buf_cat(c, "(");
    for (const char* p = s; *p; p++) {
        if (*p == '(' || *p == ')' || *p == '\\') { char t[3] = {'\\', *p, 0}; buf_cat(c, t); }
        else if (*p == '\n') buf_cat(c, "\\n");
        else if (*p == '\r') buf_cat(c, "\\r");
        else { char t[2] = { *p, 0 }; buf_cat(c, t); }
    }
    buf_cat(c, ")");
}

/* Helvetica advance widths (1/1000 em) for ASCII 32..126, from the AFM. */
static const short HELV_W[95] = {
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278,
    556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556,
    1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778,
    667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556,
    333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556,
    556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584
};

double graphics_helvetica_width(const char* s) {
    double w = 0;
    for (const unsigned char* p = (const unsigned char*)s; p && *p; p++)
        w += (*p >= 32 && *p <= 126) ? HELV_W[*p - 32] : 556;
    return w / 1000.0;
}

/* Text content -> a display string (caller frees), or NULL if unrenderable. */
static char* text_string(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_STRING) {
        size_t n = strlen(e->data.string) + 1;
        char* s = (char*)malloc(n); if (s) memcpy(s, e->data.string, n); return s;
    }
    char tmp[64];
    if (e->type == EXPR_INTEGER) { snprintf(tmp, sizeof(tmp), "%lld", (long long)e->data.integer); }
    else if (e->type == EXPR_REAL) { snprintf(tmp, sizeof(tmp), "%g", e->data.real); }
    else return expr_to_string_outputform((Expr*)e);   /* any expression: 1/2, 10^30, x + y (audit Text#1) */
    size_t n = strlen(tmp) + 1; char* s = (char*)malloc(n); if (s) memcpy(s, tmp, n); return s;
}

static int is_bezier(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, "BezierCurve") == 0;
}

/* The data-space vertices of an Arrow's curve: a point list, or a
 * BezierCurve[{p0, ..., pn}] sampled as composite Bezier segments of degree
 * min(3, n) sharing their end points (the default SplineDegree).  malloc'd
 * {x0, y0, x1, y1, ...}; NULL when there are fewer than two points. */
static double* arrow_data_points(const Expr* a, size_t* n_out) {
    *n_out = 0;
    const Expr* pts = is_bezier(a) && a->data.function.arg_count >= 1
                      ? a->data.function.args[0] : a;
    if (!head_is(pts, SYM_List)) return NULL;
    size_t np = pts->data.function.arg_count, k = 0;
    double* P = malloc(sizeof(double) * 2 * (np ? np : 1));
    for (size_t i = 0; i < np; i++) {
        double x, y;
        if (get_pt(pts->data.function.args[i], &x, &y)) { P[2 * k] = x; P[2 * k + 1] = y; k++; }
    }
    if (k < 2) { free(P); return NULL; }
    if (!is_bezier(a)) { *n_out = k; return P; }
    const int per = 32;                      /* samples per segment */
    size_t cap = (k / 1 + 1) * (size_t)per + 1;
    double* D = malloc(sizeof(double) * 2 * cap);
    size_t m = 0;
    D[0] = P[0]; D[1] = P[1]; m = 1;
    for (size_t s0 = 0; s0 + 1 < k; ) {
        size_t deg = k - 1 - s0 < 3 ? k - 1 - s0 : 3;
        double q[8];
        for (int j = 1; j <= per; j++) {
            double t = (double)j / per;
            for (size_t c = 0; c <= deg; c++) { q[2 * c] = P[2 * (s0 + c)]; q[2 * c + 1] = P[2 * (s0 + c) + 1]; }
            for (size_t r = deg; r > 0; r--)       /* de Casteljau */
                for (size_t c = 0; c < r; c++) {
                    q[2 * c] += t * (q[2 * c + 2] - q[2 * c]);
                    q[2 * c + 1] += t * (q[2 * c + 3] - q[2 * c + 1]);
                }
            D[2 * m] = q[0]; D[2 * m + 1] = q[1]; m++;
        }
        s0 += deg;
    }
    free(P);
    *n_out = m;
    return D;
}

/* Trim arc length s1 off the start and s2 off the end of the polyline
 * D[0 .. n) in place (Arrow's setback); returns the new vertex count, 0 when
 * the setbacks consume the whole line. */
static size_t polyline_setback(double* D, size_t n, double s1, double s2) {
    double total = 0.0;
    for (size_t i = 1; i < n; i++) total += hypot(D[2 * i] - D[2 * i - 2], D[2 * i + 1] - D[2 * i - 1]);
    if (s1 < 0.0) s1 = 0.0;
    if (s2 < 0.0) s2 = 0.0;
    if (s1 + s2 >= total) return 0;
    double lo = s1, hi = total - s2;
    double* out = malloc(sizeof(double) * 2 * (n + 2));
    size_t m = 0;
    double acc = 0.0;
    for (size_t i = 1; i < n; i++) {
        double ax = D[2 * i - 2], ay = D[2 * i - 1], bx = D[2 * i], by = D[2 * i + 1];
        double L = hypot(bx - ax, by - ay);
        double a0 = acc, a1 = acc + L;
        acc = a1;
        if (a1 < lo || a0 > hi || L <= 0.0) continue;
        double u0 = (lo > a0) ? (lo - a0) / L : 0.0;
        double u1 = (hi < a1) ? (hi - a0) / L : 1.0;
        if (m == 0) { out[0] = ax + u0 * (bx - ax); out[1] = ay + u0 * (by - ay); m = 1; }
        out[2 * m] = ax + u1 * (bx - ax); out[2 * m + 1] = ay + u1 * (by - ay); m++;
    }
    memcpy(D, out, sizeof(double) * 2 * m);
    free(out);
    return m;
}

static void draw_prim(Emit* e, const Expr* p, double plot_w);

/* A List is a directive scope, as in Mathematica: a colour, Thickness or
 * Dashing set inside {...} does not leak to the primitives after it. That
 * is what keeps Show[g1, g2]'s inputs, and a dashed curve among several,
 * from restyling each other. */
typedef struct {
    double r, g, b, opacity, thickness, point_size;
    double dash[GFX_MAX_DASH];
    int    ndash;
} StyleState;

static void style_save(const Emit* e, StyleState* s) {
    s->r = e->r; s->g = e->g; s->b = e->b; s->opacity = e->opacity;
    s->thickness = e->thickness; s->point_size = e->point_size;
    s->ndash = e->ndash; memcpy(s->dash, e->dash, sizeof(s->dash));
}

static void style_restore(Emit* e, const StyleState* s) {
    e->r = s->r; e->g = s->g; e->b = s->b; e->opacity = s->opacity;
    e->thickness = s->thickness; e->point_size = s->point_size;
    e->ndash = s->ndash; memcpy(e->dash, s->dash, sizeof(s->dash));
}

static void draw_list(Emit* e, const Expr* lst, double plot_w) {
    if (!head_is(lst, SYM_List)) return;
    StyleState saved;
    style_save(e, &saved);
    for (size_t i = 0; i < lst->data.function.arg_count; i++)
        draw_prim(e, lst->data.function.args[i], plot_w);
    style_restore(e, &saved);
}

/* Apply a style directive to the state. Returns 1 if `p` was one. */
static int apply_directive(Emit* e, const Expr* p, double plot_w) {
    double v;
    int nd;
    double dash[GFX_MAX_DASH];
    if (head_is(p, SYM_Directive)) {
        for (size_t i = 0; i < p->data.function.arg_count; i++)
            draw_prim(e, p->data.function.args[i], plot_w);   /* colours too */
        return 1;
    }
    if (gfx_thickness_pts(p, plot_w, &v))    { e->thickness = v;  return 1; }
    if (gfx_point_radius_pts(p, plot_w, &v)) { e->point_size = v; return 1; }
    if (gfx_dash_pts(p, plot_w, dash, GFX_MAX_DASH, &nd)) {
        e->ndash = nd; memcpy(e->dash, dash, sizeof(dash));
        return 1;
    }
    return 0;
}

static void draw_prim(Emit* e, const Expr* p, double plot_w) {
    if (!p) return;

    if (head_is(p, SYM_List)) { draw_list(e, p, plot_w); return; }

    /* Directives -------------------------------------------------------- */
    { double r, g, b, a;
      if (resolve_color(p, &r, &g, &b, &a)) {
          e->r = r; e->g = g; e->b = b;
          if (a < 1.0) e->opacity = a;    /* RGBColor's 4th arg sets opacity */
          return;
      } }
    if (head_is(p, SYM_Opacity) && p->data.function.arg_count >= 1) {
        double o; if (to_double(p->data.function.args[0], &o)) e->opacity = clip01(o);
        /* Opacity[a, color] sets the colour too (audit Opacity#1) */
        double r, g, b, a;
        if (p->data.function.arg_count >= 2 && resolve_color(p->data.function.args[1], &r, &g, &b, &a)) {
            e->r = r; e->g = g; e->b = b;
        }
        return;
    }
    if (apply_directive(e, p, plot_w)) return;   /* Thickness/PointSize/Dashing/Directive */
    if (head_is(p, SYM_Arrowheads) && p->data.function.arg_count >= 1) {
        double s; if (to_double(p->data.function.args[0], &s) && s >= 0) e->arrowhead = s;
        return;
    }

    /* Line -------------------------------------------------------------- */
    if (head_is(p, SYM_Line) && p->data.function.arg_count >= 1) {
        const Expr* pts = p->data.function.args[0];
        if (!head_is(pts, SYM_List)) return;
        set_stroke(e);
        buf_catf(e->c, "%.3f w\n", stroke_w(e, plot_w));
        int first = 1;
        for (size_t i = 0; i < pts->data.function.arg_count; i++) {
            double x, y;
            if (!get_pt(pts->data.function.args[i], &x, &y)) continue;
            buf_catf(e->c, "%.3f %.3f %s\n", X(e, x), Y(e, y), first ? "m" : "l");
            first = 0;
        }
        if (!first) buf_cat(e->c, "S\n");
        return;
    }

    /* Polygon ----------------------------------------------------------- */
    if (head_is(p, SYM_Polygon) && p->data.function.arg_count >= 1) {
        const Expr* pts = p->data.function.args[0];
        if (!head_is(pts, SYM_List)) return;
        int gsi = e->opacity < 1.0 ? gs_for_alpha(e, e->opacity) : -1;
        if (gsi >= 0) buf_catf(e->c, "q /GS%d gs\n", gsi);
        set_fill(e);
        int first = 1;
        for (size_t i = 0; i < pts->data.function.arg_count; i++) {
            double x, y;
            if (!get_pt(pts->data.function.args[i], &x, &y)) continue;
            buf_catf(e->c, "%.3f %.3f %s\n", X(e, x), Y(e, y), first ? "m" : "l");
            first = 0;
        }
        if (!first) buf_cat(e->c, "h f\n");
        if (gsi >= 0) buf_cat(e->c, "Q\n");
        return;
    }

    /* Disk / Circle ----------------------------------------------------- */
    if (head_is(p, SYM_Disk) || head_is(p, SYM_Circle)) {
        double cx = 0, cy = 0, rad = 1;     /* Circle[] is the unit circle */
        if (p->data.function.arg_count >= 1) get_pt(p->data.function.args[0], &cx, &cy);
        if (p->data.function.arg_count >= 2) to_double(p->data.function.args[1], &rad);
        double rp = rad * fabs(e->sx); /* radius in page units (x scale) */
        int filled = head_is(p, SYM_Disk);
        int gsi = (filled && e->opacity < 1.0) ? gs_for_alpha(e, e->opacity) : -1;
        if (gsi >= 0) buf_catf(e->c, "q /GS%d gs\n", gsi);
        if (filled) set_fill(e); else { set_stroke(e); buf_catf(e->c, "%.3f w\n", stroke_w(e, plot_w)); }
        path_circle(e, X(e, cx), Y(e, cy), rp);
        buf_cat(e->c, filled ? "f\n" : "S\n");
        if (gsi >= 0) buf_cat(e->c, "Q\n");
        return;
    }

    /* Point(s) ---------------------------------------------------------- */
    if (head_is(p, SYM_Point) && p->data.function.arg_count >= 1) {
        const Expr* a = p->data.function.args[0];
        double ps = e->point_size > 0 ? e->point_size : 0.008 * plot_w;
        if (ps < 1.0) ps = 1.0;
        set_fill(e);
        double x, y;
        if (get_pt(a, &x, &y)) { path_circle(e, X(e, x), Y(e, y), ps); buf_cat(e->c, "f\n"); return; }
        if (head_is(a, SYM_List))
            for (size_t i = 0; i < a->data.function.arg_count; i++)
                if (get_pt(a->data.function.args[i], &x, &y)) {
                    path_circle(e, X(e, x), Y(e, y), ps); buf_cat(e->c, "f\n");
                }
        return;
    }

    /* Rectangle --------------------------------------------------------- */
    if (head_is(p, SYM_Rectangle) && p->data.function.arg_count >= 2) {
        double x1, y1, x2, y2;
        if (!get_pt(p->data.function.args[0], &x1, &y1)
            || !get_pt(p->data.function.args[1], &x2, &y2)) return;
        int gsi = e->opacity < 1.0 ? gs_for_alpha(e, e->opacity) : -1;
        if (gsi >= 0) buf_catf(e->c, "q /GS%d gs\n", gsi);
        set_fill(e);
        double px = X(e, x1), py = Y(e, y1);
        buf_catf(e->c, "%.3f %.3f %.3f %.3f re f\n", px, py, X(e, x2) - px, Y(e, y2) - py);
        if (gsi >= 0) buf_cat(e->c, "Q\n");
        return;
    }

    /* Arrow[BezierCurve[pts]] and the setback forms Arrow[pts, s] /
     * Arrow[pts, {s1, s2}] (audit Arrow#2/#3): reduced to a plain
     * Arrow[polyline] in data coordinates, which the branch below draws. */
    if (head_is(p, SYM_Arrow) && p->data.function.arg_count >= 1
        && (p->data.function.arg_count == 2 || is_bezier(p->data.function.args[0]))) {
        size_t n = 0;
        double* D = arrow_data_points(p->data.function.args[0], &n);
        if (!D) return;
        if (p->data.function.arg_count == 2) {
            const Expr* sb = p->data.function.args[1];
            double s1 = 0.0, s2 = 0.0;
            if (head_is(sb, SYM_List) && sb->data.function.arg_count == 2) {
                to_double(sb->data.function.args[0], &s1);
                to_double(sb->data.function.args[1], &s2);
            } else {
                to_double(sb, &s1);
                s2 = s1;
            }
            n = polyline_setback(D, n, s1, s2);
        }
        if (n >= 2) {
            Expr** pts = malloc(sizeof(Expr*) * n);
            for (size_t i = 0; i < n; i++)
                pts[i] = expr_new_function(expr_new_symbol(SYM_List),
                                           (Expr*[]){ expr_new_real(D[2 * i]), expr_new_real(D[2 * i + 1]) }, 2);
            Expr* one = expr_new_function(expr_new_symbol(SYM_Arrow),
                (Expr*[]){ expr_new_function(expr_new_symbol(SYM_List), pts, n) }, 1);
            free(pts);
            draw_prim(e, one, plot_w);
            expr_free(one);
        }
        free(D);
        return;
    }

    /* Arrow[{line1, line2, ...}]: one arrow per point list (audit Arrow#1). */
    if (head_is(p, SYM_Arrow) && p->data.function.arg_count >= 1
        && head_is(p->data.function.args[0], SYM_List)
        && p->data.function.args[0]->data.function.arg_count > 0
        && head_is(p->data.function.args[0]->data.function.args[0], SYM_List)
        && p->data.function.args[0]->data.function.args[0]->data.function.arg_count > 0
        && head_is(p->data.function.args[0]->data.function.args[0]->data.function.args[0], SYM_List)) {
        const Expr* lines = p->data.function.args[0];
        for (size_t i = 0; i < lines->data.function.arg_count; i++) {
            Expr* one = expr_new_function(expr_new_symbol(SYM_Arrow),
                                          (Expr*[]){ expr_copy(lines->data.function.args[i]) }, 1);
            draw_prim(e, one, plot_w);
            expr_free(one);
        }
        return;
    }

    /* Arrow ------------------------------------------------------------- */
    if (head_is(p, SYM_Arrow) && p->data.function.arg_count >= 1) {
        const Expr* pts = p->data.function.args[0];
        if (!head_is(pts, SYM_List) || pts->data.function.arg_count < 2) return;
        /* Page-space vertices first, so the shaft can stop at the head's base
         * (a butt-capped stroke run to the tip pokes out past the point). */
        size_t np = pts->data.function.arg_count, k = 0;
        double* P = (double*)malloc(sizeof(double) * 2 * np);
        if (!P) return;
        for (size_t i = 0; i < np; i++) {
            double x, y;
            if (!get_pt(pts->data.function.args[i], &x, &y)) continue;
            P[2 * k] = X(e, x); P[2 * k + 1] = Y(e, y); k++;
        }
        if (k < 2) { free(P); return; }
        double lx = P[2 * (k - 1)], ly = P[2 * (k - 1) + 1];
        double px = P[2 * (k - 2)], py = P[2 * (k - 2) + 1];
        /* Solid arrowhead on the final segment. Arrowheads[s] fixes its length
         * at s times the plot width; otherwise it scales with the final segment
         * (capped), so a short arrow gets a small head -- a fixed head swamped
         * the many short chevrons of a dashed StreamPlot. */
        double dx = lx - px, dy = ly - py, len = sqrt(dx*dx + dy*dy);
        double hl = 0, hw = 0, ux = 0, uy = 0, bx = lx, by = ly;
        if (len > 1e-6) {
            if (e->arrowhead > 0) { hl = e->arrowhead * plot_w; hw = hl * 0.42; }
            else {
                hl = len * 0.55;
                if (hl > 8.0) hl = 8.0;   /* cap: long arrows keep the ~8pt head */
                hw = hl * 0.38;
            }
            ux = dx/len; uy = dy/len;
            bx = lx - ux*hl; by = ly - uy*hl;
        }
        set_stroke(e);
        buf_catf(e->c, "%.3f w\n", stroke_w(e, plot_w));
        for (size_t i = 0; i + 1 < k; i++)
            buf_catf(e->c, "%.3f %.3f %s\n", P[2 * i], P[2 * i + 1], i == 0 ? "m" : "l");
        /* End the shaft inside the head (a little past its base), unless the
         * head is longer than the last segment. */
        if (hl > 0 && hl < len) buf_catf(e->c, "%.3f %.3f l S\n", lx - ux*hl*0.8, ly - uy*hl*0.8);
        else if (hl > 0) buf_cat(e->c, "S\n");
        else buf_catf(e->c, "%.3f %.3f l S\n", lx, ly);
        if (hl > 0) {
            set_fill(e);
            buf_catf(e->c, "%.3f %.3f m %.3f %.3f l %.3f %.3f l h f\n",
                     lx, ly, bx - uy*hw, by + ux*hw, bx + uy*hw, by - ux*hw);
        }
        free(P);
        return;
    }

    /* Text -------------------------------------------------------------- */
    if (head_is(p, SYM_Text) && p->data.function.arg_count >= 2) {
        double x, y;
        if (!get_pt(p->data.function.args[1], &x, &y)) return;
        const Expr* body = p->data.function.args[0];
        double fs = 10.0;
        double tr = e->r, tg = e->g, tb = e->b;
        /* Style[s, n | FontSize -> n | colour, ...]: size and colour. */
        if (head_is(body, SYM_Style) && body->data.function.arg_count >= 1) {
            for (size_t i = 1; i < body->data.function.arg_count; i++) {
                const Expr* d = body->data.function.args[i];
                double v, a;
                if (to_double(d, &v) && v > 0) fs = v;
                else if (head_is(d, SYM_Rule) && d->data.function.arg_count == 2
                         && d->data.function.args[0]->type == EXPR_SYMBOL
                         && d->data.function.args[0]->data.symbol.name == SYM_FontSize
                         && to_double(d->data.function.args[1], &v) && v > 0) fs = v;
                else resolve_color(d, &tr, &tg, &tb, &a);
            }
            body = body->data.function.args[0];
        }
        char* s = text_string(body);
        if (!s) return;
        /* Offset {ox, oy}: the point of the text box at pos, in box-relative
         * coordinates from -1 (left/bottom) to 1; {0, 0} centres. */
        double ox = 0, oy = 0;
        if (p->data.function.arg_count >= 3) get_pt(p->data.function.args[2], &ox, &oy);
        double tw = graphics_helvetica_width(s) * fs, th = 0.70 * fs;  /* cap height */
        double tx = X(e, x) - 0.5 * (1.0 + ox) * tw;
        double ty = Y(e, y) - 0.5 * (1.0 + oy) * th;
        buf_catf(e->c, "%.4f %.4f %.4f rg\n", tr, tg, tb);
        buf_cat(e->c, "BT /F1 ");
        buf_catf(e->c, "%.1f Tf %.3f %.3f Td ", fs, tx, ty);
        emit_pdf_string(e->c, s);
        buf_cat(e->c, " Tj ET\n");
        e->used_text = 1;
        free(s);
        return;
    }
}

/* Axis frame + ticks + numeric labels, drawn in page space. */
static void draw_axes_frame(Emit* e, const Range* r, double rx, double ry,
                            double rw, double rh) {
    /* Frame box. */
    buf_cat(e->c, "0.2 0.2 0.2 RG\n0.8 w\n");
    buf_catf(e->c, "%.3f %.3f %.3f %.3f re S\n", rx, ry, rw, rh);

    double xstep = nice_step(r->xmax - r->xmin, 6);
    double ystep = nice_step(r->ymax - r->ymin, 6);
    double tick = 5.0; /* tick length in points */

    /* X ticks + labels along the bottom. */
    double xv = ceil(r->xmin / xstep) * xstep;
    for (; xv <= r->xmax + xstep * 1e-6; xv += xstep) {
        double px = X(e, xv);
        buf_catf(e->c, "%.3f %.3f m %.3f %.3f l S\n", px, ry, px, ry + tick);
        buf_catf(e->c, "%.3f %.3f m %.3f %.3f l S\n", px, ry + rh, px, ry + rh - tick);
        char lbl[32]; fmt_tick(lbl, sizeof(lbl), xv, xstep);
        buf_cat(e->c, "0 0 0 rg\nBT /F1 9 Tf ");
        buf_catf(e->c, "%.3f %.3f Td ", px - 3.0 * (double)strlen(lbl), ry - 12.0);
        emit_pdf_string(e->c, lbl);
        buf_cat(e->c, " Tj ET\n0.2 0.2 0.2 RG\n");
        e->used_text = 1;
    }
    /* Y ticks + labels along the left. */
    double yv = ceil(r->ymin / ystep) * ystep;
    for (; yv <= r->ymax + ystep * 1e-6; yv += ystep) {
        double py = Y(e, yv);
        buf_catf(e->c, "%.3f %.3f m %.3f %.3f l S\n", rx, py, rx + tick, py);
        buf_catf(e->c, "%.3f %.3f m %.3f %.3f l S\n", rx + rw, py, rx + rw - tick, py);
        char lbl[32]; fmt_tick(lbl, sizeof(lbl), yv, ystep);
        buf_cat(e->c, "0 0 0 rg\nBT /F1 9 Tf ");
        buf_catf(e->c, "%.3f %.3f Td ", rx - 6.0 * (double)strlen(lbl) - 4.0, py - 3.0);
        emit_pdf_string(e->c, lbl);
        buf_cat(e->c, " Tj ET\n0.2 0.2 0.2 RG\n");
        e->used_text = 1;
    }
}

/* ------------------------------------------ labels, legend, style opts ---- */

/* Display text for a label option value (PlotLabel, AxesLabel entries,
 * legend labels): a String verbatim, Style[x, ...] by its content, None or
 * an empty value as NULL, anything else in its printed form (so
 * AxesLabel -> {x, y} reads "x" and "y"). Caller frees. */
static char* label_string(const Expr* v) {
    if (!v) return NULL;
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) return NULL;
    if (v->type == EXPR_STRING) {
        if (!v->data.string[0]) return NULL;
        size_t n = strlen(v->data.string) + 1;
        char* s = (char*)malloc(n); if (s) memcpy(s, v->data.string, n); return s;
    }
    /* Style[x, ...]: compared by name, since Style has no SYM_ constant. */
    if (v->type == EXPR_FUNCTION && v->data.function.arg_count >= 1
        && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_Style)
        return label_string(v->data.function.args[0]);
    return expr_to_string((Expr*)v);
}

/* Approximate Helvetica advance: half the font size per character. */
static double text_w(const char* s, double fs) { return 0.5 * fs * (double)strlen(s); }

/* Black text with its baseline-left at page (x, y). */
static void emit_label(Emit* e, double x, double y, double fs, const char* s) {
    buf_catf(e->c, "0 0 0 rg\nBT /F1 %.1f Tf %.3f %.3f Td ", fs, x, y);
    emit_pdf_string(e->c, s);
    buf_cat(e->c, " Tj ET\n");
    e->used_text = 1;
}

/* The decorations drawn outside the plot region, and the margin each needs. */
typedef struct {
    char* plot_label;               /* PlotLabel, centred above the plot     */
    char* xlabel, *ylabel;          /* AxesLabel -> {x, y} (or just x)       */
    const Expr* legend;             /* $PlotLegendData[{colour, label}, ...] */
    double extra_top, extra_right;  /* margins they need, in points          */
} Deco;

static void deco_parse(const Expr* g, int draw_axes, Deco* d) {
    memset(d, 0, sizeof(*d));
    const Expr* v;
    if ((v = find_option(g, SYM_PlotLabel))) d->plot_label = label_string(v);
    if (draw_axes && (v = find_option(g, SYM_AxesLabel))) {
        if (head_is(v, SYM_List) && v->data.function.arg_count == 2) {
            d->xlabel = label_string(v->data.function.args[0]);
            d->ylabel = label_string(v->data.function.args[1]);
        } else {
            d->xlabel = label_string(v);     /* a single label names the x axis */
        }
    }
    for (size_t i = 1; i < g->data.function.arg_count; i++)
        if (head_is(g->data.function.args[i], SYM_PlotLegendData)
            && g->data.function.args[i]->data.function.arg_count > 0)
            d->legend = g->data.function.args[i];

    if (d->plot_label) d->extra_top += 18.0;
    if (d->ylabel)     d->extra_top += 12.0;
    if (d->xlabel)     d->extra_right += text_w(d->xlabel, 10.0) + 8.0;
    if (d->legend) {
        double widest = 0.0;
        for (size_t i = 0; i < d->legend->data.function.arg_count; i++) {
            const Expr* ent = d->legend->data.function.args[i];
            if (!head_is(ent, SYM_List) || ent->data.function.arg_count < 2) continue;
            char* s = label_string(ent->data.function.args[1]);
            if (s) { double w = text_w(s, 9.0); if (w > widest) widest = w; free(s); }
        }
        d->extra_right += 12.0 + 22.0 + widest + 8.0;   /* gap, swatch, text, pad */
    }
}

static void deco_free(Deco* d) { free(d->plot_label); free(d->xlabel); free(d->ylabel); }

/* Draw the decorations around the plot region [rx, ry, rw, rh] of a W x H page. */
static void deco_draw(Emit* e, const Deco* d, double W, double H,
                      double rx, double ry, double rw, double rh) {
    if (d->plot_label)
        emit_label(e, 0.5 * W - 0.5 * text_w(d->plot_label, 11.0), H - 16.0, 11.0, d->plot_label);
    if (d->ylabel) emit_label(e, rx, ry + rh + 5.0, 10.0, d->ylabel);
    if (d->xlabel) emit_label(e, rx + rw + 5.0, ry - 3.0, 10.0, d->xlabel);
    if (d->legend) {
        double lx = rx + rw + 12.0 + (d->xlabel ? text_w(d->xlabel, 10.0) + 8.0 : 0.0);
        double ly = ry + rh - 10.0;
        for (size_t i = 0; i < d->legend->data.function.arg_count; i++, ly -= 14.0) {
            const Expr* ent = d->legend->data.function.args[i];
            if (!head_is(ent, SYM_List) || ent->data.function.arg_count < 2) continue;
            double r = 0, g = 0, b = 0, a = 1;
            if (!resolve_color(ent->data.function.args[0], &r, &g, &b, &a)) { r = 0.368; g = 0.507; b = 0.71; }
            buf_catf(e->c, "%.4f %.4f %.4f RG 1.5 w %.3f %.3f m %.3f %.3f l S\n",
                     r, g, b, lx, ly + 3.0, lx + 18.0, ly + 3.0);
            char* s = label_string(ent->data.function.args[1]);
            if (s) { emit_label(e, lx + 22.0, ly, 9.0, s); free(s); }
        }
    }
}

/* Apply a style spec without opening a scope: a List's members all apply
 * (so PlotStyle -> {{Red, Thick}} styles the first curve with both). */
static void apply_style(Emit* e, const Expr* s, double plot_w) {
    if (head_is(s, SYM_List)) {
        for (size_t i = 0; i < s->data.function.arg_count; i++)
            apply_style(e, s->data.function.args[i], plot_w);
        return;
    }
    draw_prim(e, s, plot_w);
}

/* Draw Prolog/Epilog content in its own scope, starting from black with
 * default sizes (Mathematica's defaults for these options), so neither the
 * plot's style nor the epilog's own directives leak. */
static void draw_extra(Emit* e, const Expr* p, double plot_w) {
    if (!p) return;
    StyleState saved;
    style_save(e, &saved);
    e->r = e->g = e->b = 0.0; e->opacity = 1.0;
    e->thickness = 0.0; e->point_size = 0.0; e->ndash = 0;
    draw_prim(e, p, plot_w);
    style_restore(e, &saved);
}

/* ------------------------------------------------------- PDF assembly ----- */

int graphics_export_pdf(const Expr* g, const char* path) {
    if (!g || g->type != EXPR_FUNCTION || g->data.function.arg_count < 1) return 0;
    if (!head_is(g, SYM_Graphics)) return 0;   /* 2D only; Graphics3D unsupported */

    const Expr* prims = g->data.function.args[0];

    Opts o; parse_opts(g, &o);

    /* Resolve the plot range. */
    Range r;
    if (o.have_range) {
        r = o.range;
    } else {
        r.xmin = r.ymin = 1e300; r.xmax = r.ymax = -1e300;
        bbox_walk(prims, &r);
        if (r.xmin > r.xmax) { r.xmin = -1; r.xmax = 1; }
        if (r.ymin > r.ymax) { r.ymin = -1; r.ymax = 1; }
        double xpad = (r.xmax - r.xmin) * 0.02, ypad = (r.ymax - r.ymin) * 0.04;
        if (xpad <= 0) xpad = 1;
        if (ypad <= 0) ypad = 1;
        r.xmin -= xpad; r.xmax += xpad; r.ymin -= ypad; r.ymax += ypad;
        /* an axis PlotRange fixed by itself keeps its range */
        if (o.fix_x) { r.xmin = o.range.xmin; r.xmax = o.range.xmax; }
        if (o.fix_y) { r.ymin = o.range.ymin; r.ymax = o.range.ymax; }
    }
    double dw = r.xmax - r.xmin, dh = r.ymax - r.ymin;
    if (dw <= 0) dw = 1;
    if (dh <= 0) dh = 1;

    int draw_axes = o.frame || o.axes;   /* Plot defaults to Axes->True */

    /* Page + plot region. */
    double W = o.width, H = o.height;
    double mL = draw_axes ? 44.0 : 8.0, mR = 12.0;
    double mT = 12.0, mB = draw_axes ? 30.0 : 8.0;
    Deco deco; deco_parse(g, draw_axes, &deco);
    mT += deco.extra_top; mR += deco.extra_right;
    if (o.equal_aspect && !o.size_pair) {
        /* Width fixed, height follows the data: no letterboxing. */
        double rw0 = W - mL - mR;
        if (rw0 < 20) rw0 = 20;
        H = rw0 * (dh / dw) + mT + mB;
        if (H > 4.0 * W) H = 4.0 * W;
    }
    double rx = mL, ry = mB, rw = W - mL - mR, rh = H - mT - mB;
    if (rw < 20) rw = 20;
    if (rh < 20) rh = 20;
    if (o.equal_aspect) {
        /* Equal scale: shrink the longer side of the plot region and centre. */
        double sc = rw / dw < rh / dh ? rw / dw : rh / dh;
        double nw = dw * sc, nh = dh * sc;
        rx += (rw - nw) / 2; ry += (rh - nh) / 2; rw = nw; rh = nh;
    }

    /* Build the content stream. */
    Buf content; buf_init(&content);
    Emit e;
    memset(&e, 0, sizeof(e));
    e.c = &content; e.opacity = 1.0; e.thickness = 0; e.point_size = 0;
    e.r = 0.368; e.g = 0.507; e.b = 0.71; /* Mathematica default line blue */
    e.sx = rw / dw; e.sy = rh / dh;
    e.ox = rx - r.xmin * e.sx; e.oy = ry - r.ymin * e.sy;

    /* Background fill (page). */
    if (o.have_bg)
        buf_catf(&content, "%.4f %.4f %.4f rg 0 0 %.3f %.3f re f\n", o.bg_r, o.bg_g, o.bg_b, W, H);

    /* Clip the primitives to the plot region so nothing spills into margins.
     * Prolog draws beneath the plot and Epilog over it; PlotStyle sets the
     * starting style of the plot's own primitives (a single-curve Plot or
     * ListPlot draws its curve in it; a List of styles is per curve, and the
     * multi-curve builders already bake those into the primitives). */
    buf_catf(&content, "q %.3f %.3f %.3f %.3f re W n\n", rx, ry, rw, rh);
    draw_extra(&e, find_option(g, SYM_Prolog), rw);
    {
        StyleState saved;
        style_save(&e, &saved);
        const Expr* ps = find_option(g, SYM_PlotStyle);
        if (head_is(ps, SYM_List))      /* several: baked per curve (audit Directive#1) */
            ps = ps->data.function.arg_count == 1 ? ps->data.function.args[0] : NULL;
        if (ps) apply_style(&e, ps, rw);
        draw_prim(&e, prims, rw);
        style_restore(&e, &saved);
    }
    draw_extra(&e, find_option(g, SYM_Epilog), rw);
    buf_cat(&content, "Q\n");
    e.dash_emitted = 0;        /* Q restored the solid dash of the outer state */

    if (draw_axes) draw_axes_frame(&e, &r, rx, ry, rw, rh);
    deco_draw(&e, &deco, W, H, rx, ry, rw, rh);
    deco_free(&deco);

    /* ---- Assemble the PDF objects. --------------------------------------
     * 1 Catalog, 2 Pages, 3 Page, 4 Font, 5..(4+nalpha) ExtGState,
     * last = Contents. */
    int nobj = 4 + e.nalpha + 1;
    int content_obj = nobj;                 /* last object number */
    long* off = (long*)calloc((size_t)nobj + 1, sizeof(long));
    if (!off) { buf_free(&content); return 0; }

    Buf pdf; buf_init(&pdf);
    buf_cat(&pdf, "%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");

    #define OBJ(n) do { off[n] = (long)pdf.len; buf_catf(&pdf, "%d 0 obj\n", (n)); } while (0)

    OBJ(1); buf_cat(&pdf, "<< /Type /Catalog /Pages 2 0 R >>\nendobj\n");
    OBJ(2); buf_cat(&pdf, "<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n");

    OBJ(3);
    buf_catf(&pdf, "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %.2f %.2f]\n", W, H);
    buf_cat(&pdf, "   /Resources << /Font << /F1 4 0 R >>");
    if (e.nalpha > 0) {
        buf_cat(&pdf, " /ExtGState <<");
        for (int i = 0; i < e.nalpha; i++) buf_catf(&pdf, " /GS%d %d 0 R", i, 5 + i);
        buf_cat(&pdf, " >>");
    }
    buf_catf(&pdf, " >>\n   /Contents %d 0 R >>\nendobj\n", content_obj);

    OBJ(4);
    buf_cat(&pdf, "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>\nendobj\n");

    for (int i = 0; i < e.nalpha; i++) {
        OBJ(5 + i);
        buf_catf(&pdf, "<< /Type /ExtGState /ca %.4f /CA %.4f >>\nendobj\n",
                 e.alphas[i], e.alphas[i]);
    }

    OBJ(content_obj);
    buf_catf(&pdf, "<< /Length %zu >>\nstream\n", content.len);
    buf_cat(&pdf, content.p ? content.p : "");
    buf_cat(&pdf, "endstream\nendobj\n");

    long xref = (long)pdf.len;
    buf_catf(&pdf, "xref\n0 %d\n", nobj + 1);
    buf_cat(&pdf, "0000000000 65535 f \n");
    for (int n = 1; n <= nobj; n++) buf_catf(&pdf, "%010ld 00000 n \n", off[n]);
    buf_catf(&pdf, "trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%ld\n%%%%EOF\n",
             nobj + 1, xref);

    #undef OBJ

    /* Write it out. */
    FILE* f = fopen(path, "wb");
    int ok = 0;
    if (f) {
        ok = (fwrite(pdf.p, 1, pdf.len, f) == pdf.len);
        fclose(f);
    }
    free(off);
    buf_free(&content);
    buf_free(&pdf);
    return ok;
}
