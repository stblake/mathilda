/*
 * graphics_json.c
 *
 * Convert a Mathilda Graphics[...] expression to a Plotly JSON string
 * suitable for sending through the NDJSON pipe protocol to the notebook
 * frontend.
 *
 * The Graphics Expr produced by Plot[] looks like:
 *
 *   Graphics[
 *     List[
 *       Opacity[0.3],
 *       Polygon[List[List[x,y], ...]],
 *       RGBColor[r, g, b],
 *       Line[List[List[x,y], ...]],
 *       ...  (more curves repeat the pattern)
 *     ],
 *     Rule[Axes, True],
 *     Rule[AspectRatio, 0.618034],
 *     Rule[PlotStyle, RGBColor[r,g,b]],
 *     $PlotResample[...]
 *   ]
 *
 * GraphPlot[] instead emits node-link diagrams built from Line (edges),
 * Disk (vertices), and Text (labels). When Disk or Text primitives are
 * present the converter switches to "diagram mode": vertices become marker
 * points, labels become annotations, and the layout uses an equal-aspect
 * (scaleanchor) square with hidden axes -- so a graph draws as a graph, not
 * as an XY function plot.
 *
 * Output JSON (Plotly format):
 *
 *   {
 *     "data": [
 *       {"type":"scatter","x":[...],"y":[...],"mode":"lines",
 *        "line":{"color":"rgba(51,102,204,1.0)","width":1.5}},
 *       ...
 *     ],
 *     "layout": { ... }
 *   }
 */

#include "graphics_json.h"
#include "sym_names.h"
#include "numeric.h"
#include "plot_common.h"
#include "graphics_options.h"
#include "print.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* -----------------------------------------------------------------------
 * Dynamic string buffer
 * --------------------------------------------------------------------- */

typedef struct {
    char*  buf;
    size_t len;
    size_t cap;
} Buf;

static int buf_init(Buf* b, size_t initial) {
    b->buf = malloc(initial);
    if (!b->buf) return 0;
    b->buf[0] = '\0';
    b->len = 0;
    b->cap = initial;
    return 1;
}

static int buf_grow(Buf* b, size_t need) {
    if (b->len + need + 1 <= b->cap) return 1;
    size_t new_cap = (b->cap + need) * 2;
    char* p = realloc(b->buf, new_cap);
    if (!p) return 0;
    b->buf = p;
    b->cap = new_cap;
    return 1;
}

static int buf_cat(Buf* b, const char* s) {
    size_t n = strlen(s);
    if (!buf_grow(b, n)) return 0;
    memcpy(b->buf + b->len, s, n + 1);
    b->len += n;
    return 1;
}

/* Append a double value — use %g to keep it compact. Snap sub-noise
 * magnitudes to 0 so floating-point dust (e.g. sin(pi) ~ 1e-16) does not
 * blow up an auto-ranged axis. */
static int buf_catd(Buf* b, double v) {
    char tmp[64];
    if (fabs(v) < 1e-12) v = 0.0;
    snprintf(tmp, sizeof(tmp), "%.7g", v);
    return buf_cat(b, tmp);
}

static void buf_free(Buf* b) { free(b->buf); b->buf = NULL; b->len = b->cap = 0; }

/* -----------------------------------------------------------------------
 * Expr helpers
 * --------------------------------------------------------------------- */

static int head_is(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

static int expr_to_double(const Expr* e, double* out) {
    if (!e) return 0;
    if (e->type == EXPR_REAL)    { *out = e->data.real;               return 1; }
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer;    return 1; }
    if (e->type == EXPR_BIGINT)  { *out = numeric_mpz_to_double(e->data.bigint);  return 1; }
    return 0;
}


/* -----------------------------------------------------------------------
 * Coordinate-list serialiser
 * Appends "[x1,x2,...]" or "[y1,y2,...]" to buf from
 * List[List[x,y], ...] using component index (0=x, 1=y).
 * --------------------------------------------------------------------- */

static int append_coord_array(Buf* b, const Expr* pts, int component) {
    if (!head_is(pts, SYM_List)) return 0;
    buf_cat(b, "[");
    int first = 1;
    for (size_t i = 0; i < pts->data.function.arg_count; i++) {
        const Expr* pair = pts->data.function.args[i];
        if (!head_is(pair, SYM_List) || pair->data.function.arg_count < 2) continue;
        double v;
        if (!expr_to_double(pair->data.function.args[component], &v)) continue;
        if (!first) buf_cat(b, ",");
        buf_catd(b, v);
        first = 0;
    }
    return buf_cat(b, "]");
}

/* -----------------------------------------------------------------------
 * rgba() string helper
 * --------------------------------------------------------------------- */

static void rgba_str(char* out, size_t outsz, double r, double g, double b, double a) {
    int ri = (int)(r * 255.0 + 0.5);
    int gi = (int)(g * 255.0 + 0.5);
    int bi = (int)(b * 255.0 + 0.5);
    if (ri < 0) ri = 0;
    if (ri > 255) ri = 255;
    if (gi < 0) gi = 0;
    if (gi > 255) gi = 255;
    if (bi < 0) bi = 0;
    if (bi > 255) bi = 255;
    snprintf(out, outsz, "rgba(%d,%d,%d,%.3f)", ri, gi, bi, a);
}

/* -----------------------------------------------------------------------
 * Color resolution — mirrors render.c's resolve_color() so the JSON
 * output is consistent with the Raylib renderer for all four color forms.
 * Returns 1 and writes (r,g,b,a) in [0,1] on success; 0 otherwise.
 * --------------------------------------------------------------------- */

static double clip01(double v) { return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v); }

static int resolve_color_rgb(const Expr* e,
                              double* r_out, double* g_out,
                              double* b_out, double* a_out) {
    if (!e || e->type != EXPR_FUNCTION
        || !e->data.function.head
        || e->data.function.head->type != EXPR_SYMBOL)
        return 0;

    const char*   h    = e->data.function.head->data.symbol.name;
    const Expr**  args = (const Expr**)e->data.function.args;
    size_t        n    = e->data.function.arg_count;
    double r = 0, g = 0, b = 0, a = 1;

    if (h == SYM_RGBColor) {
        if (n < 3) return 0;
        if (!expr_to_double(args[0], &r) ||
            !expr_to_double(args[1], &g) ||
            !expr_to_double(args[2], &b)) return 0;
        if (n >= 4) expr_to_double(args[3], &a);

    } else if (h == SYM_GrayLevel) {
        if (n < 1) return 0;
        double lv = 0;
        if (!expr_to_double(args[0], &lv)) return 0;
        r = g = b = lv;
        if (n >= 2) expr_to_double(args[1], &a);

    } else if (h == SYM_Hue) {
        /* Hue[h], Hue[h,s,v], Hue[h,s,v,a] — HSB/HSV to RGB. */
        double hh = 0, s = 1, v = 1;
        if (n >= 1) expr_to_double(args[0], &hh);
        if (n >= 3) { expr_to_double(args[1], &s); expr_to_double(args[2], &v); }
        if (n >= 4) expr_to_double(args[3], &a);
        hh = hh - floor(hh);
        s = clip01(s); v = clip01(v);
        if (s <= 0.0) {
            r = g = b = v;
        } else {
            double hh6 = hh * 6.0;
            int   qi   = (int)floor(hh6);
            double f   = hh6 - qi;
            double p   = v * (1.0 - s);
            double q_  = v * (1.0 - f * s);
            double t_  = v * (1.0 - (1.0 - f) * s);
            switch (((qi % 6) + 6) % 6) {
                case 0: r = v;  g = t_; b = p;  break;
                case 1: r = q_; g = v;  b = p;  break;
                case 2: r = p;  g = v;  b = t_; break;
                case 3: r = p;  g = q_; b = v;  break;
                case 4: r = t_; g = p;  b = v;  break;
                default: r = v; g = p;  b = q_; break;
            }
        }

    } else if (h == SYM_CMYKColor) {
        /* CMYKColor[c,m,y], [c,m,y,k], [c,m,y,k,a], or list form. */
        const Expr** ca = args;
        size_t cn = n;
        if (cn == 1 && args[0] && args[0]->type == EXPR_FUNCTION
            && args[0]->data.function.head->type == EXPR_SYMBOL
            && args[0]->data.function.head->data.symbol.name == SYM_List) {
            cn = args[0]->data.function.arg_count;
            ca = (const Expr**)args[0]->data.function.args;
        }
        double c = 0, m = 0, y = 0, k = 0;
        if (cn >= 3) { expr_to_double(ca[0], &c); expr_to_double(ca[1], &m); expr_to_double(ca[2], &y); }
        if (cn >= 4) expr_to_double(ca[3], &k);
        if (cn >= 5) expr_to_double(ca[4], &a);
        double w = 1.0 - clip01(k);
        r = (1.0 - clip01(c)) * w;
        g = (1.0 - clip01(m)) * w;
        b = (1.0 - clip01(y)) * w;
        a = clip01(a);

    } else {
        return 0;
    }

    *r_out = clip01(r); *g_out = clip01(g);
    *b_out = clip01(b); *a_out = clip01(a);
    return 1;
}

/* -----------------------------------------------------------------------
 * Geometry helpers shared by 2D primitives
 * --------------------------------------------------------------------- */

/* Extract {cx, cy} from a 2-element List; defaults to {0,0}. */
static int get_center(const Expr* e, double* cx, double* cy) {
    *cx = 0; *cy = 0;
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return 0;
    return expr_to_double(e->data.function.args[0], cx)
        && expr_to_double(e->data.function.args[1], cy);
}

/* Parse Disk[]/Disk[{cx,cy}]/Disk[{cx,cy},r] — same defaults as render.c. */
static int disk_params(const Expr* e, double* cx, double* cy, double* r) {
    size_t n = e->data.function.arg_count;
    *cx = 0; *cy = 0; *r = 1;
    if (n >= 1 && !get_center(e->data.function.args[0], cx, cy)) return 0;
    if (n >= 2 && !expr_to_double(e->data.function.args[1], r)) return 0;
    return 1;
}

/* Append a Plotly scatter trace representing a circle/disk approximated by
 * NSEG segments. is_filled=1 → Disk (filled), 0 → Circle (outline). */
#define DISK_NSEG 64
static void append_disk_trace(Buf* b, double cx, double cy, double r,
                               double col_r, double col_g, double col_b,
                               double opacity, int is_filled, int* first_trace) {
    char color_str[64];
    rgba_str(color_str, sizeof(color_str), col_r, col_g, col_b, 1.0);

    if (!(*first_trace)) buf_cat(b, ",");
    *first_trace = 0;

    buf_cat(b, "{\"type\":\"scatter\",\"mode\":\"lines\",");
    if (is_filled) {
        char fill_str[64];
        rgba_str(fill_str, sizeof(fill_str), col_r, col_g, col_b, opacity);
        buf_cat(b, "\"fill\":\"toself\",\"fillcolor\":\"");
        buf_cat(b, fill_str);
        buf_cat(b, "\",");
    }
    buf_cat(b, "\"x\":[");
    for (int i = 0; i <= DISK_NSEG; i++) {
        double angle = 2.0 * M_PI * i / DISK_NSEG;
        if (i) buf_cat(b, ",");
        buf_catd(b, cx + r * cos(angle));
    }
    buf_cat(b, "],\"y\":[");
    for (int i = 0; i <= DISK_NSEG; i++) {
        double angle = 2.0 * M_PI * i / DISK_NSEG;
        if (i) buf_cat(b, ",");
        buf_catd(b, cy + r * sin(angle));
    }
    buf_cat(b, "],\"line\":{\"color\":\"");
    buf_cat(b, color_str);
    buf_cat(b, "\",\"width\":");
    buf_cat(b, is_filled ? "0" : "1.5");
    buf_cat(b, "},\"showlegend\":false}");
}

/* -----------------------------------------------------------------------
 * 2D drawing state (shared across the recursive primitive walker)
 * --------------------------------------------------------------------- */

typedef struct {
    Buf*   buf;
    double cur_r, cur_g, cur_b;
    double cur_opacity;
    int    first_trace;
    double cur_width;                 /* line width in px (Thickness)       */
    int    cur_ndash;                 /* dash pattern length, 0 = solid     */
    double cur_dash[GFX_MAX_DASH];    /* alternating on/off lengths in px   */
} State2D;

/* Nominal plot width (px) used to resolve relative Thickness/Dashing. */
#define JSON_PLOT_W 500.0

/* Apply a style directive (colour, Opacity, Directive[...], Thickness,
 * AbsoluteThickness, Thick/Thin, Dashing/Dashed/Dotted/DotDashed) to the
 * running state. Returns 1 when `p` was such a directive. */
static int apply_style_2d(State2D* s, const Expr* p) {
    if (!p) return 0;
    double r, g_c, b, a, v;
    if (resolve_color_rgb(p, &r, &g_c, &b, &a)) {
        s->cur_r = r; s->cur_g = g_c; s->cur_b = b;
        return 1;
    }
    if (head_is(p, SYM_Directive)) {
        for (size_t i = 0; i < p->data.function.arg_count; i++)
            apply_style_2d(s, p->data.function.args[i]);
        return 1;
    }
    if (gfx_thickness_pts(p, JSON_PLOT_W, &v)) {
        s->cur_width = v < 0.5 ? 0.5 : v;
        return 1;
    }
    int nd;
    double d[GFX_MAX_DASH];
    if (gfx_dash_pts(p, JSON_PLOT_W, d, GFX_MAX_DASH, &nd)) {
        s->cur_ndash = nd;
        for (int i = 0; i < nd; i++) s->cur_dash[i] = d[i] < 0.5 ? 0.5 : d[i];
        return 1;
    }
    return 0;
}

/* Append `"width":w` and, when dashed, `,"dash":"a,b,..."` for a line. */
static void cat_line_style(State2D* s, Buf* b) {
    char t[64];
    snprintf(t, sizeof(t), "\"width\":%.3g", s->cur_width);
    buf_cat(b, t);
    if (s->cur_ndash > 0) {
        buf_cat(b, ",\"dash\":\"");
        for (int i = 0; i < s->cur_ndash; i++) {
            snprintf(t, sizeof(t), "%s%.3g", i ? "," : "", s->cur_dash[i]);
            buf_cat(b, t);
        }
        buf_cat(b, "\"");
    }
}

/* Forward declaration for mutual recursion (List recurses into draw_prim_2d). */
static void draw_prim_2d(State2D* s, const Expr* p);

static void draw_prim_list_2d(State2D* s, const Expr* lst) {
    if (!head_is(lst, SYM_List)) return;
    /* A List is a directive scope (as in the reference and render.c): styles
     * set inside {...} do not leak past it. */
    State2D saved = *s;
    for (size_t i = 0; i < lst->data.function.arg_count; i++)
        draw_prim_2d(s, lst->data.function.args[i]);
    s->cur_r = saved.cur_r; s->cur_g = saved.cur_g; s->cur_b = saved.cur_b;
    s->cur_opacity = saved.cur_opacity; s->cur_width = saved.cur_width;
    s->cur_ndash = saved.cur_ndash;
    memcpy(s->cur_dash, saved.cur_dash, sizeof(s->cur_dash));
}

static void draw_prim_2d(State2D* s, const Expr* p) {
    if (!p) return;

    /* ----- Nested List — recurse (handles Table[{color,prim},...]) --- */
    if (head_is(p, SYM_List)) {
        draw_prim_list_2d(s, p);
        return;
    }

    /* ----- Style directives: colour, Directive[...], Thickness, Dashing --- */
    if (apply_style_2d(s, p)) return;

    /* ----- Opacity[n] — update fill opacity ----------------------- */
    if (head_is(p, SYM_Opacity) && p->data.function.arg_count >= 1) {
        double op;
        if (expr_to_double(p->data.function.args[0], &op))
            s->cur_opacity = op;
        double r, g_c, b, a;          /* Opacity[a, color] sets the colour too */
        if (p->data.function.arg_count >= 2
            && resolve_color_rgb(p->data.function.args[1], &r, &g_c, &b, &a)) {
            s->cur_r = r; s->cur_g = g_c; s->cur_b = b;
        }
        return;
    }

    /* ----- Line[List[pts...]] — line trace ----------------------- */
    if (head_is(p, SYM_Line) && p->data.function.arg_count >= 1) {
        const Expr* pts = p->data.function.args[0];
        if (!head_is(pts, SYM_List)) return;

        char color_str[64];
        rgba_str(color_str, sizeof(color_str), s->cur_r, s->cur_g, s->cur_b, 1.0);

        if (!s->first_trace) buf_cat(s->buf, ",");
        s->first_trace = 0;

        buf_cat(s->buf, "{\"type\":\"scatter\",\"mode\":\"lines\",");
        buf_cat(s->buf, "\"x\":");
        append_coord_array(s->buf, pts, 0);
        buf_cat(s->buf, ",\"y\":");
        append_coord_array(s->buf, pts, 1);
        buf_cat(s->buf, ",\"line\":{\"color\":\"");
        buf_cat(s->buf, color_str);
        buf_cat(s->buf, "\",");
        cat_line_style(s, s->buf);
        buf_cat(s->buf, "},\"showlegend\":false}");
        return;
    }

    /* ----- Polygon[List[pts...]] — filled area ------------------- */
    if (head_is(p, SYM_Polygon) && p->data.function.arg_count >= 1) {
        const Expr* pts = p->data.function.args[0];
        if (!head_is(pts, SYM_List)) return;

        char fill_str[64];
        rgba_str(fill_str, sizeof(fill_str), s->cur_r, s->cur_g, s->cur_b, s->cur_opacity);

        if (!s->first_trace) buf_cat(s->buf, ",");
        s->first_trace = 0;

        buf_cat(s->buf, "{\"type\":\"scatter\",\"mode\":\"lines\",");
        buf_cat(s->buf, "\"fill\":\"toself\",\"fillcolor\":\"");
        buf_cat(s->buf, fill_str);
        buf_cat(s->buf, "\",\"x\":");
        append_coord_array(s->buf, pts, 0);
        buf_cat(s->buf, ",\"y\":");
        append_coord_array(s->buf, pts, 1);
        buf_cat(s->buf, ",\"line\":{\"color\":\"transparent\"},\"showlegend\":false}");
        return;
    }

    /* ----- Disk[{cx,cy}, r] / Circle[{cx,cy}, r] ---------------- */
    if ((head_is(p, SYM_Disk) || head_is(p, SYM_Circle))
            && p->data.function.arg_count <= 2) {
        double cx, cy, r;
        if (disk_params(p, &cx, &cy, &r)) {
            int is_filled = head_is(p, SYM_Disk);
            append_disk_trace(s->buf, cx, cy, r,
                              s->cur_r, s->cur_g, s->cur_b,
                              s->cur_opacity, is_filled, &s->first_trace);
        }
        return;
    }

    /* ----- Point[{x,y}] / Point[{{x1,y1},...}] — markers -------- */
    if (head_is(p, SYM_Point) && p->data.function.arg_count >= 1) {
        const Expr* arg = p->data.function.args[0];
        if (!head_is(arg, SYM_List)) return;

        char color_str[64];
        rgba_str(color_str, sizeof(color_str), s->cur_r, s->cur_g, s->cur_b, 1.0);

        /* Discriminate: {x,y} with numeric elements is a single point;
         * otherwise treat as a list of points. */
        double px, py;
        if (get_center(arg, &px, &py)) {
            if (!s->first_trace) buf_cat(s->buf, ",");
            s->first_trace = 0;
            buf_cat(s->buf, "{\"type\":\"scatter\",\"mode\":\"markers\",");
            char pt_buf[256];
            snprintf(pt_buf, sizeof(pt_buf),
                     "\"x\":[%.10g],\"y\":[%.10g],"
                     "\"marker\":{\"color\":\"%s\",\"size\":6},"
                     "\"showlegend\":false}",
                     px, py, color_str);
            buf_cat(s->buf, pt_buf);
        } else {
            /* list of points */
            if (!s->first_trace) buf_cat(s->buf, ",");
            s->first_trace = 0;
            buf_cat(s->buf, "{\"type\":\"scatter\",\"mode\":\"markers\",\"x\":[");
            int fp = 1;
            for (size_t k = 0; k < arg->data.function.arg_count; k++) {
                double qx, qy;
                if (!get_center(arg->data.function.args[k], &qx, &qy)) continue;
                if (!fp) buf_cat(s->buf, ",");
                fp = 0; buf_catd(s->buf, qx);
            }
            buf_cat(s->buf, "],\"y\":["); fp = 1;
            for (size_t k = 0; k < arg->data.function.arg_count; k++) {
                double qx, qy;
                if (!get_center(arg->data.function.args[k], &qx, &qy)) continue;
                if (!fp) buf_cat(s->buf, ",");
                fp = 0; buf_catd(s->buf, qy);
            }
            char ms[128];
            snprintf(ms, sizeof(ms),
                     "],\"marker\":{\"color\":\"%s\",\"size\":6},"
                     "\"showlegend\":false}", color_str);
            buf_cat(s->buf, ms);
        }
        return;
    }

    /* ----- Rectangle[{x1,y1}, {x2,y2}] — filled box ------------- */
    if (head_is(p, SYM_Rectangle) && p->data.function.arg_count >= 2) {
        double x1, y1, x2, y2;
        if (get_center(p->data.function.args[0], &x1, &y1)
                && get_center(p->data.function.args[1], &x2, &y2)) {
            char fill_str[64];
            rgba_str(fill_str, sizeof(fill_str), s->cur_r, s->cur_g, s->cur_b, s->cur_opacity);
            char col_str[64];
            rgba_str(col_str, sizeof(col_str), s->cur_r, s->cur_g, s->cur_b, 1.0);
            if (!s->first_trace) buf_cat(s->buf, ",");
            s->first_trace = 0;
            char rect_buf[512];
            snprintf(rect_buf, sizeof(rect_buf),
                     "{\"type\":\"scatter\",\"mode\":\"lines\","
                     "\"fill\":\"toself\",\"fillcolor\":\"%s\","
                     "\"x\":[%.10g,%.10g,%.10g,%.10g,%.10g],"
                     "\"y\":[%.10g,%.10g,%.10g,%.10g,%.10g],"
                     "\"line\":{\"color\":\"%s\",\"width\":0},"
                     "\"showlegend\":false}",
                     fill_str,
                     x1, x2, x2, x1, x1,
                     y1, y1, y2, y2, y1,
                     col_str);
            buf_cat(s->buf, rect_buf);
        }
        return;
    }

    /* All other primitives (Rule, $PlotResample, etc.) — skip. */
}

/* -----------------------------------------------------------------------
 * Main converter
 * --------------------------------------------------------------------- */

/* -----------------------------------------------------------------------
 * Graphics option readers (PlotLabel, AxesLabel, PlotRange, Frame,
 * ImageSize, AspectRatio, PlotStyle)
 * --------------------------------------------------------------------- */

/* The value of option `sym` among Graphics' trailing Rule/RuleDelayed
 * arguments (last one wins), or NULL. */
static const Expr* json_find_option(const Expr* g, const char* sym) {
    const Expr* found = NULL;
    for (size_t i = 1; i < g->data.function.arg_count; i++) {
        const Expr* o = g->data.function.args[i];
        if (!(head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed))
            || o->data.function.arg_count != 2) continue;
        const Expr* l = o->data.function.args[0];
        if (l->type == EXPR_SYMBOL && l->data.symbol.name == sym)
            found = o->data.function.args[1];
    }
    return found;
}

static int is_sym(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}

/* Append `s` as a JSON string literal (with quotes). */
static void buf_cat_json_str(Buf* b, const char* s) {
    buf_cat(b, "\"");
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        char t[8];
        if (c == '"')       buf_cat(b, "\\\"");
        else if (c == '\\') buf_cat(b, "\\\\");
        else if (c == '\n') buf_cat(b, "\\n");
        else if (c == '\t') buf_cat(b, "\\t");
        else if (c < 0x20)  { snprintf(t, sizeof(t), "\\u%04x", c); buf_cat(b, t); }
        else { t[0] = (char)c; t[1] = 0; buf_cat(b, t); }
    }
    buf_cat(b, "\"");
}

/* Label text of a PlotLabel/AxesLabel entry: a String verbatim, None/Null/
 * Automatic => NULL (no label), anything else its InputForm. Caller frees
 * the result with free(). */
static char* label_text(const Expr* e) {
    if (!e || is_sym(e, SYM_None) || is_sym(e, SYM_Automatic)) return NULL;
    if (e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, "Null") == 0) return NULL;
    if (e->type == EXPR_STRING) {
        size_t n = strlen(e->data.string);
        char* r = malloc(n + 1);
        if (r) memcpy(r, e->data.string, n + 1);
        return r;
    }
    return expr_to_string((Expr*)e);
}


/* PlotRange -> {ymin,ymax} | {{xmin,xmax},{ymin,ymax}} (Automatic/All and
 * non-numeric entries leave that axis auto-ranged). */
static void parse_plot_range(const Expr* pr, int* has_x, double* xr,
                             int* has_y, double* yr) {
    /* the shared resolver: s, {ymin, ymax}, per-axis {min, max} or s */
    bool fx[2];
    double lo[2], hi[2];
    *has_x = *has_y = 0;
    if (!gfx_plot_range_fixed_axes(pr, 2, fx, lo, hi)) return;
    if (fx[0]) { *has_x = 1; xr[0] = lo[0]; xr[1] = hi[0]; }
    if (fx[1]) { *has_y = 1; yr[0] = lo[1]; yr[1] = hi[1]; }
}

/* True unless the Frame value is False/None (any True entry in a per-edge
 * spec counts). */
static int frame_on(const Expr* f) {
    if (!f) return 0;
    if (is_sym(f, SYM_True)) return 1;
    if (head_is(f, SYM_List)) {
        for (size_t i = 0; i < f->data.function.arg_count; i++)
            if (frame_on(f->data.function.args[i])) return 1;
    }
    return 0;
}

/* ImageSize -> pixel width/height (0 = unspecified). */
static void parse_image_size(const Expr* v, double* w, double* h) {
    *w = *h = 0;
    if (!v) return;
    double a, b;
    if (v->type == EXPR_SYMBOL) {
        const char* n = v->data.symbol.name;
        if (n == SYM_Tiny) *w = 90; else if (n == SYM_Small) *w = 180;
        else if (n == SYM_Medium) *w = 360; else if (n == SYM_Large) *w = 576;
    } else if (expr_to_double(v, &a)) {
        if (a > 0) *w = a;
    } else if (head_is(v, SYM_List) && v->data.function.arg_count == 2) {
        if (expr_to_double(v->data.function.args[0], &a) && a > 0) *w = a;
        if (expr_to_double(v->data.function.args[1], &b) && b > 0) *h = b;
    }
}

/* Aspect mode of the Graphics: 0 default (absent), 1 Automatic, 2 None,
 * 3 Full, 4 numeric (ratio in *ratio). */
enum { ASPECT_ABSENT = 0, ASPECT_AUTOMATIC, ASPECT_NONE, ASPECT_FULL, ASPECT_NUMERIC };
static int parse_aspect(const Expr* g, double* ratio) {
    const Expr* r = json_find_option(g, SYM_AspectRatio);
    *ratio = 0;
    if (!r) return ASPECT_ABSENT;
    if (is_sym(r, SYM_Automatic)) return ASPECT_AUTOMATIC;
    if (is_sym(r, SYM_None)) return ASPECT_NONE;
    if (is_sym(r, SYM_Full)) return ASPECT_FULL;
    if (expr_to_double(r, ratio) && *ratio > 0) return ASPECT_NUMERIC;
    return ASPECT_ABSENT;
}

/* Append an axis object: `"xaxis":{...}`. `label` may be NULL. */
static void cat_axis(Buf* b, const char* key, const char* label, int has_range,
                     const double* range, int frame, int anchor) {
    buf_cat(b, "\""); buf_cat(b, key); buf_cat(b, "\":{\"showgrid\":true,");
    if (frame)
        buf_cat(b, "\"zeroline\":false,\"showline\":true,\"mirror\":true,"
                   "\"linecolor\":\"#444\",\"ticks\":\"outside\"");
    else
        buf_cat(b, "\"zeroline\":true,\"zerolinecolor\":\"#aaa\",\"zerolinewidth\":1");
    if (has_range) {
        buf_cat(b, ",\"range\":["); buf_catd(b, range[0]);
        buf_cat(b, ","); buf_catd(b, range[1]); buf_cat(b, "]");
    }
    if (label) { buf_cat(b, ",\"title\":{\"text\":"); buf_cat_json_str(b, label); buf_cat(b, "}"); }
    if (anchor) buf_cat(b, ",\"scaleanchor\":\"x\",\"scaleratio\":1");
    buf_cat(b, "}");
}

/* Initial style of the plot's own primitives from PlotStyle (a single style,
 * or a one-element list), mirroring render.c's apply_plot_style: with several
 * styles each curve's own is already baked into the primitives. */
static void apply_plot_style_option(State2D* st, const Expr* ps) {
    if (!ps) return;
    if (head_is(ps, SYM_List)) {
        if (ps->data.function.arg_count != 1) return;
        ps = ps->data.function.args[0];
    }
    apply_style_2d(st, ps);
}

char* graphics_to_plotly_json(const Expr* g) {
    if (!g || !head_is(g, SYM_Graphics) || g->data.function.arg_count < 1)
        return NULL;

    /* The first argument is the primitive list.  A single primitive
     * (Graphics[Line[...]], Graphics[Circle[]]) is a list of one: it was
     * rejected, so the notebook drew nothing for it. */
    const Expr* prim_list = g->data.function.args[0];
    if (!head_is(prim_list, SYM_List)) {
        size_t ga = g->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * ga);
        Expr* one[1] = { expr_copy((Expr*)prim_list) };
        a[0] = expr_new_function(expr_new_symbol(SYM_List), one, 1);
        for (size_t i = 1; i < ga; i++) a[i] = expr_copy(g->data.function.args[i]);
        Expr* g2 = expr_new_function(expr_copy(g->data.function.head), a, ga);
        free(a);
        char* r = graphics_to_plotly_json(g2);
        expr_free(g2);
        return r;
    }

    size_t n = prim_list->data.function.arg_count;

    /* Diagram mode: a node-link picture (GraphPlot) rather than a function
     * plot. Signalled by the presence of Disk (vertices) or Text (labels),
     * which Plot[] never emits. */
    int diagram_mode = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* p = prim_list->data.function.args[i];
        if (head_is(p, SYM_Disk) || head_is(p, SYM_Text)) { diagram_mode = 1; break; }
    }

    Buf data_buf, anno_buf;
    if (!buf_init(&data_buf, 65536)) return NULL;
    if (!buf_init(&anno_buf, 4096)) { buf_free(&data_buf); return NULL; }
    buf_cat(&anno_buf, "[");

    State2D state = {
        .buf         = &data_buf,
        .cur_r       = 0.2, .cur_g = 0.4, .cur_b = 0.8, /* Mathematica default blue */
        .cur_opacity = 0.3,
        .first_trace = 1,
        .cur_width   = 1.5,
    };
    apply_plot_style_option(&state, json_find_option(g, SYM_PlotStyle));

    buf_cat(&data_buf, "[");
    draw_prim_list_2d(&state, prim_list);
    buf_cat(&data_buf, "]");
    buf_cat(&anno_buf, "]");

    /* Build the layout object. */
    char meta[128] = "";
    Buf layout;
    if (!buf_init(&layout, 1024)) { buf_free(&data_buf); buf_free(&anno_buf); return NULL; }
    if (diagram_mode) {
        /* Square, axis-free canvas with equal x/y scaling so a circular
         * vertex layout stays circular -- unless AspectRatio -> None asks
         * for no constraint at all. */
        double dratio;
        int dasp = parse_aspect(g, &dratio);
        buf_cat(&layout,
            "{\"xaxis\":{\"visible\":false,\"showgrid\":false,\"zeroline\":false},"
            "\"yaxis\":{\"visible\":false,\"showgrid\":false,\"zeroline\":false");
        if (dasp != ASPECT_NONE)
            buf_cat(&layout, ",\"scaleanchor\":\"x\",\"scaleratio\":1");
        buf_cat(&layout, "},"
            "\"margin\":{\"l\":20,\"r\":20,\"t\":20,\"b\":20},"
            "\"height\":400,\"showlegend\":false,"
            "\"plot_bgcolor\":\"#fff\",\"paper_bgcolor\":\"#fff\",");
        buf_cat(&layout, "\"annotations\":");
        buf_cat(&layout, anno_buf.buf);
        buf_cat(&layout, "}");
    } else {
        double ratio, xr[2] = {0, 0}, yr[2] = {0, 0}, iw, ih;
        int aspect = parse_aspect(g, &ratio);
        int has_x, has_y;
        const Expr* prv = json_find_option(g, SYM_PlotRange);
        parse_plot_range(prv, &has_x, xr, &has_y, yr);
        int frame = frame_on(json_find_option(g, SYM_Frame));
        parse_image_size(json_find_option(g, SYM_ImageSize), &iw, &ih);

        char* title = label_text(json_find_option(g, SYM_PlotLabel));
        char* xlab = NULL; char* ylab = NULL;
        const Expr* al = json_find_option(g, SYM_AxesLabel);
        const Expr* fl = json_find_option(g, SYM_FrameLabel);
        const Expr* lab = frame && fl && !is_sym(fl, SYM_None) ? fl : al;
        if (head_is(lab, SYM_List) && lab->data.function.arg_count == 2) {
            const Expr* l0 = lab->data.function.args[0];
            const Expr* l1 = lab->data.function.args[1];
            /* FrameLabel may be {{bottom,top},{left,right}}: take the first. */
            if (head_is(l0, SYM_List) && l0->data.function.arg_count >= 1) l0 = l0->data.function.args[0];
            if (head_is(l1, SYM_List) && l1->data.function.arg_count >= 1) l1 = l1->data.function.args[0];
            xlab = label_text(l0); ylab = label_text(l1);
        } else if (lab && !head_is(lab, SYM_List)) {
            ylab = label_text(lab);     /* a single AxesLabel labels the y axis */
        }

        double height = 350;
        if (ih > 0) height = ih;
        else if (iw > 0 && aspect == ASPECT_NUMERIC) height = iw * ratio;
        int tm = title ? 50 : 20, bm = xlab ? 65 : 50, lm = ylab ? 65 : 50;

        buf_cat(&layout, "{");
        cat_axis(&layout, "xaxis", xlab, has_x, xr, frame, 0);
        buf_cat(&layout, ",");
        /* Only Automatic locks equal x/y unit length; a numeric ratio, Full
         * and None impose no scale lock. */
        cat_axis(&layout, "yaxis", ylab, has_y, yr, frame, aspect == ASPECT_AUTOMATIC);
        char t[160];
        snprintf(t, sizeof(t), ",\"margin\":{\"l\":%d,\"r\":20,\"t\":%d,\"b\":%d},\"height\":%.0f",
                 lm, tm, bm, height);
        buf_cat(&layout, t);
        if (iw > 0) { snprintf(t, sizeof(t), ",\"width\":%.0f", iw); buf_cat(&layout, t); }
        if (title) {
            buf_cat(&layout, ",\"title\":{\"text\":");
            buf_cat_json_str(&layout, title);
            buf_cat(&layout, "}");
        }
        buf_cat(&layout, ",\"plot_bgcolor\":\"#fff\",\"paper_bgcolor\":\"#fff\"}");

        /* Additive "meta" block for front ends: the requested aspect. */
        const char* amode = aspect == ASPECT_AUTOMATIC ? "automatic"
            : aspect == ASPECT_NONE ? "none" : aspect == ASPECT_FULL ? "full"
            : aspect == ASPECT_NUMERIC ? "ratio" : "default";
        int mn = snprintf(meta, sizeof(meta), ",\"meta\":{\"aspect\":\"%s\"", amode);
        if (aspect == ASPECT_NUMERIC)
            mn += snprintf(meta + mn, sizeof(meta) - (size_t)mn, ",\"aspectratio\":%.6g", ratio);
        if (frame)
            mn += snprintf(meta + mn, sizeof(meta) - (size_t)mn, ",\"frame\":true");
        snprintf(meta + mn, sizeof(meta) - (size_t)mn, "}");
        free(title); free(xlab); free(ylab);
    }

    /* Assemble the final JSON object. */
    Buf out;
    if (!buf_init(&out, data_buf.len + layout.len + 256)) {
        buf_free(&data_buf); buf_free(&anno_buf); buf_free(&layout);
        return NULL;
    }
    buf_cat(&out, "{\"data\":");
    buf_cat(&out, data_buf.buf);
    buf_cat(&out, ",\"layout\":");
    buf_cat(&out, layout.buf);
    buf_cat(&out, meta);
    buf_cat(&out, "}");

    buf_free(&data_buf);
    buf_free(&anno_buf);
    buf_free(&layout);
    return out.buf; /* caller frees */
}

/* -----------------------------------------------------------------------
 * 3D coordinate helpers
 * --------------------------------------------------------------------- */

/* Emit ONE scatter3d trace from the accumulated line buffers and reset them.
 * Segments are separated inside the arrays by JSON null, so the whole wireframe
 * is a single trace — a Plot3D mesh is ~1,000 grid segments, and one trace each
 * was enough separate WebGL objects to hang the front end. No-op when empty. */
static void flush_line_trace(Buf* data_buf, int* first_trace,
                             Buf* lx, Buf* ly, Buf* lz, size_t* lpts,
                             double r, double g, double b) {
    if (*lpts == 0) return;
    buf_cat(lx, "]"); buf_cat(ly, "]"); buf_cat(lz, "]");
    char cs[72];
    rgba_str(cs, sizeof(cs), r, g, b, 1.0);
    if (!*first_trace) buf_cat(data_buf, ",");
    *first_trace = 0;
    buf_cat(data_buf, "{\"type\":\"scatter3d\",\"mode\":\"lines\",\"x\":");
    buf_cat(data_buf, lx->buf);
    buf_cat(data_buf, ",\"y\":"); buf_cat(data_buf, ly->buf);
    buf_cat(data_buf, ",\"z\":"); buf_cat(data_buf, lz->buf);
    buf_cat(data_buf, ",\"line\":{\"color\":\""); buf_cat(data_buf, cs);
    buf_cat(data_buf, "\",\"width\":3},\"showlegend\":false}");
    buf_free(lx); buf_free(ly); buf_free(lz);
    buf_init(lx, 65536); buf_init(ly, 65536); buf_init(lz, 65536);
    buf_cat(lx, "["); buf_cat(ly, "["); buf_cat(lz, "[");
    *lpts = 0;
}

/* -----------------------------------------------------------------------
 * graphics3d_to_plotly_json
 *
 * Converts a Graphics3D[...] (Plot3D, ParametricPlot3D, Show, or written by
 * hand) into Plotly scatter3d traces (Line -> one wireframe trace per colour,
 * Point -> markers) and ONE mesh3d trace (every Polygon, fan-triangulated,
 * colour per triangle in facecolor).
 *
 * The primitive tree is walked the way the renderers walk it: a List is a
 * directive scope (the colour/opacity set inside it ends with it),
 * Directive[...] applies each of its directives, Line and Polygon accept one
 * coordinate list or a list of them, and a coordinate may be any numeric
 * expression (1/2, Sqrt[3]/2, an MPFR real) -- gfx_coerce_double, the
 * coercion every other graphics path uses.  A polygon's triangle indices
 * are computed from the vertices actually appended for it, so they are
 * always in range (issue #209).
 * --------------------------------------------------------------------- */

typedef struct {
    Buf* data;                 /* the "data" array being built */
    int first_trace;
    /* the shared mesh3d trace */
    Buf mx, my, mz, mi, mj, mk, mfc;
    size_t mesh_vcount, mesh_qcount;
    double mesh_opacity;
    /* the current wireframe block (one colour) */
    Buf lx, ly, lz;
    size_t lpts;
    double lr, lg, lb;
    /* the current style */
    double r, g, b, opacity;
} Json3D;

/* A 3D point from {x, y, z} with any numeric coordinates. */
static int j3_point(const Expr* vp, double* x, double* y, double* z) {
    return head_is(vp, SYM_List) && vp->data.function.arg_count == 3
        && gfx_coerce_double(vp->data.function.args[0], x)
        && gfx_coerce_double(vp->data.function.args[1], y)
        && gfx_coerce_double(vp->data.function.args[2], z);
}

/* True when `e` is a list of coordinate lists ({{x,y,z}, ...}) rather than a
 * list of such lists (several lines / polygons in one primitive). */
static int j3_is_point_list(const Expr* e) {
    if (!head_is(e, SYM_List) || e->data.function.arg_count == 0) return 0;
    const Expr* f = e->data.function.args[0];
    return head_is(f, SYM_List) && f->data.function.arg_count > 0
        && !head_is(f->data.function.args[0], SYM_List);
}

static void j3_flush_lines(Json3D* st) {
    flush_line_trace(st->data, &st->first_trace, &st->lx, &st->ly, &st->lz, &st->lpts,
                     st->lr, st->lg, st->lb);
}

static void j3_line(Json3D* st, const Expr* pts) {
    if (!j3_is_point_list(pts)) {
        if (head_is(pts, SYM_List))
            for (size_t i = 0; i < pts->data.function.arg_count; i++)
                j3_line(st, pts->data.function.args[i]);
        return;
    }
    if (st->lpts > 0 && (st->lr != st->r || st->lg != st->g || st->lb != st->b))
        j3_flush_lines(st);             /* a block is one colour */
    int started = 0;
    for (size_t vi = 0; vi < pts->data.function.arg_count; vi++) {
        double vx, vy, vz;
        if (!j3_point(pts->data.function.args[vi], &vx, &vy, &vz)) continue;
        if (st->lpts == 0) {
            st->lr = st->r; st->lg = st->g; st->lb = st->b;
        } else {
            buf_cat(&st->lx, ","); buf_cat(&st->ly, ","); buf_cat(&st->lz, ",");
            if (!started) {           /* break from the previous segment */
                buf_cat(&st->lx, "null,"); buf_cat(&st->ly, "null,"); buf_cat(&st->lz, "null,");
                st->lpts++;
            }
        }
        started = 1;
        buf_catd(&st->lx, vx); buf_catd(&st->ly, vy); buf_catd(&st->lz, vz);
        st->lpts++;
    }
}

static void j3_polygon(Json3D* st, const Expr* pts) {
    if (!j3_is_point_list(pts)) {
        if (head_is(pts, SYM_List))
            for (size_t i = 0; i < pts->data.function.arg_count; i++)
                j3_polygon(st, pts->data.function.args[i]);
        return;
    }
    size_t nv = pts->data.function.arg_count;
    double* xyz = malloc(sizeof(double) * 3 * nv);
    size_t m = 0;
    for (size_t vi = 0; vi < nv; vi++)
        if (j3_point(pts->data.function.args[vi], &xyz[3 * m], &xyz[3 * m + 1], &xyz[3 * m + 2])) m++;
    if (m >= 3) {
        size_t base = st->mesh_vcount;          /* this polygon's first vertex */
        for (size_t k = 0; k < m; k++) {
            if (st->mesh_vcount > 0) { buf_cat(&st->mx, ","); buf_cat(&st->my, ","); buf_cat(&st->mz, ","); }
            buf_catd(&st->mx, xyz[3 * k]); buf_catd(&st->my, xyz[3 * k + 1]); buf_catd(&st->mz, xyz[3 * k + 2]);
            st->mesh_vcount++;
        }
        char fcbuf[72];
        rgba_str(fcbuf, sizeof(fcbuf), st->r, st->g, st->b, 1.0);
        for (size_t k = 1; k + 1 < m; k++) {     /* fan (0, k, k+1) */
            if (st->mesh_qcount > 0) {
                buf_cat(&st->mi, ","); buf_cat(&st->mj, ","); buf_cat(&st->mk, ",");
                buf_cat(&st->mfc, ",");
            }
            char ibuf[32];
            snprintf(ibuf, sizeof(ibuf), "%lu", (unsigned long)base);           buf_cat(&st->mi, ibuf);
            snprintf(ibuf, sizeof(ibuf), "%lu", (unsigned long)(base + k));     buf_cat(&st->mj, ibuf);
            snprintf(ibuf, sizeof(ibuf), "%lu", (unsigned long)(base + k + 1)); buf_cat(&st->mk, ibuf);
            buf_cat(&st->mfc, "\""); buf_cat(&st->mfc, fcbuf); buf_cat(&st->mfc, "\"");
            st->mesh_qcount++;
        }
        st->mesh_opacity = st->opacity;
    }
    free(xyz);
}

/* Point[{x,y,z}] / Point[{{x,y,z}, ...}]: one markers trace. */
static void j3_points(Json3D* st, const Expr* pts) {
    Buf x, y, z;
    buf_init(&x, 256); buf_init(&y, 256); buf_init(&z, 256);
    buf_cat(&x, "["); buf_cat(&y, "["); buf_cat(&z, "[");
    size_t n = 0;
    double vx, vy, vz;
    if (j3_point(pts, &vx, &vy, &vz)) {
        buf_catd(&x, vx); buf_catd(&y, vy); buf_catd(&z, vz);
        n = 1;
    } else if (head_is(pts, SYM_List)) {
        for (size_t i = 0; i < pts->data.function.arg_count; i++) {
            if (!j3_point(pts->data.function.args[i], &vx, &vy, &vz)) continue;
            if (n) { buf_cat(&x, ","); buf_cat(&y, ","); buf_cat(&z, ","); }
            buf_catd(&x, vx); buf_catd(&y, vy); buf_catd(&z, vz);
            n++;
        }
    }
    if (n) {
        buf_cat(&x, "]"); buf_cat(&y, "]"); buf_cat(&z, "]");
        char cs[72];
        rgba_str(cs, sizeof(cs), st->r, st->g, st->b, 1.0);
        if (!st->first_trace) buf_cat(st->data, ",");
        st->first_trace = 0;
        buf_cat(st->data, "{\"type\":\"scatter3d\",\"mode\":\"markers\",\"x\":");
        buf_cat(st->data, x.buf);
        buf_cat(st->data, ",\"y\":"); buf_cat(st->data, y.buf);
        buf_cat(st->data, ",\"z\":"); buf_cat(st->data, z.buf);
        buf_cat(st->data, ",\"marker\":{\"color\":\""); buf_cat(st->data, cs);
        buf_cat(st->data, "\",\"size\":3},\"showlegend\":false}");
    }
    buf_free(&x); buf_free(&y); buf_free(&z);
}

static void j3_walk(Json3D* st, const Expr* p);

/* A directive: a colour, Opacity, or Directive[...] of them.  True if `p`
 * was one. */
static int j3_directive(Json3D* st, const Expr* p) {
    double r, g_c, b, a;
    if (resolve_color_rgb(p, &r, &g_c, &b, &a)) {
        st->r = r; st->g = g_c; st->b = b;
        return 1;
    }
    if (head_is(p, SYM_Opacity) && p->data.function.arg_count >= 1) {
        double op;
        if (gfx_coerce_double(p->data.function.args[0], &op)) st->opacity = op;
        return 1;
    }
    if (head_is(p, SYM_Directive)) {
        for (size_t i = 0; i < p->data.function.arg_count; i++)
            j3_directive(st, p->data.function.args[i]);
        return 1;
    }
    return 0;
}

static void j3_walk(Json3D* st, const Expr* p) {
    if (!p || p->type != EXPR_FUNCTION) return;
    if (head_is(p, SYM_List)) {
        /* a directive scope: what is set inside it ends with it */
        double r = st->r, g = st->g, b = st->b, op = st->opacity;
        for (size_t i = 0; i < p->data.function.arg_count; i++)
            j3_walk(st, p->data.function.args[i]);
        st->r = r; st->g = g; st->b = b; st->opacity = op;
        return;
    }
    if (j3_directive(st, p)) return;
    if (p->data.function.arg_count < 1) return;
    const Expr* a0 = p->data.function.args[0];
    if (head_is(p, SYM_Line)) j3_line(st, a0);
    else if (head_is(p, SYM_Polygon)) j3_polygon(st, a0);
    else if (head_is(p, SYM_Point)) j3_points(st, a0);
}

char* graphics3d_to_plotly_json(const Expr* g) {
    if (!g || !head_is(g, SYM_Graphics3D) || g->data.function.arg_count < 1)
        return NULL;

    const Expr* prim_list = g->data.function.args[0];

    Buf data_buf;
    if (!buf_init(&data_buf, 65536)) return NULL;
    buf_cat(&data_buf, "[");

    Json3D st;
    memset(&st, 0, sizeof st);
    st.data = &data_buf;
    st.first_trace = 1;
    st.r = 0.4; st.g = 0.7; st.b = 1.0;           /* default: light blue */
    st.opacity = 0.85;
    st.mesh_opacity = st.opacity;
    /* A PlotStyle option (an old-style result, or one given by hand) is the
     * initial style of the whole picture, as in the 3D renderer. */
    {
        const Expr* ps = json_find_option(g, SYM_PlotStyle);
        if (head_is(ps, SYM_List) && ps->data.function.arg_count == 1) ps = ps->data.function.args[0];
        if (ps) j3_directive(&st, ps);
    }
    buf_init(&st.mx, 65536); buf_init(&st.my, 65536); buf_init(&st.mz, 65536);
    buf_init(&st.mi, 32768); buf_init(&st.mj, 32768); buf_init(&st.mk, 32768);
    buf_init(&st.mfc, 65536);
    buf_cat(&st.mx, "["); buf_cat(&st.my, "["); buf_cat(&st.mz, "[");
    buf_cat(&st.mi, "["); buf_cat(&st.mj, "["); buf_cat(&st.mk, "[");
    buf_cat(&st.mfc, "[");
    buf_init(&st.lx, 65536); buf_init(&st.ly, 65536); buf_init(&st.lz, 65536);
    buf_cat(&st.lx, "["); buf_cat(&st.ly, "["); buf_cat(&st.lz, "[");
    st.lr = st.r; st.lg = st.g; st.lb = st.b;

    j3_walk(&st, prim_list);

    /* The accumulated wireframe, then the single mesh3d trace. */
    j3_flush_lines(&st);
    buf_free(&st.lx); buf_free(&st.ly); buf_free(&st.lz);

    if (st.mesh_qcount > 0) {
        buf_cat(&st.mx, "]"); buf_cat(&st.my, "]"); buf_cat(&st.mz, "]");
        buf_cat(&st.mi, "]"); buf_cat(&st.mj, "]"); buf_cat(&st.mk, "]");
        buf_cat(&st.mfc, "]");
        char opbuf[32];
        snprintf(opbuf, sizeof(opbuf), "%.3f", st.mesh_opacity);
        if (!st.first_trace) buf_cat(&data_buf, ",");
        st.first_trace = 0;
        buf_cat(&data_buf, "{\"type\":\"mesh3d\",");
        buf_cat(&data_buf, "\"x\":"); buf_cat(&data_buf, st.mx.buf);
        buf_cat(&data_buf, ",\"y\":"); buf_cat(&data_buf, st.my.buf);
        buf_cat(&data_buf, ",\"z\":"); buf_cat(&data_buf, st.mz.buf);
        buf_cat(&data_buf, ",\"i\":"); buf_cat(&data_buf, st.mi.buf);
        buf_cat(&data_buf, ",\"j\":"); buf_cat(&data_buf, st.mj.buf);
        buf_cat(&data_buf, ",\"k\":"); buf_cat(&data_buf, st.mk.buf);
        buf_cat(&data_buf, ",\"facecolor\":"); buf_cat(&data_buf, st.mfc.buf);
        buf_cat(&data_buf, ",\"opacity\":"); buf_cat(&data_buf, opbuf);
        buf_cat(&data_buf, ",\"flatshading\":true,\"showscale\":false}");
    }
    buf_free(&st.mx); buf_free(&st.my); buf_free(&st.mz);
    buf_free(&st.mi); buf_free(&st.mj); buf_free(&st.mk); buf_free(&st.mfc);

    buf_cat(&data_buf, "]");

    /* 3D layout: scene with equal-ish axis ranges, no legend, tight margins. */
    char* title3 = label_text(json_find_option(g, SYM_PlotLabel));
    Buf lay3;
    if (!buf_init(&lay3, 512)) { buf_free(&data_buf); free(title3); return NULL; }
    /* Scene axes: a PlotRange axis fixes that axis's range; BoxRatios
     * {rx, ry, rz} sets the box's aspect (else the data's own proportions). */
    {
        bool fx[3];
        double lo[3], hi[3];
        gfx_plot_range_fixed_axes(json_find_option(g, SYM_PlotRange), 3, fx, lo, hi);
        static const char* const ax[3] = { "xaxis", "yaxis", "zaxis" };
        buf_cat(&lay3, "{\"scene\":{");
        for (int k = 0; k < 3; k++) {
            buf_cat(&lay3, "\""); buf_cat(&lay3, ax[k]);
            buf_cat(&lay3, "\":{\"showgrid\":true,\"zeroline\":false");
            if (fx[k]) {
                buf_cat(&lay3, ",\"range\":["); buf_catd(&lay3, lo[k]);
                buf_cat(&lay3, ","); buf_catd(&lay3, hi[k]); buf_cat(&lay3, "]");
            }
            buf_cat(&lay3, "},");
        }
        const Expr* br = json_find_option(g, SYM_BoxRatios);
        double r[3];
        if (head_is(br, SYM_List) && br->data.function.arg_count == 3
            && gfx_coerce_double(br->data.function.args[0], &r[0]) && r[0] > 0
            && gfx_coerce_double(br->data.function.args[1], &r[1]) && r[1] > 0
            && gfx_coerce_double(br->data.function.args[2], &r[2]) && r[2] > 0) {
            buf_cat(&lay3, "\"aspectmode\":\"manual\",\"aspectratio\":{\"x\":"); buf_catd(&lay3, r[0]);
            buf_cat(&lay3, ",\"y\":"); buf_catd(&lay3, r[1]);
            buf_cat(&lay3, ",\"z\":"); buf_catd(&lay3, r[2]); buf_cat(&lay3, "}");
        } else {
            buf_cat(&lay3, "\"aspectmode\":\"data\"");
        }
        buf_cat(&lay3, "},");
    }
    buf_cat(&lay3,
        "\"margin\":{\"l\":0,\"r\":0,\"t\":20,\"b\":0},"
        "\"height\":420,"
        "\"showlegend\":false,"
        "\"paper_bgcolor\":\"#fff\"");
    if (title3) {
        buf_cat(&lay3, ",\"title\":{\"text\":");
        buf_cat_json_str(&lay3, title3);
        buf_cat(&lay3, "}");
    }
    buf_cat(&lay3, "}");
    free(title3);
    const char* layout = lay3.buf;

    Buf out;
    if (!buf_init(&out, data_buf.len + 1024)) {
        buf_free(&data_buf); buf_free(&lay3);
        return NULL;
    }
    buf_cat(&out, "{\"data\":");
    buf_cat(&out, data_buf.buf);
    buf_cat(&out, ",\"layout\":");
    buf_cat(&out, layout);
    buf_cat(&out, "}");

    buf_free(&data_buf);
    buf_free(&lay3);
    return out.buf;
}
