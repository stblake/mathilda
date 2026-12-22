/* graphics_layout.c -- builtins that read or rearrange finished graphics
 * through the shared option layer (graphics_options.h):
 *
 *   PlotRange[g]                 the range g is drawn over (issue #203)
 *   AbsoluteOptions[g, ...]      Options[g, ...] with PlotRange resolved
 *   GraphicsRow / GraphicsColumn / GraphicsGrid / GraphicsArray
 *                                a Graphics laying out other graphics, so
 *                                Show can combine and restyle it (issue #207)
 *
 * The layout heads place each cell's primitives in its own box by an affine
 * map of their coordinates (the renderers have no Inset), each cell a List
 * scope carrying the cell's own PlotStyle -- the Show merge rule.  A cell's
 * box is the cell graphic's resolved range (gfx_graphic_range) shaped by its
 * AspectRatio; Axes and Frame of a cell are drawn as lines. */

#include "graphics_layout.h"
#include "graphics_options.h"
#include "plot_common.h"
#include "eval.h"
#include "message.h"
#include "print.h"
#include "sym_names.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static bool head_is(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

static bool is_sym(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}

static Expr* mk_list(Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), a, n);
}

static Expr* mk_rule(const char* lhs, Expr* rhs) {
    Expr* a[2] = { expr_new_symbol(lhs), rhs };
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

static Expr* pt2(double x, double y) {
    Expr* a[2] = { expr_new_real(x), expr_new_real(y) };
    return mk_list(a, 2);
}

/* ------------------------------------------------------------ PlotRange --- */

Expr* builtin_plotrange_of(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    const Expr* g = res->data.function.args[0];
    double lo[GFX_MAX_DIM], hi[GFX_MAX_DIM];
    size_t d;
    bool ex;
    if (!gfx_graphic_range(g, lo, hi, &d, &ex)) return NULL;
    return gfx_range_value(lo, hi, d);
}

/* ------------------------------------------------------ AbsoluteOptions --- */

/* g with its PlotRange option replaced (or added) by the resolved range. */
static Expr* with_resolved_range(const Expr* g) {
    double lo[GFX_MAX_DIM], hi[GFX_MAX_DIM];
    size_t d;
    bool ex;
    bool have = gfx_graphic_range(g, lo, hi, &d, &ex);
    size_t n = g->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n + 1));
    size_t k = 0;
    bool replaced = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* x = g->data.function.args[i];
        if (i > 0 && gopt_is_rule(x) && is_sym(x->data.function.args[0], SYM_PlotRange)) {
            if (have && !replaced) { a[k++] = mk_rule(SYM_PlotRange, gfx_range_value(lo, hi, d)); replaced = true; }
            continue;
        }
        a[k++] = expr_copy((Expr*)x);
    }
    if (have && !replaced) a[k++] = mk_rule(SYM_PlotRange, gfx_range_value(lo, hi, d));
    Expr* out = expr_new_function(expr_copy(g->data.function.head), a, k);
    free(a);
    return out;
}

Expr* builtin_absoluteoptions(Expr* res) {
    size_t n = res->data.function.arg_count;
    if (n < 1 || n > 2) return NULL;
    const Expr* g = res->data.function.args[0];
    Expr* obj = gopt_is_graphics(g) ? with_resolved_range(g) : expr_copy((Expr*)g);
    Expr* a[2] = { obj, n == 2 ? expr_copy(res->data.function.args[1]) : NULL };
    Expr* call = expr_new_function(expr_new_symbol(SYM_Options), a, n);
    Expr* out = evaluate(call);
    expr_free(call);
    return out;
}

/* --------------------------------------------------------- layout heads --- */

/* The affine map of one cell: data (x, y) -> (x0 + (x - lx) sx, y0 + (y - ly) sy). */
typedef struct { double lx, ly, sx, sy, x0, y0; } CellMap;

static bool map_point(const Expr* e, const CellMap* m, Expr** out) {
    double x, y;
    if (!head_is(e, SYM_List) || e->data.function.arg_count != 2
        || !gfx_coerce_double(e->data.function.args[0], &x)
        || !gfx_coerce_double(e->data.function.args[1], &y)) return false;
    *out = pt2(m->x0 + (x - m->lx) * m->sx, m->y0 + (y - m->ly) * m->sy);
    return true;
}

/* A coordinate argument: a point, or (nested) lists of points. */
static Expr* map_coords(const Expr* e, const CellMap* m) {
    Expr* p;
    if (map_point(e, m, &p)) return p;
    if (!head_is(e, SYM_List)) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = map_coords(e->data.function.args[i], m);
    Expr* out = mk_list(a, n);
    free(a);
    return out;
}

/* A primitive tree with every coordinate mapped. */
static Expr* map_prims(const Expr* e, const CellMap* m) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head
        || e->data.function.head->type != EXPR_SYMBOL)
        return expr_copy((Expr*)e);
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr** a = calloc((n > 2 ? n : 2) + 1, sizeof(Expr*));
    size_t k = n;
    if (h == SYM_List) {
        for (size_t i = 0; i < n; i++) a[i] = map_prims(e->data.function.args[i], m);
    } else if (h == SYM_Point || h == SYM_Line || h == SYM_Polygon || h == SYM_Arrow
               || strcmp(h, "BezierCurve") == 0 || strcmp(h, "BSplineCurve") == 0
               || strcmp(h, "Triangle") == 0 || strcmp(h, "GraphicsComplex") == 0) {
        if (n >= 1) a[0] = map_coords(e->data.function.args[0], m);
    } else if (h == SYM_Rectangle && n >= 1) {
        a[0] = map_coords(e->data.function.args[0], m);
        double c[2];
        if (n == 1 && head_is(e->data.function.args[0], SYM_List)
            && e->data.function.args[0]->data.function.arg_count == 2
            && gfx_coerce_double(e->data.function.args[0]->data.function.args[0], &c[0])
            && gfx_coerce_double(e->data.function.args[0]->data.function.args[1], &c[1])) {
            /* Rectangle[{x, y}] is the unit square: write its far corner */
            Expr* far = pt2(c[0] + 1.0, c[1] + 1.0);
            a[1] = map_coords(far, m);
            expr_free(far);
            k = 2;
        }
        if (n >= 2) a[1] = map_coords(e->data.function.args[1], m);
    } else if (h == SYM_Disk || h == SYM_Circle) {
        Expr* origin = pt2(0.0, 0.0);
        a[0] = map_coords(n >= 1 ? e->data.function.args[0] : origin, m);
        expr_free(origin);
        double rx = 1.0, ry = 1.0;
        if (n >= 2) {
            const Expr* r = e->data.function.args[1];
            if (head_is(r, SYM_List) && r->data.function.arg_count == 2) {
                gfx_coerce_double(r->data.function.args[0], &rx);
                gfx_coerce_double(r->data.function.args[1], &ry);
            } else if (gfx_coerce_double(r, &rx)) {
                ry = rx;
            }
        }
        Expr* rr[2] = { expr_new_real(fabs(rx * m->sx)), expr_new_real(fabs(ry * m->sy)) };
        a[1] = mk_list(rr, 2);
        if (k < 2) k = 2;
    } else if (h == SYM_Text && n >= 2) {
        a[1] = map_coords(e->data.function.args[1], m);
    }
    for (size_t i = 0; i < k; i++)
        if (!a[i] && i < n) a[i] = expr_copy(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, k);
    free(a);
    return out;
}

static bool option_true(const Expr* v) {
    if (is_sym(v, SYM_True)) return true;
    if (head_is(v, SYM_List))
        for (size_t i = 0; i < v->data.function.arg_count; i++)
            if (option_true(v->data.function.args[i])) return true;
    return false;
}

static Expr* seg(double x0, double y0, double x1, double y1) {
    Expr* p[2] = { pt2(x0, y0), pt2(x1, y1) };
    Expr* la[1] = { mk_list(p, 2) };
    return expr_new_function(expr_new_symbol(SYM_Line), la, 1);
}

/* One placed cell: {style?, mapped prims, {GrayLevel[0.4], axes/frame}}. */
static Expr* place_cell(const Expr* g, const double* lo, const double* hi, const CellMap* m) {
    Expr* items[4];
    size_t ni = 0;
    const Expr* ps = gopt_find(g, SYM_PlotStyle);
    if (head_is(ps, SYM_List)) ps = ps->data.function.arg_count ? ps->data.function.args[0] : NULL;
    if (ps && !is_sym(ps, SYM_Automatic) && !is_sym(ps, SYM_None)) items[ni++] = expr_copy((Expr*)ps);
    items[ni++] = map_prims(g->data.function.args[0], m);

    bool frame = option_true(gopt_find(g, SYM_Frame));
    bool axes = !frame && option_true(gopt_find(g, SYM_Axes));
    if (frame || axes) {
        double X0 = m->x0, X1 = m->x0 + (hi[0] - lo[0]) * m->sx;
        double Y0 = m->y0, Y1 = m->y0 + (hi[1] - lo[1]) * m->sy;
        Expr* deco[5];
        size_t nd = 0;
        Expr* ga[1] = { expr_new_real(0.4) };
        deco[nd++] = expr_new_function(expr_new_symbol(SYM_GrayLevel), ga, 1);
        if (frame) {
            Expr* p[5] = { pt2(X0, Y0), pt2(X1, Y0), pt2(X1, Y1), pt2(X0, Y1), pt2(X0, Y0) };
            Expr* la[1] = { mk_list(p, 5) };
            deco[nd++] = expr_new_function(expr_new_symbol(SYM_Line), la, 1);
        } else {
            double ax = lo[1] <= 0.0 && 0.0 <= hi[1] ? 0.0 : lo[1];   /* x axis at y = 0 */
            double ay = lo[0] <= 0.0 && 0.0 <= hi[0] ? 0.0 : lo[0];   /* y axis at x = 0 */
            double yy = m->y0 + (ax - lo[1]) * m->sy, xx = m->x0 + (ay - lo[0]) * m->sx;
            deco[nd++] = seg(X0, yy, X1, yy);
            deco[nd++] = seg(xx, Y0, xx, Y1);
        }
        items[ni++] = mk_list(deco, nd);
    }
    return mk_list(items, ni);
}

/* The cell graphic's aspect ratio (height / width of its box). */
static double cell_aspect(const Expr* g, const double* lo, const double* hi) {
    double a = (hi[1] - lo[1]) / (hi[0] - lo[0]);
    const Expr* ar = gopt_find(g, SYM_AspectRatio);
    double v;
    if (ar && !is_sym(ar, SYM_Automatic) && gfx_coerce_double(ar, &v) && v > 0) a = v;
    if (!(a > 0.05)) a = 0.05;
    if (a > 20.0) a = 20.0;
    return a;
}

#define LAYOUT_GAP 0.1   /* space between cells, in cell widths */

/* rows x cols cells (cells[r * cols + c]; NULL = empty) laid out as one
 * Graphics carrying `opts` (borrowed rules). */
static Expr* layout_grid(const Expr** cells, size_t rows, size_t cols,
                         const Expr* const* opts, size_t nopts) {
    double* aspect = calloc(rows * cols, sizeof(double));
    double* rowh = calloc(rows, sizeof(double));
    double (*lo)[GFX_MAX_DIM] = calloc(rows * cols, sizeof(*lo));
    double (*hi)[GFX_MAX_DIM] = calloc(rows * cols, sizeof(*hi));
    bool* have = calloc(rows * cols, sizeof(bool));
    for (size_t r = 0; r < rows; r++) {
        rowh[r] = 0.0;
        for (size_t c = 0; c < cols; c++) {
            size_t k = r * cols + c;
            size_t d;
            bool ex;
            if (!cells[k] || !gfx_graphic_range(cells[k], lo[k], hi[k], &d, &ex) || d != 2) continue;
            have[k] = true;
            aspect[k] = cell_aspect(cells[k], lo[k], hi[k]);
            if (aspect[k] > rowh[r]) rowh[r] = aspect[k];
        }
        if (rowh[r] <= 0.0) rowh[r] = 1.0;
    }
    double W = (double)cols + LAYOUT_GAP * (double)(cols - 1), H = 0.0;
    for (size_t r = 0; r < rows; r++) H += rowh[r];
    H += LAYOUT_GAP * (double)(rows - 1);

    Expr** placed = malloc(sizeof(Expr*) * (rows * cols > 0 ? rows * cols : 1));
    size_t np = 0;
    double ytop = H;
    for (size_t r = 0; r < rows; r++) {
        double y0row = ytop - rowh[r];
        for (size_t c = 0; c < cols; c++) {
            size_t k = r * cols + c;
            if (!have[k]) continue;
            CellMap m;
            m.lx = lo[k][0]; m.ly = lo[k][1];
            m.sx = 1.0 / (hi[k][0] - lo[k][0]);
            m.sy = aspect[k] / (hi[k][1] - lo[k][1]);
            m.x0 = (double)c * (1.0 + LAYOUT_GAP);
            m.y0 = y0row + (rowh[r] - aspect[k]) / 2.0;
            placed[np++] = place_cell(cells[k], lo[k], hi[k], &m);
        }
        ytop = y0row - LAYOUT_GAP;
    }

    Expr** gargs = malloc(sizeof(Expr*) * (nopts + 3));
    size_t ng = 0;
    gargs[ng++] = mk_list(placed, np);
    free(placed);
    bool have_pr = false, have_ar = false;
    for (size_t i = 0; i < nopts; i++) {
        const Expr* lhs = opts[i]->data.function.args[0];
        if (is_sym(lhs, SYM_PlotRange)) have_pr = true;
        if (is_sym(lhs, SYM_AspectRatio)) have_ar = true;
        if (lhs->type == EXPR_SYMBOL && strcmp(lhs->data.symbol.name, "Spacings") == 0) continue;
        gargs[ng++] = expr_copy((Expr*)opts[i]);
    }
    if (!have_pr) {
        double plo[2] = { 0.0, 0.0 }, phi[2] = { W, H };
        gargs[ng++] = mk_rule(SYM_PlotRange, gfx_range_value(plo, phi, 2));
    }
    if (!have_ar) gargs[ng++] = mk_rule(SYM_AspectRatio, expr_new_symbol(SYM_Automatic));
    Expr* out = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, ng);
    free(gargs);
    free(aspect); free(rowh); free(lo); free(hi); free(have);
    return out;
}

/* A cell entry: a 2D Graphics, or an empty cell (Null, None, ""). */
static bool cell_ok(const Expr* e, const Expr** out) {
    if (head_is(e, SYM_Graphics) && e->data.function.arg_count >= 1) { *out = e; return true; }
    if (is_sym(e, SYM_Null) || is_sym(e, SYM_None)
        || (e->type == EXPR_STRING && e->data.string[0] == '\0')) { *out = NULL; return true; }
    return false;
}

/* Collect the trailing option rules of res from index `from`; false if a
 * non-rule follows. */
static bool layout_opts(const Expr* res, size_t from, const Expr*** opts, size_t* n) {
    size_t argc = res->data.function.arg_count;
    *opts = malloc(sizeof(Expr*) * (argc > from ? argc - from : 1));
    *n = 0;
    for (size_t i = from; i < argc; i++) {
        if (!gopt_is_rule(res->data.function.args[i])) { free(*opts); *opts = NULL; return false; }
        (*opts)[(*n)++] = res->data.function.args[i];
    }
    return true;
}

/* {g1, g2, ...} as a 1 x n row (or n x 1 column). */
static Expr* layout_list(const Expr* res, bool column) {
    if (res->data.function.arg_count < 1) return NULL;
    const Expr* lst = res->data.function.args[0];
    if (!head_is(lst, SYM_List) || lst->data.function.arg_count == 0) return NULL;
    size_t n = lst->data.function.arg_count;
    const Expr** cells = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++)
        if (!cell_ok(lst->data.function.args[i], &cells[i])) { free(cells); return NULL; }
    const Expr** opts;
    size_t nopts;
    if (!layout_opts(res, 1, &opts, &nopts)) { free(cells); return NULL; }
    Expr* out = column ? layout_grid(cells, n, 1, opts, nopts) : layout_grid(cells, 1, n, opts, nopts);
    free(cells);
    free(opts);
    return out;
}

Expr* builtin_graphicsrow(Expr* res) { return layout_list(res, false); }
Expr* builtin_graphicscolumn(Expr* res) { return layout_list(res, true); }

/* {{g11, g12, ...}, {g21, ...}, ...}; ragged rows are padded with empty cells. */
static Expr* layout_matrix(const Expr* res) {
    if (res->data.function.arg_count < 1) return NULL;
    const Expr* m = res->data.function.args[0];
    if (!head_is(m, SYM_List) || m->data.function.arg_count == 0) return NULL;
    size_t rows = m->data.function.arg_count, cols = 0;
    for (size_t r = 0; r < rows; r++) {
        const Expr* row = m->data.function.args[r];
        if (!head_is(row, SYM_List)) return NULL;
        if (row->data.function.arg_count > cols) cols = row->data.function.arg_count;
    }
    if (cols == 0) return NULL;
    const Expr** cells = calloc(rows * cols, sizeof(Expr*));
    for (size_t r = 0; r < rows; r++) {
        const Expr* row = m->data.function.args[r];
        for (size_t c = 0; c < row->data.function.arg_count; c++)
            if (!cell_ok(row->data.function.args[c], &cells[r * cols + c])) { free(cells); return NULL; }
    }
    const Expr** opts;
    size_t nopts;
    if (!layout_opts(res, 1, &opts, &nopts)) { free(cells); return NULL; }
    Expr* out = layout_grid(cells, rows, cols, opts, nopts);
    free(cells);
    free(opts);
    return out;
}

Expr* builtin_graphicsgrid(Expr* res) { return layout_matrix(res); }

Expr* builtin_graphicsarray(Expr* res) {
    if (res->data.function.arg_count < 1 || !head_is(res->data.function.args[0], SYM_List)) return NULL;
    const Expr* a = res->data.function.args[0];
    bool matrix = a->data.function.arg_count > 0 && head_is(a->data.function.args[0], SYM_List);
    Expr* out = matrix ? layout_matrix(res) : layout_list(res, false);
    if (out) mth_message("GraphicsArray", "obs", "GraphicsArray is obsolete. Switching to GraphicsGrid.");
    return out;
}
