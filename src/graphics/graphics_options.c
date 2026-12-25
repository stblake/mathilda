/* graphics_options.c -- the shared graphics option layer.  See
 * graphics_options.h for the contract and docs/design/graphics_options.md for
 * the design (what is parsed here, what a plot stores, how Show merges). */

#include "graphics_options.h"
#include "plot_common.h"
#include "eval.h"
#include "message.h"
#include "print.h"
#include "sym_names.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------ helpers --- */

static bool head_is(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

static bool is_sym(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}

static const char* head_name(const Expr* e) {
    return (e && e->type == EXPR_FUNCTION && e->data.function.head
            && e->data.function.head->type == EXPR_SYMBOL)
        ? e->data.function.head->data.symbol.name : "";
}

static Expr* mk_list(Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), a, n);
}

/* ------------------------------------------------------------- lookup --- */

bool gopt_is_rule(const Expr* e) {
    return (head_is(e, SYM_Rule) || head_is(e, SYM_RuleDelayed))
        && e->data.function.arg_count == 2;
}

const Expr* gopt_find(const Expr* g, const char* sym) {
    if (!g || g->type != EXPR_FUNCTION) return NULL;
    for (size_t i = 1; i < g->data.function.arg_count; i++) {
        const Expr* a = g->data.function.args[i];
        if (gopt_is_rule(a) && is_sym(a->data.function.args[0], sym))
            return a->data.function.args[1];
    }
    return NULL;
}

bool gopt_is_graphics(const Expr* e) {
    return (head_is(e, SYM_Graphics) || head_is(e, SYM_Graphics3D))
        && e->data.function.arg_count >= 1;
}

/* ------------------------------------------------------------ extents --- */

void gfx_box_add(GfxBox* b, const double* p, size_t d) {
    for (size_t k = 0; k < d; k++) {
        if (!b->any || p[k] < b->lo[k]) b->lo[k] = p[k];
        if (!b->any || p[k] > b->hi[k]) b->hi[k] = p[k];
    }
    b->any = true;
}

/* A List of exactly d numbers, read as a point. */
static bool read_point(const Expr* e, size_t d, double* p) {
    if (!head_is(e, SYM_List) || e->data.function.arg_count != d) return false;
    for (size_t k = 0; k < d; k++)
        if (!gfx_coerce_double(e->data.function.args[k], &p[k])) return false;
    return true;
}

/* Every point inside a coordinate argument (a point, or nested Lists). */
static void coords_extent(const Expr* e, size_t d, GfxBox* b) {
    double p[GFX_MAX_DIM];
    if (read_point(e, d, p)) { gfx_box_add(b, p, d); return; }
    if (head_is(e, SYM_List))
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            coords_extent(e->data.function.args[i], d, b);
}

void gfx_prims_extent(const Expr* e, size_t d, GfxBox* b) {
    if (!e || e->type != EXPR_FUNCTION) return;
    size_t n = e->data.function.arg_count;
    const char* hn = head_name(e);
    if (hn == SYM_List) {
        for (size_t i = 0; i < n; i++) gfx_prims_extent(e->data.function.args[i], d, b);
        return;
    }
    if ((hn == SYM_Disk || hn == SYM_Circle) && d == 2) {
        /* Circle[] / Circle[c] / Circle[c, r]: unit circle at the origin by
         * default; Circle[c, {rx, ry}] an ellipse (audit Show#3). */
        double c[2] = { 0.0, 0.0 }, rr[2] = { 1.0, 1.0 };
        if (n >= 1 && !read_point(e->data.function.args[0], 2, c)) return;
        if (n >= 2 && !read_point(e->data.function.args[1], 2, rr)
            && gfx_coerce_double(e->data.function.args[1], &rr[0]))
            rr[1] = rr[0];
        rr[0] = fabs(rr[0]); rr[1] = fabs(rr[1]);
        double lo[2] = { c[0] - rr[0], c[1] - rr[1] }, hi[2] = { c[0] + rr[0], c[1] + rr[1] };
        gfx_box_add(b, lo, 2); gfx_box_add(b, hi, 2);
        return;
    }
    if ((strcmp(hn, "Sphere") == 0 || strcmp(hn, "Ball") == 0) && d == 3) {
        double c[3] = { 0.0, 0.0, 0.0 }, r = 1.0;
        if (n >= 1 && !read_point(e->data.function.args[0], 3, c)) {
            coords_extent(e->data.function.args[0], 3, b);     /* several centres */
            return;
        }
        if (n >= 2) gfx_coerce_double(e->data.function.args[1], &r);
        double lo[3] = { c[0] - r, c[1] - r, c[2] - r }, hi[3] = { c[0] + r, c[1] + r, c[2] + r };
        gfx_box_add(b, lo, 3); gfx_box_add(b, hi, 3);
        return;
    }
    if (n == 0) return;
    if (strcmp(hn, "GraphicsComplex") == 0 || strcmp(hn, "BezierCurve") == 0
        || strcmp(hn, "BSplineCurve") == 0 || strcmp(hn, "Cuboid") == 0
        || strcmp(hn, "Triangle") == 0 || strcmp(hn, "Tetrahedron") == 0) {
        coords_extent(e->data.function.args[0], d, b);
        if (strcmp(hn, "Cuboid") == 0 && n >= 2) coords_extent(e->data.function.args[1], d, b);
        if (strcmp(hn, "Cuboid") == 0 && n == 1) {
            double c[3];
            if (d == 3 && read_point(e->data.function.args[0], 3, c)) {
                double hi[3] = { c[0] + 1.0, c[1] + 1.0, c[2] + 1.0 };
                gfx_box_add(b, hi, 3);
            }
        }
        return;
    }
    if ((strcmp(hn, "Cylinder") == 0 || strcmp(hn, "Cone") == 0 || strcmp(hn, "Tube") == 0) && d == 3) {
        GfxBox inner; memset(&inner, 0, sizeof inner);
        coords_extent(e->data.function.args[0], 3, &inner);
        if (!inner.any) return;
        double r = 1.0;
        if (n >= 2) gfx_coerce_double(e->data.function.args[1], &r);
        double lo[3], hi[3];
        for (int k = 0; k < 3; k++) { lo[k] = inner.lo[k] - r; hi[k] = inner.hi[k] + r; }
        gfx_box_add(b, lo, 3); gfx_box_add(b, hi, 3);
        return;
    }
    if (hn == SYM_Line || hn == SYM_Point || hn == SYM_Polygon || hn == SYM_Arrow) {
        coords_extent(e->data.function.args[0], d, b);
    } else if (hn == SYM_Rectangle) {
        for (size_t i = 0; i < n && i < 2; i++) coords_extent(e->data.function.args[i], d, b);
        double c[2];
        if (n == 1 && d == 2 && read_point(e->data.function.args[0], 2, c)) {
            /* Rectangle[{x, y}] is the unit square up to {x + 1, y + 1} (audit Show#4) */
            double hi[2] = { c[0] + 1.0, c[1] + 1.0 };
            gfx_box_add(b, hi, 2);
        }
    } else if (hn == SYM_Text && n >= 2) {
        coords_extent(e->data.function.args[1], d, b);
    }
}

/* ---------------------------------------------------------- PlotRange --- */

static bool range_sym(const Expr* e) {
    return is_sym(e, SYM_Automatic) || is_sym(e, SYM_All) || is_sym(e, SYM_Full);
}

bool gfx_plot_range_symbolic(const Expr* pr) {
    if (!pr || range_sym(pr)) return true;
    if (!head_is(pr, SYM_List)) return false;
    for (size_t i = 0; i < pr->data.function.arg_count; i++)
        if (!range_sym(pr->data.function.args[i])) return false;
    return true;
}

/* The automatic bounds of axis k. */
static void axis_auto(const GfxRangeCtx* c, size_t k, double* lo, double* hi) {
    if (k < c->ndomain) { *lo = c->dom_lo[k]; *hi = c->dom_hi[k]; return; }
    if (c->data.any) { *lo = c->data.lo[k]; *hi = c->data.hi[k]; return; }
    *lo = 0.0; *hi = 1.0;
}

/* One endpoint: a number, or Automatic/All/Full (keep the automatic value). */
static bool endpoint(const Expr* e, double autov, double* out) {
    if (range_sym(e)) { *out = autov; return true; }
    return gfx_coerce_double(e, out);
}

/* One axis spec: Automatic/All/Full, {min, max} (either end may be symbolic),
 * or s for {-s, s} (a domain axis keeps its domain for s). */
static bool axis_spec(const Expr* e, const GfxRangeCtx* c, size_t k, double* lo, double* hi) {
    double alo, ahi;
    axis_auto(c, k, &alo, &ahi);
    if (range_sym(e)) { *lo = alo; *hi = ahi; return true; }
    if (head_is(e, SYM_List) && e->data.function.arg_count == 2)
        return endpoint(e->data.function.args[0], alo, lo)
            && endpoint(e->data.function.args[1], ahi, hi);
    double s;
    if (!head_is(e, SYM_List) && gfx_coerce_double(e, &s) && s > 0) {
        *lo = -s; *hi = s;
        return true;
    }
    return false;
}

bool gfx_plot_range_resolve(const Expr* pr, const GfxRangeCtx* c, double* lo, double* hi) {
    size_t d = c->d;
    bool ok = true;
    if (!pr || range_sym(pr)) {
        for (size_t k = 0; k < d; k++) axis_auto(c, k, &lo[k], &hi[k]);
    } else if (!head_is(pr, SYM_List)) {
        double s;
        if (!gfx_coerce_double(pr, &s) || !(s > 0)) return false;
        for (size_t k = 0; k < d; k++) {
            if (k < c->ndomain) axis_auto(c, k, &lo[k], &hi[k]);
            else { lo[k] = -s; hi[k] = s; }
        }
    } else {
        size_t n = pr->data.function.arg_count;
        bool any_list = false;
        for (size_t i = 0; i < n; i++)
            if (head_is(pr->data.function.args[i], SYM_List)) any_list = true;
        bool all_sym = true;
        for (size_t i = 0; i < n; i++)
            if (!range_sym(pr->data.function.args[i])) all_sym = false;
        if (n == d && (any_list || all_sym)) {
            /* {spec_1, ..., spec_d}: one spec per axis */
            for (size_t k = 0; k < d && ok; k++)
                ok = axis_spec(pr->data.function.args[k], c, k, &lo[k], &hi[k]);
        } else if (n == 2 && !any_list) {
            /* {min, max}: the last (dependent) axis; the others automatic */
            for (size_t k = 0; k + 1 < d; k++) axis_auto(c, k, &lo[k], &hi[k]);
            double alo, ahi;
            axis_auto(c, d - 1, &alo, &ahi);
            ok = endpoint(pr->data.function.args[0], alo, &lo[d - 1])
              && endpoint(pr->data.function.args[1], ahi, &hi[d - 1]);
        } else {
            ok = false;
        }
    }
    if (!ok) return false;
    for (size_t k = 0; k < d; k++) {
        if (!isfinite(lo[k]) || !isfinite(hi[k])) return false;
        if (lo[k] > hi[k]) { double t = lo[k]; lo[k] = hi[k]; hi[k] = t; }
        if (lo[k] == hi[k]) { lo[k] -= 1.0; hi[k] += 1.0; }
    }
    return true;
}

/* {min, max} with both ends numeric; or s for {-s, s}. */
static bool fixed_axis(const Expr* e, double* lo, double* hi) {
    if (head_is(e, SYM_List)) {
        return e->data.function.arg_count == 2
            && gfx_coerce_double(e->data.function.args[0], lo)
            && gfx_coerce_double(e->data.function.args[1], hi);
    }
    double s;
    if (range_sym(e) || !gfx_coerce_double(e, &s) || !(s > 0)) return false;
    *lo = -s; *hi = s;
    return true;
}

bool gfx_plot_range_fixed_axes(const Expr* pr, size_t d, bool* fixed, double* lo, double* hi) {
    bool any = false;
    for (size_t k = 0; k < d; k++) fixed[k] = false;
    if (!pr || range_sym(pr)) return false;
    if (!head_is(pr, SYM_List)) {
        double s;
        if (!gfx_coerce_double(pr, &s) || !(s > 0)) return false;
        for (size_t k = 0; k < d; k++) { fixed[k] = true; lo[k] = -s; hi[k] = s; }
        return true;
    }
    size_t n = pr->data.function.arg_count;
    bool any_list = false, all_sym = true;
    for (size_t i = 0; i < n; i++) {
        if (head_is(pr->data.function.args[i], SYM_List)) any_list = true;
        if (!range_sym(pr->data.function.args[i])) all_sym = false;
    }
    if (n == d && (any_list || all_sym)) {
        for (size_t k = 0; k < d; k++)
            if (fixed_axis(pr->data.function.args[k], &lo[k], &hi[k])) { fixed[k] = true; any = true; }
    } else if (n == 2 && !any_list) {
        if (gfx_coerce_double(pr->data.function.args[0], &lo[d - 1])
            && gfx_coerce_double(pr->data.function.args[1], &hi[d - 1])) {
            fixed[d - 1] = true;
            any = true;
        }
    }
    for (size_t k = 0; k < d; k++) {
        if (!fixed[k]) continue;
        if (!isfinite(lo[k]) || !isfinite(hi[k]) || lo[k] == hi[k]) { fixed[k] = false; continue; }
        if (lo[k] > hi[k]) { double t = lo[k]; lo[k] = hi[k]; hi[k] = t; }
    }
    any = false;
    for (size_t k = 0; k < d; k++) any = any || fixed[k];
    return any;
}

Expr* gfx_range_value(const double* lo, const double* hi, size_t d) {
    Expr* axes[GFX_MAX_DIM];
    for (size_t k = 0; k < d; k++) {
        Expr* ab[2] = { expr_new_real(lo[k]), expr_new_real(hi[k]) };
        axes[k] = mk_list(ab, 2);
    }
    return mk_list(axes, d);
}

Expr* gfx_plot_range_rule(const char* head, const Expr* pr, const GfxRangeCtx* c) {
    Expr* val = NULL;
    if (gfx_plot_range_symbolic(pr)) {
        val = expr_copy((Expr*)pr);
    } else {
        double lo[GFX_MAX_DIM], hi[GFX_MAX_DIM];
        if (gfx_plot_range_resolve(pr, c, lo, hi)) {
            val = gfx_range_value(lo, hi, c->d);
        } else {
            char* ps = expr_to_string((Expr*)pr);
            (void)head;
            mth_message("General", "prng",
                        "Value of option PlotRange -> %s is not All, Full, Automatic, a positive "
                        "machine number, or an appropriate list of range specifications.",
                        ps ? ps : "?");
            free(ps);
            return NULL;
        }
    }
    Expr* ra[2] = { expr_new_symbol(SYM_PlotRange), val };
    return expr_new_function(expr_new_symbol(SYM_Rule), ra, 2);
}

static Expr* scaled_padding(double fraction) {
    Expr* a[1] = { expr_new_real(fraction) };
    return expr_new_function(expr_new_symbol("Scaled"), a, 1);
}

/* Once the range is numeric, a reader cannot recover which ends were
 * automatic. Record the padding while we still have the valid input. */
static Expr* range_padding(const char* head, const Expr* pr, const GfxRangeCtx* c) {
    bool list = strcmp(head, "ListPlot") == 0;
    bool polar = strcmp(head, "PolarPlot") == 0;
    bool surface = strcmp(head, "Plot3D") == 0;
    bool axes = false;
    if (head_is(pr, SYM_List))
        for (size_t i = 0; i < pr->data.function.arg_count; i++)
            if (head_is(pr->data.function.args[i], SYM_List)) axes = true;
    Expr* pads[GFX_MAX_DIM];
    for (size_t k = 0; k < c->d; k++) {
        /* A number sets the dependent axes, a bare pair only the last. */
        const Expr* spec = pr;
        if (axes) spec = pr->data.function.args[k];
        else if (head_is(pr, SYM_List) ? k + 1 < c->d : k < c->ndomain) spec = NULL;
        if (surface) {
            pads[k] = (!spec || range_sym(spec)) ? scaled_padding(0.02)
                                                : expr_new_symbol(SYM_Automatic);
            continue;
        }
        Expr* ends[2];
        for (size_t j = 0; j < 2; j++) {
            const Expr* end = head_is(spec, SYM_List) ? spec->data.function.args[j] : spec;
            if (!end || range_sym(end)) {
                bool small = polar || k < c->ndomain || (list && j == 0);
                ends[j] = scaled_padding(small ? 0.02 : 0.05);
            } else {
                ends[j] = list ? expr_new_symbol(SYM_None) : expr_new_integer(0);
            }
        }
        pads[k] = mk_list(ends, 2);
    }
    Expr* a[2] = { expr_new_symbol(SYM_PlotRangePadding), mk_list(pads, c->d) };
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

void gfx_store_plot_range(const char* head, Expr** opts, size_t* n, const Expr* prims,
                          size_t d, size_t ndomain, const double* dlo, const double* dhi) {
    for (size_t i = 0; i < *n; i++) {
        const Expr* r = opts[i];
        if (!gopt_is_rule(r) || !is_sym(r->data.function.args[0], SYM_PlotRange)) continue;
        const Expr* pr = r->data.function.args[1];
        if (gfx_plot_range_symbolic(pr)) return;
        GfxRangeCtx c;
        memset(&c, 0, sizeof c);
        c.d = d;
        c.ndomain = ndomain;
        gfx_prims_extent(prims, d, &c.data);
        for (size_t k = 0; k < ndomain; k++) {
            if (dlo && dhi) { c.dom_lo[k] = dlo[k]; c.dom_hi[k] = dhi[k]; }
            else if (c.data.any) { c.dom_lo[k] = c.data.lo[k]; c.dom_hi[k] = c.data.hi[k]; }
            else { c.dom_lo[k] = 0.0; c.dom_hi[k] = 1.0; }
        }
        Expr* nr = gfx_plot_range_rule(head, pr, &c);
        if (nr) {
            bool given = false;
            for (size_t j = 0; j < *n; j++)
                if (gopt_is_rule(opts[j]) && is_sym(opts[j]->data.function.args[0], SYM_PlotRangePadding))
                    given = true;
            if (!given) opts[(*n)++] = range_padding(head, pr, &c);
        }
        expr_free(opts[i]);
        if (nr) {
            opts[i] = nr;
        } else {
            for (size_t j = i + 1; j < *n; j++) opts[j - 1] = opts[j];
            (*n)--;
        }
        return;
    }
}

bool gfx_graphic_range(const Expr* g, double* lo, double* hi, size_t* d, bool* explicit_out) {
    *explicit_out = false;
    if (!gopt_is_graphics(g)) return false;
    *d = head_is(g, SYM_Graphics3D) ? 3 : 2;
    GfxRangeCtx c;
    memset(&c, 0, sizeof c);
    c.d = *d;
    gfx_prims_extent(g->data.function.args[0], *d, &c.data);
    const Expr* pr = gopt_find(g, SYM_PlotRange);
    bool symbolic = gfx_plot_range_symbolic(pr);
    if (symbolic && !c.data.any) return false;
    if (!gfx_plot_range_resolve(pr, &c, lo, hi)) {
        /* a malformed option is ignored, as the renderer ignores it */
        if (!c.data.any) return false;
        gfx_plot_range_resolve(NULL, &c, lo, hi);
        return true;
    }
    *explicit_out = !symbolic;
    return true;
}

/* ---------------------------------------------------------- PlotPoints --- */

/* A PlotPoints count past GFX_PLOT_POINTS_CAP is clamped there rather than
 * truncated to int (2^32 + 2 read as 2, audit DensityPlot#2), so a grid that
 * large reaches the plotter's allocation check and aborts with
 * General::nomem. */
#define GFX_PLOT_POINTS_CAP (1L << 24)

/* One count: an integer >= 2 (clamped), a huge bigint, or Automatic (*out
 * untouched). */
static bool pp_entry(const Expr* e, long* out) {
    if (is_sym(e, SYM_Automatic)) return true;
    if (e->type == EXPR_INTEGER && e->data.integer >= 2) {
        *out = e->data.integer > GFX_PLOT_POINTS_CAP ? GFX_PLOT_POINTS_CAP : (long)e->data.integer;
        return true;
    }
    if (e->type == EXPR_BIGINT && mpz_sgn(e->data.bigint) > 0) { *out = GFX_PLOT_POINTS_CAP; return true; }
    return false;
}

static bool pp_bad(const char* head, const Expr* v) {
    if (head) {
        char* vs = expr_to_string((Expr*)v);
        mth_message(head, "ppts", "Value of option PlotPoints -> %s is not an integer >= 2.", vs ? vs : "?");
        free(vs);
    }
    return false;
}

bool gfx_plot_points(const char* head, const Expr* v, size_t nvars, const long* defaults, long* out) {
    for (size_t k = 0; k < nvars; k++) out[k] = defaults[k];
    if (!head_is(v, SYM_List)) {
        long n = -1;
        if (!pp_entry(v, &n)) return pp_bad(head, v);
        if (n > 0) for (size_t k = 0; k < nvars; k++) out[k] = n;
        return true;
    }
    size_t n = v->data.function.arg_count;
    if (n == 0) return pp_bad(head, v);
    for (size_t k = 0; k < n; k++) {
        long c = k < nvars ? out[k] : 0;
        if (!pp_entry(v->data.function.args[k], &c)) return pp_bad(head, v);
        if (k < nvars) out[k] = c;
    }
    return true;
}

/* ---------------------------------------------------------------- Mesh --- */

static void mesh_axis_free(GfxMeshAxis* a) {
    free(a->pos);
    a->pos = NULL; a->npos = 0;
}

void gfx_mesh_free(GfxMesh* m) {
    for (int k = 0; k < 3; k++) mesh_axis_free(&m->axis[k]);
}

bool gfx_mesh_any(const GfxMesh* m) {
    for (size_t k = 0; k < m->nvars && k < 3; k++) {
        const GfxMeshAxis* a = &m->axis[k];
        if (a->kind == GFX_MESH_NONE) continue;
        if (a->kind == GFX_MESH_COUNT && a->count <= 0) continue;
        if (a->kind == GFX_MESH_POSITIONS && a->npos == 0) continue;
        return true;
    }
    return false;
}

/* One direction's spec. */
static bool mesh_axis_parse(const Expr* e, GfxMeshAxis* a) {
    memset(a, 0, sizeof *a);
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        if (s == SYM_None || s == SYM_False) a->kind = GFX_MESH_NONE;
        else if (s == SYM_All || s == SYM_True) a->kind = GFX_MESH_ALL;
        else if (s == SYM_Automatic) a->kind = GFX_MESH_AUTOMATIC;
        else if (s == SYM_Full) a->kind = GFX_MESH_FULL;
        else return false;
        return true;
    }
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer < 0) return false;
        a->kind = e->data.integer == 0 ? GFX_MESH_NONE : GFX_MESH_COUNT;
        a->count = e->data.integer > 1000 ? 1000 : (long)e->data.integer;
        return true;
    }
    if (head_is(e, SYM_List)) {
        size_t n = e->data.function.arg_count;
        a->kind = GFX_MESH_POSITIONS;
        a->pos = malloc(sizeof(double) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            const Expr* p = e->data.function.args[i];
            /* {p, style}: a position with its own style (the style is not
             * drawn separately; the position is honoured) */
            if (head_is(p, SYM_List) && p->data.function.arg_count >= 1) p = p->data.function.args[0];
            double v;
            if (!gfx_coerce_double(p, &v)) { mesh_axis_free(a); return false; }
            a->pos[a->npos++] = v;
        }
        return true;
    }
    return false;
}

bool gfx_mesh_parse(const Expr* v, size_t nvars, GfxMesh* m) {
    memset(m, 0, sizeof *m);
    m->nvars = nvars < 1 ? 1 : nvars > 3 ? 3 : nvars;
    if (!v) return false;
    if (head_is(v, SYM_List) && m->nvars > 1) {
        size_t n = v->data.function.arg_count;
        bool per_axis = n >= 1 && n <= m->nvars;
        for (size_t k = 0; per_axis && k < n; k++) {
            const Expr* a = v->data.function.args[k];
            per_axis = a->type == EXPR_INTEGER || a->type == EXPR_SYMBOL || head_is(a, SYM_List);
        }
        if (per_axis) {
            for (size_t k = 0; k < n; k++)
                if (!mesh_axis_parse(v->data.function.args[k], &m->axis[k])) {
                    gfx_mesh_free(m);
                    return false;
                }
            return true;
        }
        return false;
    }
    if (!mesh_axis_parse(v, &m->axis[0])) return false;
    for (size_t i = 1; i < m->nvars; i++) {
        m->axis[i] = m->axis[0];
        if (m->axis[0].pos) {
            m->axis[i].pos = malloc(sizeof(double) * (m->axis[0].npos ? m->axis[0].npos : 1));
            memcpy(m->axis[i].pos, m->axis[0].pos, sizeof(double) * m->axis[0].npos);
        }
    }
    return true;
}

void gfx_mesh_option(const Expr* rhs, size_t nvars, GfxMesh* m) {
    Expr* v = evaluate((Expr*)rhs);
    GfxMesh nm;
    if (gfx_mesh_parse(v, nvars, &nm)) {
        gfx_mesh_free(m);
        *m = nm;
    } else {
        char* vs = expr_to_string(v);
        mth_message("Mesh", "ilevels", "%s is not a valid mesh specification.", vs ? vs : "?");
        free(vs);
    }
    expr_free(v);
}

double* gfx_mesh_positions(const GfxMeshAxis* ax, double u0, double u1,
                           long nsamp, long nbase, size_t* n) {
    *n = 0;
    if (!(u0 < u1)) return NULL;
    long cnt = 0, rows = 0;
    switch (ax->kind) {
    case GFX_MESH_NONE: return NULL;
    case GFX_MESH_AUTOMATIC: cnt = GFX_MESH_DEFAULT_LINES; break;
    case GFX_MESH_COUNT: cnt = ax->count; break;
    case GFX_MESH_ALL: rows = nsamp; break;
    case GFX_MESH_FULL: rows = nbase; break;
    case GFX_MESH_POSITIONS: {
        double* out = malloc(sizeof(double) * (ax->npos ? ax->npos : 1));
        for (size_t i = 0; i < ax->npos; i++)
            if (ax->pos[i] > u0 && ax->pos[i] < u1) out[(*n)++] = ax->pos[i];
        if (*n == 0) { free(out); return NULL; }
        return out;
    }
    }
    if (rows > 2) {
        double* out = malloc(sizeof(double) * (size_t)(rows - 2));
        for (long i = 1; i + 1 < rows; i++) out[(*n)++] = u0 + (u1 - u0) * (double)i / (double)(rows - 1);
        return out;
    }
    if (cnt <= 0) return NULL;
    double* out = malloc(sizeof(double) * (size_t)cnt);
    for (long i = 1; i <= cnt; i++) out[(*n)++] = u0 + (u1 - u0) * (double)i / (double)(cnt + 1);
    return out;
}

Expr* gfx_point3(double x, double y, double z) {
    Expr* a[3] = { expr_new_real(x), expr_new_real(y), expr_new_real(z) };
    return mk_list(a, 3);
}

void gfx_prims_push(Expr*** prims, size_t* n, size_t* cap, Expr* e) {
    if (*n == *cap) {
        *cap = *cap ? *cap * 2 : 64;
        *prims = realloc(*prims, sizeof(Expr*) * *cap);
    }
    (*prims)[(*n)++] = e;
}

/* One mesh line at parameter value p of direction `dir` (0: rows i, 1:
 * columns j): the runs of valid interpolated points, each a Line. */
static size_t mesh_one_line(const GfxGridPt* grid, long n1, long n2, int dir,
                            double p, double u0, double u1, size_t dim,
                            Expr*** prims, size_t* n, size_t* cap, Expr** style,
                            GfxMeshCut cut, const void* data) {
    long nr = dir == 0 ? n1 : n2;          /* rows across the mesh direction */
    long nc = dir == 0 ? n2 : n1;          /* points along one mesh line */
    double f = (p - u0) / (u1 - u0) * (double)(nr - 1);
    long i = (long)floor(f);
    if (i < 0) i = 0;
    if (i > nr - 2) i = nr - 2;
    double t = f - (double)i;
    const double eps = 1e-9;
    size_t emitted = 0;
    bool previous = false;
    Expr** run = malloc(sizeof(Expr*) * ((size_t)nc + 2));
    size_t rn = 0;
    for (long j = 0; j <= nc; j++) {
        bool ok = false;
        GfxGridPt q = { 0, 0, 0, false };
        if (j < nc) {
            const GfxGridPt* A = dir == 0 ? &grid[i * n2 + j] : &grid[j * n2 + i];
            const GfxGridPt* B = dir == 0 ? &grid[(i + 1) * n2 + j] : &grid[j * n2 + i + 1];
            ok = t < eps ? A->valid : t > 1.0 - eps ? B->valid : (A->valid && B->valid);
            if (ok) {
                q.x = A->x + t * (B->x - A->x);
                q.y = A->y + t * (B->y - A->y);
                q.z = A->z + t * (B->z - A->z);
            }
        }
        GfxGridPt add[2];
        int count = 0;
        if (cut && j > 0 && j < nc && (!previous || !ok)) {
            GfxGridPt first, last;
            if (cut(data, dir, i, j-1, p, &first, &last)) {
                if (!previous) add[count++] = first;
                if (!ok) {
                    /* A partial cell can reach the next row even when a
                     * bracketing vertex is missing. Keep the run connected
                     * at that shared edge. Only the actual cut ends it. */
                    bool reaches = dir ? last.x == grid[j*n2+i].x
                                       : last.y == grid[i*n2+j].y;
                    if (reaches) { q = last; ok = true; }
                    else add[count++] = last;
                }
            }
        }
        previous = ok;
        if (ok) add[count++] = q;
        for (int k = 0; k < count; k++) {
            q = add[k];
            if (dim == 2) {
                Expr* a2[2] = { expr_new_real(q.x), expr_new_real(q.y) };
                run[rn++] = mk_list(a2, 2);
            } else {
                run[rn++] = gfx_point3(q.x, q.y, q.z);
            }
        }
        if (ok) continue;
        if (rn >= 2) {
            if (*style) { gfx_prims_push(prims, n, cap, *style); *style = NULL; }
            Expr* la[1] = { mk_list(run, rn) };
            gfx_prims_push(prims, n, cap, expr_new_function(expr_new_symbol(SYM_Line), la, 1));
            emitted++;
        } else if (rn == 1) {
            expr_free(run[0]);
        }
        rn = 0;
    }
    free(run);
    return emitted;
}

size_t gfx_mesh_grid_lines(const GfxMesh* m, const GfxGridPt* grid,
                           long n1, long n2, double u0, double u1,
                           double v0, double v1, long nbase1, long nbase2,
                           size_t dim, Expr* style, Expr*** prims, size_t* n, size_t* cap) {
    return gfx_mesh_grid_lines_clipped(m, grid, n1, n2, u0, u1, v0, v1, nbase1, nbase2,
                                       dim, style, prims, n, cap, NULL, NULL);
}

size_t gfx_mesh_grid_lines_clipped(const GfxMesh* m, const GfxGridPt* grid,
                           long n1, long n2, double u0, double u1,
                           double v0, double v1, long nbase1, long nbase2,
                           size_t dim, Expr* style, Expr*** prims, size_t* n, size_t* cap,
                           GfxMeshCut cut, const void* data) {
    size_t emitted = 0;
    if (!style) {
        Expr* ga[1] = { expr_new_real(0.15) };
        style = expr_new_function(expr_new_symbol(SYM_GrayLevel), ga, 1);
    }
    if (n1 >= 2 && n2 >= 2) {
        for (int dir = 0; dir < 2 && dir < (int)m->nvars; dir++) {
            double a0 = dir == 0 ? u0 : v0, a1 = dir == 0 ? u1 : v1;
            size_t np;
            double* ps = gfx_mesh_positions(&m->axis[dir], a0, a1, dir == 0 ? n1 : n2,
                                            dir == 0 ? nbase1 : nbase2, &np);
            for (size_t k = 0; k < np; k++)
                emitted += mesh_one_line(grid, n1, n2, dir, ps[k], a0, a1, dim, prims, n, cap, &style, cut, data);
            free(ps);
        }
    }
    expr_free(style);
    return emitted;
}

Expr* gfx_mesh_curve_points(const GfxMeshAxis* ax, const double* us, const double* xs,
                            const double* ys, const double* zs, const bool* brk,
                            size_t npts, double u0, double u1, long nbase, size_t dim) {
    if (npts == 0) return NULL;
    size_t nm = 0;
    double* ts = NULL;
    if (ax->kind == GFX_MESH_COUNT || ax->kind == GFX_MESH_POSITIONS || ax->kind == GFX_MESH_FULL)
        ts = gfx_mesh_positions(ax, u0, u1, (long)npts, nbase, &nm);
    else if (ax->kind != GFX_MESH_ALL)
        return NULL;
    size_t cnt = ax->kind == GFX_MESH_ALL ? npts : nm;
    if (cnt == 0) { free(ts); return NULL; }
    Expr** pts = malloc(sizeof(Expr*) * cnt);
    size_t np = 0;
    for (size_t k = 0; k < cnt; k++) {
        double x, y, z = 0.0;
        if (ax->kind == GFX_MESH_ALL) {
            x = xs[k]; y = ys[k]; if (zs) z = zs[k];
        } else {
            size_t j;
            bool found = false;
            for (j = 0; j + 1 < npts; j++) {
                if (brk && brk[j + 1]) continue;
                if (us[j] <= ts[k] && ts[k] <= us[j + 1]) { found = true; break; }
            }
            if (!found) continue;
            double span = us[j + 1] - us[j];
            double w = span > 0 ? (ts[k] - us[j]) / span : 0.0;
            x = xs[j] + w * (xs[j + 1] - xs[j]);
            y = ys[j] + w * (ys[j + 1] - ys[j]);
            if (zs) z = zs[j] + w * (zs[j + 1] - zs[j]);
        }
        if (dim == 2) {
            Expr* a2[2] = { expr_new_real(x), expr_new_real(y) };
            pts[np++] = mk_list(a2, 2);
        } else {
            pts[np++] = gfx_point3(x, y, z);
        }
    }
    free(ts);
    if (np == 0) { free(pts); return NULL; }
    Expr* pa[1] = { mk_list(pts, np) };
    free(pts);
    return expr_new_function(expr_new_symbol(SYM_Point), pa, 1);
}

bool gfx_max_recursion(const Expr* rhs, int def, int* out) {
    Expr* v = evaluate((Expr*)rhs);
    bool ok = true;
    if (is_sym(v, SYM_Automatic)) *out = def;
    else if (v->type == EXPR_INTEGER && v->data.integer >= 0)
        *out = v->data.integer > 15 ? 15 : (int)v->data.integer;
    else ok = false;
    expr_free(v);
    return ok;
}

/* -------------------------------------------------------------- Filling --- */

void gfx_fill_clear(GfxFill* f) {
    expr_free(f->style);
    f->style = NULL;
    f->kind = GFX_FILL_NONE;
}

/* A fill target: Axis/Bottom/Top/y; {target, style}; {j} (another curve). */
static bool fill_target(const Expr* t, GfxFill* out) {
    if (is_sym(t, SYM_Axis)) { out->kind = GFX_FILL_AXIS; return true; }
    if (is_sym(t, SYM_Bottom)) { out->kind = GFX_FILL_BOTTOM; return true; }
    if (is_sym(t, SYM_Top)) { out->kind = GFX_FILL_TOP; return true; }
    if (is_sym(t, SYM_None) || is_sym(t, SYM_False)) { out->kind = GFX_FILL_NONE; return true; }
    if (head_is(t, SYM_List)) {
        size_t n = t->data.function.arg_count;
        if (n == 2 && !head_is(t->data.function.args[0], SYM_List)
            && fill_target(t->data.function.args[0], out)) {
            expr_free(out->style);
            out->style = expr_copy(t->data.function.args[1]);
            return true;
        }
        out->kind = GFX_FILL_NONE;      /* {j} or {{j}, style}: curve to curve */
        return true;
    }
    double v;
    if (gfx_coerce_double(t, &v)) { out->kind = GFX_FILL_VALUE; out->value = v; return true; }
    return false;
}

void gfx_filling_for_curve(const Expr* filling, const Expr* filling_style,
                           size_t i, GfxFill* out) {
    out->kind = GFX_FILL_NONE;
    out->value = 0.0;
    out->style = NULL;
    if (!filling) return;
    Expr* fv = evaluate((Expr*)filling);
    if (head_is(fv, SYM_List) && fv->data.function.arg_count > 0
        && gopt_is_rule(fv->data.function.args[0])) {
        /* {i -> target, ...}: only the curves listed are filled */
        for (size_t k = 0; k < fv->data.function.arg_count; k++) {
            const Expr* r = fv->data.function.args[k];
            if (!gopt_is_rule(r)) continue;
            const Expr* lhs = r->data.function.args[0];
            if (lhs->type == EXPR_INTEGER && lhs->data.integer == (int64_t)(i + 1)) {
                if (!fill_target(r->data.function.args[1], out)) gfx_fill_clear(out);
                break;
            }
        }
    } else if (!fill_target(fv, out)) {
        gfx_fill_clear(out);
    }
    expr_free(fv);
    if (out->kind == GFX_FILL_NONE) { gfx_fill_clear(out); return; }
    if (!out->style && filling_style) {
        Expr* sv = evaluate((Expr*)filling_style);
        if (is_sym(sv, SYM_Automatic) || is_sym(sv, SYM_None)) {
            expr_free(sv);
        } else if (head_is(sv, SYM_List) && sv->data.function.arg_count > 0) {
            out->style = expr_copy(sv->data.function.args[i % sv->data.function.arg_count]);
            expr_free(sv);
        } else {
            out->style = sv;
        }
    } else if (out->style) {
        Expr* sv = evaluate(out->style);
        expr_free(out->style);
        out->style = sv;
    }
}

double gfx_fill_baseline(const GfxFill* f, double ymin, double ymax) {
    switch (f->kind) {
    case GFX_FILL_BOTTOM: return ymin;
    case GFX_FILL_TOP: return ymax;
    case GFX_FILL_VALUE: return f->value;
    default: return 0.0;
    }
}

/* ---------------------------------------------------------- styles --- */

Expr* gfx_style_scope(Expr* style, Expr* prims) {
    if (!style) return prims;
    size_t n = head_is(prims, SYM_List) ? prims->data.function.arg_count : 1;
    Expr** a = malloc(sizeof(Expr*) * (n + 1));
    a[0] = style;
    if (head_is(prims, SYM_List)) {
        for (size_t i = 0; i < n; i++) a[1 + i] = expr_copy(prims->data.function.args[i]);
        expr_free(prims);
    } else {
        a[1] = prims;
    }
    Expr* out = mk_list(a, n + 1);
    free(a);
    return out;
}
