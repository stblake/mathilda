/* Level surfaces on a rectangular grid. Each cube uses the same six
 * tetrahedra about its low-to-high diagonal, so adjacent cubes agree on
 * the diagonal of their common face. All output is ordinary Graphics3D. */
#include "plot3d.h"
#include "plot_common.h"
#include "plotrange.h"
#include "checked_alloc.h"
#include "compile/autocompile.h"
#include "eval.h"
#include "internal.h"
#include "iter.h"
#include "message.h"
#include "sym_names.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double x[3], value;
} IsoPoint;

typedef struct {
    Expr** items;
    size_t n, cap;
} IsoPrims;

typedef struct {
    IsoPoint point;
    int axis;
    size_t next;
    bool used;
} IsoEnd;

/* A boundary segment on a wall of the plot box, endpoints in lexicographic
 * order so the same segment met from two faces compares equal. */
typedef struct {
    double a[3], b[3];
} IsoSeg;

typedef struct {
    bool solid;
    Expr* var[3];
    Expr* body;          /* the sampled field */
    Expr* predicate;     /* RegionPlot3D: the predicate the field was translated
                          * from, sampled where the field is not real; else NULL */
    AutoCompiled* ac;
    double lo[3], hi[3], step[3];
    const Plot3DSampleOpts* opts;
    double* planes[3];
    size_t nplanes[3];
    Expr* pen;
    IsoPrims faces;
    IsoSeg* segs;
    size_t nsegs, segcap;
    IsoEnd* ends;
    size_t nends, capacity;
} IsoGrid;

static bool iso_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

static void iso_push(IsoPrims* p, Expr* e) {
    gfx_prims_push(&p->items, &p->n, &p->cap, e);
}

static Expr* iso_list(IsoPrims* p) {
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), p->items, p->n);
    free(p->items);
    *p = (IsoPrims){0};
    return list;
}

/* The coordinate of node `pos` on axis d. Sampling and extraction both use
 * it, so the last node is exactly hi in both: a field undefined beyond the
 * box (Sqrt[hi - x]) is sampled where its surface is placed. */
static double iso_node(const IsoGrid* g, int d, long pos) {
    return pos == g->opts->shape[d] - 1 ? g->hi[d] : g->lo[d] + (double)pos * g->step[d];
}

/* A sample: a finite real, or +-Infinity by sign (Infinity, an overflowing
 * value), so a field such as x - Infinity or Exp[1000 x] - 1 still classifies
 * its node. NaN when the value is not a real number. */
static double iso_value(const Expr* y) {
    double v;
    if (expr_to_real_double(y, &v)) return v;
    if (iso_head(y, SYM_DirectedInfinity) && y->data.function.arg_count == 1) {
        if (expr_to_real_double(y->data.function.args[0], &v) && (v == 1 || v == -1))
            return v * INFINITY;
        return NAN;
    }
    return plot_sample_real(y, &v) ? v : NAN;
}

static double iso_eval(Expr* body) {
    Expr* y = eval_callback(body);
    double v = iso_value(y);
    expr_free(y);
    return v;
}

static double iso_sample(const IsoGrid* g, const double x[3]) {
    double v;
    /* a field value: Max[-x, Log[x]] at x = 0 is the limit -0., which puts
     * the surface where the region ends (compiled_eval_real_sample) */
    if (g->ac && autocompiled_eval_real_sample(g->ac, x, &v) && !isnan(v)) return v;
    for (int i = 0; i < 3; i++) {
        Expr* value = expr_new_real(x[i]);
        iter_bind(g->var[i], value);
        expr_free(value);
    }
    if (!g->predicate) return iso_eval(g->body);
    /* The signed field translated from a predicate is ours, not the user's:
     * where a term is not real, its Min/Max would print Min::nord / Max::nord
     * (and Check[] would see it). Where it is not real, the predicate itself
     * decides the node, with And/Or's own short-circuit: x <= 0 || Sqrt[x] < 1
     * is inside for every x <= 0. Both are probes of one node, silent as the
     * translation always was (mth_msg_fired_restore hides them from Check). */
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    v = iso_eval(g->body);
    if (isnan(v)) {
        Expr* t = eval_callback(g->predicate);
        v = t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_True ? -1.0
          : t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_False ? 1.0 : NAN;
        expr_free(t);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return v;
}

/* Where the crossing lies between samples a and b; an infinite sample is
 * a sign only, so the crossing is taken at the finite end. */
static double iso_fraction(double a, double b, double level) {
    if (isinf(a) || isinf(b)) return isinf(a) && isinf(b) ? 0.5 : isinf(a) ? 1.0 : 0.0;
    return (level - a) / (b - a);
}

static IsoPoint iso_lerp(IsoPoint a, IsoPoint b, double t) {
    IsoPoint p = {0};
    for (int i = 0; i < 3; i++) p.x[i] = a.x[i] + t * (b.x[i] - a.x[i]);
    return p;
}

/* Require an interior sample for a solid. Treating zero as interior
 * can create two coincident faces along a crease of a compound field.
 * Zero is still the exact crossing, for both < and <=. */
static bool iso_inside(const IsoGrid* g, double value, double level) {
    return g->solid ? value < level : value <= level;
}

/* a is on the inside (low side), b outside. Refine only crossing edges.
 * Linear interpolation gives the exact crossing for an affine field. */
static IsoPoint iso_cut_raw(const IsoGrid* g, IsoPoint a, IsoPoint b, double level) {
    if (b.value == level) return b;
    int depth = g->opts->max_recursion;
    for (int k = 0; k < depth; k++) {
        if (a.value == level) return a;
        IsoPoint m = iso_lerp(a, b, 0.5);
        m.value = iso_sample(g, m.x);
        if (isnan(m.value)) { m.x[0] = NAN; return m; }
        if (m.value == level) return m;
        if (m.value < level) a = m;
        else b = m;
    }
    if (a.value == level) return a;
    return iso_lerp(a, b, iso_fraction(a.value, b.value, level));
}

/* A crossing within rounding of a sample is that sample. A node whose
 * value is the level up to rounding (r^2 == 1 at {2/3, -1/3, -2/3}) would
 * otherwise put the crossings of its edges a few ulps apart, and the faces
 * between them have no area and a random orientation. Every face meeting
 * the edge computes the same crossing, so the surface stays closed. */
static IsoPoint iso_cut(const IsoGrid* g, IsoPoint a, IsoPoint b, double level) {
    IsoPoint p = iso_cut_raw(g, a, b, level);
    if (!isfinite(p.x[0])) return p;
    int axis = 0;
    for (int d = 1; d < 3; d++)
        if (fabs(b.x[d] - a.x[d]) > fabs(b.x[axis] - a.x[axis])) axis = d;
    double t = (p.x[axis] - a.x[axis]) / (b.x[axis] - a.x[axis]);
    if (t < 1e-9) return a;
    if (t > 1 - 1e-9) return b;
    return p;
}

static Expr* iso_vertex(IsoPoint p) {
    return gfx_point3(p.x[0], p.x[1], p.x[2]);
}

static int iso_compare_points(const double* a, const double* b) {
    for (int d = 0; d < 3; d++) {
        if (a[d] < b[d]) return -1;
        if (a[d] > b[d]) return 1;
    }
    return 0;
}

static int iso_compare_segs(const void* a, const void* b) {
    const IsoSeg* p = a;
    const IsoSeg* q = b;
    int c = iso_compare_points(p->a, q->a);
    return c ? c : iso_compare_points(p->b, q->b);
}

/* Edges on a wall of the plot box outline the clipped surface. A face
 * lying in a wall contributes only the edges it shares with a second wall
 * (box edges). A box edge can be met from both of its walls (the caps of a
 * solid), so segments are collected and each drawn once (iso_rim_lines),
 * whichever walls the surface touches. */
static void iso_boundary(IsoGrid* g, const IsoPoint* p, int n) {
    if (!g->pen) return;
    unsigned walls[4] = {0};
    unsigned common = 63;
    for (int i = 0; i < n; i++) {
        for (int d = 0; d < 3; d++) {
            if (p[i].x[d] == g->lo[d]) walls[i] |= 1u << (2*d);
            if (p[i].x[d] == g->hi[d]) walls[i] |= 2u << (2*d);
        }
        common &= walls[i];
    }
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        if (!(walls[i] & walls[j] & ~common)) continue;
        if (g->nsegs == g->segcap) {
            g->segcap = g->segcap ? 2 * g->segcap : 64;
            g->segs = mth_xrealloc(g->segs, g->segcap * sizeof(*g->segs));
        }
        bool swap = iso_compare_points(p[i].x, p[j].x) > 0;
        IsoSeg* s = &g->segs[g->nsegs++];
        memcpy(s->a, (swap ? p[j] : p[i]).x, sizeof s->a);
        memcpy(s->b, (swap ? p[i] : p[j]).x, sizeof s->b);
    }
}

/* One Line per distinct boundary segment collected for this level. */
static Expr* iso_rim_lines(IsoGrid* g) {
    qsort(g->segs, g->nsegs, sizeof(*g->segs), iso_compare_segs);
    IsoPrims lines = {0};
    for (size_t i = 0; i < g->nsegs; i++) {
        if (i && !iso_compare_segs(&g->segs[i - 1], &g->segs[i])) continue;
        Expr* ends[2] = { gfx_point3(g->segs[i].a[0], g->segs[i].a[1], g->segs[i].a[2]),
                          gfx_point3(g->segs[i].b[0], g->segs[i].b[1], g->segs[i].b[2]) };
        Expr* segment = expr_new_function(expr_new_symbol(SYM_List), ends, 2);
        iso_push(&lines, expr_new_function(expr_new_symbol(SYM_Line), &segment, 1));
    }
    g->nsegs = 0;
    return iso_list(&lines);
}

/* The volume plots start with the second palette colour, then the first. */
static Expr* iso_color(size_t index) {
    return palette_color(index < 2 ? 1 - index : index);
}

/* Endpoints 2j and 2j+1 are a segment. Sorting pointers preserves these
 * pairs and lets us link neighbouring segments without moving vertices. */
static int iso_compare_ends(const void* a, const void* b) {
    const IsoEnd* p = *(IsoEnd* const*)a;
    const IsoEnd* q = *(IsoEnd* const*)b;
    if (p->axis != q->axis) return p->axis - q->axis;
    for (int d = 0; d < 3; d++) {
        if (p->point.x[d] < q->point.x[d]) return -1;
        if (p->point.x[d] > q->point.x[d]) return 1;
    }
    return 0;
}

static Expr* iso_mesh_lines(IsoGrid* g) {
    size_t n = g->nends;
    IsoEnd* ends = g->ends;
    IsoEnd** order = mth_xmalloc(n * sizeof(*order));
    for (size_t i = 0; i < n; i++) {
        order[i] = &ends[i];
        ends[i].next = n;
    }
    qsort(order, n, sizeof(*order), iso_compare_ends);
    for (size_t i = 0, j; i < n; i = j) {
        j = i + 1;
        while (j < n && iso_compare_ends(&order[i], &order[j]) == 0) j++;
        /* At a branch there is no unique continuation. Stop all paths
         * there, keeping every edge and avoiding a spurious connection. */
        if (j == i + 2) {
            order[i]->next = (size_t)(order[i + 1] - ends);
            order[i + 1]->next = (size_t)(order[i] - ends);
        }
    }
    free(order);

    IsoPrims lines = {0};
    /* Walk open paths from their ends first, then the remaining cycles. */
    for (int pass = 0; pass < 2; pass++) {
        for (size_t i = 0; i < n; i++) {
            if (ends[i].used || (!pass && ends[i].next != n)) continue;
            IsoPrims path = {0};
            iso_push(&path, iso_vertex(ends[i].point));
            size_t k = i;
            while (k < n && !ends[k].used) {
                size_t other = k ^ 1;
                ends[k].used = ends[other].used = true;
                iso_push(&path, iso_vertex(ends[other].point));
                k = ends[other].next;
            }
            Expr* pts = iso_list(&path);
            iso_push(&lines, expr_new_function(expr_new_symbol(SYM_Line), &pts, 1));
        }
    }
    g->nends = 0;
    return iso_list(&lines);
}

/* Slice the emitted face by the shared mesh planes. The half-open edge
 * rule counts a vertex on the plane once. */
static void iso_mesh(IsoGrid* g, const IsoPoint* p, int n) {
    for (int axis = 0; axis < 3; axis++) {
        for (size_t k = 0; k < g->nplanes[axis]; k++) {
            double level = g->planes[axis][k];
            IsoPoint cut[2];
            int count = 0;
            for (int i = 0; i < n && count < 2; i++) {
                IsoPoint a = p[i], b = p[(i + 1) % n];
                double u = a.x[axis], v = b.x[axis];
                if ((u < level) == (v < level)) continue;
                /* Use the same endpoint order on both sides of a shared
                 * edge. A cut through a grid vertex keeps it exactly. */
                if (u > v) { IsoPoint tmp = a; a = b; b = tmp; }
                double lo = a.x[axis], hi = b.x[axis];
                cut[count] = hi == level ? b : iso_lerp(a, b, (level - lo) / (hi - lo));
                cut[count++].x[axis] = level;
            }
            if (count != 2 || !memcmp(cut[0].x, cut[1].x, sizeof cut[0].x)) continue;
            if (g->nends == g->capacity) {
                g->capacity = g->capacity ? 2 * g->capacity : 64;
                g->ends = mth_xrealloc(g->ends, g->capacity * sizeof(*g->ends));
            }
            for (int i = 0; i < 2; i++)
                g->ends[g->nends++] = (IsoEnd){ .point = cut[i], .axis = axis };
        }
    }
}

/* Twice the vector area of a polygon (Newell's normal); for a non-planar
 * quad it is the mean normal of its two triangles about either diagonal. */
static void iso_normal(const IsoPoint* p, int n, double N[3]) {
    N[0] = N[1] = N[2] = 0;
    for (int i = 0; i < n; i++) {
        const double* a = p[i].x;
        const double* b = p[(i + 1) % n].x;
        N[0] += (a[1] - b[1]) * (a[2] + b[2]);
        N[1] += (a[2] - b[2]) * (a[0] + b[0]);
        N[2] += (a[0] - b[0]) * (a[1] + b[1]);
    }
}

static double iso_dot(const double* a, const double* b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* Emit one polygon, its front toward `dir` (the high side). */
static void iso_emit(IsoGrid* g, const IsoPoint* p, int n, const double dir[3]) {
    double N[3], centre[3] = {0};
    iso_normal(p, n, N);
    double side = iso_dot(N, dir);
    /* Collinear vertices (a crossing that met a sample on the level): no
     * area and no orientation, and nothing to draw. Relative to the
     * polygon's own size, so a small but well-shaped face is kept. */
    double extent = 0;
    for (int i = 0; i < n; i++)
        for (int d = 0; d < 3; d++) {
            double e = fabs(p[(i + 1) % n].x[d] - p[i].x[d]);
            if (e > extent) extent = e;
            centre[d] += p[i].x[d] / n;
        }
    if (side == 0.0 || !(sqrt(iso_dot(N, N)) > 1e-12 * extent * extent)) return;
    Expr* region = g->opts->region_function;
    if (region && !eval_region3(region, centre[0], centre[1], centre[2])) return;
    Expr* color = g->opts->color_function;
    if (color)
        iso_push(&g->faces, eval_color_function3(color, centre[0], centre[1], centre[2],
                 g->lo[0], g->hi[0], g->lo[1], g->hi[1], g->lo[2], g->hi[2],
                 g->opts->color_function_scaling));
    Expr* vertices[4];
    for (int i = 0; i < n; i++) vertices[i] = iso_vertex(p[side > 0 ? i : n - 1 - i]);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), vertices, (size_t)n);
    iso_push(&g->faces, expr_new_function(expr_new_symbol(SYM_Polygon), &list, 1));
    iso_mesh(g, p, n);
    iso_boundary(g, p, n);
}

/* `dir` points from the inside of the face's cell toward its outside. For
 * a tetrahedron it is the centroid of the high vertices less that of the
 * low ones: for an affine field its dot with the gradient is the mean high
 * value less the mean low value, so it is positive whatever the shape. */
static void iso_face(IsoGrid* g, IsoPoint* p, int n, const double dir[3]) {
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (!isfinite(p[i].x[0])) return;
        if (!count || memcmp(p[i].x, p[count - 1].x, sizeof p[i].x)) p[count++] = p[i];
    }
    if (count > 1 && !memcmp(p[0].x, p[count - 1].x, sizeof p[0].x)) count--;
    if (count < 3) return;
    n = count;
    if (n == 4) {
        /* A bent quad whose two halves face opposite ways about this
         * diagonal is drawn as two triangles, each oriented on its own. */
        IsoPoint t1[3] = { p[0], p[1], p[2] }, t2[3] = { p[0], p[2], p[3] };
        double n1[3], n2[3];
        iso_normal(t1, 3, n1);
        iso_normal(t2, 3, n2);
        if ((iso_dot(n1, dir) > 0) != (iso_dot(n2, dir) > 0)) {
            iso_emit(g, t1, 3, dir);
            iso_emit(g, t2, 3, dir);
            return;
        }
    }
    iso_emit(g, p, n, dir);
}

static void iso_tetra(IsoGrid* g, const IsoPoint* v, double level) {
    IsoPoint low[4], high[4], cuts[4];
    int a = 0, b = 0;
    for (int i = 0; i < 4; i++) {
        if (isnan(v[i].value)) return;
        if (iso_inside(g, v[i].value, level)) low[a++] = v[i];
        else high[b++] = v[i];
    }
    if (!a || !b) return;
    int k = 0;
    for (int i = 0; i < a; i++)
        for (int j = 0; j < b; j++)
            cuts[k++] = iso_cut(g, low[i], high[j], level);
    /* In the two-by-two case walk the four crossings around the perimeter. */
    if (k == 4) { IsoPoint tmp = cuts[2]; cuts[2] = cuts[3]; cuts[3] = tmp; }
    double dir[3];
    for (int d = 0; d < 3; d++) {
        double hs = 0, ls = 0;
        for (int i = 0; i < b; i++) hs += high[i].x[d];
        for (int i = 0; i < a; i++) ls += low[i].x[d];
        dir[d] = hs / b - ls / a;
    }
    iso_face(g, cuts, k, dir);
}

/* A level surface lying in a wall of the box, the field below the level
 * inside: a tetrahedron with three samples exactly on the level, on one
 * wall, and the fourth strictly inside. No edge crosses, but the face is
 * the surface (x == 1 on {x, -1, 1}). With the field above the level
 * inside, the ordinary crossing rule already draws it (x == -1). Only a
 * wall face, so a zero sheet inside the box is drawn once, not twice. */
static void iso_wall_sheet(IsoGrid* g, const IsoPoint* v, double level) {
    IsoPoint tri[3];
    int k = 0, below = -1;
    for (int i = 0; i < 4; i++) {
        if (v[i].value == level) { if (k == 3) return; tri[k++] = v[i]; }
        else if (v[i].value < level) below = i;
        else return;
    }
    if (k != 3 || below < 0) return;
    unsigned common = 63;
    for (int i = 0; i < 3; i++) {
        unsigned walls = 0;
        for (int d = 0; d < 3; d++) {
            if (tri[i].x[d] == g->lo[d]) walls |= 1u << (2*d);
            if (tri[i].x[d] == g->hi[d]) walls |= 2u << (2*d);
        }
        common &= walls;
    }
    if (!common) return;
    double dir[3];
    for (int d = 0; d < 3; d++)
        dir[d] = (tri[0].x[d] + tri[1].x[d] + tri[2].x[d]) / 3 - v[below].x[d];
    iso_face(g, tri, 3, dir);
}

/* Close a solid against the six sides of the sampling box. Each
 * tetrahedron contributes one triangle on the low face of its last
 * axis and one on the high face of its first axis. Clip those triangles
 * with precisely the same crossings as the interior surface. */
static void iso_cap(IsoGrid* g, const IsoPoint* v, int axis, int side) {
    IsoPoint poly[4];
    int n = 0;
    for (int i = 0; i < 3; i++) {
        IsoPoint a = v[i], b = v[(i + 1) % 3];
        if (isnan(a.value)) return;
        if (a.value < 0) poly[n++] = a;
        if ((a.value < 0) != (b.value < 0))
            poly[n++] = a.value < 0 ? iso_cut(g, a, b, 0.0) : iso_cut(g, b, a, 0.0);
    }
    if (!n) return;
    double dir[3] = {0};
    dir[axis] = side;
    iso_face(g, poly, n, dir);
}

static void iso_extract(IsoGrid* g, const double* samples, double level) {
    static const int perm[6][3] = {
        {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0}
    };
    const long* n = g->opts->shape;
    long index[3];
    for (index[2] = 0; index[2] + 1 < n[2] && !eval_unwind_pending(); index[2]++)
    for (index[1] = 0; index[1] + 1 < n[1]; index[1]++)
    for (index[0] = 0; index[0] + 1 < n[0]; index[0]++) {
        IsoPoint cube[8];
        int mask = 0;
        for (int i = 0; i < 8; i++) {
            size_t at = 0;
            for (int d = 2; d >= 0; d--) {
                long pos = index[d] + ((i >> d) & 1);
                cube[i].x[d] = iso_node(g, d, pos);
                at = at * (size_t)n[d] + (size_t)pos;
            }
            cube[i].value = samples[at];
            if (iso_inside(g, cube[i].value, level)) mask |= 1 << i;
        }
        if (!mask) continue;
        /* A full cube matters only on the box: a solid's caps, or a level
         * surface lying in a wall. */
        if (mask == 255 && index[0] && index[1] && index[2] && index[0] + 2 < n[0] &&
            index[1] + 2 < n[1] && index[2] + 2 < n[2]) continue;
        for (int t = 0; t < 6; t++) {
            const int* p = perm[t];
            IsoPoint v[4] = { cube[0], cube[1 << p[0]], cube[7 ^ (1 << p[2])], cube[7] };
            if (mask != 255) iso_tetra(g, v, level);
            if (!g->solid) iso_wall_sheet(g, v, level);
            if (g->solid) {
                if (!index[p[2]]) iso_cap(g, v, p[2], -1);
                if (index[p[0]] + 2 == n[p[0]]) iso_cap(g, v + 1, p[0], 1);
            }
        }
    }
}

/* Keep the difference held until all three iterators are local. */
static Expr* iso_difference(Expr* lhs, Expr* rhs) {
    Expr* neg[2] = { expr_new_integer(-1), expr_copy(rhs) };
    Expr* diff[2] = { expr_copy(lhs), expr_new_function(expr_new_symbol(SYM_Times), neg, 2) };
    return expr_new_function(expr_new_symbol(SYM_Plus), diff, 2);
}

/* Negative inside, positive outside. Both strict and non-strict bounds
 * describe the same geometric boundary at zero. If any term is not a
 * supported inequality, leave the entire predicate to the evaluator. */
static Expr* iso_signed(Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    /* An equation bounds no volume and excluding one removes none: the
     * field is |lhs - rhs| (never below zero, so never inside) and a
     * constant -1 (inside everywhere). Translating x != 0 as -|x| would cut
     * a slab out of the box wherever a sample row lies on x = 0. */
    bool negated = h == SYM_Not && n == 1 && (iso_head(a[0], SYM_Equal) || iso_head(a[0], SYM_Unequal))
                   && a[0]->data.function.arg_count == 2;
    if (negated) {
        h = iso_head(a[0], SYM_Equal) ? SYM_Unequal : SYM_Equal;
        a = a[0]->data.function.args;
        n = 2;
    }
    if (h == SYM_Equal && n == 2)
        return expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ iso_difference(a[0], a[1]) }, 1);
    if (h == SYM_Unequal && n == 2) return expr_new_real(-1.0);
    if (h == SYM_Not && n == 1) {
        Expr* inner = iso_signed(a[0]);
        if (!inner) return NULL;
        Expr* neg[2] = { expr_new_integer(-1), inner };
        return expr_new_function(expr_new_symbol(SYM_Times), neg, 2);
    }

    bool logical = h == SYM_And || h == SYM_Or;
    bool mixed = h == SYM_Inequality;
    if (n < 2 || (mixed && n % 2 == 0)) return NULL;
    size_t count = logical ? n : mixed ? n / 2 : n - 1;
    Expr** terms = mth_xmalloc(count * sizeof(*terms));
    for (size_t i = 0; i < count; i++) {
        Expr* term = NULL;
        if (logical) term = iso_signed(a[i]);
        else {
            size_t j = mixed ? 2*i : i;
            Expr* lhs = a[j];
            Expr* rhs = a[j + (mixed ? 2 : 1)];
            const char* op = h;
            if (mixed && a[j + 1]->type == EXPR_SYMBOL) op = a[j + 1]->data.symbol.name;
            /* A comparison like x < x has no crossing. Preserve its truth value. */
            if (expr_eq(lhs, rhs)) op = NULL;
            if (op == SYM_Less || op == SYM_LessEqual) term = iso_difference(lhs, rhs);
            if (op == SYM_Greater || op == SYM_GreaterEqual) term = iso_difference(rhs, lhs);
        }
        if (!term) {
            for (size_t k = 0; k < i; k++) expr_free(terms[k]);
            free(terms);
            return NULL;
        }
        terms[i] = term;
    }
    Expr* result = count == 1 ? terms[0]
                 : expr_new_function(expr_new_symbol(h == SYM_Or ? SYM_Min : SYM_Max), terms, count);
    free(terms);
    return result;
}

/* The sampled field. For a solid translated to a signed field, *predicate
 * is set to the predicate (borrowed), sampled where the field is not real. */
static Expr* iso_field(Expr* body, bool solid, Expr** predicate) {
    *predicate = NULL;
    if (solid) {
        Expr* field = iso_signed(body);
        if (field) { *predicate = body; return field; }
        Expr* args[3] = { expr_copy(body), expr_new_real(-1.0), expr_new_real(1.0) };
        return expr_new_function(expr_new_symbol(SYM_If), args, 3);
    }
    if (iso_head(body, SYM_Equal) && body->data.function.arg_count == 2)
        return iso_difference(body->data.function.args[0], body->data.function.args[1]);
    return expr_copy(body);
}

/* Contours for a scalar field: `count` equally spaced levels (count < 0:
 * the default three), or the explicit `values`. */
typedef struct {
    long count;
    double* values;
    size_t nvalues;
    bool explicit_list;
} IsoLevels;

static void iso_bad_contours(const char* head, const Expr* spec) {
    char* text = expr_to_string((Expr*)spec);
    mth_message(head, "ctrs", "Value of option Contours -> %s is not Automatic, None, "
                "a non-negative integer, or a list of real levels.", text ? text : "?");
    free(text);
}

/* Read Contours once per plot, reporting a value that names no levels
 * instead of quietly drawing the default ones (or none). */
static void iso_read_levels(const char* head, Expr* spec, IsoLevels* out) {
    *out = (IsoLevels){ .count = -1 };
    if (!spec) return;
    Expr* v = evaluate(spec);
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) {
    } else if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) {
        out->count = 0;
    } else if (v->type == EXPR_INTEGER && v->data.integer >= 0) {
        out->count = v->data.integer > 1000 ? 1000 : (long)v->data.integer;
    } else if (iso_head(v, SYM_List)) {
        size_t n = v->data.function.arg_count;
        out->explicit_list = true;
        out->values = mth_xmalloc((n ? n : 1) * sizeof(double));
        bool bad = false;
        for (size_t k = 0; k < n; k++) {
            double level;
            if (numericize_bound(v->data.function.args[k], &level))
                out->values[out->nvalues++] = level;
            else bad = true;
        }
        if (bad) iso_bad_contours(head, v);
    } else {
        iso_bad_contours(head, v);
    }
    expr_free(v);
}

/* min/max: the range of the non-NaN samples, infinities included (does a
 * level lie inside it?); fmin/fmax: of the finite ones, which space the
 * default levels. */
static void iso_draw_levels(IsoGrid* g, const double* grid, double min, double max,
                            double fmin, double fmax, bool equation,
                            const IsoLevels* levels, Expr* style, size_t index,
                            size_t nbodies, IsoPrims* out) {
    bool explicit_list = !equation && !g->solid && levels->explicit_list;
    size_t count = (g->solid || equation) ? 1 : 3;
    if (explicit_list) count = levels->nvalues;
    else if (!g->solid && !equation && levels->count >= 0) count = (size_t)levels->count;
    for (size_t k = 0; k < count && !eval_unwind_pending(); k++) {
        double level = 0;
        if (explicit_list) level = levels->values[k];
        else if (!g->solid && !equation) {
            if (!(fmin < fmax)) continue;
            level = fmin + (fmax - fmin) * ((double)(k + 1) / (double)(count + 1));
        }
        if (!g->solid && (level < min || level > max || min == max)) continue;

        iso_extract(g, grid, level);
        if (g->faces.n) {
            size_t color_index = nbodies > 1 ? index : k;
            Expr* base = iso_color(color_index);
            bool scoped = false;
            Expr* selected = plot_curve_style(style, color_index, base, &scoped);
            expr_free(base);
            iso_push(out, gfx_style_scope(selected, iso_list(&g->faces)));
        }
        if (g->nsegs)
            iso_push(out, gfx_style_scope(expr_copy(g->pen), iso_rim_lines(g)));
        if (g->nends) {
            Expr* pen = g->opts->mesh_style ? evaluate(g->opts->mesh_style) : NULL;
            if (!pen || (pen->type == EXPR_SYMBOL && pen->data.symbol.name == SYM_Automatic)) {
                expr_free(pen);
                pen = expr_new_function(expr_new_symbol(SYM_GrayLevel),
                                        (Expr*[]){ expr_new_real(0.2) }, 1);
            }
            iso_push(out, gfx_style_scope(pen, iso_mesh_lines(g)));
        }
    }
}

/* One field evaluation per node, shared across all contour levels. */
static Expr* iso_surfaces(IsoGrid* g, Expr** bodies, size_t count,
                          const IsoLevels* levels, Expr* style, double* samples) {
    IsoPrims result = {0};
    const long* n = g->opts->shape;
    const Expr* vars[3];
    IterShadow saved[3];
    for (int i = 0; i < 3; i++) {
        vars[i] = g->var[i];
        saved[i] = iter_spec_shadow(g->var[i]);
        g->step[i] = (g->hi[i] - g->lo[i]) / (n[i] - 1);
        g->planes[i] = gfx_mesh_positions(&g->opts->mesh.axis[i], g->lo[i], g->hi[i],
                                          n[i], n[i], &g->nplanes[i]);
    }

    for (size_t i = 0; i < count && !eval_unwind_pending(); i++) {
        g->body = iso_field(bodies[i], g->solid, &g->predicate);
        g->ac = autocompile_new(g->body, vars, 3);
        size_t pos = 0;
        double min = INFINITY, max = -INFINITY, fmin = INFINITY, fmax = -INFINITY;
        for (long k = 0; k < n[2] && !eval_unwind_pending(); k++)
        for (long j = 0; j < n[1]; j++)
        for (long l = 0; l < n[0]; l++) {
            double xyz[3] = { iso_node(g, 0, l), iso_node(g, 1, j), iso_node(g, 2, k) };
            double v = iso_sample(g, xyz);
            samples[pos++] = v;
            if (v < min) min = v;
            if (v > max) max = v;
            if (isfinite(v) && v < fmin) fmin = v;
            if (isfinite(v) && v > fmax) fmax = v;
        }
        if (min <= max && !eval_unwind_pending())
            iso_draw_levels(g, samples, min, max, fmin, fmax, iso_head(bodies[i], SYM_Equal),
                            levels, style, i, count, &result);
        autocompiled_free(g->ac);
        expr_free(g->body);
        g->predicate = NULL;
    }

    for (int i = 2; i >= 0; i--) {
        iter_spec_restore(g->var[i], saved[i]);
        free(g->planes[i]);
    }
    free(g->ends);
    free(g->segs);
    return iso_list(&result);
}

/* Heads whose meaning is their form: an equation is a level surface, a
 * predicate a solid. A body that only evaluates to one (a symbol holding
 * it, a function returning it) is classified by its value. */
static bool iso_classified(const Expr* e) {
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_True || e->data.symbol.name == SYM_False;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_List) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (iso_classified(e->data.function.args[i])) return true;
        return false;
    }
    return h == SYM_Equal || h == SYM_Unequal || h == SYM_Less || h == SYM_LessEqual
        || h == SYM_Greater || h == SYM_GreaterEqual || h == SYM_Inequality
        || h == SYM_And || h == SYM_Or || h == SYM_Not;
}

static Expr* implicit_plot(Expr* res, bool solid) {
    if (res->data.function.arg_count < 4) return NULL;
    const char* name = res->data.function.head->data.symbol.name;
    Expr** args = res->data.function.args;
    Expr* flat = plot_splice_option_lists(res, 4);
    if (flat) return flat;
    IsoGrid grid = { .solid = solid };
    for (int d = 0; d < 3; d++) {
        Expr* spec = args[d + 1];
        if (!plot_range_bounds(name, spec, &grid.lo[d], &grid.hi[d])) return NULL;
        grid.var[d] = spec->data.function.args[0];
    }
    if (iso_head(args[0], SYM_List) && !args[0]->data.function.arg_count) return NULL;
    /* The body is held. Evaluate it with the iterators blocked, as for a
     * body that only becomes a list; an equation or predicate held in a
     * symbol (eq = x^2 + y^2 + z^2 == 1) must also be seen as one, since
     * the head decides what is drawn. The value is used in this call, not
     * re-dispatched, so a body whose value changes on every evaluation
     * cannot loop. */
    Expr* value = plot_eval_body_blocked(res, 3);
    if (value && eval_unwind_pending()) return value;   /* the body threw */
    if (value && (expr_eq(value, args[0]) || !((iso_head(value, SYM_List)
            && !iso_head(args[0], SYM_List)) || iso_classified(value)))) {
        expr_free(value);
        value = NULL;
    }
    if (value && iso_head(value, SYM_List) && !value->data.function.arg_count) {
        expr_free(value);
        return NULL;
    }
    Expr* body = value ? value : args[0];
    Plot3DSampleOpts opts;
    Expr** pass = NULL;
    Expr* style = NULL;
    size_t npass = 0;
    if (!plot3d_split_options(res, 3, &opts, &pass, &npass, &style)) {
        expr_free(value);
        return NULL;
    }
    grid.opts = &opts;
    int64_t xy;
    double* samples = NULL;
    if (mth_count_mul(opts.shape[0], opts.shape[1], &xy)
        && mth_alloc2_ok(xy, opts.shape[2], sizeof(double)))
        samples = malloc((size_t)xy * (size_t)opts.shape[2] * sizeof(double));
    if (!samples) {
        for (size_t i = 0; i < npass; i++) expr_free(pass[i]);
        free(pass);
        expr_free(style);
        gfx_mesh_free(&opts.mesh);
        expr_free(value);
        return mth_nomem_abort();
    }
    Expr* bodies = iso_head(body, SYM_List)
                 ? internal_flatten((Expr*[]){ expr_copy(body) }, 1)
                 : expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(body) }, 1);
    size_t count = bodies->data.function.arg_count;
    Expr** fields = bodies->data.function.args;
    IsoLevels levels;
    iso_read_levels(name, solid ? NULL : opts.contours, &levels);
    grid.pen = opts.boundary ? evaluate(opts.boundary) : expr_new_symbol(SYM_Automatic);
    if (grid.pen && grid.pen->type == EXPR_SYMBOL) {
        if (grid.pen->data.symbol.name == SYM_None) {
            expr_free(grid.pen);
            grid.pen = NULL;
        } else if (grid.pen->data.symbol.name == SYM_Automatic) {
            expr_free(grid.pen);
            grid.pen = expr_new_function(expr_new_symbol(SYM_GrayLevel),
                                         (Expr*[]){ expr_new_integer(0) }, 1);
        }
    }
    Expr* prims = iso_surfaces(&grid, fields, count, &levels, style, samples);
    expr_free(grid.pen);
    free(levels.values);
    free(samples);
    gfx_mesh_free(&opts.mesh);
    if (gopt_find(res, SYM_PlotRange)) {
        gfx_store_plot_range(name, pass, &npass, prims, 3, 3, grid.lo, grid.hi);
    } else {
        Expr* range[2] = { expr_new_symbol(SYM_PlotRange), gfx_range_value(grid.lo, grid.hi, 3) };
        pass[npass++] = expr_new_function(expr_new_symbol(SYM_Rule), range, 2);
    }
    Expr* legends = opts.legends ? evaluate(opts.legends) : NULL;
    if (legends && !style) {
        IsoPrims swatches = {0};
        for (size_t i = 0; i < count; i++) iso_push(&swatches, iso_color(i));
        style = iso_list(&swatches);
    }
    Expr* meta = build_legend_meta_styled(legends, fields, count, NULL, style);
    expr_free(legends);
    expr_free(style);
    expr_free(bodies);
    expr_free(value);
    Expr** out = malloc((npass + 2) * sizeof(*out));
    out[0] = prims;
    for (size_t i = 0; i < npass; i++) out[i + 1] = pass[i];
    free(pass);
    if (meta) out[++npass] = meta;
    Expr* result = expr_new_function(expr_new_symbol(SYM_Graphics3D), out, npass + 1);
    free(out);
    return result;
}

/* ContourPlot3D[f], ContourPlot3D[f, x, y, z] and RegionPlot3D[pred],
 * RegionPlot3D[pred, x, y, z] (with or without options): the ranges are
 * estimated (ContourPlot3D`EstimatePlotRange, RegionPlot3D`EstimatePlotRange;
 * docs/design/plot_range_estimation.md §20) and plotted over. */
static Expr* implicit_plot_auto(Expr* res, bool solid) {
    PrPlotKind kind = solid ? PR_KIND_REGION3D : PR_KIND_CONTOUR3D;
    if (res->data.function.arg_count >= 1 && plot_auto_range_form(res, kind)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, kind, solid ? "RegionPlot3D" : "ContourPlot3D");
        if (!rw) return NULL;
        Expr* out = implicit_plot(rw, solid);
        expr_free(rw);
        return out;
    }
    return implicit_plot(res, solid);
}

Expr* builtin_contourplot3d(Expr* res) {
    return implicit_plot_auto(res, false);
}

Expr* builtin_regionplot3d(Expr* res) {
    return implicit_plot_auto(res, true);
}
