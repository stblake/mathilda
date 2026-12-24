/* Level surfaces on a rectangular grid. Each cube uses the same six
 * tetrahedra about its low-to-high diagonal, so adjacent cubes agree on
 * the diagonal of their common face. All output is ordinary Graphics3D. */
#include "plot3d.h"
#include "plot_common.h"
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

typedef struct {
    bool solid;
    Expr* var[3];
    Expr* body;
    AutoCompiled* ac;
    double lo[3], hi[3], step[3];
    const Plot3DSampleOpts* opts;
    double* planes[3];
    size_t nplanes[3];
    Expr* pen;
    IsoPrims faces, rim;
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

static double iso_sample(const IsoGrid* g, const double x[3]) {
    double v;
    if (g->ac && autocompiled_eval_real(g->ac, x, &v) && isfinite(v)) return v;
    for (int i = 0; i < 3; i++) {
        Expr* value = expr_new_real(x[i]);
        iter_bind(g->var[i], value);
        expr_free(value);
    }
    Expr* y = eval_callback(g->body);
    bool ok = gfx_coerce_double(y, &v) && isfinite(v);
    expr_free(y);
    return ok ? v : NAN;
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
static IsoPoint iso_cut(const IsoGrid* g, IsoPoint a, IsoPoint b, double level) {
    if (b.value == level) return b;
    int depth = g->opts->max_recursion;
    for (int k = 0; k < depth; k++) {
        if (a.value == level) return a;
        IsoPoint m = iso_lerp(a, b, 0.5);
        m.value = iso_sample(g, m.x);
        if (!isfinite(m.value)) { m.x[0] = NAN; return m; }
        if (m.value == level) return m;
        if (m.value < level) a = m;
        else b = m;
    }
    if (a.value == level) return a;
    return iso_lerp(a, b, (level - a.value) / (b.value - a.value));
}

static Expr* iso_vertex(IsoPoint p) {
    return gfx_point3(p.x[0], p.x[1], p.x[2]);
}

static void iso_line(IsoPrims* lines, IsoPoint a, IsoPoint b) {
    Expr* ends[2] = { iso_vertex(a), iso_vertex(b) };
    Expr* segment = expr_new_function(expr_new_symbol(SYM_List), ends, 2);
    iso_push(lines, expr_new_function(expr_new_symbol(SYM_Line), &segment, 1));
}

/* Edges on a wall of the plot box outline the clipped surface. A face
 * lying in a wall contributes only box edges, each from one wall. */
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
        unsigned edge = (walls[i] & walls[j]) & ~common;
        if (edge > common) iso_line(&g->rim, p[i], p[j]);
    }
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

static void iso_face(IsoGrid* g, IsoPoint* p, int n, IsoPoint outside) {
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (!isfinite(p[i].x[0])) return;
        if (!count || memcmp(p[i].x, p[count - 1].x, sizeof p[i].x)) p[count++] = p[i];
    }
    if (count > 1 && !memcmp(p[0].x, p[count - 1].x, sizeof p[0].x)) count--;
    if (count < 3) return;
    n = count;

    /* Orient the front of each face toward the high side. */
    double centre[3] = {0}, u[3], v[3], side = 0;
    for (int d = 0; d < 3; d++) {
        u[d] = p[1].x[d] - p[0].x[d];
        v[d] = p[2].x[d] - p[0].x[d];
        for (int i = 0; i < n; i++) centre[d] += p[i].x[d] / n;
    }
    for (int d = 0; d < 3; d++) {
        int j = (d + 1) % 3, k = (d + 2) % 3;
        side += (u[j] * v[k] - u[k] * v[j]) * (outside.x[d] - p[0].x[d]);
    }
    if (side == 0.0) return;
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

static void iso_tetra(IsoGrid* g, const IsoPoint* v, double level) {
    IsoPoint low[4], high[4], cuts[4];
    int a = 0, b = 0;
    for (int i = 0; i < 4; i++) {
        if (!isfinite(v[i].value)) return;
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
    /* A sample exactly on the level cannot orient the face. Reflect
     * an interior point through the first crossing in this case. */
    IsoPoint outside = high[0];
    if (outside.value == level)
        for (int d = 0; d < 3; d++) outside.x[d] = 2 * cuts[0].x[d] - low[0].x[d];
    iso_face(g, cuts, k, outside);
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
        if (!isfinite(a.value)) return;
        if (a.value < 0) poly[n++] = a;
        if ((a.value < 0) != (b.value < 0))
            poly[n++] = a.value < 0 ? iso_cut(g, a, b, 0.0) : iso_cut(g, b, a, 0.0);
    }
    if (!n) return;
    IsoPoint outside = v[0];
    outside.x[axis] += side * g->step[axis];
    iso_face(g, poly, n, outside);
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
                cube[i].x[d] = pos == n[d] - 1 ? g->hi[d] : g->lo[d] + pos * g->step[d];
                at = at * (size_t)n[d] + (size_t)pos;
            }
            cube[i].value = samples[at];
            if (iso_inside(g, cube[i].value, level)) mask |= 1 << i;
        }
        if (!mask) continue;
        if (mask == 255 && (!g->solid ||
            (index[0] && index[1] && index[2] && index[0] + 2 < n[0] &&
             index[1] + 2 < n[1] && index[2] + 2 < n[2]))) continue;
        for (int t = 0; t < 6; t++) {
            const int* p = perm[t];
            IsoPoint v[4] = { cube[0], cube[1 << p[0]], cube[7 ^ (1 << p[2])], cube[7] };
            if (mask != 255) iso_tetra(g, v, level);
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

static Expr* iso_field(Expr* body, bool solid) {
    if (solid) {
        Expr* field = iso_signed(body);
        if (field) return field;
        Expr* args[3] = { expr_copy(body), expr_new_real(-1.0), expr_new_real(1.0) };
        return expr_new_function(expr_new_symbol(SYM_If), args, 3);
    }
    if (iso_head(body, SYM_Equal) && body->data.function.arg_count == 2)
        return iso_difference(body->data.function.args[0], body->data.function.args[1]);
    return expr_copy(body);
}

static void iso_draw_levels(IsoGrid* g, const double* grid, double min, double max,
                            bool equation, Expr* levels, Expr* style, size_t index,
                            size_t nbodies, IsoPrims* out) {
    if (equation) levels = NULL;
    bool explicit_list = iso_head(levels, SYM_List);
    size_t count = (g->solid || equation) ? 1 : 3;
    if (explicit_list) count = levels->data.function.arg_count;
    else if (levels && levels->type == EXPR_INTEGER && levels->data.integer >= 0)
        count = levels->data.integer > 1000 ? 1000 : (size_t)levels->data.integer;
    for (size_t k = 0; k < count && !eval_unwind_pending(); k++) {
        double level = 0;
        if (explicit_list) {
            if (!numericize_bound(levels->data.function.args[k], &level)) continue;
        } else if (!g->solid && !equation)
            level = min + (max - min) * ((double)(k + 1) / (double)(count + 1));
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
        if (g->rim.n)
            iso_push(out, gfx_style_scope(expr_copy(g->pen), iso_list(&g->rim)));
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
                          Expr* levels, Expr* style, double* samples) {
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
        g->body = iso_field(bodies[i], g->solid);
        g->ac = autocompile_new(g->body, vars, 3);
        size_t pos = 0;
        double min = INFINITY, max = -INFINITY;
        for (long k = 0; k < n[2] && !eval_unwind_pending(); k++)
        for (long j = 0; j < n[1]; j++)
        for (long l = 0; l < n[0]; l++) {
            double xyz[3] = { g->lo[0] + l * g->step[0], g->lo[1] + j * g->step[1],
                              g->lo[2] + k * g->step[2] };
            double v = iso_sample(g, xyz);
            samples[pos++] = v;
            if (v < min) min = v;
            if (v > max) max = v;
        }
        if (min <= max && !eval_unwind_pending())
            iso_draw_levels(g, samples, min, max, iso_head(bodies[i], SYM_Equal),
                            levels, style, i, count, &result);
        autocompiled_free(g->ac);
        expr_free(g->body);
    }

    for (int i = 2; i >= 0; i--) {
        iter_spec_restore(g->var[i], saved[i]);
        free(g->planes[i]);
    }
    free(g->ends);
    return iso_list(&result);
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
    if (!iso_head(args[0], SYM_List)) {
        Expr* expanded = plot_redispatch_list_body(res, 3);
        if (expanded) return expanded;
    }
    Plot3DSampleOpts opts;
    Expr** pass = NULL;
    Expr* style = NULL;
    size_t npass = 0;
    if (!plot3d_split_options(res, 3, &opts, &pass, &npass, &style)) return NULL;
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
        return mth_nomem_abort();
    }
    Expr* bodies = iso_head(args[0], SYM_List)
                 ? internal_flatten((Expr*[]){ expr_copy(args[0]) }, 1)
                 : expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(args[0]) }, 1);
    size_t count = bodies->data.function.arg_count;
    Expr** fields = bodies->data.function.args;
    Expr* levels = !solid && opts.contours ? evaluate(opts.contours) : NULL;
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
    Expr* prims = iso_surfaces(&grid, fields, count, levels, style, samples);
    expr_free(grid.pen);
    expr_free(levels);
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
    Expr** out = malloc((npass + 2) * sizeof(*out));
    out[0] = prims;
    for (size_t i = 0; i < npass; i++) out[i + 1] = pass[i];
    free(pass);
    if (meta) out[++npass] = meta;
    Expr* result = expr_new_function(expr_new_symbol(SYM_Graphics3D), out, npass + 1);
    free(out);
    return result;
}

Expr* builtin_contourplot3d(Expr* res) {
    return implicit_plot(res, false);
}

Expr* builtin_regionplot3d(Expr* res) {
    return implicit_plot(res, true);
}
