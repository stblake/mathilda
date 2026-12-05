/*
 * nint_region.c -- NIntegrate over a region: NIntegrate[f, {x, y, ...} ∈ reg]
 * (also Element[{x, y}, reg], and x ∈ reg for a one-dimensional region).
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 *
 * Design.  A region is LOWERED, once, at setup, into a short list of pieces,
 * each an ordinary iterated integral the existing engines already integrate
 * well:
 *
 *     ∫_reg f dμ  =  Σ_i  c_i ∫_{box_i} f(φ_i(t)) J_i(t) dt
 *
 * where φ_i maps the piece's coordinates t onto the region, J_i is the
 * measure density (|det Dφ| for a full-dimensional piece, the Gram factor
 * Sqrt[det(Dφᵀ Dφ)] for a curve or surface), and c_i is an exact multiplier
 * (−1 for a polygon hole).  Each piece is handed back to NIntegrate as an
 * ordinary call with the user's options, so WorkingPrecision, PrecisionGoal,
 * Method, auto-compilation and the goal warnings all apply unchanged; nothing
 * symbolic happens at sample time.  The piece coordinates reuse the user's
 * integration variables as their names (the first k of them), and the
 * integrand is rewritten by a simultaneous structural substitution, so no
 * fresh symbols are needed and nothing is evaluated with a variable bound.
 *
 * The maps, by region family:
 *   Rectangle / Cuboid / Interval    the box itself
 *   Disk / Annulus (sectors,         polar coordinates, ρ dρ dθ: the boundary
 *   ellipses)                        is a coordinate line, so a smooth
 *                                    integrand stays smooth (no boundary kink)
 *   Ball / Ellipsoid (n-D)           hyperspherical coordinates, ρ^{n-1} Π sin
 *   Triangle / Simplex / Tetrahedron affine map onto the unit simplex, then
 *   Polygon (ear-clipped; holes)     the Stroud conical collapse onto the unit
 *                                    cube (Jacobian Π (1 - t_i)^{k-i}):
 *                                    a polynomial stays a polynomial
 *   Parallelogram / Parallelepiped   affine image of the unit cube
 *   Hexahedron / Prism / Pyramid     trilinear (isoparametric) map of the unit
 *                                    cube, collapsed vertices for the prism
 *                                    and the pyramid; exact for planar faces
 *   ParametricRegion                 its own parametrisation, |det J| or
 *                                    Sqrt[det(Jᵀ J)] (symbolic D, once)
 *   ImplicitRegion, RegionUnion /    Reduce[cond, vars, Reals] (time-limited,
 *   RegionIntersection /             cached) into a cylindrical decomposition,
 *   RegionDifference                 one dependent-bound piece per cell; when
 *                                    that fails, f Boole[cond] over a known
 *                                    bounding box.  A union of members whose
 *                                    bounding boxes are pairwise disjoint is
 *                                    the sum of the members' own pieces.
 *   Circle / Line / Sphere           arc length / per-segment / surface
 *   (lower-dimensional), and         measure; Triangle, Polygon and
 *   RegionBoundary of the above      Parallelogram embedded in 3-D are surfaces
 *
 * A region this file cannot lower leaves the call unevaluated with a message
 * (NIntegrate::reg, ::regdim, ::regdeg, ::regbd) -- never silently.
 */

#include "nint_internal.h"
#include "print.h"
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Most pieces one region may lower to (a polygon of m vertices gives m-2). */
#define NR_MAX_PIECES      4096
/* Most vertices of one polygon the ear-clipping triangulation accepts. */
#define NR_MAX_POLY_VERTS  2048
/* Time budget (seconds) of the Reduce call that decomposes an implicit region
 * into cylindrical cells; past it the Boole fallback is used. */
#define NR_REDUCE_SECONDS  20
/* Entries of the Reduce cache (a repeated integral over the same implicit
 * region -- inside a Table, say -- decomposes it once). */
#define NR_REDUCE_CACHE    16
/* Largest Jacobian (LeafCount) worth one Simplify at setup. */
#define NR_SIMPLIFY_LEAVES 400

/* ------------------------------------------------------------------ *
 *  Pieces                                                             *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr*  coef;                 /* exact multiplier                         */
    size_t k;                    /* number of piece coordinates (<= nv)      */
    Expr*  img[NI_MAX_VARS];     /* image of user variable i, i < nv         */
    Expr*  jac;                  /* measure density in the coordinates       */
    Expr*  lo[NI_MAX_VARS];      /* range of coordinate j, j < k             */
    Expr*  hi[NI_MAX_VARS];
} NrPiece;

typedef struct {
    Expr*    vars[NI_MAX_VARS];  /* the user's integration variables (borrowed) */
    size_t   nv;
    NrPiece* p;
    size_t   n, cap;
    const Expr* top;             /* the whole region, for messages (borrowed)  */
} NrLower;

static void nr_piece_free(NrPiece* p, size_t nv) {
    expr_free(p->coef);
    expr_free(p->jac);
    for (size_t i = 0; i < nv; i++) expr_free(p->img[i]);
    for (size_t j = 0; j < p->k; j++) { expr_free(p->lo[j]); expr_free(p->hi[j]); }
}

static void nr_lower_free(NrLower* L) {
    for (size_t i = 0; i < L->n; i++) nr_piece_free(&L->p[i], L->nv);
    free(L->p);
    L->p = NULL;
    L->n = L->cap = 0;
}

/* ------------------------------------------------------------------ *
 *  Expression builders (each consumes its Expr arguments)             *
 * ------------------------------------------------------------------ */

static Expr* nr_fn(const char* h, Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(h), a, n);
}
static Expr* nr_f1(const char* h, Expr* a) { return nr_fn(h, (Expr*[]){ a }, 1); }
static Expr* nr_f2(const char* h, Expr* a, Expr* b) { return nr_fn(h, (Expr*[]){ a, b }, 2); }
static Expr* nr_f3(const char* h, Expr* a, Expr* b, Expr* c) {
    return nr_fn(h, (Expr*[]){ a, b, c }, 3);
}
static Expr* nr_int(int64_t v) { return expr_new_integer(v); }
static Expr* nr_add(Expr* a, Expr* b) { return nr_f2(SYM_Plus, a, b); }
static Expr* nr_mul(Expr* a, Expr* b) { return nr_f2(SYM_Times, a, b); }
static Expr* nr_sub(Expr* a, Expr* b) { return nr_add(a, nr_mul(nr_int(-1), b)); }
static Expr* nr_pow(Expr* a, Expr* b) { return nr_f2(SYM_Power, a, b); }
static Expr* nr_c(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* nr_pi(void) { return expr_new_symbol(SYM_Pi); }
static Expr* nr_two_pi(void) { return nr_mul(nr_int(2), nr_pi()); }
static Expr* nr_ev(Expr* e) { return eval_and_free(e); }

static size_t nr_len(const Expr* e) {
    return (e && e->type == EXPR_FUNCTION) ? e->data.function.arg_count : 0;
}
static Expr* nr_at(const Expr* e, size_t i) { return e->data.function.args[i]; }
static bool nr_is_list(const Expr* e) { return head_is(e, SYM_List); }
static bool nr_is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == s;
}

/* The real number e stands for, when it is one (exact or inexact). */
static bool nr_num(const Expr* e, double* out) {
    if (ni_to_double_real((Expr*)e, out)) return isfinite(*out);
    if (!expr_is_numeric_quantity((Expr*)e)) return false;
    Expr* n = nr_ev(nr_f1(SYM_N, nr_c(e)));
    bool ok = ni_to_double_real(n, out) && isfinite(*out);
    expr_free(n);
    return ok;
}

/* A point: a List of `want` numeric coordinates (want 0: any length >= 1);
 * its length in *dim. */
static bool nr_point(const Expr* p, size_t want, size_t* dim) {
    if (!nr_is_list(p)) return false;
    size_t n = nr_len(p);
    if (n == 0 || n > NI_MAX_VARS || (want && n != want)) return false;
    double d;
    for (size_t i = 0; i < n; i++)
        if (!nr_num(nr_at(p, i), &d)) return false;
    if (dim) *dim = n;
    return true;
}

/* A List of >= `min` points of one common dimension, written to *dim. */
static bool nr_points(const Expr* pl, size_t min, size_t* dim) {
    if (!nr_is_list(pl) || nr_len(pl) < min) return false;
    size_t d0 = 0;
    for (size_t i = 0; i < nr_len(pl); i++) {
        size_t d;
        if (!nr_point(nr_at(pl, i), d0, &d)) return false;
        d0 = d;
    }
    *dim = d0;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Substitution                                                       *
 * ------------------------------------------------------------------ */

static bool nr_mentions_any(const Expr* e, Expr* const* from, size_t n) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < n; i++)
            if (from[i] && e->data.symbol.name == from[i]->data.symbol.name) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (nr_mentions_any(e->data.function.head, from, n)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nr_mentions_any(e->data.function.args[i], from, n)) return true;
    return false;
}

/* e with every symbol from[i] replaced by a copy of to[i], simultaneously
 * and structurally (nothing is evaluated).  New expression. */
static Expr* nr_subst(const Expr* e, Expr* const* from, Expr* const* to, size_t n) {
    if (!nr_mentions_any(e, from, n)) return nr_c(e);
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < n; i++)
            if (from[i] && e->data.symbol.name == from[i]->data.symbol.name) return nr_c(to[i]);
        return nr_c(e);
    }
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) a[i] = nr_subst(e->data.function.args[i], from, to, n);
    Expr* r = expr_new_function(nr_subst(e->data.function.head, from, to, n), a, m);
    free(a);
    return r;
}

/* ------------------------------------------------------------------ *
 *  Messages                                                           *
 * ------------------------------------------------------------------ */

static void nr_msg(const char* tag, const Expr* reg, const char* fmt_tail) {
    char* s = expr_to_string((Expr*)reg);
    ni_warn(tag, "%s %s", s ? s : "?", fmt_tail);
    free(s);
}

static void nr_fail_unsupported(const Expr* reg) {
    nr_msg("reg", reg, "is not a region NIntegrate can integrate over "
           "(an unknown or malformed region, or one with non-numeric parameters).");
}

static void nr_fail_dim(const NrLower* L, const Expr* reg, size_t dim) {
    char* s = expr_to_string((Expr*)reg);
    ni_warn("regdim", "The region %s lies in %zu-dimensional space, but %zu "
            "integration variable%s given.", s ? s : "?", dim, L->nv,
            L->nv == 1 ? " was" : "s were");
    free(s);
}

static void nr_fail_degenerate(const Expr* reg) {
    nr_msg("regdeg", reg, "is degenerate: it has no extent in its dimension.");
}

/* ------------------------------------------------------------------ *
 *  Piece construction                                                 *
 * ------------------------------------------------------------------ */

/* A new piece (zeroed) appended to L, NULL when the budget is exhausted. */
static NrPiece* nr_new_piece(NrLower* L) {
    if (L->n >= NR_MAX_PIECES) return NULL;
    if (L->n == L->cap) {
        size_t nc = L->cap ? 2 * L->cap : 8;
        NrPiece* np = realloc(L->p, nc * sizeof(NrPiece));
        if (!np) return NULL;
        L->p = np;
        L->cap = nc;
    }
    NrPiece* p = &L->p[L->n++];
    memset(p, 0, sizeof *p);
    return p;
}

/* Coordinate j of a piece (named after user variable j). */
static Expr* nr_coord(const NrLower* L, size_t j) { return nr_c(L->vars[j]); }

/* Normalise a sector {t1, t2} to t1 <= t2 with a span of at most 2 Pi (the
 * convention RegionMeasure uses: reversed angles name the same sector, and a
 * span past a full turn covers the region once).  Exact expressions in,
 * owned exact expressions out; false when an angle is not numeric. */
static bool nr_sector(const Expr* t1, const Expr* t2, Expr** a, Expr** b) {
    double d1, d2;
    if (!nr_num(t1, &d1) || !nr_num(t2, &d2)) return false;
    const Expr* lo = d1 <= d2 ? t1 : t2;
    const Expr* hi = d1 <= d2 ? t2 : t1;
    *a = nr_c(lo);
    if (fabs(d2 - d1) >= 2.0 * M_PI) *b = nr_ev(nr_add(nr_c(lo), nr_two_pi()));
    else *b = nr_c(hi);
    return true;
}

/* The polar piece of a 2-D disk/annulus/ellipse (sector):
 *   x = cx + a ρ Cos θ,  y = cy + b ρ Sin θ,  ρ ∈ [r1, r2],  θ ∈ [t1, t2],
 * measure a b ρ.  All arguments consumed. */
static bool nr_add_polar(NrLower* L, Expr* coef, Expr* cx, Expr* cy, Expr* a, Expr* b,
                         Expr* r1, Expr* r2, Expr* t1, Expr* t2) {
    NrPiece* p = nr_new_piece(L);
    if (!p) {
        Expr* all[] = { coef, cx, cy, a, b, r1, r2, t1, t2 };
        for (size_t i = 0; i < 9; i++) expr_free(all[i]);
        return false;
    }
    p->coef = coef;
    p->k = 2;
    Expr* rho = nr_coord(L, 0);
    Expr* th = nr_coord(L, 1);
    p->img[0] = nr_add(cx, nr_mul(nr_mul(nr_c(a), nr_c(rho)), nr_f1(SYM_Cos, nr_c(th))));
    p->img[1] = nr_add(cy, nr_mul(nr_mul(nr_c(b), nr_c(rho)), nr_f1(SYM_Sin, nr_c(th))));
    p->jac = nr_ev(nr_mul(nr_mul(a, b), rho));
    p->lo[0] = r1; p->hi[0] = r2;
    p->lo[1] = t1; p->hi[1] = t2;
    expr_free(th);
    return true;
}

/* An arc of an ellipse, x = cx + a Cos t, y = cy + b Sin t, t ∈ [t1, t2],
 * arc-length density Sqrt[a² Sin² t + b² Cos² t] (|a| when a == b). */
static bool nr_add_arc(NrLower* L, Expr* coef, Expr* cx, Expr* cy, Expr* a, Expr* b,
                       Expr* t1, Expr* t2) {
    NrPiece* p = nr_new_piece(L);
    if (!p) {
        Expr* all[] = { coef, cx, cy, a, b, t1, t2 };
        for (size_t i = 0; i < 7; i++) expr_free(all[i]);
        return false;
    }
    p->coef = coef;
    p->k = 1;
    Expr* t = nr_coord(L, 0);
    p->img[0] = nr_add(cx, nr_mul(nr_c(a), nr_f1(SYM_Cos, nr_c(t))));
    p->img[1] = nr_add(cy, nr_mul(nr_c(b), nr_f1(SYM_Sin, nr_c(t))));
    if (expr_eq(a, b)) {
        p->jac = nr_ev(nr_f1(SYM_Abs, a));
        expr_free(b);
        expr_free(t);
    } else {
        Expr* s2 = nr_mul(nr_pow(a, nr_int(2)), nr_pow(nr_f1(SYM_Sin, nr_c(t)), nr_int(2)));
        Expr* c2 = nr_mul(nr_pow(b, nr_int(2)), nr_pow(nr_f1(SYM_Cos, t), nr_int(2)));
        p->jac = nr_ev(nr_f1(SYM_Sqrt, nr_add(s2, c2)));
    }
    p->lo[0] = t1; p->hi[0] = t2;
    return true;
}

/* Hyperspherical piece in n >= 3 dimensions, centre c (List), semi-axes
 * a[0..n) (each borrowed), for the solid (ρ ∈ [0, 1] scaled by a) when
 * `solid`, else the surface of the round sphere of radius a[0]:
 *   x_n     = c_n + a_n ρ cos φ_1
 *   x_{n-m} = c + a ρ sin φ_1 ... sin φ_m cos φ_{m+1}      (0 < m < n-1)
 *   x_1     = c_1 + a_1 ρ sin φ_1 ... sin φ_{n-1}
 * (in 3-D: z = ρ cos φ, y = ρ sin φ cos θ, x = ρ sin φ sin θ)
 * φ_1..φ_{n-2} ∈ [0, π], φ_{n-1} ∈ [0, 2π]; measure
 *   Π a · ρ^{n-1} Π_{k=1}^{n-2} sin^{n-1-k} φ_k     (solid)
 *   R^{n-1} Π_{k=1}^{n-2} sin^{n-1-k} φ_k           (surface). */
static bool nr_add_hypersphere(NrLower* L, Expr* coef, const Expr* c, Expr* const* a,
                               size_t n, bool solid) {
    NrPiece* p = nr_new_piece(L);
    if (!p) { expr_free(coef); return false; }
    p->coef = coef;
    size_t base = solid ? 1 : 0;          /* index of φ_1 among the coordinates */
    p->k = solid ? n : n - 1;
    Expr* rho = solid ? nr_coord(L, 0) : nr_int(1);
    for (size_t m = 0; m < n; m++) {
        Expr* term = nr_c(rho);
        for (size_t q = 0; q < m && q < n - 1; q++)
            term = nr_mul(term, nr_f1(SYM_Sin, nr_coord(L, base + q)));
        if (m < n - 1) term = nr_mul(term, nr_f1(SYM_Cos, nr_coord(L, base + m)));
        /* axes in reverse, so in 3-D the polar axis is z (z = ρ cos φ_1) */
        size_t ax = n - 1 - m;
        p->img[ax] = nr_add(nr_c(nr_at(c, ax)), nr_mul(nr_c(a[ax]), term));
    }
    Expr* jac = nr_int(1);
    if (solid) {
        for (size_t m = 0; m < n; m++) jac = nr_mul(jac, nr_c(a[m]));
        jac = nr_mul(jac, nr_pow(nr_c(rho), nr_int((int64_t)n - 1)));
    } else {
        jac = nr_mul(jac, nr_pow(nr_c(a[0]), nr_int((int64_t)n - 1)));
    }
    for (size_t q = 0; q + 2 < n; q++)
        jac = nr_mul(jac, nr_pow(nr_f1(SYM_Sin, nr_coord(L, base + q)),
                                 nr_int((int64_t)(n - 2 - q))));
    p->jac = nr_ev(jac);
    if (solid) { p->lo[0] = nr_int(0); p->hi[0] = nr_int(1); }
    for (size_t q = 0; q + 1 < n; q++) {
        p->lo[base + q] = nr_int(0);
        p->hi[base + q] = (q + 2 < n) ? nr_pi() : nr_two_pi();
    }
    expr_free(rho);
    return true;
}

/* The k-dimensional measure factor of the edge vectors e[0..k) (Lists of n
 * exact coordinates): |det E| when k == n, Sqrt[det(E Eᵀ)] otherwise.
 * Evaluated; *zero set when it vanishes numerically. */
static Expr* nr_volume_factor(Expr* const* e, size_t k, size_t n, bool* zero) {
    Expr** rows = malloc(k * sizeof(Expr*));
    for (size_t j = 0; j < k; j++) rows[j] = nr_c(e[j]);
    Expr* E = nr_fn(SYM_List, rows, k);
    free(rows);
    Expr* v;
    if (k == n) {
        v = nr_ev(nr_f1(SYM_Abs, nr_f1(SYM_Det, E)));
    } else {
        Expr* G = nr_f2(SYM_Dot, nr_c(E), nr_f1(SYM_Transpose, E));
        v = nr_ev(nr_f1(SYM_Sqrt, nr_f1(SYM_Abs, nr_f1(SYM_Det, G))));
    }
    double d;
    *zero = !nr_num(v, &d) || !(d > 0.0);
    return v;
}

/* Edge vectors p_j - p_0 of a vertex list (Lists of n coordinates). */
static void nr_edges(Expr* const* v, size_t k, Expr** e) {
    for (size_t j = 0; j < k; j++)
        e[j] = nr_ev(nr_sub(nr_c(v[j + 1]), nr_c(v[0])));
}

/* The simplex with vertices v[0..k] (Lists of n exact coordinates, borrowed):
 * the affine map x = v_0 + Σ u_j (v_j - v_0) of the unit simplex, collapsed
 * onto the unit cube by the Stroud conical product
 *   u_1 = t_1,  u_j = t_j Π_{i<j} (1 - t_i),  J = Π_{i=1}^{k-1} (1 - t_i)^{k-i}.
 * Returns 1 when added, 0 when the simplex is degenerate (nothing added),
 * -1 on a budget overflow.  `coef` consumed. */
static int nr_add_simplex(NrLower* L, Expr* coef, Expr* const* v, size_t k, size_t n) {
    Expr* e[NI_MAX_VARS] = { 0 };
    nr_edges(v, k, e);
    bool zero;
    Expr* vol = nr_volume_factor(e, k, n, &zero);
    if (zero) {
        expr_free(vol); expr_free(coef);
        for (size_t j = 0; j < k; j++) expr_free(e[j]);
        return 0;
    }
    NrPiece* p = nr_new_piece(L);
    if (!p) {
        expr_free(vol); expr_free(coef);
        for (size_t j = 0; j < k; j++) expr_free(e[j]);
        return -1;
    }
    p->coef = coef;
    p->k = k;
    Expr* u[NI_MAX_VARS];
    Expr* prod = nr_int(1);
    Expr* jac = vol;
    for (size_t j = 0; j < k; j++) {
        Expr* t = nr_coord(L, j);
        u[j] = nr_mul(nr_c(prod), nr_c(t));
        if (j + 1 < k) {
            Expr* om = nr_sub(nr_int(1), nr_c(t));
            jac = nr_mul(jac, nr_pow(nr_c(om), nr_int((int64_t)(k - 1 - j))));
            prod = nr_mul(prod, om);
        }
        expr_free(t);
        p->lo[j] = nr_int(0);
        p->hi[j] = nr_int(1);
    }
    expr_free(prod);
    for (size_t m = 0; m < n; m++) {
        Expr* x = nr_c(nr_at(v[0], m));
        for (size_t j = 0; j < k; j++) x = nr_add(x, nr_mul(nr_c(u[j]), nr_c(nr_at(e[j], m))));
        p->img[m] = x;
    }
    p->jac = nr_ev(jac);
    for (size_t j = 0; j < k; j++) { expr_free(u[j]); expr_free(e[j]); }
    return 1;
}

/* The affine image of the unit k-cube, x = o + Σ t_j w_j (o, w_j Lists of n
 * coordinates, borrowed).  Same return convention as nr_add_simplex. */
static int nr_add_parallelotope(NrLower* L, Expr* coef, const Expr* o, Expr* const* w,
                                size_t k, size_t n) {
    bool zero;
    Expr* vol = nr_volume_factor(w, k, n, &zero);
    if (zero) { expr_free(vol); expr_free(coef); return 0; }
    NrPiece* p = nr_new_piece(L);
    if (!p) { expr_free(vol); expr_free(coef); return -1; }
    p->coef = coef;
    p->k = k;
    for (size_t m = 0; m < n; m++) {
        Expr* x = nr_c(nr_at(o, m));
        for (size_t j = 0; j < k; j++) x = nr_add(x, nr_mul(nr_coord(L, j), nr_c(nr_at(w[j], m))));
        p->img[m] = x;
    }
    p->jac = vol;
    for (size_t j = 0; j < k; j++) { p->lo[j] = nr_int(0); p->hi[j] = nr_int(1); }
    return 1;
}

/* Simplify a setup-time Jacobian when it is small enough to be worth it. */
static Expr* nr_tidy(Expr* e) {
    Expr* lc = nr_ev(nr_f1(SYM_LeafCount, nr_c(e)));
    bool small = lc->type == EXPR_INTEGER && lc->data.integer <= NR_SIMPLIFY_LEAVES;
    expr_free(lc);
    if (!small) return e;
    return nr_ev(nr_f1(SYM_Simplify, e));
}

/* A general map x = img(t) with coordinates t ∈ Π [lo_j, hi_j] (lo/hi may
 * depend on earlier coordinates): measure |det Dimg| (k == n) or
 * Sqrt[det(Dimgᵀ Dimg)] (k < n), differentiated symbolically once.
 * img[0..n), lo, hi consumed.  The coordinate symbols are L->vars[0..k). */
static bool nr_add_mapped(NrLower* L, Expr* coef, Expr** img, size_t n,
                          Expr** lo, Expr** hi, size_t k) {
    /* J[m][j] = D[img_m, t_j] */
    Expr** rows = malloc(n * sizeof(Expr*));
    for (size_t m = 0; m < n; m++) {
        Expr** row = malloc(k * sizeof(Expr*));
        for (size_t j = 0; j < k; j++) {
            int tok = mth_bind_push_name(L->vars[j]->data.symbol.name, 0);
            row[j] = nr_ev(nr_f2(SYM_D, nr_c(img[m]), nr_coord(L, j)));
            mth_bind_pop(tok);
        }
        rows[m] = nr_fn(SYM_List, row, k);
        free(row);
    }
    Expr* J = nr_fn(SYM_List, rows, n);
    free(rows);
    Expr* jac;
    if (k == n) {
        /* |det|: right whatever the orientation, and smooth wherever the
         * map is regular (det != 0) */
        jac = nr_f1(SYM_Abs, nr_tidy(nr_ev(nr_f1(SYM_Det, J))));
    } else {
        Expr* G = nr_f2(SYM_Dot, nr_f1(SYM_Transpose, nr_c(J)), J);
        jac = nr_f1(SYM_Sqrt, nr_tidy(nr_ev(nr_f1(SYM_Det, G))));
    }
    NrPiece* p = nr_new_piece(L);
    if (!p) {
        expr_free(coef); expr_free(jac);
        for (size_t m = 0; m < n; m++) expr_free(img[m]);
        for (size_t j = 0; j < k; j++) { expr_free(lo[j]); expr_free(hi[j]); }
        return false;
    }
    p->coef = coef;
    p->k = k;
    for (size_t m = 0; m < n; m++) p->img[m] = img[m];
    for (size_t j = 0; j < k; j++) { p->lo[j] = lo[j]; p->hi[j] = hi[j]; }
    p->jac = nr_ev(jac);
    return true;
}

/* An identity piece with (possibly dependent) bounds lo[j] <= x_j <= hi[j]
 * on every user variable and measure density `w` (1, or a Boole indicator).
 * All consumed. */
static bool nr_add_box(NrLower* L, Expr* coef, Expr** lo, Expr** hi, Expr* w) {
    NrPiece* p = nr_new_piece(L);
    if (!p) {
        expr_free(coef); expr_free(w);
        for (size_t j = 0; j < L->nv; j++) { expr_free(lo[j]); expr_free(hi[j]); }
        return false;
    }
    p->coef = coef;
    p->k = L->nv;
    for (size_t j = 0; j < L->nv; j++) {
        p->img[j] = nr_coord(L, j);
        p->lo[j] = lo[j];
        p->hi[j] = hi[j];
    }
    p->jac = w;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Membership conditions and bounding boxes (for Boolean combinations *
 *  and the Boole fallback)                                            *
 * ------------------------------------------------------------------ */

static Expr* nr_cond(NrLower* L, const Expr* reg);
static bool  nr_bbox(NrLower* L, const Expr* reg, double* lo, double* hi);

/* Σ_m ((x_m - c_m)/a_m)² as an expression. */
static Expr* nr_quad_form(const NrLower* L, const Expr* c, Expr* const* a, size_t n) {
    Expr* s = nr_int(0);
    for (size_t m = 0; m < n; m++) {
        Expr* d = nr_sub(nr_c(L->vars[m]), nr_c(nr_at(c, m)));
        s = nr_add(s, nr_pow(nr_mul(d, nr_pow(nr_c(a[m]), nr_int(-1))), nr_int(2)));
    }
    return s;
}

/* The barycentric half-space description of an n-simplex (or, `box`, the
 * parallelotope o + Σ λ_j w_j, 0 <= λ <= 1) with edge vectors e: λ =
 * E⁻ᵀ (x - o). */
static Expr* nr_affine_cond(const NrLower* L, const Expr* o, Expr* const* e, size_t n, bool box) {
    Expr** rows = malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) rows[j] = nr_c(e[j]);
    Expr* E = nr_fn(SYM_List, rows, n);
    free(rows);
    Expr* Ei = nr_ev(nr_f1(SYM_Inverse, nr_f1(SYM_Transpose, E)));
    if (!nr_is_list(Ei)) { expr_free(Ei); return NULL; }
    Expr** d = malloc(n * sizeof(Expr*));
    for (size_t m = 0; m < n; m++) d[m] = nr_sub(nr_c(L->vars[m]), nr_c(nr_at(o, m)));
    Expr* dx = nr_fn(SYM_List, d, n);
    free(d);
    Expr* lam = nr_ev(nr_f2(SYM_Dot, Ei, dx));
    if (!nr_is_list(lam) || nr_len(lam) != n) { expr_free(lam); return NULL; }
    Expr** cs = malloc((2 * n + 1) * sizeof(Expr*));
    size_t nc = 0;
    Expr* sum = nr_int(0);
    for (size_t j = 0; j < n; j++) {
        cs[nc++] = nr_f2(SYM_GreaterEqual, nr_c(nr_at(lam, j)), nr_int(0));
        if (box) cs[nc++] = nr_f2(SYM_LessEqual, nr_c(nr_at(lam, j)), nr_int(1));
        else sum = nr_add(sum, nr_c(nr_at(lam, j)));
    }
    if (!box) cs[nc++] = nr_f2(SYM_LessEqual, sum, nr_int(1));
    else expr_free(sum);
    expr_free(lam);
    Expr* r = nr_fn(SYM_And, cs, nc);
    free(cs);
    return r;
}

/* ------------------------------------------------------------------ *
 *  Polygons                                                           *
 * ------------------------------------------------------------------ */

/* Orientation of (c - a) relative to (b - a): +1, -1, or 0 within eps. */
static int nr_orient(double ax, double ay, double bx, double by, double cx, double cy, double eps) {
    double cr = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    return cr > eps ? 1 : cr < -eps ? -1 : 0;
}

/* Is c (collinear with a, b) within the closed segment [a, b]? */
static bool nr_on_segment(double ax, double ay, double bx, double by, double cx, double cy) {
    return fmin(ax, bx) <= cx && cx <= fmax(ax, bx) && fmin(ay, by) <= cy && cy <= fmax(ay, by);
}

/* Is the closed polygon (X, Y)[0..m) simple: no two non-adjacent edges meet
 * (cross, touch or overlap)?  O(m²), m <= NR_MAX_POLY_VERTS. */
static bool nr_polygon_simple(const double* X, const double* Y, size_t m, double eps) {
    for (size_t i = 0; i < m; i++) {
        size_t i2 = (i + 1) % m;
        for (size_t j = i + 1; j < m; j++) {
            size_t j2 = (j + 1) % m;
            if (j == i2 || j2 == i) continue;             /* adjacent edges */
            int o1 = nr_orient(X[i], Y[i], X[i2], Y[i2], X[j], Y[j], eps);
            int o2 = nr_orient(X[i], Y[i], X[i2], Y[i2], X[j2], Y[j2], eps);
            int o3 = nr_orient(X[j], Y[j], X[j2], Y[j2], X[i], Y[i], eps);
            int o4 = nr_orient(X[j], Y[j], X[j2], Y[j2], X[i2], Y[i2], eps);
            if (o1 * o2 < 0 && o3 * o4 < 0) return false;          /* proper crossing */
            if (o1 == 0 && nr_on_segment(X[i], Y[i], X[i2], Y[i2], X[j], Y[j])) return false;
            if (o2 == 0 && nr_on_segment(X[i], Y[i], X[i2], Y[i2], X[j2], Y[j2])) return false;
            if (o3 == 0 && nr_on_segment(X[j], Y[j], X[j2], Y[j2], X[i], Y[i])) return false;
            if (o4 == 0 && nr_on_segment(X[j], Y[j], X[j2], Y[j2], X[i2], Y[i2])) return false;
        }
    }
    return true;
}

/* Ear-clip the simple polygon pts (a List of m points of dimension n = 2 or
 * 3, planar) into triangles; each triangle's vertex indices go to tri (3 per
 * triangle, capacity 3 (m-2)).  The polygon is projected onto the coordinate
 * plane its normal is largest along.  false when it is not simple (no ear). */
static bool nr_ear_clip(const Expr* pts, size_t n, size_t* tri, size_t* ntri) {
    size_t m = nr_len(pts);
    double* X = malloc(m * sizeof(double));
    double* Y = malloc(m * sizeof(double));
    size_t ax0 = 0, ax1 = 1;
    if (n == 3) {
        /* Newell normal */
        double N[3] = { 0, 0, 0 };
        for (size_t i = 0; i < m; i++) {
            double p[3], q[3];
            for (size_t c = 0; c < 3; c++) {
                nr_num(nr_at(nr_at(pts, i), c), &p[c]);
                nr_num(nr_at(nr_at(pts, (i + 1) % m), c), &q[c]);
            }
            N[0] += (p[1] - q[1]) * (p[2] + q[2]);
            N[1] += (p[2] - q[2]) * (p[0] + q[0]);
            N[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        size_t big = 0;
        for (size_t c = 1; c < 3; c++) if (fabs(N[c]) > fabs(N[big])) big = c;
        ax0 = (big + 1) % 3; ax1 = (big + 2) % 3;
    }
    for (size_t i = 0; i < m; i++) {
        nr_num(nr_at(nr_at(pts, i), ax0), &X[i]);
        nr_num(nr_at(nr_at(pts, i), ax1), &Y[i]);
    }
    double area2 = 0.0;
    for (size_t i = 0; i < m; i++) {
        size_t j = (i + 1) % m;
        area2 += X[i] * Y[j] - X[j] * Y[i];
    }
    double sgn = area2 >= 0.0 ? 1.0 : -1.0;
    double scale0 = 0.0;
    for (size_t i = 0; i < m; i++) scale0 = fmax(scale0, fmax(fabs(X[i]), fabs(Y[i])));
    if (!nr_polygon_simple(X, Y, m, 1e-14 * (scale0 * scale0 + 1e-300))) {
        free(X); free(Y);
        *ntri = 0;
        return false;
    }
    size_t* idx = malloc(m * sizeof(size_t));
    for (size_t i = 0; i < m; i++) idx[i] = i;
    size_t left = m, nt = 0;
    bool ok = true;
    double scale = 0.0;
    for (size_t i = 0; i < m; i++) scale = fmax(scale, fmax(fabs(X[i]), fabs(Y[i])));
    double eps = 1e-14 * (scale * scale + 1e-300);
    while (left > 3) {
        bool clipped = false;
        for (size_t s = 0; s < left && !clipped; s++) {
            size_t ia = idx[(s + left - 1) % left], ib = idx[s], ic = idx[(s + 1) % left];
            double cr = (X[ib] - X[ia]) * (Y[ic] - Y[ia]) - (Y[ib] - Y[ia]) * (X[ic] - X[ia]);
            if (sgn * cr < -eps) continue;                 /* reflex vertex */
            bool degenerate = fabs(cr) <= eps;
            if (!degenerate) {
                /* no other remaining vertex inside the candidate ear */
                bool inside = false;
                for (size_t q = 0; q < left && !inside; q++) {
                    size_t iq = idx[q];
                    if (iq == ia || iq == ib || iq == ic) continue;
                    double d1 = (X[ib] - X[ia]) * (Y[iq] - Y[ia]) - (Y[ib] - Y[ia]) * (X[iq] - X[ia]);
                    double d2 = (X[ic] - X[ib]) * (Y[iq] - Y[ib]) - (Y[ic] - Y[ib]) * (X[iq] - X[ib]);
                    double d3 = (X[ia] - X[ic]) * (Y[iq] - Y[ic]) - (Y[ia] - Y[ic]) * (X[iq] - X[ic]);
                    if (sgn * d1 >= -eps && sgn * d2 >= -eps && sgn * d3 >= -eps) inside = true;
                }
                if (inside) continue;
                tri[3 * nt] = ia; tri[3 * nt + 1] = ib; tri[3 * nt + 2] = ic;
                nt++;
            }
            /* clip b */
            for (size_t q = s; q + 1 < left; q++) idx[q] = idx[q + 1];
            left--;
            clipped = true;
        }
        if (!clipped) { ok = false; break; }
    }
    if (ok && left == 3) {
        tri[3 * nt] = idx[0]; tri[3 * nt + 1] = idx[1]; tri[3 * nt + 2] = idx[2];
        nt++;
    }
    *ntri = nt;
    free(idx); free(X); free(Y);
    return ok;
}

/* The point list of a simple polygon with consecutive duplicates (and a
 * repeated closing vertex) removed.  New List. */
static Expr* nr_polygon_clean(const Expr* pts) {
    size_t m = nr_len(pts);
    Expr** keep = malloc((m ? m : 1) * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < m; i++) {
        Expr* p = nr_at(pts, i);
        if (k > 0 && expr_eq(p, keep[k - 1])) continue;
        keep[k++] = nr_c(p);
    }
    while (k > 1 && expr_eq(keep[0], keep[k - 1])) expr_free(keep[--k]);
    Expr* r = nr_fn(SYM_List, keep, k);
    free(keep);
    return r;
}

/* Is pl a List of point Lists (a multi-polygon / multi-line)? */
static bool nr_is_point_list_list(const Expr* pl) {
    return nr_is_list(pl) && nr_len(pl) > 0 && nr_is_list(nr_at(pl, 0))
        && nr_len(nr_at(pl, 0)) > 0 && nr_is_list(nr_at(nr_at(pl, 0), 0));
}

/* Lower one simple polygon (point List) with multiplier coef (borrowed).
 * The polygon must lie in n == nv dimensions (2: area; 3: planar surface). */
static bool nr_lower_polygon_pts(NrLower* L, const Expr* reg, const Expr* pts0, const Expr* coef) {
    size_t n;
    if (!nr_points(pts0, 3, &n)) { nr_fail_unsupported(reg); return false; }
    if (n != L->nv || (n != 2 && n != 3)) { nr_fail_dim(L, reg, n); return false; }
    Expr* pts = nr_polygon_clean(pts0);
    size_t m = nr_len(pts);
    if (m < 3 || m > NR_MAX_POLY_VERTS) {
        expr_free(pts);
        if (m < 3) nr_fail_degenerate(reg); else nr_fail_unsupported(reg);
        return false;
    }
    size_t* tri = malloc(3 * (m - 2) * sizeof(size_t));
    size_t nt = 0;
    if (!nr_ear_clip(pts, n, tri, &nt)) {
        free(tri); expr_free(pts);
        nr_msg("reg", reg, "is not a simple polygon (its edges cross); it cannot be triangulated.");
        return false;
    }
    bool ok = true;
    for (size_t t = 0; t < nt && ok; t++) {
        Expr* v[3] = { nr_at(pts, tri[3 * t]), nr_at(pts, tri[3 * t + 1]), nr_at(pts, tri[3 * t + 2]) };
        if (nr_add_simplex(L, nr_c(coef), v, 2, n) < 0) { nr_fail_unsupported(reg); ok = false; }
    }
    free(tri); expr_free(pts);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Implicit regions: cylindrical decomposition by Reduce              *
 * ------------------------------------------------------------------ */

typedef struct { Expr* key; Expr* val; } NrCacheEnt;
static NrCacheEnt g_nr_cache[NR_REDUCE_CACHE];
static size_t     g_nr_cache_next;

/* Reduce[cond, vars, Reals] with a time budget, with the variables
 * localised; NULL on a timeout or failure.  Cached by (cond, vars). */
static Expr* nr_reduce(NrLower* L, const Expr* cond) {
    Expr** vs = malloc(L->nv * sizeof(Expr*));
    for (size_t i = 0; i < L->nv; i++) vs[i] = nr_c(L->vars[i]);
    Expr* vl = nr_fn(SYM_List, vs, L->nv);
    free(vs);
    Expr* call = nr_f3(SYM_Reduce, nr_c(cond), vl, expr_new_symbol(SYM_Reals));
    for (size_t i = 0; i < NR_REDUCE_CACHE; i++)
        if (g_nr_cache[i].key && expr_eq(g_nr_cache[i].key, call)) {
            expr_free(call);
            return nr_c(g_nr_cache[i].val);
        }
    Expr* tc = nr_f2(SYM_TimeConstrained, nr_c(call), nr_int(NR_REDUCE_SECONDS));
    /* an internal probe: a Reduce that gives up (or times out) only sends
     * the region to the Boole fallback, so its diagnostics are not shown */
    void* frame = mth_block_enter(L->vars, L->nv);
    mth_msg_suppress_push();
    Expr* r = evaluate(tc);
    mth_msg_suppress_pop();
    mth_block_leave(frame);
    expr_free(tc);
    if (!r || nr_is_sym(r, SYM_DollarAborted) || head_is(r, SYM_Reduce)) {
        expr_free(r);
        expr_free(call);
        return NULL;
    }
    NrCacheEnt* ce = &g_nr_cache[g_nr_cache_next];
    g_nr_cache_next = (g_nr_cache_next + 1) % NR_REDUCE_CACHE;
    expr_free(ce->key);
    expr_free(ce->val);
    ce->key = call;
    ce->val = nr_c(r);
    return r;
}

/* Index of user variable `s` (a Symbol), or -1. */
static int nr_var_index(const NrLower* L, const Expr* s) {
    if (!s || s->type != EXPR_SYMBOL) return -1;
    for (size_t i = 0; i < L->nv; i++)
        if (L->vars[i]->data.symbol.name == s->data.symbol.name) return (int)i;
    return -1;
}

/* Does e mention user variable i or any later one? */
static bool nr_mentions_from(const NrLower* L, const Expr* e, size_t i) {
    return nr_mentions_any(e, L->vars + i, L->nv - i);
}

/* Record a bound on variable v from one relation; returns false when the
 * relation is not of the shape a CAD cell has (bound on the variable by an
 * expression in earlier variables).  An Equal or Unequal relation sets
 * *null (a measure-zero cell / constraint). */
static bool nr_cell_rel(const NrLower* L, const Expr* lhs, const char* op, const Expr* rhs,
                        Expr** lo, Expr** hi, bool* null) {
    int iv = nr_var_index(L, lhs);
    bool flip = false;
    if (iv < 0) { iv = nr_var_index(L, rhs); flip = true; const Expr* t = lhs; lhs = rhs; rhs = t; }
    if (iv < 0) return false;
    if (nr_mentions_from(L, rhs, (size_t)iv)) return false;
    if (op == SYM_Unequal) return true;                 /* removes a null set */
    if (op == SYM_Equal) { *null = true; return true; }
    bool upper;                                         /* v <= rhs ? */
    if (op == SYM_Less || op == SYM_LessEqual) upper = !flip;
    else if (op == SYM_Greater || op == SYM_GreaterEqual) upper = flip;
    else return false;
    Expr** slot = upper ? &hi[iv] : &lo[iv];
    if (*slot) {
        /* two bounds on one side: keep the tighter (numeric) */
        double a, b;
        if (!nr_num(*slot, &a) || !nr_num(rhs, &b)) return false;
        if (upper ? b < a : b > a) { expr_free(*slot); *slot = nr_c(rhs); }
        return true;
    }
    *slot = nr_c(rhs);
    return true;
}

/* Parse one relation (Less/LessEqual/... chain, Inequality, Equal,
 * Unequal) of a CAD cell into bounds. */
static bool nr_cell_term(const NrLower* L, const Expr* t, Expr** lo, Expr** hi, bool* null) {
    if (nr_is_sym(t, SYM_True)) return true;
    const char* ops[] = { SYM_Less, SYM_LessEqual, SYM_Greater, SYM_GreaterEqual, SYM_Equal, SYM_Unequal };
    for (size_t o = 0; o < 6; o++) {
        if (!head_is(t, ops[o])) continue;
        size_t n = nr_len(t);
        if (n < 2) return false;
        for (size_t i = 0; i + 1 < n; i++)
            if (!nr_cell_rel(L, nr_at(t, i), ops[o], nr_at(t, i + 1), lo, hi, null)) return false;
        return true;
    }
    if (head_is(t, SYM_Inequality)) {
        size_t n = nr_len(t);
        if (n < 3 || n % 2 == 0) return false;
        for (size_t i = 0; i + 2 < n; i += 2) {
            const Expr* op = nr_at(t, i + 1);
            if (op->type != EXPR_SYMBOL) return false;
            if (!nr_cell_rel(L, nr_at(t, i), op->data.symbol.name, nr_at(t, i + 2), lo, hi, null))
                return false;
        }
        return true;
    }
    return false;
}

/* Disjunctive normal form of a Reduce result: *cells receives up to `cap`
 * conjunctions, each a List of relations (new Exprs).  Reduce nests its
 * cylindrical cells (a && (b || c)); they are distributed here.  false when
 * the form is too large. */
static bool nr_dnf(const Expr* e, Expr*** cells, size_t* n, size_t cap) {
    if (head_is(e, SYM_Or)) {
        for (size_t i = 0; i < nr_len(e); i++)
            if (!nr_dnf(nr_at(e, i), cells, n, cap)) return false;
        return true;
    }
    if (head_is(e, SYM_And)) {
        /* cartesian product of the conjuncts' forms */
        Expr** acc = malloc(sizeof(Expr*));
        size_t na = 1;
        acc[0] = nr_fn(SYM_List, NULL, 0);
        bool ok = true;
        for (size_t i = 0; i < nr_len(e) && ok; i++) {
            Expr** part = NULL;
            size_t np = 0;
            ok = nr_dnf(nr_at(e, i), &part, &np, cap);
            if (ok && na * np > cap) ok = false;
            Expr** next = ok ? malloc((na * np != 0 ? na * np : 1) * sizeof(Expr*)) : NULL;
            size_t nn = 0;
            for (size_t a = 0; a < na && ok; a++)
                for (size_t b = 0; b < np; b++)
                    next[nn++] = nr_ev(nr_f2(SYM_Join, nr_c(acc[a]), nr_c(part[b])));
            for (size_t b = 0; b < np; b++) expr_free(part[b]);
            free(part);
            for (size_t a = 0; a < na; a++) expr_free(acc[a]);
            free(acc);
            acc = next;
            na = ok ? nn : 0;
        }
        if (!ok) { free(acc); return false; }
        for (size_t a = 0; a < na; a++) {
            if (*n >= cap) { for (size_t b = a; b < na; b++) expr_free(acc[b]); free(acc); return false; }
            *cells = realloc(*cells, (*n + 1) * sizeof(Expr*));
            (*cells)[(*n)++] = acc[a];
        }
        free(acc);
        return true;
    }
    if (*n >= cap) return false;
    *cells = realloc(*cells, (*n + 1) * sizeof(Expr*));
    (*cells)[(*n)++] = nr_f1(SYM_List, nr_c(e));
    return true;
}

/* One conjunction (a List of relations) of a Reduce result as a
 * dependent-bound piece; *null set for a measure-zero cell (nothing added). */
static bool nr_cell(NrLower* L, const Expr* cell, const Expr* coef, bool* null) {
    Expr* lo[NI_MAX_VARS] = { 0 };
    Expr* hi[NI_MAX_VARS] = { 0 };
    *null = false;
    bool ok = true;
    for (size_t i = 0; i < nr_len(cell) && ok; i++)
        ok = nr_cell_term(L, nr_at(cell, i), lo, hi, null);
    if (!ok || *null) {
        for (size_t j = 0; j < L->nv; j++) { expr_free(lo[j]); expr_free(hi[j]); }
        return ok;
    }
    for (size_t j = 0; j < L->nv; j++) {
        if (!lo[j]) lo[j] = nr_mul(nr_int(-1), expr_new_symbol(SYM_Infinity));
        if (!hi[j]) hi[j] = expr_new_symbol(SYM_Infinity);
    }
    return nr_add_box(L, nr_c(coef), lo, hi, nr_int(1));
}

/* Lower the full-dimensional region {x : cond} (cond in the user variables),
 * with bounding box bb (NULL when unknown) for the Boole fallback. */
static bool nr_lower_cond(NrLower* L, const Expr* reg, const Expr* cond, const Expr* coef,
                          const double* bblo, const double* bbhi) {
    size_t mark = L->n;
    Expr* red = nr_reduce(L, cond);
    if (red) {
        bool ok = true;
        if (nr_is_sym(red, SYM_False)) { expr_free(red); return true; }
        Expr** cells = NULL;
        size_t nc = 0;
        if (nr_is_sym(red, SYM_True)) ok = false;        /* unbounded: all of R^n */
        else ok = nr_dnf(red, &cells, &nc, NR_MAX_PIECES);
        for (size_t i = 0; i < nc; i++) {
            bool null;
            if (ok) ok = nr_cell(L, cells[i], coef, &null);
            expr_free(cells[i]);
        }
        free(cells);
        expr_free(red);
        if (ok) return true;
        while (L->n > mark) nr_piece_free(&L->p[--L->n], L->nv);
    }
    if (!bblo) {
        nr_msg("regbd", reg, "could not be decomposed into cells, and no bounding "
               "box is known for it.");
        return false;
    }
    Expr* lo[NI_MAX_VARS]; Expr* hi[NI_MAX_VARS];
    for (size_t j = 0; j < L->nv; j++) {
        lo[j] = expr_new_real(bblo[j]);
        hi[j] = expr_new_real(bbhi[j]);
    }
    return nr_add_box(L, nr_c(coef), lo, hi, nr_f1(SYM_Boole, nr_c(cond)));
}

/* Does an (in)equality system contain an Equal constraint at And level (a
 * lower-dimensional implicit region)? */
static bool nr_has_equation(const Expr* c) {
    if (head_is(c, SYM_Equal)) return true;
    if (head_is(c, SYM_And) || head_is(c, SYM_Or)) {
        for (size_t i = 0; i < nr_len(c); i++)
            if (nr_has_equation(nr_at(c, i))) return true;
    }
    return false;
}

/* ImplicitRegion[cond, {x1, ...}] (each x_i a Symbol or {x_i, a, b}) as a
 * condition on the user variables plus, when every variable carries a
 * range, its bounding box.  NULL when malformed or of the wrong dimension. */
static Expr* nr_implicit_cond(NrLower* L, const Expr* reg, double* lo, double* hi, bool* has_bb) {
    *has_bb = false;
    if (nr_len(reg) != 2) return NULL;
    const Expr* vs = nr_at(reg, 1);
    if (!nr_is_list(vs)) {
        if (vs->type != EXPR_SYMBOL) return NULL;
    }
    size_t k = nr_is_list(vs) ? nr_len(vs) : 1;
    if (k != L->nv) return NULL;
    Expr* from[NI_MAX_VARS];
    Expr* to[NI_MAX_VARS];
    Expr* extra[2 * NI_MAX_VARS];
    size_t ne = 0;
    bool all_bb = true;
    for (size_t i = 0; i < k; i++) {
        const Expr* v = nr_is_list(vs) ? nr_at(vs, i) : vs;
        if (nr_is_list(v) && nr_len(v) == 3 && nr_at(v, 0)->type == EXPR_SYMBOL) {
            double a, b;
            if (!nr_num(nr_at(v, 1), &a) || !nr_num(nr_at(v, 2), &b)) {
                for (size_t q = 0; q < ne; q++) expr_free(extra[q]);
                return NULL;
            }
            lo[i] = fmin(a, b); hi[i] = fmax(a, b);
            from[i] = nr_at(v, 0);
            extra[ne++] = nr_f3(SYM_LessEqual, nr_c(nr_at(v, 1)), nr_c(L->vars[i]), nr_c(nr_at(v, 2)));
        } else if (v->type == EXPR_SYMBOL) {
            from[i] = (Expr*)v;
            all_bb = false;
        } else {
            for (size_t q = 0; q < ne; q++) expr_free(extra[q]);
            return NULL;
        }
        to[i] = L->vars[i];
    }
    Expr* c = nr_subst(nr_at(reg, 0), from, to, k);
    if (ne) {
        Expr** a = malloc((ne + 1) * sizeof(Expr*));
        a[0] = c;
        for (size_t q = 0; q < ne; q++) a[q + 1] = extra[q];
        c = nr_fn(SYM_And, a, ne + 1);
        free(a);
    }
    *has_bb = all_bb;
    return c;
}

/* ------------------------------------------------------------------ *
 *  Region primitives                                                  *
 * ------------------------------------------------------------------ */

static bool nr_lower(NrLower* L, const Expr* reg, const Expr* coef);

/* Disk / Annulus / Circle unpacked: centre (List of 2), semi-axes a, b,
 * radial range [r1, r2] in units of (a, b), angles t1, t2 (NULL: full turn).
 * Borrowed parts except where noted; false when malformed. */
typedef struct {
    const Expr *c, *a, *b, *r1, *r2, *t1, *t2;
    Expr* own[4];                /* defaults built here, freed by nr_round_free */
} NrRound;

static void nr_round_free(NrRound* r) {
    for (size_t i = 0; i < 4; i++) expr_free(r->own[i]);
}

/* A positive real radius. */
static bool nr_radius_ok(const Expr* r) {
    double d;
    return nr_num(r, &d) && d > 0.0;
}

/* Disk[c, r | {a, b}, {t1, t2}] / Circle[...] / Annulus[c, {r1, r2}, {t1, t2}]. */
static bool nr_round(const Expr* reg, bool annulus, NrRound* r) {
    memset(r, 0, sizeof *r);
    size_t n = nr_len(reg);
    if (n > 3) return false;
    if (n >= 1) r->c = nr_at(reg, 0);
    else r->c = r->own[0] = nr_f2(SYM_List, nr_int(0), nr_int(0));
    size_t dim;
    if (!nr_point(r->c, 2, &dim)) return false;
    if (annulus) {
        if (n >= 2) {
            const Expr* rr = nr_at(reg, 1);
            if (!nr_is_list(rr) || nr_len(rr) != 2) return false;
            r->r1 = nr_at(rr, 0); r->r2 = nr_at(rr, 1);
        } else {
            r->r1 = r->own[1] = nr_f2(SYM_Rational, nr_int(1), nr_int(2));
            r->r2 = r->own[2] = nr_int(1);
        }
        double d1, d2;
        if (!nr_num(r->r1, &d1) || !nr_num(r->r2, &d2) || d1 < 0.0 || d2 < 0.0) return false;
        if (d1 > d2) { const Expr* t = r->r1; r->r1 = r->r2; r->r2 = t; }
        r->a = r->b = r->own[3] = nr_int(1);
    } else {
        if (n >= 2) {
            const Expr* rr = nr_at(reg, 1);
            if (nr_is_list(rr)) {
                if (nr_len(rr) != 2 || !nr_radius_ok(nr_at(rr, 0)) || !nr_radius_ok(nr_at(rr, 1)))
                    return false;
                r->a = nr_at(rr, 0); r->b = nr_at(rr, 1);
            } else {
                if (!nr_radius_ok(rr)) return false;
                r->a = r->b = rr;
            }
        } else {
            r->a = r->b = r->own[3] = nr_int(1);
        }
    }
    if (n == 3) {
        const Expr* tt = nr_at(reg, 2);
        if (!nr_is_list(tt) || nr_len(tt) != 2) return false;
        double d;
        if (!nr_num(nr_at(tt, 0), &d) || !nr_num(nr_at(tt, 1), &d)) return false;
        r->t1 = nr_at(tt, 0); r->t2 = nr_at(tt, 1);
    }
    return true;
}

/* The angular range [t1, t2] of a round region (owned results). */
static bool nr_round_angles(const NrRound* r, Expr** t1, Expr** t2) {
    if (!r->t1) { *t1 = nr_int(0); *t2 = nr_two_pi(); return true; }
    return nr_sector(r->t1, r->t2, t1, t2);
}

static bool nr_lower_disk(NrLower* L, const Expr* reg, const Expr* coef, bool annulus) {
    NrRound r;
    if (!nr_round(reg, annulus, &r)) { nr_round_free(&r); nr_fail_unsupported(reg); return false; }
    if (L->nv != 2) { nr_round_free(&r); nr_fail_dim(L, reg, 2); return false; }
    Expr *t1, *t2;
    if (!nr_round_angles(&r, &t1, &t2)) { nr_round_free(&r); nr_fail_unsupported(reg); return false; }
    double s1, s2, q1 = 0.0, q2 = 1.0;
    nr_num(t1, &s1); nr_num(t2, &s2);
    if (annulus) { nr_num(r.r1, &q1); nr_num(r.r2, &q2); }
    if (s2 - s1 <= 0.0 || q2 - q1 <= 0.0) {
        expr_free(t1); expr_free(t2); nr_round_free(&r);
        nr_fail_degenerate(reg);
        return false;
    }
    bool ok = nr_add_polar(L, nr_c(coef), nr_c(nr_at(r.c, 0)), nr_c(nr_at(r.c, 1)),
                           nr_c(r.a), nr_c(r.b),
                           annulus ? nr_c(r.r1) : nr_int(0),
                           annulus ? nr_c(r.r2) : nr_int(1), t1, t2);
    nr_round_free(&r);
    if (!ok) nr_fail_unsupported(reg);
    return ok;
}

static bool nr_lower_circle(NrLower* L, const Expr* reg, const Expr* coef) {
    NrRound r;
    if (!nr_round(reg, false, &r)) { nr_round_free(&r); nr_fail_unsupported(reg); return false; }
    if (L->nv != 2) { nr_round_free(&r); nr_fail_dim(L, reg, 2); return false; }
    Expr *t1, *t2;
    if (!nr_round_angles(&r, &t1, &t2)) { nr_round_free(&r); nr_fail_unsupported(reg); return false; }
    bool ok = nr_add_arc(L, nr_c(coef), nr_c(nr_at(r.c, 0)), nr_c(nr_at(r.c, 1)),
                         nr_c(r.a), nr_c(r.b), t1, t2);
    nr_round_free(&r);
    if (!ok) nr_fail_unsupported(reg);
    return ok;
}

/* Ball[c, r] / Sphere[c, r] / Ellipsoid[c, {r1, ...}]: n-D round regions. */
static bool nr_lower_ball(NrLower* L, const Expr* reg, const Expr* coef, bool solid, bool ellipsoid) {
    size_t n = nr_len(reg);
    Expr* c = NULL;
    size_t dim = 3;
    if (n >= 1) {
        if (!nr_point(nr_at(reg, 0), 0, &dim)) { nr_fail_unsupported(reg); return false; }
        c = nr_c(nr_at(reg, 0));
    } else if (ellipsoid) {
        nr_fail_unsupported(reg); return false;
    } else {
        c = nr_f3(SYM_List, nr_int(0), nr_int(0), nr_int(0));
    }
    if (n > 2 || (ellipsoid && n != 2)) { expr_free(c); nr_fail_unsupported(reg); return false; }
    Expr* a[NI_MAX_VARS];
    for (size_t m = 0; m < dim; m++) {
        if (ellipsoid) {
            const Expr* rr = nr_at(reg, 1);
            if (!nr_is_list(rr) || nr_len(rr) != dim) {
                for (size_t q = 0; q < m; q++) expr_free(a[q]);
                expr_free(c); nr_fail_unsupported(reg); return false;
            }
            a[m] = nr_c(nr_at(rr, m));
        } else {
            a[m] = n == 2 ? nr_c(nr_at(reg, 1)) : nr_int(1);
        }
        if (!nr_radius_ok(a[m])) {
            for (size_t q = 0; q <= m; q++) expr_free(a[q]);
            expr_free(c); nr_fail_unsupported(reg); return false;
        }
    }
    bool ok = true;
    if (dim != L->nv) { nr_fail_dim(L, reg, dim); ok = false; }
    else if (dim == 1) {
        if (solid) {
            Expr* lo[1] = { nr_ev(nr_sub(nr_c(nr_at(c, 0)), nr_c(a[0]))) };
            Expr* hi[1] = { nr_ev(nr_add(nr_c(nr_at(c, 0)), nr_c(a[0]))) };
            ok = nr_add_box(L, nr_c(coef), lo, hi, nr_int(1));
        } else {
            nr_msg("reg", reg, "is a pair of points; NIntegrate integrates over "
                   "regions of dimension at least 1.");
            ok = false;
        }
    } else if (dim == 2) {
        if (solid)
            ok = nr_add_polar(L, nr_c(coef), nr_c(nr_at(c, 0)), nr_c(nr_at(c, 1)), nr_c(a[0]),
                              nr_c(a[1]), nr_int(0), nr_int(1), nr_int(0), nr_two_pi());
        else if (expr_eq(a[0], a[1]))
            ok = nr_add_arc(L, nr_c(coef), nr_c(nr_at(c, 0)), nr_c(nr_at(c, 1)), nr_c(a[0]),
                            nr_c(a[1]), nr_int(0), nr_two_pi());
        else ok = false;
        if (!ok) nr_fail_unsupported(reg);
    } else {
        if (!solid) {
            for (size_t m = 1; m < dim && ok; m++)
                if (!expr_eq(a[m], a[0])) ok = false;
        }
        ok = ok && nr_add_hypersphere(L, nr_c(coef), c, a, dim, solid);
        if (!ok) nr_fail_unsupported(reg);
    }
    for (size_t m = 0; m < dim; m++) expr_free(a[m]);
    expr_free(c);
    return ok;
}

/* Rectangle[{x1, y1}, {x2, y2}] / Cuboid[pmin, pmax] / Cuboid[p] / [] :
 * the box.  `rect`: Rectangle (2-D), else Cuboid (default 3-D). */
static bool nr_lower_box(NrLower* L, const Expr* reg, const Expr* coef, bool rect) {
    size_t n = nr_len(reg), dim = rect ? 2 : 3;
    if (n > 2) { nr_fail_unsupported(reg); return false; }
    if (n >= 1 && !nr_point(nr_at(reg, 0), rect ? 2 : 0, &dim)) { nr_fail_unsupported(reg); return false; }
    if (n == 2 && !nr_point(nr_at(reg, 1), dim, NULL)) { nr_fail_unsupported(reg); return false; }
    if (dim != L->nv) { nr_fail_dim(L, reg, dim); return false; }
    Expr* lo[NI_MAX_VARS]; Expr* hi[NI_MAX_VARS];
    bool degenerate = false;
    for (size_t m = 0; m < dim; m++) {
        Expr* a = n >= 1 ? nr_c(nr_at(nr_at(reg, 0), m)) : nr_int(0);
        Expr* b = n == 2 ? nr_c(nr_at(nr_at(reg, 1), m)) : nr_ev(nr_add(nr_c(a), nr_int(1)));
        double da, db;
        nr_num(a, &da); nr_num(b, &db);
        if (da == db) degenerate = true;
        if (da <= db) { lo[m] = a; hi[m] = b; } else { lo[m] = b; hi[m] = a; }
    }
    if (degenerate) {
        for (size_t m = 0; m < dim; m++) { expr_free(lo[m]); expr_free(hi[m]); }
        nr_fail_degenerate(reg);
        return false;
    }
    return nr_add_box(L, nr_c(coef), lo, hi, nr_int(1));
}

/* Interval[{a, b}, ...] (1-D): one piece per interval. */
static bool nr_lower_interval(NrLower* L, const Expr* reg, const Expr* coef) {
    if (L->nv != 1) { nr_fail_dim(L, reg, 1); return false; }
    if (nr_len(reg) == 0) { nr_fail_unsupported(reg); return false; }
    for (size_t i = 0; i < nr_len(reg); i++) {
        const Expr* iv = nr_at(reg, i);
        double a, b;
        if (!nr_is_list(iv) || nr_len(iv) != 2) { nr_fail_unsupported(reg); return false; }
        bool fa = nr_num(nr_at(iv, 0), &a), fb = nr_num(nr_at(iv, 1), &b);
        /* infinite ends are fine: NIntegrate integrates them */
        if (!fa && !head_is(nr_at(iv, 0), SYM_DirectedInfinity) && !nr_is_sym(nr_at(iv, 0), SYM_Infinity)) {
            nr_fail_unsupported(reg); return false;
        }
        if (!fb && !head_is(nr_at(iv, 1), SYM_DirectedInfinity) && !nr_is_sym(nr_at(iv, 1), SYM_Infinity)) {
            nr_fail_unsupported(reg); return false;
        }
        if (fa && fb && a == b) continue;                 /* a point: measure 0 */
        Expr* lo[1] = { nr_c(nr_at(iv, 0)) };
        Expr* hi[1] = { nr_c(nr_at(iv, 1)) };
        if (!nr_add_box(L, nr_c(coef), lo, hi, nr_int(1))) { nr_fail_unsupported(reg); return false; }
    }
    return true;
}

/* Simplex[{p0, ..., pk}] / Simplex[n] / Triangle[...] / Tetrahedron[...]:
 * `want` vertices (0: any). */
static bool nr_lower_simplex_pts(NrLower* L, const Expr* reg, const Expr* pts, size_t want,
                                 const Expr* coef) {
    size_t n;
    if (!nr_points(pts, 2, &n) || (want && nr_len(pts) != want)) { nr_fail_unsupported(reg); return false; }
    size_t k = nr_len(pts) - 1;
    if (k > n) { nr_fail_unsupported(reg); return false; }
    if (n != L->nv) { nr_fail_dim(L, reg, n); return false; }
    Expr* v[NI_MAX_VARS + 1];
    for (size_t i = 0; i <= k; i++) v[i] = nr_at(pts, i);
    int r = nr_add_simplex(L, nr_c(coef), v, k, n);
    if (r == 0) nr_fail_degenerate(reg);
    else if (r < 0) nr_fail_unsupported(reg);
    return r > 0;
}

/* The standard n-simplex {0, e_1, ..., e_n} as a point List. */
static Expr* nr_standard_simplex(size_t n) {
    Expr** pts = malloc((n + 1) * sizeof(Expr*));
    for (size_t i = 0; i <= n; i++) {
        Expr** c = malloc(n * sizeof(Expr*));
        for (size_t m = 0; m < n; m++) c[m] = nr_int(i > 0 && m == i - 1);
        pts[i] = nr_fn(SYM_List, c, n);
        free(c);
    }
    Expr* r = nr_fn(SYM_List, pts, n + 1);
    free(pts);
    return r;
}

static bool nr_lower_simplex(NrLower* L, const Expr* reg, const Expr* coef) {
    if (nr_len(reg) != 1) { nr_fail_unsupported(reg); return false; }
    const Expr* a = nr_at(reg, 0);
    if (a->type == EXPR_INTEGER) {
        if (a->data.integer < 1 || a->data.integer > NI_MAX_VARS) { nr_fail_unsupported(reg); return false; }
        Expr* pts = nr_standard_simplex((size_t)a->data.integer);
        bool ok = nr_lower_simplex_pts(L, reg, pts, 0, coef);
        expr_free(pts);
        return ok;
    }
    return nr_lower_simplex_pts(L, reg, a, 0, coef);
}

static bool nr_lower_triangle(NrLower* L, const Expr* reg, const Expr* coef) {
    if (nr_len(reg) == 0) {
        Expr* pts = nr_standard_simplex(2);
        bool ok = nr_lower_simplex_pts(L, reg, pts, 3, coef);
        expr_free(pts);
        return ok;
    }
    if (nr_len(reg) != 1) { nr_fail_unsupported(reg); return false; }
    return nr_lower_simplex_pts(L, reg, nr_at(reg, 0), 3, coef);
}

/* Polygon[pts] / Polygon[{pts1, pts2, ...}] / Polygon[outer -> {holes}]. */
static bool nr_lower_polygon(NrLower* L, const Expr* reg, const Expr* coef) {
    if (nr_len(reg) != 1) { nr_fail_unsupported(reg); return false; }
    const Expr* a = nr_at(reg, 0);
    if (head_is(a, SYM_Rule) && nr_len(a) == 2) {
        const Expr* holes = nr_at(a, 1);
        if (!nr_lower_polygon_pts(L, reg, nr_at(a, 0), coef)) return false;
        if (!nr_is_list(holes)) { nr_fail_unsupported(reg); return false; }
        Expr* neg = nr_ev(nr_mul(nr_int(-1), nr_c(coef)));
        bool ok = true;
        if (nr_is_point_list_list(holes)) {
            for (size_t i = 0; i < nr_len(holes) && ok; i++)
                ok = nr_lower_polygon_pts(L, reg, nr_at(holes, i), neg);
        } else if (nr_len(holes) > 0) {
            ok = nr_lower_polygon_pts(L, reg, holes, neg);
        }
        expr_free(neg);
        return ok;
    }
    if (nr_is_point_list_list(a)) {
        for (size_t i = 0; i < nr_len(a); i++)
            if (!nr_lower_polygon_pts(L, reg, nr_at(a, i), coef)) return false;
        return true;
    }
    return nr_lower_polygon_pts(L, reg, a, coef);
}

/* Line[{p1, ..., pm}] / Line[{{...}, {...}}]: per segment. */
static bool nr_lower_line_pts(NrLower* L, const Expr* reg, const Expr* pts, const Expr* coef) {
    size_t n;
    if (!nr_points(pts, 2, &n)) { nr_fail_unsupported(reg); return false; }
    if (n != L->nv) { nr_fail_dim(L, reg, n); return false; }
    for (size_t i = 0; i + 1 < nr_len(pts); i++) {
        Expr* v[2] = { nr_at(pts, i), nr_at(pts, i + 1) };
        if (nr_add_simplex(L, nr_c(coef), v, 1, n) < 0) { nr_fail_unsupported(reg); return false; }
    }
    return true;
}

static bool nr_lower_line(NrLower* L, const Expr* reg, const Expr* coef) {
    if (nr_len(reg) != 1) { nr_fail_unsupported(reg); return false; }
    const Expr* a = nr_at(reg, 0);
    if (nr_is_point_list_list(a)) {
        for (size_t i = 0; i < nr_len(a); i++)
            if (!nr_lower_line_pts(L, reg, nr_at(a, i), coef)) return false;
        return true;
    }
    return nr_lower_line_pts(L, reg, a, coef);
}

/* Parallelogram[p, {v1, v2}] / Parallelepiped[p, {v1, ..., vk}]. */
static bool nr_lower_parallel(NrLower* L, const Expr* reg, const Expr* coef, size_t want) {
    if (nr_len(reg) != 2) { nr_fail_unsupported(reg); return false; }
    size_t n, nw;
    const Expr* o = nr_at(reg, 0);
    const Expr* W = nr_at(reg, 1);
    if (!nr_point(o, 0, &n) || !nr_points(W, 1, &nw) || nw != n
        || (want && nr_len(W) != want) || nr_len(W) > n) {
        nr_fail_unsupported(reg); return false;
    }
    if (n != L->nv) { nr_fail_dim(L, reg, n); return false; }
    Expr* w[NI_MAX_VARS];
    for (size_t j = 0; j < nr_len(W); j++) w[j] = nr_at(W, j);
    int r = nr_add_parallelotope(L, nr_c(coef), o, w, nr_len(W), n);
    if (r == 0) nr_fail_degenerate(reg);
    else if (r < 0) nr_fail_unsupported(reg);
    return r > 0;
}

/* Hexahedron[{p1..p8}] (bottom face p1..p4, top p5..p8), Prism[{p1..p6}]
 * (triangles p1p2p3, p4p5p6), Pyramid[{p1..p5}] (base p1..p4, apex p5): the
 * trilinear map of the unit cube with the prism's and pyramid's vertices
 * collapsed; measure |det J| (a polynomial). */
static bool nr_lower_trilinear(NrLower* L, const Expr* reg, const Expr* coef, size_t nv) {
    size_t n;
    if (nr_len(reg) != 1 || !nr_points(nr_at(reg, 0), nv, &n) || nr_len(nr_at(reg, 0)) != nv || n != 3) {
        nr_fail_unsupported(reg); return false;
    }
    if (L->nv != 3) { nr_fail_dim(L, reg, 3); return false; }
    const Expr* P = nr_at(reg, 0);
    static const size_t prism[8] = { 0, 1, 2, 2, 3, 4, 5, 5 };
    static const size_t pyramid[8] = { 0, 1, 2, 3, 4, 4, 4, 4 };
    const Expr* v[8];
    for (size_t i = 0; i < 8; i++)
        v[i] = nr_at(P, nv == 8 ? i : nv == 6 ? prism[i] : pyramid[i]);
    /* shape functions on (u, v, w) = coordinates 0, 1, 2 */
    static const int corner[8][3] = { {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
                                      {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1} };
    Expr* img[3];
    for (size_t m = 0; m < 3; m++) {
        Expr* x = nr_int(0);
        for (size_t i = 0; i < 8; i++) {
            Expr* N = nr_c(nr_at(v[i], m));
            for (size_t d = 0; d < 3; d++) {
                Expr* t = nr_coord(L, d);
                N = nr_mul(N, corner[i][d] ? t : nr_sub(nr_int(1), t));
            }
            x = nr_add(x, N);
        }
        img[m] = nr_ev(nr_f1(SYM_Expand, x));
    }
    Expr* lo[3] = { nr_int(0), nr_int(0), nr_int(0) };
    Expr* hi[3] = { nr_int(1), nr_int(1), nr_int(1) };
    size_t before = L->n;
    if (!nr_add_mapped(L, nr_c(coef), img, 3, lo, hi, 3)) { nr_fail_unsupported(reg); return false; }
    /* a vanishing measure: degenerate */
    NrPiece* p = &L->p[before];
    Expr* subs[3] = { expr_new_real(0.5), expr_new_real(0.5), expr_new_real(0.5) };
    Expr* jc = nr_ev(nr_subst(p->jac, L->vars, subs, 3));
    for (size_t i = 0; i < 3; i++) expr_free(subs[i]);
    double d;
    bool zero = !nr_num(jc, &d) || !(d > 0.0);
    expr_free(jc);
    if (zero) {
        nr_piece_free(p, L->nv);
        L->n = before;
        nr_fail_degenerate(reg);
        return false;
    }
    return true;
}

/* ParametricRegion[{f1, ..., fn}, {{u1, a1, b1}, ...}] (a single {u, a, b}
 * is accepted too). */
static bool nr_lower_parametric(NrLower* L, const Expr* reg, const Expr* coef) {
    if (nr_len(reg) != 2) { nr_fail_unsupported(reg); return false; }
    const Expr* F = nr_at(reg, 0);
    const Expr* U = nr_at(reg, 1);
    if (!nr_is_list(F) || !nr_is_list(U) || nr_len(U) == 0) { nr_fail_unsupported(reg); return false; }
    Expr* single = NULL;
    if (nr_at(U, 0)->type == EXPR_SYMBOL) {
        single = nr_f1(SYM_List, nr_c(U));
        U = single;
    }
    size_t n = nr_len(F), k = nr_len(U);
    if (n != L->nv) { expr_free(single); nr_fail_dim(L, reg, n); return false; }
    if (k > n) { expr_free(single); nr_fail_unsupported(reg); return false; }
    Expr* from[NI_MAX_VARS];
    Expr* to[NI_MAX_VARS];
    for (size_t j = 0; j < k; j++) {
        const Expr* s = nr_at(U, j);
        if (!nr_is_list(s) || nr_len(s) != 3 || nr_at(s, 0)->type != EXPR_SYMBOL) {
            expr_free(single); nr_fail_unsupported(reg); return false;
        }
        from[j] = nr_at(s, 0);
        to[j] = L->vars[j];
    }
    Expr* img[NI_MAX_VARS];
    Expr* lo[NI_MAX_VARS];
    Expr* hi[NI_MAX_VARS];
    for (size_t m = 0; m < n; m++) img[m] = nr_subst(nr_at(F, m), from, to, k);
    for (size_t j = 0; j < k; j++) {
        lo[j] = nr_subst(nr_at(nr_at(U, j), 1), from, to, k);
        hi[j] = nr_subst(nr_at(nr_at(U, j), 2), from, to, k);
    }
    expr_free(single);
    bool ok = nr_add_mapped(L, nr_c(coef), img, n, lo, hi, k);
    if (!ok) nr_fail_unsupported(reg);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Boundaries                                                         *
 * ------------------------------------------------------------------ */

/* The closed boundary polyline of a point List. */
static Expr* nr_closed_line(const Expr* pts) {
    size_t m = nr_len(pts);
    Expr** a = malloc((m + 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) a[i] = nr_c(nr_at(pts, i));
    a[m] = nr_c(nr_at(pts, 0));
    Expr* r = nr_f1(SYM_Line, nr_fn(SYM_List, a, m + 1));
    free(a);
    return r;
}

/* RegionBoundary[reg] as a region (or a List of regions to add), NULL when
 * not known.  New expression. */
static Expr* nr_boundary(const Expr* reg) {
    size_t n = nr_len(reg);
    if (head_is(reg, SYM_Disk)) {
        NrRound r;
        bool ok = nr_round(reg, false, &r);
        Expr* out = NULL;
        if (ok && !r.t1) {
            out = nr_f2(SYM_Circle, nr_c(r.c), expr_eq(r.a, r.b) ? nr_c(r.a)
                        : nr_f2(SYM_List, nr_c(r.a), nr_c(r.b)));
        } else if (ok && expr_eq(r.a, r.b)) {
            /* a circular sector: the arc and its two radii */
            Expr *t1, *t2;
            if (nr_sector(r.t1, r.t2, &t1, &t2)) {
                Expr* c = nr_c(r.c);
                Expr* p1 = nr_ev(nr_add(nr_c(c), nr_mul(nr_c(r.a), nr_f2(SYM_List,
                                 nr_f1(SYM_Cos, nr_c(t1)), nr_f1(SYM_Sin, nr_c(t1))))));
                Expr* p2 = nr_ev(nr_add(nr_c(c), nr_mul(nr_c(r.a), nr_f2(SYM_List,
                                 nr_f1(SYM_Cos, nr_c(t2)), nr_f1(SYM_Sin, nr_c(t2))))));
                Expr* arc = nr_f3(SYM_Circle, nr_c(c), nr_c(r.a), nr_f2(SYM_List, t1, t2));
                Expr* ln = nr_f1(SYM_Line, nr_f3(SYM_List, p1, c, p2));
                out = nr_f2(SYM_List, arc, ln);
            }
        }
        nr_round_free(&r);
        return out;
    }
    if (head_is(reg, SYM_Annulus)) {
        NrRound r;
        Expr* out = NULL;
        if (nr_round(reg, true, &r) && !r.t1)
            out = nr_f2(SYM_List, nr_f2(SYM_Circle, nr_c(r.c), nr_c(r.r1)),
                        nr_f2(SYM_Circle, nr_c(r.c), nr_c(r.r2)));
        nr_round_free(&r);
        return out;
    }
    if (head_is(reg, SYM_Ball)) {
        Expr* a[2];
        for (size_t i = 0; i < n && i < 2; i++) a[i] = nr_c(nr_at(reg, i));
        return nr_fn(SYM_Sphere, a, n < 2 ? n : 2);
    }
    if (head_is(reg, SYM_Rectangle)) {
        Expr *lo, *hi;
        if (n == 0) { lo = nr_f2(SYM_List, nr_int(0), nr_int(0)); hi = nr_f2(SYM_List, nr_int(1), nr_int(1)); }
        else if (n == 1) { lo = nr_c(nr_at(reg, 0)); hi = nr_ev(nr_add(nr_c(lo), nr_int(1))); }
        else if (n == 2) { lo = nr_c(nr_at(reg, 0)); hi = nr_c(nr_at(reg, 1)); }
        else return NULL;
        if (!nr_point(lo, 2, NULL) || !nr_point(hi, 2, NULL)) { expr_free(lo); expr_free(hi); return NULL; }
        Expr* pts = nr_fn(SYM_List, (Expr*[]){
            nr_c(lo), nr_f2(SYM_List, nr_c(nr_at(hi, 0)), nr_c(nr_at(lo, 1))),
            nr_c(hi), nr_f2(SYM_List, nr_c(nr_at(lo, 0)), nr_c(nr_at(hi, 1))) }, 4);
        Expr* r = nr_closed_line(pts);
        expr_free(pts); expr_free(lo); expr_free(hi);
        return r;
    }
    if (head_is(reg, SYM_Cuboid)) {
        Expr *lo, *hi;
        if (n == 0) { lo = nr_f3(SYM_List, nr_int(0), nr_int(0), nr_int(0)); hi = nr_f3(SYM_List, nr_int(1), nr_int(1), nr_int(1)); }
        else if (n == 1) { lo = nr_c(nr_at(reg, 0)); hi = nr_ev(nr_add(nr_c(lo), nr_int(1))); }
        else if (n == 2) { lo = nr_c(nr_at(reg, 0)); hi = nr_c(nr_at(reg, 1)); }
        else return NULL;
        if (!nr_point(lo, 3, NULL) || !nr_point(hi, 3, NULL)) { expr_free(lo); expr_free(hi); return NULL; }
        /* six faces as parallelograms: for each axis, the face at lo and at hi */
        Expr* faces[6];
        for (size_t ax = 0; ax < 3; ax++) {
            Expr* w[2];
            size_t q = 0;
            for (size_t d = 0; d < 3; d++) {
                if (d == ax) continue;
                Expr* c[3];
                for (size_t m = 0; m < 3; m++)
                    c[m] = m == d ? nr_ev(nr_sub(nr_c(nr_at(hi, d)), nr_c(nr_at(lo, d)))) : nr_int(0);
                w[q++] = nr_fn(SYM_List, c, 3);
            }
            Expr* oc[3];
            for (size_t m = 0; m < 3; m++) oc[m] = nr_c(nr_at(m == ax ? hi : lo, m));
            faces[2 * ax] = nr_f2(SYM_Parallelogram, nr_c(lo), nr_f2(SYM_List, nr_c(w[0]), nr_c(w[1])));
            faces[2 * ax + 1] = nr_f2(SYM_Parallelogram, nr_fn(SYM_List, oc, 3), nr_f2(SYM_List, w[0], w[1]));
        }
        expr_free(lo); expr_free(hi);
        return nr_fn(SYM_List, faces, 6);
    }
    if (head_is(reg, SYM_Triangle) && n == 1 && nr_len(nr_at(reg, 0)) == 3) {
        size_t d;
        if (!nr_points(nr_at(reg, 0), 3, &d) || d != 2) return NULL;
        return nr_closed_line(nr_at(reg, 0));
    }
    if (head_is(reg, SYM_Triangle) && n == 0) {
        Expr* pts = nr_standard_simplex(2);
        Expr* r = nr_closed_line(pts);
        expr_free(pts);
        return r;
    }
    if ((head_is(reg, SYM_Tetrahedron) || head_is(reg, SYM_Simplex)) && n == 1
        && nr_len(nr_at(reg, 0)) == 4) {
        size_t d;
        const Expr* P = nr_at(reg, 0);
        if (!nr_points(P, 4, &d) || d != 3) return NULL;
        static const size_t f[4][3] = { {0,1,2}, {0,1,3}, {0,2,3}, {1,2,3} };
        Expr* faces[4];
        for (size_t i = 0; i < 4; i++)
            faces[i] = nr_f1(SYM_Triangle, nr_f3(SYM_List, nr_c(nr_at(P, f[i][0])),
                                                 nr_c(nr_at(P, f[i][1])), nr_c(nr_at(P, f[i][2]))));
        return nr_fn(SYM_List, faces, 4);
    }
    if (head_is(reg, SYM_Polygon) && n == 1) {
        const Expr* a = nr_at(reg, 0);
        size_t d;
        if (head_is(a, SYM_Rule) && nr_len(a) == 2) {
            const Expr* holes = nr_at(a, 1);
            if (!nr_points(nr_at(a, 0), 3, &d) || d != 2 || !nr_is_list(holes)) return NULL;
            size_t nh = nr_is_point_list_list(holes) ? nr_len(holes) : (nr_len(holes) ? 1 : 0);
            Expr** ls = malloc((nh + 1) * sizeof(Expr*));
            ls[0] = nr_closed_line(nr_at(a, 0));
            for (size_t i = 0; i < nh; i++)
                ls[i + 1] = nr_closed_line(nr_is_point_list_list(holes) ? nr_at(holes, i) : holes);
            Expr* r = nr_fn(SYM_List, ls, nh + 1);
            free(ls);
            return r;
        }
        if (nr_is_point_list_list(a)) {
            Expr** ls = malloc(nr_len(a) * sizeof(Expr*));
            for (size_t i = 0; i < nr_len(a); i++) ls[i] = nr_closed_line(nr_at(a, i));
            Expr* r = nr_fn(SYM_List, ls, nr_len(a));
            free(ls);
            return r;
        }
        if (!nr_points(a, 3, &d) || d != 2) return NULL;
        return nr_closed_line(a);
    }
    if (head_is(reg, SYM_Parallelogram) && n == 2) {
        size_t d;
        const Expr* o = nr_at(reg, 0);
        const Expr* W = nr_at(reg, 1);
        if (!nr_point(o, 2, &d) || !nr_points(W, 2, &d) || d != 2 || nr_len(W) != 2) return NULL;
        Expr* p1 = nr_ev(nr_add(nr_c(o), nr_c(nr_at(W, 0))));
        Expr* p2 = nr_ev(nr_add(nr_add(nr_c(o), nr_c(nr_at(W, 0))), nr_c(nr_at(W, 1))));
        Expr* p3 = nr_ev(nr_add(nr_c(o), nr_c(nr_at(W, 1))));
        Expr* pts = nr_fn(SYM_List, (Expr*[]){ nr_c(o), p1, p2, p3 }, 4);
        Expr* r = nr_closed_line(pts);
        expr_free(pts);
        return r;
    }
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Conditions and boxes of the primitives                             *
 * ------------------------------------------------------------------ */

static Expr* nr_cond(NrLower* L, const Expr* reg) {
    size_t n = nr_len(reg);
    if (head_is(reg, SYM_Disk) || head_is(reg, SYM_Annulus)) {
        bool ann = head_is(reg, SYM_Annulus);
        NrRound r;
        if (L->nv != 2 || !nr_round(reg, ann, &r) || r.t1) {
            if (L->nv == 2) nr_round_free(&r);
            return NULL;
        }
        Expr* a[2] = { (Expr*)r.a, (Expr*)r.b };
        Expr* q = nr_quad_form(L, r.c, a, 2);
        Expr* c = ann ? nr_fn(SYM_LessEqual, (Expr*[]){ nr_pow(nr_c(r.r1), nr_int(2)), q,
                                                         nr_pow(nr_c(r.r2), nr_int(2)) }, 3)
                      : nr_f2(SYM_LessEqual, q, nr_int(1));
        nr_round_free(&r);
        return c;
    }
    if (head_is(reg, SYM_Ball) || head_is(reg, SYM_Ellipsoid)) {
        bool ell = head_is(reg, SYM_Ellipsoid);
        Expr* c = n >= 1 ? nr_c(nr_at(reg, 0)) : nr_f3(SYM_List, nr_int(0), nr_int(0), nr_int(0));
        size_t d;
        if (!nr_point(c, 0, &d) || d != L->nv || (ell && n != 2) || n > 2) { expr_free(c); return NULL; }
        Expr* a[NI_MAX_VARS];
        for (size_t m = 0; m < d; m++) {
            if (ell) {
                if (!nr_is_list(nr_at(reg, 1)) || nr_len(nr_at(reg, 1)) != d) {
                    for (size_t q = 0; q < m; q++) expr_free(a[q]);
                    expr_free(c); return NULL;
                }
                a[m] = nr_c(nr_at(nr_at(reg, 1), m));
            } else a[m] = n == 2 ? nr_c(nr_at(reg, 1)) : nr_int(1);
        }
        Expr* q = nr_quad_form(L, c, a, d);
        for (size_t m = 0; m < d; m++) expr_free(a[m]);
        expr_free(c);
        return nr_f2(SYM_LessEqual, q, nr_int(1));
    }
    if (head_is(reg, SYM_Rectangle) || head_is(reg, SYM_Cuboid) || head_is(reg, SYM_Interval)) {
        /* via the lowered box itself */
        NrLower T = { .nv = L->nv, .top = reg };
        for (size_t i = 0; i < L->nv; i++) T.vars[i] = L->vars[i];
        Expr* one = nr_int(1);
        mth_msg_suppress_push();
        bool ok = nr_lower(&T, reg, one);
        mth_msg_suppress_pop();
        expr_free(one);
        if (!ok || T.n == 0) { nr_lower_free(&T); return NULL; }
        Expr** ors = malloc(T.n * sizeof(Expr*));
        for (size_t i = 0; i < T.n; i++) {
            Expr** cs = malloc(L->nv * sizeof(Expr*));
            for (size_t j = 0; j < L->nv; j++)
                cs[j] = nr_f3(SYM_LessEqual, nr_c(T.p[i].lo[j]), nr_c(L->vars[j]), nr_c(T.p[i].hi[j]));
            ors[i] = nr_fn(SYM_And, cs, L->nv);
            free(cs);
        }
        Expr* r = T.n == 1 ? nr_c(ors[0]) : nr_fn(SYM_Or, ors, T.n);
        if (T.n == 1) expr_free(ors[0]);
        free(ors);
        nr_lower_free(&T);
        return r;
    }
    if (head_is(reg, SYM_Triangle) || head_is(reg, SYM_Simplex) || head_is(reg, SYM_Tetrahedron)
        || head_is(reg, SYM_Polygon)) {
        /* the union of the triangulation's simplices */
        Expr* pts = NULL;
        if (head_is(reg, SYM_Triangle) && n == 0) pts = nr_standard_simplex(2);
        else if (head_is(reg, SYM_Simplex) && n == 1 && nr_at(reg, 0)->type == EXPR_INTEGER) {
            int64_t k = nr_at(reg, 0)->data.integer;
            if (k < 1 || k > NI_MAX_VARS) return NULL;
            pts = nr_standard_simplex((size_t)k);
        }
        Expr* r0 = pts ? nr_f1(SYM_Simplex, pts) : nr_c(reg);
        if (head_is(r0, SYM_Polygon) && n == 1 && head_is(nr_at(reg, 0), SYM_Rule)) {
            expr_free(r0);
            return NULL;                       /* holes: not a union of simplices */
        }
        NrLower T = { .nv = L->nv, .top = reg };
        for (size_t i = 0; i < L->nv; i++) T.vars[i] = L->vars[i];
        Expr* one = nr_int(1);
        mth_msg_suppress_push();
        bool ok = nr_lower(&T, r0, one);
        mth_msg_suppress_pop();
        expr_free(one);
        expr_free(r0);
        if (!ok || T.n == 0 || T.p[0].k != L->nv) { nr_lower_free(&T); return NULL; }
        Expr** ors = malloc(T.n * sizeof(Expr*));
        bool good = true;
        for (size_t i = 0; i < T.n && good; i++) {
            /* recover the simplex from its map: vertex 0 at t = 0, edges from
             * the coefficients -- simpler: re-derive from images at corners */
            Expr* zero[NI_MAX_VARS];
            for (size_t j = 0; j < L->nv; j++) zero[j] = nr_int(0);
            Expr* o[NI_MAX_VARS];
            for (size_t m = 0; m < L->nv; m++) o[m] = nr_ev(nr_subst(T.p[i].img[m], L->vars, zero, L->nv));
            Expr* ol = nr_fn(SYM_List, o, L->nv);
            Expr* e[NI_MAX_VARS];
            for (size_t j = 0; j < L->nv; j++) {
                /* vertex j+1: t_1 = .. = t_j = 0, t_{j+1} = 1 under the Stroud
                 * map (u_{j+1} = 1, the rest 0) */
                Expr* tv[NI_MAX_VARS];
                for (size_t q = 0; q < L->nv; q++) tv[q] = nr_int(q == j);
                Expr* pv[NI_MAX_VARS];
                for (size_t m = 0; m < L->nv; m++)
                    pv[m] = nr_ev(nr_sub(nr_subst(T.p[i].img[m], L->vars, tv, L->nv), nr_c(o[m])));
                e[j] = nr_fn(SYM_List, pv, L->nv);
                for (size_t q = 0; q < L->nv; q++) expr_free(tv[q]);
            }
            ors[i] = nr_affine_cond(L, ol, e, L->nv, false);
            if (!ors[i]) good = false;
            for (size_t j = 0; j < L->nv; j++) { expr_free(e[j]); expr_free(zero[j]); }
            expr_free(ol);
            if (!good) { for (size_t q = 0; q < i; q++) expr_free(ors[q]); }
        }
        Expr* r = NULL;
        if (good) r = T.n == 1 ? ors[0] : nr_fn(SYM_Or, ors, T.n);
        free(ors);
        nr_lower_free(&T);
        return r;
    }
    if (head_is(reg, SYM_Parallelogram) || head_is(reg, SYM_Parallelepiped)) {
        size_t d, dw;
        if (n != 2 || !nr_point(nr_at(reg, 0), 0, &d) || d != L->nv
            || !nr_points(nr_at(reg, 1), 1, &dw) || dw != d || nr_len(nr_at(reg, 1)) != d)
            return NULL;
        Expr* e[NI_MAX_VARS];
        for (size_t j = 0; j < d; j++) e[j] = nr_at(nr_at(reg, 1), j);
        return nr_affine_cond(L, nr_at(reg, 0), e, d, true);
    }
    if (head_is(reg, SYM_ImplicitRegion)) {
        double lo[NI_MAX_VARS], hi[NI_MAX_VARS];
        bool bb;
        return nr_implicit_cond(L, reg, lo, hi, &bb);
    }
    if (head_is(reg, SYM_RegionUnion) || head_is(reg, SYM_RegionIntersection)) {
        if (n == 0) return NULL;
        Expr** cs = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            cs[i] = nr_cond(L, nr_at(reg, i));
            if (!cs[i]) {
                for (size_t q = 0; q < i; q++) expr_free(cs[q]);
                free(cs);
                return NULL;
            }
        }
        Expr* r = nr_fn(head_is(reg, SYM_RegionUnion) ? SYM_Or : SYM_And, cs, n);
        free(cs);
        return r;
    }
    if (head_is(reg, SYM_RegionDifference) && n == 2) {
        Expr* a = nr_cond(L, nr_at(reg, 0));
        Expr* b = a ? nr_cond(L, nr_at(reg, 1)) : NULL;
        if (!b) { expr_free(a); return NULL; }
        return nr_f2(SYM_And, a, nr_f1(SYM_Not, b));
    }
    return NULL;
}

/* A numeric bounding box of a full-dimensional region (false: unknown). */
static bool nr_bbox(NrLower* L, const Expr* reg, double* lo, double* hi) {
    size_t n = nr_len(reg);
    if (head_is(reg, SYM_RegionUnion) || head_is(reg, SYM_RegionIntersection)) {
        if (n == 0) return false;
        bool uni = head_is(reg, SYM_RegionUnion);
        bool any = false;
        for (size_t i = 0; i < n; i++) {
            double l[NI_MAX_VARS], h[NI_MAX_VARS];
            if (!nr_bbox(L, nr_at(reg, i), l, h)) {
                if (uni) return false;
                continue;                   /* an intersection is inside any member's box */
            }
            for (size_t j = 0; j < L->nv; j++) {
                if (!any) { lo[j] = l[j]; hi[j] = h[j]; }
                else if (uni) { lo[j] = fmin(lo[j], l[j]); hi[j] = fmax(hi[j], h[j]); }
                else { lo[j] = fmax(lo[j], l[j]); hi[j] = fmin(hi[j], h[j]); }
            }
            any = true;
        }
        if (!any) return false;
        for (size_t j = 0; j < L->nv; j++) if (hi[j] < lo[j]) hi[j] = lo[j];
        return true;
    }
    if (head_is(reg, SYM_RegionDifference) && n == 2) return nr_bbox(L, nr_at(reg, 0), lo, hi);
    if (head_is(reg, SYM_ImplicitRegion)) {
        bool bb;
        Expr* c = nr_implicit_cond(L, reg, lo, hi, &bb);
        bool ok = c && bb;
        expr_free(c);
        return ok;
    }
    /* a primitive: lower it quietly and bound its pieces by sampling the
     * images at the corners -- exact for the affine pieces; the round pieces
     * are bounded from their centre and radii */
    if (head_is(reg, SYM_Disk) || head_is(reg, SYM_Annulus)) {
        NrRound r;
        bool ok = L->nv == 2 && nr_round(reg, head_is(reg, SYM_Annulus), &r);
        if (!ok) { if (L->nv == 2) nr_round_free(&r); return false; }
        double c0, c1, a, b, s = 1.0;
        nr_num(nr_at(r.c, 0), &c0); nr_num(nr_at(r.c, 1), &c1);
        nr_num(r.a, &a); nr_num(r.b, &b);
        if (r.r2) nr_num(r.r2, &s);
        lo[0] = c0 - a * s; hi[0] = c0 + a * s;
        lo[1] = c1 - b * s; hi[1] = c1 + b * s;
        nr_round_free(&r);
        return true;
    }
    if (head_is(reg, SYM_Ball) || head_is(reg, SYM_Ellipsoid)) {
        size_t d = 3;
        if (n >= 1 && !nr_point(nr_at(reg, 0), 0, &d)) return false;
        if (d != L->nv || n > 2) return false;
        for (size_t m = 0; m < d; m++) {
            double c = 0.0, a = 1.0;
            if (n >= 1) nr_num(nr_at(nr_at(reg, 0), m), &c);
            if (n == 2) {
                const Expr* rr = nr_at(reg, 1);
                if (nr_is_list(rr)) { if (nr_len(rr) != d || !nr_num(nr_at(rr, m), &a)) return false; }
                else if (!nr_num(rr, &a)) return false;
            }
            lo[m] = c - fabs(a); hi[m] = c + fabs(a);
        }
        return true;
    }
    NrLower T = { .nv = L->nv, .top = reg };
    for (size_t i = 0; i < L->nv; i++) T.vars[i] = L->vars[i];
    Expr* one = nr_int(1);
    mth_msg_suppress_push();
    bool ok = nr_lower(&T, reg, one);
    mth_msg_suppress_pop();
    expr_free(one);
    if (!ok || T.n == 0) { nr_lower_free(&T); return false; }
    for (size_t j = 0; j < L->nv; j++) { lo[j] = INFINITY; hi[j] = -INFINITY; }
    for (size_t i = 0; i < T.n && ok; i++) {
        NrPiece* p = &T.p[i];
        if (p->k != L->nv) { ok = false; break; }
        /* corners of the parameter box (constant bounds; affine and
         * trilinear images are bounded by their corner images) */
        double clo[NI_MAX_VARS], chi[NI_MAX_VARS];
        for (size_t j = 0; j < p->k; j++)
            if (!nr_num(p->lo[j], &clo[j]) || !nr_num(p->hi[j], &chi[j])) ok = false;
        if (!ok) break;
        if (p->k > 12) { ok = false; break; }
        for (size_t mask = 0; mask < ((size_t)1 << p->k); mask++) {
            Expr* tv[NI_MAX_VARS];
            for (size_t j = 0; j < p->k; j++) tv[j] = expr_new_real((mask >> j) & 1 ? chi[j] : clo[j]);
            for (size_t m = 0; m < L->nv && ok; m++) {
                Expr* x = nr_ev(nr_subst(p->img[m], L->vars, tv, p->k));
                double d;
                if (!nr_num(x, &d)) ok = false;
                else { lo[m] = fmin(lo[m], d); hi[m] = fmax(hi[m], d); }
                expr_free(x);
            }
            for (size_t j = 0; j < p->k; j++) expr_free(tv[j]);
        }
    }
    nr_lower_free(&T);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Boolean combinations                                               *
 * ------------------------------------------------------------------ */

static bool nr_lower_boolean(NrLower* L, const Expr* reg, const Expr* coef) {
    size_t n = nr_len(reg);
    if (n == 0 || (head_is(reg, SYM_RegionDifference) && n != 2)) { nr_fail_unsupported(reg); return false; }
    if (n == 1 && !head_is(reg, SYM_RegionDifference)) return nr_lower(L, nr_at(reg, 0), coef);
    /* a union of members with pairwise disjoint bounding boxes: the sum */
    if (head_is(reg, SYM_RegionUnion)) {
        double (*lo)[NI_MAX_VARS] = malloc(n * sizeof *lo);
        double (*hi)[NI_MAX_VARS] = malloc(n * sizeof *hi);
        bool disjoint = true;
        for (size_t i = 0; i < n && disjoint; i++)
            if (!nr_bbox(L, nr_at(reg, i), lo[i], hi[i])) disjoint = false;
        for (size_t i = 0; i < n && disjoint; i++)
            for (size_t j = i + 1; j < n && disjoint; j++) {
                bool sep = false;
                for (size_t m = 0; m < L->nv && !sep; m++)
                    if (hi[i][m] < lo[j][m] || hi[j][m] < lo[i][m]) sep = true;
                if (!sep) disjoint = false;
            }
        free(lo); free(hi);
        if (disjoint) {
            for (size_t i = 0; i < n; i++)
                if (!nr_lower(L, nr_at(reg, i), coef)) return false;
            return true;
        }
    }
    Expr* c = nr_cond(L, reg);
    if (!c) {
        nr_msg("reg", reg, "combines regions that have no membership condition "
               "NIntegrate can decompose.");
        return false;
    }
    double lo[NI_MAX_VARS], hi[NI_MAX_VARS];
    bool bb = nr_bbox(L, reg, lo, hi);
    bool ok = nr_lower_cond(L, reg, c, coef, bb ? lo : NULL, bb ? hi : NULL);
    expr_free(c);
    return ok;
}

static bool nr_lower_implicit(NrLower* L, const Expr* reg, const Expr* coef) {
    double lo[NI_MAX_VARS], hi[NI_MAX_VARS];
    bool bb;
    const Expr* vs = nr_len(reg) == 2 ? nr_at(reg, 1) : NULL;
    size_t k = vs ? (nr_is_list(vs) ? nr_len(vs) : 1) : 0;
    if (vs && k != L->nv) { nr_fail_dim(L, reg, k); return false; }
    Expr* c = nr_implicit_cond(L, reg, lo, hi, &bb);
    if (!c) { nr_fail_unsupported(reg); return false; }
    if (nr_has_equation(c)) {
        expr_free(c);
        nr_msg("reg", reg, "is defined by an equation (a curve or surface); NIntegrate "
               "integrates over implicit regions given by inequalities.");
        return false;
    }
    bool ok = nr_lower_cond(L, reg, c, coef, bb ? lo : NULL, bb ? hi : NULL);
    expr_free(c);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Dispatch                                                           *
 * ------------------------------------------------------------------ */

/* Append the pieces of `reg` (evaluated) scaled by `coef` (borrowed) to L;
 * false (after a message) when it cannot be lowered. */
static bool nr_lower(NrLower* L, const Expr* reg, const Expr* coef) {
    if (head_is(reg, SYM_Disk)) return nr_lower_disk(L, reg, coef, false);
    if (head_is(reg, SYM_Annulus)) return nr_lower_disk(L, reg, coef, true);
    if (head_is(reg, SYM_Circle)) return nr_lower_circle(L, reg, coef);
    if (head_is(reg, SYM_Ball)) return nr_lower_ball(L, reg, coef, true, false);
    if (head_is(reg, SYM_Ellipsoid)) return nr_lower_ball(L, reg, coef, true, true);
    if (head_is(reg, SYM_Sphere)) return nr_lower_ball(L, reg, coef, false, false);
    if (head_is(reg, SYM_Rectangle)) return nr_lower_box(L, reg, coef, true);
    if (head_is(reg, SYM_Cuboid)) return nr_lower_box(L, reg, coef, false);
    if (head_is(reg, SYM_Interval)) return nr_lower_interval(L, reg, coef);
    if (head_is(reg, SYM_Triangle)) return nr_lower_triangle(L, reg, coef);
    if (head_is(reg, SYM_Simplex)) return nr_lower_simplex(L, reg, coef);
    if (head_is(reg, SYM_Tetrahedron)) {
        if (nr_len(reg) != 1) { nr_fail_unsupported(reg); return false; }
        return nr_lower_simplex_pts(L, reg, nr_at(reg, 0), 4, coef);
    }
    if (head_is(reg, SYM_Polygon)) return nr_lower_polygon(L, reg, coef);
    if (head_is(reg, SYM_Line)) return nr_lower_line(L, reg, coef);
    if (head_is(reg, SYM_Parallelogram)) return nr_lower_parallel(L, reg, coef, 2);
    if (head_is(reg, SYM_Parallelepiped)) return nr_lower_parallel(L, reg, coef, 0);
    if (head_is(reg, SYM_Hexahedron)) return nr_lower_trilinear(L, reg, coef, 8);
    if (head_is(reg, SYM_Prism)) return nr_lower_trilinear(L, reg, coef, 6);
    if (head_is(reg, SYM_Pyramid)) return nr_lower_trilinear(L, reg, coef, 5);
    if (head_is(reg, SYM_ParametricRegion)) return nr_lower_parametric(L, reg, coef);
    if (head_is(reg, SYM_ImplicitRegion)) return nr_lower_implicit(L, reg, coef);
    if (head_is(reg, SYM_RegionUnion) || head_is(reg, SYM_RegionIntersection)
        || head_is(reg, SYM_RegionDifference))
        return nr_lower_boolean(L, reg, coef);
    if (head_is(reg, SYM_RegionBoundary) && nr_len(reg) == 1) {
        Expr* b = nr_boundary(nr_at(reg, 0));
        if (!b) { nr_fail_unsupported(reg); return false; }
        bool ok = true;
        if (nr_is_list(b)) {
            for (size_t i = 0; i < nr_len(b) && ok; i++) ok = nr_lower(L, nr_at(b, i), coef);
        } else ok = nr_lower(L, b, coef);
        expr_free(b);
        return ok;
    }
    nr_fail_unsupported(reg);
    return false;
}

/* ------------------------------------------------------------------ *
 *  Entry points                                                       *
 * ------------------------------------------------------------------ */

/* A piece result: a number, or a List of them (a vector integrand). */
static bool nr_numeric_result(const Expr* r) {
    if (nr_is_list(r)) {
        for (size_t i = 0; i < nr_len(r); i++)
            if (!nr_numeric_result(nr_at(r, i))) return false;
        return nr_len(r) > 0;
    }
    return expr_is_numeric_quantity((Expr*)r);
}

bool ni_is_region_spec(const Expr* e) {
    if (!head_is(e, SYM_Element) || nr_len(e) != 2) return false;
    const Expr* v = nr_at(e, 0);
    if (v->type == EXPR_SYMBOL) return true;
    if (!nr_is_list(v) || nr_len(v) == 0) return false;
    for (size_t i = 0; i < nr_len(v); i++)
        if (nr_at(v, i)->type != EXPR_SYMBOL) return false;
    return true;
}

/* Collect the parameter symbols of ParametricRegion / ImplicitRegion inside
 * a held region, so the region is evaluated with them localised too. */
static void nr_collect_params(const Expr* e, Expr** out, size_t* n, size_t cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if ((head_is(e, SYM_ParametricRegion) || head_is(e, SYM_ImplicitRegion)) && nr_len(e) == 2) {
        const Expr* vs = nr_at(e, 1);
        size_t m = nr_is_list(vs) ? nr_len(vs) : 1;
        for (size_t i = 0; i < m && *n < cap; i++) {
            const Expr* v = nr_is_list(vs) ? nr_at(vs, i) : vs;
            if (nr_is_list(v) && nr_len(v) >= 1) v = nr_at(v, 0);
            if (v->type == EXPR_SYMBOL) out[(*n)++] = nr_c(v);
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nr_collect_params(e->data.function.args[i], out, n, cap);
}

Expr* ni_region_integrate(Expr* body, Expr* res, size_t pos_end) {
    size_t argc = res->data.function.arg_count;
    size_t ri = 0;
    for (size_t i = 1; i < pos_end; i++) {
        Expr* s = res->data.function.args[i];
        if (ni_is_region_spec(s)) {
            if (ri) {
                ni_warn("reg", "Only one region specification x \\[Element] reg is "
                        "supported per NIntegrate call.");
                return NULL;
            }
            ri = i;
        } else if (!ni_is_spec(s)) return NULL;
    }
    if (!ri) return NULL;
    Expr* spec = res->data.function.args[ri];
    Expr* vspec = nr_at(spec, 0);

    NrLower L;
    memset(&L, 0, sizeof L);
    if (vspec->type == EXPR_SYMBOL) { L.vars[0] = vspec; L.nv = 1; }
    else {
        if (nr_len(vspec) > NI_MAX_VARS) return NULL;
        L.nv = nr_len(vspec);
        for (size_t i = 0; i < L.nv; i++) {
            L.vars[i] = nr_at(vspec, i);
            for (size_t j = 0; j < i; j++)
                if (L.vars[j]->data.symbol.name == L.vars[i]->data.symbol.name) {
                    ni_warn("reg", "The integration variables of a region specification "
                            "must be distinct symbols.");
                    return NULL;
                }
        }
    }

    /* the region, evaluated with the integration variables (and the
     * parameters of ParametricRegion / ImplicitRegion) localised */
    Expr* loc[2 * NI_MAX_VARS];
    size_t nloc = 0;
    for (size_t i = 0; i < L.nv; i++) loc[nloc++] = nr_c(L.vars[i]);
    nr_collect_params(nr_at(spec, 1), loc, &nloc, 2 * NI_MAX_VARS);
    /* The lowering evaluates expressions in the piece coordinates (which
     * reuse the variable names): it runs inside the same localisation, so a
     * global value of x or of a parameter never leaks into a map or a
     * Jacobian. */
    void* frame = mth_block_enter(loc, nloc);
    Expr* reg = evaluate(nr_at(spec, 1));
    L.top = reg;
    Expr* one = nr_int(1);
    bool ok = nr_lower(&L, reg, one);
    expr_free(one);
    mth_block_leave(frame);
    for (size_t i = 0; i < nloc; i++) expr_free(loc[i]);
    expr_free(reg);
    if (!ok) { nr_lower_free(&L); return NULL; }

    /* Σ c_i NIntegrate[J_i f(φ_i), coords_i, other specs, options] */
    Expr* total = NULL;
    Expr** terms = malloc((L.n ? L.n : 1) * sizeof(Expr*));
    size_t nterm = 0;
    bool unevaluated = false;
    for (size_t i = 0; i < L.n && !unevaluated; i++) {
        NrPiece* p = &L.p[i];
        size_t nspec = (pos_end - 2) + p->k;
        size_t nargs = 1 + nspec + (argc - pos_end);
        Expr** a = malloc(nargs * sizeof(Expr*));
        size_t q = 0;
        a[q++] = nr_mul(nr_c(p->jac), nr_subst(body, L.vars, p->img, L.nv));
        for (size_t s = 1; s < pos_end; s++) {
            if (s == ri) {
                for (size_t j = 0; j < p->k; j++)
                    a[q++] = nr_f3(SYM_List, nr_coord(&L, j), nr_c(p->lo[j]), nr_c(p->hi[j]));
                continue;
            }
            /* an ordinary spec after the region may depend on its variables */
            Expr* os = res->data.function.args[s];
            size_t m = nr_len(os);
            Expr** sa = malloc(m * sizeof(Expr*));
            sa[0] = nr_c(nr_at(os, 0));
            for (size_t t = 1; t < m; t++) sa[t] = nr_subst(nr_at(os, t), L.vars, p->img, L.nv);
            a[q++] = nr_fn(SYM_List, sa, m);
            free(sa);
        }
        for (size_t s = pos_end; s < argc; s++) a[q++] = nr_c(res->data.function.args[s]);
        Expr* call = nr_fn(SYM_NIntegrate, a, q);
        free(a);
        unsigned long fired = mth_msg_fired_count();
        Expr* r = nr_ev(call);
        if (nr_is_sym(r, SYM_DollarAborted)) {        /* an abort propagates */
            for (size_t j = 0; j < nterm; j++) expr_free(terms[j]);
            free(terms);
            nr_lower_free(&L);
            return r;
        }
        if (!r || head_is(r, SYM_NIntegrate) || !nr_numeric_result(r)) {
            /* the piece integral stayed unevaluated: say so when it did not
             * (an unbounded region with a divergent integrand, say) */
            if (mth_msg_fired_count() == fired) {
                Expr* full = res->data.function.args[ri];
                char* rs = expr_to_string(nr_at(full, 1));
                ni_warn("regi", "The integral over the region %s could not be "
                        "evaluated numerically (it may diverge).", rs ? rs : "?");
                free(rs);
            }
            expr_free(r);
            unevaluated = true;
            break;
        }
        terms[nterm++] = nr_mul(nr_c(p->coef), r);
    }
    if (unevaluated) {
        for (size_t i = 0; i < nterm; i++) expr_free(terms[i]);
        free(terms);
        nr_lower_free(&L);
        return NULL;
    }
    if (nterm == 0) total = expr_new_real(0.0);
    else total = nr_ev(nr_fn(SYM_Plus, terms, nterm));
    free(terms);
    nr_lower_free(&L);
    return total;
}

/* See nint_internal.h. */
bool ni_region_bbox(const Expr* reg, size_t nv, double* lo, double* hi) {
    if (nv < 1 || nv > NI_MAX_VARS) return false;
    NrLower L = { .nv = nv, .top = reg };
    Expr* vs[NI_MAX_VARS];
    char name[32];
    for (size_t i = 0; i < nv; i++) {
        snprintf(name, sizeof name, "NIntegrate`Private`bbox%u", (unsigned)i);
        vs[i] = expr_new_symbol(name);
        L.vars[i] = vs[i];
    }
    mth_msg_suppress_push();
    bool ok = nr_bbox(&L, reg, lo, hi);
    mth_msg_suppress_pop();
    for (size_t i = 0; i < nv; i++) expr_free(vs[i]);
    return ok;
}
