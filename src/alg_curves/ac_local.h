/*
 * ac_local.h
 * ----------
 * Local analysis of a plane curve at a point: Duval's rational Newton-Puiseux
 * algorithm (D. Duval, "Rational Puiseux expansions", Compositio Math. 70
 * (1989)), run over a number field K (ac_nf.h).
 *
 * Input: G(u, v) in K[u][v] with the point of interest at the origin and
 * G(0, v) not identically zero.  The engine finds the roots v(u) of G that
 * tend to 0 as u -> 0 -- the branches of the curve through the origin, as
 * fractional power series in u -- grouped into rational classes, and reports
 * for each class its ramification index e (over the u-line) and the number of
 * places over the algebraic closure it stands for.  It also accumulates
 *
 *     pairsum = sum over ordered pairs i != j of v_u(v_i - v_j),
 *
 * from which the delta invariant of the point follows:
 *
 *     delta = (pairsum - sum over places (e - 1)) / 2.
 *
 * (v_u(disc of the local factor) = 2 delta + sum (e - 1), the Dedekind
 * discriminant formula; see van Hoeij 1994 and Deconinck-Patterson 2011.)
 */
#ifndef AC_LOCAL_H
#define AC_LOCAL_H

#ifdef USE_FLINT

#include "ac_nf.h"
#include "ac_internal.h"

/* G(u, v) = sum_j c[j](u) v^j over F->K. */
typedef struct {
    AcNF*            F;      /* borrowed */
    slong            len;
    gr_poly_struct*  c;
} AcLoc;

void ac_loc_init(AcLoc* G, AcNF* F);
void ac_loc_clear(AcLoc* G);
/* G(u, v) = f(x0 + u, y0 + v) for an integer bpoly f and x0, y0 in K. */
int  ac_loc_from_bpoly_shift(AcLoc* G, const ac_bpoly_t f, gr_srcptr x0, gr_srcptr y0);
/* G(u, v) = v^n f(x0 + u, 1/v), n = deg_y f: the fibre point y = infinity. */
int  ac_loc_from_bpoly_inf(AcLoc* G, const ac_bpoly_t f, gr_srcptr x0);
/* G(u, v) = f(x0 + u, y0 + v) for f = Sum_j c[j](x) y^j with c[j] polynomials
 * over the field Kc, mapped into G->F by theta_img (the image of Kc's
 * generator; Kc == NULL when the c[j] are already over G->F). */
int  ac_loc_from_gpoly_shift(AcLoc* G, const gr_poly_struct* c, slong len, AcNF* Kc,
                             gr_srcptr theta_img, gr_srcptr x0, gr_srcptr y0);
/* Order of G at the origin (min i + j over the support); -1 for G = 0. */
slong ac_loc_order(const AcLoc* G);

/* One rational branch class. */
typedef struct {
    slong e;       /* ramification index over the u-line                    */
    slong count;   /* places over the algebraic closure in this class       */
} AcBranch;

typedef struct {
    slong     nbr;
    AcBranch* br;
    fmpq_t    pairsum;
    slong     roots;   /* number of roots v(u) -> 0 (= sum e * count)        */
} AcLocResult;

void ac_locres_init(AcLocResult* R);
void ac_locres_clear(AcLocResult* R);
/* Analyse the branches of G through the origin.  1 on success. */
int  ac_loc_analyze(AcLocResult* R, const AcLoc* G);
/* delta = (pairsum - sum count (e - 1)) / 2; 0 on a non-integral result
 * (an internal inconsistency). */
int  ac_locres_delta(slong* delta, const AcLocResult* R);
/* sum over places of (e - 1). */
slong ac_locres_ramification(const AcLocResult* R);
/* number of places. */
slong ac_locres_places(const AcLocResult* R);

/* The Newton polygon (full lower convex hull) of the support of G:
 * vertices (j, i) = (v-exponent, u-exponent), left to right.  Returns the
 * number of vertices; *vj, *vi are flint_malloc'd. */
slong ac_loc_newton_polygon(const AcLoc* G, slong** vj, slong** vi);

/* Building blocks shared with the Puiseux coefficient engine (ac_puiseux.c). */
slong ac_poly_val(const gr_poly_struct* p, gr_ctx_t K);
slong ac_lower_hull(const slong* val, slong lo, slong hi, slong* out);
int   ac_loc_map(AcLoc* out, const AcLoc* G, AcNF* E, gr_srcptr theta_img);
/* Duval's child G1(U, V) = U^-l G(xi^vp U^q, U^m (xi^up + V)). */
int   ac_loc_child(AcLoc* G1, const AcLoc* G, gr_srcptr xi, slong m, slong q,
                   slong up, slong vp, slong l);
/* up q - vp m = 1 */
void  ac_bezout(slong q, slong m, slong* up, slong* vp);
slong ac_slong_gcd(slong a, slong b);

/* ------------------------------------------------------------------ */
/*  Branch enumeration (ac_puiseux.c)                                  */
/* ------------------------------------------------------------------ */

/* One rational branch class through a point, handed to a consumer:
 *   x = x0 + gamma T^e,  y = y0 + v(T) mod T^prec   (inf_y: 1/y = v(T)),
 * all in the number field F (valid only during the callback).  carry[0] is
 * x0, carry[1] is y0, then the caller's extra elements, all mapped into F.
 * count = the number of places (Galois conjugates) the class stands for. */
typedef struct {
    AcNF*               F;
    slong               e;
    gr_srcptr           gamma;
    gr_srcptr*          carry;
    slong               ncarry;
    const gr_poly_struct* v;
    slong               prec;
    slong               count;
    int                 inf_y;
} AcBranchData;

typedef int (*AcBranchFn)(void* ud, const AcBranchData* b);

/* A cache of branch classes: owned copies (each in its own clone of the
 * branch field) of what an enumeration handed its consumer, so expensive
 * enumerations (deep Puiseux towers over number fields) run once and are
 * replayed: the integral-basis loops need the same branches over a prime for
 * every basis element and every division step.  The first AC_CACHE_CARRY
 * carried elements are kept (x0, y0, and e.g. the image of a base field's
 * generator). */
#define AC_CACHE_CARRY 4
typedef struct {
    AcNF*        F;
    slong        e, prec, count, ncarry;
    int          inf_y;
    gr_ptr       gamma, carry[AC_CACHE_CARRY];
    gr_poly_t    v;
} AcCachedBranch;

typedef struct {
    slong            num, alloc;
    AcCachedBranch*  b;
} AcBranchCache;

void ac_branch_cache_init(AcBranchCache* C);
void ac_branch_cache_clear(AcBranchCache* C);
/* An AcBranchFn: ud is the AcBranchCache to append to. */
int  ac_branch_cache_add(void* ud, const AcBranchData* b);
/* Hand every cached class to fn (1 when every call returned nonzero). */
int  ac_branch_cache_run(const AcBranchCache* C, AcBranchFn fn, void* ud);

/* U = x0 + gamma T^e, V = y0 + v(T): the branch in its chart coordinates. */
int ac_branch_coords(gr_poly_t U, gr_poly_t V, const AcBranchData* b);

/* Enumerate the branches of f through (x0, y0) (x0, y0 in K), or with
 * inf_y the branches over x0 with y -> infinity (y0 ignored; v is then the
 * series of 1/y), with v to precision T^prec (absolute, in the branch
 * parameter T).  1 on success. */
int ac_branches_at_point(const ac_bpoly_t f, AcNF* K, gr_srcptr x0, gr_srcptr y0,
                         gr_srcptr* extra, slong nextra, slong prec, int inf_y,
                         AcBranchFn fn, void* ud);

/* The same from a chart G (over its field G->F) the caller built: carry[0..]
 * (x0, y0, extras, all in G->F) are handed through, mapped along the field
 * extensions the expansion needs. */
int ac_branches_from_loc(const AcLoc* G, gr_srcptr* carry, slong ncarry, slong prec_x,
                         int inf_y, AcBranchFn fn, void* ud);

/* Every branch of f over the Galois class of roots alpha of the irreducible
 * p (finite fibre points, then y = infinity), one call per rational class;
 * carry[0] = alpha, carry[1] = y0.  prec < 0 requests, per branch, the
 * T-precision e |prec| + 1 (e its ramification index) -- what a test of
 * x-valuation |prec| needs (also for ac_branches_at_point). */
int ac_fibre_branches(const ac_bpoly_t f, const fmpz_poly_t p, slong prec,
                      AcBranchFn fn, void* ud);
/* The same for the curve f reduced mod p = P->mod.n, over the class of roots
 * of the monic irreducible P in GF(p)[x]: the branch fields are GF(p^k)
 * (AC_NF_KIND_FQ).  Valid when the expansions are tame (p > deg_y f). */
int ac_fibre_branches_mod(const ac_bpoly_t f, const nmod_poly_t P, slong prec,
                          AcBranchFn fn, void* ud);

/* ------------------------------------------------------------------ */
/*  Singular points of a curve (ac_singular.c)                         */
/* ------------------------------------------------------------------ */

enum { AC_CHART_AFFINE = 0, AC_CHART_INF_Y1 = 1, AC_CHART_INF_X1 = 2 };

/* Called once per Galois class of singular points of the projective closure,
 * at a representative (x0, y0) in K of the CHART polynomial fchart:
 *   AC_CHART_AFFINE : fchart = f(x, y), the point (x0, y0);
 *   AC_CHART_INF_Y1 : fchart(z, t) = F(t, 1, z), the point [y0 : 1 : 0], x0 = 0;
 *   AC_CHART_INF_X1 : fchart(z, y) = F(1, y, z), the point [1 : 0 : 0].
 * delta and ram (sum of e - 1 over its places) as the Duval engine found them.
 * Returns 1 to continue, 0 to abort the walk. */
typedef int (*AcSingFn)(void* ud, int chart, const ac_bpoly_t fchart, AcNF* K,
                        gr_srcptr x0, gr_srcptr y0, slong delta, slong ram);
int ac_walk_singular_points(const ac_bpoly_t f, AcSingFn fn, void* ud);
/* Sum of (e - 1) over the places of f above the finite x-line (1 on success). */
int ac_finite_ramification(const ac_bpoly_t f, slong* ram);
/* Y1(z, t) = F(t, 1, z) and X1(z, y) = F(1, y, z): the charts at infinity of
 * the projective closure, as bpolys in "x" = z. */
void  ac_charts_at_infinity(ac_bpoly_t Y1, ac_bpoly_t X1, const ac_bpoly_t f);
/* The same for f regarded as a form of degree d >= deg f (z^(d - deg f) f^h). */
void  ac_charts_at_infinity_deg(ac_bpoly_t Y1, ac_bpoly_t X1, const ac_bpoly_t f, slong d);
/* Exact projective coordinates of a Galois class of points (see
 * ac_singular.c): a List of {x, y, z}. */
Expr* ac_class_coordinates(int chart, const fmpz_poly_t p, const gr_poly_t r, AcNF* K0);

/* Every branch of f through every common point of f and the form g of degree
 * gdeg (>= deg g; g^h = z^(gdeg - deg g) g(x/z, y/z) z^deg g), affine and on
 * the line at infinity, one call per Galois class; `chart` tells the
 * coordinates of the branch (see AcSingFn).  f and g must have no common
 * component (ac_intersect.c). */
typedef int (*AcPointBranchFn)(void* ud, int chart, const AcBranchData* b);
int ac_common_branches(const ac_bpoly_t f, const ac_bpoly_t g, slong gdeg, slong prec,
                       AcPointBranchFn fn, void* ud);

/* ------------------------------------------------------------------ */
/*  Riemann-Roch and places (ac_divisor.c)                             */
/* ------------------------------------------------------------------ */

/* A basis of L(D), D an Association of rational places -> multiplicities. */
Expr* ac_riemann_roch(AcCurve* c, const Expr* assoc, slong* dim, const char* H);
/* Is key ({x0, y0} or {x0, y0, z0}, rational) a single rational place of c? */
int   ac_rational_place_ok(AcCurve* c, const Expr* key);
/* Laurent coefficients of the rational functions funcs[k] (Exprs in x, y) at
 * the rational place `key`, in its local parameter, for exponents lo..hi:
 * out (nf x (hi - lo + 1), initialised by the caller).  Fails if some function
 * has a pole of order > -lo there. */
#include <flint/fmpq_mat.h>
int   ac_place_laurent(AcCurve* c, const Expr* key, Expr* const* funcs, slong nf,
                       slong lo, slong hi, fmpq_mat_t out);

#endif /* USE_FLINT */
#endif /* AC_LOCAL_H */
