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

#endif /* USE_FLINT */
#endif /* AC_LOCAL_H */
