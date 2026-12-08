/*
 * ac_etale.h
 * ----------
 * The fibre of a curve over a prime of the x-line, split into its SINGULAR
 * part (Duval's rational Puiseux expansions, one per class, ac_puiseux.c) and
 * its ETALE part: the simple roots of g(alpha, y), where the curve is smooth
 * and unramified over x, taken together as the algebra A = K0[y]/(s) (s the
 * squarefree part of g(alpha, y) of multiplicity one) -- no factorisation of
 * s, no field extension.  Over A the branch is x = alpha + T, y = W(T) in
 * A[[T]], the Newton lift of y mod s.
 *
 * Why: the integral-basis loops (ac_intbasis*.c) need every place over each
 * prime P with P^2 | disc.  Factoring g(alpha, y) over the residue field
 * K0 = K[x]/(P) costs a norm of degree [K0 : Q] deg_y g factored over Z --
 * 50 s for a degree-8 curve over a degree-24 residue field -- although only
 * the (few, low-degree) repeated factors carry singular places.
 *
 * Conditions over A are written over K0 through the basis y^b (b < deg s):
 * an equation with coefficients in A is deg s equations over K0.
 */
#ifndef AC_ETALE_H
#define AC_ETALE_H

#ifdef USE_FLINT

#include "ac_local.h"

typedef struct {
    AcNF*            F;        /* K0 (owned clone)                              */
    gr_poly_t        s;        /* monic squarefree, deg m >= 1, over F          */
    slong            m;
    gr_ptr           alpha;    /* x = alpha + T                                 */
    gr_ptr           extra;    /* a carried element of F (e.g. theta's image)   */
    slong            prec;     /* T-precision of W                              */
    gr_poly_struct*  W;        /* W[t] in F[y]/(s), t < prec                    */
} AcEtale;

typedef struct {
    slong     num, alloc;
    AcEtale*  e;
} AcEtaleList;

void ac_etale_list_init(AcEtaleList* L);
void ac_etale_list_clear(AcEtaleList* L);

/* The fibre of g = Sum_j c[j](x) y^j (c over K0, monic in y: c[len-1] = 1)
 * over x = alpha (alpha in K0): singular branches to `cache` (T-precision
 * e kprec + 1 each, carry = {alpha, y0, extra} mapped), the etale part (if
 * any) appended to `et` with W to precision kprec + 1.  extra may be NULL. */
int  ac_fibre_split(AcNF* K0, gr_srcptr alpha, gr_srcptr extra, const gr_poly_struct* c, slong len,
                    slong kprec, AcBranchCache* cache, AcEtaleList* et);

/* N(alpha + T, W(T)) mod T^n as n elements of A (polys in y mod s over F),
 * N = Sum_j A[j](x) w^j with A[j] over F. */
int  ac_etale_series(gr_poly_struct* out, const AcEtale* E, const gr_poly_struct* A, slong len, slong n);

/* out[t] = Sum_(i <= t) a[i] * b[t - i] mod s for t < n: a an A-series, b a
 * scalar series over F (gr_poly in T). */
int  ac_etale_mul_scalar_series(gr_poly_struct* out, const AcEtale* E, const gr_poly_struct* a,
                                const gr_poly_t b, slong n);

/* The van Hoeij integrality conditions at the etale part E (e = 1, x =
 * alpha + T) for one division step: unknown columns (i, t, k) -> index
 * (i dp + t) nK + k for i < d, t < dp, k < nK, holding
 *     scal[k] * N_i(X, W) * Q[i](X) * X^t,        X = alpha + T,
 * and the constant column nu = d dp nK holding N_d(X, W); N[i] is N_i as
 * i + 1 polys over E->F (coefficients of w^j), Q[i] = D_d / D_i over E->F,
 * scal the nK scalars (NULL: nK = 1, scal = 1).  Each T^s coefficient (s <
 * prec) of each column is an element of A; its y^b coordinates (b < m) give
 * m equations over E->F, handed to addrow(rows, coef[0..nu], E->F). */
typedef void (*AcRowFn)(void* rows, gr_srcptr* coef, AcNF* F);
int  ac_etale_conditions(const AcEtale* E, slong d, slong dp, slong nK, gr_srcptr scal,
                         gr_poly_struct* const* N, const gr_poly_struct* Q, slong prec,
                         AcRowFn addrow, void* rows);

#endif /* USE_FLINT */
#endif /* AC_ETALE_H */
