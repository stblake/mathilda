/*
 * ac_linalg.h
 * -----------
 * Exact linear conditions over Q for the algebraic-curves package, and series
 * helpers over a number field.
 *
 * Linear conditions over a number field F on RATIONAL unknowns (coefficients
 * of adjoint polynomials, of Riemann-Roch candidates, ...) are recorded as
 * rational rows: an F-linear equation sum_k c_k a_k = 0 with a_k in F becomes
 * [F : Q] rational equations, one per coordinate of the a_k in the power
 * basis of F.  Because the unknowns are rational, the equations at one
 * representative branch of a Galois class imply those at its conjugates.
 */
#ifndef AC_LINALG_H
#define AC_LINALG_H

#ifdef USE_FLINT

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include "ac_nf.h"
#include "ac_internal.h"
#include "ac_local.h"

typedef struct {
    slong ncols;
    slong nrows;
    slong alloc;
    fmpq* data;          /* nrows x ncols, row-major */
} AcQRows;

void   acq_init(AcQRows* A, slong ncols);
void   acq_clear(AcQRows* A);
/* Append the rational equations of  sum_k coef[k] c_k = 0  (coef[k] in F). */
void   acq_add_field_equation(AcQRows* A, gr_srcptr* coef, AcNF* F);
/* A basis of the solution space: the columns of N (ncols x k); returns k.
 * The basis is in reduced form (from the RREF of A) and integral. */
slong  acq_nullspace(fmpq_mat_t N, AcQRows* A);
/* Compress A to its RREF rows (keeps memory bounded). */
void   acq_compress(AcQRows* A);

/* Series over F: p(T) for an integer polynomial p and a series s, mod T^n. */
int    ac_series_compose_fmpz(gr_poly_t out, const fmpz_poly_t p, const gr_poly_t s,
                              slong n, AcNF* F);
/* f(U(T), V(T)) mod T^n for an integer bpoly f. */
int    ac_series_eval_bpoly(gr_poly_t out, const ac_bpoly_t f, const gr_poly_t U,
                            const gr_poly_t V, slong n, AcNF* F);
/* a(alpha + gamma T^e) mod T^n for a polynomial a over F: a Taylor shift by
 * alpha and the coefficients spread to T^(e k) times gamma^k -- no series
 * product (x on a Puiseux branch is this binomial). */
int    ac_series_at_binomial(gr_poly_t out, const gr_poly_t a, gr_srcptr alpha,
                             gr_srcptr gamma, slong e, slong n, AcNF* F);
/* Sum_j A_j(T) W(T)^j mod T^n (Horner: len - 1 series products). */
int    ac_series_horner(gr_poly_t out, const gr_poly_struct* A, slong len,
                        const gr_poly_t W, slong n, AcNF* F);

/* Valuation of a series (-1 for zero). */
slong  ac_series_val(const gr_poly_t s, AcNF* F);

/* Rows: the form sum_k c_k x^mi[k] y^mj[k] of degree m (homogenised, read in
 * the chart's coordinates U = first chart variable, V = second) vanishes to
 * order >= target along the branch (U(T), V(T)) over F.  ac_diff.c. */
int ac_form_rows(AcQRows* rows, const gr_poly_t U, const gr_poly_t V, AcNF* F, int chart,
                 slong m, slong nm, const slong* mi, const slong* mj, slong target);
/* The adjoint conditions on forms of degree m at every singular point. */
int ac_adjoint_conditions(AcQRows* rows, const ac_bpoly_t f, slong m, slong nm,
                          slong* mi, slong* mj);

#endif /* USE_FLINT */
#endif /* AC_LINALG_H */
