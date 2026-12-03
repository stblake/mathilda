/*
 * ac_nf.h
 * -------
 * Number fields for the local analysis of the algebraic-curves package:
 * K = Q(theta) given by the minimal polynomial of theta, with element
 * arithmetic on FLINT's generic rings (gr_ctx over nf), polynomial
 * factorisation over K (Trager's norm method) and simple extensions K(xi)
 * re-expressed by a primitive element, so a tower of extensions stays ONE
 * simple field Q(eta) with fast nf arithmetic.
 *
 * Fields are heap objects (gr_ctx keeps a pointer to the nf_t inside), created
 * by ac_nf_new / ac_nf_new_q / ac_nf_extend and released by ac_nf_free.
 */
#ifndef AC_NF_H
#define AC_NF_H

#ifdef USE_FLINT

#include <flint/flint.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>

typedef struct {
    gr_ctx_t    K;        /* gr context over nf (owns its nf_struct)         */
    fmpq_poly_t m;        /* minimal polynomial of the generator theta       */
    slong       deg;      /* [K : Q]                                         */
} AcNF;

/* The nf_struct owned by the gr context: FLINT's gr nf context stores the
 * pointer in the first word of its data (src/gr/nf.c, _gr_nf_ctx_t). */
#define AC_NF_PTR(F) (*(nf_struct**)((F)->K))

/* K = Q(theta), m irreducible over Q (not checked). */
AcNF* ac_nf_new(const fmpq_poly_t m);
/* K = Q, presented as Q(theta) with theta = 0 (m = t). */
AcNF* ac_nf_new_q(void);
void  ac_nf_free(AcNF* F);

/* Element <-> polynomial in theta. */
void  ac_nf_get_fmpq_poly(fmpq_poly_t p, gr_srcptr a, AcNF* F);
int   ac_nf_set_fmpq_poly(gr_ptr a, const fmpq_poly_t p, AcNF* F);
int   ac_nf_gen(gr_ptr a, AcNF* F);

/* The irreducible factorisation of phi in K[Z] (phi nonzero, non-constant):
 * monic irreducible factors fac[i] with multiplicities mult[i].  For each
 * factor, norm[i] (primitive in Z[Z]) and shift[i] record the Trager data:
 * norm[i] is the minimal polynomial over Q of xi + shift[i] * theta for a root
 * xi of fac[i] -- exactly what ac_nf_extend needs. */
typedef struct {
    slong            num;
    gr_poly_struct*  fac;      /* over F->K                               */
    slong*           mult;
    fmpz_poly_struct* norm;
    slong*           shift;
    AcNF*            F;
} AcNFFactor;

int   ac_nf_factor(AcNFFactor* out, const gr_poly_t phi, AcNF* F);
void  ac_nf_factor_clear(AcNFFactor* f);

/* K' = K(xi), xi a root of the monic irreducible psi over K of degree >= 2,
 * with the Trager data (norm, shift) of ac_nf_factor.  Returns the new field
 * (generator eta = xi + shift*theta) and sets theta_img, xi_img (elements of
 * the NEW field, initialised by the caller in the new field's context via
 * ac_nf_elem_new) to the images of theta and xi.  NULL on failure. */
AcNF* ac_nf_extend(const AcNF* K, const gr_poly_t psi, const fmpz_poly_t norm,
                   slong shift, gr_ptr* theta_img, gr_ptr* xi_img);

/* The image in Knew of a in K, given theta's image. */
int   ac_nf_map(gr_ptr out, AcNF* Knew, gr_srcptr a, AcNF* K, gr_srcptr theta_img);

/* Heap elements. */
gr_ptr ac_nf_elem_new(AcNF* F);
void   ac_nf_elem_free(gr_ptr a, AcNF* F);

#endif /* USE_FLINT */
#endif /* AC_NF_H */
