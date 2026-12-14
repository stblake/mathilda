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
#include "flint_compat.h"
#include <flint/nmod_poly.h>
#include <flint/fq_nmod.h>

/* Two kinds of field share this type, so the Puiseux engine (which only ever
 * calls gr_* arithmetic plus the factor / extend / map operations below) runs
 * over both:
 *   AC_NF_KIND_Q  : a number field Q(theta), m its minimal polynomial over Q;
 *   AC_NF_KIND_FQ : a finite field GF(p^deg) = GF(p)[t]/(mp), theta = t mod mp,
 *                   for the integral basis of a curve reduced mod p.  Only
 *                   tame situations are meant (p > deg_y of the curve), where
 *                   Duval's algorithm is valid verbatim. */
enum { AC_NF_KIND_Q = 0, AC_NF_KIND_FQ = 1 };

typedef struct {
    gr_ctx_t    K;        /* gr context over nf (owns its nf_struct) or fq_nmod */
    fmpq_poly_t m;        /* Q: minimal polynomial of theta (FQ: unused, 0)  */
    slong       deg;      /* [K : Q] or [K : GF(p)]                           */
    int         kind;     /* AC_NF_KIND_Q / AC_NF_KIND_FQ                     */
    ulong       p;        /* FQ: the characteristic                           */
    nmod_poly_t mp;       /* FQ: the modulus of K over GF(p) (Q: unused)      */
    fq_nmod_ctx_struct* fq;  /* FQ: the fq_nmod context the gr context refers to */
} AcNF;

/* The nf_struct owned by the gr context: FLINT's gr nf context stores the
 * pointer in the first word of its data (src/gr/nf.c, _gr_nf_ctx_t). */
#define AC_NF_PTR(F) (*(nf_struct**)((F)->K))

/* K = Q(theta), m irreducible over Q (not checked). */
AcNF* ac_nf_new(const fmpq_poly_t m);
/* K = Q, presented as Q(theta) with theta = 0 (m = t). */
AcNF* ac_nf_new_q(void);
void  ac_nf_free(AcNF* F);
/* K = GF(p)[t]/(mp), mp monic irreducible over GF(p) (not checked), p prime. */
AcNF* ac_nf_new_fq(ulong p, const nmod_poly_t mp);
/* K = GF(p) (mp = t). */
AcNF* ac_nf_new_fp(ulong p);
/* An FQ element as its polynomial in theta over GF(p). */
void  ac_nf_get_nmod_poly(nmod_poly_t out, gr_srcptr a, AcNF* F);

/* Element <-> polynomial in theta. */
void  ac_nf_get_fmpq_poly(fmpq_poly_t p, gr_srcptr a, AcNF* F);
int   ac_nf_set_fmpq_poly(gr_ptr a, const fmpq_poly_t p, AcNF* F);
int   ac_nf_gen(gr_ptr a, AcNF* F);

/* gcd and extended gcd over K[Z], K = Q(theta) or GF(p^k).  Over a number
 * field of degree >= 2 the certified multi-modular engine of src/poly/ffield
 * (ff_gcd_modular / ff_xgcd_modular) runs first: the Euclidean remainder
 * sequence over Q(theta) swells with the field degree (gcd(f, f') of a sextic
 * over a residue field of degree 36 took 1.4 s, the images mod p microseconds);
 * on its decline, and over GF(p^k), FLINT's Euclidean gcd.  The answers are
 * the same: g monic (0 when a = b = 0), and for the extended gcd
 * s a + t b = g with deg s < deg b - deg g, deg t < deg a - deg g (unique). */
int   ac_nf_poly_gcd(gr_poly_t g, const gr_poly_t a, const gr_poly_t b, AcNF* F);
int   ac_nf_poly_xgcd(gr_poly_t g, gr_poly_t s, gr_poly_t t, const gr_poly_t a, const gr_poly_t b, AcNF* F);

/* The irreducible factorisation of phi in K[Z] (phi nonzero, non-constant):
 * monic irreducible factors fac[i] with multiplicities mult[i].  For each
 * factor, norm[i] (primitive in Z[Z]) and shift[i] record the Trager data:
 * norm[i] is the minimal polynomial over Q of xi + shift[i] * theta for a root
 * xi of fac[i] -- exactly what ac_nf_extend needs.  Over a finite field the
 * norm is the zero polynomial and the shift 0 (ac_nf_extend does not need
 * them there: it embeds K into GF(p^(deg * deg psi)) by a root of its modulus). */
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

/* The same map with the powers theta_img^i (i < [K : base]) tabulated once:
 * each image is then a combination of the table with rational (or GF(p))
 * coefficients -- no product of two elements of Knew, where ac_nf_map's
 * Horner pays [K : base] of them.  For mapping many elements (a whole chart). */
typedef struct {
    AcNF*  K;
    AcNF*  E;
    gr_ptr pw;          /* FQ: K->deg elements of E                          */
    fmpq_poly_struct* qp;   /* Q: theta_img^i as polynomials in E's generator  */
} AcNFMap;
int   ac_nf_map_init(AcNFMap* M, AcNF* E, AcNF* K, gr_srcptr theta_img);
int   ac_nf_map_apply(gr_ptr out, const AcNFMap* M, gr_srcptr a);
void  ac_nf_map_clear(AcNFMap* M);

/* A fresh copy of the field F (same generator, same modulus), and the copy of
 * an element of src into dst, a clone of src (or src itself). */
AcNF*  ac_nf_clone(const AcNF* F);
int    ac_nf_elem_transfer(gr_ptr out, AcNF* dst, gr_srcptr a, AcNF* src);

/* Heap elements. */
gr_ptr ac_nf_elem_new(AcNF* F);
void   ac_nf_elem_free(gr_ptr a, AcNF* F);

#endif /* USE_FLINT */
#endif /* AC_NF_H */
