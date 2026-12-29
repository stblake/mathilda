/* gb_flint.h -- Buchberger's algorithm on FLINT arithmetic (gb_flint.c).
 *
 * gb_buchberger, gb_groebner_walk and gfp_buchberger try these first.  Both
 * return 1 with the reduced basis in *out / *out_n -- the form those engines
 * return: primitive over Z with a positive leading coefficient (over GF(p):
 * monic, coefficients 0..p-1), sorted ascending by leading monomial, {1} for
 * the unit ideal, empty for the zero ideal -- and 0 to decline: an order with
 * no FLINT ordering (an elimination block order, a weight matrix other than
 * DegreeLexicographic's), a denominator divisible by p, USE_FLINT=0, or
 * MATHILDA_GB_FLINT=off.  The inputs are read, never taken. */
#ifndef GB_FLINT_H
#define GB_FLINT_H

#include <stddef.h>
#include <stdint.h>
#include <gmp.h>
#include "groebner.h"

/* GroebnerBasis Method -> "F4": > 0 makes the Q routes skip the direct
 * fraction-free run and take the multi-modular ones (F4 at each prime).
 * A nesting counter; register it for TimeConstrained unwind. */
int* gb_flint_force_modular_counter(void);

/* GroebnerBasis Method -> {..., "Certify" -> False}: the multi-modular routes
 * over Q accept a lifted basis WITHOUT the exact certificate -- once the
 * candidate reproduces one more prime's image and every input reduces to 0 by
 * it over Q (the one check kept) -- instead of certificates (a), (c) and (c')
 * and the homogenised route.  The basis is then right with high probability,
 * not proven.  A failed input check means more primes; the third makes the
 * rest of the call certified.
 *
 * Scoped to ONE user-level call: gb_flint_unproven_enter records the
 * evaluator's builtin depth of the caller, and the routes honour the request
 * only at that depth -- a Groebner computation started from a nested
 * evaluation (Solve, Reduce, ... reached through evaluate()) runs certified,
 * as does every engine caller that does not bracket itself (they never set
 * it).  enter saves the previous state into *saved (on = 0 clears it: a
 * nested certified user call is certified throughout), leave restores it.
 * The state is an int registered with the TimeConstrained unwind
 * (gb_flint_unproven_counter), so a timeout that skips leave restores it. */
void gb_flint_unproven_enter(int on, int* saved);
void gb_flint_unproven_leave(int saved);
int* gb_flint_unproven_counter(void);
/* Tests: nonzero when the unproven acceptance is in force at the current
 * evaluator depth; the number of bases it has accepted so far in this
 * process; and a fault injection -- the next n input checks report failure
 * (the fallback to more primes and then the certified route).  Not reachable
 * from the language. */
int gb_flint_unproven_active(void);
long gb_flint_unproven_hits(void);
void gb_flint_unproven_inject_failures(int n);
/* Tests of F4's learn-and-replay trace in the lift over Q: the next n
 * replayed images are treated as failed predictions (recomputed from
 * scratch; two in a row make the lift learn again), and the counts of
 * replayed and missed images so far in this process. */
void gb_flint_trace_inject_failures(int n);
long gb_flint_trace_replays(void);
long gb_flint_trace_misses(void);

/* Over Q: F rational GBPolys sharing one order. */
int gb_flint_buchberger(GBPoly* const* F, size_t n, GBPoly*** out, size_t* out_n);

/* Over GF(p), p prime: F rational GBPolys, reduced mod p. */
/* 1 when the FLINT engine has the order (Lex, DegLex as its named weight
 * matrix, DRL): the GF(p) route under Modulus takes exactly these. */
int gb_flint_has_order(GBOrder order, const GBWeightMatrix* wmat, int n_vars);

int gb_flint_buchberger_mod(GBPoly* const* F, size_t n, uint64_t p,
                            GBPoly*** out, size_t* out_n);

/* A GF(p) basis in machine words, for GroebnerBasis's output (G5.1): the
 * terms of element i are start[i] .. start[i+1]-1, each an exponent row of
 * n_vars ints in exps and a coefficient 0 < c < p in coefs, in the engine's
 * term order.  Three allocations for the whole basis, against the GBPoly
 * path's two GMP limbs (an mpq_t) per term to build and to free again --
 * katsura-11 mod p has 1.48 M terms.  gb_word_basis_free frees it (NULL is a
 * no-op). */
typedef struct GBWordBasis {
    int       n_vars;
    size_t    n;          /* elements */
    size_t*   start;      /* n + 1 term offsets */
    int*      exps;       /* start[n] * n_vars */
    uint64_t* coefs;      /* start[n] */
} GBWordBasis;
void gb_word_basis_free(GBWordBasis* W);

/* gb_flint_buchberger_mod with the basis in words when the route that
 * answers can give it (the GF(p) engines on Lex, DegLex and DRL, and Lex by
 * FGLM): 1 with exactly one of *wout (words) and *out / *out_n (GBPolys, the
 * other routes) set, 0 to decline as gb_flint_buchberger_mod.  The same
 * basis, element order and term order either way. */
int gb_flint_buchberger_mod_words(GBPoly* const* F, size_t n, uint64_t p,
                                  GBPoly*** out, size_t* out_n, GBWordBasis** wout);

/* CoefficientDomain -> InexactNumbers: the reduced Lex basis of a
 * zero-dimensional ideal over Q, monic, with dyadic coefficients justified to
 * `bits` bits (DRL basis exactly, the Lex shape from modular FGLM, the
 * coefficients by MPFR linear algebra at two precisions that must agree).
 * Returns 1 with a fresh basis, 0 to decline (use the exact basis). */
int gb_flint_lex_inexact(GBPoly* const* F, size_t n, long bits,
                         GBPoly*** out, size_t* out_n);

/* The quotient ring Q[X]/<F> for NSolve's eigenvalue method (certified
 * reduced DRL basis).  1: zero-dimensional -- d standard monomials in *B_out
 * (d rows of n_vars ints, row 0 the monomial 1) and the reduced basis in
 * *G_out (nG_out GBPolys); d = 0 is the unit ideal.  2: positive-dimensional,
 * *dim_out the dimension.  0: decline.  The caller frees B (free) and G
 * (gb_basis_free). */
int gb_flint_quotient(GBPoly* const* F, size_t n, int** B_out, int* d_out,
                      GBPoly*** G_out, size_t* nG_out, int* dim_out);

/* Lex over Q: the modular shape-position route first (on = 1, the default)
 * or not (0) -- for A/B tests against the exact routes; the environment
 * variable MATHILDA_GB_SHAPE_OFF does the same.  Returns the number of bases
 * the route has produced so far in this process. */
long gb_flint_shape_route(int on);

/* DegreeReverseLexicographic / DegreeLexicographic over Q: the certified
 * multi-modular route first (on = 1, the default) or not (0); the environment
 * variable MATHILDA_GB_MODULAR_OFF does the same; on = 2 also skips the
 * budgeted direct attempt that answers small systems first.  Returns the
 * number of bases the route has produced so far. */
long gb_flint_modular_route(int on);

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/fmpz_mpoly.h>
#include <flint/nmod_mpoly.h>
/* Services for the Q(params) route (gb_ratfun.c).
 *
 * gb_flint_nmod_basis: the reduced basis over GF(p) of <F[0..n)> (read, never
 * taken) in M's ordering, by the engine the GF(p) routes use (the hybrid, F4,
 * F5 or Buchberger, as the Method switches say).  1 with *B (nb initialised in
 * M, monic, ascending; caller clears and flint_frees), 0 on the deadline
 * (*timed_out) or when no engine answers.
 *
 * gb_flint_count_standard: the number of standard monomials of the monomial
 * ideal generated by lms[k * nv + 0..nv), k < nl; 0 when it holds 1, -1 when
 * it is not zero-dimensional or the count exceeds maxd.
 *
 * gb_flint_homog_count: the certificate on the dimension of a quotient.  For
 * Fz (integer coefficients, read mod p) homogenised by a new last variable t:
 * when the t-free leading monomials of the DRL basis of <F^h> mod p hold a
 * pure power of every variable (no solutions at infinity mod p), the number of
 * standard monomials at t = 1 -- an upper bound on dim Q[X]/<F> for any
 * system whose image mod p Fz is (a Macaulay matrix's rank can only drop
 * under a ring map); else -1. */
int gb_flint_nmod_basis(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t M,
                        nmod_mpoly_struct** B, slong* nb, int* timed_out);
slong gb_flint_count_standard(const ulong* lms, slong nl, slong nv, slong maxd);
slong gb_flint_homog_count(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                           ulong p, slong maxd, int* timed_out);
#endif

#endif /* GB_FLINT_H */
