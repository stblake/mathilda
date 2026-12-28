/* nroots_internal.h — shared internal API for the NRoots engines.
 *
 * Defines the working complex-coefficient polynomial type (NrPoly) and the
 * three root-finding engines.  Included only by nroots.c, nroots_aberth.c and
 * nroots_jt.c.  Guarded by USE_MPFR: every numeric path computes in MPFR
 * complex arithmetic (the `ncpx` toolkit from numeric_complex.h), so without
 * MPFR there are no engines and NRoots returns unevaluated.
 *
 * Coefficient layout matches ZUPoly / poly_eval_mpfr:  c[i] = coeff of x^i.
 */
#ifndef MATHILDA_NROOTS_INTERNAL_H
#define MATHILDA_NROOTS_INTERNAL_H

#ifdef USE_MPFR

#include <mpfr.h>
#include <stdint.h>
#include <stdbool.h>
#include "numeric_complex.h"   /* ncpx + ncpx_* */

/* Dense univariate polynomial with complex MPFR coefficients.
 * `c[i]` is the coefficient of x^i; `deg` is the highest index (deg >= 1).
 * `is_real` is true iff every coefficient's imaginary part is exactly zero
 * (lets engines pick real-arithmetic fast paths).  `prec` is the precision
 * (bits) every coefficient cell was initialised at — the working precision. */
typedef struct {
    int           deg;
    ncpx*         c;       /* length deg+1, each ncpx_init'd at `prec`        */
    int           is_real;
    mpfr_prec_t   prec;
} NrPoly;

/* Horner evaluation of p at z, with optional derivative.
 *   val : receives p(z)            (required, ncpx_init'd at >= wp)
 *   der : receives p'(z) or NULL   (optional)
 * `wp` is the scratch working precision for the inner products. */
void nr_poly_eval(const NrPoly* p, const ncpx* z, ncpx* val, ncpx* der,
                  mpfr_prec_t wp);

/* Newton polish of a single root estimate `z` against p, in place.  Runs up
 * to `max_iter` iterations at working precision `wp`; stops when the step is
 * negligible relative to |z|.  Safe on multiple roots (just stalls). */
void nr_newton_polish(const NrPoly* p, ncpx* z, mpfr_prec_t wp, int max_iter);

/* ---- Engines.  Each fills `roots[0..deg-1]` (caller pre-ncpx_init's every
 * cell at `wp`) with all roots counted with multiplicity, in arbitrary order.
 * Returns 0 on success, non-zero on failure (caller may escalate / warn). ---- */

/* Aberth–Ehrlich simultaneous iteration (default). */
int nr_aberth(const NrPoly* p, ncpx* roots, int max_iter, mpfr_prec_t wp);

/* Frobenius companion matrix eigenvalues (real QR; complex via 2n embedding).
 * Implemented in nroots.c. */
int nr_companion(const NrPoly* p, ncpx* roots, mpfr_prec_t wp);

/* Jenkins–Traub three-stage algorithm (RPOLY real / CPOLY complex). */
int nr_jenkinstraub(const NrPoly* p, ncpx* roots, int max_iter, mpfr_prec_t wp);

/* All roots of an EXACT integer or Gaussian-integer polynomial
 * sum (coef[k] + i coefi[k]) x^k  (coefi NULL: real; n >= 1, the constant
 * and leading coefficients non-zero), every root evaluated at its own adaptively
 * chosen precision so that it is accurate to `target_bits` bits however much
 * the monomial expansion cancels (nroots_adaptive.c).  `roots[0..n-1]` are
 * ncpx_init'd by the caller at `wp`.  *uncertified receives the number of
 * roots that hit the iteration / precision cap (their best values are still
 * written).  Returns 0, or -1 to decline (root radii outside the double
 * exponent range) — the caller then uses a fixed-precision engine. */
int nr_aberth_exact(const mpz_t* coef, const mpz_t* coefi, int n, long target_bits,
                    ncpx* roots, mpfr_prec_t wp, int* uncertified);

/* Counters of the adaptive engine since startup: {dense solves, sparse
 * solves, sparse roots certified by per-root Newton, sparse roots left to
 * Aberth, exponent-gcd reductions}; and the evaluation-path override
 * (0 = cost model, > 0 sparse, < 0 dense) for tests and benchmarks. */
void nr_adaptive_stats(int64_t out[5]);

/* TimeConstrained / MemoryConstrained polling for the engines.  nr_poll(w)
 * adds w units of work (about one double flop each) and, every ~2^18 units,
 * asks tc_deadline_passed(); once that has said yes it stays true (sticky)
 * until nr_poll_reset(), so every loop up the call chain exits promptly and
 * frees what it holds.  nr_poll_stopped() reads the flag without polling.
 * The builtin resets it, runs the engines inside abort_protect_push/pop, and
 * on a stop records the timeout (tc_note_deadline) and returns. */
bool nr_poll(double work);
bool nr_poll_stopped(void);
void nr_poll_reset(void);
void nr_adaptive_force_mode(int mode);

#endif /* USE_MPFR */

#endif /* MATHILDA_NROOTS_INTERNAL_H */
