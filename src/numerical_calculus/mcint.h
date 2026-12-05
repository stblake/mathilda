/*
 * mcint.h — Monte-Carlo and quasi-Monte-Carlo box cubature (machine precision)
 *
 * Estimates ∫_box f dV over an axis-aligned box from sample points:
 *
 *   - mc_integrate_machine: plain averaging over a point stream.
 *       pseudo-random ("MonteCarlo"): a deterministic SplitMix64 stream (fixed
 *       seed, so results are reproducible), error ~ V·σ/√N;
 *       quasi-random (Halton): a deterministic low-discrepancy stream.  Its
 *       "error" is the sample standard error, which does NOT describe a
 *       quasi-random sum -- the callers use the randomised rules below.
 *
 *   - mc_rqmc_machine: randomised quasi-Monte Carlo.  R independent random
 *       shifts of one low-discrepancy point set (a digital shift of the Sobol'
 *       sequence, or a Cranley-Patterson shift of a rank-1 Korobov lattice);
 *       every replica is an unbiased estimate, and their spread is an honest
 *       error estimate of the mean, which a single QMC sum lacks.  The point
 *       count per replica doubles until that estimate meets the tolerance.
 *
 *   - mc_adaptive_machine: globally adaptive Monte Carlo.  The box is
 *       bisected recursively: each region carries a Monte-Carlo (or
 *       randomised-QMC) estimate and its standard error, the region with the
 *       largest error is split along the axis whose halves have the smallest
 *       summed spread (the MISER criterion), until the total error meets the
 *       tolerance.  Variance concentrates the samples where the integrand
 *       varies, which is what distinguishes it from plain Monte Carlo.
 *
 * The integrand is supplied through a sample callback taking the d-vector of
 * coordinates.  A sample returning false counts as a failed point.
 */
#ifndef MATHILDA_MCINT_H
#define MATHILDA_MCINT_H

#include <complex.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef bool (*McSampleMachine)(void* ctx, const double* x, size_t d,
                                double _Complex* out);

/* Largest dimension of every rule here (the Sobol' direction table and the
 * samplers' stack arrays). */
#define MC_MAX_DIM 64

/* Plain (quasi-)Monte-Carlo average.  Returns true when the standard error
 * met the tolerance.  A stream whose samples all fail ends after max_points
 * attempts. */
bool mc_integrate_machine(McSampleMachine f, void* ctx,
                          const double* a, const double* b, size_t d,
                          bool quasi, double abstol, double reltol,
                          long max_points, double _Complex* result,
                          double* abserr);

typedef enum {
    MC_RQMC_SOBOL = 0,     /* digitally shifted Sobol' points (any integrand)  */
    MC_RQMC_LATTICE = 1    /* shifted rank-1 Korobov lattice (periodic ones)  */
} McRqmcKind;

typedef struct {
    double _Complex value;
    double          abserr;     /* MC_ERR_SIGMAS standard errors of the mean  */
    long            n_eval;     /* samples taken                             */
    bool            converged;  /* abserr <= max(abstol, reltol |value|)      */
    bool            nonnumeric; /* more than 1% of the samples failed        */
} McResult;

/* Number of standard errors reported as the error of a randomised rule: with
 * 16 replicas (15 degrees of freedom) three standard errors bracket the true
 * value with about 99% probability. */
#define MC_ERR_SIGMAS 3.0
/* Replicas of a randomised QMC rule: enough for the spread to be a usable
 * error estimate (fewer than 8 makes the t-quantile itself large). */
#define MC_RQMC_REPLICAS 16

/* Randomised QMC over the box [a, b] (see above).  nrep <= 0 takes
 * MC_RQMC_REPLICAS; seed selects the random shifts (fixed for reproducible
 * results); max_points bounds the total samples (<= 0: 2e6). */
McResult mc_rqmc_machine(McSampleMachine f, void* ctx,
                         const double* a, const double* b, size_t d,
                         McRqmcKind kind, int nrep, uint64_t seed,
                         double abstol, double reltol, long max_points);

/* Globally adaptive (MISER-style) Monte Carlo over [a, b]: quasi selects a
 * randomised-QMC rule per region (AdaptiveQuasiMonteCarlo) over a
 * pseudo-random one (AdaptiveMonteCarlo). */
McResult mc_adaptive_machine(McSampleMachine f, void* ctx,
                             const double* a, const double* b, size_t d,
                             bool quasi, uint64_t seed,
                             double abstol, double reltol, long max_points);

/* The first n points of the unscrambled d-dimensional Sobol' sequence
 * (Joe-Kuo direction numbers, the order of the usual generators), row-major
 * into out[n*d]; for tests.  False when d is out of range. */
bool mc_sobol_points(size_t d, long n, double* out);

#endif /* MATHILDA_MCINT_H */
