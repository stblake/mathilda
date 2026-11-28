/*
 * nsum_blocks.h — summation of an integer-indexed series from its terms alone
 *
 * NSum's smooth-summand methods (Euler–Maclaurin, the tail integral) need the
 * summand off the integers.  A summand that exists only at the integers — or a
 * step function of the index such as t(Round[n]) — has no such extension, and
 * when it also converges logarithmically (1/n^2, 1/(n IntegerLength[n]^2)) the
 * partial-sum extrapolators that see only the terms (Wynn) return a confident
 * value that is wrong in the second digit.
 *
 * nsb_sum() sums Sum_{n >= n0} a(n) from integer samples, in three cases:
 *
 *   SMOOTH     the terms follow one smooth law: Levin's u-transform on the
 *              partial sums, with beta at the true index (it models c/n^p and
 *              alternating tails), error = disagreement of two lengths.
 *
 *   BLOCKED    the terms are smooth on blocks [b^(k-1)+c, b^k+c) and jump
 *              between them (anything that depends on a digit or bit length):
 *              the breakpoints are located in the head, the block structure is
 *              verified there, and the sum becomes a series over k of block
 *              sums.  Each block sum is computed by Euler–Maclaurin on the
 *              block, with the integral taken in log n by Gauss–Legendre over a
 *              local polynomial interpolant of the integer samples and the
 *              endpoint derivatives from finite differences — so a block of
 *              10^40 terms costs a few dozen samples.  The block-sum series is
 *              summed by the same routine, recursively (it may itself be
 *              blocked: 1/(n d(n) d(d(n))^2)).  Terms (-1)^n G(n) with G
 *              blocked are blocked too: each block is summed by Boole's
 *              formula (endpoint stencils only), so (-1)^n/IntegerLength[n]
 *              is -1, its even-length blocks cancelling exactly.
 *
 *   STAIRCASE  the caller knows the block structure exactly (NsbBreaks): the
 *              summand is f(n, s(n)) with s a nondecreasing integer staircase
 *              (Floor[Sqrt[n]], Floor[n^(1/3)], Floor[Log[n]], Floor[n/3])
 *              and f smooth in n, so the blocks are the level sets of s, with
 *              breakpoints start(k) = min{n : s(n) >= k} that the caller
 *              computes from s's inverse and corrects exactly.  The head is
 *              checked against those breakpoints (no jump or sign change off
 *              them, smooth between them) and the blocks are summed by the
 *              BLOCKED machinery.  Used when the terms show no geometric
 *              b^j + c structure.
 *
 *   ROUGH      anything else (1/Prime[n]^2, arithmetic functions): declined,
 *              so the caller keeps its own method.
 *
 * The error estimate is honest by construction: it is the Levin disagreement
 * plus every block's quadrature disagreement, and when a level cannot be
 * continued (index digits / time budget) the unsummed remainder is bounded
 * from the observed terms rather than dropped.
 */
#ifndef MATHILDA_NSUM_BLOCKS_H
#define MATHILDA_NSUM_BLOCKS_H

#include <stdbool.h>

#ifdef USE_MPFR
#include <gmp.h>
#include <mpfr.h>

/* The real summand at the integer index n, written to `out` at out's
 * precision.  False when it is not a real number there (the caller's routine
 * then declines). */
typedef bool (*NsbTermFn)(void* ud, const mpz_t n, mpfr_t out);

/* A staircase's breakpoints (STAIRCASE above), exact integers: start(k) is
 * the first index of block k (nondecreasing in k), index(n) the block that
 * contains n, start(index(n)) <= n < start(index(n) + 1).  False when it
 * cannot be computed (the level then declines).  `jitter`: start(k) is the
 * ceiling of an irrational inverse (Ceiling[E^k]), so the block sums carry a
 * rounding transient of relative size ~1/start(k) that the block series is
 * summed past (as the b^-k transient of a geometric structure). */
typedef bool (*NsbBreakFn)(void* ud, const mpz_t in, mpz_t out);
typedef struct {
    NsbBreakFn start;
    NsbBreakFn index;
    void*      ud;
    bool       jitter;
} NsbBreaks;

typedef struct {
    const NsbBreaks* breaks;  /* NULL: the block structure is read off the terms */
    long   target_bits;   /* accuracy wanted (53 for machine precision)      */
    long   work_bits;     /* arithmetic precision (> target_bits)            */
    double budget_s;      /* CPU-time budget for the whole sum (mth_cpu_seconds) */
} NsbParams;

/* Sum_{n >= n0} f(n).  True with *out and *err (an absolute error estimate,
 * possibly large) when the series is SMOOTH or BLOCKED; false (declined, `out`
 * untouched) when it is ROUGH, has a zero or non-real term in the head, or the
 * head itself could not be evaluated.  *levels (may be NULL) receives the
 * number of block levels used (0 for SMOOTH). */
bool nsb_sum(NsbTermFn f, void* ud, const mpz_t n0, const NsbParams* prm,
             mpfr_t out, double* err, int* levels);

#endif /* USE_MPFR */

#endif /* MATHILDA_NSUM_BLOCKS_H */
