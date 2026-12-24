/* sig_iir.h — the recursive (IIR) filtering engine.
 *
 * A linear constant-coefficient difference equation
 *     a0 y[n] + a1 y[n-1] + ... + ap y[n-p] = b0 x[n] + ... + bq x[n-q]
 * run in transposed direct form II, with the arithmetic in exactly the order
 * scipy.signal.lfilter's C kernel uses, so a result matches scipy to the
 * last bit on the same inputs:
 *     y[n]  = z[0] + b0 x[n]
 *     z[i]  = (z[i+1] + x[n] b[i+1]) - y[n] a[i+1]     (i < m-1)
 *     z[m-1] = x[n] b[m] - y[n] a[m]
 * after dividing b and a by a0. Complex numbers are interleaved (re, im).
 */
#ifndef MATHILDA_SIG_IIR_H
#define MATHILDA_SIG_IIR_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct {
    int64_t m;      /* state length: max(len a, len b) - 1 */
    bool    cplx;   /* coefficients are complex (b, a interleaved) */
    double* b;      /* m+1 normalised numerator coefficients (zero padded) */
    double* a;      /* m+1 normalised denominator coefficients, a[0] == 1 */
} SigLFilter;

/* Normalise and pad the coefficient pair. `b`/`a` are real arrays of length
 * nb/na, or interleaved complex when `cplx`. Returns false when a[0] == 0,
 * either array is empty, or on allocation failure. */
bool sig_lfilter_init(SigLFilter* f, const double* b, int64_t nb,
                      const double* a, int64_t na, bool cplx);
void sig_lfilter_free(SigLFilter* f);

/* Filter n samples. `x` and `y` may alias. The data is complex when
 * `data_cplx` (interleaved), and complex either way when the filter is. `z`
 * is the state (m values; interleaved complex when the filter or the data is
 * complex), read as the initial state and left as the final state.
 * `stride` is the distance between consecutive samples, in VALUES (a complex
 * value counts one), so a strided line of a larger array runs in place. */
void sig_lfilter_run(const SigLFilter* f, const double* x, double* y, int64_t n,
                     ptrdiff_t stride, bool data_cplx, double* z);

/* sig_lfilter_run with separate input and output strides (either may be
 * negative: x = last sample, sx = -1 runs a line backwards in place, which is
 * the reversed pass of a zero-phase filter without the two reversal copies). */
void sig_lfilter_run2(const SigLFilter* f, const double* x, ptrdiff_t sx, double* y, ptrdiff_t sy,
                      int64_t n, bool data_cplx, double* z);

/* The initial state that makes the filter continue from past outputs
 * ypast = {y[-1], y[-2], ...} (ny of them) and past inputs
 * xpast = {x[-1], x[-2], ...} (nx), as scipy.signal.lfiltic. Values beyond
 * those given are zero. Complex (interleaved) when `cplx`; z has m values. */
void sig_lfiltic(const SigLFilter* f, const double* ypast, int64_t ny,
                 const double* xpast, int64_t nx, bool cplx, double* z);

/* The steady state of the filter's step response (scipy.signal.lfilter_zi):
 * the state that makes a constant input of 1 produce a constant output from
 * the first sample. Complex (interleaved) for a complex filter. False when
 * the filter has a pole at z = 1 (the system is singular). */
bool sig_lfilter_zi(const SigLFilter* f, double* z);

/* Solve the dense n x n complex system M x = r in place (M row-major,
 * interleaved; x overwrites r) by Gaussian elimination with partial pivoting.
 * Real systems pass imaginary parts of zero. False when singular. */
bool sig_solve_cplx(int64_t n, double* M, double* r);

/* Least squares min |M x - d| for a tall real m x k matrix (row-major),
 * by Householder QR; x (k values) overwrites the first k entries of d.
 * M and d are destroyed. False when M is rank deficient. */
bool sig_lstsq(int64_t m, int64_t k, double* M, double* d);

#endif /* MATHILDA_SIG_IIR_H */
