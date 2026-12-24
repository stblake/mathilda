/* sig_poly.h — machine polynomials for filter design and analysis.
 *
 * Coefficients are in DESCENDING powers, the convention of every filter
 * routine in scipy.signal and MATLAB (b[0] z^m + b[1] z^(m-1) + ... + b[m]);
 * complex numbers are interleaved (re, im) doubles. Nothing here knows about
 * Expr: these are the kernels behind TransferFunctionModel conversions,
 * pole/zero extraction and every IIR design.
 */
#ifndef MATHILDA_SIG_POLY_H
#define MATHILDA_SIG_POLY_H

#include <stdbool.h>
#include <stdint.h>

/* Roots of the real polynomial c[0..deg] (descending). Leading zero
 * coefficients lower the degree; trailing zeros give exact roots at 0. Writes
 * the roots to `roots` (interleaved, capacity 2*deg) and returns their count,
 * or -1 on failure (all-zero polynomial, allocation, non-convergence). The
 * roots of a real polynomial are returned conjugate-closed: each complex root
 * is followed by its exact conjugate. */
int64_t sig_poly_roots(const double* c, int64_t deg, double* roots);

/* As sig_poly_roots for complex coefficients (interleaved, length 2*(deg+1)). */
int64_t sig_poly_roots_c(const double* c, int64_t deg, double* roots);

/* Monic polynomial with the given n roots, complex coefficients out
 * (interleaved, length 2*(n+1)). */
void sig_poly_from_roots_c(const double* roots, int64_t n, double* coef);

/* Monic polynomial with the given n roots as REAL coefficients (length n+1),
 * when the roots are closed under conjugation (to a relative tolerance); the
 * imaginary parts of the expanded product are then roundoff and are dropped,
 * as scipy's `poly` does. Returns false when the roots are not
 * conjugate-closed. */
bool sig_poly_from_roots(const double* roots, int64_t n, double* coef);

/* Value of the real polynomial c[0..deg] (descending) at z = zr + i zi. */
void sig_poly_eval(const double* c, int64_t deg, double zr, double zi, double* re, double* im);

/* Value of the complex polynomial c[0..deg] at z. */
void sig_poly_eval_c(const double* c, int64_t deg, double zr, double zi, double* re, double* im);

/* Product of two real polynomials: out has length na + nb - 1 (na, nb are
 * coefficient COUNTS). */
void sig_poly_mul(const double* a, int64_t na, const double* b, int64_t nb, double* out);

/* Complex product (interleaved), out length na + nb - 1 complex values. */
void sig_poly_mul_c(const double* a, int64_t na, const double* b, int64_t nb, double* out);

#endif /* MATHILDA_SIG_POLY_H */
