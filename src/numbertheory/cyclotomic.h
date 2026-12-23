/* Mathilda -- Cyclotomic[n, x], the n-th cyclotomic polynomial. See
 * cyclotomic.c for the algorithms.
 *
 * The machine helpers below are shared by every machine surface: the scalar
 * builtin (a machine real or complex x), the packed / NDArray kernel
 * (NDKB_Cyclotomic in src/ndkernels.c) and Compile[] (which lowers through the
 * same kernel), so all of them agree bit for bit. */
#ifndef MATHILDA_CYCLOTOMIC_H
#define MATHILDA_CYCLOTOMIC_H

#include <stdbool.h>
#include <stdint.h>

#include "expr.h"

/* Phi_n(x) for an integer n >= 0 and a machine real x, by the product formula
 * Phi_n(x) = Prod_{d | rad(n)} (x^(d n/rad(n)) - 1)^mu(rad(n)/d) carried in
 * scaled doubles (no intermediate overflow). False -- decline, the caller's
 * exact / arbitrary-precision path answers -- for a non-finite x, a result
 * outside the normal double range, or an n the trial-division factoriser does
 * not reach (n > 10^12). */
bool cyclo_machine_r(int64_t n, double x, double* out);

/* The same for a machine complex x = xr + i xi. Also declines when a factor
 * vanishes (x a root of unity, where the formula is 0/0). */
bool cyclo_machine_c(int64_t n, double xr, double xi, double* rr, double* ri);

/* Phi_n(x) exactly, for int64 n >= 0 and x: false when the value does not fit
 * an int64 (or would be expensive to rule out). The int64-buffer arm of the
 * kernel. */
bool cyclo_exact_i64(int64_t n, int64_t x, int64_t* out);

Expr* builtin_cyclotomic(Expr* res);

/* Register Cyclotomic: builtin, attributes, docstring. Called from
 * numbertheory_init(). */
void cyclotomic_init(void);

#endif /* MATHILDA_CYCLOTOMIC_H */
