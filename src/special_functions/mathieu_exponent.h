/* Mathilda -- MathieuCharacteristicExponent[a, q], the characteristic (Floquet)
 * exponent of Mathieu's equation. See mathieu_exponent.c. */
#ifndef MATHILDA_MATHIEU_EXPONENT_H
#define MATHILDA_MATHIEU_EXPONENT_H

#include <stdbool.h>
#include "expr.h"

/* The machine helper behind every surface (the scalar REPL path, the NDArray /
 * packed map and Compile[]): nu(a, q) for complex (a, q) given as (re, im)
 * doubles, written to (*rr, *ri). For real a and q the imaginary part is 0.0
 * in a stability band. False (declines) on a non-finite input, |a| + 2|q|
 * beyond ~4 10^8, or a failed band count; the caller then falls back to the
 * arbitrary-precision kernel. */
bool sf_mathieu_exponent(double ar, double ai, double qr, double qi,
                         double* rr, double* ri);

/* cos(pi nu) = y1(pi) for the even solution y1 (y1(0) = 1, y1'(0) = 0), from
 * the half-period Taylor integration behind sf_mathieu_exponent: P1 - P2 with
 * P1 = cos^2(pi nu/2), P2 = sin^2(pi nu/2) each a product of solutions, so no
 * cancellation beyond the final difference. False when the integration
 * declines or the value leaves the double range. Used as the exponent
 * estimate of the Mathieu-function plan (sf_machine_mathieu.c). */
bool sf_mathieu_monodromy_cos(double ar, double ai, double qr, double qi,
                              double* cre, double* cim);

#ifdef USE_FLINT
#include <flint/acb.h>
/* The same exponent at working precision `prec` (bits): a ball whose radius is
 * the difference between two evaluations at prec and prec + guard, so the
 * precision ladder of flint_num_bridge.c sees the real accuracy. Indeterminate
 * when it cannot answer. */
void mathieu_exponent_acb(acb_t res, const acb_t a, const acb_t q, slong prec);
#endif

Expr* builtin_mathieucharacteristicexponent(Expr* res);
/* Register the head, its attributes and docstring. Called from core_init(). */
void mathieu_exponent_init(void);

#endif /* MATHILDA_MATHIEU_EXPONENT_H */
