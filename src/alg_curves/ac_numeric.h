/*
 * ac_numeric.h
 * ------------
 * Expr <-> FLINT ball conversions for the numerical half of the
 * algebraic-curves package (see ac_numeric.c for the precision convention).
 */
#ifndef AC_NUMERIC_H
#define AC_NUMERIC_H

#ifdef USE_FLINT

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include "ac_internal.h"

/* An Integer / Rational / Real / MPFR / Complex[...] Expr -> acb (1 on success).
 * *inexact_prec (if given) is lowered to the precision of an inexact input
 * (it starts at 0 = "all exact"). */
int   ac_expr_to_acb(acb_t z, const Expr* e, slong prec, slong* inexact_prec);
int   ac_expr_to_acb_mat(acb_mat_t M, const Expr* e, slong prec, slong* inexact_prec);
/* Midpoints as machine numbers (out_prec <= 53) or MPFR numbers. */
Expr* ac_acb_to_expr(const acb_t z, slong out_prec);
Expr* ac_acb_mat_to_expr(const acb_mat_t M, slong out_prec);
/* Zero every real or imaginary part below 2^-(out_prec - max(6, out_prec/4))
 * of the scale -- the largest component, at least 1 when unit_floor: in a
 * period matrix such a component is rounding noise of an exact 0 (a cycle the
 * differential integrates to 0 by symmetry); an Abel map lives on the scale of
 * its unit a-periods. */
void  ac_acb_mat_trim(acb_mat_t M, slong out_prec, int unit_floor);
/* WorkingPrecision -> p among opts, as the mantissa WIDTH in bits that carries p
 * digits (numeric_digits_to_bits: precision + guard, so a result returned at it
 * reports Precision p; p <= 15 and MachinePrecision give 53); deflt when absent,
 * -1 when invalid. */
slong ac_working_precision(Expr* const* opts, size_t n, slong deflt);

#endif /* USE_FLINT */
#endif /* AC_NUMERIC_H */
