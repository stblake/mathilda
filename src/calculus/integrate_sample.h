/*
 * integrate_sample.h -- sample points of an assumption region, for the
 * numeric cross-check of a definite-integration method.
 *
 * A closed form with free parameters (Log[a + 1], -c Catalan) can only be
 * compared with NIntegrate after the parameters are given numbers, and those
 * numbers must lie in the region the method's proof used: a sample outside
 * the Assumptions either fails the check (the formula does not hold there) or
 * makes it vacuous.  The methods used to try a fixed list of primes, so
 * `-1 < a < 1` or `a > 30` left no usable sample and a correct answer was
 * declined.  This helper draws the sample from the region instead:
 *
 *   1. a fixed table of generic, distinct, non-integer rationals at several
 *      scales and both signs (3/7, 17/7, -3/7, 61/3, ...), keeping each tuple
 *      for which the Assumptions evaluate to True -- generic, so a degenerate
 *      point (a = 0, where (x^a - 1)/Log[x] vanishes and any formula with
 *      F(0) = 0 "agrees") is never the first choice;
 *   2. when no tuple is admissible (a > 30, a Element Integers && a < -5, a
 *      coupled 0 < a < b < 1 the table happens to miss), FindInstance on the
 *      Assumptions, run as a silent internal probe.
 */

#ifndef MATHILDA_INTEGRATE_SAMPLE_H
#define MATHILDA_INTEGRATE_SAMPLE_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

/* Collect the free parameters of `e`: symbols in argument position other than
 * `x` and the named numeric constants (Pi, E, Catalan, I, ...).  Distinct,
 * borrowed pointers into `e`, at most `cap`; returns the number found, which
 * exceeds `cap` when there are more (the caller then declines). */
size_t integrate_sample_collect_params(const Expr* e, const Expr* x,
                                       const Expr** out, size_t cap);

/* The `index`-th (0-based) admissible sample point of `assumptions` (NULL:
 * the whole parameter space) for the n parameter symbols `params`, as a fresh
 * List of Rule[p_i, v_i] with exact numeric v_i.  NULL when there is no such
 * point (none of the table is admissible and FindInstance finds fewer than
 * index + 1).  n == 0 returns {} for index 0 and NULL otherwise.  Borrowed
 * arguments. */
Expr* integrate_sample_region_point(const Expr* assumptions,
                                    const Expr* const* params, size_t n,
                                    int index);

/* The numeric cross-check of a definite-integration method's closed form
 * `val` for Integrate[f, {x, a, b}] under `assumptions` (may be NULL): at up
 * to two admissible sample points of the integrand's parameters, N[val] is
 * compared with NIntegrate[f] to relative tolerance `rtol`.  True iff at
 * least one point agrees and none disagrees; a point where either side is
 * not a finite real is skipped.  A parameter of `val` that `f` lacks fails
 * the check.  The quadrature runs as a silent internal probe (Quiet, the
 * arithmetic mute, and invisible to Check[]).  Borrowed arguments. */
bool integrate_sample_numeric_agrees(const Expr* f, const Expr* x, const Expr* a,
                                     const Expr* b, const Expr* val,
                                     const Expr* assumptions, double rtol);

#endif /* MATHILDA_INTEGRATE_SAMPLE_H */
