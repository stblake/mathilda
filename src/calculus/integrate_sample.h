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

/* True if `e` carries an arbitrary (undefined) function of `x`: an
 * x-dependent call whose head symbol has no builtin and no DownValues (the
 * f in f[x] - f[1 - x], a Green's-function forcing f[s]), or an inert
 * Derivative.  An x-free subtree is a constant of the integration and never
 * counts.  No quadrature can evaluate such an integrand, and no closed-form
 * method can close it.  Borrowed arguments. */
bool integrate_has_undefined_function(const Expr* e, const Expr* x);

/* The numeric probe shared by the definite-integration methods'
 * cross-checks: NIntegrate[f, {x, a, b}] as a silent internal probe, read as
 * a complex double (*re, *im).  True only when the quadrature returned a
 * finite number.
 *
 * The probe is invisible: it runs under the message suppression, the
 * arithmetic-warning mute and a restored fired count, so neither a print nor
 * an enclosing Check[] sees it.  Its result is read WITHOUT evaluation: a
 * quadrature that failed returns NIntegrate[...] unevaluated, and reading that
 * through N[] after the mute is lifted runs the quadrature again, unmuted --
 * which is how a pinned method that declined used to print NIntegrate::inumr.
 * An integrand with an undefined function of x (above) is not probed at all.
 * Borrowed arguments. */
bool integrate_nintegrate_probe(const Expr* f, const Expr* x, const Expr* a,
                                const Expr* b, double* re, double* im);

/* As integrate_nintegrate_probe, but false also when the quadrature emitted
 * any message (NIntegrate::ncvb / slwcon / eincr ...): its estimate of a
 * divergent or unresolved integral is then a number that proves nothing.  For
 * a cross-check that DECLINES on disagreement, where a spurious estimate would
 * reject a correct answer. */
bool integrate_nintegrate_probe_clean(const Expr* f, const Expr* x, const Expr* a,
                                      const Expr* b, double* re, double* im);

/* As integrate_nintegrate_probe, over {x, a, mids[0], ..., mids[nmid-1], b}:
 * the quadrature is split at the interior points mids (ascending, strictly
 * inside (a, b)), the branch points and integrable singularities of f.  An
 * integrand complex on one side of a branch point and real on the other
 * (Sqrt[1 + 1/x] on [-1, 1]) is resolved only to about 1% unsplit, which a
 * 1e-3 cross-check refuses.  nmid = 0 is integrate_nintegrate_probe. */
bool integrate_nintegrate_probe_split(const Expr* f, const Expr* x, const Expr* a,
                                      const Expr* b, Expr* const* mids, size_t nmid,
                                      double* re, double* im);

/* True if f vanishes identically on part of its domain: at some sample point,
 * real or complex, f is zero there and at two neighbours.  f is piecewise
 * analytic, so zeros that close together are not isolated ones: the integrand
 * is a branch difference such as (Log[x^2] - 2 Log[x]) E^x^2, zero for x > 0
 * and not elsewhere.  A free parameter takes generic values of both signs.  A
 * point where f has no numeric value is skipped.  Numerical evidence, used
 * only to WITHDRAW a non-elementarity certificate.  Borrowed arguments; a
 * silent probe, invisible to Check[]. */
bool integrate_vanishes_on_region(const Expr* f, const Expr* x);

#endif /* MATHILDA_INTEGRATE_SAMPLE_H */
