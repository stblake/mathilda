/*
 * Mathilda — generic validity of an expression at sample points.
 *
 * zero_test_decide answers "is e identically zero?".  A caller holding a
 * candidate built by a branch-blind step (squaring a radical, inverting a
 * relation) needs a finer answer: on how much of parameter space does the
 * residual vanish?  It may vanish everywhere (a genuine solution), nowhere
 * (a spurious branch), or on a region only (x -> a^2 for Sqrt[x] == a holds for
 * Re a > 0).  This module decides that at a fixed set of pseudo-random exact
 * sample points, each point decided by zero_test_decide on the closed form:
 *
 *   ZT_GEN_ALL       -- zero at every decided point;
 *   ZT_GEN_NONE      -- zero at none;
 *   ZT_GEN_SOME      -- zero at some, non-zero at others;
 *   ZT_GEN_UNDECIDED -- fewer than ZT_GEN_MIN_DECIDED points decided.
 *
 * The atoms sampled are the free symbols of the expressions registered with
 * zt_gen_collect (not the named numeric constants, not symbols with an
 * OwnValue) and calls of undefined heads taken whole (C[1]).  Points are
 * complex (Gaussian rationals) or, for a real-only question, real rationals.
 * The points are shared by every expression classified with one sampler, so a
 * caller can compare two candidates point by point.
 *
 * Sampling runs under the arithmetic-warning mute: a point on a pole is
 * sampling noise, never a user-facing message nor a Check[] failure.
 */
#ifndef MATHILDA_ZERO_TEST_GENERIC_H
#define MATHILDA_ZERO_TEST_GENERIC_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

#define ZT_GEN_POINTS       12   /* the points zt_gen_classify reads             */
#define ZT_GEN_CONFIRM      48   /* further points zt_gen_none_confirmed reads   */
#define ZT_GEN_MIN_DECIDED  4

typedef enum { ZT_GEN_ALL, ZT_GEN_NONE, ZT_GEN_SOME, ZT_GEN_UNDECIDED } ZtGenClass;

typedef struct {
    Expr** atoms;                  /* sampled atoms (owned copies)            */
    size_t n_atoms, cap;
    Expr** pts[ZT_GEN_POINTS + ZT_GEN_CONFIRM]; /* pts[k][i]: atoms[i] at point k */
    size_t n_pts;                  /* 0 until zt_gen_build                    */
} ZtGenSampler;

void zt_gen_init(ZtGenSampler* g);
/* Register the atoms of `e`, skipping the symbol `exclude` (may be NULL).
 * Call before zt_gen_build. */
void zt_gen_collect(ZtGenSampler* g, const Expr* e, const Expr* exclude);
/* Draw the points (deterministic: the same atoms always get the same points). */
void zt_gen_build(ZtGenSampler* g, bool real_only);
void zt_gen_free(ZtGenSampler* g);

/* 1 = e is zero at point k, 0 = non-zero, -1 = undecided (a pole, an
 * indeterminate form, or the zero test could not tell).  `e` borrowed. */
int zt_gen_zero_at(const ZtGenSampler* g, size_t k, const Expr* e);
/* Classify `e` over all points; valid (may be NULL, else ZT_GEN_POINTS ints)
 * receives the per-point verdicts.  `e` borrowed. */
ZtGenClass zt_gen_classify(const ZtGenSampler* g, const Expr* e, int* valid);

/* A NONE verdict from ZT_GEN_POINTS points is evidence, not proof: a candidate
 * may be valid on a thin region they all miss (x -> (30 + a + Sqrt[D])/18 for
 * Sqrt[a x + c] + 3 x == 5 holds only for Re a well below 0).  Before a caller
 * DISCARDS a candidate it asks this: true when `e` is non-zero at each of
 * ZT_GEN_CONFIRM further points, drawn from a wider range of magnitudes (1/97 to
 * 97), half of them within a few percent of the real axis, at least half of them
 * decided.  A region of 15% of the draws escapes all of them with probability
 * below 1e-3. */
bool zt_gen_none_confirmed(const ZtGenSampler* g, const Expr* e);

/* Convenience: is `e` zero at generic COMPLEX values of all its atoms?
 * TRUE = ZT_GEN_ALL, FALSE = ZT_GEN_NONE or ZT_GEN_SOME, UNKNOWN otherwise
 * (also UNKNOWN when `e` has no atom).  For a residual whose principal-branch
 * cuts lie on the real line (Sqrt[1 - u^2] for real |u| > 1), where real
 * sampling, as zero_test_decide does, reads the cut as a failure. */
#include "zero_test.h"
ZeroTestResult zero_test_decide_complex_generic(const Expr* e);

#endif /* MATHILDA_ZERO_TEST_GENERIC_H */
