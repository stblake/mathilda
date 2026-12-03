/*
 * alg_curves.h
 * ------------
 * Public surface of the algebraic-curves package (src/alg_curves/): plane
 * algebraic curves as first-class AlgebraicCurve[...] objects -- singularities,
 * genus, Puiseux expansions, integral bases, differentials, divisors and
 * Riemann-Roch spaces, parametrizations and normal forms, monodromy, homology
 * and period matrices.  See ALG_CURVES_PLAN.md and
 * docs/spec/builtins/algebraic-curves.md.
 */
#ifndef ALG_CURVES_H
#define ALG_CURVES_H

#include <stddef.h>
#include "expr.h"

/* Register the package's builtins (called from core_init). */
void  alg_curves_init(void);

/* curve[args...]: the property query c["Prop", opts...] dispatched from the
 * evaluator's compound-head chain.  Borrows everything; returns an owned result
 * or NULL to leave the call unevaluated. */
Expr* ac_apply(const Expr* curve, Expr* const* args, size_t nargs);

/* D["Prop"] for a CurveDivisor object (borrows; owned result or NULL). */
Expr* ac_divisor_apply(const Expr* D, Expr* const* args, size_t nargs);

/* Drop every cached curve record (tests; atexit). */
void  ac_cache_clear(void);

#endif /* ALG_CURVES_H */
