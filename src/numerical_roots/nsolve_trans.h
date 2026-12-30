#ifndef MATHILDA_NSOLVE_TRANS_H
#define MATHILDA_NSOLVE_TRANS_H

/*
 * nsolve_trans.c -- non-real solutions of a square system of elementary
 * functions, for NSolve over the complexes (issue #318).
 *
 * The real solutions come from the certified branch-and-prune search
 * (nsolve_bnp.h), which is complete over the whole real space.  The complex
 * solution set of a transcendental system is in general infinite (x E^x == 1
 * has one root per branch of ProductLog), so no list of complex roots can be
 * complete; NSolve returns the real roots followed by a finite selection of
 * non-real ones, as the reference does.  This module finds that selection and
 * vouches for every member:
 *
 *   candidates  Newton (FindRoot) in C^n from the caller's extra candidates
 *               (Solve's principal-branch roots) and then from a deterministic
 *               sequence of complex starting points of growing modulus;
 *   certificate the system is realified -- x_j = a_j + I b_j, each residual
 *               split by ComplexExpand into Re and Im -- and the real
 *               Krawczyk search runs on a small box about the candidate: it
 *               proves (or refutes) that exactly one root lies there and
 *               returns it polished.  A realification the interval tape cannot
 *               read (Arg from Log or Sqrt of a complex argument) falls back to
 *               a residual test relative to the scale of the residual's terms;
 *   symmetry    for a system with real coefficients, the conjugate of a root
 *               is a root (F(conj z) = conj F(z)), so the starting points lie
 *               in the upper half plane of the first coordinate and every
 *               root found brings its conjugate.
 */

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

/*
 * Up to `want` distinct non-real solutions of residuals[i] == 0 (i < m) in
 * vars[0..n), m == n.  `extra` (borrowed, may be NULL) is a List of rule lists
 * tried first as Newton starting points.  Values are machine complex numbers,
 * or polished to `bits` when !want_machine.  Returns an owned List of rule
 * lists sorted by modulus (possibly empty), or NULL on a TimeConstrained /
 * MemoryConstrained stop.  Every argument is borrowed.
 */
Expr* nsolve_trans_complex(Expr* const* residuals, size_t m,
                           Expr* const* vars, size_t n,
                           const Expr* extra, long want, unsigned long seed,
                           bool want_machine, long bits);

#endif /* MATHILDA_NSOLVE_TRANS_H */
