#ifndef MATHILDA_SIMP_TRIG_MULTIANGLE_H
#define MATHILDA_SIMP_TRIG_MULTIANGLE_H

#include <stdbool.h>
#include "expr.h"

/*
 * simp_trig_multiangle.c -- the multiple-angle canonical form of a rational
 * function of trigonometric and hyperbolic functions (issue #274).
 *
 * Every argument of Sin/Cos/Tan/Cot/Sec/Csc, Sinh/.../Csch and E^(...) is
 * read as a Q-linear combination of atomic monomials, sum_j q_j m_j.  Per
 * (monomial, circular|hyperbolic) class the base angle is theta_j = g_j m_j,
 * g_j the rational gcd of every q_j the class carries, so each argument is an
 * INTEGER combination of base angles.  Each kernel is then an exact element
 * of
 *
 *     Z[s_j, c_j, I, Sqrt[k], g_1, ...] / < s^2 + c^2 - 1 (circular),
 *                                          c^2 - s^2 - 1 (hyperbolic),
 *                                          I^2 + 1,  Sqrt[k]^2 - k >
 *
 * (s_j = Sin|Sinh[theta_j], c_j = Cos|Cosh[theta_j]; g_i every other atom, an
 * independent generator) by the Chebyshev recurrences and angle addition, and
 * the expression a fraction N/D of such polynomials.  The relations have
 * pairwise coprime leading monomials c_j^2, I^2, Sqrt[k]^2, so they are a
 * Groebner basis and the reduced N is a canonical form: N == 0 proves the
 * input is identically 0 wherever it is defined.
 *
 * Soundness does not depend on the generators being independent: substituting
 * the true values is a ring homomorphism, so a zero computed here is a zero of
 * the input.  Independence only decides completeness (a relation among the
 * opaque atoms that the ring does not know reads as non-zero: a decline).
 *
 * Contract:
 *   - `input` is borrowed.
 *   - Returns Integer 0 when the input is proven identically 0.
 *   - With `want_form`, returns the canonical form (in multiple angles where
 *     that is smaller, trigrat_contract) when its default complexity is
 *     STRICTLY below the input's -- never for inputs with E^(...) kernels,
 *     whose form here would be spelled in Cosh/Sinh.
 *   - NULL otherwise: no trig/hyperbolic kernel, an inexact number, past a
 *     size bound, or a TimeConstrained deadline (recorded with
 *     tc_note_deadline).
 */
Expr* simp_trig_multiangle(const Expr* input, bool want_form);

#endif /* MATHILDA_SIMP_TRIG_MULTIANGLE_H */
