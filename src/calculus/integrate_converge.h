/*
 * integrate_converge.h -- the shared CONVERGENCE CERTIFICATE for the
 * closed-form definite-integration methods.
 *
 * A closed-form definite method (a Mellin transform, a Beta strip, an integral
 * representation, a trig-power symmetry, ...) evaluates a formula that is the
 * value of the integral only where the integral converges; outside that region
 * the same formula is an analytic continuation and returns a finite number for
 * a DIVERGENT integral.  This module proves convergence from the integrand's
 * local behaviour, once, for every such method:
 *
 *   - at each finite endpoint and each interior singularity c, the leading
 *     order f ~ C (x - c)^p Log^k (the order of a zero of an analytic factor,
 *     the exponent of a power, the leading power of a Bessel function, ...):
 *     integrable iff Re p > -1 (p = -1 needs k < -1);
 *   - at Infinity, f ~ x^P Log^K times a sum of exponentials C_j E^(H_j(x))
 *     (trig, hyperbolic, exponential and the Hankel asymptotics of Bessel
 *     functions, rewritten by TrigToExp): a term whose leading real part decays
 *     converges, one that grows diverges, and a purely oscillating term of
 *     phase degree d converges iff Re P < d - 1 (Dirichlet / van der Corput);
 *     the non-oscillating (constant-phase) term needs Re P < -1.  This is the
 *     conditional convergence of Sin[x]/x and E^(I x^2), and the divergence of
 *     Sin[x]^2/x (a mean-value term survives).
 *
 * Every exponent may be symbolic: an undecided comparison becomes a condition
 * (Re[nu] > -1, Re[a] > 0, ...), reduced under the assumptions.  Bounds that
 * are not exact (a lower bound for an order of a zero, an upper bound for a
 * growth rate) can prove convergence but never divergence, so a DIVERGES
 * verdict is a proof.
 */
#ifndef MATHILDA_INTEGRATE_CONVERGE_H
#define MATHILDA_INTEGRATE_CONVERGE_H

#include "expr.h"
#include <stdbool.h>

typedef enum {
    ICONV_DIVERGES    = -1,  /* proved divergent (under the assumptions)       */
    ICONV_UNKNOWN     =  0,  /* the certificate could not analyse the integrand */
    ICONV_PROVED      =  1,  /* proved convergent                               */
    ICONV_CONDITIONAL =  2   /* convergent iff/when *cond holds (undecided)     */
} IConvVerdict;

/* Certify Integrate[f, {x, a, b}] (a < b, either end may be +-Infinity) under
 * `assumptions` (may be NULL).  All inputs are borrowed.  For
 * ICONV_CONDITIONAL, *cond (when cond is non-NULL) receives the owned
 * condition, already reduced under the assumptions; otherwise *cond is NULL. */
IConvVerdict integrate_conv_certify(Expr* f, Expr* x, Expr* a, Expr* b,
                                    Expr* assumptions, Expr** cond);

/* As integrate_conv_certify, with `side` (may be NULL): conditions known to
 * hold for the integrand's own representation (e.g. Re[a] > 0 for a factor
 * (a + x^2)^-r), used only to locate its singular points -- never to decide
 * a growth rate or a local exponent, so they cannot hide a convergence
 * condition on another parameter. */
IConvVerdict integrate_conv_certify_side(Expr* f, Expr* x, Expr* a, Expr* b,
                                         Expr* assumptions, Expr* side, Expr** cond);

/* The certificate's verdict at ONE finite point c of the integrand: the
 * local order (exact or a bound) and, where there is none, the limit
 * fallback.  side > 0 approaches c from above (a lower endpoint), side < 0
 * from below (an upper endpoint), 0 from both sides (an interior point).
 * ICONV_DIVERGES is a proof that f is not integrable at c.  For the
 * Newton-Leibniz breakpoint logic, which places the points itself. */
IConvVerdict integrate_conv_point(Expr* f, Expr* x, Expr* c, int side,
                                  Expr* assumptions, Expr** cond);

/* Apply a certificate to a method's candidate `value` (consumed): PROVED ->
 * value; CONDITIONAL -> ConditionalExpression[value, cond]; DIVERGES -> NULL
 * after integrate_conv_report_divergence; UNKNOWN -> NULL. */
Expr* integrate_conv_gate(Expr* value, Expr* f, Expr* x, Expr* a, Expr* b,
                          Expr* assumptions);

/* The certificate as a method's precondition: like integrate_conv_certify,
 * but a DIVERGES verdict is also recorded (integrate_conv_report_divergence),
 * so the cascade stops.  A method proceeds on PROVED / CONDITIONAL and wraps
 * its value with integrate_conv_wrap (which consumes both arguments; a NULL
 * cond leaves the value bare). */
IConvVerdict integrate_conv_require(Expr* f, Expr* x, Expr* a, Expr* b,
                                    Expr* assumptions, Expr** cond);
Expr* integrate_conv_wrap(Expr* value, Expr* cond);

/* The divergence protocol between a method and the definite cascade.  A method
 * that has PROVED Integrate[f, {x, a, b}] divergent records it here and
 * declines; the cascade, right after the stage, takes the record for the
 * integrand it is working on, emits Integrate::idiv, and stops (no later
 * method is run on a divergent integral).  The record is keyed by the problem,
 * so a nested Integrate inside a method can never leak its verdict to the
 * outer integral. */
void integrate_conv_report_divergence(Expr* f, Expr* x, Expr* a, Expr* b,
                                      Expr* assumptions);
bool integrate_conv_take_divergence(Expr* f, Expr* x, Expr* a, Expr* b,
                                    Expr* assumptions);
/* As take, without consuming the record: for a method whose own pre-pass has
 * just proved divergence and that must not go on to a later sub-method. */
bool integrate_conv_divergence_recorded(Expr* f, Expr* x, Expr* a, Expr* b,
                                        Expr* assumptions);

void integrate_converge_init(void);

#endif /* MATHILDA_INTEGRATE_CONVERGE_H */
