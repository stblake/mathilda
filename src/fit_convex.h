/* fit_convex.h — convex fitting objectives with non-smooth terms, shared by
 * Fit and FindFit.
 *
 * An objective here is a sum of terms phi_q(a_q . c - beta_q) over the data
 * rows (a_q the design row, beta_q the response) and the regularization rows
 * (a_q a row of the operator G: identity, first or second differences,
 * beta_q = 0), each term one of
 *
 *     FC_SQ     lambda t^2                 (2-norm data, Tikhonov / Variation / Curvature)
 *     FC_ABS    lambda |t|                 (1-norm data, LASSO, TotalVariation)
 *     FC_HUBER  t^2 for |t| <= alpha, alpha (2|t| - alpha) beyond
 *     FC_DEAD   lambda Max[0, |t| - alpha] (DeadzoneLinearPenalty)
 *
 * -- every objective Fit's NormFunction x FitRegularization can form except a
 * max-norm, a user norm function and a user regularizer.  They are convex and
 * piecewise quadratic, and are solved by iteratively reweighted least squares
 * (weights phi'(t) / 2t, with the kink smoothed by eps -> 0 in continuation)
 * followed by an ACTIVE-SET polish: at a piecewise-quadratic optimum the terms
 * sitting on a kink are equalities and every other term contributes a fixed
 * gradient, so one small KKT solve gives the exact optimum -- an LP vertex for
 * the 1-norm / deadzone / LASSO / TV, the exact soft-threshold solution for the
 * 2-norm LASSO -- which is kept only if the objective does not rise.
 */
#ifndef MATHILDA_FIT_CONVEX_H
#define MATHILDA_FIT_CONVEX_H

#include <stdbool.h>
#include <stddef.h>
#include "fit.h"

typedef enum { FC_SQ, FC_ABS, FC_HUBER, FC_DEAD } FcKind;

typedef struct {
    FcKind  dkind;      /* the data term                                       */
    double  dalpha;     /* alpha of a Huber / deadzone data term               */
    double  dlam;       /* weight of a data term (1; 1/2 for the deadzone split) */
    size_t  k;          /* coefficients                                        */
    size_t  m;          /* regularization rows                                 */
    double* G;          /* m x k, row-major                                    */
    FcKind* rkind;      /* m                                                    */
    double* rlam;       /* m                                                    */
} FitConvex;

/* The objective of `opts` over k coefficients, if every term is one of the
 * four kinds with a non-negative numeric lambda / alpha (false otherwise:
 * a max-norm, a user normf / penalty, a user regularizer). */
bool fit_convex_init(FitConvex* cv, const FitOpts* opts, size_t k);
void fit_convex_free(FitConvex* cv);

/* True when some term is not smooth (ABS / DEAD), i.e. the problem needs IRLS
 * rather than ordinary least squares. */
bool fit_convex_nonsmooth(const FitConvex* cv);

/* The objective at coefficients c, given the data residuals r = A c - b (n). */
double fit_convex_value(const FitConvex* cv, const double* r, size_t n, const double* c);

/* IRLS weights at (r, c) with kink smoothing eps: w (n) for the data rows, wr
 * (m) for the regularization rows.  The weighted least-squares problem
 * min Σ w_i r_i^2 + Σ wr_q (G_q c)^2 has the objective's stationarity at its
 * fixed point. */
void fit_convex_weights(const FitConvex* cv, const double* r, size_t n, const double* c,
                        double eps, double* w, double* wr);

/* Kink smoothing schedule: the starting eps and the floor, from the scale of
 * the data residuals and of the coefficients. */
void fit_convex_eps_range(const FitConvex* cv, const double* r, size_t n, const double* c,
                          double* eps0, double* eps_min);

/* Solve the linear problem (A: n x k row-major, b: n) -- IRLS from the
 * least-squares solution, then the active-set polish.  c receives the
 * coefficients.  False on a singular system. */
bool fit_convex_linear(const double* A, const double* b, size_t n, size_t k,
                       const FitConvex* cv, double* c);

/* One active-set polish of coefficients c for a problem whose data residuals
 * and their gradients are given by rows A (n x k) and r = A c - b -- for a
 * nonlinear model, A is the Jacobian at c and the step is a Newton step.
 * Writes the polished point to c_out; false when the KKT system is singular. */
bool fit_convex_polish_step(const FitConvex* cv, const double* A, const double* r,
                            size_t n, const double* c, double* c_out);

/* From c (in/out), the exact finish alone on the linear problem (A, b): the
 * active-set polish in both forms and, for a piecewise-linear objective, the
 * local vertex search.  For a nonlinear model, A = J and b = J c - r is the
 * linearisation at c (one step of sequential linear programming); the caller
 * keeps the result only if the true objective decreases. */
void fit_convex_refine(const double* A, const double* b, size_t n, size_t k,
                       const FitConvex* cv, double* c);

#endif /* MATHILDA_FIT_CONVEX_H */
