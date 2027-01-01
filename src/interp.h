/*
 * interp.h
 *
 * InterpolatingFunction: an approximate-function object whose values are
 * found by piecewise-polynomial interpolation of tabulated data.
 *
 *   InterpolatingFunction[domain, table]
 *
 *     domain = {{xmin, xmax}}            -- the interval the data span.
 *     table  = {{x1, y1}, ..., {xn, yn}} -- data points, xi strictly increasing.
 *
 * The object itself is a normal form (like Function[...]) and persists
 * unevaluated. Applying it, InterpolatingFunction[...][x], evaluates the
 * approximate function at x via interp_apply().
 */
#ifndef INTERP_H
#define INTERP_H

#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#include "expr.h"

/* Largest number of supplied derivatives per node ({x, y, y', ..., y^(K)})
 * the Hermite kernels accept: the two-point basis of degree 2K+1 is solved in
 * fixed (K+1) x (K+1) systems of size 16.  A table with more is left
 * unevaluated rather than overrunning them. */
#define INTERP_MAX_SUPPLIED 15

/* Interpolation also answers property queries: ifun["Domain"],
 * ifun["Coordinates"], ifun["Grid"], ifun["ValuesOnGrid"],
 * ifun["InterpolationOrder"] and ifun["Properties"] (via interp_apply). */

/*
 * interp_window_start --- first node of the w-point stencil of the default
 *   (Newton) method on segment [x_i, x_{i+1}] of an n-node grid whose
 *   abscissa j is node(g, j): grown from the segment toward the nearer outer
 *   neighbour, ties balanced.  `per`: the grid is periodic with period P (the
 *   last node repeats the first) and the start may be negative.  Shared by the
 *   machine (interp.c) and MPFR (interp_mpfr.c) evaluators so both choose the
 *   same stencil.  See interp.c.
 */
int64_t interp_window_start(double (*node)(const void* g, size_t j), const void* g,
                            size_t n, bool per, double P, size_t i, size_t w);

/* Register InterpolatingFunction in the symbol table (attributes only). */
void interp_init(void);

/*
 * interp_apply:
 *   `ifun` is the InterpolatingFunction[...] object (an EXPR_FUNCTION whose
 *   head symbol is InterpolatingFunction). `call_args`/`argc` are the
 *   arguments it is being applied to, e.g. the `x` in ifun[x].
 *
 *   Returns a freshly-allocated Expr* holding the interpolated value, or
 *   NULL if the application cannot be evaluated (non-numeric argument,
 *   malformed object, wrong arity) — in which case the caller leaves the
 *   expression unevaluated. The caller retains ownership of every input.
 */
Expr* interp_apply(Expr* ifun, Expr** call_args, size_t argc);

/*
 * interp_make_derivative:
 *   Reduce Derivative[d1, ..., dm][InterpolatingFunction[...]] to a fresh
 *   InterpolatingFunction object carrying the accumulated derivative orders
 *   (additive with any orders the object already holds). `deriv_head` is the
 *   Derivative[d1, ..., dm] head; `ifun` is the InterpolatingFunction object.
 *   Returns a newly-allocated object, or NULL when the order count does not
 *   match the object's dimensionality. Both inputs are borrowed.
 */
Expr* interp_make_derivative(Expr* deriv_head, Expr* ifun);

/*
 * interp_from_packed --- the InterpolatingFunction that
 *   Interpolation[{{{c1, ..., cm}, v}, ...}] builds from machine-real data,
 *   straight from a row-major npts x (m + 1) buffer of rows (c1, ..., cm, v)
 *   (ownership of `buf` passes to the result; freed on failure). For a
 *   producer that already holds the samples as doubles (a method-of-lines
 *   solution: steps x grid nodes), skipping the ~4 boxed nodes per sample the
 *   List form costs. NULL when npts < 2 or m is 0 or above 64.
 */
Expr* interp_from_packed(double* buf, size_t npts, size_t m);

/*
 * InterpNative --- a 1-D, scalar-valued, machine-precision InterpolatingFunction
 *   prepared for evaluation from C with no Expr per point: the handle a
 *   compiled program (Compile[], auto-compiled Table / NIntegrate / FindRoot /
 *   Plot bodies) holds for an applied object.  It evaluates through the same
 *   helper as ifun[x] at the REPL and the vectorised ifun[array], so all three
 *   agree bit for bit.
 *
 * interp_native_new: NULL unless `ifun` (borrowed) is an InterpolatingFunction
 *   in that form (1-D; scalar real values; machine data; not periodic with the
 *   default method; no jump); `der_extra` adds to the object's own derivative
 *   order (Derivative[n][ifun]).  The handle owns a reference to the object.
 * interp_native_eval: the value at x, emitting InterpolatingFunction::dmval
 *   outside the domain exactly as the interpreter does.
 * interp_native_eval_n: n points at once (one dmval at most, as ifun[array]).
 */
/*
 * interp_map_1d --- Map[ifun, list] for a packed (or NDArray) rank-1 float64
 *   list and an object in the fast form: one pass of the machine helper over
 *   the buffer instead of one evaluator round trip per element, the same
 *   values bit for bit, one dmval per out-of-domain element as the per-element
 *   calls give.  The result is presented like `list`.  NULL: not this case.
 */
Expr* interp_map_1d(const Expr* ifun, const Expr* list);

/* Emit InterpolatingFunction::dmval for the out-of-domain input x, and count
 * it.  interp_dmval_count is the running count, printed or silenced: a caller
 * that compares it around an evaluation learns whether the value is an
 * extrapolation (Plot). */
void interp_note_dmval(double x);
unsigned long interp_dmval_count(void);

typedef struct InterpNative InterpNative;
InterpNative* interp_native_new(const Expr* ifun, int der_extra);
/* Whether interp_native_new would succeed -- through the evaluation cache, so
 * cheap to ask repeatedly.  `exact_int_arg`: the call's argument is an exact
 * Integer (accepted only on machine data, where the interpreter's answer is a
 * Real too). */
bool interp_native_supported(const Expr* ifun, bool exact_int_arg);
double interp_native_eval(InterpNative* h, double x);
void   interp_native_eval_n(InterpNative* h, const double* x, double* out, size_t n);
void   interp_native_free(InterpNative* h);

#endif /* INTERP_H */
