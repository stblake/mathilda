/* fit.h — linear least-squares regression (Fit) and DesignMatrix.
 *
 * Registers the `Fit` and `DesignMatrix` builtins.  See fit.c for the
 * full description of the supported call forms, data shapes, options
 * (WorkingPrecision, FitRegularization, NormFunction), and solvers.
 *
 * The second half of this header is the INTERNAL fitting core that Fit shares
 * with FindFit (src/find_fit.c): the option model and parser, the numeric data
 * reader (List / packed List / NDArray), the column-wise design-matrix builder,
 * the buffer solver that dispatches on norm and regularization, and the builder
 * of the general objective normf[residual] + reg(a) handed to FindMinimum.  It
 * is not a user-facing API.
 */
#ifndef MATHILDA_FIT_H
#define MATHILDA_FIT_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

void fit_init(void);

/* ================================================================== *
 *  Internal fitting core (shared with FindFit)                        *
 * ================================================================== */

typedef enum { FIT_WP_AUTO, FIT_WP_MACHINE, FIT_WP_MPFR, FIT_WP_INFINITY } FitWPMode;

/* One FitRegularization term.  The three QUADRATIC kinds are lambda ||G a||^2
 * for a fixed matrix G (identity, first differences, second differences), so a
 * 2-norm fit with only those terms is still a linear least-squares problem: the
 * rows sqrt(lambda) G are appended to the design matrix (fit_reg_stack). */
typedef enum {
    FIT_REG_TIKHONOV,        /* lambda ||a||^2                     (quadratic) */
    FIT_REG_VARIATION,       /* lambda ||Differences[a]||^2        (quadratic) */
    FIT_REG_CURVATURE,       /* lambda ||Differences[a, 2]||^2     (quadratic) */
    FIT_REG_LASSO,           /* lambda ||a||_1                                 */
    FIT_REG_TOTALVARIATION,  /* lambda ||Differences[a]||_1                    */
    FIT_REG_FUNCTION         /* rfun[a]                                        */
} FitRegKind;

typedef struct {
    FitRegKind kind;
    Expr*      param;        /* borrowed: lambda, or rfun for FIT_REG_FUNCTION */
} FitRegTerm;

#define FIT_MAX_REG 8

/* NormFunction classes.  L2 and L1 are recognised from Norm[#]/Norm[#, 1]
 * (and the bare symbol Norm); HUBER/DEADZONE/PENALTY are the documented
 * {"HuberPenalty", a}, {"DeadzoneLinearPenalty", a}, {"Penalty", pf} specs;
 * OTHER is any other function normf, minimised as normf[residual]. */
typedef enum {
    FIT_NORM_L2, FIT_NORM_L1, FIT_NORM_HUBER, FIT_NORM_DEADZONE,
    FIT_NORM_PENALTY, FIT_NORM_INF, FIT_NORM_OTHER
} FitNormKind;

typedef struct {
    FitWPMode   wp_mode;
    long        wp_bits;              /* when wp_mode == FIT_WP_MPFR            */
    size_t      nreg;
    FitRegTerm  reg[FIT_MAX_REG];
    FitNormKind norm_kind;
    Expr*       norm_fun;             /* borrowed: user normf (OTHER/L1/L2 given
                                         as a function), or pf for PENALTY       */
    Expr*       norm_alpha;           /* borrowed: alpha for HUBER / DEADZONE    */
} FitOpts;

/* Defaults: WorkingPrecision -> Automatic, no regularization, the 2-norm. */
void fit_opts_init(FitOpts* opts);

/* True iff `rule` is WorkingPrecision / FitRegularization / NormFunction -> v. */
bool fit_is_fit_option(const Expr* rule);

/* Apply one such rule to `opts`.  Emits head::wprec / head::reg / head::norm
 * and returns false on an invalid value.  Values are borrowed from `rule`. */
bool fit_apply_option(const char* head, Expr* rule, FitOpts* opts);

/* True iff there is at least one regularization term and every one of them is
 * quadratic (Tikhonov / Variation / Curvature) with a non-negative numeric
 * lambda -- i.e. the 2-norm problem stays a linear least-squares problem. */
bool fit_reg_quadratic_only(const FitOpts* opts);

/* The stacked rows sqrt(lambda_k) G_k of every quadratic term, row-major
 * (*nrows x n), malloc'd; NULL with *nrows = 0 when there are none (or n is
 * too small for a difference operator).  Requires fit_reg_quadratic_only. */
double* fit_reg_stack(const FitOpts* opts, size_t n, size_t* nrows);

/* normf[residual] + sum_k reg_k(a) as an unevaluated expression.  `residual`
 * is CONSUMED; `avec` (the coefficient / parameter vector expression) is
 * borrowed. */
Expr* fit_objective_expr(Expr* residual, Expr* avec, const FitOpts* opts);

/* normf[r] for the norm in `opts` (Norm[r] for the 2-norm).  Consumes `r`. */
Expr* fit_norm_apply_expr(Expr* r, const FitOpts* opts);

/* The sum of the regularization terms in `avec` (borrowed); NULL when there
 * are none.  Owned, unevaluated. */
Expr* fit_reg_total_expr(Expr* avec, const FitOpts* opts);

/* Numeric scalar -> double (Integer, Real, BigInt, MPFR, Rational, and exact
 * constants via N).  False for anything that is not a real number. */
bool fit_value_to_double(const Expr* e, double* out);

/* Largest MPFR precision (bits) occurring anywhere in `e`; 0 if none. */
long fit_data_mpfr_bits(const Expr* e);

/* The precision WorkingPrecision -> Automatic computes at for data `e`: the
 * LOWEST precision in it -- machine (0) when any entry is a machine number,
 * else the smallest MPFR precision (0 for exact data). */
long fit_data_working_bits(const Expr* e);

/* Read numeric data -- {v1, ...}, {{x, ..., v}, ...}, as a List, a packed List
 * or a rank-1/rank-2 real NDArray -- into column-major coordinates
 * (ncoord * npts, coordinate k of point r at [k * npts + r]) and a response
 * buffer.  Both malloc'd.  False (allocating nothing) when the data is not all
 * real-numeric or not one of those shapes. */
bool fit_read_numeric_data(const Expr* data, size_t* npts, size_t* ncoord,
                           double** coords, double** resp);

/* Row-major npts x nfun design matrix, each function evaluated ONCE with the
 * variables bound to packed coordinate columns (broadcasting a constant).  NULL
 * if a column does not reduce to npts real numbers. */
double* fit_design_buffer(Expr** funs, size_t nfun, const double* coords,
                          size_t npts, size_t ncoord, Expr** varsyms);

/* Solve for the coefficient vector on a design buffer A (npts x nfun,
 * row-major; may be modified) and response b, dispatching on norm and
 * regularization exactly as Fit does.  Returns a List of machine reals, or NULL
 * on a solver failure (with a who::tag message). */
Expr* fit_solve_design(double* A, const double* b, size_t npts, size_t nfun,
                       const FitOpts* opts, const char* who);

/* The whole Fit pipeline for the data form: the coefficient vector of the
 * least-squares (or general-norm / regularized) fit of sum_j c_j funs[j] to
 * `data` over `vars`, with `offset` (or NULL) subtracted from the response
 * first -- FindFit's affine part.  Machine fast path on packed buffers when the
 * data is numeric, else the exact / MPFR boxed path, as WorkingPrecision says.
 * *design_out / *resp_out (optional) receive the design matrix and the shifted
 * response that were solved.  NULL (with a who::tag message) on failure. */
Expr* fit_coefficients(const Expr* data, Expr** funs, size_t nfun, Expr* vars,
                       Expr* offset, const FitOpts* opts, const char* who,
                       Expr** design_out, Expr** resp_out);

/* Parse a property spec "p" or {"p1", ...} against names[]; idx[] receives
 * the indices (at most cap), *listed whether a List was given.  Emits
 * who::prop and returns false on an unknown name. */
bool fit_parse_props(const char* who, Expr* spec, const char* const* names, size_t nnames,
                     int* idx, size_t cap, size_t* nidx, bool* listed);

/* The coordinates / response of `data`, packed (or a visible NDArray when the
 * data is one); exact List entries are kept exact. */
Expr* fit_data_coordinates(const Expr* data);
Expr* fit_data_response(const Expr* data);

/* n machine reals presented like `like`: a visible NDArray for an NDArray,
 * packed when large enough, else a List. */
Expr* fit_vector_like(const Expr* like, const double* x, size_t n);

#endif /* MATHILDA_FIT_H */
