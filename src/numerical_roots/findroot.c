/*
 * findroot.c
 *
 * FindRoot[f, {x, x0}] — Mathematica-compatible iterative numerical root
 * finding. Has `HoldAll, Protected` attributes; uses Block-style local
 * binding of the search variables so the user's global symbol table is
 * not perturbed during iteration.
 *
 * Supported forms
 * ---------------
 *   FindRoot[f,        {x, x0}]               Newton from a single start
 *   FindRoot[lhs==rhs, {x, x0}]               equation form (lhs - rhs)
 *   FindRoot[f,        {x, x0, x1}]           secant from two starts
 *   FindRoot[f,        {x, xstart, xmin, xmax}]  Brent bracket
 *   FindRoot[{f1,...}, {{x, x0}, {y, y0}, ...}] system Newton
 *   FindRoot[F[x, y] == {a, b}, {{x, x0}, {y, y0}}] vector equation (F may be
 *                                             an opaque vector-valued function)
 *
 * Options (Rule[…] in the trailing positions, in any order):
 *   Method            -> Automatic | "Newton" | "Secant" | "Brent"
 *   WorkingPrecision  -> MachinePrecision | digit count
 *   MaxIterations     -> integer (default 100)
 *   AccuracyGoal      -> Automatic | Infinity | digit count
 *   PrecisionGoal     -> Automatic | Infinity | digit count
 *   DampingFactor     -> positive number (default 1)
 *   Jacobian          -> user-supplied derivative / Jacobian matrix
 *   StepMonitor       -> :> expression  (held; evaluated each step)
 *   EvaluationMonitor -> :> expression  (held; evaluated each f-eval)
 *
 * Output: { var -> value } or { var -> v1, ... } for a system. Returns
 * NULL (unevaluated) when arguments cannot be interpreted as numeric.
 *
 * Memory: receives `res` owned by caller (the evaluator). Returns a
 * freshly allocated Expr* on success, or NULL on failure. Never frees
 * `res` itself. All temporary OwnValues installed for search variables
 * are removed before returning, even on the error path.
 */

#include "common.h"   /* equation_lists_call */
#include "findroot.h"
#include "deriv.h"         /* deriv_numeric_for: registered numeric derivatives */
#include "../modular.h"
#include "../print.h"   /* expr_to_string: FindRoot::jsing */
#include "findmin_internal.h"  /* nm_subst, nm_heads_localize */

#include <float.h>
#include <math.h>
#include <complex.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_MPFR
#  include <mpfr.h>
#endif

#include "arithmetic.h"   /* is_complex, make_complex, is_rational */
#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "numeric.h"
#include "nc_accuracy.h"  /* shared AccuracyGoal/PrecisionGoal handling */
#include "compile/autocompile.h"
#include "pack.h"         /* pack_eval_plain: LeastSquares of a singular Jacobian */
#include "sym_names.h"
#include "symtab.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ *
 *  Options + types                                                    *
 * ------------------------------------------------------------------ */

typedef enum {
    FR_METHOD_AUTOMATIC = 0,
    FR_METHOD_NEWTON,
    FR_METHOD_SECANT,
    FR_METHOD_BRENT,
    FR_METHOD_ACN       /* "AffineCovariantNewton": Deuflhard's damped Newton */
} FrMethod;

/* Newton's "StepControl" sub-option.  "TrustRegion" is accepted and runs the
 * line search (the iterates differ from the reference's, the roots do not). */
typedef enum {
    FR_STEP_LINESEARCH = 0,   /* Automatic, "LineSearch", "TrustRegion" */
    FR_STEP_NONE              /* None: every full Newton step is taken  */
} FrStepControl;

/* Jacobian -> Automatic | "Symbolic" (both: D where it is closed-form, a
 * difference quotient elsewhere) | "FiniteDifference" (always differenced) |
 * an explicit derivative / matrix (FrOpts.jacobian). */
typedef enum {
    FR_JAC_AUTO = 0,
    FR_JAC_FD
} FrJacMode;

typedef enum {
    FR_PREC_MACHINE = 0
#ifdef USE_MPFR
    , FR_PREC_MPFR
#endif
} FrPrecMode;

typedef enum {
    FR_SPEC_BAD = 0,
    FR_SPEC_SINGLE,     /* {x, x0}            */
    FR_SPEC_TWO_START,  /* {x, x0, x1}        */
    FR_SPEC_BRACKET     /* {x, x0, xmin, xmax} */
} FrSpecKind;

typedef struct {
    FrMethod   method;
    FrPrecMode prec_mode;
    long       wp_bits;          /* MPFR bits, when prec_mode==MPFR     */
    int64_t    max_iter;         /* default 100                          */
    double     acc_goal_digits;  /* WorkingPrecision/2 by default        */
    double     prec_goal_digits; /* WorkingPrecision/2 by default        */
    double     damping;          /* default 1.0                          */
    FrStepControl step_control;  /* Newton's StepControl sub-option      */
    int64_t    update_jacobian;  /* Newton's UpdateJacobian: steps per Jacobian */
    double     acn_lambda0;      /* ACN "InitialDampingFactor" (default 1)      */
    double     acn_lambda_min;   /* ACN "MinimumDampingFactor" (default 10^-4)  */
    FrJacMode  jac_mode;         /* Jacobian -> "FiniteDifference" forces FD    */
    bool       no_compile;       /* Compiled -> False: interpreter only         */
    double     wp_digits;        /* WorkingPrecision as given, for ::precw      */
    bool       precw_warned;     /* FindRoot::precw issued (once per call)      */
    Expr*      jacobian;         /* borrowed; user-supplied or NULL      */
    Expr*      step_monitor;     /* borrowed; or NULL                    */
    Expr*      eval_monitor;     /* borrowed; or NULL                    */
    /* Auto-compile fast path for the scalar, machine-precision, real case: the
     * compiled main function and the exact Expr pointer it was built from, so
     * fr_eval_with_bindings only takes the fast path for that function (not for
     * a symbolic derivative or a finite-difference of some other body). */
    Expr*         main_f;        /* borrowed; the function ac_f compiles */
    AutoCompiled* ac_f;          /* owned; NULL unless scalar/machine/real */
    /* Compiled MPFR fast path for a high-WorkingPrecision scalar solve: the
     * compiled main function (and, through the same funnel, its finite-difference
     * derivative) is evaluated at the working precision instead of interpreted per
     * Newton step.  NULL unless scalar/MPFR/real.  Same faithful-degrade contract. */
    AutoCompiled* ac_f_prec;
    /* The same two fast paths for Newton's symbolic derivative (main_d is the
     * Expr they compile).  Without them every Newton step evaluated f' in the
     * interpreter while f ran compiled: for the 20-factor Wilkinson product the
     * 20-term derivative cost 0.33 ms an evaluation, against 0.28 ms to
     * compile it once. */
    Expr*         main_d;        /* borrowed */
    AutoCompiled* ac_d;          /* owned; NULL unless scalar/machine/real */
    AutoCompiled* ac_d_prec;     /* owned; NULL unless scalar/MPFR/real */
    /* Set by a machine-precision real solver that met a function or derivative
     * value outside the double range (an MPFR / BigInt value whose magnitude
     * overflows to inf); the entry point then reruns the solve in MPFR.  NULL
     * when no escalation is possible (complex search, already MPFR). */
    bool*         overflow;
    /* True for the MPFR rerun of a machine solve that overflowed. */
    bool          escalated;
} FrOpts;

/* Working precision of that rerun: a little over twice machine precision. */
#define FR_ESCALATION_BITS 106

/* Per-variable temporary OwnValue snapshot, restored on exit. */
typedef struct {
    const char* name;            /* interned                            */
    int         token;     /* binding frame (modular.h mth_bind_push) */
    bool        valid;
} FrVarBind;

/* ------------------------------------------------------------------ *
 *  Diagnostic helper                                                  *
 * ------------------------------------------------------------------ */

static void fr_warn(const char* tag, const char* fmt, ...) {
    /* After a Throw / Abort from the function or a monitor has been parked
     * the call's value is that sentinel; the solver's complaints about the
     * evaluations it then could not make are noise. */
    if (eval_unwind_pending()) return;
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(0, "FindRoot", tag, fmt, ap);
    va_end(ap);
}

/* ------------------------------------------------------------------ *
 *  Option parsing                                                     *
 * ------------------------------------------------------------------ */

static bool fr_is_known_option_name(const char* s) {
    return s == SYM_Method
        || s == SYM_WorkingPrecision
        || s == SYM_MaxIterations
        || s == SYM_AccuracyGoal
        || s == SYM_PrecisionGoal
        || s == SYM_DampingFactor
        || s == SYM_Jacobian
        || s == SYM_Compiled
        || s == SYM_StepMonitor
        || s == SYM_EvaluationMonitor;
}

static bool fr_is_option_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL) return false;
    return fr_is_known_option_name(lhs->data.symbol.name);
}

/* Extract a double from an Integer / Real / Rational / BigInt /
 * (optionally) MPFR leaf. Returns false when the expression cannot be
 * cast to a real number. */
static bool fr_expr_to_double_real(Expr* e, double* out) {
    if (!e) return false;
    int64_t rn, rd;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;  return true;
        case EXPR_REAL:    *out = e->data.real;             return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_rational((Expr*)e, &rn, &rd)) {
                *out = (double)rn / (double)rd;
                return true;
            }
            return false;
        default: return false;
    }
}

/* Promote any numeric leaf to a (re, im) double-complex value. Returns
 * false when the expression is not numeric / not Complex[numeric, numeric]. */
static bool fr_expr_to_complex(Expr* e, double complex* out) {
    if (!e) return false;
    double rv;
    if (fr_expr_to_double_real(e, &rv)) { *out = rv + 0.0 * I; return true; }
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        double r, i;
        if (fr_expr_to_double_real(re, &r) && fr_expr_to_double_real(im, &i)) {
            *out = r + i * I;
            return true;
        }
    }
    return false;
}

/* A real value read leniently: an exact or inexact real, or a Complex whose
 * imaginary part is round-off of the real part (|im| <= 2^-(p-8) (|re| + 1) at
 * p bits).  A real problem routinely evaluates to `x + 0. I` -- a fractional
 * power of a negative intermediate, a Log of a value that round-off pushed
 * across the cut -- and refusing that as "non-real" ended solves the reference
 * finishes.  A genuinely complex value is still refused. */
static bool fr_value_real_d(Expr* e, double* out) {
    if (fr_expr_to_double_real(e, out)) return true;
    Expr *re, *im;
    double r, i;
    if (e && is_complex(e, &re, &im)
        && fr_expr_to_double_real(re, &r) && fr_expr_to_double_real(im, &i)
        && fabs(i) <= 256.0 * DBL_EPSILON * (fabs(r) + 1.0)) {
        *out = r;
        return true;
    }
    return false;
}

#ifdef USE_MPFR
/* fr_value_real_d at `bits` bits into the pre-init2'd `out`. */
static bool fr_value_real_m(const Expr* e, long bits, mpfr_t out) {
    mpfr_t im, lim;
    mpfr_inits2(bits, im, lim, (mpfr_ptr)0);
    bool dummy;
    bool ok = e && get_approx_mpfr(e, out, im, &dummy) && mpfr_number_p(out);
    if (ok && !mpfr_zero_p(im)) {
        mpfr_abs(lim, out, MPFR_RNDN);
        mpfr_add_ui(lim, lim, 1, MPFR_RNDN);
        mpfr_mul_2si(lim, lim, -(numeric_width_precision_bits(bits) - 8), MPFR_RNDN);
        ok = mpfr_number_p(im) && mpfr_cmpabs(im, lim) <= 0;
    }
    mpfr_clears(im, lim, (mpfr_ptr)0);
    return ok;
}
#endif

/* True iff e represents a non-trivially complex value (im != 0). */
static bool fr_is_complex_value(Expr* e) {
    Expr *re, *im;
    if (!is_complex((Expr*)e, &re, &im)) return false;
    double i;
    if (!fr_expr_to_double_real(im, &i)) return true; /* symbolic imag treated as complex */
    return i != 0.0;
}

/* Build a numeric Expr from a (re, im) double pair. Pure-real
 * (im == 0) collapses to an EXPR_REAL leaf. */
static Expr* fr_expr_from_complex_d(double complex c) {
    double r = creal(c);
    double i = cimag(c);
    if (i == 0.0) return expr_new_real(r);
    return make_complex(expr_new_real(r), expr_new_real(i));
}

#ifdef USE_MPFR
/* Build an MPFR or Complex[MPFR, MPFR] expression. Pure-real (im == 0)
 * collapses to a plain MPFR leaf. */
static Expr* fr_expr_from_complex_mpfr(const mpfr_t re, const mpfr_t im) {
    if (mpfr_zero_p(im)) return expr_new_mpfr_copy(re);
    return make_complex(expr_new_mpfr_copy(re), expr_new_mpfr_copy(im));
}
#endif

/* Decode the working-precision option value into (mode, bits).
 * Returns false on malformed values. */
static bool fr_parse_working_precision(Expr* val,
                                       FrPrecMode* mode, long* bits) {
    double digits;
    bool machine;
    if (!nc_parse_working_precision(val, &digits, &machine)) return false;
#ifdef USE_MPFR
    if (machine || digits <= NUMERIC_MACHINE_PRECISION_DIGITS) {
        *mode = FR_PREC_MACHINE;
        *bits = 0;
    } else {
        *mode = FR_PREC_MPFR;
        *bits = numeric_digits_to_bits(digits);
    }
#else
    (void)digits; (void)machine;
    *mode = FR_PREC_MACHINE;
    *bits = 0;
#endif
    return true;
}

/* Decode an AccuracyGoal / PrecisionGoal value to a digit count.  Delegates to
 * the shared parser so the whole numerical-function family agrees on the goal
 * grammar: Automatic → NC_GOAL_AUTO (-1, caller fills in WP/2), Infinity →
 * NC_GOAL_OFF (+∞, criterion disabled), MachinePrecision →
 * NUMERIC_MACHINE_PRECISION_DIGITS, positive number → itself. */
static bool fr_parse_goal(Expr* val, double* digits_out) {
    return nc_parse_goal(val, digits_out);
}

static bool fr_is_list_expr(const Expr* e);

/* The name of a sub-option rule "name" -> v / name -> v, or NULL. */
static const char* fr_subopt_name(const Expr* r) {
    if (!(head_is((Expr*)r, SYM_Rule) || head_is((Expr*)r, SYM_RuleDelayed))
        || r->data.function.arg_count != 2) return NULL;
    const Expr* l = r->data.function.args[0];
    if (l->type == EXPR_STRING) return l->data.string;
    if (l->type == EXPR_SYMBOL) return l->data.symbol.name;
    return NULL;
}

/* A positive real number no larger than 1, as a double. */
static bool fr_unit_fraction(Expr* v, double* out) {
    double d;
    if (!fr_expr_to_double_real(v, &d) || !(d > 0.0) || d > 1.0) return false;
    *out = d;
    return true;
}

/* Method -> name | {name, "sub" -> value, ...}.  The sub-options each method
 * accepts are the reference's: Newton {StepControl, UpdateJacobian}, Secant
 * {StepControl}, Brent none, AffineCovariantNewton {BroydenUpdate,
 * InitialDampingFactor, MinimumDampingFactor, RelativeTolerance}.  An unknown
 * one is FindRoot::moptx, a bad StepControl ::sctl, a bad UpdateJacobian
 * ::iopnm -- the call then stays unevaluated.  A bad InitialDampingFactor is
 * ::idf and the default is used, as in the reference. */
static bool fr_parse_method(Expr* rhs, FrOpts* opts) {
    Expr* nm = rhs;
    size_t nsub = 0;
    Expr* const* sub = NULL;
    if (fr_is_list_expr(rhs) && rhs->data.function.arg_count >= 1) {
        nm = rhs->data.function.args[0];
        sub = rhs->data.function.args + 1;
        nsub = rhs->data.function.arg_count - 1;
    }
    FrMethod m = FR_METHOD_AUTOMATIC;
    bool known = false;
    if (nm->type == EXPR_SYMBOL && nm->data.symbol.name == SYM_Automatic) {
        known = nsub == 0;     /* {Automatic, ..} is ::bdmtd in the reference */
    } else if (nm->type == EXPR_STRING) {
        const char* s = nm->data.string;
        known = true;
        if      (strcmp(s, "Newton") == 0) m = FR_METHOD_NEWTON;
        else if (strcmp(s, "Secant") == 0) m = FR_METHOD_SECANT;
        else if (strcmp(s, "Brent")  == 0) m = FR_METHOD_BRENT;
        else if (strcmp(s, "AffineCovariantNewton") == 0) m = FR_METHOD_ACN;
        else known = false;
    }
    for (size_t i = 0; known && i < nsub; i++) known = fr_subopt_name(sub[i]) != NULL;
    if (!known) {
        char* ms = expr_to_string(rhs);
        fr_warn("bdmtd", "Value of option Method -> %s is not Automatic, \"Brent\", "
                "\"Secant\", \"AffineCovariantNewton\" or \"Newton\".", ms ? ms : "?");
        free(ms);
        return false;
    }
    static const char* const newton_subs[] = { "StepControl", "UpdateJacobian", NULL };
    static const char* const secant_subs[] = { "StepControl", NULL };
    static const char* const brent_subs[]  = { NULL };
    static const char* const acn_subs[]    = { "BroydenUpdate", "InitialDampingFactor",
                                               "MinimumDampingFactor", "RelativeTolerance", NULL };
    const char* const* allowed = m == FR_METHOD_SECANT ? secant_subs
                               : m == FR_METHOD_BRENT  ? brent_subs
                               : m == FR_METHOD_ACN    ? acn_subs : newton_subs;
    Expr* idf = NULL;          /* InitialDampingFactor, checked after the minimum */
    for (size_t i = 0; i < nsub; i++) {
        const char* sn = fr_subopt_name(sub[i]);
        Expr* v = sub[i]->data.function.args[1];
        bool ok = false;
        for (size_t j = 0; allowed[j]; j++) if (strcmp(sn, allowed[j]) == 0) ok = true;
        if (!ok) {
            char* ms = expr_to_string(rhs);
            size_t cap = 16;
            for (size_t j = 0; allowed[j]; j++) cap += strlen(allowed[j]) + 2;
            char* list = malloc(cap);
            strcpy(list, "{");
            for (size_t j = 0; allowed[j]; j++) {
                if (j) strcat(list, ", ");
                strcat(list, allowed[j]);
            }
            strcat(list, "}");
            fr_warn("moptx", "Method option %s in %s is not one of %s.", sn,
                    ms ? ms : "?", list);
            free(list);
            free(ms);
            return false;
        }
        if (strcmp(sn, "StepControl") == 0) {
            const char* sv = v->type == EXPR_STRING ? v->data.string
                           : v->type == EXPR_SYMBOL ? v->data.symbol.name : NULL;
            if (sv && (strcmp(sv, "LineSearch") == 0 || strcmp(sv, "TrustRegion") == 0
                       || sv == SYM_Automatic)) {
                opts->step_control = FR_STEP_LINESEARCH;
            } else if (sv && sv == SYM_None) {
                opts->step_control = FR_STEP_NONE;
            } else {
                char* vs = expr_to_string(v);
                fr_warn("sctl", "The value of the option StepControl -> %s is not one of "
                        "Automatic, LineSearch, TrustRegion, or None.", vs ? vs : "?");
                free(vs);
                return false;
            }
        } else if (strcmp(sn, "UpdateJacobian") == 0) {
            /* a non-negative integer: the Jacobian is re-evaluated every n
             * steps (0 and 1: at every step) */
            if (v->type != EXPR_INTEGER || v->data.integer < 0) {
                char* vs = expr_to_string(v);
                fr_warn("iopnm", "Value of option UpdateJacobian -> %s should be a "
                        "non-negative machine-sized integer.", vs ? vs : "?");
                free(vs);
                return false;
            }
            opts->update_jacobian = v->data.integer > 1 ? v->data.integer : 1;
        } else if (strcmp(sn, "MinimumDampingFactor") == 0) {
            double d;
            if (fr_unit_fraction(v, &d)) opts->acn_lambda_min = d;
        } else if (strcmp(sn, "InitialDampingFactor") == 0) {
            idf = v;
        }
        /* BroydenUpdate (the Jacobian is evaluated at every step) and
         * RelativeTolerance (the goals are AccuracyGoal / PrecisionGoal) are
         * accepted and change nothing; the reference ignores bad values of
         * both, and of MinimumDampingFactor, silently too. */
    }
    if (idf && !(idf->type == EXPR_SYMBOL && idf->data.symbol.name == SYM_Automatic)) {
        double d;
        if (fr_unit_fraction(idf, &d) && d > opts->acn_lambda_min) {
            opts->acn_lambda0 = d;
        } else {
            char* vs = expr_to_string(idf);
            char mbuf[64];
            if (opts->acn_lambda_min == 1e-4) snprintf(mbuf, sizeof mbuf, "1/10000");
            else snprintf(mbuf, sizeof mbuf, "%.6g", opts->acn_lambda_min);
            fr_warn("idf", "The initial damping factor given as %s should be a number "
                    "larger than the minimal damping factor %s and less than or equal "
                    "to 1.", vs ? vs : "?", mbuf);
            free(vs);
        }
    }
    opts->method = m;
    return true;
}

/* Jacobian -> Automatic | "Symbolic" | "FiniteDifference" | {one of those,
 * "DifferenceOrder" -> n, "Sparse" -> b} | the derivative / matrix itself.
 * The sub-options are accepted (the differences are central for a scalar,
 * forward for a system, and the matrix is dense, whatever they say); an
 * unknown one is Jacobian::optx and the call stays unevaluated. */
static bool fr_parse_jacobian(Expr* rhs, FrOpts* opts) {
    Expr* key = rhs;
    size_t nsub = 0;
    Expr* const* sub = NULL;
    if (fr_is_list_expr(rhs) && rhs->data.function.arg_count >= 1) {
        Expr* a0 = rhs->data.function.args[0];
        if (a0->type == EXPR_STRING
            || (a0->type == EXPR_SYMBOL && a0->data.symbol.name == SYM_Automatic)) {
            key = a0;
            sub = rhs->data.function.args + 1;
            nsub = rhs->data.function.arg_count - 1;
        }
    }
    bool aut = key->type == EXPR_SYMBOL && key->data.symbol.name == SYM_Automatic;
    bool sym = key->type == EXPR_STRING && strcmp(key->data.string, "Symbolic") == 0;
    bool fd  = key->type == EXPR_STRING && strcmp(key->data.string, "FiniteDifference") == 0;
    if (!aut && !sym && !fd) {      /* the derivative or matrix itself */
        opts->jacobian = (Expr*)rhs;
        opts->jac_mode = FR_JAC_AUTO;
        return true;
    }
    for (size_t i = 0; i < nsub; i++) {
        const char* sn = fr_subopt_name(sub[i]);
        if (sn && (strcmp(sn, "DifferenceOrder") == 0 || strcmp(sn, "Sparse") == 0))
            continue;
        char* ss = sn ? NULL : expr_to_string(sub[i]);
        char* call = NULL;
        {
            Expr** a = malloc(sizeof(Expr*) * (nsub + 1));
            a[0] = expr_copy(key);
            for (size_t j = 0; j < nsub; j++) a[1 + j] = expr_copy(sub[j]);
            Expr* jc = expr_new_function(expr_new_symbol(SYM_Jacobian), a, nsub + 1);
            free(a);
            call = expr_to_string(jc);
            expr_free(jc);
        }
        mth_message("Jacobian", "optx", "Unknown option %s in %s.",
                    sn ? sn : (ss ? ss : "?"), call ? call : "?");
        free(ss);
        free(call);
        return false;
    }
    opts->jacobian = NULL;
    opts->jac_mode = fd ? FR_JAC_FD : FR_JAC_AUTO;
    return true;
}

/* Apply a recognised Rule[opt, val] to `opts`. Returns false if the
 * value is structurally invalid for the option's role. */
static bool fr_apply_option_value(const char* name, Expr* rhs, FrOpts* opts);

static bool fr_apply_option(Expr* rule, FrOpts* opts) {
    Expr* lhs = rule->data.function.args[0];
    Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;
    /* FindRoot is HoldAll, so option values arrive unevaluated.  The scalar
     * settings are evaluated first (MaxIterations -> 2 n, WorkingPrecision ->
     * $MachinePrecision + 10); Jacobian and the monitors stay held -- they are
     * expressions in the search variables, evaluated per point. */
    if (name == SYM_Method || name == SYM_WorkingPrecision
        || name == SYM_MaxIterations || name == SYM_AccuracyGoal
        || name == SYM_PrecisionGoal || name == SYM_DampingFactor
        || name == SYM_Compiled) {
        Expr* v = eval_and_free(expr_copy(rhs));
        bool ok = v && fr_apply_option_value(name, v, opts);
        expr_free(v);
        return ok;
    }
    return fr_apply_option_value(name, rhs, opts);
}

static bool fr_apply_option_value(const char* name, Expr* rhs, FrOpts* opts) {

    if (name == SYM_Method) return fr_parse_method(rhs, opts);
    if (name == SYM_WorkingPrecision) {
        if (!fr_parse_working_precision(rhs, &opts->prec_mode, &opts->wp_bits)) {
            fr_warn("badopt", "invalid WorkingPrecision value");
            return false;
        }
        bool machine;
        if (!nc_parse_working_precision(rhs, &opts->wp_digits, &machine) || machine)
            opts->wp_digits = NUMERIC_MACHINE_PRECISION_DIGITS;
        return true;
    }
    if (name == SYM_Compiled) {
        /* True | False | Automatic, or {True | False, compile options..}; only
         * False changes anything (no compiled programs, interpreter only). */
        Expr* b = rhs;
        bool ok = true;
        if (fr_is_list_expr(rhs) && rhs->data.function.arg_count >= 1) {
            b = rhs->data.function.args[0];
            for (size_t i = 1; i < rhs->data.function.arg_count && ok; i++)
                ok = head_is(rhs->data.function.args[i], SYM_Rule)
                  || head_is(rhs->data.function.args[i], SYM_RuleDelayed);
            if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_Automatic) ok = false;
        }
        ok = ok && b->type == EXPR_SYMBOL && (b->data.symbol.name == SYM_True
             || b->data.symbol.name == SYM_False || b->data.symbol.name == SYM_Automatic);
        if (!ok) {
            char* cs = expr_to_string(rhs);
            fr_warn("copt", "The option Compiled -> %s should be True, False, or a list "
                    "starting with True or False, followed by options.", cs ? cs : "?");
            free(cs);
            return false;
        }
        opts->no_compile = b->data.symbol.name == SYM_False;
        return true;
    }
    if (name == SYM_MaxIterations) {
        if (nc_parse_positive_count(rhs, &opts->max_iter)) return true;
        /* Automatic: the default limit (100), as when the option is absent */
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) return true;
        fr_warn("badopt", "MaxIterations must be a positive integer");
        return false;
    }
    if (name == SYM_AccuracyGoal || name == SYM_PrecisionGoal) {
        double* slot = (name == SYM_AccuracyGoal) ? &opts->acc_goal_digits
                                                  : &opts->prec_goal_digits;
        if (fr_parse_goal(rhs, slot)) return true;
        fr_warn("badopt", "invalid %s value", name);
        return false;
    }
    if (name == SYM_DampingFactor) {
        double d;
        if (!fr_expr_to_double_real(rhs, &d) || d <= 0.0) {
            fr_warn("badopt", "DampingFactor must be a positive number");
            return false;
        }
        opts->damping = d;
        return true;
    }
    if (name == SYM_Jacobian) return fr_parse_jacobian(rhs, opts);
    if (name == SYM_StepMonitor)      { opts->step_monitor = (Expr*)rhs; return true; }
    if (name == SYM_EvaluationMonitor){ opts->eval_monitor = (Expr*)rhs; return true; }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Variable spec parsing                                              *
 * ------------------------------------------------------------------ */

/* Parse `{var, x0}` / `{var, x0, x1}` / `{var, x0, xmin, xmax}`.
 *
 *   *var_out  ← the bare variable symbol (borrowed pointer into spec).
 *   x0/x1/xmin/xmax are caller-owned freshly allocated Exprs (numeric
 *   evaluation of the user's start values). Caller frees what's set.
 *
 * Returns FR_SPEC_BAD on any malformed input. Unused outputs are NULL. */
static FrSpecKind fr_parse_var_spec(Expr* spec, Expr** var_out,
                                    Expr** x0_out, Expr** x1_out,
                                    Expr** xmin_out, Expr** xmax_out) {
    *var_out = NULL;
    *x0_out = *x1_out = *xmin_out = *xmax_out = NULL;
    if (!spec || spec->type != EXPR_FUNCTION) return FR_SPEC_BAD;
    if (spec->data.function.head->type != EXPR_SYMBOL) return FR_SPEC_BAD;
    if (spec->data.function.head->data.symbol.name != SYM_List) return FR_SPEC_BAD;

    size_t n = spec->data.function.arg_count;
    if (n < 2 || n > 4) return FR_SPEC_BAD;

    Expr* var = spec->data.function.args[0];
    if (var->type != EXPR_SYMBOL) return FR_SPEC_BAD;
    *var_out = var;

    /* Vector-valued start (deferred): {x, {1, 2, 3}} */
    Expr* x0_raw = spec->data.function.args[1];
    if (x0_raw->type == EXPR_FUNCTION
        && x0_raw->data.function.head->type == EXPR_SYMBOL
        && x0_raw->data.function.head->data.symbol.name == SYM_List) {
        fr_warn("vecvar", "vector-valued variables are not yet supported");
        return FR_SPEC_BAD;
    }

    *x0_out = eval_and_free(expr_copy(x0_raw));
    if (n == 2) return FR_SPEC_SINGLE;
    if (n == 3) {
        *x1_out = eval_and_free(expr_copy(spec->data.function.args[2]));
        return FR_SPEC_TWO_START;
    }
    /* n == 4: {x, xstart, xmin, xmax}. xstart goes in x0_out. */
    *xmin_out = eval_and_free(expr_copy(spec->data.function.args[2]));
    *xmax_out = eval_and_free(expr_copy(spec->data.function.args[3]));
    return FR_SPEC_BRACKET;
}

/* ------------------------------------------------------------------ *
 *  Variable binding (Block semantics)                                 *
 * ------------------------------------------------------------------ */

/* Snapshot the current OwnValues of `name` and clear them so that
 * a temporary value can be installed by fr_bind_set. */
static void fr_bind_snapshot(FrVarBind* b, const char* name) {
    b->name = name;
    /* Unwind-safe: a TimeConstrained timeout drains the frame. */
    b->token = mth_bind_push_name(name, MTH_BIND_ATTRS);
    b->valid = true;
}

/* Free the temporary OwnValues installed on the variable. */
static void fr_bind_drop_values(FrVarBind* b) {
    SymbolDef* def = symtab_get_def(b->name);
    Rule* curr = def->own_values;
    while (curr) {
        Rule* next = curr->next;
        expr_free(curr->pattern);
        expr_free(curr->replacement);
        free(curr);
        curr = next;
    }
    def->own_values = NULL;
}

/* Replace the symbol's current single OwnValue (if any) with one that
 * binds `name -> value`. Deep-copies `value` (symtab does this); the
 * caller still owns the input. */
static void fr_bind_set(FrVarBind* b, Expr* value) {
    /* Free whatever temp OwnValue we may have installed previously. */
    fr_bind_drop_values(b);
    Expr* sym = expr_new_symbol(b->name);
    symtab_add_own_value(b->name, sym, (Expr*)value);
    expr_free(sym);
}

/* Drop the temporary value fr_bind_set installed, leaving the variable
 * unbound (as after fr_bind_snapshot) so a symbolic step that follows -- D of
 * an equation -- sees the symbol, not the last probe point. */
static void fr_bind_clear(FrVarBind* b) {
    fr_bind_drop_values(b);
    eval_clock_bump();
}

/* Free any temp OwnValue we installed and restore the saved chain. */
static void fr_bind_restore(FrVarBind* b) {
    if (!b->valid) return;
    mth_bind_pop(b->token);   /* frees the temporary value */
    b->valid = false;
    /* Bind chain changed → eval cache must be invalidated. */
    eval_clock_bump();
}

/* ------------------------------------------------------------------ *
 *  Function evaluation helpers                                        *
 * ------------------------------------------------------------------ */

/* Normalise `lhs == rhs` into `Subtract[lhs, rhs]`. Pass-through for
 * non-Equal forms. Caller owns the returned tree. */
static Expr* fr_normalize_eqn(Expr* e) {
    if (e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Equal
        && e->data.function.arg_count == 2) {
        Expr* args[2] = {
            expr_copy(e->data.function.args[0]),
            expr_copy(e->data.function.args[1])
        };
        return expr_new_function(expr_new_symbol(SYM_Subtract), args, 2);
    }
    return expr_copy(e);
}

/* Run the user's EvaluationMonitor if one was supplied. The monitor is
 * an RHS expression (e.g. `s++`) that, by Mathematica convention, is
 * passed as `EvaluationMonitor :> body`. Since it arrived under HoldAll
 * inside a held RuleDelayed, we simply evaluate `body`. */
static void fr_fire_monitor(Expr* monitor) {
    /* A user callback: a Throw / Abort[] it raises is parked (eval_callback)
     * and unwinds the FindRoot call -- it used to be dropped, so
     * Catch[FindRoot[..., EvaluationMonitor :> Throw[t]]] gave the root. */
    if (!monitor || eval_unwind_pending()) return;
    expr_free(eval_callback(monitor));
}

/* Run the StepMonitor with the search variable bound to the NEW iterate (the
 * last binding is otherwise a finite-difference probe point or the previous
 * iterate).  `value` is borrowed. */
static void fr_fire_step_monitor(const FrOpts* opts, FrVarBind* bind, Expr* value) {
    if (!opts->step_monitor) return;
    fr_bind_set(bind, value);
    eval_clock_bump();
    fr_fire_monitor(opts->step_monitor);
}

/* Build a NumericSpec from FrOpts (used to drive numericalize after
 * each evaluation so constants like E and Pi reduce to numbers even
 * when they sit under a Power head). */
static NumericSpec fr_numeric_spec(const FrOpts* opts) {
    NumericSpec s;
#ifdef USE_MPFR
    if (opts->prec_mode == FR_PREC_MPFR) {
        s.mode = NUMERIC_MODE_MPFR;
        s.bits = opts->wp_bits;
        return s;
    }
#else
    (void)opts;
#endif
    return numeric_machine_spec();
}

/* Working precision of the current run in decimal digits, used to resolve the
 * shared AccuracyGoal/PrecisionGoal tolerance (nc_combined_tol). */
static double fr_wp_digits(const FrOpts* opts) {
#ifdef USE_MPFR
    if (opts->prec_mode == FR_PREC_MPFR) return numeric_bits_to_digits(opts->wp_bits);
#endif
    (void)opts;
    return NUMERIC_MACHINE_PRECISION_DIGITS;
}

/* On a MaxIterations shortfall, emit the shared "goal not met" warning for the
 * best iterate `x_mag` with error estimate `resid` (the residual |f| / step /
 * bracket width the solver last measured). Returns the best iterate unchanged;
 * this only decides whether the diagnostic fires. */
static void fr_warn_goal(const FrOpts* opts, double resid, double x_mag) {
    double tol = nc_combined_tol(opts->acc_goal_digits, opts->prec_goal_digits,
                                 x_mag, fr_wp_digits(opts));
    if (resid > tol) nc_warn_goal("FindRoot", resid, tol);
}

/* Evaluate `f` after temporarily setting the variable bindings to the
 * given values. The result is numericalized at the requested precision
 * so that exact subexpressions like `Power[E, 1.0]` collapse to a
 * concrete numeric leaf. Returns a freshly-allocated Expr* (caller
 * frees) or NULL. */
#define FR_MAXV 32   /* compiled fast path caps the variable count here */

/* Evaluate a compiled program `ac` at the real-valued `values` (machine spec,
 * matching arity).  Returns a freshly boxed numeric Expr, or NULL to signal
 * "use the interpreter" — a non-numeric argument, a non-finite result, or a spec
 * mismatch.  Shared by the scalar and system code. */
static Expr* fr_try_compiled(AutoCompiled* ac, Expr* const* values, size_t n,
                             NumericSpec spec) {
    if (!ac || spec.mode != NUMERIC_MODE_MACHINE
        || n == 0 || n > FR_MAXV || n != autocompiled_num_vars(ac)) return NULL;
    double xs[FR_MAXV];
    for (size_t i = 0; i < n; i++)
        if (!fr_expr_to_double_real(values[i], &xs[i])) return NULL;
    double _Complex z;
    if (!autocompiled_eval_complex(ac, xs, &z)
        || !isfinite(creal(z)) || !isfinite(cimag(z))) return NULL;
    return (cimag(z) == 0.0)
        ? expr_new_real(creal(z))
        : make_complex(expr_new_real(creal(z)), expr_new_real(cimag(z)));
}

/* Machine-precision compiled evaluation straight to a real double.  The system
 * Newton solver's hot path is n function values + n^2 Jacobian entries per
 * iteration; routing each through fr_try_compiled boxes the result to an Expr
 * that the caller immediately unboxes, and copies the point into a stack buffer
 * capped at FR_MAXV.  Here `x` is the current point as doubles already, so we
 * call the compiled body directly -- no Expr round-trip, and no FR_MAXV cap, so
 * a system with more than FR_MAXV variables (e.g. Broyden N=40) uses the
 * compiled path instead of falling entirely to the interpreter.  Returns false
 * (caller falls back to the interpreter) when ac is absent, the arity
 * mismatches, or the value is not a finite real. */
static bool fr_eval_compiled_double(const AutoCompiled* ac, const double* x,
                                    size_t n, double* out) {
    if (!ac || n == 0 || n != autocompiled_num_vars(ac)) return false;
    double _Complex z;
    if (!autocompiled_eval_complex(ac, x, &z)) return false;
    if (!isfinite(creal(z)) || !isfinite(cimag(z)) || cimag(z) != 0.0) return false;
    *out = creal(z);
    return true;
}

static Expr* fr_eval_with_bindings(Expr* f, FrVarBind* binds,
                                   Expr* const* values, size_t n,
                                   const FrOpts* opts) {
    NumericSpec spec = fr_numeric_spec(opts);
    /* Compiled fast path — the main function only (pointer identity).  A
     * non-finite / non-real compiled result falls through to the interpreter
     * (which supplies the complex/singular value the iteration then handles,
     * exactly as before).  Not taken under an EvaluationMonitor: the monitor
     * must run once per evaluation with the variables bound, which only the
     * interpreted path does. */
    if ((f == opts->main_f || (opts->main_d && f == opts->main_d)) && !opts->eval_monitor) {
        bool is_d = f != opts->main_f;
        Expr* c = fr_try_compiled(is_d ? opts->ac_d : opts->ac_f, values, n, spec);
        if (c) return c;
#ifdef USE_MPFR
        /* Compiled MPFR fast path: `values` are numeric Exprs (EXPR_MPFR); the
         * compiled body returns f at the working precision, or NULL to interpret. */
        AutoCompiled* acp = is_d ? opts->ac_d_prec : opts->ac_f_prec;
        if (acp && spec.mode == NUMERIC_MODE_MPFR && n == autocompiled_num_vars(acp)) {
            Expr* cm = autocompiled_eval_mpfr(acp, (const Expr* const*)values);
            if (cm) return cm;
        }
#endif
    }
    /* A parked Throw / Abort ends the search: evaluate nothing more. */
    if (eval_unwind_pending()) return NULL;
    for (size_t i = 0; i < n; i++) {
        fr_bind_set(&binds[i], values[i]);
    }
    eval_clock_bump();
    fr_fire_monitor(opts->eval_monitor);
    if (eval_unwind_pending()) return NULL;
    Expr* raw = eval_and_free(expr_copy(f));
    if (!raw) return NULL;
    /* A Throw / Abort[] raised by the function itself unwinds FindRoot (it
     * was read as a non-numeric value and the iteration went on). */
    if (eval_is_inflight_unwind(raw)) {
        eval_park_unwind(raw);
        expr_free(raw);
        return NULL;
    }
    Expr* num = numericalize(raw, spec);
    expr_free(raw);
    return num;
}

/* Construct (and evaluate) the symbolic derivative D[f, var]. Caller
 * owns the return value. Returns NULL on failure. */
static Expr* fr_compute_derivative(Expr* f, Expr* var) {
    Expr* args[2] = { expr_copy(f), expr_copy(var) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_D), args, 2);
    Expr* d = eval_and_free(call);
    return d;
}

/* True if `dop` = Derivative[n..][f] has a numeric value at inexact points
 * (registered in the derivative registry, deriv.h -- RiemannR'), so the
 * symbolic Derivative[1][RiemannR][x] is not inert for Newton's purposes. */
static bool fr_derivative_has_numeric_rule(const Expr* dop) {
    return deriv_numeric_for(dop) != NULL;
}

/* True if `e` still contains an inert Derivative[...][...] application -- i.e. D
 * could not produce a closed-form derivative (e.g. Zeta', PolyGamma order
 * derivatives, Derivative[1][f]).  Such a derivative never numericalizes, so
 * Newton must fall back to a finite-difference derivative.  An application
 * with a registered numeric value (RiemannR') does numericalize and is not
 * counted. */
static bool fr_has_inert_derivative(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* head = e->data.function.head;
    if (head && head->type == EXPR_FUNCTION &&
        head->data.function.head &&
        head->data.function.head->type == EXPR_SYMBOL &&
        head->data.function.head->data.symbol.name == SYM_Derivative &&
        !fr_derivative_has_numeric_rule(e))
        return true;
    if (fr_has_inert_derivative(head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fr_has_inert_derivative(e->data.function.args[i])) return true;
    return false;
}

/* The machine finite-difference increment at a point of magnitude `mag`, given
 * the size of Newton's previous step (INFINITY before the first).  Far from
 * the root it is (|x| + 1) 1e-7, robust against a function that varies on a
 * larger scale; once the steps are shorter than that it follows them down to
 * (|x| + 1) sqrt(eps), so the difference quotient tracks the derivative at the
 * root and the iteration converges superlinearly instead of linearly (with a
 * fixed 2e-7 increment and a root at 1 - 3e-7, ChebyshevT[2001, x] took ~13
 * steps to reach its residual goal). */
static double fr_fd_increment(double mag, double prev_step) {
    double h = (mag + 1.0) * 1.0e-7;
    if (prev_step < h) {
        double floor_h = (mag + 1.0) * 1.4901161193847656e-8;   /* sqrt(eps) */
        h = prev_step > floor_h ? prev_step : floor_h;
    }
    return h;
}

/* Central finite-difference derivative f'(x) at a real machine point, used when
 * no usable symbolic derivative is available, with increment h.  Returns false
 * if f cannot be evaluated to a real number at the two probe points. */
static bool fr_fd_deriv_real(Expr* f, FrVarBind* bind, double x, double h,
                             const FrOpts* opts, double* out) {
    double fph, fmh;
    Expr* arr[1];
    Expr* e;
    arr[0] = expr_new_real(x + h);
    e = fr_eval_with_bindings(f, bind, arr, 1, opts);
    expr_free(arr[0]);
    if (!e) return false;
    bool ok = fr_expr_to_double_real(e, &fph); expr_free(e);
    if (!ok) return false;
    arr[0] = expr_new_real(x - h);
    e = fr_eval_with_bindings(f, bind, arr, 1, opts);
    expr_free(arr[0]);
    if (!e) return false;
    ok = fr_expr_to_double_real(e, &fmh); expr_free(e);
    if (!ok) return false;
    *out = (fph - fmh) / (2.0 * h);
    return true;
}

/* Central finite-difference derivative f'(z) at a complex machine point. */
static bool fr_fd_deriv_complex(Expr* f, FrVarBind* bind, double complex z, double h,
                                const FrOpts* opts, double complex* out) {
    double complex fph, fmh;
    Expr* arr[1];
    Expr* e;
    arr[0] = fr_expr_from_complex_d(z + h);
    e = fr_eval_with_bindings(f, bind, arr, 1, opts);
    expr_free(arr[0]);
    if (!e) return false;
    bool ok = fr_expr_to_complex(e, &fph); expr_free(e);
    if (!ok) return false;
    arr[0] = fr_expr_from_complex_d(z - h);
    e = fr_eval_with_bindings(f, bind, arr, 1, opts);
    expr_free(arr[0]);
    if (!e) return false;
    ok = fr_expr_to_complex(e, &fmh); expr_free(e);
    if (!ok) return false;
    *out = (fph - fmh) / (2.0 * h);
    return true;
}

#ifdef USE_MPFR
/* Central finite-difference derivative f'(x) at an MPFR real point (out must be
 * pre-init2'd).  Returns false on a non-real / non-numeric probe value. */
static bool fr_fd_deriv_mpfr_real(Expr* f, FrVarBind* bind, const mpfr_t x,
                                  const FrOpts* opts, long bits, mpfr_t out) {
    mpfr_t h, xp, fph, fmh, im;
    mpfr_inits2(bits, h, xp, fph, fmh, im, (mpfr_ptr)0);
    mpfr_abs(h, x, MPFR_RNDN);
    mpfr_add_ui(h, h, 1, MPFR_RNDN);
    /* (|x|+1) * 2^(-p/2), p the PRECISION of the working width: the guard
     * bits are no digits of f to difference against (numeric.h), and a step
     * sized on them is lost in an operand of lower precision (Zeta[s] == 1.05
     * at WorkingPrecision -> 30 differenced to an exact zero) */
    mpfr_mul_2si(h, h, -(numeric_width_precision_bits(bits) / 2), MPFR_RNDN);
    bool dummy, ok = true;
    Expr* a[1];
    Expr* e;
    mpfr_add(xp, x, h, MPFR_RNDN);
    a[0] = expr_new_mpfr_copy(xp);
    e = fr_eval_with_bindings(f, bind, a, 1, opts);
    expr_free(a[0]);
    ok = e && get_approx_mpfr(e, fph, im, &dummy) && mpfr_zero_p(im);
    if (e) expr_free(e);
    if (ok) {
        mpfr_sub(xp, x, h, MPFR_RNDN);
        a[0] = expr_new_mpfr_copy(xp);
        e = fr_eval_with_bindings(f, bind, a, 1, opts);
        expr_free(a[0]);
        ok = e && get_approx_mpfr(e, fmh, im, &dummy) && mpfr_zero_p(im);
        if (e) expr_free(e);
    }
    if (ok) {
        mpfr_sub(out, fph, fmh, MPFR_RNDN);
        mpfr_mul_2ui(h, h, 1, MPFR_RNDN);                /* 2h */
        mpfr_div(out, out, h, MPFR_RNDN);
    }
    mpfr_clears(h, xp, fph, fmh, im, (mpfr_ptr)0);
    return ok;
}

/* Central finite-difference complex derivative at an MPFR point (dr, di pre-
 * init2'd).  Probes along the real axis (f is analytic). */
static bool fr_fd_deriv_mpfr_complex(Expr* f, FrVarBind* bind,
                                     const mpfr_t zr, const mpfr_t zi,
                                     const FrOpts* opts, long bits,
                                     mpfr_t dr, mpfr_t di) {
    mpfr_t h, t, fpr, fpi, fmr, fmi;
    mpfr_inits2(bits, h, t, fpr, fpi, fmr, fmi, (mpfr_ptr)0);
    mpfr_hypot(h, zr, zi, MPFR_RNDN);
    mpfr_add_ui(h, h, 1, MPFR_RNDN);
    mpfr_mul_2si(h, h, -(numeric_width_precision_bits(bits) / 2), MPFR_RNDN);  /* as above */
    bool dummy, ok = true;
    Expr* a[1];
    Expr* e;
    mpfr_add(t, zr, h, MPFR_RNDN);
    a[0] = fr_expr_from_complex_mpfr(t, zi);
    e = fr_eval_with_bindings(f, bind, a, 1, opts);
    expr_free(a[0]);
    ok = e && get_approx_mpfr(e, fpr, fpi, &dummy);
    if (e) expr_free(e);
    if (ok) {
        mpfr_sub(t, zr, h, MPFR_RNDN);
        a[0] = fr_expr_from_complex_mpfr(t, zi);
        e = fr_eval_with_bindings(f, bind, a, 1, opts);
        expr_free(a[0]);
        ok = e && get_approx_mpfr(e, fmr, fmi, &dummy);
        if (e) expr_free(e);
    }
    if (ok) {
        mpfr_mul_2ui(h, h, 1, MPFR_RNDN);                /* 2h */
        mpfr_sub(dr, fpr, fmr, MPFR_RNDN); mpfr_div(dr, dr, h, MPFR_RNDN);
        mpfr_sub(di, fpi, fmi, MPFR_RNDN); mpfr_div(di, di, h, MPFR_RNDN);
    }
    mpfr_clears(h, t, fpr, fpi, fmr, fmi, (mpfr_ptr)0);
    return ok;
}
#endif /* USE_MPFR */

/* FindRoot::jsing at the point binds = vals (n machine or MPFR Exprs, borrowed). */
static void fr_warn_jsing(const FrVarBind* binds, Expr* const* vals, size_t n) {
    Expr** v = malloc(sizeof(Expr*) * (n ? n : 1));
    Expr** p = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        v[i] = expr_new_symbol(binds[i].name ? binds[i].name : "x");
        p[i] = expr_copy(vals[i]);
    }
    Expr* ve = expr_new_function(expr_new_symbol(SYM_List), v, n);
    Expr* pe = expr_new_function(expr_new_symbol(SYM_List), p, n);
    free(v); free(p);
    char* vs = expr_to_string(ve);
    char* ps = expr_to_string(pe);
    fr_warn("jsing", "Encountered a singular Jacobian at the point %s = %s. "
            "Try perturbing the initial point(s).", vs ? vs : "?", ps ? ps : "?");
    free(vs); free(ps);
    expr_free(ve); expr_free(pe);
}

static void fr_warn_jsing_d(const FrVarBind* binds, const double* x, size_t n) {
    Expr** vals = calloc(n ? n : 1, sizeof(Expr*));
    for (size_t i = 0; i < n; i++) vals[i] = expr_new_real(x[i]);
    fr_warn_jsing(binds, vals, n);
    for (size_t i = 0; i < n; i++) expr_free(vals[i]);
    free(vals);
}

/* Build the final result {var1 -> val1, var2 -> val2, ...}.
 * `vars[i]` are borrowed; `vals[i]` are owned by this function on
 * entry (consumed into the result tree, NOT freed by the caller). */
static Expr* fr_build_rule_list(Expr* const* vars, Expr** vals, size_t n) {
    Expr** rules = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* r_args[2] = { expr_copy(vars[i]), vals[i] };
        rules[i] = expr_new_function(expr_new_symbol(SYM_Rule), r_args, 2);
        vals[i] = NULL; /* ownership transferred */
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    return list;
}

/* A machine solver's value check: true when `v` (a function or derivative
 * value extracted from a numeric result) is not a finite double.  Mathilda's
 * machine reals are always finite, so a non-finite `v` is an arbitrary-
 * precision value -- |L_1000(4002.)| ~ 1e867 -- whose magnitude overflowed the
 * conversion.  The solve cannot continue in doubles; record it so the entry
 * point reruns at arbitrary precision, or report divergence when it cannot. */
static bool fr_overflowed(double v, const FrOpts* opts) {
    if (isfinite(v)) return false;
    if (opts->overflow) *opts->overflow = true;
    else fr_warn("noconv", "divergence (value outside the machine range)");
    return true;
}

/* ------------------------------------------------------------------ *
 *  Machine-precision scalar Newton (real)                             *
 * ------------------------------------------------------------------ */

/* Newton's stopping rule (machine and MPFR, real and complex).
 *
 * A point x_k is accepted when BOTH tests pass there: the residual
 * |f(x_k)| < 10^-AccuracyGoal, and the step that arrived at it,
 * |x_k - x_{k-1}| < 10^-AccuracyGoal + |x_k| 10^-PrecisionGoal (or f(x_k) is
 * exactly 0).  Either test alone stops too early:
 *   - the residual alone accepts the iterate BEFORE the last useful step:
 *     Sin[x] from 3. reaches f = 2.9e-10 at 3.1415926533 (8 digits of Pi)
 *     while the next step would give all 16;
 *   - the step alone only says the iteration has slowed down, and how far x
 *     still is from the root depends on the rate.  A start within the step
 *     tolerance of the root passes it after one step, and near the root at
 *     1 - 3.08e-7 of ChebyshevT[2001, x] Newton's error constant f''/2f' ~
 *     1/(1 - x) ~ 3e6 leaves ~1e-12 after it: 3 correct digits of 1 - x of
 *     the 6 a double resolves.
 * So a passed residual test with a long arriving step takes one more step,
 * and a passed step test with a failing residual POLISHES: it keeps stepping
 * until both pass, or the step reaches the working precision's resolution
 * (|dx| <= FR_NOISE_ULPS ulps of x: further steps cannot move x), or the steps
 * stop shrinking (|dx| > |previous dx|/2: x is in the noise of f's evaluation,
 * as it is for |L_1000| ~ 1e867, whose residual never reaches any absolute
 * goal), or FR_POLISH_MAX steps have been taken.  An ordinary quadratically
 * convergent solve passes both tests one step after the step test first
 * passes, so the rule costs one extra evaluation of f.  At machine precision
 * the point that passes both is returned only when its arriving step was in
 * the noise or followed the step-test pass (fr_accept_arrival), one more
 * evaluation that the finite-difference derivative of a black-box f needs. */
#define FR_NOISE_ULPS 16
#define FR_POLISH_MAX 8

/* The backtracking line search shared by every Newton iteration (scalar and
 * system, machine and MPFR).
 *
 * The step is first CLIPPED to FR_MAX_REL_STEP (|x| + 1) (max-norms for a
 * system): far from a root, Newton's linear model says nothing about f a
 * million times |x| away, and a trial there is at best wasted (an overflow, a
 * pole) and at worst expensive (Zeta[627 + 10^189 I]).  This is the
 * "maximum step" safeguard of Dennis & Schnabel (Numerical Methods for
 * Unconstrained Optimization, A6.3.1); the bound FR_MAX_REL_STEP (|x| + 1)
 * is the reference's, read off its iterates (a first step of exactly 10 from
 * x = 0 and of 20 from x = 1, none from 9.42 + 101.05 I where Newton's 1022.6
 * is just inside 1024.9).  fr_ls_clip returns the factor c <= 1 applied.  From
 * x = 0 the first Newton step of Exp[x] == 10^6 is 10^6 long; clipped, the
 * iterates are 10, 54.4 (rejected), 14.44, 13.98, ..., the reference's.
 *
 * A trial is then rejected (fr_newton_should_back_off for the scalar Newton
 * iterations, "no decrease" for systems) and shortened from the last good
 * point by fr_ls_next_lambda.  `mu` is the fraction of the clipped step being
 * tried, so c mu is the fraction of Newton's step; `ratio` is r(trial)/r(0),
 * the residual norm at the trial over the residual at the last good point:
 * +Infinity when |f| overflowed there, NaN when f had no value there (a Log or
 * a fractional power of an argument Newton overshot past zero, a pole).  Along the Newton direction every component of
 * f is linear to first order, f(x + t p) = (1 - t) f(x) + O(t^2), so
 * r(t)^2 / r(0)^2 = 1 - 2t + a t^2.  Fitting a to the rejected trial
 * (t = c mu) and minimising gives
 *     t* = t^2 / (ratio^2 - 1 + 2t),   mu* = t* / c,
 * the quadratic-interpolation step of the same algorithm, safeguarded to
 * [0.1, 0.5] mu so the search neither stalls nor jumps back towards the
 * rejected point.  An overflowed trial is cut by the full factor 10 (the model
 * says as much).  A trial with no value carries no model information, only
 * that the edge of f's domain lies between it and x: that edge is found by
 * bisection, which keeps x^(1/3) from x = 1 (Newton overshoots to -2 at every
 * step) converging at the rate halving gave it, where a cut of 10 crawled.  The search ends when the step falls below the
 * solver's step tolerance -- the condition ::lstol reports -- so it is free of
 * any scale.
 *
 * Until v0.7288 there was neither: the step was taken whole, then halved at
 * most 10 times, which bounds it below by 2^-10 of Newton's whatever the
 * problem's scale.  FindRoot[Exp[x] == 10^6, {x, 0}] tried Exp[10^6/1024],
 * which overflows, and stopped with ::lstol at the start point (issue #178). */
#define FR_MAX_REL_STEP 10.0
#define FR_LS_CUT_MIN 0.1
#define FR_LS_CUT_MAX 0.5
static double fr_ls_clip(double step_len, double x_len) {
    double cap = FR_MAX_REL_STEP * (x_len + 1.0);
    return step_len > cap && isfinite(step_len) ? cap / step_len : 1.0;
}

static double fr_ls_next_lambda(double mu, double c, double ratio) {
    double lo = FR_LS_CUT_MIN * mu, hi = FR_LS_CUT_MAX * mu;
    if (isnan(ratio)) return hi;
    if (!isfinite(ratio)) return lo;
    double t = c * mu;
    double den = ratio * ratio - 1.0 + 2.0 * t;
    if (!(den > 0.0) || !isfinite(den)) return lo;
    double m = t * mu / den;
    return m < lo ? lo : (m > hi ? hi : m);
}

#ifdef USE_MPFR
/* fr_ls_clip at arbitrary precision: sets `scale` (init2'd by the caller) to
 * the exact factor to multiply the step by (1 when it is not clipped) and
 * returns it as a double for fr_ls_next_lambda's model, where an underflow to
 * 0 is harmless.  The step itself must be scaled by `scale`, never by the
 * double: a step of 10^400 from x = 1 has a factor that is 0 as a double. */
static double fr_ls_clip_m(mpfr_t scale, const mpfr_t step_len, const mpfr_t x_len) {
    mpfr_add_ui(scale, x_len, 1, MPFR_RNDN);
    mpfr_mul_d(scale, scale, FR_MAX_REL_STEP, MPFR_RNDN);
    if (mpfr_number_p(step_len) && mpfr_cmp(step_len, scale) > 0)
        mpfr_div(scale, scale, step_len, MPFR_RNDN);
    else
        mpfr_set_ui(scale, 1, MPFR_RNDN);
    return mpfr_get_d(scale, MPFR_RNDN);
}
#endif

#define FR_LSTOL_MSG "The line search decreased the step size to within the " \
    "tolerance but was unable to find a sufficient decrease in the merit function."

/* Is the line search (backtracking and the exponential-regime step) on?
 * Method -> {"Newton", "StepControl" -> None} takes every Newton step, only
 * clipped to the maximum step (fr_ls_clip) as the reference's are: ArcTan[x]
 * from 3 goes -9.49, 95.41 (= -9.49 + 10 (9.49 + 1)), -868.7, ... and
 * diverges. */
static bool fr_ls_on(const FrOpts* opts) { return opts->step_control != FR_STEP_NONE; }

/* AffineCovariantNewton never cuts its damping factor by more than this per
 * retry (fr_run_acn_system_real). */
#define FR_ACN_FCBND 0.1

/* Brent without a real bracket of a univariate real function: the reference's
 * FindRoot::bbrac, and the call stays unevaluated. */
#define FR_BBRAC_MSG "Method -> Brent is only applicable to univariate real " \
    "functions and requires two real starting values that bracket the root."

/* Machine Newton: may a point whose residual and arriving step both pass be
 * returned?  Only when that step was already in the noise of x, or a step has
 * been taken since the step test first passed.  The goals are half the working
 * precision, so the step that first passes them can still be ~1e-8 long, and
 * x after it is exact only for a quadratically convergent iteration with a
 * modest error constant.  A finite-difference derivative (the ?NumericQ black
 * box: f an NSum, an NIntegrate) has relative error ~1e-8, so x after such a
 * step was ~1e-16 off -- the root of 1 + 2 Sum (-1)^n e^(-n^2 Pi^2 t) == 1/2
 * came back 8 ulps (1.8e-15) from the double nearest it.  One more step costs
 * an evaluation of f (two with the difference quotient) and reaches the
 * noise. */
static bool fr_accept_arrival(double prev_step, double noise, int polished) {
    return prev_step <= noise || polished >= 1;
}

/* True when a polishing step should end the iteration (see above): `step` and
 * `prev` are |dx| now and before, `noise` the resolution |x| * ulp. */
static bool fr_polish_done(double step, double prev, double noise, int polished) {
    return step <= noise || step > 0.5 * prev || polished >= FR_POLISH_MAX;
}

/* Scalar Newton's line search: should the trial that produced residual `r`,
 * a fraction `lam` of the Newton step from a point whose residual was
 * `r_prev`, be shortened instead of taken (fr_ls_next_lambda)?  When it fails
 * the Armijo condition |f| <= (1 - FR_ARMIJO lam) |f_prev|: a full Newton step
 * predicts |f| falling to 0, so a trial that does not deliver even a small
 * fraction of the predicted decrease is not progress.  And when |f| did not
 * fall at all: once FR_ARMIJO lam is below the rounding of 1, the Armijo bound
 * rounds to |f_prev| itself and would pass a trial where f is merely flat to
 * the working precision (|Zeta| == 1. along the whole ray from 627 + 916 I).
 * The ratio form takes |f| / |f_prev| directly, which is a double even when
 * the residuals are not (the MPFR iterations).
 *
 * Before v0.6662 the scalar iteration took every step: FindRoot[Zeta[z], {z,
 * 1 + 300 I}] stepped 0.53 + 298.9 I -> 12.3 + 301.4 I -> 45 + 7410 I ->
 * -6.3*10^13, where Zeta is ComplexInfinity, and failed with ::nlnum; the
 * reference backtracks there and converges to the zero 1/2 + 299.8403 I.  A
 * plain "any decrease" test is not enough: from 2 + 100 I Newton runs off
 * towards Re z = +Infinity, where |Zeta| falls from 1 + eps towards 1 at every
 * step, and reached 10^189 (the reference stops at 627 + 916 I with ::lstol).
 * Not once the step test has passed (`polished`), nor from a residual already
 * within the accuracy goal: there it is in the noise of f and need not fall. */
#define FR_ARMIJO 1e-4
static bool fr_newton_ratio_should_back_off(double ratio, double lam,
                                            bool prev_above_goal, int polished) {
    return polished < 0 && prev_above_goal
        && !(ratio < 1.0 && ratio <= 1.0 - FR_ARMIJO * lam);
}
static bool fr_newton_should_back_off(double r, double r_prev, double lam,
                                      double tol_acc, int polished) {
    return isfinite(r_prev)
        && fr_newton_ratio_should_back_off(r / r_prev, lam, r_prev >= tol_acc, polished);
}

/* Newton's step in the exponential regime.  Far from the root of a steep
 * exponential residual, f = A E^(c x) + B with |A E^(c x)| >> |B|, the Newton
 * step f/f' is ~1/c whatever the distance to the root: Exp[1000 x] - 2 from
 * x = 1 crept 0.001 per iteration and ended 100 iterations later at 0.9 with
 * ::cvmit, the root being 0.000693.  That is the regime where Newton's map
 * x - f/f' has derivative f f''/f'^2 ~ 1 and so barely contracts.
 *
 * Here the three-parameter model f = A E^(c x) + B is fitted to f and f' at
 * the last two Newton points and its root is taken instead.  With h the last
 * step, rd = f'_k/f'_{k-1}, q = (f_k - f_{k-1})/(f'_k - f'_{k-1}) and
 * s = f_k/f'_k (all ratios, so they are doubles even when f overflows one):
 *     c = Log[rd]/h,  and the fit is exponential iff q c == 1;
 *     B/f'_k = s - 1/c, so the model root is x_k + Log[t]/c, t = 1 - c s.
 * It is used only when the fit holds to 1% and t < 0.1 (Newton would advance
 * less than half as far): a quadratically converging Newton has c s -> 0, never
 * near 1, so ordinary problems take exactly the iterates they took before.
 * When t is below the resolution of the doubles (B lost to cancellation in f),
 * the model root is only known to lie beyond Log[FR_EXP_TFLOOR]/c, and that
 * much is taken: it stays on the near side of the root, where the exponential
 * still dominates.  A model with no root (t < 0: B has the sign of A E^(c x))
 * keeps the Newton step.  Writes the step in Newton's convention (x -= step);
 * the caller's line search applies to it as to any Newton step. */
#define FR_EXP_TFLOOR 1e-12
static bool fr_exp_regime_step(double h, double rd, double q, double s,
                               double* step_out) {
    if (!(h != 0.0 && isfinite(h) && rd > 0.0 && rd != 1.0 && isfinite(rd)
          && isfinite(q) && isfinite(s) && s != 0.0))
        return false;
    double c = log(rd) / h;
    if (!isfinite(c) || c == 0.0 || fabs(q * c - 1.0) > 1e-2) return false;
    double t = 1.0 - c * s;
    if (!(t < 0.1) || t < -FR_EXP_TFLOOR) return false;
    double step = -log(fmax(t, FR_EXP_TFLOOR)) / c;
    if (!isfinite(step) || step * s <= 0.0 || fabs(step) <= 2.0 * fabs(s)) return false;
    *step_out = step;
    return true;
}

/* Returns NULL on failure (NaN, non-numeric eval, MaxIterations with
 * no fallback). On success, returns a fresh EXPR_REAL. */
static Expr* fr_run_newton_real(Expr* f, Expr* df,
                                FrVarBind* bind, double x0,
                                const FrOpts* opts) {
    double x = x0;
    double resid = INFINITY;    /* last |f(x)|, the goal-shortfall error estimate */
    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    int polished = -1;          /* < 0: the step test has not passed yet */
    double prev_step = INFINITY;
    double x_prev = x, last_step = 0.0;   /* for backing off a step (below) */
    double lam = 1.0, clip = 1.0;         /* fr_ls_clip, fr_ls_next_lambda */
    bool have_pt = false;                 /* the last Newton point, for */
    double pt_x = 0.0, pt_f = 0.0, pt_d = 0.0;  /* fr_exp_regime_step  */

    /* k counts Newton steps (MaxIterations); line-search trials do not. */
    for (int64_t k = 0; k < opts->max_iter; ) {
        Expr* xv = expr_new_real(x);
        Expr* arr[1] = { xv };
        Expr* fv_expr = fr_eval_with_bindings(f, bind, arr, 1, opts);
        expr_free(xv);
        double fv = 0.0;
        bool ok_f = fv_expr && fr_value_real_d(fv_expr, &fv);
        expr_free(fv_expr);
        bool weak = fr_ls_on(opts) && k > 0 && ok_f &&
            fr_newton_should_back_off(fabs(fv), resid, clip * lam, tol_acc, polished);
        if (k > 0 && fr_ls_on(opts) && (!ok_f || weak)) {
            /* The step left the domain where f is real (a Log or a
             * fractional power of an argument Newton overshot past zero), or
             * did not decrease the residual enough: shorten it from the last
             * good point instead of taking it (fr_ls_next_lambda) -- until it
             * is within the step tolerance, where the iteration stops at the
             * last good point with ::lstol, as the reference does, whichever
             * of the two rejected the last trial. */
            double next = fr_ls_next_lambda(lam, clip, ok_f ? fabs(fv) / resid : NAN);
            double full = fabs(last_step) / lam;
            if (next * full < tol_acc + fabs(x_prev) * tol_prec) {
                fr_warn("lstol", FR_LSTOL_MSG);
                return expr_new_real(x_prev);
            }
            last_step *= next / lam;
            lam = next;
            x = x_prev - last_step;
            prev_step = fabs(last_step);
            continue;
        }
        if (!ok_f) { fr_warn("nlnum", "non-real f during iteration"); return NULL; }
        lam = 1.0;
        k++;
        if (fr_overflowed(fv, opts)) return NULL;
        resid = fabs(fv);
        /* Both tests at x (see above); prev_step is the step that arrived. */
        bool resid_ok = fabs(fv) < tol_acc;
        if (fv == 0.0 || (resid_ok && prev_step < tol_acc + fabs(x) * tol_prec
                          && fr_accept_arrival(prev_step, FR_NOISE_ULPS * DBL_EPSILON * fabs(x),
                                               polished)))
            return expr_new_real(x);

        double dv;
        if (df) {
            xv = expr_new_real(x);
            Expr* arr2[1] = { xv };
            Expr* dv_expr = fr_eval_with_bindings(df, bind, arr2, 1, opts);
            expr_free(xv);
            if (!dv_expr) { fr_warn("nlnum", "could not evaluate derivative"); return NULL; }
            bool ok_d = fr_value_real_d(dv_expr, &dv);
            expr_free(dv_expr);
            if (!ok_d) { fr_warn("nlnum", "non-real derivative"); return NULL; }
        } else if (!fr_fd_deriv_real(f, bind, x, fr_fd_increment(fabs(x), prev_step),
                                     opts, &dv)) {
            fr_warn("nlnum", "could not evaluate finite-difference derivative");
            return NULL;
        }
        if (fr_overflowed(dv, opts)) return NULL;
        if (dv == 0.0) {
            if (polished >= 0 || resid_ok) return expr_new_real(x);   /* keep x */
            /* FindRoot#2: as the reference, FindRoot::jsing and the point
             * reached (it was left unevaluated after "derivative vanished"). */
            Expr* xe = expr_new_real(x);
            fr_warn_jsing(bind, &xe, 1);
            return xe;
        }
        double step = opts->damping * fv / dv;
        if (!isfinite(step)) {
            if (polished >= 0 || resid_ok) return expr_new_real(x);
            fr_warn("noconv", "divergence (non-finite step)"); return NULL;
        }
        if (have_pt && polished < 0 && opts->damping == 1.0 && fr_ls_on(opts)) {
            double es;                    /* the exponential regime (above) */
            if (fr_exp_regime_step(x - pt_x, dv / pt_d, (fv - pt_f) / (dv - pt_d),
                                   step, &es))
                step = es;
        }
        clip = fr_ls_clip(fabs(step), fabs(x));   /* the line search (above) */
        step *= clip;
        have_pt = true;
        pt_x = x; pt_f = fv; pt_d = dv;
        x_prev = x;
        last_step = step;
        x -= step;
        if (opts->step_monitor) {
            Expr* xv_new = expr_new_real(x);
            fr_fire_step_monitor(opts, bind, xv_new);
            expr_free(xv_new);
        }

        double astep = fabs(step);
        if (polished >= 0) {
            polished++;
            if (fr_polish_done(astep, prev_step, FR_NOISE_ULPS * DBL_EPSILON * fabs(x),
                               polished))
                return expr_new_real(x);
        } else if (astep < tol_acc + fabs(x) * tol_prec) {
            polished = 0;                         /* step test passed: polish */
        }
        prev_step = astep;
    }
    if (polished >= 0) return expr_new_real(x);   /* the step test had passed */
    fr_warn("cvmit", "failed to converge within %lld iterations",
            (long long)opts->max_iter);
    fr_warn_goal(opts, resid, fabs(x));
    return expr_new_real(x);
}

/* ------------------------------------------------------------------ *
 *  Machine-precision scalar Newton (complex)                          *
 * ------------------------------------------------------------------ */

static Expr* fr_run_newton_complex(Expr* f, Expr* df,
                                   FrVarBind* bind, double complex z0,
                                   const FrOpts* opts) {
    double complex z = z0;
    double resid = INFINITY;    /* last |f(z)|, the goal-shortfall error estimate */
    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    int polished = -1;          /* see fr_polish_done */
    double prev_step = INFINITY;
    double complex z_prev = z, last_step = 0.0;   /* for backing off a step */
    double lam = 1.0, clip = 1.0;      /* fr_ls_clip, fr_ls_next_lambda */

    /* k counts Newton steps (MaxIterations); line-search trials do not. */
    for (int64_t k = 0; k < opts->max_iter; ) {
        Expr* zv = fr_expr_from_complex_d(z);
        Expr* arr[1] = { zv };
        Expr* fv_expr = fr_eval_with_bindings(f, bind, arr, 1, opts);
        expr_free(zv);
        double complex fv = 0.0;
        bool ok_f = fv_expr && fr_expr_to_complex(fv_expr, &fv);
        expr_free(fv_expr);
        /* The line search of the real iteration (fr_newton_should_back_off):
         * a step to where f is not a number (Zeta's ComplexInfinity far out),
         * or one that made |f| worse, is shortened from the last good point
         * (fr_ls_next_lambda) until it is within the step tolerance. */
        bool weak = fr_ls_on(opts) && k > 0 && ok_f &&
            fr_newton_should_back_off(cabs(fv), resid, clip * lam, tol_acc, polished);
        if (k > 0 && fr_ls_on(opts) && (!ok_f || weak)) {
            double next = fr_ls_next_lambda(lam, clip, ok_f ? cabs(fv) / resid : NAN);
            double full = cabs(last_step) / lam;
            if (next * full < tol_acc + cabs(z_prev) * tol_prec) {
                fr_warn("lstol", FR_LSTOL_MSG);
                return fr_expr_from_complex_d(z_prev);
            }
            last_step *= next / lam;
            lam = next;
            z = z_prev - last_step;
            prev_step = cabs(last_step);
            continue;
        }
        if (!ok_f) { fr_warn("nlnum", "non-numeric value"); return NULL; }
        lam = 1.0;
        k++;
        resid = cabs(fv);
        bool resid_ok = cabs(fv) < tol_acc;       /* both tests, as in the real case */
        if (fv == 0.0 || (resid_ok && prev_step < tol_acc + cabs(z) * tol_prec
                          && fr_accept_arrival(prev_step, FR_NOISE_ULPS * DBL_EPSILON * cabs(z),
                                               polished)))
            return fr_expr_from_complex_d(z);

        double complex dv;
        if (df) {
            zv = fr_expr_from_complex_d(z);
            Expr* arr2[1] = { zv };
            Expr* dv_expr = fr_eval_with_bindings(df, bind, arr2, 1, opts);
            expr_free(zv);
            if (!dv_expr) { fr_warn("nlnum", "could not evaluate derivative"); return NULL; }
            bool ok_d = fr_expr_to_complex(dv_expr, &dv);
            expr_free(dv_expr);
            if (!ok_d) { fr_warn("nlnum", "non-numeric derivative"); return NULL; }
        } else if (!fr_fd_deriv_complex(f, bind, z, fr_fd_increment(cabs(z), prev_step),
                                        opts, &dv)) {
            fr_warn("nlnum", "could not evaluate finite-difference derivative");
            return NULL;
        }
        if (dv == 0.0) {
            if (polished >= 0 || resid_ok) return fr_expr_from_complex_d(z);
            /* as the real iteration: ::jsing and the point reached */
            Expr* ze = fr_expr_from_complex_d(z);
            fr_warn_jsing(bind, &ze, 1);
            return ze;
        }
        double complex step = opts->damping * fv / dv;
        if (!isfinite(creal(step)) || !isfinite(cimag(step))) {
            if (polished >= 0 || resid_ok) return fr_expr_from_complex_d(z);
            fr_warn("noconv", "divergence (non-finite step)");
            return NULL;
        }
        clip = fr_ls_clip(cabs(step), cabs(z));   /* the line search */
        step *= clip;
        z_prev = z;
        last_step = step;
        z -= step;
        double abs_step = cabs(step);
        if (opts->step_monitor) {
            Expr* zv_new = fr_expr_from_complex_d(z);
            fr_fire_step_monitor(opts, bind, zv_new);
            expr_free(zv_new);
        }

        if (polished >= 0) {
            polished++;
            if (fr_polish_done(abs_step, prev_step, FR_NOISE_ULPS * DBL_EPSILON * cabs(z),
                               polished))
                return fr_expr_from_complex_d(z);
        } else if (abs_step < tol_acc + cabs(z) * tol_prec) {
            polished = 0;
        }
        prev_step = abs_step;
    }
    if (polished >= 0) return fr_expr_from_complex_d(z);
    fr_warn("cvmit", "failed to converge within %lld iterations",
            (long long)opts->max_iter);
    fr_warn_goal(opts, resid, cabs(z));
    return fr_expr_from_complex_d(z);
}

/* ------------------------------------------------------------------ *
 *  Affine-covariant Newton (machine precision, scalar)                *
 * ------------------------------------------------------------------ */

/* f at the machine point z: a complex value, or (real_only) a real one --
 * round-off imaginary parts read as real (fr_value_real_d). */
static bool fr_acn_eval(Expr* f, FrVarBind* bind, double complex z, bool real_only,
                        const FrOpts* opts, double complex* out) {
    Expr* a[1] = { real_only ? expr_new_real(creal(z)) : fr_expr_from_complex_d(z) };
    Expr* e = fr_eval_with_bindings(f, bind, a, 1, opts);
    expr_free(a[0]);
    bool ok;
    if (real_only) {
        double v;
        ok = e && fr_value_real_d(e, &v);
        *out = ok ? v : 0.0;
    } else {
        ok = e && fr_expr_to_complex(e, out);
    }
    expr_free(e);
    return ok;      /* a non-finite value is an MPFR one beyond the double range */
}

static bool fr_c_finite(double complex v) { return isfinite(creal(v)) && isfinite(cimag(v)); }

/* Method -> "AffineCovariantNewton" for one equation: the iteration of
 * fr_run_acn_system_real (see there for the damping strategy) with the 1 x 1
 * Jacobian f'(z), so the simplified correction at a trial is f(trial)/f'(z),
 * in double complex arithmetic (a real start stays real: a trial where f has
 * no real value is halved).  The derivative is the symbolic one, or a central
 * difference.  Converged when the residual is within the AccuracyGoal and the
 * step that arrived within the goals (or in the noise of z); the simplified
 * correction there is applied too -- the free last step of NLEQ-ERR. */
static Expr* fr_run_acn_scalar(Expr* f, Expr* df, FrVarBind* bind,
                               double complex z0, bool real_only, const FrOpts* opts) {
#define FR_ACN_OUT(v) (real_only ? expr_new_real(creal(v)) : fr_expr_from_complex_d(v))
    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    double complex z = z0, fv, ft = 0.0, dxb = 0.0, dxb_prev = 0.0;
    double prev_step = INFINITY, lam_prev = 1.0, ndx_prev = 0.0, ndxb_prev = 0.0;
    bool have_prev = false;
    if (!fr_acn_eval(f, bind, z, real_only, opts, &fv)) {
        fr_warn("nlnum", "non-real f at the start point");
        return NULL;
    }
    /* outside the double range: the entry point reruns in MPFR (fr_overflowed) */
    if (fr_overflowed(fr_c_finite(fv) ? 0.0 : INFINITY, opts)) return NULL;
    if (fv == 0.0) return FR_ACN_OUT(z);
    for (int64_t k = 0; k < opts->max_iter; k++) {
        double complex dv;
        if (df) {
            Expr* a[1] = { FR_ACN_OUT(z) };
            Expr* de = fr_eval_with_bindings(df, bind, a, 1, opts);
            expr_free(a[0]);
            double dr;
            bool ok_d = de && (real_only ? fr_value_real_d(de, &dr) : fr_expr_to_complex(de, &dv));
            if (ok_d && real_only) dv = dr;
            expr_free(de);
            if (!ok_d) { fr_warn("nlnum", "non-numeric derivative"); return NULL; }
        } else {
            double h = fr_fd_increment(cabs(z), prev_step);
            bool ok_d;
            if (real_only) {
                double dr;
                ok_d = fr_fd_deriv_real(f, bind, creal(z), h, opts, &dr);
                dv = dr;
            } else {
                ok_d = fr_fd_deriv_complex(f, bind, z, h, opts, &dv);
            }
            if (!ok_d) {
                fr_warn("nlnum", "could not evaluate finite-difference derivative");
                return NULL;
            }
        }
        if (fr_overflowed(fr_c_finite(dv) ? 0.0 : INFINITY, opts)) return NULL;
        if (dv == 0.0) {
            if (cabs(fv) < tol_acc) return FR_ACN_OUT(z);
            Expr* ze = FR_ACN_OUT(z);
            fr_warn_jsing(bind, &ze, 1);
            return ze;
        }
        double complex dx = opts->damping * fv / dv;       /* z - lam dx */
        double ndx = cabs(dx);
        if (!isfinite(ndx)) { fr_warn("noconv", "divergence (non-finite step)"); return NULL; }
        /* Newton's maximum step bounds lam (fr_run_acn_system_real) */
        double lam_max = fr_ls_clip(ndx, cabs(z));
        double lam_floor = opts->acn_lambda_min * lam_max;
        double lam = opts->acn_lambda0;
        if (have_prev) {
            double den = cabs(dxb_prev - dx) * ndx;
            double mu = den > 0.0 ? ndx_prev * ndxb_prev * lam_prev / den : INFINITY;
            lam = mu < 1.0 ? mu : 1.0;
        }
        if (lam > lam_max) lam = lam_max;
        if (lam < lam_floor) lam = lam_floor;
        bool retried_up = false;
        double complex zt;
        for (;;) {
            zt = z - lam * dx;
            double lam_new;
            if (!fr_acn_eval(f, bind, zt, real_only, opts, &ft) || !fr_c_finite(ft)) {
                lam_new = 0.5 * lam;          /* no value there, or an overflow */
            } else {
                dxb = ft / dv;
                double theta = cabs(dxb) / ndx;
                double nw = cabs(dxb - (1.0 - lam) * dx);
                double mu = nw > 0.0 ? 0.5 * ndx * lam * lam / nw : INFINITY;
                bool tiny = cabs(ft) < tol_acc
                         || lam * ndx <= FR_NOISE_ULPS * DBL_EPSILON * cabs(z);
                if (theta <= 1.0 - 0.25 * lam || tiny) {
                    double up = mu < lam_max ? mu : lam_max;
                    if (!retried_up && lam < lam_max && up >= 4.0 * lam && !tiny) {
                        retried_up = true;
                        lam = up;
                        continue;
                    }
                    break;                                   /* accepted */
                }
                lam_new = mu < 0.5 * lam ? mu : 0.5 * lam;
                if (!(lam_new >= FR_ACN_FCBND * lam)) lam_new = FR_ACN_FCBND * lam;
            }
            if (!(lam_new >= lam_floor)) {
                fr_warn("lstol", FR_LSTOL_MSG);
                return FR_ACN_OUT(z);
            }
            lam = lam_new;
        }
        double step = lam * ndx;
        z = zt; fv = ft;
        dxb_prev = dxb; have_prev = true;
        lam_prev = lam; ndx_prev = ndx; ndxb_prev = cabs(dxb);
        if (opts->step_monitor) {
            Expr* zn = FR_ACN_OUT(z);
            fr_fire_step_monitor(opts, bind, zn);
            expr_free(zn);
        }
        if (fv == 0.0) return FR_ACN_OUT(z);
        double noise = FR_NOISE_ULPS * DBL_EPSILON * cabs(z);
        if ((cabs(fv) < tol_acc && step < tol_acc + cabs(z) * tol_prec) || step <= noise) {
            if (lam == 1.0 && isfinite(cabs(dxb))) z -= dxb;   /* the free last step */
            return FR_ACN_OUT(z);
        }
        prev_step = step;
    }
    fr_warn("cvmit", "failed to converge within %lld iterations",
            (long long)opts->max_iter);
    fr_warn_goal(opts, cabs(fv), cabs(z));
    return FR_ACN_OUT(z);
#undef FR_ACN_OUT
}

/* ------------------------------------------------------------------ *
 *  Brent's method (machine-precision real)                            *
 * ------------------------------------------------------------------ */

/* Evaluate f at the machine point x into *out.  False (after a message, or
 * after recording an overflow for escalation) when the value is not a finite
 * real double. */
static bool fr_eval_real_d(Expr* f, FrVarBind* bind, double x,
                           const FrOpts* opts, double* out) {
    Expr* a[1] = { expr_new_real(x) };
    Expr* e = fr_eval_with_bindings(f, bind, a, 1, opts);
    expr_free(a[0]);
    bool ok = e && fr_expr_to_double_real(e, out);
    expr_free(e);
    if (!ok) { fr_warn("nlnum", "non-real f during iteration"); return false; }
    return !fr_overflowed(*out, opts);
}

/* Brent's method in doubles from a bracket [a, b] with fa, fb already
 * evaluated and of opposite signs: the machine twin of fr_brent_mpfr_core,
 * with the same steps and the same stopping rules (see there), the working
 * precision's resolution being DBL_EPSILON.  `iters` caps the evaluations. */
static Expr* fr_brent_real_core(Expr* f, FrVarBind* bind,
                                double a, double fa, double b, double fb,
                                int64_t iters, const FrOpts* opts) {
    double tol_acc  = isinf(opts->acc_goal_digits)  ? 0.0 : pow(10.0, -opts->acc_goal_digits);
    double tol_prec = isinf(opts->prec_goal_digits) ? 0.0 : pow(10.0, -opts->prec_goal_digits);
    double c = b, fc = fb, d = b - a, e = d;
    for (int64_t k = 0; ; k++) {
        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
            c = a; fc = fa; d = b - a; e = d;
        }
        if (fabs(fc) < fabs(fb)) {
            a = b; fa = fb; b = c; fb = fc; c = a; fc = fa;
        }
        double goal = tol_acc + fabs(b) * tol_prec;
        double tol1 = 2.0 * DBL_EPSILON * fabs(b);
        double xm = 0.5 * (c - b);
        /* The bracket-width goal stops only with the residual goal met too
         * (see fr_brent_mpfr_core); the resolution test always stops. */
        if (fb == 0.0 || fabs(xm) <= tol1
            || (fabs(xm) <= tol1 + 0.5 * goal && fabs(fb) <= tol_acc))
            return expr_new_real(b);
        if (k >= iters) {
            fr_warn("cvmit", "failed to converge within %lld iterations",
                    (long long)opts->max_iter);
            fr_warn_goal(opts, 2.0 * fabs(xm), fabs(b));
            return expr_new_real(b);
        }
        bool interpolate = false;
        if (fabs(e) >= tol1 && fabs(fa) > fabs(fb)) {
            double p, q, r, sr = fb / fa;
            if (a == c) {                                   /* secant            */
                p = 2.0 * xm * sr;
                q = 1.0 - sr;
            } else {                                        /* inverse quadratic */
                q = fa / fc;
                r = fb / fc;
                p = sr * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (sr - 1.0);
            }
            if (p > 0.0) q = -q;
            p = fabs(p);
            double min1 = 3.0 * xm * q - fabs(tol1 * q), min2 = fabs(e * q);
            if (2.0 * p < (min1 < min2 ? min1 : min2) && q != 0.0) {
                e = d;
                d = p / q;
                interpolate = true;
            }
        }
        if (!interpolate) { d = xm; e = d; }                /* bisection         */
        bool final_step = interpolate && fabs(d) <= goal && fabs(fb) <= tol_acc;
        a = b; fa = fb;
        if (fabs(d) > tol1) b += d;
        else                b += (xm > 0.0 ? tol1 : -tol1);
        if (!fr_eval_real_d(f, bind, b, opts, &fb)) return NULL;
        if (final_step) return expr_new_real(b);
        fr_fire_monitor(opts->step_monitor);
    }
}

static Expr* fr_run_brent_real(Expr* f, FrVarBind* bind,
                               double xa, double xb, const FrOpts* opts) {
    double fa, fb;
    if (!fr_eval_real_d(f, bind, xa, opts, &fa)
        || !fr_eval_real_d(f, bind, xb, opts, &fb)) return NULL;
    if (fa * fb > 0.0) {
        fr_warn("bbrac", FR_BBRAC_MSG);
        return NULL;
    }
    return fr_brent_real_core(f, bind, xa, fa, xb, fb, opts->max_iter, opts);
}

/* ------------------------------------------------------------------ *
 *  Secant (machine-precision real)                                    *
 * ------------------------------------------------------------------ */

/* The secant iteration, safeguarded by bracketing exactly as the MPFR one
 * (fr_run_secant_mpfr_real): a sign change between consecutive iterates hands
 * the bracket to Brent's method. */
static Expr* fr_run_secant_real(Expr* f, FrVarBind* bind,
                                double x0, double x1,
                                const FrOpts* opts) {
    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    double xa = x0, xb = x1;
    double resid = INFINITY;    /* last |f(xb)|, the goal-shortfall error estimate */
    Expr* xv0 = expr_new_real(xa);
    Expr* a0[1] = { xv0 };
    Expr* fa_e = fr_eval_with_bindings(f, bind, a0, 1, opts);
    expr_free(xv0);
    double fa = 0.0;
    if (!fa_e || !fr_expr_to_double_real(fa_e, &fa)) {
        expr_free(fa_e); fr_warn("nlnum", "non-real f at start point"); return NULL;
    }
    expr_free(fa_e);
    if (fr_overflowed(fa, opts)) return NULL;
    if (fa == 0.0) return expr_new_real(xa);

    for (int64_t k = 0; k < opts->max_iter; k++) {
        Expr* xv = expr_new_real(xb);
        Expr* a1[1] = { xv };
        Expr* fb_e = fr_eval_with_bindings(f, bind, a1, 1, opts);
        expr_free(xv);
        double fb;
        if (!fb_e || !fr_expr_to_double_real(fb_e, &fb)) {
            expr_free(fb_e); fr_warn("nlnum", "non-real f during iteration"); return NULL;
        }
        expr_free(fb_e);
        if (fr_overflowed(fb, opts)) return NULL;
        resid = fabs(fb);
        if (fb == 0.0) return expr_new_real(xb);
        /* Bracketed (see fr_run_secant_mpfr_real): continue by Brent. */
        if ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0))
            return fr_brent_real_core(f, bind, xa, fa, xb, fb, opts->max_iter - k, opts);
        double denom = fb - fa;
        if (denom == 0.0) {
            if (xa == xb) return expr_new_real(xb);
            fr_warn("noconv", "secant denominator vanished");
            return NULL;
        }
        double step = opts->damping * fb * (xb - xa) / denom;
        if (!isfinite(step)) { fr_warn("noconv", "divergence (non-finite step)"); return NULL; }
        xa = xb;
        fa = fb;
        xb -= step;
        fr_fire_monitor(opts->step_monitor);

        bool acc_ok  = (fabs(fb) < tol_acc) && (fabs(step) < tol_acc);
        bool prec_ok = (fabs(step) < (fabs(xb) + 1e-300) * tol_prec);
        if (acc_ok || prec_ok) return expr_new_real(xb);
    }
    fr_warn("cvmit", "failed to converge within %lld iterations",
            (long long)opts->max_iter);
    fr_warn_goal(opts, resid, fabs(xb));
    return expr_new_real(xb);
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  Newton at arbitrary precision (real)                               *
 * ------------------------------------------------------------------ */

static Expr* fr_run_newton_mpfr_real(Expr* f, Expr* df,
                                     FrVarBind* bind, Expr* x0_expr,
                                     const FrOpts* opts) {
    long bits = opts->wp_bits;
    mpfr_t x, fv, dv, step, tmp, tol_acc, tol_prec;
    mpfr_init2(x, bits);
    mpfr_init2(fv, bits);
    mpfr_init2(dv, bits);
    mpfr_init2(step, bits);
    mpfr_init2(tmp, bits);
    mpfr_init2(tol_acc, bits);
    mpfr_init2(tol_prec, bits);
    if (isinf(opts->acc_goal_digits)) {
        mpfr_set_zero(tol_acc, +1);
    } else {
        mpfr_set_ui(tol_acc, 10, MPFR_RNDN);
        mpfr_pow_si(tol_acc, tol_acc, -(long)opts->acc_goal_digits, MPFR_RNDN);
    }
    if (isinf(opts->prec_goal_digits)) {
        mpfr_set_zero(tol_prec, +1);
    } else {
        mpfr_set_ui(tol_prec, 10, MPFR_RNDN);
        mpfr_pow_si(tol_prec, tol_prec, -(long)opts->prec_goal_digits, MPFR_RNDN);
    }

    bool inexact_dummy;
    mpfr_t im_dummy;
    mpfr_init2(im_dummy, bits);
    if (!get_approx_mpfr(x0_expr, x, im_dummy, &inexact_dummy)) {
        mpfr_clears(x, fv, dv, step, tmp, tol_acc, tol_prec, im_dummy, (mpfr_ptr)0);
        fr_warn("nlnum", "could not extract MPFR start value"); return NULL;
    }
    mpfr_clear(im_dummy);

    Expr* result = NULL;
    bool converged = false;
    double resid = INFINITY;    /* last |f(x)|, the goal-shortfall error estimate */
    int polished = -1;          /* see fr_polish_done */
    mpfr_t prev_step;
    mpfr_init2(prev_step, bits);
    mpfr_set_inf(prev_step, +1);

    /* An escalated solve (the machine run overflowed) is by construction one
     * where f takes extreme values, and there an automatic symbolic derivative
     * is often numerically useless: D[LaguerreL[1000, x], x] is the expanded
     * degree-999 power-basis polynomial, whose terms near x = 4000 reach 1e1120
     * while their sum is 1e867 -- 250 digits of cancellation.  Check it once
     * against a central difference at the start point and use the difference
     * quotient throughout when the two disagree. */
    if (opts->escalated && df && !opts->jacobian) {
        mpfr_t fd;
        mpfr_init2(fd, bits);
        bool fd_ok = fr_fd_deriv_mpfr_real(f, bind, x, opts, bits, fd);
        bool sym_ok = false;
        if (fd_ok) {
            Expr* xv = expr_new_mpfr_copy(x);
            Expr* a1[1] = { xv };
            Expr* dv_e = fr_eval_with_bindings(df, bind, a1, 1, opts);
            expr_free(xv);
            mpfr_t im_d;
            mpfr_init2(im_d, bits);
            if (dv_e && get_approx_mpfr(dv_e, dv, im_d, &inexact_dummy)
                && mpfr_zero_p(im_d) && mpfr_number_p(dv)) {
                mpfr_sub(tmp, dv, fd, MPFR_RNDN);       /* |sym - fd| <= 1e-6 |fd| */
                mpfr_abs(tmp, tmp, MPFR_RNDN);
                mpfr_abs(step, fd, MPFR_RNDN);
                mpfr_mul_d(step, step, 1e-6, MPFR_RNDN);
                sym_ok = mpfr_cmp(tmp, step) <= 0;
            }
            mpfr_clear(im_d);
            expr_free(dv_e);
        }
        mpfr_clear(fd);
        if (fd_ok && !sym_ok) df = NULL;
    }

    mpfr_t x_prev, last_step;          /* backing off a step: see the machine twin */
    mpfr_t resid_m;                    /* |f| at the last good point, for the */
    mpfr_inits2(bits, x_prev, last_step, resid_m, (mpfr_ptr)0);  /* line search */
    mpfr_set_inf(resid_m, +1);
    mpfr_set(x_prev, x, MPFR_RNDN);
    mpfr_set_zero(last_step, +1);
    double lam = 1.0, clip = 1.0;      /* fr_ls_clip, fr_ls_next_lambda */
    bool have_pt = false;              /* the last Newton point: fr_exp_regime_step */
    mpfr_t pt_x, pt_f, pt_d;
    mpfr_inits2(bits, pt_x, pt_f, pt_d, (mpfr_ptr)0);
    /* k counts Newton steps (MaxIterations); line-search trials do not. */
    for (int64_t k = 0; k < opts->max_iter; ) {
        Expr* xv = expr_new_mpfr_copy(x);
        Expr* a0[1] = { xv };
        Expr* fv_e = fr_eval_with_bindings(f, bind, a0, 1, opts);
        expr_free(xv);
        bool ok_f = fr_value_real_m(fv_e, bits, fv);
        expr_free(fv_e);
        /* The machine twin's line search (fr_newton_should_back_off,
         * fr_ls_next_lambda), on the ratio of the residuals, which is a
         * double even when they are not (|f| ~ 10^2000 far from the root). */
        double ratio = NAN;
        if (ok_f) {
            mpfr_abs(tmp, fv, MPFR_RNDN);
            mpfr_div(tmp, tmp, resid_m, MPFR_RNDN);
            ratio = mpfr_get_d(tmp, MPFR_RNDN);
        }
        bool weak = fr_ls_on(opts) && k > 0 && ok_f && mpfr_number_p(resid_m) &&
            fr_newton_ratio_should_back_off(ratio, clip * lam,
                                            mpfr_cmp(resid_m, tol_acc) >= 0, polished);
        if (k > 0 && fr_ls_on(opts) && (!ok_f || weak)) {
            double next = fr_ls_next_lambda(lam, clip, ratio);
            /* tmp = the step tolerance at the last good point, step = the
             * full Newton step times the next fraction */
            mpfr_abs(tmp, x_prev, MPFR_RNDN);
            mpfr_mul(tmp, tmp, tol_prec, MPFR_RNDN);
            mpfr_add(tmp, tmp, tol_acc, MPFR_RNDN);
            mpfr_abs(step, last_step, MPFR_RNDN);
            mpfr_mul_d(step, step, next / lam, MPFR_RNDN);
            if (mpfr_cmp(step, tmp) < 0) {
                fr_warn("lstol", FR_LSTOL_MSG);
                result = expr_new_mpfr_copy(x_prev);
                goto cleanup;
            }
            mpfr_mul_d(last_step, last_step, next / lam, MPFR_RNDN);
            lam = next;
            mpfr_sub(x, x_prev, last_step, MPFR_RNDN);
            mpfr_abs(prev_step, last_step, MPFR_RNDN);
            continue;
        }
        if (!ok_f) {
            fr_warn("nlnum", "non-real f during iteration"); goto cleanup;
        }
        lam = 1.0;
        k++;
        /* Both tests at x (see fr_polish_done); prev_step arrived here. */
        mpfr_abs(tmp, fv, MPFR_RNDN);
        mpfr_set(resid_m, tmp, MPFR_RNDN);
        resid = mpfr_get_d(tmp, MPFR_RNDN);
        bool resid_ok = mpfr_cmp(tmp, tol_acc) < 0;
        if (resid_ok || mpfr_zero_p(fv)) {
            mpfr_abs(step, x, MPFR_RNDN);
            mpfr_mul(step, step, tol_prec, MPFR_RNDN);
            mpfr_add(step, step, tol_acc, MPFR_RNDN);       /* step tolerance */
            if (mpfr_zero_p(fv) || mpfr_cmp(prev_step, step) < 0) {
                result = expr_new_mpfr_copy(x);
                converged = true;
                break;
            }
        }

        if (df) {
            xv = expr_new_mpfr_copy(x);
            Expr* a1[1] = { xv };
            Expr* dv_e = fr_eval_with_bindings(df, bind, a1, 1, opts);
            expr_free(xv);
            if (!dv_e) {
                fr_warn("nlnum", "could not evaluate derivative at MPFR precision");
                goto cleanup;
            }
            mpfr_t im_d;
            mpfr_init2(im_d, bits);
            bool ok_d = get_approx_mpfr(dv_e, dv, im_d, &inexact_dummy);
            bool dim_zero = mpfr_zero_p(im_d);
            mpfr_clear(im_d);
            expr_free(dv_e);
            if (!ok_d || !dim_zero) {
                fr_warn("nlnum", "non-real derivative during iteration"); goto cleanup;
            }
        } else if (!fr_fd_deriv_mpfr_real(f, bind, x, opts, bits, dv)) {
            fr_warn("nlnum", "could not evaluate finite-difference derivative");
            goto cleanup;
        }
        if (mpfr_zero_p(dv)) {
            if (polished >= 0 || resid_ok) {
                result = expr_new_mpfr_copy(x); converged = true; break;
            }
            result = expr_new_mpfr_copy(x);       /* ::jsing and the point */
            fr_warn_jsing(bind, &result, 1);
            goto cleanup;
        }
        mpfr_div(step, fv, dv, MPFR_RNDN);
        mpfr_mul_d(step, step, opts->damping, MPFR_RNDN);
        if (mpfr_nan_p(step) || mpfr_inf_p(step)) {
            if (polished >= 0 || resid_ok) {
                result = expr_new_mpfr_copy(x); converged = true; break;
            }
            fr_warn("noconv", "divergence (non-finite step)"); goto cleanup;
        }
        if (have_pt && polished < 0 && opts->damping == 1.0 && fr_ls_on(opts)) {
            /* The exponential regime (fr_exp_regime_step), on ratios that are
             * doubles even where f is not (E^1000 near x = 1). */
            mpfr_sub(tmp, x, pt_x, MPFR_RNDN);
            double h = mpfr_get_d(tmp, MPFR_RNDN);
            mpfr_div(tmp, dv, pt_d, MPFR_RNDN);
            double rd = mpfr_get_d(tmp, MPFR_RNDN);
            mpfr_sub(tmp, fv, pt_f, MPFR_RNDN);
            mpfr_sub(pt_x, dv, pt_d, MPFR_RNDN);          /* pt_x is reset below */
            mpfr_div(tmp, tmp, pt_x, MPFR_RNDN);
            double q = mpfr_get_d(tmp, MPFR_RNDN);
            double es;
            if (fr_exp_regime_step(h, rd, q, mpfr_get_d(step, MPFR_RNDN), &es))
                mpfr_set_d(step, es, MPFR_RNDN);
        }
        {   /* the line search's step clip (fr_ls_clip) */
            mpfr_t sl, xl;
            mpfr_inits2(bits, sl, xl, (mpfr_ptr)0);
            mpfr_abs(sl, step, MPFR_RNDN);
            mpfr_abs(xl, x, MPFR_RNDN);
            clip = fr_ls_clip_m(tmp, sl, xl);
            mpfr_mul(step, step, tmp, MPFR_RNDN);
            mpfr_clears(sl, xl, (mpfr_ptr)0);
        }
        have_pt = true;
        mpfr_set(pt_x, x, MPFR_RNDN);
        mpfr_set(pt_f, fv, MPFR_RNDN);
        mpfr_set(pt_d, dv, MPFR_RNDN);
        mpfr_set(x_prev, x, MPFR_RNDN);
        mpfr_set(last_step, step, MPFR_RNDN);
        mpfr_sub(x, x, step, MPFR_RNDN);
        mpfr_abs(tmp, step, MPFR_RNDN);
        mpfr_t scale; mpfr_init2(scale, bits);
        mpfr_abs(scale, x, MPFR_RNDN);
        bool stop = false;
        if (polished >= 0) {
            /* fr_polish_done in MPFR: at the resolution, stalled, or capped. */
            /* 16 ulps of x -- of the double it is returned as, for an escalated
             * machine solve: bits beyond 53 are rounded away. */
            polished++;
            mpfr_mul_2si(scale, scale, 4 - (opts->escalated ? 53 : bits), MPFR_RNDN);
            mpfr_mul_2si(prev_step, prev_step, -1, MPFR_RNDN);    /* prev / 2     */
            stop = mpfr_cmp(tmp, scale) <= 0 || mpfr_cmp(tmp, prev_step) > 0
                   || polished >= FR_POLISH_MAX;
        } else {
            mpfr_mul(scale, scale, tol_prec, MPFR_RNDN);
            mpfr_add(scale, scale, tol_acc, MPFR_RNDN);
            if (mpfr_cmp(tmp, scale) < 0) polished = 0;          /* step test: polish */
        }
        mpfr_set(prev_step, tmp, MPFR_RNDN);
        mpfr_clear(scale);
        if (opts->step_monitor) {
            Expr* xv_new = expr_new_mpfr_copy(x);
            fr_fire_step_monitor(opts, bind, xv_new);
            expr_free(xv_new);
        }
        if (stop) {
            result = expr_new_mpfr_copy(x);
            converged = true;
            break;
        }
    }
    if (!converged && polished >= 0) {             /* the step test had passed */
        result = expr_new_mpfr_copy(x);
        converged = true;
    }
    if (!converged) {
        fr_warn("cvmit", "failed to converge within %lld iterations",
                (long long)opts->max_iter);
        result = expr_new_mpfr_copy(x);
        mpfr_abs(tmp, x, MPFR_RNDN);
        fr_warn_goal(opts, resid, mpfr_get_d(tmp, MPFR_RNDN));
    }
cleanup:
    mpfr_clears(x, fv, dv, step, tmp, tol_acc, tol_prec, prev_step,
                x_prev, last_step, resid_m, pt_x, pt_f, pt_d, (mpfr_ptr)0);
    return result;
}

/* ------------------------------------------------------------------ *
 *  Secant at arbitrary precision (real)                             *
 * ------------------------------------------------------------------ */

/* Set the absolute / relative tolerances 10^-AccuracyGoal, 10^-PrecisionGoal
 * (an Infinity goal disables its criterion: tolerance 0). */
static void fr_mpfr_goal_tols(const FrOpts* opts, mpfr_t tol_acc, mpfr_t tol_prec) {
    if (isinf(opts->acc_goal_digits)) mpfr_set_zero(tol_acc, +1);
    else {
        mpfr_set_ui(tol_acc, 10, MPFR_RNDN);
        mpfr_pow_si(tol_acc, tol_acc, -(long)opts->acc_goal_digits, MPFR_RNDN);
    }
    if (isinf(opts->prec_goal_digits)) mpfr_set_zero(tol_prec, +1);
    else {
        mpfr_set_ui(tol_prec, 10, MPFR_RNDN);
        mpfr_pow_si(tol_prec, tol_prec, -(long)opts->prec_goal_digits, MPFR_RNDN);
    }
}

/* Evaluate f at the real MPFR point x into `out` (pre-init2'd).  False when
 * the value is not a real number. */
static bool fr_eval_mpfr_real(Expr* f, FrVarBind* bind, const mpfr_t x,
                              const FrOpts* opts, long bits, mpfr_t out) {
    Expr* a[1] = { expr_new_mpfr_copy(x) };
    Expr* e = fr_eval_with_bindings(f, bind, a, 1, opts);
    expr_free(a[0]);
    if (!e) return false;
    mpfr_t im;
    mpfr_init2(im, bits);
    bool dummy;
    bool ok = get_approx_mpfr(e, out, im, &dummy) && mpfr_zero_p(im)
              && mpfr_number_p(out);
    mpfr_clear(im);
    expr_free(e);
    return ok;
}

/* Brent's method at the working precision, from a bracket [a, b] whose
 * function values fa, fb (already evaluated) have opposite signs.  The
 * classical algorithm (inverse quadratic interpolation / secant, each step
 * accepted only while it stays inside the bracket and shrinks it fast enough,
 * else bisection), so it can never leave the bracket and always converges to a
 * root inside it.  With tol = 10^-AccuracyGoal + |b| 10^-PrecisionGoal it stops
 *   - when the residual |f(b)| is under 10^-AccuracyGoal and the next
 *     interpolation step is shorter than tol: that final step is taken and the
 *     point it reaches returned.  The iteration is then in its superlinear
 *     phase, so that point is far more accurate than tol (a bracket-width test
 *     alone stops at ~tol: half the working precision under the default
 *     goals);
 *   - when the bracket half-width falls under 2^(1-bits) |b| + tol/2 AND
 *     |f(b)| is under 10^-AccuracyGoal, or under 2^(1-bits) |b| alone (the
 *     working precision's resolution) -- an absolute-only test never
 *     terminates for an AccuracyGoal beyond what the working precision can
 *     resolve at |b|.  The width test alone used to stop a bracket of a
 *     steep function (a root 5e-9 from a log singularity, bracket
 *     [0.0064, 0.0065]) once it was 1e-8 wide, with |f| still ~1: the
 *     absolute tolerance was larger than the root's own scale.
 * `iters` caps the evaluations.  Returns the best iterate, or NULL (with a
 * message) on failure. */
static Expr* fr_brent_mpfr_core(Expr* f, FrVarBind* bind,
                                const mpfr_t a0, const mpfr_t fa0,
                                const mpfr_t b0, const mpfr_t fb0,
                                int64_t iters, const FrOpts* opts) {
    long bits = opts->wp_bits;
    mpfr_t a, b, c, fa, fb, fc, d, e, p, q, r, s, tol1, xm, t1, t2,
           tol_acc, tol_prec, eps, goal;
    mpfr_inits2(bits, a, b, c, fa, fb, fc, d, e, p, q, r, s, tol1, xm, t1, t2,
                tol_acc, tol_prec, eps, goal, (mpfr_ptr)0);
    fr_mpfr_goal_tols(opts, tol_acc, tol_prec);
    mpfr_set_ui_2exp(eps, 1, 1 - bits, MPFR_RNDN);
    mpfr_set(a, a0, MPFR_RNDN);  mpfr_set(fa, fa0, MPFR_RNDN);
    mpfr_set(b, b0, MPFR_RNDN);  mpfr_set(fb, fb0, MPFR_RNDN);
    mpfr_set(c, b, MPFR_RNDN);   mpfr_set(fc, fb, MPFR_RNDN);
    mpfr_sub(d, b, a, MPFR_RNDN); mpfr_set(e, d, MPFR_RNDN);
    Expr* result = NULL;

    for (int64_t k = 0; ; k++) {
        if (mpfr_sgn(fb) * mpfr_sgn(fc) > 0) {          /* re-bracket with a  */
            mpfr_set(c, a, MPFR_RNDN); mpfr_set(fc, fa, MPFR_RNDN);
            mpfr_sub(d, b, a, MPFR_RNDN); mpfr_set(e, d, MPFR_RNDN);
        }
        if (mpfr_cmpabs(fc, fb) < 0) {                  /* b = best iterate   */
            mpfr_set(a, b, MPFR_RNDN); mpfr_set(fa, fb, MPFR_RNDN);
            mpfr_swap(b, c);           mpfr_swap(fb, fc);
            mpfr_set(c, a, MPFR_RNDN); mpfr_set(fc, fa, MPFR_RNDN);
        }
        /* goal = tol_acc + |b| tol_prec.  tol1 = eps |b| is the resolution of
         * the working precision: the shortest step taken and the scale of the
         * interpolation acceptance tests.  It deliberately excludes the goal --
         * a goal-sized minimum step would push the final, superlinearly
         * accurate interpolation step off its target by ~goal. */
        mpfr_abs(t1, b, MPFR_RNDN);
        mpfr_mul(goal, t1, tol_prec, MPFR_RNDN);
        mpfr_add(goal, goal, tol_acc, MPFR_RNDN);
        mpfr_mul(tol1, t1, eps, MPFR_RNDN);
        mpfr_sub(xm, c, b, MPFR_RNDN);
        mpfr_div_2ui(xm, xm, 1, MPFR_RNDN);
        mpfr_div_2ui(t2, goal, 1, MPFR_RNDN);
        mpfr_add(t2, t2, tol1, MPFR_RNDN);               /* tol1 + goal / 2 */
        if (mpfr_zero_p(fb) || mpfr_cmpabs(xm, tol1) <= 0
            || (mpfr_cmpabs(xm, t2) <= 0 && mpfr_cmpabs(fb, tol_acc) <= 0)) {
            result = expr_new_mpfr_copy(b);
            break;
        }
        if (k >= iters) {
            fr_warn("cvmit", "failed to converge within %lld iterations",
                    (long long)opts->max_iter);
            mpfr_abs(t1, b, MPFR_RNDN);
            mpfr_abs(t2, xm, MPFR_RNDN);
            fr_warn_goal(opts, 2.0 * mpfr_get_d(t2, MPFR_RNDN), mpfr_get_d(t1, MPFR_RNDN));
            result = expr_new_mpfr_copy(b);
            break;
        }
        bool interpolate = false;
        if (mpfr_cmpabs(e, tol1) >= 0 && mpfr_cmpabs(fa, fb) > 0) {
            mpfr_div(s, fb, fa, MPFR_RNDN);
            if (mpfr_equal_p(a, c)) {                   /* secant             */
                mpfr_mul(p, xm, s, MPFR_RNDN); mpfr_mul_2ui(p, p, 1, MPFR_RNDN);
                mpfr_ui_sub(q, 1, s, MPFR_RNDN);
            } else {                                    /* inverse quadratic  */
                mpfr_div(q, fa, fc, MPFR_RNDN);
                mpfr_div(r, fb, fc, MPFR_RNDN);
                /* p = s (2 xm q (q - r) - (b - a)(r - 1)) */
                mpfr_sub(t1, q, r, MPFR_RNDN);
                mpfr_mul(t1, t1, q, MPFR_RNDN);
                mpfr_mul(t1, t1, xm, MPFR_RNDN);
                mpfr_mul_2ui(t1, t1, 1, MPFR_RNDN);
                mpfr_sub(t2, b, a, MPFR_RNDN);
                mpfr_sub_ui(p, r, 1, MPFR_RNDN);
                mpfr_mul(t2, t2, p, MPFR_RNDN);
                mpfr_sub(t1, t1, t2, MPFR_RNDN);
                mpfr_mul(p, s, t1, MPFR_RNDN);
                /* q = (q - 1)(r - 1)(s - 1) */
                mpfr_sub_ui(q, q, 1, MPFR_RNDN);
                mpfr_sub_ui(t1, r, 1, MPFR_RNDN);
                mpfr_mul(q, q, t1, MPFR_RNDN);
                mpfr_sub_ui(t1, s, 1, MPFR_RNDN);
                mpfr_mul(q, q, t1, MPFR_RNDN);
            }
            if (mpfr_sgn(p) > 0) mpfr_neg(q, q, MPFR_RNDN);
            mpfr_abs(p, p, MPFR_RNDN);
            /* accept if 2p < min(3 xm q - |tol1 q|, |e q|) */
            mpfr_mul(t1, xm, q, MPFR_RNDN); mpfr_mul_ui(t1, t1, 3, MPFR_RNDN);
            mpfr_mul(t2, tol1, q, MPFR_RNDN); mpfr_abs(t2, t2, MPFR_RNDN);
            mpfr_sub(t1, t1, t2, MPFR_RNDN);
            mpfr_mul(t2, e, q, MPFR_RNDN); mpfr_abs(t2, t2, MPFR_RNDN);
            if (mpfr_cmp(t2, t1) < 0) mpfr_set(t1, t2, MPFR_RNDN);
            mpfr_mul_2ui(t2, p, 1, MPFR_RNDN);
            if (mpfr_cmp(t2, t1) < 0 && !mpfr_zero_p(q)) {
                mpfr_set(e, d, MPFR_RNDN);
                mpfr_div(d, p, q, MPFR_RNDN);
                interpolate = true;
            }
        }
        if (!interpolate) {                              /* bisection          */
            mpfr_set(d, xm, MPFR_RNDN);
            mpfr_set(e, d, MPFR_RNDN);
        }
        bool final_step = interpolate && mpfr_cmpabs(d, goal) <= 0
                          && mpfr_cmpabs(fb, tol_acc) <= 0;
        mpfr_set(a, b, MPFR_RNDN); mpfr_set(fa, fb, MPFR_RNDN);
        if (mpfr_cmpabs(d, tol1) > 0) mpfr_add(b, b, d, MPFR_RNDN);
        else if (mpfr_sgn(xm) > 0)    mpfr_add(b, b, tol1, MPFR_RNDN);
        else                          mpfr_sub(b, b, tol1, MPFR_RNDN);
        if (!fr_eval_mpfr_real(f, bind, b, opts, bits, fb)) {
            fr_warn("nlnum", "non-real f during iteration");
            break;
        }
        if (final_step) { result = expr_new_mpfr_copy(b); break; }
        fr_fire_monitor(opts->step_monitor);
    }
    mpfr_clears(a, b, c, fa, fb, fc, d, e, p, q, r, s, tol1, xm, t1, t2,
                tol_acc, tol_prec, eps, goal, (mpfr_ptr)0);
    return result;
}

/* Method -> "Brent" at the working precision: evaluate the two bracket
 * endpoints and run fr_brent_mpfr_core. */
static Expr* fr_run_brent_mpfr_real(Expr* f, FrVarBind* bind,
                                    Expr* a_expr, Expr* b_expr,
                                    const FrOpts* opts) {
    long bits = opts->wp_bits;
    mpfr_t a, b, fa, fb, im;
    mpfr_inits2(bits, a, b, fa, fb, im, (mpfr_ptr)0);
    bool dummy;
    Expr* result = NULL;
    if (!get_approx_mpfr(a_expr, a, im, &dummy) || !mpfr_zero_p(im)
        || !get_approx_mpfr(b_expr, b, im, &dummy) || !mpfr_zero_p(im)) {
        fr_warn("bbrac", FR_BBRAC_MSG);
    } else if (!fr_eval_mpfr_real(f, bind, a, opts, bits, fa)
               || !fr_eval_mpfr_real(f, bind, b, opts, bits, fb)) {
        fr_warn("nlnum", "non-real f at bracket endpoints");
    } else if (mpfr_sgn(fa) * mpfr_sgn(fb) > 0) {
        fr_warn("bbrac", FR_BBRAC_MSG);
    } else {
        result = fr_brent_mpfr_core(f, bind, a, fa, b, fb, opts->max_iter, opts);
    }
    mpfr_clears(a, b, fa, fb, im, (mpfr_ptr)0);
    return result;
}

/* The secant iteration x_{k+1} = x_k - f_k (x_k - x_{k-1}) / (f_k - f_{k-1}),
 * safeguarded by bracketing: as soon as two consecutive iterates have function
 * values of opposite sign (the two starting values included), a root is known
 * to lie between them and the search continues by Brent's method on that
 * bracket, which cannot leave it.  An unguarded secant step from a bracket can
 * extrapolate across many sign changes and land on a far-away root -- or on
 * none.  Carried entirely in MPFR at the working precision.  Every quantity -- the
 * function values, their difference, the step and the convergence tests --
 * stays an MPFR number: a function whose magnitude leaves the double range
 * (L_1000 is ~1e867 near its largest zero) is handled as any other, where a
 * double intermediate overflows to inf/inf.  Same stopping rule as the
 * machine secant: the residual and the step both under 10^-AccuracyGoal, or
 * the step under |x| 10^-PrecisionGoal. */
static Expr* fr_run_secant_mpfr_real(Expr* f, FrVarBind* bind,
                                     Expr* x0_expr, Expr* x1_expr,
                                     const FrOpts* opts) {
    long bits = opts->wp_bits;
    mpfr_t xa, xb, fa, fb, denom, step, tmp, scale, im, tol_acc, tol_prec;
    mpfr_inits2(bits, xa, xb, fa, fb, denom, step, tmp, scale, im,
                tol_acc, tol_prec, (mpfr_ptr)0);
    fr_mpfr_goal_tols(opts, tol_acc, tol_prec);
    Expr* result = NULL;
    bool dummy;
    double resid = INFINITY;    /* last |f(xb)|, the goal-shortfall error estimate */

    if (!get_approx_mpfr(x0_expr, xa, im, &dummy) || !mpfr_zero_p(im)
        || !get_approx_mpfr(x1_expr, xb, im, &dummy) || !mpfr_zero_p(im)) {
        fr_warn("nlnum", "Secant starting points must be real numbers");
        goto cleanup;
    }
    if (!fr_eval_mpfr_real(f, bind, xa, opts, bits, fa)) {
        fr_warn("nlnum", "non-real f at start point");
        goto cleanup;
    }
    if (mpfr_zero_p(fa)) { result = expr_new_mpfr_copy(xa); goto cleanup; }

    for (int64_t k = 0; k < opts->max_iter; k++) {
        if (!fr_eval_mpfr_real(f, bind, xb, opts, bits, fb)) {
            fr_warn("nlnum", "non-real f during iteration");
            goto cleanup;
        }
        mpfr_abs(tmp, fb, MPFR_RNDN);
        resid = mpfr_get_d(tmp, MPFR_RNDN);
        if (mpfr_zero_p(fb)) { result = expr_new_mpfr_copy(xb); goto cleanup; }
        if (mpfr_sgn(fa) * mpfr_sgn(fb) < 0) {          /* bracketed: Brent */
            result = fr_brent_mpfr_core(f, bind, xa, fa, xb, fb,
                                        opts->max_iter - k, opts);
            goto cleanup;
        }
        mpfr_sub(denom, fb, fa, MPFR_RNDN);
        if (mpfr_zero_p(denom)) {
            /* f_k == f_{k-1}: either the two iterates coincide (converged to
             * the working precision) or the secant is horizontal. */
            if (mpfr_equal_p(xa, xb)) { result = expr_new_mpfr_copy(xb); goto cleanup; }
            fr_warn("noconv", "secant denominator vanished");
            goto cleanup;
        }
        mpfr_sub(step, xb, xa, MPFR_RNDN);
        mpfr_mul(step, step, fb, MPFR_RNDN);
        mpfr_div(step, step, denom, MPFR_RNDN);
        mpfr_mul_d(step, step, opts->damping, MPFR_RNDN);
        if (!mpfr_number_p(step)) {
            fr_warn("noconv", "divergence (non-finite step)");
            goto cleanup;
        }
        mpfr_swap(xa, xb);              /* xa <- x_k                       */
        mpfr_swap(fa, fb);              /* fa <- f_k                       */
        mpfr_sub(xb, xa, step, MPFR_RNDN);
        fr_fire_monitor(opts->step_monitor);

        mpfr_abs(step, step, MPFR_RNDN);
        bool acc_ok = mpfr_cmp(tmp, tol_acc) < 0 && mpfr_cmp(step, tol_acc) < 0;
        mpfr_abs(scale, xb, MPFR_RNDN);
        mpfr_mul(scale, scale, tol_prec, MPFR_RNDN);
        bool prec_ok = mpfr_cmp(step, scale) < 0;
        if (acc_ok || prec_ok) { result = expr_new_mpfr_copy(xb); goto cleanup; }
    }
    fr_warn("cvmit", "failed to converge within %lld iterations",
            (long long)opts->max_iter);
    result = expr_new_mpfr_copy(xb);
    mpfr_abs(tmp, xb, MPFR_RNDN);
    fr_warn_goal(opts, resid, mpfr_get_d(tmp, MPFR_RNDN));
cleanup:
    mpfr_clears(xa, xb, fa, fb, denom, step, tmp, scale, im,
                tol_acc, tol_prec, (mpfr_ptr)0);
    return result;
}

/* ------------------------------------------------------------------ *
 *  Newton at arbitrary precision (complex)                            *
 * ------------------------------------------------------------------ */

/* Compute z = z - damping * fv/dv, where (zr,zi), (fr_,fi), (dr,di)
 * are MPFR real/imag pairs. step_out_(r,i) receive the step magnitude
 * components. Returns false on non-finite or zero-denom. */
static bool fr_mpc_newton_step(mpfr_t zr, mpfr_t zi,
                               const mpfr_t fr_, const mpfr_t fi,
                               const mpfr_t dr, const mpfr_t di,
                               double damping,
                               mpfr_t step_r, mpfr_t step_i, long bits) {
    mpfr_t denom, num_r, num_i, t1, t2;
    mpfr_init2(denom, bits);
    mpfr_init2(num_r, bits);
    mpfr_init2(num_i, bits);
    mpfr_init2(t1, bits);
    mpfr_init2(t2, bits);
    /* denom = dr^2 + di^2 */
    mpfr_mul(t1, dr, dr, MPFR_RNDN);
    mpfr_mul(t2, di, di, MPFR_RNDN);
    mpfr_add(denom, t1, t2, MPFR_RNDN);
    if (mpfr_zero_p(denom)) {
        mpfr_clears(denom, num_r, num_i, t1, t2, (mpfr_ptr)0); return false;
    }
    /* num = f * conj(d) = (fr*dr + fi*di) + i*(fi*dr - fr*di) */
    mpfr_mul(t1, fr_, dr, MPFR_RNDN);
    mpfr_mul(t2, fi, di, MPFR_RNDN);
    mpfr_add(num_r, t1, t2, MPFR_RNDN);
    mpfr_mul(t1, fi, dr, MPFR_RNDN);
    mpfr_mul(t2, fr_, di, MPFR_RNDN);
    mpfr_sub(num_i, t1, t2, MPFR_RNDN);
    /* step = damping * num / denom */
    mpfr_div(step_r, num_r, denom, MPFR_RNDN);
    mpfr_div(step_i, num_i, denom, MPFR_RNDN);
    mpfr_mul_d(step_r, step_r, damping, MPFR_RNDN);
    mpfr_mul_d(step_i, step_i, damping, MPFR_RNDN);
    if (mpfr_nan_p(step_r) || mpfr_inf_p(step_r)
        || mpfr_nan_p(step_i) || mpfr_inf_p(step_i)) {
        mpfr_clears(denom, num_r, num_i, t1, t2, (mpfr_ptr)0); return false;
    }
    mpfr_sub(zr, zr, step_r, MPFR_RNDN);
    mpfr_sub(zi, zi, step_i, MPFR_RNDN);
    mpfr_clears(denom, num_r, num_i, t1, t2, (mpfr_ptr)0);
    return true;
}

static Expr* fr_run_newton_mpfr_complex(Expr* f, Expr* df,
                                        FrVarBind* bind, Expr* z0_expr,
                                        const FrOpts* opts) {
    long bits = opts->wp_bits;
    mpfr_t zr, zi, fr_, fi, dr, di, step_r, step_i, tol_acc, tol_prec, tmp1, tmp2;
    mpfr_init2(zr, bits);     mpfr_init2(zi, bits);
    mpfr_init2(fr_, bits);    mpfr_init2(fi, bits);
    mpfr_init2(dr, bits);     mpfr_init2(di, bits);
    mpfr_init2(step_r, bits); mpfr_init2(step_i, bits);
    mpfr_init2(tol_acc, bits); mpfr_init2(tol_prec, bits);
    mpfr_init2(tmp1, bits);   mpfr_init2(tmp2, bits);
    if (isinf(opts->acc_goal_digits)) {
        mpfr_set_zero(tol_acc, +1);
    } else {
        mpfr_set_ui(tol_acc, 10, MPFR_RNDN);
        mpfr_pow_si(tol_acc, tol_acc, -(long)opts->acc_goal_digits, MPFR_RNDN);
    }
    if (isinf(opts->prec_goal_digits)) {
        mpfr_set_zero(tol_prec, +1);
    } else {
        mpfr_set_ui(tol_prec, 10, MPFR_RNDN);
        mpfr_pow_si(tol_prec, tol_prec, -(long)opts->prec_goal_digits, MPFR_RNDN);
    }

    bool inexact_dummy;
    if (!get_approx_mpfr(z0_expr, zr, zi, &inexact_dummy)) {
        mpfr_clears(zr, zi, fr_, fi, dr, di, step_r, step_i,
                    tol_acc, tol_prec, tmp1, tmp2, (mpfr_ptr)0);
        fr_warn("nlnum", "could not extract MPFR/complex start"); return NULL;
    }
    Expr* result = NULL;
    bool converged = false;
    double resid = INFINITY;    /* last |f(z)|, the goal-shortfall error estimate */
    int polished = -1;          /* see fr_polish_done */
    mpfr_t prev_step, zpr, zpi;        /* zp: the last good point, for backing off */
    mpfr_init2(prev_step, bits);
    mpfr_set_inf(prev_step, +1);
    mpfr_t resid_m;                    /* |f| at zp, for the line search */
    mpfr_inits2(bits, zpr, zpi, resid_m, (mpfr_ptr)0);
    mpfr_set_inf(resid_m, +1);
    mpfr_set(zpr, zr, MPFR_RNDN);
    mpfr_set(zpi, zi, MPFR_RNDN);
    double lam = 1.0, clip = 1.0;      /* fr_ls_clip, fr_ls_next_lambda */

    /* k counts Newton steps (MaxIterations); line-search trials do not. */
    for (int64_t k = 0; k < opts->max_iter; ) {
        Expr* zv = fr_expr_from_complex_mpfr(zr, zi);
        Expr* a0[1] = { zv };
        Expr* fv_e = fr_eval_with_bindings(f, bind, a0, 1, opts);
        expr_free(zv);
        bool ok_f = fv_e && get_approx_mpfr(fv_e, fr_, fi, &inexact_dummy);
        expr_free(fv_e);
        if (ok_f) {                                /* tmp1 = |f| */
            mpfr_mul(tmp1, fr_, fr_, MPFR_RNDN);
            mpfr_mul(tmp2, fi, fi, MPFR_RNDN);
            mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
            mpfr_sqrt(tmp1, tmp1, MPFR_RNDN);
        }
        /* The machine twin's line search (fr_newton_should_back_off,
         * fr_ls_next_lambda): a step to where f is not a number, or one
         * without a sufficient decrease of |f|, is shortened from the last
         * good point (step_r/step_i hold the step that was taken) until it is
         * within the step tolerance. */
        double ratio = NAN;                    /* |f| / |f(zp)|, a double */
        if (ok_f) {
            mpfr_div(tmp2, tmp1, resid_m, MPFR_RNDN);
            ratio = mpfr_get_d(tmp2, MPFR_RNDN);
        }
        bool weak = fr_ls_on(opts) && k > 0 && ok_f && mpfr_number_p(resid_m) &&
            fr_newton_ratio_should_back_off(ratio, clip * lam,
                                            mpfr_cmp(resid_m, tol_acc) >= 0, polished);
        if (k > 0 && fr_ls_on(opts) && (!ok_f || weak)) {
            double next = fr_ls_next_lambda(lam, clip, ratio);
            /* tmp2 = the step tolerance at zp, tmp1 = the next step's length */
            mpfr_hypot(tmp2, zpr, zpi, MPFR_RNDN);
            mpfr_mul(tmp2, tmp2, tol_prec, MPFR_RNDN);
            mpfr_add(tmp2, tmp2, tol_acc, MPFR_RNDN);
            mpfr_hypot(tmp1, step_r, step_i, MPFR_RNDN);
            mpfr_mul_d(tmp1, tmp1, next / lam, MPFR_RNDN);
            if (mpfr_cmp(tmp1, tmp2) < 0) {
                fr_warn("lstol", FR_LSTOL_MSG);
                result = fr_expr_from_complex_mpfr(zpr, zpi);
                goto cleanup;
            }
            mpfr_mul_d(step_r, step_r, next / lam, MPFR_RNDN);
            mpfr_mul_d(step_i, step_i, next / lam, MPFR_RNDN);
            lam = next;
            mpfr_sub(zr, zpr, step_r, MPFR_RNDN);
            mpfr_sub(zi, zpi, step_i, MPFR_RNDN);
            mpfr_abs(prev_step, tmp1, MPFR_RNDN);
            continue;
        }
        if (!ok_f) {
            fr_warn("nlnum", "non-numeric f during iteration"); goto cleanup;
        }
        lam = 1.0;
        k++;
        /* Pre-step convergence on |f| (tmp1). */
        resid = mpfr_get_d(tmp1, MPFR_RNDN);
        mpfr_set(resid_m, tmp1, MPFR_RNDN);
        bool resid_ok = mpfr_cmp(tmp1, tol_acc) < 0;
        bool f_zero = mpfr_zero_p(fr_) && mpfr_zero_p(fi);
        if (resid_ok || f_zero) {                 /* both tests, as in the real case */
            mpfr_hypot(tmp2, zr, zi, MPFR_RNDN);
            mpfr_mul(tmp2, tmp2, tol_prec, MPFR_RNDN);
            mpfr_add(tmp2, tmp2, tol_acc, MPFR_RNDN);
            if (f_zero || mpfr_cmp(prev_step, tmp2) < 0) {
                result = fr_expr_from_complex_mpfr(zr, zi);
                converged = true;
                break;
            }
        }

        if (df) {
            zv = fr_expr_from_complex_mpfr(zr, zi);
            Expr* a1[1] = { zv };
            Expr* dv_e = fr_eval_with_bindings(df, bind, a1, 1, opts);
            expr_free(zv);
            if (!dv_e) {
                fr_warn("nlnum", "could not evaluate derivative at MPFR precision");
                goto cleanup;
            }
            bool ok_d = get_approx_mpfr(dv_e, dr, di, &inexact_dummy);
            expr_free(dv_e);
            if (!ok_d) {
                fr_warn("nlnum", "non-numeric derivative"); goto cleanup;
            }
        } else if (!fr_fd_deriv_mpfr_complex(f, bind, zr, zi, opts, bits, dr, di)) {
            fr_warn("nlnum", "could not evaluate finite-difference derivative");
            goto cleanup;
        }
        mpfr_set(zpr, zr, MPFR_RNDN);
        mpfr_set(zpi, zi, MPFR_RNDN);
        if (!fr_mpc_newton_step(zr, zi, fr_, fi, dr, di,
                                opts->damping, step_r, step_i, bits)) {
            if (polished >= 0 || resid_ok) {
                result = fr_expr_from_complex_mpfr(zr, zi); converged = true; break;
            }
            if (mpfr_zero_p(dr) && mpfr_zero_p(di)) {   /* ::jsing and the point */
                result = fr_expr_from_complex_mpfr(zr, zi);
                fr_warn_jsing(bind, &result, 1);
                goto cleanup;
            }
            fr_warn("noconv", "divergence (non-finite step)"); goto cleanup;
        }
        /* |step| = sqrt(step_r^2 + step_i^2). */
        mpfr_mul(tmp1, step_r, step_r, MPFR_RNDN);
        mpfr_mul(tmp2, step_i, step_i, MPFR_RNDN);
        mpfr_add(tmp1, tmp1, tmp2, MPFR_RNDN);
        mpfr_sqrt(tmp1, tmp1, MPFR_RNDN);          /* tmp1 = |step| */
        {   /* the line search's step clip (fr_ls_clip): z = zp - step again */
            mpfr_t zl;
            mpfr_init2(zl, bits);
            mpfr_hypot(zl, zpr, zpi, MPFR_RNDN);
            clip = fr_ls_clip_m(tmp2, tmp1, zl);
            if (mpfr_cmp_ui(tmp2, 1) < 0) {
                mpfr_mul(step_r, step_r, tmp2, MPFR_RNDN);
                mpfr_mul(step_i, step_i, tmp2, MPFR_RNDN);
                mpfr_mul(tmp1, tmp1, tmp2, MPFR_RNDN);
                mpfr_sub(zr, zpr, step_r, MPFR_RNDN);
                mpfr_sub(zi, zpi, step_i, MPFR_RNDN);
            }
            mpfr_clear(zl);
        }
        mpfr_t mag, scale;
        mpfr_init2(mag, bits); mpfr_init2(scale, bits);
        mpfr_mul(mag, zr, zr, MPFR_RNDN);
        mpfr_mul(scale, zi, zi, MPFR_RNDN);
        mpfr_add(mag, mag, scale, MPFR_RNDN);
        mpfr_sqrt(mag, mag, MPFR_RNDN);
        bool stop = false;
        if (polished >= 0) {
            polished++;
            mpfr_mul_2si(scale, mag, 4 - bits, MPFR_RNDN);       /* 16 ulps of |z| */
            mpfr_mul_2si(prev_step, prev_step, -1, MPFR_RNDN);
            stop = mpfr_cmp(tmp1, scale) <= 0 || mpfr_cmp(tmp1, prev_step) > 0
                   || polished >= FR_POLISH_MAX;
        } else {
            mpfr_mul(scale, mag, tol_prec, MPFR_RNDN);
            mpfr_add(scale, scale, tol_acc, MPFR_RNDN);
            if (mpfr_cmp(tmp1, scale) < 0) polished = 0;
        }
        mpfr_set(prev_step, tmp1, MPFR_RNDN);
        mpfr_clear(mag); mpfr_clear(scale);
        if (opts->step_monitor) {
            Expr* zv_new = fr_expr_from_complex_mpfr(zr, zi);
            fr_fire_step_monitor(opts, bind, zv_new);
            expr_free(zv_new);
        }
        if (stop) {
            result = fr_expr_from_complex_mpfr(zr, zi);
            converged = true;
            break;
        }
    }
    if (!converged && polished >= 0) {
        result = fr_expr_from_complex_mpfr(zr, zi);
        converged = true;
    }
    if (!converged) {
        fr_warn("cvmit", "failed to converge within %lld iterations",
                (long long)opts->max_iter);
        result = fr_expr_from_complex_mpfr(zr, zi);
        mpfr_hypot(tmp1, zr, zi, MPFR_RNDN);
        fr_warn_goal(opts, resid, mpfr_get_d(tmp1, MPFR_RNDN));
    }
cleanup:
    mpfr_clears(zr, zi, fr_, fi, dr, di, step_r, step_i,
                tol_acc, tol_prec, tmp1, tmp2, prev_step, zpr, zpi, resid_m, (mpfr_ptr)0);
    return result;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Systems: residual components, widths, Jacobian rows                *
 * ------------------------------------------------------------------ */

/* Build a List[Subtract[lhs, rhs] | f_i] from args[0].  A bare equation or
 * expression (not a List) is one component: FindRoot[F[x, y] == {a, b}, ...]
 * with a vector-valued F.  Caller owns. */
static Expr* fr_normalize_eqn_list(Expr* eqlist) {
    if (!eqlist) return NULL;
    /* e1 && e2 && ... is the system {e1, e2, ...}, as in the reference */
    bool is_list = eqlist->type == EXPR_FUNCTION
        && eqlist->data.function.head->type == EXPR_SYMBOL
        && (eqlist->data.function.head->data.symbol.name == SYM_List
            || eqlist->data.function.head->data.symbol.name == SYM_And);
    if (!is_list) {
        Expr* one[1] = { fr_normalize_eqn(eqlist) };
        return expr_new_function(expr_new_symbol(SYM_List), one, 1);
    }
    size_t n = eqlist->data.function.arg_count;
    Expr** items = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t i = 0; i < n; i++) {
        items[i] = fr_normalize_eqn(eqlist->data.function.args[i]);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return out;
}

/* True if `e` is a List of exactly `n` elements. */
static bool fr_is_list_n(const Expr* e, size_t n) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && e->data.function.arg_count == n;
}

static bool fr_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* A user Jacobian for n equations in n unknowns is an n x n matrix (a List of
 * n Lists of n entries).  The entries are held expressions in the variables,
 * evaluated per point, so they need only be numeric once the variables are
 * bound (g[x] with a ?NumberQ guard).  Reports FindRoot::jacsh otherwise. */
static bool fr_jacobian_shape_ok(const Expr* J, size_t n) {
    bool ok = fr_is_list_n(J, n);
    for (size_t i = 0; ok && i < n; i++)
        ok = fr_is_list_n(J->data.function.args[i], n);
    if (!ok)
        fr_warn("jacsh", "the Jacobian must be a %zu x %zu matrix for %zu "
                "equation%s", n, n, n, n == 1 ? "" : "s");
    return ok;
}

/* The derivative expression for one equation: the 1 x 1 matrix form {{d}} is
 * the portable spelling (it is what a system of one equation takes), the bare
 * expression d the scalar one.  Returns a fresh copy, or NULL after a jacsh
 * message for any other List shape. */
static Expr* fr_scalar_jacobian(const Expr* J) {
    if (fr_is_list_n(J, 1) && fr_is_list_n(J->data.function.args[0], 1))
        return expr_copy(J->data.function.args[0]->data.function.args[0]);
    if (J->type == EXPR_FUNCTION && J->data.function.head->type == EXPR_SYMBOL
        && J->data.function.head->data.symbol.name == SYM_List) {
        fr_jacobian_shape_ok(J, 1);
        return NULL;
    }
    return expr_copy((Expr*)J);
}

/* A system as the Newton solvers see it.  The m residual COMPONENTS are the
 * normalised equations; component i contributes w[i] scalar residuals --
 * one for a scalar equation, k for a vector equation F[x, y] == {a, b} whose
 * left side is an opaque (NumericQ-guarded) function returning a k-vector.
 * The scalar residuals, n in all, are numbered row by row (component i's start
 * at off[i]).
 *
 * Each residual ROW has either a symbolic Jacobian row (jac[r][0..n-1]; the
 * D of a scalar component, or the user's Jacobian) or none (jac[r] == NULL):
 * a vector component, or a scalar one whose derivative came back as an inert
 * Derivative[..][f][..] -- the opaque function D cannot see into.  Those rows
 * are forward-differenced, one extra evaluation of their components per
 * unknown, which is what made FindRoot of a shooting function (an NDSolve
 * behind f[th_?NumericQ, T_?NumericQ]) possible at all: before, the inert
 * derivative could not be evaluated and the solve failed on its first step,
 * and a vector equation was rejected as a size mismatch (FindRoot::systno). */
typedef struct {
    Expr*         comps;     /* borrowed: List of m normalised components   */
    size_t        m, n;
    size_t*       w;         /* owned: width of each component              */
    size_t*       off;       /* owned: first row of each component          */
    size_t*       row_comp;  /* owned: component of each row                */
    Expr**        vars;      /* borrowed                                    */
    FrVarBind*    binds;     /* borrowed                                    */
    const FrOpts* opts;
    FrOpts        qopts;     /* opts without the EvaluationMonitor: the
                              * components and Jacobian entries of one point
                              * are evaluated with it, the monitor fired once
                              * per point (fr_sys_point_monitor)              */
    Expr***       jac;       /* owned: jac[r] (n entries) or NULL (FD row)  */
    bool*         jz;        /* owned: structurally-zero symbolic entries   */
    bool*         fd_comp;   /* owned: component has a differenced row      */
    bool          any_fd;
    AutoCompiled**  ac_f;    /* owned (machine): per component, or NULL     */
    AutoCompiled*** ac_jac;  /* owned (machine): per row/entry, or NULL     */
} FrSys;

static void fr_sys_free(FrSys* S) {
    for (size_t r = 0; S->jac && r < S->n; r++) {
        if (!S->jac[r]) continue;
        for (size_t j = 0; j < S->n; j++) expr_free(S->jac[r][j]);
        free(S->jac[r]);
    }
    for (size_t r = 0; S->ac_jac && r < S->n; r++) {
        if (!S->ac_jac[r]) continue;
        for (size_t j = 0; j < S->n; j++) autocompiled_free(S->ac_jac[r][j]);
        free(S->ac_jac[r]);
    }
    for (size_t i = 0; S->ac_f && i < S->m; i++) autocompiled_free(S->ac_f[i]);
    free(S->jac); free(S->ac_jac); free(S->ac_f);
    free(S->jz); free(S->fd_comp);
    free(S->w); free(S->off); free(S->row_comp);
}

/* Evaluate component i at the point `xv` (n numeric Exprs) through the
 * interpreter.  Returns the value (caller owns) or NULL. */
static Expr* fr_sys_comp_value(const FrSys* S, size_t i, Expr* const* xv) {
    return fr_eval_with_bindings(S->comps->data.function.args[i], S->binds,
                                 xv, S->n, &S->qopts);
}

/* The EvaluationMonitor, once for the evaluation of the function at the point
 * xv (it fired once per COMPONENT, and never on the compiled path). */
static void fr_sys_point_monitor(const FrSys* S, Expr* const* xv) {
    if (!S->opts->eval_monitor || eval_unwind_pending()) return;
    for (size_t q = 0; q < S->n; q++) fr_bind_set(&S->binds[q], xv[q]);
    eval_clock_bump();
    fr_fire_monitor(S->opts->eval_monitor);
}

/* Measure the component widths by evaluating every component at the start
 * point `xv`: a List value of length k is a k-vector component, anything
 * else a scalar.  Only called when the equation count differs from the
 * variable count, so a scalar system never pays for the extra evaluations.
 * False (after FindRoot::systno) when the widths do not add up to n. */
static bool fr_sys_measure(FrSys* S, Expr* const* xv) {
    size_t total = 0;
    for (size_t i = 0; i < S->m; i++) {
        Expr* v = fr_sys_comp_value(S, i, xv);
        S->w[i] = fr_is_list(v) ? v->data.function.arg_count : 1;
        expr_free(v);
        total += S->w[i];
    }
    if (total != S->n) {
        fr_warn("systno", "system size %zu does not match %zu variables",
                total, S->n);
        return false;
    }
    return true;
}

/* Lay out rows, then build the symbolic Jacobian rows wherever a scalar
 * component has a usable derivative (or the user supplied the matrix).
 * `machine` additionally compiles each scalar component and Jacobian entry.
 * False after a message (jacsh). */
static bool fr_sys_setup(FrSys* S, bool machine) {
    size_t n = S->n, m = S->m;
    S->off = malloc(sizeof(size_t) * (m + 1));
    S->row_comp = malloc(sizeof(size_t) * (n > 0 ? n : 1));
    size_t r = 0;
    for (size_t i = 0; i < m; i++) {
        S->off[i] = r;
        for (size_t q = 0; q < S->w[i]; q++) S->row_comp[r++] = i;
    }
    S->off[m] = r;
    bool all_scalar = (m == n);
    const Expr* J = S->opts->jacobian;
    if (J && (!all_scalar || !fr_jacobian_shape_ok(J, n))) {
        if (!all_scalar)
            fr_warn("jacsh", "a Jacobian needs one scalar equation per variable");
        return false;
    }
    S->jac = calloc(n > 0 ? n : 1, sizeof(Expr**));
    S->jz = calloc(n * n > 0 ? n * n : 1, sizeof(bool));
    S->fd_comp = calloc(m > 0 ? m : 1, sizeof(bool));
    for (size_t i = 0; i < m; i++) {
        size_t row = S->off[i];
        if (S->w[i] != 1) { S->fd_comp[i] = true; continue; }
        /* Jacobian -> "FiniteDifference": every row differenced */
        if (S->opts->jac_mode == FR_JAC_FD) { S->fd_comp[i] = true; continue; }
        Expr* fi = S->comps->data.function.args[i];
        Expr** jr = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        bool usable = true;
        for (size_t j = 0; j < n; j++) {
            jr[j] = J ? expr_copy(J->data.function.args[row]->data.function.args[j])
                      : fr_compute_derivative(fi, S->vars[j]);
            if (!jr[j] || (!J && fr_has_inert_derivative(jr[j]))) usable = false;
        }
        if (!usable) {
            for (size_t j = 0; j < n; j++) expr_free(jr[j]);
            free(jr);
            S->fd_comp[i] = true;
            continue;
        }
        S->jac[row] = jr;
        for (size_t j = 0; j < n; j++) {
            Expr* je = jr[j];
            S->jz[row * n + j] =
                (je->type == EXPR_INTEGER && je->data.integer == 0) ||
                (je->type == EXPR_REAL && je->data.real == 0.0);
        }
    }
    for (size_t i = 0; i < m; i++) if (S->fd_comp[i]) S->any_fd = true;

    /* Not under an EvaluationMonitor: it runs once per evaluation with the
     * variables bound, which only the interpreted path does (as in the scalar
     * fast path, fr_eval_with_bindings) -- a compiled system never fired it. */
    if (machine && !S->opts->eval_monitor) {
        /* Compile each scalar component and Jacobian entry as a function of all
         * n variables; structurally-zero entries are never compiled. */
        S->ac_f = calloc(m > 0 ? m : 1, sizeof(AutoCompiled*));
        S->ac_jac = calloc(n > 0 ? n : 1, sizeof(AutoCompiled**));
        for (size_t i = 0; i < m; i++) {
            if (S->w[i] != 1) continue;
            S->ac_f[i] = autocompile_new(S->comps->data.function.args[i],
                                         (const Expr* const*)S->vars, n);
        }
        for (size_t row = 0; row < n; row++) {
            if (!S->jac[row]) continue;
            S->ac_jac[row] = calloc(n > 0 ? n : 1, sizeof(AutoCompiled*));
            for (size_t j = 0; j < n; j++)
                if (!S->jz[row * n + j])
                    S->ac_jac[row][j] = autocompile_new(S->jac[row][j],
                                                        (const Expr* const*)S->vars, n);
        }
    }
    return true;
}

/* Max-norm of an n-vector. */
static double fr_maxabs_d(const double* v, size_t n) {
    double m = 0.0;
    for (size_t i = 0; i < n; i++) if (fabs(v[i]) > m) m = fabs(v[i]);
    return m;
}

/* Machine residuals at x into F (n rows).  `only_fd` evaluates only the
 * components with a differenced row (their rows are the only ones a
 * finite-difference column needs).  False when some value is not a finite
 * real; the message, if any, is the caller's. */
static bool fr_sys_resid_d(const FrSys* S, const double* x, double* F, bool only_fd) {
    size_t n = S->n;
    Expr** xv = NULL;
    bool ok = true;
    if (S->opts->eval_monitor) {
        xv = malloc(sizeof(Expr*) * n);
        for (size_t q = 0; q < n; q++) xv[q] = expr_new_real(x[q]);
        fr_sys_point_monitor(S, xv);
    }
    for (size_t i = 0; i < S->m && ok; i++) {
        if (only_fd && !S->fd_comp[i]) continue;
        size_t row = S->off[i];
        if (S->w[i] == 1 && S->ac_f && fr_eval_compiled_double(S->ac_f[i], x, n, &F[row]))
            continue;
        if (!xv) {
            xv = malloc(sizeof(Expr*) * n);
            for (size_t q = 0; q < n; q++) xv[q] = expr_new_real(x[q]);
        }
        Expr* v = fr_sys_comp_value(S, i, xv);
        if (S->w[i] == 1 && !fr_is_list(v)) {
            ok = v && fr_value_real_d(v, &F[row]) && isfinite(F[row]);
        } else if (fr_is_list_n(v, S->w[i])) {
            for (size_t q = 0; q < S->w[i] && ok; q++)
                ok = fr_value_real_d(v->data.function.args[q], &F[row + q])
                     && isfinite(F[row + q]);
        } else {
            ok = false;
        }
        expr_free(v);
    }
    if (xv) { for (size_t q = 0; q < n; q++) expr_free(xv[q]); free(xv); }
    return ok;
}

/* Machine Jacobian at x (residuals F already known there) into Jm (n x n,
 * row-major).  Symbolic rows evaluate their entries; differenced rows take a
 * forward difference with increment (|x_j| + 1) sqrt(eps) per unknown --
 * forward rather than central because each column costs a full evaluation of
 * the differenced components, typically an ODE solve, and Newton's iteration
 * only needs the Jacobian to a few digits.  False on a non-real entry. */
static bool fr_sys_jacobian_d(const FrSys* S, const double* x, const double* F,
                              double* Jm) {
    size_t n = S->n;
    Expr** xv = NULL;
    bool ok = true;
    for (size_t r = 0; r < n && ok; r++) {
        if (!S->jac[r]) continue;
        for (size_t j = 0; j < n && ok; j++) {
            if (S->jz[r * n + j]) { Jm[r * n + j] = 0.0; continue; }
            if (S->ac_jac && S->ac_jac[r]
                && fr_eval_compiled_double(S->ac_jac[r][j], x, n, &Jm[r * n + j]))
                continue;
            if (!xv) {
                xv = malloc(sizeof(Expr*) * n);
                for (size_t q = 0; q < n; q++) xv[q] = expr_new_real(x[q]);
            }
            Expr* dv = fr_eval_with_bindings(S->jac[r][j], S->binds, xv, n, &S->qopts);
            ok = dv && fr_value_real_d(dv, &Jm[r * n + j]) && isfinite(Jm[r * n + j]);
            expr_free(dv);
        }
    }
    if (xv) { for (size_t q = 0; q < n; q++) expr_free(xv[q]); free(xv); }
    if (!ok || !S->any_fd) return ok;
    double* xp = malloc(sizeof(double) * n);
    double* Fp = malloc(sizeof(double) * n);
    memcpy(xp, x, sizeof(double) * n);
    for (size_t j = 0; j < n && ok; j++) {
        double h = (fabs(x[j]) + 1.0) * 1.4901161193847656e-8;
        xp[j] = x[j] + h;
        h = xp[j] - x[j];                       /* the increment actually taken */
        ok = fr_sys_resid_d(S, xp, Fp, true);
        for (size_t r = 0; r < n && ok; r++)
            if (!S->jac[r]) Jm[r * n + j] = (Fp[r] - F[r]) / h;
        xp[j] = x[j];
    }
    free(xp); free(Fp);
    return ok;
}

/* LU factorisation with partial pivoting of J (n x n, row-major, in place):
 * piv[col] is the row swapped into position col.  False when a pivot column is
 * exactly zero (J singular). */
static bool fr_lu_factor_d(double* J, size_t* piv, size_t n) {
    for (size_t col = 0; col < n; col++) {
        size_t p = col;
        double maxv = fabs(J[col * n + col]);
        for (size_t r = col + 1; r < n; r++) {
            double v = fabs(J[r * n + col]);
            if (v > maxv) { maxv = v; p = r; }
        }
        if (maxv == 0.0) return false;
        piv[col] = p;
        if (p != col)
            for (size_t j = 0; j < n; j++) {
                double t = J[col * n + j]; J[col * n + j] = J[p * n + j]; J[p * n + j] = t;
            }
        for (size_t r = col + 1; r < n; r++) {
            double mlt = J[r * n + col] / J[col * n + col];
            J[r * n + col] = mlt;                         /* L below the diagonal */
            if (mlt == 0.0) continue;
            for (size_t j = col + 1; j < n; j++) J[r * n + j] -= mlt * J[col * n + j];
        }
    }
    return true;
}

/* Solve with the factors of fr_lu_factor_d: dx = J^-1 b (b is not changed; dx
 * may not alias b). */
static void fr_lu_apply_d(const double* LU, const size_t* piv, const double* b,
                          double* dx, size_t n) {
    memcpy(dx, b, sizeof(double) * n);
    /* whole rows were swapped (L included), so P b first, then L and U */
    for (size_t col = 0; col < n; col++)
        if (piv[col] != col) { double t = dx[col]; dx[col] = dx[piv[col]]; dx[piv[col]] = t; }
    for (size_t col = 0; col < n; col++)
        for (size_t r = col + 1; r < n; r++) dx[r] -= LU[r * n + col] * dx[col];
    for (size_t i = n; i-- > 0; ) {
        double sum = dx[i];
        for (size_t j = i + 1; j < n; j++) sum -= LU[i * n + j] * dx[j];
        dx[i] = sum / LU[i * n + i];
    }
}

/* The step of a singular Jacobian.  When J dx = F is still consistent (a
 * linear system with dependent equations, two equations with the same
 * gradient), Newton's correction is not unique, and the reference takes the
 * one of least norm: from {0, 0}, x + y == 1 && 2 x + 2 y == 2 goes to
 * {1/2, 1/2} in one step.  That is LeastSquares[J, F], which is the
 * minimum-norm solution for a rank-deficient J, at machine precision here and
 * at the working precision in the MPFR twin.  It is a solution only when the
 * residual J dx - F vanishes to the working precision; otherwise the equations
 * are inconsistent at x and the caller reports FindRoot::jsing.  `J` and `F`
 * are borrowed (the Jacobian BEFORE factorisation); dx is written on success. */
static bool fr_minnorm_eval(Expr* Je, Expr* Fe, Expr** out) {
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    unsigned long fired = mth_msg_fired_count();
    /* the solution may come back as a packed buffer: materialised */
    Expr* call = expr_new_function(expr_new_symbol("LeastSquares"), (Expr*[]){ Je, Fe }, 2);
    *out = pack_eval_plain(call);
    expr_free(call);
    mth_msg_fired_restore(fired);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    return *out != NULL;
}

static bool fr_minnorm_solve_d(const double* J, const double* F, double* dx, size_t n) {
    Expr** rows = malloc(sizeof(Expr*) * n);
    Expr** fv = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        Expr** e = malloc(sizeof(Expr*) * n);
        for (size_t j = 0; j < n; j++) e[j] = expr_new_real(J[i * n + j]);
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), e, n);
        free(e);
        fv[i] = expr_new_real(F[i]);
    }
    Expr* Je = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    Expr* Fe = expr_new_function(expr_new_symbol(SYM_List), fv, n);
    free(rows); free(fv);
    Expr* sol = NULL;
    bool ok = fr_minnorm_eval(Je, Fe, &sol) && fr_is_list_n(sol, n);
    for (size_t i = 0; ok && i < n; i++)
        ok = fr_expr_to_double_real(sol->data.function.args[i], &dx[i]) && isfinite(dx[i]);
    expr_free(sol);
    /* consistency: |J dx - F| within the noise of the products */
    double fmax = fr_maxabs_d(F, n);
    for (size_t i = 0; ok && i < n; i++) {
        double r = -F[i], sc = fabs(F[i]);
        for (size_t j = 0; j < n; j++) { r += J[i * n + j] * dx[j]; sc += fabs(J[i * n + j] * dx[j]); }
        if (fabs(r) > 1e3 * n * DBL_EPSILON * (sc + fmax)) ok = false;
    }
    return ok;
}

/* Newton's correction dx = J^-1 F at machine precision for the iteration's
 * Jacobian Jm (destroyed: on return it holds the LU factors used by later
 * fr_lu_apply_d calls; when *factored is false the matrix is in Jcopy).
 * A singular J falls back to the least-norm correction (fr_minnorm_solve_d),
 * which needs the matrix itself, so it is copied first.  False (the system is
 * inconsistent at x) after nothing: the caller reports ::jsing. */
static bool fr_newton_correction_d(double* Jm, double* Jcopy, size_t* piv, const double* F,
                                   double* dx, size_t n, bool* factored) {
    memcpy(Jcopy, Jm, sizeof(double) * n * n);
    *factored = fr_lu_factor_d(Jm, piv, n);
    if (*factored) { fr_lu_apply_d(Jm, piv, F, dx, n); return true; }
    return fr_minnorm_solve_d(Jcopy, F, dx, n);
}

/* Newton's iteration for a system at machine precision, with a backtracking
 * line search on the residual max-norm: a full step that increases the
 * residual, or lands where the function is not real (an ODE that blows up, a
 * Log of a negative intermediate), is shortened -- keeping the best trial --
 * instead of being taken blindly, which is what sent a shooting solve from a
 * good start off to a far branch or a failed evaluation.  StepControl -> None
 * takes every full step.  UpdateJacobian -> n re-evaluates (and refactors) the
 * Jacobian every n steps, the chord iteration in between.  A singular
 * Jacobian takes the least-norm correction while the linearised equations are
 * consistent, and otherwise stops with FindRoot::jsing at the point reached,
 * as the reference does.  Converged when the residual and the step are within
 * the AccuracyGoal, or the step is within the PrecisionGoal relative to x. */
static Expr* fr_run_newton_system_real(FrSys* S, double* x_vec) {
    const FrOpts* opts = S->opts;
    size_t n = S->n;
    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    double* F  = malloc(sizeof(double) * n);
    double* Ft = malloc(sizeof(double) * n);
    double* Fb = malloc(sizeof(double) * n);
    double* Jm = malloc(sizeof(double) * (n * n > 0 ? n * n : 1));
    double* Jc = malloc(sizeof(double) * (n * n > 0 ? n * n : 1));
    size_t* piv = malloc(sizeof(size_t) * (n ? n : 1));
    double* dx = malloc(sizeof(double) * n);
    double* xt = malloc(sizeof(double) * n);
    double* xb = malloc(sizeof(double) * n);
    Expr* result = NULL;
    bool converged = false, factored = false;
    double resid = INFINITY, xmag = 0.0;
    bool full_steps = opts->step_control == FR_STEP_NONE;

    if (!fr_sys_resid_d(S, x_vec, F, false)) {
        fr_warn("nlnum", "the function is not a list of real numbers at the start point");
        goto done;
    }
    resid = fr_maxabs_d(F, n);
    xmag = fr_maxabs_d(x_vec, n);
    /* Already at the root: avoids a Jacobian that may be singular there. */
    if (resid < tol_acc) { converged = true; goto build; }

    for (int64_t k = 0; k < opts->max_iter; k++) {
        if (!factored || k % opts->update_jacobian == 0) {
            if (!fr_sys_jacobian_d(S, x_vec, F, Jm)) {
                fr_warn("nlnum", "non-real Jacobian during iteration");
                goto done;
            }
            if (!fr_newton_correction_d(Jm, Jc, piv, F, dx, n, &factored)) {
                fr_warn_jsing_d(S->binds, x_vec, n);
                converged = true;            /* the reference returns the point */
                goto build;
            }
        } else {
            fr_lu_apply_d(Jm, piv, F, dx, n);  /* the chord step: J kept */
        }
        for (size_t i = 0; i < n; i++) {
            dx[i] *= opts->damping;
            if (!isfinite(dx[i])) {
                fr_warn("noconv", "divergence during system Newton");
                goto done;
            }
        }
        /* Backtracking: accept the first trial that reduces the residual,
         * shortening the step by fr_ls_next_lambda until it is within the
         * precision goal (the residual is then in the noise of f, where it
         * need not fall), and keeping the best trial. */
        double lam = 1.0, best = INFINITY, best_lam = 0.0;
        double clip = fr_ls_clip(fr_maxabs_d(dx, n), xmag);   /* None too */
        for (size_t i = 0; i < n; i++) dx[i] *= clip;
        double dmax = fr_maxabs_d(dx, n), steptol = (xmag + 1e-300) * tol_prec;
        bool have = false;
        for (;;) {
            for (size_t i = 0; i < n; i++) xt[i] = x_vec[i] - lam * dx[i];
            double rt = fr_sys_resid_d(S, xt, Ft, false) ? fr_maxabs_d(Ft, n) : NAN;
            if (rt < best || (full_steps && !isnan(rt))) {
                best = rt; best_lam = lam; have = true;
                memcpy(xb, xt, sizeof(double) * n);
                memcpy(Fb, Ft, sizeof(double) * n);
            }
            if (full_steps || rt < resid || lam * dmax < steptol) break;
            lam = fr_ls_next_lambda(lam, clip, rt / resid);
        }
        if (!have) {
            fr_warn("nlnum", "the function is not a list of real numbers near the iterate");
            goto done;
        }
        double max_step = best_lam * fr_maxabs_d(dx, n);
        memcpy(x_vec, xb, sizeof(double) * n);
        memcpy(F, Fb, sizeof(double) * n);
        fr_fire_monitor(opts->step_monitor);
        resid = best;
        xmag = fr_maxabs_d(x_vec, n);
        bool acc_ok = (resid < tol_acc) && (max_step < tol_acc);
        bool prec_ok = (max_step < (xmag + 1e-300) * tol_prec);
        if (acc_ok || prec_ok) { converged = true; break; }
    }
    if (!converged) {
        fr_warn("cvmit", "failed to converge within %lld iterations",
                (long long)opts->max_iter);
        fr_warn_goal(opts, resid, xmag);
    }
build: {
        Expr** vals = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) vals[i] = expr_new_real(x_vec[i]);
        result = fr_build_rule_list(S->vars, vals, n);
        free(vals);
    }
done:
    free(F); free(Ft); free(Fb); free(Jm); free(Jc); free(piv); free(dx); free(xt); free(xb);
    return result;
}

/* Euclidean norm of an n-vector. */
static double fr_norm2_d(const double* v, size_t n) {
    double s = 0.0, m = fr_maxabs_d(v, n);
    if (m == 0.0 || !isfinite(m)) return m;
    for (size_t i = 0; i < n; i++) { double t = v[i] / m; s += t * t; }
    return m * sqrt(s);
}

/* Method -> "AffineCovariantNewton": Deuflhard's damped Newton iteration
 * (NLEQ-ERR; P. Deuflhard, Newton Methods for Nonlinear Problems, Springer
 * 2004, sec. 3.3), for a system at machine precision -- a scalar equation is
 * the system of one.  The trial factor is bounded by Newton's maximum step
 * (fr_ls_clip), and the minimum factor scales with that bound.
 *
 * With dx = J(x)^-1 F(x) the Newton correction, a damping factor lam is
 * accepted when the SIMPLIFIED correction at the trial, dxb = J(x)^-1
 * F(x - lam dx) (the old Jacobian's factors, no new evaluation of J), passes
 * the restricted natural monotonicity test
 *     theta = |dxb| / |dx| <= 1 - lam/4.
 * Both corrections are measured in the domain, so the test -- unlike a test
 * on |F| -- does not change when the equations are rescaled or mixed (affine
 * covariance).  A failed trial is retried at
 *     lam' = min(mu, lam/2),   mu = |dx| lam^2 / (2 |dxb - (1 - lam) dx|),
 * the minimiser of the local Kantorovich model, but never below lam/10 (NLEQ1's
 * bound FCBND: the quadratic model badly underestimates an exponential's
 * curvature -- Exp[x] == 10^6 from x = 10 would retry at 5 10^-5 and stop);
 * an accepted one whose model
 * damping min(1, mu) is at least 4 lam is retried at that larger factor once.
 * The first trial of the next step is predicted from the last two corrections,
 *     lam0 = min(1, |dx_prev| |dxb_prev| lam_prev / (|dxb_prev - dx| |dx|)).
 * "InitialDampingFactor" is the first step's trial (default 1),
 * "MinimumDampingFactor" the floor below which the iteration stops with
 * ::lstol at the last point (default 1/10000).  A trial where the function has
 * no real value is halved.  Stopping, the singular-Jacobian step and the
 * messages are those of fr_run_newton_system_real. */
static Expr* fr_run_acn_system_real(FrSys* S, double* x_vec) {
    const FrOpts* opts = S->opts;
    size_t n = S->n;
    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    size_t nn = n * n > 0 ? n * n : 1;
    double* F   = malloc(sizeof(double) * n);
    double* Ft  = malloc(sizeof(double) * n);
    double* Jm  = malloc(sizeof(double) * nn);
    double* Jc  = malloc(sizeof(double) * nn);
    size_t* piv = malloc(sizeof(size_t) * (n ? n : 1));
    double* dx  = malloc(sizeof(double) * n);
    double* dxb = malloc(sizeof(double) * n);
    double* dxbp = malloc(sizeof(double) * n);   /* the last accepted dxb */
    double* w   = malloc(sizeof(double) * n);
    double* xt  = malloc(sizeof(double) * n);
    Expr* result = NULL;
    bool converged = false, factored = false, have_prev = false;
    double resid = INFINITY, xmag = 0.0;
    double lam_prev = 1.0, ndx_prev = 0.0, ndxb_prev = 0.0;

    if (!fr_sys_resid_d(S, x_vec, F, false)) {
        fr_warn("nlnum", "the function is not a list of real numbers at the start point");
        goto done;
    }
    resid = fr_maxabs_d(F, n);
    xmag = fr_maxabs_d(x_vec, n);
    if (resid < tol_acc) { converged = true; goto build; }

    for (int64_t k = 0; k < opts->max_iter; k++) {
        if (!fr_sys_jacobian_d(S, x_vec, F, Jm)) {
            fr_warn("nlnum", "non-real Jacobian during iteration");
            goto done;
        }
        if (!fr_newton_correction_d(Jm, Jc, piv, F, dx, n, &factored)) {
            fr_warn_jsing_d(S->binds, x_vec, n);
            converged = true;
            goto build;
        }
        for (size_t i = 0; i < n; i++) {
            dx[i] *= opts->damping;
            if (!isfinite(dx[i])) {
                fr_warn("noconv", "divergence during system Newton");
                goto done;
            }
        }
        double ndx = fr_norm2_d(dx, n);
        if (ndx == 0.0) { converged = true; break; }
        /* lam_max: Newton's maximum step (fr_ls_clip), so a trial never goes
         * further than FR_MAX_REL_STEP (|x| + 1) -- from 0, Exp[x] == 10^6
         * would otherwise try Exp[10^6]; the floor scales with it */
        double lam_max = fr_ls_clip(fr_maxabs_d(dx, n), xmag);
        double lam_floor = opts->acn_lambda_min * lam_max;
        /* the predicted damping factor */
        double lam = opts->acn_lambda0;
        if (have_prev) {
            for (size_t i = 0; i < n; i++) w[i] = dxbp[i] - dx[i];
            double den = fr_norm2_d(w, n) * ndx;
            double mu = den > 0.0 ? ndx_prev * ndxb_prev * lam_prev / den : INFINITY;
            lam = mu < 1.0 ? mu : 1.0;
        }
        if (lam > lam_max) lam = lam_max;
        if (lam < lam_floor) lam = lam_floor;
        bool retried_up = false;
        double ndxb = 0.0;
        for (;;) {
            for (size_t i = 0; i < n; i++) xt[i] = x_vec[i] - lam * dx[i];
            bool ok_t = fr_sys_resid_d(S, xt, Ft, false);
            double lam_new;
            if (!ok_t) {
                lam_new = 0.5 * lam;            /* no value there: halve */
            } else {
                if (factored) fr_lu_apply_d(Jm, piv, Ft, dxb, n);
                else if (!fr_minnorm_solve_d(Jc, Ft, dxb, n)) {
                    fr_warn_jsing_d(S->binds, x_vec, n);
                    converged = true;
                    goto build;
                }
                ndxb = fr_norm2_d(dxb, n);
                double theta = ndxb / ndx;
                for (size_t i = 0; i < n; i++) w[i] = dxb[i] - (1.0 - lam) * dx[i];
                double nw = fr_norm2_d(w, n);
                double mu = nw > 0.0 ? 0.5 * ndx * lam * lam / nw : INFINITY;
                bool tiny = fr_maxabs_d(Ft, n) < tol_acc
                         || lam * fr_maxabs_d(dx, n) < (xmag + 1e-300) * tol_prec;
                if (theta <= 1.0 - 0.25 * lam || tiny) {
                    double up = mu < lam_max ? mu : lam_max;
                    if (!retried_up && lam < lam_max && up >= 4.0 * lam && !tiny) {
                        retried_up = true;
                        lam = up;
                        continue;
                    }
                    break;                       /* accepted */
                }
                lam_new = mu < 0.5 * lam ? mu : 0.5 * lam;
                if (!(lam_new >= FR_ACN_FCBND * lam)) lam_new = FR_ACN_FCBND * lam;
            }
            if (!(lam_new >= lam_floor)) {
                if (!ok_t && lam <= lam_floor) {
                    fr_warn("nlnum", "the function is not a list of real numbers near the iterate");
                    goto done;
                }
                fr_warn("lstol", FR_LSTOL_MSG);
                converged = true;                /* the last point, as Newton's ::lstol */
                goto build;
            }
            lam = lam_new;
        }
        double max_step = lam * fr_maxabs_d(dx, n);
        memcpy(x_vec, xt, sizeof(double) * n);
        memcpy(F, Ft, sizeof(double) * n);
        memcpy(dxbp, dxb, sizeof(double) * n);
        have_prev = true;
        lam_prev = lam; ndx_prev = ndx; ndxb_prev = ndxb;
        fr_fire_monitor(opts->step_monitor);
        resid = fr_maxabs_d(F, n);
        xmag = fr_maxabs_d(x_vec, n);
        bool acc_ok = (resid < tol_acc) && (max_step < tol_acc);
        bool prec_ok = (max_step < (xmag + 1e-300) * tol_prec);
        if (resid == 0.0 || acc_ok || prec_ok) { converged = true; break; }
    }
    if (!converged) {
        fr_warn("cvmit", "failed to converge within %lld iterations",
                (long long)opts->max_iter);
        fr_warn_goal(opts, resid, xmag);
    }
build: {
        Expr** vals = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) vals[i] = expr_new_real(x_vec[i]);
        result = fr_build_rule_list(S->vars, vals, n);
        free(vals);
    }
done:
    free(F); free(Ft); free(Jm); free(Jc); free(piv); free(dx); free(dxb); free(dxbp);
    free(w); free(xt);
    return result;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  System Newton at arbitrary precision                               *
 * ------------------------------------------------------------------ */

/* `count` MPFR scalars at `bits` bits (count 0 allocates a placeholder). */
static mpfr_t* fr_mpfr_alloc(size_t count, long bits) {
    mpfr_t* a = malloc(sizeof(mpfr_t) * (count > 0 ? count : 1));
    for (size_t i = 0; i < count; i++) mpfr_init2(a[i], bits);
    return a;
}

static void fr_mpfr_release(mpfr_t* a, size_t count) {
    if (!a) return;
    for (size_t i = 0; i < count; i++) mpfr_clear(a[i]);
    free(a);
}

/* MPFR residuals at x (n mpfr values) into F; `only_fd` as in the machine
 * twin.  The point is handed to the interpreter as MPFR Exprs, so every
 * component -- including an NDSolve or NIntegrate behind an opaque function --
 * runs at the working precision. */
static bool fr_sys_resid_m(const FrSys* S, mpfr_t* x, mpfr_t* F, bool only_fd) {
    size_t n = S->n;
    long bits = S->opts->wp_bits;
    Expr** xv = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t q = 0; q < n; q++) xv[q] = expr_new_mpfr_copy(x[q]);
    bool ok = true;
    fr_sys_point_monitor(S, xv);
    for (size_t i = 0; i < S->m && ok; i++) {
        if (only_fd && !S->fd_comp[i]) continue;
        size_t row = S->off[i];
        Expr* v = fr_sys_comp_value(S, i, xv);
        if (S->w[i] == 1 && !fr_is_list(v)) {
            ok = fr_value_real_m(v, bits, F[row]);
        } else if (fr_is_list_n(v, S->w[i])) {
            for (size_t q = 0; q < S->w[i] && ok; q++)
                ok = fr_value_real_m(v->data.function.args[q], bits, F[row + q]);
        } else {
            ok = false;
        }
        expr_free(v);
    }
    for (size_t q = 0; q < n; q++) expr_free(xv[q]);
    free(xv);
    return ok;
}

/* MPFR Jacobian (Jm: n*n mpfr, row-major).  Differenced rows use a forward
 * difference with increment (|x_j| + 1) 2^(-p/2), p the working precision in
 * bits: half the digits of the Jacobian, which Newton turns into a linear rate
 * of 10^-(WorkingPrecision/2) per step once it is close -- two steps past the
 * quadratic phase. */
static bool fr_sys_jacobian_m(const FrSys* S, mpfr_t* x, mpfr_t* F, mpfr_t* Jm) {
    size_t n = S->n;
    long bits = S->opts->wp_bits;
    bool ok = true;
    Expr** xv = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t q = 0; q < n; q++) xv[q] = expr_new_mpfr_copy(x[q]);
    for (size_t r = 0; r < n && ok; r++) {
        if (!S->jac[r]) continue;
        for (size_t j = 0; j < n && ok; j++) {
            if (S->jz[r * n + j]) { mpfr_set_zero(Jm[r * n + j], +1); continue; }
            Expr* dv = fr_eval_with_bindings(S->jac[r][j], S->binds, xv, n, &S->qopts);
            ok = fr_value_real_m(dv, bits, Jm[r * n + j]);
            expr_free(dv);
        }
    }
    for (size_t q = 0; q < n; q++) expr_free(xv[q]);
    free(xv);
    if (!ok || !S->any_fd) return ok;
    mpfr_t* xp = fr_mpfr_alloc(n, bits);
    mpfr_t* Fp = fr_mpfr_alloc(n, bits);
    mpfr_t h;
    mpfr_init2(h, bits);
    for (size_t q = 0; q < n; q++) mpfr_set(xp[q], x[q], MPFR_RNDN);
    for (size_t j = 0; j < n && ok; j++) {
        mpfr_abs(h, x[j], MPFR_RNDN);
        mpfr_add_ui(h, h, 1, MPFR_RNDN);
        mpfr_mul_2si(h, h, -(numeric_width_precision_bits(bits) / 2), MPFR_RNDN);
        mpfr_add(xp[j], x[j], h, MPFR_RNDN);
        mpfr_sub(h, xp[j], x[j], MPFR_RNDN);
        ok = fr_sys_resid_m(S, xp, Fp, true);
        for (size_t r = 0; r < n && ok; r++) {
            if (S->jac[r]) continue;
            mpfr_sub(Jm[r * n + j], Fp[r], F[r], MPFR_RNDN);
            mpfr_div(Jm[r * n + j], Jm[r * n + j], h, MPFR_RNDN);
        }
        mpfr_set(xp[j], x[j], MPFR_RNDN);
    }
    mpfr_clear(h);
    fr_mpfr_release(xp, n);
    fr_mpfr_release(Fp, n);
    return ok;
}

/* fr_lu_solve_d in MPFR: J (n*n) and F overwritten, dx out. */
static bool fr_lu_solve_m(mpfr_t* J, mpfr_t* F, mpfr_t* dx, size_t n, long bits) {
    mpfr_t t, mlt;
    mpfr_inits2(bits, t, mlt, (mpfr_ptr)0);
    bool ok = true;
    for (size_t col = 0; col < n && ok; col++) {
        size_t piv = col;
        for (size_t r = col + 1; r < n; r++)
            if (mpfr_cmpabs(J[r * n + col], J[piv * n + col]) > 0) piv = r;
        if (mpfr_zero_p(J[piv * n + col])) { ok = false; break; }
        if (piv != col) {
            for (size_t j = col; j < n; j++) mpfr_swap(J[col * n + j], J[piv * n + j]);
            mpfr_swap(F[col], F[piv]);
        }
        for (size_t r = col + 1; r < n; r++) {
            if (mpfr_zero_p(J[r * n + col])) continue;
            mpfr_div(mlt, J[r * n + col], J[col * n + col], MPFR_RNDN);
            for (size_t j = col; j < n; j++) {
                mpfr_mul(t, mlt, J[col * n + j], MPFR_RNDN);
                mpfr_sub(J[r * n + j], J[r * n + j], t, MPFR_RNDN);
            }
            mpfr_mul(t, mlt, F[col], MPFR_RNDN);
            mpfr_sub(F[r], F[r], t, MPFR_RNDN);
        }
    }
    for (size_t i = n; ok && i-- > 0; ) {
        mpfr_set(dx[i], F[i], MPFR_RNDN);
        for (size_t j = i + 1; j < n; j++) {
            mpfr_mul(t, J[i * n + j], dx[j], MPFR_RNDN);
            mpfr_sub(dx[i], dx[i], t, MPFR_RNDN);
        }
        mpfr_div(dx[i], dx[i], J[i * n + i], MPFR_RNDN);
    }
    mpfr_clears(t, mlt, (mpfr_ptr)0);
    return ok;
}

/* Max-norm of an MPFR n-vector into out. */
static void fr_maxabs_m(mpfr_t out, mpfr_t* v, size_t n) {
    mpfr_set_zero(out, +1);
    for (size_t i = 0; i < n; i++)
        if (mpfr_cmpabs(v[i], out) > 0) mpfr_abs(out, v[i], MPFR_RNDN);
}

/* fr_minnorm_solve_d at the working precision: LeastSquares of the MPFR
 * matrix (J, F borrowed), consistent to 2^(10 - p) of the products. */
static bool fr_minnorm_solve_m(mpfr_t* J, mpfr_t* F, mpfr_t* dx, size_t n, long bits) {
    Expr** rows = malloc(sizeof(Expr*) * (n ? n : 1));
    Expr** fv = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr** e = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t j = 0; j < n; j++) e[j] = expr_new_mpfr_copy(J[i * n + j]);
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), e, n);
        free(e);
        fv[i] = expr_new_mpfr_copy(F[i]);
    }
    Expr* Je = expr_new_function(expr_new_symbol(SYM_List), rows, n);
    Expr* Fe = expr_new_function(expr_new_symbol(SYM_List), fv, n);
    free(rows); free(fv);
    Expr* sol = NULL;
    bool ok = fr_minnorm_eval(Je, Fe, &sol) && fr_is_list_n(sol, n);
    for (size_t i = 0; ok && i < n; i++)
        ok = fr_value_real_m(sol->data.function.args[i], bits, dx[i]);
    expr_free(sol);
    mpfr_t r, sc, t, fmax;
    mpfr_inits2(bits, r, sc, t, fmax, (mpfr_ptr)0);
    fr_maxabs_m(fmax, F, n);
    for (size_t i = 0; ok && i < n; i++) {
        mpfr_neg(r, F[i], MPFR_RNDN);
        mpfr_abs(sc, F[i], MPFR_RNDN);
        mpfr_add(sc, sc, fmax, MPFR_RNDN);
        for (size_t j = 0; j < n; j++) {
            mpfr_mul(t, J[i * n + j], dx[j], MPFR_RNDN);
            mpfr_add(r, r, t, MPFR_RNDN);
            mpfr_abs(t, t, MPFR_RNDN);
            mpfr_add(sc, sc, t, MPFR_RNDN);
        }
        mpfr_mul_2si(sc, sc, 10 - numeric_width_precision_bits(bits), MPFR_RNDN);
        mpfr_mul_ui(sc, sc, (unsigned long)n, MPFR_RNDN);
        if (mpfr_cmpabs(r, sc) > 0) ok = false;
    }
    mpfr_clears(r, sc, t, fmax, (mpfr_ptr)0);
    return ok;
}

static void fr_warn_jsing_m(const FrVarBind* binds, mpfr_t* x, size_t n) {
    Expr** vals = calloc(n ? n : 1, sizeof(Expr*));
    for (size_t i = 0; i < n; i++) vals[i] = expr_new_mpfr_copy(x[i]);
    fr_warn_jsing(binds, vals, n);
    for (size_t i = 0; i < n; i++) expr_free(vals[i]);
    free(vals);
}

/* Newton for a system at WorkingPrecision -> p: the machine solver's
 * iteration (backtracking included) with every value, the Jacobian and the
 * elimination in MPFR at p bits.  Before it existed a system ignored the
 * option and returned machine numbers.  Stopping follows the scalar MPFR
 * Newton (fr_polish_done): once the residual is within the AccuracyGoal and
 * the arriving step within the goals, POLISH -- keep stepping until the step
 * reaches the working precision's resolution, stops halving, or FR_POLISH_MAX
 * steps -- so the answer carries the working precision, not half of it. */
static Expr* fr_run_newton_system_mpfr(FrSys* S, Expr* const* x0s) {
    const FrOpts* opts = S->opts;
    size_t n = S->n;
    long bits = opts->wp_bits;
    mpfr_t* x  = fr_mpfr_alloc(n, bits);
    mpfr_t* F  = fr_mpfr_alloc(n, bits);
    mpfr_t* Ft = fr_mpfr_alloc(n, bits);
    mpfr_t* Fb = fr_mpfr_alloc(n, bits);
    mpfr_t* xt = fr_mpfr_alloc(n, bits);
    mpfr_t* xb = fr_mpfr_alloc(n, bits);
    mpfr_t* dx = fr_mpfr_alloc(n, bits);
    mpfr_t* Jm = fr_mpfr_alloc(n * n, bits);
    mpfr_t* Jk = fr_mpfr_alloc(n * n, bits);   /* the Jacobian itself (Jm is factored) */
    bool have_jk = false;
    bool full_steps = opts->step_control == FR_STEP_NONE;
    mpfr_t tol_acc, tol_prec, resid, rt, best, dmax, step, prev_step, xmag, lim, im;
    mpfr_inits2(bits, tol_acc, tol_prec, resid, rt, best, dmax, step, prev_step,
                xmag, lim, im, (mpfr_ptr)0);
    fr_mpfr_goal_tols(opts, tol_acc, tol_prec);
    Expr* result = NULL;
    bool converged = false;
    int polished = -1;
    mpfr_set_inf(prev_step, +1);

    for (size_t i = 0; i < n; i++) {
        bool dummy;
        if (!get_approx_mpfr(x0s[i], x[i], im, &dummy) || !mpfr_zero_p(im)) {
            fr_warn("nlnum", "start value %zu is not a real number", i);
            goto done;
        }
    }
    if (!fr_sys_resid_m(S, x, F, false)) {
        fr_warn("nlnum", "the function is not a list of real numbers at the start point");
        goto done;
    }
    fr_maxabs_m(resid, F, n);
    if (mpfr_zero_p(resid)) { converged = true; goto build; }

    for (int64_t k = 0; k < opts->max_iter; k++) {
        /* UpdateJacobian -> m: a new Jacobian every m steps (the chord step,
         * with the kept one, between) */
        if (!have_jk || k % opts->update_jacobian == 0) {
            if (!fr_sys_jacobian_m(S, x, F, Jk)) {
                fr_warn("nlnum", "non-real Jacobian during iteration");
                goto done;
            }
            have_jk = true;
        }
        for (size_t i = 0; i < n * n; i++) mpfr_set(Jm[i], Jk[i], MPFR_RNDN);
        for (size_t i = 0; i < n; i++) mpfr_set(Ft[i], F[i], MPFR_RNDN);
        if (!fr_lu_solve_m(Jm, Ft, dx, n, bits)) {
            if (polished >= 0) { converged = true; break; }
            /* singular: the least-norm correction while consistent, else
             * ::jsing and the point reached (fr_newton_correction_d) */
            if (!fr_minnorm_solve_m(Jk, F, dx, n, bits)) {
                fr_warn_jsing_m(S->binds, x, n);
                converged = true;
                goto build;
            }
            have_jk = false;                 /* re-evaluate at the next point */
        }
        for (size_t i = 0; i < n; i++) {
            mpfr_mul_d(dx[i], dx[i], opts->damping, MPFR_RNDN);
            if (!mpfr_number_p(dx[i])) {
                if (polished >= 0) { converged = true; break; }
                fr_warn("noconv", "divergence during system Newton");
                goto done;
            }
        }
        if (converged) break;
        fr_maxabs_m(dmax, dx, n);
        fr_maxabs_m(xmag, x, n);
        /* the line search's step clip (fr_ls_clip), the factor into rt */
        double clip = fr_ls_clip_m(rt, dmax, xmag);          /* None too */
        if (mpfr_cmp_ui(rt, 1) < 0) {
            for (size_t i = 0; i < n; i++) mpfr_mul(dx[i], dx[i], rt, MPFR_RNDN);
            mpfr_mul(dmax, dmax, rt, MPFR_RNDN);
        }
        /* step-goal tolerance at the current point: tol_acc + |x| tol_prec */
        mpfr_mul(lim, xmag, tol_prec, MPFR_RNDN);
        mpfr_add(lim, lim, tol_acc, MPFR_RNDN);
        mpfr_set_inf(best, +1);
        bool have = false;
        /* Backtracking as in the machine twin: shorten the step by
         * fr_ls_next_lambda until a trial reduces the residual or the step is
         * within the step goal, keeping the best trial. */
        double lam = 1.0, best_lam = 0.0;
        for (;;) {
            for (size_t i = 0; i < n; i++) {
                mpfr_mul_d(xt[i], dx[i], lam, MPFR_RNDN);
                mpfr_sub(xt[i], x[i], xt[i], MPFR_RNDN);
            }
            bool ok_t = fr_sys_resid_m(S, xt, Ft, false);
            if (ok_t) {
                fr_maxabs_m(rt, Ft, n);
                if (mpfr_cmp(rt, best) < 0 || full_steps) {
                    mpfr_set(best, rt, MPFR_RNDN);
                    best_lam = lam; have = true;
                    for (size_t i = 0; i < n; i++) {
                        mpfr_set(xb[i], xt[i], MPFR_RNDN);
                        mpfr_set(Fb[i], Ft[i], MPFR_RNDN);
                    }
                }
            }
            mpfr_mul_d(step, dmax, lam, MPFR_RNDN);
            if (full_steps || (ok_t && mpfr_cmp(rt, resid) < 0) || mpfr_cmp(step, lim) < 0) break;
            double ratio = NAN;
            if (ok_t) {                       /* rt / resid, as a double */
                mpfr_div(rt, rt, resid, MPFR_RNDN);
                ratio = mpfr_get_d(rt, MPFR_RNDN);
            }
            lam = fr_ls_next_lambda(lam, clip, ratio);
        }
        if (!have) {
            if (polished >= 0) { converged = true; break; }
            fr_warn("nlnum", "the function is not a list of real numbers near the iterate");
            goto done;
        }
        mpfr_mul_d(step, dmax, best_lam, MPFR_RNDN);
        for (size_t i = 0; i < n; i++) {
            mpfr_set(x[i], xb[i], MPFR_RNDN);
            mpfr_set(F[i], Fb[i], MPFR_RNDN);
        }
        mpfr_set(resid, best, MPFR_RNDN);
        fr_fire_monitor(opts->step_monitor);
        if (mpfr_zero_p(resid)) { converged = true; break; }
        fr_maxabs_m(xmag, x, n);
        if (polished >= 0) {
            /* fr_polish_done: at the resolution, stalled, or capped. */
            polished++;
            mpfr_mul_2si(lim, xmag, 4 - numeric_width_precision_bits(bits), MPFR_RNDN);
            mpfr_mul_2si(prev_step, prev_step, -1, MPFR_RNDN);
            if (mpfr_cmp(step, lim) <= 0 || mpfr_cmp(step, prev_step) > 0
                || polished >= FR_POLISH_MAX) { converged = true; break; }
        } else {
            mpfr_mul(lim, xmag, tol_prec, MPFR_RNDN);
            mpfr_add(lim, lim, tol_acc, MPFR_RNDN);
            if (mpfr_cmp(step, lim) < 0 && mpfr_cmp(resid, tol_acc) < 0) polished = 0;
        }
        mpfr_set(prev_step, step, MPFR_RNDN);
    }
    if (!converged && polished >= 0) converged = true;
    if (!converged) {
        fr_warn("cvmit", "failed to converge within %lld iterations",
                (long long)opts->max_iter);
        fr_maxabs_m(xmag, x, n);
        fr_warn_goal(opts, mpfr_get_d(resid, MPFR_RNDN), mpfr_get_d(xmag, MPFR_RNDN));
    }
build: {
        Expr** vals = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        for (size_t i = 0; i < n; i++) vals[i] = expr_new_mpfr_copy(x[i]);
        result = fr_build_rule_list(S->vars, vals, n);
        free(vals);
    }
done:
    fr_mpfr_release(x, n); fr_mpfr_release(F, n); fr_mpfr_release(Ft, n);
    fr_mpfr_release(Fb, n); fr_mpfr_release(xt, n); fr_mpfr_release(xb, n);
    fr_mpfr_release(dx, n); fr_mpfr_release(Jm, n * n); fr_mpfr_release(Jk, n * n);
    mpfr_clears(tol_acc, tol_prec, resid, rt, best, dmax, step, prev_step,
                xmag, lim, im, (mpfr_ptr)0);
    return result;
}
#endif /* USE_MPFR */


/* ------------------------------------------------------------------ *
 *  Entry point                                                        *
 * ------------------------------------------------------------------ */

/* At a WorkingPrecision above machine precision, machine numbers in the
 * function -- literal, or reached through a symbol's value (c = 0.1) -- would
 * make every evaluation a machine one, and the root, tagged with the working
 * precision, wrong from the 17th digit.  As in the reference, FindRoot::precw
 * (once per call) and the function is lifted to the working precision:
 * SetPrecision of its evaluated form, with the variables already blocked.
 * Returns the lifted form of `held` (owned) or NULL to keep `held` as is.
 * The escalated rerun of a machine solve asked for machine numbers: none. */
static Expr* fr_precw_lift_held(const Expr* held, FrOpts* opts) {
#ifdef USE_MPFR
    if (!held || opts->prec_mode != FR_PREC_MPFR || opts->escalated) return NULL;
    char dt[48];
    double d = opts->wp_digits;
    if (d == floor(d) && d < 1e15) snprintf(dt, sizeof dt, "%.0f.", d);
    else snprintf(dt, sizeof dt, "%.15g", d);
    return fm_precw_lift("FindRoot", held, d, dt, &opts->precw_warned, NULL);
#else
    (void)held; (void)opts;
    return NULL;
#endif
}

/* The function and a user Jacobian through fr_precw_lift_held: *f_io and
 * opts->jacobian are replaced by their lifted forms, which the caller frees
 * through *f_own / *jac_own. */
static void fr_precw_lift_inputs(Expr** f_io, FrOpts* opts, Expr** f_own, Expr** jac_own) {
    *f_own = fr_precw_lift_held(*f_io, opts);
    if (*f_own) *f_io = *f_own;
    *jac_own = fr_precw_lift_held(opts->jacobian, opts);
    if (*jac_own) opts->jacobian = *jac_own;
}

/* One scalar root-finding problem, as the entry point decoded it.  All
 * pointers borrowed. */
typedef struct {
    FrMethod   method;
    FrSpecKind kind;
    Expr*      f;                /* normalised function                  */
    Expr *x0, *x1, *xmin, *xmax; /* evaluated spec values (some NULL)    */
    Expr*      deriv;            /* Newton derivative, or NULL for FD    */
    bool       want_complex;
} FrScalarProblem;

/* Run the chosen scalar method at opts->prec_mode.  Returns the root value
 * (caller owns) or NULL after a message -- or, for a machine solve that set
 * *opts->overflow, NULL silently so the caller can rerun in MPFR. */
static Expr* fr_solve_scalar(const FrScalarProblem* P, FrVarBind* bind,
                             const FrOpts* opts) {
    if (P->method == FR_METHOD_BRENT) {
        /* Brent accepts a {var, x0, x1} pair as the bracket, or a
         * full {var, xstart, xmin, xmax} spec -- of real values. */
        Expr *ea, *eb;
        if (P->kind == FR_SPEC_BRACKET)        { ea = P->xmin; eb = P->xmax; }
        else if (P->kind == FR_SPEC_TWO_START) { ea = P->x0;   eb = P->x1;   }
        else {
            fr_warn("bbrac", FR_BBRAC_MSG);
            return NULL;
        }
#ifdef USE_MPFR
        if (opts->prec_mode == FR_PREC_MPFR) {
            return fr_run_brent_mpfr_real(P->f, bind, ea, eb, opts);
        }
#endif
        double a, b;
        if (!fr_expr_to_double_real(ea, &a) || !fr_expr_to_double_real(eb, &b)) {
            fr_warn("bbrac", FR_BBRAC_MSG);
            return NULL;
        }
        return fr_run_brent_real(P->f, bind, a, b, opts);
    } else if (P->method == FR_METHOD_SECANT) {
        /* From a single start the reference takes 0 as the second point (1
         * when the start is 0), read off its EvaluationMonitor. */
        Expr* x1 = P->x1;
        Expr* x1_own = NULL;
        if (P->kind != FR_SPEC_TWO_START) {
            double z;
            bool zero = fr_expr_to_double_real(P->x0, &z) && z == 0.0;
            x1 = x1_own = expr_new_integer(zero ? 1 : 0);
        }
        Expr* r = NULL;
#ifdef USE_MPFR
        if (opts->prec_mode == FR_PREC_MPFR) {
            r = fr_run_secant_mpfr_real(P->f, bind, P->x0, x1, opts);
            expr_free(x1_own);
            return r;
        }
#endif
        double x0, x1d;
        if (!fr_expr_to_double_real(P->x0, &x0)
            || !fr_expr_to_double_real(x1, &x1d)) {
            fr_warn("nlnum", "Secant starting points must be real numbers");
        } else {
            r = fr_run_secant_real(P->f, bind, x0, x1d, opts);
        }
        expr_free(x1_own);
        return r;
    } else if (P->method == FR_METHOD_ACN && opts->prec_mode == FR_PREC_MACHINE) {
        /* "AffineCovariantNewton" from x0 (a bracket's xstart); at a
         * WorkingPrecision above machine precision Newton's iteration runs */
        double complex z0;
        if (!fr_expr_to_complex(P->x0, &z0)) {
            fr_warn("nlnum", "start point not numeric");
            return NULL;
        }
        return fr_run_acn_scalar(P->f, P->deriv, bind, z0, !P->want_complex, opts);
    } else {
#ifdef USE_MPFR
        if (opts->prec_mode == FR_PREC_MPFR) {
            if (P->want_complex)
                return fr_run_newton_mpfr_complex(P->f, P->deriv, bind, P->x0, opts);
            return fr_run_newton_mpfr_real(P->f, P->deriv, bind, P->x0, opts);
        }
#endif
        if (P->want_complex) {
            double complex z0;
            if (!fr_expr_to_complex(P->x0, &z0)) {
                fr_warn("nlnum", "start point not numeric");
                return NULL;
            }
            return fr_run_newton_complex(P->f, P->deriv, bind, z0, opts);
        }
        double x0d;
        if (!fr_expr_to_double_real(P->x0, &x0d)) {
            fr_warn("nlnum", "start point not numeric");
            return NULL;
        }
        return fr_run_newton_real(P->f, P->deriv, bind, x0d, opts);
    }
}

/* ------------------------------------------------------------------ *
 *  Variable rewriting: indexed, vector-valued, complex system starts   *
 * ------------------------------------------------------------------ *
 *
 * The solvers below are keyed on scalar symbols with real (or, for one
 * equation, complex) starts.  Three spellings the reference accepts are
 * reduced to that form by rewriting the call over fresh scalar symbols,
 * solving it, and mapping the rules back (finding #17/#18 of the second
 * optimiser audit; FindMinimum and NMinimize already did the first):
 *
 *   - an indexed variable c[1] (a function with a symbol head other than
 *     List) becomes a fresh symbol, as in FindMinimum;
 *   - a vector variable {v, {v1, ..., vk}} becomes k fresh symbols s_j,
 *     with v -> {s_1, ..., s_k} substituted into the equations (so v . v and
 *     v[[1]] evaluate to their components), and is reported v -> {...};
 *   - a system with a complex start is solved as the real system of twice
 *     the size in the real and imaginary parts, x -> a + I b, equations
 *     Re[F] == 0 && Im[F] == 0 (a holomorphic F makes this exactly complex
 *     Newton; the Jacobian of Re/Im is differenced), and every variable is
 *     reported complex, as the reference does. */

static bool fr_is_list_expr(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* An indexed accessor v[k]: a function whose head is a symbol other than List. */
static bool fr_is_indexed_atom(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name != SYM_List;
}

/* Equations as a List: And[e1, e2, ...] is read as {e1, e2, ...}.  Consumes
 * e; builds a new node (e may be shared). */
static Expr* fr_and_to_list(Expr* e) {
    if (e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_And) {
        size_t m = e->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * (m ? m : 1));
        for (size_t i = 0; i < m; i++) a[i] = expr_copy(e->data.function.args[i]);
        Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, m);
        free(a);
        expr_free(e);
        return l;
    }
    return e;
}

/* A fresh variable symbol FindRoot$k, k counted from 0 per rewrite and
 * skipping names in use (a nested FindRoot's), so repeated calls reuse the
 * same few interned names instead of growing the symbol table. */
static Expr* fr_fresh_symbol(unsigned* k) {
    char buf[64];
    for (;;) {
        snprintf(buf, sizeof(buf), "FindRoot$%u", (*k)++);
        if (!symtab_lookup(buf)) break;
    }
    return expr_new_symbol(buf);
}

/* ------------------------------------------------------------------ *
 *  Equations that are not equations (issue #294)                      *
 * ------------------------------------------------------------------ *
 * The solver reads lhs == rhs as the residual lhs - rhs.  That is only sound
 * while the equation is still an equation: g[t] == g[t], Cos[t] == Cos[t] or
 * 1 == 1 evaluate to True, and their residual is identically 0, so every start
 * point looked like a root and FindRoot returned it.  The reference evaluates
 * the equations first and then rejects a Boolean: FindRoot::nlnum for a scalar
 * equation (or a system whose every component collapsed), FindRoot::eqlist
 * when only some components of a list did, FindRoot::nveq when a conjunction
 * lost a member.  A literal 0 residual (FindRoot[0, {t, 3}]) stays accepted.
 *
 * The test runs on the equations as written, BEFORE {a, b} == {c, d} is
 * threaded into a == c && b == d: a vector equation is ONE equation, so
 * {x, y} == {x, y} is rejected while {x^2, y} == {2, y} -- whose second
 * component cancels -- is solved, as in the reference.  The threaded and
 * rewritten calls that follow re-enter findroot_impl with
 * g_fr_equations_checked set, so their components are not re-tested.
 *
 * Each Equal is evaluated inside Block[{vars}, ...] (an indexed variable c[1]
 * blocks its head c), so a global value of a search variable cannot decide
 * it -- its value leaves the Block under HoldComplete, since the Block's
 * result is otherwise re-evaluated with the globals restored -- and quietly: a function that only makes sense at numbers
 * (NIntegrate[...]) must not print its complaints about the symbolic probe.
 * Only Equal members are probed: a bare expression is a residual already. */

/* Set by a caller that re-enters findroot_impl with equations that were
 * already checked (threaded or rewritten forms); consumed on entry. */
static bool g_fr_equations_checked = false;

/* True for the symbols True / False. */
static bool fr_is_boolean(const Expr* e) {
    return e && e->type == EXPR_SYMBOL
        && (e->data.symbol.name == SYM_True || e->data.symbol.name == SYM_False);
}

/* The variables of the search specification of `res` and their first start
 * values: a scalar {x, x0, ...}, a system {{x, x0}, {y, y0}, ...}, or the
 * system given as separate arguments {x, x0}, {y, y0}, ....  Borrowed
 * pointers; false when the spec is of no such shape (the caller then leaves
 * the diagnosis to the solver). */
static bool fr_spec_vars(const Expr* res, const Expr*** vars, const Expr*** x0s, size_t* n) {
    const Expr* spec = res->data.function.args[1];
    if (!fr_is_list_expr(spec) || spec->data.function.arg_count == 0) return false;
    bool sys = fr_is_list_expr(spec->data.function.args[0]);
    size_t m = 1;
    const Expr* const* specs = &spec;
    if (sys) {
        m = spec->data.function.arg_count;
        specs = (const Expr* const*)spec->data.function.args;
    } else {
        /* FindRoot[eqns, {x, x0}, {y, y0}, ...] */
        size_t argc = res->data.function.arg_count;
        while (1 + m < argc && fr_is_list_expr(res->data.function.args[1 + m])
               && res->data.function.args[1 + m]->data.function.arg_count >= 2) m++;
        specs = (const Expr* const*)res->data.function.args + 1;
    }
    *vars = malloc(sizeof(Expr*) * m);
    *x0s = malloc(sizeof(Expr*) * m);
    for (size_t i = 0; i < m; i++) {
        if (!fr_is_list_expr(specs[i]) || specs[i]->data.function.arg_count < 2) {
            free(*vars); free(*x0s);
            return false;
        }
        (*vars)[i] = specs[i]->data.function.args[0];
        (*x0s)[i] = specs[i]->data.function.args[1];
    }
    *n = m;
    return true;
}

/* The Block variable list {x, y, c, ...} that localizes the search variables
 * vars[0..nv): a symbol itself, an indexed variable c[1] its head c (once). */
static Expr* fr_block_scope(const Expr** vars, size_t nv) {
    Expr** scope = malloc(sizeof(Expr*) * (nv ? nv : 1));
    size_t ns = 0;
    for (size_t i = 0; i < nv; i++) {
        const Expr* v = vars[i];
        const Expr* s = v->type == EXPR_SYMBOL ? v
                      : fr_is_indexed_atom(v) ? v->data.function.head : NULL;
        if (!s) continue;
        bool dup = false;                     /* c[1], c[2] block c once */
        for (size_t j = 0; j < ns && !dup; j++)
            dup = scope[j]->data.symbol.name == s->data.symbol.name;
        if (!dup) scope[ns++] = expr_copy((Expr*)s);
    }
    Expr* blockvars = expr_new_function(expr_new_symbol(SYM_List), scope, ns);
    free(scope);
    return blockvars;
}

/* `e` evaluated inside Block[{vars}, ...] -- the search variables symbolic,
 * whatever global values they carry -- and quietly; the value leaves the Block
 * under HoldComplete so the restored globals cannot reach it.  *unwound is set
 * when an Abort or a timeout is pending (the value is then meaningless). */
static Expr* fr_eval_symbolic(const Expr* e, Expr* blockvars, bool* unwound) {
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_copy((Expr*)e) }, 1);
    Expr* app = expr_new_function(expr_new_symbol(SYM_Apply),
        (Expr*[]){ expr_new_symbol(SYM_HoldComplete), lst }, 2);
    Expr* blk = expr_new_function(expr_new_symbol(SYM_Block),
        (Expr*[]){ expr_copy(blockvars), app }, 2);
    mth_msg_suppress_push();
    unsigned long fired = mth_msg_fired_count();
    Expr* held = eval_and_free(blk);
    mth_msg_fired_restore(fired);
    mth_msg_suppress_pop();
    *unwound = eval_unwind_pending();
    if (head_is(held, SYM_HoldComplete) && held->data.function.arg_count == 1) {
        Expr* v = held->data.function.args[0];
        held->data.function.args[0] = NULL;
        expr_free(held);
        return v;
    }
    return held;
}

/* Returns true (with the message issued) when the equations of `res` =
 * FindRoot[eqns, spec, ...] are Boolean, so the call must stay unevaluated. */
static bool fr_reject_boolean_equations(const Expr* res) {
    const Expr* eqs = res->data.function.args[0];
    bool conj = head_is(eqs, SYM_And);
    bool multi = conj || fr_is_list_expr(eqs);
    size_t m = multi ? eqs->data.function.arg_count : 1;
    const Expr* const* comp = multi ? (const Expr* const*)eqs->data.function.args : &eqs;

    /* nothing to decide unless some member is an equation or a Boolean */
    bool any = false;
    for (size_t i = 0; i < m && !any; i++)
        any = head_is(comp[i], SYM_Equal) || fr_is_boolean(comp[i]);
    if (!any) return false;

    const Expr **vars = NULL, **x0s = NULL;
    size_t nv = 0;
    if (!fr_spec_vars(res, &vars, &x0s, &nv)) return false;
    Expr* blockvars = fr_block_scope(vars, nv);

    /* the members, Equal ones evaluated in the Block, quietly */
    Expr** val = malloc(sizeof(Expr*) * m);
    size_t ntriv = 0;
    bool unwound = false;
    for (size_t i = 0; i < m; i++) {
        if (!unwound && head_is(comp[i], SYM_Equal))
            val[i] = fr_eval_symbolic(comp[i], blockvars, &unwound);
        else
            val[i] = expr_copy((Expr*)comp[i]);
        if (fr_is_boolean(val[i])) ntriv++;
    }
    expr_free(blockvars);

    bool reject = unwound || ntriv > 0;
    if (!unwound && ntriv > 0) {
        Expr* shown = expr_new_function(expr_new_symbol(SYM_List), val, m);
        val = NULL;                              /* consumed */
        if (ntriv == m) {
            /* FindRoot::nlnum, at the start point as the reference reports it */
            Expr** vv = malloc(sizeof(Expr*) * nv);
            Expr** pv = malloc(sizeof(Expr*) * nv);
            for (size_t i = 0; i < nv; i++) {
                vv[i] = expr_copy((Expr*)vars[i]);
                pv[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                                                        (Expr*[]){ expr_copy((Expr*)x0s[i]) }, 1));
            }
            Expr* ve = expr_new_function(expr_new_symbol(SYM_List), vv, nv);
            Expr* pe = expr_new_function(expr_new_symbol(SYM_List), pv, nv);
            free(vv); free(pv);
            char* fs = expr_to_string(shown);
            char* vs = expr_to_string(ve);
            char* ps = expr_to_string(pe);
            fr_warn("nlnum", "The function value %s is not a list of numbers with "
                    "dimensions {%zu} at %s = %s.", fs ? fs : "?", m, vs ? vs : "?",
                    ps ? ps : "?");
            free(fs); free(vs); free(ps);
            expr_free(ve); expr_free(pe);
        } else if (conj) {
            /* the conjunction drops its True members: fewer equations */
            char* rs = expr_to_string((Expr*)res);
            fr_warn("nveq", "The number of equations does not match the number of "
                    "variables in %s.", rs ? rs : "?");
            free(rs);
        } else {
            char* fs = expr_to_string(shown);
            fr_warn("eqlist", "In the first argument %s only some of the components "
                    "are equations.", fs ? fs : "?");
            free(fs);
        }
        expr_free(shown);
    }
    if (val) {
        for (size_t i = 0; i < m; i++) expr_free(val[i]);
        free(val);
    }
    free(vars); free(x0s);
    return reject;
}

/* findroot_impl on a rewritten call whose equations were already checked;
 * `call` is consumed. */
static Expr* findroot_impl(Expr* res);
static Expr* fr_impl_checked(Expr* call) {
    g_fr_equations_checked = true;
    Expr* out = findroot_impl(call);       /* consumes the flag on entry */
    expr_free(call);
    return out;
}

/* *handled = false when the call needs no rewrite; otherwise the result (or
 * NULL: the call stays unevaluated, messages already issued). */
static Expr* fr_rewrite_solve(Expr* res, size_t pos_end, bool* handled) {
    *handled = false;
    Expr* f_raw = res->data.function.args[0];
    Expr* var_spec = res->data.function.args[1];
    if (!fr_is_list_expr(var_spec) || var_spec->data.function.arg_count == 0) return NULL;
    bool sys = fr_is_list_expr(var_spec->data.function.args[0]);
    size_t ns = sys ? var_spec->data.function.arg_count : 1;
    Expr* const* specs = sys ? var_spec->data.function.args : &var_spec;
    for (size_t i = 0; i < ns; i++)
        if (!fr_is_list_expr(specs[i]) || specs[i]->data.function.arg_count < 2) return NULL;

    /* Classify: indexed / vector variables (stage 1), else a complex start
     * in a system (stage 2). */
    bool stage1 = false, any_cplx = false;
    Expr** starts = calloc(ns, sizeof(Expr*));
    for (size_t i = 0; i < ns; i++) {
        Expr* v = specs[i]->data.function.args[0];
        starts[i] = eval_and_free(expr_copy(specs[i]->data.function.args[1]));
        if (fr_is_indexed_atom(v)) stage1 = true;
        if (fr_is_list_expr(starts[i]) && specs[i]->data.function.arg_count == 2
            && (v->type == EXPR_SYMBOL || fr_is_indexed_atom(v))) stage1 = true;
        if (fr_is_complex_value(starts[i])) any_cplx = true;
    }
    bool stage2 = !stage1 && any_cplx && ns > 1;
    if (stage2) {
        /* only plain symbol variables with {x, x0} specs, and no user Jacobian */
        for (size_t i = 0; i < ns && stage2; i++)
            if (specs[i]->data.function.args[0]->type != EXPR_SYMBOL
                || specs[i]->data.function.arg_count != 2 || fr_is_list_expr(starts[i]))
                stage2 = false;
        for (size_t i = pos_end; i < res->data.function.arg_count && stage2; i++) {
            Expr* o = res->data.function.args[i];
            if (o->type == EXPR_FUNCTION && o->data.function.arg_count == 2
                && o->data.function.args[0]->type == EXPR_SYMBOL
                && o->data.function.args[0]->data.symbol.name == SYM_Jacobian)
                stage2 = false;
        }
    }
    if (!stage1 && !stage2) {
        for (size_t i = 0; i < ns; i++) expr_free(starts[i]);
        free(starts);
        return NULL;
    }
    *handled = true;
    unsigned fresh_k = 0;

    /* from[i] -> to[i] substitutions; the new specs; synthesized names.
     * Each original spec yields k (a k-vector), 2 (stage 2) or 1 new specs. */
    size_t cap = 0;
    for (size_t i = 0; i < ns; i++)
        cap += (stage1 && fr_is_list_expr(starts[i]) && specs[i]->data.function.arg_count == 2)
             ? starts[i]->data.function.arg_count : stage2 ? 2 : 1;
    size_t nfrom = 0, nnew = 0, nsyn = 0;
    Expr** from = malloc(sizeof(Expr*) * ns);
    Expr** to   = malloc(sizeof(Expr*) * ns);
    Expr** nspecs = malloc(sizeof(Expr*) * (cap ? cap : 1));
    const char** syn = malloc(sizeof(char*) * (cap ? cap : 1));
    size_t* width = calloc(ns, sizeof(size_t));   /* new specs per original var */
    const char** heads = malloc(sizeof(char*) * (ns ? ns : 1));
    size_t nheads = 0;
    for (size_t i = 0; i < ns; i++) {
        Expr* v = specs[i]->data.function.args[0];
        size_t sc = specs[i]->data.function.arg_count;
        if (fr_is_indexed_atom(v)) {
            const char* hn = v->data.function.head->data.symbol.name;
            bool seen = false;
            for (size_t j = 0; j < nheads; j++) if (heads[j] == hn) seen = true;
            if (!seen) heads[nheads++] = hn;
        }
        if (stage1 && fr_is_list_expr(starts[i]) && sc == 2) {
            size_t k = starts[i]->data.function.arg_count;
            Expr** comps = malloc(sizeof(Expr*) * (k ? k : 1));
            for (size_t j = 0; j < k; j++) {
                Expr* fs = fr_fresh_symbol(&fresh_k);
                syn[nsyn++] = fs->data.symbol.name;
                comps[j] = expr_copy(fs);
                nspecs[nnew++] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                    fs, expr_copy(starts[i]->data.function.args[j]) }, 2);
            }
            from[nfrom] = v; to[nfrom++] = expr_new_function(expr_new_symbol(SYM_List), comps, k);
            free(comps);
            width[i] = k;
        } else if (stage1 && v->type == EXPR_SYMBOL) {
            nspecs[nnew++] = expr_copy(specs[i]);
            width[i] = 1;
        } else if (stage1) {
            Expr* fs = fr_fresh_symbol(&fresh_k);
            syn[nsyn++] = fs->data.symbol.name;
            /* a new node: expr_copy shares, so the spec must not be edited */
            Expr** sa = malloc(sizeof(Expr*) * sc);
            sa[0] = expr_copy(fs);
            for (size_t j = 1; j < sc; j++) sa[j] = expr_copy(specs[i]->data.function.args[j]);
            nspecs[nnew++] = expr_new_function(expr_new_symbol(SYM_List), sa, sc);
            free(sa);
            from[nfrom] = v; to[nfrom++] = fs;
            width[i] = 1;
        } else {                               /* stage 2: x -> a + I b */
            Expr* a = fr_fresh_symbol(&fresh_k);
            Expr* b = fr_fresh_symbol(&fresh_k);
            syn[nsyn++] = a->data.symbol.name;
            syn[nsyn++] = b->data.symbol.name;
            Expr* re = eval_and_free(expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(starts[i]) }, 1));
            Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im), (Expr*[]){ expr_copy(starts[i]) }, 1));
            nspecs[nnew++] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(a), re }, 2);
            nspecs[nnew++] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(b), im }, 2);
            from[nfrom] = v;
            to[nfrom++] = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ a,
                expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_symbol(SYM_I), b }, 2) }, 2);
            width[i] = 2;
        }
    }

    /* The equations over the fresh symbols: evaluated with the indexed heads
     * localized (a global c[1] = 5 must not capture the variable), then
     * substituted and evaluated again (v . v of the components). */
    NmHeadSave* hs = calloc(nheads ? nheads : 1, sizeof(NmHeadSave));
    nm_heads_localize(hs, heads, nheads);
    Expr* fe = eval_and_free(expr_copy(f_raw));
    Expr* fs2 = nm_subst(fe, from, to, nfrom);
    expr_free(fe);
    fe = fr_and_to_list(eval_and_free(fs2));
    nm_heads_restore(hs, nheads);
    free(hs);
    if (stage2) {
        /* each equation lhs == rhs (or expression) -> Re[lhs - rhs], Im[lhs - rhs] */
        Expr* lst = fr_is_list_expr(fe) ? fe
                  : expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ fe }, 1);
        size_t m = lst->data.function.arg_count;
        Expr** parts = malloc(sizeof(Expr*) * (m ? 2 * m : 1));
        for (size_t i = 0; i < m; i++) {
            Expr* c = fr_normalize_eqn(lst->data.function.args[i]);
            parts[2 * i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(c) }, 1));
            parts[2 * i + 1] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im), (Expr*[]){ c }, 1));
        }
        expr_free(lst);
        fe = expr_new_function(expr_new_symbol(SYM_List), parts, 2 * m);
        free(parts);
    }

    /* The rewritten call (a single scalar spec stays a scalar spec). */
    Expr* vs = (nnew == 1 && !sys) ? expr_copy(nspecs[0])
             : expr_new_function(expr_new_symbol(SYM_List), nspecs, nnew);
    if (nnew == 1 && !sys) expr_free(nspecs[0]);
    size_t argc = res->data.function.arg_count;
    size_t nargc = 2 + (argc - pos_end);
    Expr** na = malloc(sizeof(Expr*) * nargc);
    na[0] = fe; na[1] = vs;
    for (size_t i = pos_end; i < argc; i++) na[2 + i - pos_end] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_new_symbol(SYM_FindRoot), na, nargc);
    free(na);
    /* the equations were checked as written; fe holds them evaluated */
    Expr* sol = fr_impl_checked(call);

    /* Map the rules back onto the original variables. */
    Expr* out = NULL;
    if (sol && fr_is_list_expr(sol)) {
        size_t nr = sol->data.function.arg_count;
        Expr** vals = sol->data.function.args;   /* Rule[fresh, value] in spec order */
        Expr** rules = malloc(sizeof(Expr*) * ns);
        size_t pos = 0;
        bool ok = true;
        size_t nbuilt = 0;
        for (size_t i = 0; i < ns && ok; i++) {
            Expr* v = specs[i]->data.function.args[0];
            size_t w = width[i];
            if (pos + w > nr) { ok = false; break; }
            for (size_t j = 0; j < w; j++)
                if (!head_is(vals[pos + j], SYM_Rule)) ok = false;
            if (!ok) break;
            Expr* val;
            if (stage2) {
                val = make_complex(expr_copy(vals[pos]->data.function.args[1]),
                                   expr_copy(vals[pos + 1]->data.function.args[1]));
            } else if (fr_is_list_expr(starts[i]) && specs[i]->data.function.arg_count == 2) {
                Expr** el = malloc(sizeof(Expr*) * (w ? w : 1));
                for (size_t j = 0; j < w; j++) el[j] = expr_copy(vals[pos + j]->data.function.args[1]);
                val = expr_new_function(expr_new_symbol(SYM_List), el, w);
                free(el);
            } else {
                val = expr_copy(vals[pos]->data.function.args[1]);
            }
            pos += w;
            rules[i] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_copy(v), val }, 2);
            nbuilt++;
        }
        if (ok) out = expr_new_function(expr_new_symbol(SYM_List), rules, ns);
        else for (size_t i = 0; i < nbuilt; i++) expr_free(rules[i]);
        free(rules);
    }
    expr_free(sol);
    for (size_t i = 0; i < nfrom; i++) expr_free(to[i]);
    free(from); free(to); free(nspecs); free(width); free(heads);
    for (size_t i = 0; i < ns; i++) expr_free(starts[i]);
    free(starts);
    for (size_t i = 0; i < nsyn; i++) symtab_remove_symbol(syn[i]);
    free(syn);
    return out;
}

/* The first argument of the top-level call evaluated once with the search
 * variables symbolic, as FindRoot (HoldAll) is specified to do before it
 * iterates numerically: an equation held in a variable (eqn = a - r == 0) is
 * then seen as an equation, and D[f[y], y] is 2 y before any trial value of y
 * reaches it (issue #255).  NULL when that changes nothing (or the spec has no
 * readable variables); otherwise the rewritten call, owned. */
/* True when the first argument `f` AS WRITTEN is already a numeric function
 * of the variables: with each symbol variable Block-bound to its numeric start
 * value, every residual component (lhs - rhs of an Equal, else the member
 * itself) evaluates to a number.  Iterating on `f` directly is then never less
 * accurate than on its symbolic evaluation -- ChebyshevT[50, x] is evaluated
 * by its stable recurrence, not as the expanded degree-50 polynomial whose
 * cancellation costs eleven digits.  Quiet; false for any other spec shape. */
static bool fr_numeric_as_written(const Expr* f, const Expr** vars, const Expr** x0s,
                                  size_t nv, bool* unwound) {
    bool conj = head_is(f, SYM_And);
    bool multi = conj || fr_is_list_expr(f);
    size_t m = multi ? f->data.function.arg_count : 1;
    const Expr* const* comp = multi ? (const Expr* const*)f->data.function.args : &f;
    if (m == 0) return false;
    Expr** bind = malloc(sizeof(Expr*) * (nv ? nv : 1));
    for (size_t i = 0; i < nv; i++) {
        if (vars[i]->type != EXPR_SYMBOL) {
            for (size_t j = 0; j < i; j++) expr_free(bind[j]);
            free(bind);
            return false;
        }
        bind[i] = expr_new_function(expr_new_symbol(SYM_Set), (Expr*[]){
            expr_copy((Expr*)vars[i]),
            expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){ expr_copy((Expr*)x0s[i]) }, 1) }, 2);
    }
    Expr* blockvars = expr_new_function(expr_new_symbol(SYM_List), bind, nv);
    free(bind);
    Expr** rs = malloc(sizeof(Expr*) * m);
    for (size_t i = 0; i < m; i++) {
        const Expr* c = comp[i];
        if (head_is(c, SYM_Equal) && c->data.function.arg_count == 2)
            rs[i] = expr_new_function(expr_new_symbol(SYM_Subtract), (Expr*[]){
                expr_copy(c->data.function.args[0]), expr_copy(c->data.function.args[1]) }, 2);
        else
            rs[i] = expr_copy((Expr*)c);
    }
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), rs, m);
    free(rs);
    Expr* test = expr_new_function(expr_new_symbol(SYM_VectorQ),
        (Expr*[]){ lst, expr_new_symbol(SYM_NumericQ) }, 2);
    Expr* blk = expr_new_function(expr_new_symbol(SYM_Block),
        (Expr*[]){ blockvars, test }, 2);
    mth_msg_suppress_push();
    unsigned long fired = mth_msg_fired_count();
    Expr* v = eval_and_free(blk);
    mth_msg_fired_restore(fired);
    mth_msg_suppress_pop();
    *unwound = eval_unwind_pending();
    bool ok = !*unwound && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    expr_free(v);
    return ok;
}

static Expr* fr_symbolic_call(Expr* res, bool* unwound) {
    *unwound = false;
    if (res->data.function.arg_count < 2) return NULL;
    const Expr **vars = NULL, **x0s = NULL;
    size_t nv = 0;
    if (!fr_spec_vars(res, &vars, &x0s, &nv)) return NULL;
    Expr* blockvars = fr_block_scope(vars, nv);
    Expr* f = fr_eval_symbolic(res->data.function.args[0], blockvars, unwound);
    expr_free(blockvars);
    if (*unwound || expr_eq(f, res->data.function.args[0]) ||
        fr_numeric_as_written(res->data.function.args[0], vars, x0s, nv, unwound)) {
        free(vars); free(x0s);
        expr_free(f);
        return NULL;
    }
    free(vars); free(x0s);
    size_t argc = res->data.function.arg_count;
    Expr** na = malloc(argc * sizeof(Expr*));
    na[0] = f;
    for (size_t i = 1; i < argc; i++) na[i] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), na, argc);
    free(na);
    return call;
}

/* Set while the call re-entering findroot_impl carries the symbolically
 * evaluated first argument; consumed on entry. */
static bool g_fr_symbolic_done = false;

static Expr* findroot_impl(Expr* res) {
    bool checked = g_fr_equations_checked;
    g_fr_equations_checked = false;        /* a nested FindRoot is checked anew */
    bool symbolic_done = g_fr_symbolic_done;
    g_fr_symbolic_done = false;
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    if (!checked && !symbolic_done) {
        bool unwound = false;
        Expr* call = fr_symbolic_call(res, &unwound);
        if (unwound) return NULL;
        if (call) {
            g_fr_symbolic_done = true;
            Expr* out = findroot_impl(call);
            expr_free(call);
            return out;
        }
    }
    /* g[t] == g[t] is True, not an equation (issue #294); before threading */
    if (!checked && res->data.function.arg_count >= 2 && fr_reject_boolean_equations(res))
        return NULL;
    /* {a, b} == {c, d} is read as a == c && b == d (issue #161); the threaded
     * call is solved here, its components already checked above */
    { Expr* te = equation_lists_call(res, 0, false); if (te) return fr_impl_checked(te); }
    size_t argc = res->data.function.arg_count;
    if (argc < 2) {
        fr_warn("argt", "needs at least 2 arguments; got %zu", argc);
        return NULL;
    }

    /* Peel trailing options. */
    size_t pos_end = argc;
    while (pos_end > 0 && fr_is_option_arg(res->data.function.args[pos_end - 1])) {
        pos_end--;
    }
    /* Reject any trailing Rule[sym, _] whose name is not recognised. */
    for (size_t i = pos_end; i < argc; i++) {
        if (!fr_is_option_arg(res->data.function.args[i])) {
            fr_warn("badopt", "unrecognised option in trailing position");
            return NULL;
        }
    }
    /* FindRoot[eqns, {x, x0}, {y, y0}, ...]: the variable specs given as
     * separate arguments are the list of specs (audit FindRoot#1). */
    if (pos_end > 2) {
        bool all_specs = true;
        for (size_t i = 1; i < pos_end && all_specs; i++) {
            const Expr* sp = res->data.function.args[i];
            all_specs = sp->type == EXPR_FUNCTION && sp->data.function.head->type == EXPR_SYMBOL &&
                        sp->data.function.head->data.symbol.name == SYM_List &&
                        sp->data.function.arg_count >= 2;
        }
        if (all_specs) {
            size_t nsp = pos_end - 1;
            Expr** sps = malloc(nsp * sizeof(Expr*));
            for (size_t i = 0; i < nsp; i++) sps[i] = expr_copy(res->data.function.args[1 + i]);
            Expr* spl = expr_new_function(expr_new_symbol(SYM_List), sps, nsp);
            free(sps);
            size_t nargc = 2 + (argc - pos_end);
            Expr** na = malloc(nargc * sizeof(Expr*));
            na[0] = expr_copy(res->data.function.args[0]);
            na[1] = spl;
            for (size_t i = pos_end; i < argc; i++) na[2 + i - pos_end] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), na, nargc);
            free(na);
            return fr_impl_checked(call);
        }
    }
    if (pos_end != 2) {
        /* trailing positional arguments are search specifications */
        for (size_t i = 2; i < pos_end; i++) {
            const Expr* sp = res->data.function.args[i];
            if (fr_is_list_expr(sp) && sp->data.function.arg_count >= 1
                && sp->data.function.arg_count <= 5) continue;
            char* ss = expr_to_string((Expr*)sp);
            fr_warn("fdss", "Search specification %s should be a list with 1 to 5 elements.",
                    ss ? ss : "?");
            free(ss);
            return NULL;
        }
        fr_warn("argt", "needs exactly 2 positional arguments (got %zu)", pos_end);
        return NULL;
    }
    {
        bool handled = false;
        Expr* rw = fr_rewrite_solve(res, pos_end, &handled);
        if (handled) return rw;
    }

    /* Default options. */
    FrOpts opts;
    opts.method = FR_METHOD_AUTOMATIC;
    opts.prec_mode = FR_PREC_MACHINE;
    opts.wp_bits = 0;
    opts.max_iter = 100;
    /* Uniform numerical-function contract: AccuracyGoal defaults to
     * MachinePrecision, PrecisionGoal to Automatic (both == WorkingPrecision/2,
     * filled in below). Both must be negative sentinels so the resolution at
     * the bottom of this block scales them with WorkingPrecision -- a positive
     * literal here pinned the accuracy goal at ~16 digits regardless of
     * WorkingPrecision, so FindRoot[..., WorkingPrecision -> 100] stopped its
     * MPFR Newton at |f| < 10^-16 and returned ~19 correct digits while
     * labelling the result Precision 100. */
    opts.acc_goal_digits = NC_GOAL_MACHINE;
    opts.prec_goal_digits = NC_GOAL_AUTO;
    opts.damping = 1.0;
    opts.step_control = FR_STEP_LINESEARCH;
    opts.update_jacobian = 1;
    opts.acn_lambda0 = 1.0;
    opts.acn_lambda_min = 1e-4;
    opts.jac_mode = FR_JAC_AUTO;
    opts.no_compile = false;
    opts.wp_digits = NUMERIC_MACHINE_PRECISION_DIGITS;
    opts.precw_warned = false;
    opts.jacobian = NULL;
    opts.step_monitor = NULL;
    opts.eval_monitor = NULL;
    opts.main_f = NULL;
    opts.ac_f = NULL; opts.ac_f_prec = NULL;
    opts.main_d = NULL;
    opts.ac_d = NULL; opts.ac_d_prec = NULL;
    opts.overflow = NULL;
    opts.escalated = false;

    for (size_t i = pos_end; i < argc; i++) {
        if (!fr_apply_option(res->data.function.args[i], &opts)) return NULL;
    }

    /* Resolve any Automatic (NC_GOAL_AUTO) goal to half the working precision in
     * decimal digits; MachinePrecision / explicit / Infinity goals pass through. */
    double wp_digits;
    if (opts.prec_mode == FR_PREC_MACHINE) wp_digits = NUMERIC_MACHINE_PRECISION_DIGITS;
    else                                    wp_digits = numeric_bits_to_digits(opts.wp_bits);
    if (opts.acc_goal_digits  < 0.0) opts.acc_goal_digits  = wp_digits / 2.0;
    if (opts.prec_goal_digits < 0.0) opts.prec_goal_digits = wp_digits / 2.0;

    Expr* f_raw    = res->data.function.args[0];
    Expr* var_spec = res->data.function.args[1];

    /* Detect system vs scalar by inspecting var_spec: a List whose
     * elements are themselves Lists ⇒ system. */
    bool is_system = false;
    if (var_spec->type == EXPR_FUNCTION
        && var_spec->data.function.head->type == EXPR_SYMBOL
        && var_spec->data.function.head->data.symbol.name == SYM_List
        && var_spec->data.function.arg_count > 0) {
        Expr* first = var_spec->data.function.args[0];
        if (first->type == EXPR_FUNCTION
            && first->data.function.head->type == EXPR_SYMBOL
            && first->data.function.head->data.symbol.name == SYM_List) {
            is_system = true;
        }
    }

    /* FindRoot#3: several equations in a single variable are an
     * overdetermined system -- FindRoot::systno, as for {x^2 + y^2 == 1} in two
     * variables (the scalar path read the List value as a non-real f). */
    if (!is_system && f_raw->type == EXPR_FUNCTION &&
        f_raw->data.function.head->type == EXPR_SYMBOL &&
        f_raw->data.function.head->data.symbol.name == SYM_List &&
        f_raw->data.function.arg_count > 1) {
        fr_warn("systno", "system size %zu does not match %zu variables",
                (size_t)f_raw->data.function.arg_count, (size_t)1);
        return NULL;
    }

    /* ============================================================== *
     *  System path                                                    *
     * ============================================================== */
    if (is_system && opts.method == FR_METHOD_BRENT) {
        fr_warn("bbrac", FR_BBRAC_MSG);                /* univariate only */
        return NULL;
    }
    if (is_system) {
        size_t nvars = var_spec->data.function.arg_count;
        Expr** vars = malloc(sizeof(Expr*) * nvars);
        Expr** x0s  = malloc(sizeof(Expr*) * nvars);
        for (size_t i = 0; i < nvars; i++) { vars[i] = NULL; x0s[i] = NULL; }
        FrVarBind* binds = calloc(nvars, sizeof(FrVarBind));
        Expr* fnorm = NULL;
        Expr *f_lift = NULL, *jac_lift = NULL;   /* fr_precw_lift_inputs */
        Expr* out = NULL;
        double* xvec = NULL;
        FrSys sys;
        memset(&sys, 0, sizeof sys);

        for (size_t i = 0; i < nvars; i++) {
            Expr* sub = var_spec->data.function.args[i];
            Expr *u, *x1, *xmin, *xmax;
            FrSpecKind k = fr_parse_var_spec(sub, &u, &x0s[i], &x1, &xmin, &xmax);
            expr_free(x1); expr_free(xmin); expr_free(xmax);
            if (k != FR_SPEC_SINGLE) {
                fr_warn("ivar", "system variable spec %zu malformed (must be {var, x0})", i);
                goto sys_cleanup;
            }
            vars[i] = u;
        }
        /* Snapshot+clear OwnValues for each variable BEFORE installing
         * starting bindings, so cross-variable references in start
         * expressions were already resolved during fr_parse_var_spec. */
        for (size_t i = 0; i < nvars; i++) {
            fr_bind_snapshot(&binds[i], vars[i]->data.symbol.name);
        }

        Expr* f_sys = f_raw;
        fr_precw_lift_inputs(&f_sys, &opts, &f_lift, &jac_lift);
        fnorm = fr_normalize_eqn_list(f_sys);
        /* Check for complex starts (system complex path not in v1). */
        for (size_t i = 0; i < nvars; i++) {
            if (fr_is_complex_value(x0s[i])) {
                fr_warn("syscplx", "complex starts in systems are not yet supported");
                goto sys_cleanup;
            }
        }
        bool machine = (opts.prec_mode == FR_PREC_MACHINE);
        xvec = malloc(sizeof(double) * nvars);
        for (size_t i = 0; i < nvars; i++) {
            if (!fr_expr_to_double_real(x0s[i], &xvec[i])) {
                fr_warn("nlnum", "start value %zu is not numeric", i);
                goto sys_cleanup;
            }
        }
        sys.comps = fnorm;
        sys.m = fnorm->data.function.arg_count;
        sys.n = nvars;
        sys.vars = vars;
        sys.binds = binds;
        sys.opts = &opts;
        sys.qopts = opts;
        sys.qopts.eval_monitor = NULL;
        sys.w = malloc(sizeof(size_t) * (sys.m > 0 ? sys.m : 1));
        for (size_t i = 0; i < sys.m; i++) sys.w[i] = 1;
        if (sys.m != nvars) {
            /* Fewer equations than unknowns: some are vector equations
             * F[x, y] == {a, b}.  Their widths are read off the values at the
             * start point, at the working precision. */
            Expr** xs = malloc(sizeof(Expr*) * nvars);
            for (size_t i = 0; i < nvars; i++) {
#ifdef USE_MPFR
                if (!machine) {
                    mpfr_t re, im;
                    bool dummy;
                    mpfr_inits2(opts.wp_bits, re, im, (mpfr_ptr)0);
                    get_approx_mpfr(x0s[i], re, im, &dummy);
                    xs[i] = expr_new_mpfr_copy(re);
                    mpfr_clears(re, im, (mpfr_ptr)0);
                    continue;
                }
#endif
                xs[i] = expr_new_real(xvec[i]);
            }
            bool wok = fr_sys_measure(&sys, xs);
            /* the probe left the variables bound to the start point */
            for (size_t i = 0; i < nvars; i++) fr_bind_clear(&binds[i]);
            for (size_t i = 0; i < nvars; i++) expr_free(xs[i]);
            free(xs);
            if (!wok) goto sys_cleanup;
        }
        if (!fr_sys_setup(&sys, machine && !opts.no_compile)) goto sys_cleanup;
#ifdef USE_MPFR
        if (!machine) {           /* AffineCovariantNewton too: Newton's iteration */
            out = fr_run_newton_system_mpfr(&sys, x0s);
            goto sys_cleanup;
        }
#endif
        out = opts.method == FR_METHOD_ACN ? fr_run_acn_system_real(&sys, xvec)
                                           : fr_run_newton_system_real(&sys, xvec);

    sys_cleanup:
        for (size_t i = 0; i < nvars; i++) fr_bind_restore(&binds[i]);
        for (size_t i = 0; i < nvars; i++) expr_free(x0s[i]);
        free(x0s);
        free(vars);
        free(binds);
        free(xvec);
        fr_sys_free(&sys);
        expr_free(fnorm);
        expr_free(f_lift);
        expr_free(jac_lift);
        return out;
    }

    /* ============================================================== *
     *  Scalar path                                                    *
     * ============================================================== */
    Expr* var = NULL;
    Expr *x0_e = NULL, *x1_e = NULL, *xmin_e = NULL, *xmax_e = NULL;
    FrSpecKind kind = fr_parse_var_spec(var_spec, &var,
                                        &x0_e, &x1_e, &xmin_e, &xmax_e);
    if (kind == FR_SPEC_BAD) {
        fr_warn("ivar", "variable spec must be {var, x0}, {var, x0, x1}, or {var, xstart, xmin, xmax}");
        expr_free(x0_e); expr_free(x1_e); expr_free(xmin_e); expr_free(xmax_e);
        return NULL;
    }

    FrVarBind bind = {0};
    fr_bind_snapshot(&bind, var->data.symbol.name);

    Expr *f_lift = NULL, *jac_lift = NULL;
    Expr* f_one = f_raw;
    fr_precw_lift_inputs(&f_one, &opts, &f_lift, &jac_lift);
    /* {eq} in one variable is the equation eq (the reference's {x -> 1.41421}
     * for FindRoot[{x^2 == 2}, {x, 1}]; longer lists are ::systno above) */
    if (fr_is_list_expr(f_one) && f_one->data.function.arg_count == 1)
        f_one = f_one->data.function.args[0];
    Expr* fnorm = fr_normalize_eqn(f_one);
    expr_free(f_lift);
    Expr* result = NULL;

    /* Choose method. */
    FrMethod method = opts.method;
    if (method == FR_METHOD_AUTOMATIC) {
        if      (kind == FR_SPEC_BRACKET)   method = FR_METHOD_BRENT;
        else if (kind == FR_SPEC_TWO_START) method = FR_METHOD_SECANT;
        else                                method = FR_METHOD_NEWTON;
    }

    /* Detect complex search. */
    bool want_complex = fr_is_complex_value(x0_e);

    /* Auto-compile the function for the scalar, machine-precision, real path.
     * The compiled program has real inputs, so complex/MPFR searches never use
     * it (fr_eval_with_bindings guards on spec.mode and a real argument). */
    if (!want_complex && !opts.no_compile) {     /* Compiled -> False: none */
        const Expr* vs[1] = { var };
        if (opts.prec_mode == FR_PREC_MACHINE) {
            opts.ac_f = autocompile_new(fnorm, vs, 1);
            opts.main_f = fnorm;
        }
#ifdef USE_MPFR
        else if (opts.prec_mode == FR_PREC_MPFR && opts.wp_bits > 0) {
            opts.ac_f_prec = autocompile_new_prec(fnorm, vs, 1, (long)opts.wp_bits);
            opts.main_f = fnorm;
        }
#endif
    }

    /* Newton's derivative, computed once (an escalated rerun reuses it).  When
     * the symbolic derivative is unavailable -- D returns an inert
     * Derivative[..] (e.g. Zeta', PolyGamma order derivatives) -- Newton falls
     * back to a finite-difference derivative (deriv == NULL signals that). */
    Expr* deriv = NULL;
    if (method == FR_METHOD_NEWTON || method == FR_METHOD_ACN) {
        if (opts.jacobian) {
            deriv = fr_scalar_jacobian(opts.jacobian);
            if (!deriv) goto scalar_cleanup;
        } else if (opts.jac_mode != FR_JAC_FD) {  /* FD: deriv stays NULL */
            deriv = fr_compute_derivative(fnorm, var);
            if (deriv && fr_has_inert_derivative(deriv)) {
                expr_free(deriv);
                deriv = NULL;
            }
        }
    }

    /* Compile the derivative wherever the function compiled above. */
    if (deriv && !want_complex) {
        const Expr* vs[1] = { var };
        if (opts.prec_mode == FR_PREC_MACHINE && opts.ac_f) {
            opts.ac_d = autocompile_new(deriv, vs, 1);
            opts.main_d = deriv;
        }
#ifdef USE_MPFR
        else if (opts.prec_mode == FR_PREC_MPFR && opts.wp_bits > 0 && opts.ac_f_prec) {
            opts.ac_d_prec = autocompile_new_prec(deriv, vs, 1, (long)opts.wp_bits);
            opts.main_d = deriv;
        }
#endif
    }

    FrScalarProblem prob = { method, kind, fnorm, x0_e, x1_e, xmin_e, xmax_e,
                             deriv, want_complex };
    bool overflow = false;
    if (!want_complex && opts.prec_mode == FR_PREC_MACHINE) opts.overflow = &overflow;
    result = fr_solve_scalar(&prob, &bind, &opts);
#ifdef USE_MPFR
    if (!result && overflow) {
        /* A machine solve met a value outside the double range (|L_1000| ~
         * 1e867 near its largest zero): rerun the same method in MPFR, whose
         * exponent range is unbounded, at a little over twice machine
         * precision, and hand back a machine number.  The goals stay the
         * machine ones resolved above. */
        opts.overflow = NULL;
        opts.prec_mode = FR_PREC_MPFR;
        opts.wp_bits = FR_ESCALATION_BITS;
        opts.escalated = true;
        Expr* r = fr_solve_scalar(&prob, &bind, &opts);
        if (r && r->type == EXPR_MPFR && mpfr_number_p(r->data.mpfr)
            && isfinite(mpfr_get_d(r->data.mpfr, MPFR_RNDN))) {
            result = expr_new_real(mpfr_get_d(r->data.mpfr, MPFR_RNDN));
            expr_free(r);
        } else {
            result = r;          /* a root beyond the double range stays MPFR */
        }
    }
#endif
    expr_free(deriv);

scalar_cleanup:
    fr_bind_restore(&bind);
    autocompiled_free(opts.ac_f);
    autocompiled_free(opts.ac_f_prec);
    autocompiled_free(opts.ac_d);
    autocompiled_free(opts.ac_d_prec);
    expr_free(fnorm);
    expr_free(jac_lift);
    expr_free(x0_e); expr_free(x1_e); expr_free(xmin_e); expr_free(xmax_e);

    if (!result) return NULL;
    /* Wrap in {var -> result}. */
    Expr* vars1[1] = { var };
    Expr* vals1[1] = { result };
    return fr_build_rule_list(vars1, vals1, 1);
}

/* ------------------------------------------------------------------ *
 *  Registration                                                       *
 * ------------------------------------------------------------------ */

/* The solution {x -> v, ...} keeps its variables symbolic even when they carry a
 * global value (x = 5; FindRoot[x^2 - 2, {x, 1}] is {x -> 1.41421}, as in the
 * reference).  The bindings are restored before the builtin returns, so stamp
 * the finished list as evaluated here -- last -- and the evaluator does not
 * rewrite x -> 5 on the way out. */
Expr* builtin_findroot(Expr* res) {
    Expr* out = findroot_impl(res);
    if (out && head_is(out, SYM_List)) {
        bool all_rules = true;
        for (size_t i = 0; i < out->data.function.arg_count; i++)
            if (!head_is(out->data.function.args[i], SYM_Rule)) { all_rules = false; break; }
        if (all_rules) eval_mark_fixed_point(out);
    }
    return out;
}

void findroot_init(void) {
    symtab_add_builtin("FindRoot", builtin_findroot);
    symtab_get_def("FindRoot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
}
