/*
 * dsolve_bernoulli.c — DSolve`Bernoulli.
 *
 * Solves the Bernoulli equation  y'[x] == A(x) y + B(x) y^n  (n != 0, 1) by the
 * substitution v = y^(1-n), which linearises it:
 *
 *     v' == (1-n) A v + (1-n) B.
 *
 * The exponent n is recovered from F(x, Y) = A Y + B Y^n for ANY constant n
 * (integer, rational, OR irrational/transcendental such as Pi, Sqrt[3]): with
 * Q := Expand[F - Y F_Y] = B(1-n) Y^n, a single non-linear power, n is read off
 * one term of Q as the per-monomial logarithmic derivative Y t_Y / t (which
 * reduces for every exponent, unlike the whole-Q ratio Y Q_Y / Q — Cancel
 * cannot kernelise Y^Pi).  A and B are then read off by abstracting Y^n to a
 * fresh symbol W (F = A Y + B W, linear) and taking Coefficient, which collects
 * cleanly where c1 Y^n + c2 Y^n would not when the coefficients carry n.  The
 * linearised problem v' == (1-n) A v + (1-n) B is handed to
 * dsolve_linear_factor_solve and the result raised to the 1/(1-n) power.
 */
#include "dsolve_common.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include <stdlib.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* head[a,b,c] built and evaluated; a,b,c consumed. */
static Expr* ev3(const char* head, Expr* a, Expr* b, Expr* c) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ a, b, c }, 3));
}
/* Does `e` contain a power  base^exp  with a NON-integer exponent whose base
 * mixes BOTH x and Y?  Such a mixed radical (e.g. (x y)^(1/2) in
 * y' x == y + 2 Sqrt[y x]) is not the pure B(x) Y^n Bernoulli form — the y-power
 * base of a genuine Bernoulli term is Y alone — and it drives the exponent
 * detector's radical zero-test into a spin.  Declining early lets the next
 * cascade method (Homogeneous) own it. */
static bool bern_mixed_radical(const Expr* e, const char* xvar, const char* Yn) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* exp  = e->data.function.args[1];
        if (exp->type != EXPR_INTEGER
            && ds_contains(base, xvar) && ds_contains(base, Yn)) return true;
    }
    if (bern_mixed_radical(e->data.function.head, xvar, Yn)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (bern_mixed_radical(e->data.function.args[i], xvar, Yn)) return true;
    return false;
}

/* Does `e` contain the dependent variable Y OUTSIDE the algebraic skeleton of a
 * Bernoulli right-hand side?  A genuine Bernoulli F = A(x) Y + B(x) Y^n is a
 * polynomial/power in Y: Y may appear only as a bare factor or as the BASE of a
 * power whose exponent is constant (free of Y).  Two occurrences make F
 * transcendental in Y and so NOT Bernoulli: (a) Y inside a non-Power function
 * head (Sin[Y], Cos[Y], Exp[Y], Log[Y], ...) — e.g. the trig equation
 * 2 x Sin[y] Cos[y] y' == 4 x^2 + Sin[y]^2, where F is rational in Sin[Y]/Cos[Y];
 * (b) Y in a power EXPONENT (Y^Y, 2^Y).  The exponent detector's derivative +
 * Cancel + free-of chain SPINS on such a transcendental F (seconds per decline),
 * so gate it here and let the next cascade method (AlmostLinear / Linearizable)
 * own it.  Mirrors the bern_mixed_radical early-decline guard. */
static bool bern_Y_nonalgebraic(const Expr* e, const char* Yn) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* hn = h->data.symbol.name;
        if (hn == SYM_Power) {
            if (e->data.function.arg_count == 2
                && ds_contains(e->data.function.args[1], Yn)) return true;  /* Y in exponent */
        } else if (hn != SYM_Plus && hn != SYM_Times) {
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (ds_contains(e->data.function.args[i], Yn)) return true; /* Y inside f[...] */
        }
    }
    if (bern_Y_nonalgebraic(h, Yn)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (bern_Y_nonalgebraic(e->data.function.args[i], Yn)) return true;
    return false;
}

/* Does `e` contain a Power whose BASE is a sum (Plus) mentioning Y — i.e. Y inside a
 * compound rational denominator / polynomial base such as (4 y - 4 Sin[x])^(-1)?  A
 * genuine Bernoulli term B(x) Y^n has base == Y (a bare symbol), never a sum, so such a
 * form is NOT Bernoulli; worse, the exponent detector's Cancel on the resulting Möbius
 * ratio can HANG (the trig-rational RHS of the exact equation 2.2.17-1697 — minutes).
 * Decline early so the cascade reaches the owning method (Exact / AbelAIR).  Mirrors the
 * bern_mixed_radical / bern_Y_nonalgebraic early gates. */
static bool bern_Y_in_sum_power(const Expr* e, const char* Yn) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        if (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL
            && base->data.function.head->data.symbol.name == SYM_Plus
            && ds_contains(base, Yn)) return true;
    }
    if (bern_Y_in_sum_power(h, Yn)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (bern_Y_in_sum_power(e->data.function.args[i], Yn)) return true;
    return false;
}

static Expr* powneg1(Expr* base) { /* base^-1; base consumed */
    return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ base, expr_new_integer(-1) }, 2);
}

static Expr** bern_core(DSolveProblem* P, size_t* nbranch, bool expanded) {
    if (P->nfun != 1 || P->neq != 1) return NULL;
    if (P->max_order[0] != 1) return NULL;
    const char* yname = P->fun_names[0];
    const char* xvar = P->ind_names[0];

    Expr* F = dsolve_solve_top_derivative(P, 1);
    if (!F) return NULL;
    const char* Yn = intern_symbol("DSolve`Y");
    Expr* FY = ds_subst(F, ds_make_funcapp(yname, 0, xvar), expr_new_symbol(Yn));
    if (bern_mixed_radical(FY, xvar, Yn)) { expr_free(FY); return NULL; }
    if (bern_Y_nonalgebraic(FY, Yn)) { expr_free(FY); return NULL; }
    if (bern_Y_in_sum_power(FY, Yn)) { expr_free(FY); return NULL; }

    /* Q = FY - Y F_Y, Expanded.  Expand is load-bearing: Y * F_Y introduces
     * Y * Y^(n-1), and the evaluator only collapses two same-base powers to
     * Y^n when they are DIRECT Times factors.  Left inside an undistributed
     * Y*(... + B Y^(n-1) + ...) product the combine never fires, and for a
     * transcendental/irrational exponent (n = Pi, Sqrt[3]) neither Plus nor
     * Cancel can reduce it afterwards — Cancel cannot kernelise Y^Pi and Plus
     * will not merge c1 Y^n + c2 Y^n when the coefficients carry the symbolic
     * n.  Distributing first lets Y^1 * Y^(n-1) -> Y^n collapse at the source. */
    Expr* Q = eval_and_free(ds_call1("Expand",
                 eval_and_free(ds_call2(SYM_Subtract, expr_copy(FY),
                     eval_and_free(ds_call2(SYM_Times, expr_new_symbol(Yn),
                                            ds_d(expr_copy(FY), expr_new_symbol(Yn))))))));
    if (ds_is_zero(Q)) { expr_free(Q); expr_free(FY); return NULL; }   /* purely linear */

    /* Exponent n, read off a SINGLE term of Q rather than from the whole-Q ratio
     * Y Q_Y / Q.  For a genuine Bernoulli Q = (1-n) B Y^n is one power in Y, so
     * every term is c Y^n g(x) and the per-monomial logarithmic derivative
     * Y t_Y / t = n reduces cleanly for ANY exponent (the lone monomial's
     * Y^(n-1) * Y * Y^(-n) collapses to Y^0), where the whole-Q ratio does not
     * for an irrational n (same Cancel/Plus wall as above).  A spurious n from a
     * non-Bernoulli first term is caught below by the free-of guards and the
     * reconstruction check; a Y-free term yields n = 0 and is declined there.
     * Cancel still reduces the genuine constant exponent to lowest terms. */
    Expr* t1 = Q;
    if (Q->type == EXPR_FUNCTION && Q->data.function.head->type == EXPR_SYMBOL
        && Q->data.function.head->data.symbol.name == SYM_Plus
        && Q->data.function.arg_count > 0)
        t1 = Q->data.function.args[0];
    Expr* nexp = eval_and_free(ds_call1("Cancel", eval_and_free(ds_call2(SYM_Times,
                    eval_and_free(ds_call2(SYM_Times, expr_new_symbol(Yn),
                                           ds_d(expr_copy(t1), expr_new_symbol(Yn)))),
                    powneg1(expr_copy(t1))))));
    if (!ds_free_of(nexp, Yn) || !ds_free_of(nexp, xvar) || ds_is_zero(nexp)) {
        expr_free(nexp); expr_free(Q); expr_free(FY); return NULL;
    }
    expr_free(Q);   /* done with Q; A, B come from FY by power abstraction below */

    Expr* omn = eval_and_free(ds_call2(SYM_Subtract, expr_new_integer(1), expr_copy(nexp))); /* 1-n */
    if (ds_is_zero(omn)) { expr_free(omn); expr_free(nexp); expr_free(FY); return NULL; }

    Expr* Ynpow = eval_and_free(ds_call2(SYM_Power, expr_new_symbol(Yn), expr_copy(nexp))); /* Y^n */
    /* Abstract the nonlinear power Y^n to a fresh symbol W so F = A Y + B W is
     * linear in {Y, W}, then read A, B off by Coefficient.  This sidesteps the
     * non-collection wall a final time: once Y^n is one opaque symbol, Plus
     * merges the B-terms and Coefficient returns A and B free of Y for EVERY
     * exponent — the direct (FY - B Y^n)/Y division would instead leave a
     * spurious Y^(n-1) residue for an irrational n. */
    const char* Wn = intern_symbol("DSolve`W");
    /* The W-abstraction is textual, so an unexpanded F = -Y^-m (g Y^(m+1) + h Y^n)/f
     * never shows Y^(n-m) literally and reads B == 0 with a Y-dependent A
     * (§2.2.54-5332).  The EXPANDED pass (DSolve`BernoulliExpanded) abstracts
     * Expand[FY] instead, exposing it.  It is a separate LATE cascade slot rather
     * than a retry here: expanding turns every RHS quadratic in Y into a Bernoulli
     * shape (the logistic x' == 3 x (5 - x), x (x + a) y' == (b + c y) y), and
     * claiming those ahead of the specialists that already close them cost up to
     * 9 s per equation.  An FY that Expand leaves unchanged is the plain pass's
     * question and declines. */
    Expr* base = expr_copy(FY);
    if (expanded) {
        Expr* ex = eval_and_free(ds_call1("Expand", expr_copy(FY)));
        bool same = expr_eq(ex, FY);
        expr_free(base); base = ex;
        if (same) { expr_free(base); expr_free(Ynpow); expr_free(FY);
                    expr_free(omn); expr_free(nexp); return NULL; }
    }
    Expr* Fsub = ds_subst(base, expr_copy(Ynpow), expr_new_symbol(Wn));
    Expr* B = eval_and_free(ds_call2("Coefficient", expr_copy(Fsub), expr_new_symbol(Wn)));
    Expr* rem = eval_and_free(ds_call1("Expand",
                   eval_and_free(ds_call2(SYM_Subtract, Fsub,          /* consumes Fsub */
                       ds_call2(SYM_Times, expr_copy(B), expr_new_symbol(Wn))))));
    Expr* A = eval_and_free(ds_call2("Coefficient", rem, expr_new_symbol(Yn))); /* consumes rem */

    bool ok = ds_free_of(A, Yn) && ds_free_of(A, Wn) && ds_free_of(B, Yn) && ds_free_of(B, Wn);
    if (ok) {
        Expr* recon = eval_and_free(ds_call1("Expand",
            eval_and_free(ds_call2(SYM_Subtract, expr_copy(FY),
                eval_and_free(ds_call2(SYM_Plus,
                    ds_call2(SYM_Times, expr_copy(A), expr_new_symbol(Yn)),
                    ds_call2(SYM_Times, expr_copy(B), expr_copy(Ynpow))))))));
        ok = ds_is_zero(recon);
        expr_free(recon);
    }
    expr_free(FY); expr_free(Ynpow);
    if (!ok) { expr_free(A); expr_free(B); expr_free(omn); expr_free(nexp); return NULL; }

    /* v' + Pcoef v == Qcoef,  Pcoef = -(1-n) A,  Qcoef = (1-n) B.  A and B now
     * come from Coefficient on the W-abstracted F, so they are already free of
     * any textual DSolve`Y (the old B = Q/((1-n) Y^n) route froze a Y factor
     * that leaked when the integrating-factor integral was non-elementary, e.g.
     * y' == (1+Cos[4x])/4 y - (1-Cos[4x])/800 y^2).  Cancel to lowest terms is
     * kept as cheap hygiene for the linear solver — a rational-GCD (never
     * Simplify, which hangs on radical coefficients); Y-free forms are unchanged. */
    Expr* Pcoef = eval_and_free(ds_call1("Cancel",
                     ev3(SYM_Times, expr_new_integer(-1), expr_copy(omn), A)));  /* consumes A */
    Expr* Qcoef = eval_and_free(ds_call1("Cancel",
                     eval_and_free(ds_call2(SYM_Times, expr_copy(omn), B))));     /* consumes B */
    Expr* v = (P->ncond == 0)                                                /* consumes both */
        ? dsolve_linear_factor_solve_inert(Pcoef, Qcoef, xvar)   /* general: inert I.F. ok */
        : dsolve_linear_factor_solve(Pcoef, Qcoef, xvar);
    if (!v) { expr_free(omn); expr_free(nexp); return NULL; }

    /* y = v^(1/(1-n)).  When (1-n) is an EVEN integer the inverse y = v^(1/(1-n))
     * is a two-valued real root, so BOTH signs are solutions (y^(1-n) = v);
     * Bernoulli previously emitted only the principal (+) branch, which loses the
     * negative-initial-value IVP (e.g. y'==(1-2x)/y, y(1)==-2 needs -Sqrt).  Emit
     * both real branches so the IVP fitter can select the one through the initial
     * point; the general solution then matches Mathematica's two-branch form. */
    Expr* body = eval_and_free(ds_call2(SYM_Power, v, powneg1(expr_copy(omn))));
    bool two_signed = (omn->type == EXPR_INTEGER && (omn->data.integer % 2 == 0));
    expr_free(omn); expr_free(nexp);

    Expr** out;
    if (two_signed) {
        /* Emit both real roots, but drop a sign that is CONFIDENTLY nonzero against the
         * original ODE while the other verifies (a spurious branch of the even-root
         * inverse).  Genuine two-branch solutions keep both (each residual ~0), so this
         * never loses a valid branch; it is defence-in-depth alongside the fitter's
         * verifying-root selection. */
        Expr* bpos = body;
        Expr* bneg = eval_and_free(ds_call2(SYM_Times, expr_new_integer(-1), expr_copy(body)));
        bool okp = ds_branch_num_ok(P, bpos), okn = ds_branch_num_ok(P, bneg);
        if (okp && !okn) {
            out = mth_xmalloc(sizeof(Expr*)); out[0] = bpos; expr_free(bneg); *nbranch = 1;
        } else if (okn && !okp) {
            out = mth_xmalloc(sizeof(Expr*)); out[0] = bneg; expr_free(bpos); *nbranch = 1;
        } else {
            out = mth_xmalloc(2 * sizeof(Expr*)); out[0] = bpos; out[1] = bneg; *nbranch = 2;
        }
    } else {
        out = mth_xmalloc(sizeof(Expr*));
        out[0] = body;
        *nbranch = 1;
    }
    return out;
}

Expr** dsolve_bernoulli_try(DSolveProblem* P, size_t* nbranch) {
    return bern_core(P, nbranch, false);
}

/* Late second pass on Expand[F]; MATHILDA_NO_BERN_EXPAND disables it for A/B. */
Expr** dsolve_bernoulli_expanded_try(DSolveProblem* P, size_t* nbranch) {
    if (getenv("MATHILDA_NO_BERN_EXPAND")) return NULL;
    return bern_core(P, nbranch, true);
}

static Expr* builtin_dsolve_bernoulli_expanded(Expr* res) {
    return dsolve_method_builtin(res, dsolve_bernoulli_expanded_try);
}

static Expr* builtin_dsolve_bernoulli(Expr* res) {
    return dsolve_method_builtin(res, dsolve_bernoulli_try);
}

void dsolve_bernoulli_init(void) {
    symtab_add_builtin("DSolve`Bernoulli", builtin_dsolve_bernoulli);
    symtab_get_def("DSolve`Bernoulli")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`Bernoulli",
        "DSolve`Bernoulli[eqn, y, x] solves y'[x] == A(x) y + B(x) y^n (n != 0, 1) "
        "via the substitution v = y^(1-n), which linearises the equation.");
    symtab_add_builtin("DSolve`BernoulliExpanded", builtin_dsolve_bernoulli_expanded);
    symtab_get_def("DSolve`BernoulliExpanded")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`BernoulliExpanded",
        "DSolve`BernoulliExpanded[eqn, y, x] is DSolve`Bernoulli on the expanded "
        "right-hand side, so a y^n term hidden inside a product (y' == -(g y^2 + h y^n)/(f y)) "
        "is recognised; a late cascade pass.");
}
