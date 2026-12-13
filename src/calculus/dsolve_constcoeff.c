/*
 * dsolve_constcoeff.c — DSolve`LinearConstantCoefficients.
 *
 * Solves the linear constant-coefficient ODE
 *     a_n y^(n) + ... + a_1 y' + a_0 y == g(x)   (a_k constant)
 * by the characteristic polynomial  char(L) = sum a_k L^k:
 *   - each root r of multiplicity m contributes  x^j E^(r x),  j = 0..m-1;
 *   - a complex-conjugate pair a +- b i contributes the real forms
 *     x^j E^(a x) Cos[b x] and x^j E^(a x) Sin[b x].
 * The inhomogeneous part is handled by variation of parameters over the
 * fundamental set, using the Wronskian (Cramer's rule + Integrate).
 *
 * Coefficients are read off the residual R by replacing y^(k)[x] with plain
 * symbols D_k: a_k = R_{D_k} must be free of x (constant) and of every D_j
 * (linear); g = -(R with all D_k -> 0).
 */
#include "dsolve_common.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include <stdlib.h>
#include <stdio.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

Expr** dsolve_constcoeff_try(DSolveProblem* P, size_t* nbranch) {
    if (P->nfun != 1 || P->neq != 1) return NULL;
    const char* xvar = P->ind_names[0];

    Expr** a; Expr* g; int n;
    if (!dsolve_linear_coeffs(P, &a, &g, &n)) return NULL;
    dsolve_linear_normalize(a, &g, n, P->ind_names[0]);

    /* constant coefficients: every a_k free of x, leading a_n nonzero */
    bool ok = true;
    for (int k = 0; k <= n && ok; k++) if (!ds_free_of(a[k], xvar)) ok = false;
    if (ok && ds_is_zero(a[n])) ok = false;

    Expr* charpoly = NULL;
    if (ok) {
        const char* lam = intern_symbol("DSolve`lam");
        Expr** ch = mth_xmalloc((size_t)(n + 1) * sizeof(Expr*));
        for (int k = 0; k <= n; k++)
            ch[k] = ds_call2(SYM_Times, expr_copy(a[k]),
                        expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ expr_new_symbol(lam), expr_new_integer(k) }, 2));
        charpoly = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ch, (size_t)(n + 1)));
        free(ch);
    }

    Expr** out = NULL;
    if (charpoly) {
        const char* lam = intern_symbol("DSolve`lam");
        size_t nb = 0;
        Expr** basis = dsolve_homog_basis(charpoly, lam, xvar, n, &nb);
        if (basis && nb == (size_t)n) {
            Expr** hterms = mth_xmalloc((size_t)n * sizeof(Expr*));
            for (int k = 0; k < n; k++)
                hterms[k] = ds_call2(SYM_Times, ds_const(k + 1), expr_copy(basis[k]));
            Expr* Hgen = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), hterms, (size_t)n));
            free(hterms);

            Expr* general = NULL;
            /* Treat the equation as homogeneous only when the forcing is
             * genuinely zero.  An impulse forcing DiracDelta[x - a] numerically
             * samples to 0 everywhere off its support, so the numeric zero-test
             * would wrongly call it zero and drop the particular solution; a
             * DiracDelta-bearing g is never homogeneous.  The same holds for a
             * step pulse k (UnitStep[t - 3/2] - UnitStep[t - 5/2]), zero at every
             * sample outside its support: read as zero it shipped the WRONG
             * answer y == 0 for the zero-IC IVP (2.2.16-1503). */
            if (ds_is_zero(g) && !ds_contains(g, intern_symbol("DiracDelta"))
                && !ds_contains(g, SYM_UnitStep) && !ds_contains(g, SYM_HeavisideTheta)
                && !ds_contains(g, SYM_Piecewise)) {
                general = Hgen;
            } else {
                Expr* yp = dsolve_variation_of_parameters(basis, (size_t)n, g, a[n], xvar);
                /* An INDEFINITE Integrate that did not close is fine for an IVP
                 * too: since v0.6502 the shared fit rebases it at the condition
                 * point (the Duhamel form) before evaluating there.  This method
                 * used to decline such an IVP -- the old fit captured the bound
                 * variable, Integrate[., 0] -- which sent y'' + 4 y == f[t] with
                 * zero ICs past every heavy, budget-bounded method of the
                 * cascade to a late VoP backstop; under load those budgets ran
                 * out at different points and dsolve_tests' t_m26 timed out. */
                if (yp) general = eval_and_free(ds_call2(SYM_Plus, Hgen, yp));
                else expr_free(Hgen);
            }
            if (general) { out = mth_xmalloc(sizeof(Expr*)); out[0] = general; *nbranch = 1; }
        }
        if (basis) { for (size_t i = 0; i < nb; i++) expr_free(basis[i]); free(basis); }
        expr_free(charpoly);
    }

    for (int k = 0; k <= n; k++) expr_free(a[k]);
    free(a);
    expr_free(g);
    return out;
}

static Expr* builtin_dsolve_constcoeff(Expr* res) {
    return dsolve_method_builtin(res, dsolve_constcoeff_try);
}

void dsolve_constcoeff_init(void) {
    symtab_add_builtin("DSolve`LinearConstantCoefficients", builtin_dsolve_constcoeff);
    symtab_get_def("DSolve`LinearConstantCoefficients")->attributes
        |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`LinearConstantCoefficients",
        "DSolve`LinearConstantCoefficients[eqn, y, x] solves a_n y^(n) + ... + a_0 y "
        "== g(x) with constant a_k via the characteristic polynomial (complex roots "
        "give Cos/Sin terms) plus variation of parameters for the forcing g(x).");
}
