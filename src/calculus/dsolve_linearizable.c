/*
 * dsolve_linearizable.c — DSolve`Linearizable.
 *
 * First-order ODEs that become LINEAR or BERNOULLI in a new variable u = phi(y)
 * for an elementary phi.  Given y' == F(x,y), the substitution u = phi(y) gives
 *     u' = phi'(y) F(x,y),
 * and for the right phi the right-hand side, re-expressed through y = psi(u)
 * (psi = phi^{-1}), collapses to a function G(x,u) that is linear or Bernoulli
 * in u — which the scalar cascade already solves.  The recovered u = H(x,C) is
 * mapped back by y = psi(H).
 *
 * Candidate table (phi, psi):
 *     Log/Exp   — u = Log[y]  (y = Exp[u]);  u = Exp[y] (y = Log[u])
 *     Sin/Cos   — u = Sin[y]  (y = ArcSin[u]);  u = Cos[y] (y = ArcCos[u])
 *     Tan       — u = Tan[y]  (y = ArcTan[u])
 * The Sin/Cos/Tan cases introduce a Sqrt[1-u^2] / Sqrt[1+u^2] from
 * Cos[ArcSin[u]] etc.; the method keeps a candidate only when that radical (and
 * every inverse-function artifact) cancels, leaving G a clean rational/
 * elementary function of x and u.  Examples that reduce cleanly:
 *     y' Cos[y] = Cos[x] Sin[y]^2 + Sin[y]           -> u=Sin[y]: u' = u + Cos[x] u^2  (Bernoulli)
 *     y' - Tan[y]/(x+1) = (x+1)e^x Sec[y]            -> u=Sin[y]: u' - u/(x+1) = (x+1)e^x  (linear)
 *     y' = e^{x-y}(e^x - e^y)                        -> u=Exp[y]: u' + e^x u = e^{2x}  (linear)
 *     y' = -(x Log[y]+Log[y]-1)y/(x+1)               -> u=Log[y]: u' + u = 1/(x+1)  (linear)
 *
 * Gate: F must contain a transcendental function of y (Sin/Cos/.../Log/Exp of a
 * y-argument).  This both selects the intended equations and prevents recursion
 * — the reduced equation is rational in u, so it can never re-enter this method.
 * Runs after the y-linear / y-Bernoulli specialists and before the Lie backstop.
 *
 * Verification is the substrate's (dsolve_run back-substitutes y = psi(H) into
 * the original ODE), so a spurious candidate can only be dropped.
 */
#include "dsolve_common.h"
#include "../core.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include "../eval.h"
#include <stdlib.h>
#include <string.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* Does `e` apply a transcendental function to an argument containing `yname`? */
static bool lz_transc_of_y(const Expr* e, const char* yname) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        static const char* const T[] = { "Sin","Cos","Tan","Cot","Sec","Csc",
                                          "Sinh","Cosh","Tanh","Log", NULL };
        for (int i = 0; T[i]; i++) if (strcmp(n, T[i]) == 0) {
            for (size_t k = 0; k < e->data.function.arg_count; k++)
                if (ds_contains(e->data.function.args[k], yname)) return true;
        }
        /* Exp[...] is Power[E, arg]; catch a y in the exponent */
        if (n == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* base = e->data.function.args[0];
            if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E
                && ds_contains(e->data.function.args[1], yname)) return true;
        }
    }
    if (lz_transc_of_y(h, yname)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lz_transc_of_y(e->data.function.args[i], yname)) return true;
    return false;
}

/* A non-integer power of a usym-containing base — an uncancelled inverse-function
 * radical (Cos[ArcSin[u]] = Sqrt[1-u^2]).  A genuine Sqrt like this means the
 * substitution did not linearise, and Simplify cannot remove it, so it is a
 * cheap definitive reject. */
static bool lz_has_frac_power_of_u(const Expr* e, const char* usym) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && e->data.function.args[1]->type != EXPR_INTEGER
        && ds_contains(e->data.function.args[0], usym))
        return true;
    if (lz_has_frac_power_of_u(h, usym)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lz_has_frac_power_of_u(e->data.function.args[i], usym)) return true;
    return false;
}

/* An inverse-trig function (ArcSin/ArcCos/ArcTan) of a usym-containing argument
 * that plain evaluation left uncollapsed (e.g. Cos[2 ArcCos[u]]); a full Simplify
 * may still collapse it (to 2u^2-1), so this triggers the expensive pass rather
 * than a reject. */
static bool lz_has_arc_of_u(const Expr* e, const char* usym) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if ((n == SYM_ArcSin || n == SYM_ArcCos ||
             n == SYM_ArcTan))
            for (size_t k = 0; k < e->data.function.arg_count; k++)
                if (ds_contains(e->data.function.args[k], usym)) return true;
    }
    if (lz_has_arc_of_u(h, usym)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lz_has_arc_of_u(e->data.function.args[i], usym)) return true;
    return false;
}

/* Re-entry guard: the reduced equation is rational in u, but keep a hard stop so
 * a candidate that slips through the artifact check can never recurse into this
 * method (or spin the heuristic backstop) on its own sub-solve. */
static int g_lz_active = 0;

/* Cheap applicability pre-filter: does `e` contain the kernel a candidate needs,
 * applied to the dependent symbol `y`?  kind 0 = Log[y], 1 = Exp[y]
 * (Power[E, y]), 2 = a circular-trig function of y.  Skipping the others avoids a
 * costly Simplify on a substitution that cannot linearise (e.g. Log on a trig
 * ODE builds Sin[Exp[u]], on which Simplify spins). */
/* kind 2 (circular trig) needs a kernel of y ALONE: u = Sin[y] / Cos[y] / Tan[y]
 * cannot linearise Sin[1 + 3 x - 3 y] (an argument mixing x and y does not split,
 * unlike E^(x - y) = E^x E^-y), and simplifying toward it cost > 10 s
 * (section 2.2.37-3673).  `x` is the independent variable. */
static bool lz_has_kernel(const Expr* e, int kind, const char* y, const char* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (kind == 0 && n == SYM_Log && ds_contains(e->data.function.args[0], y))
            return true;
        if (kind == 1 && n == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* b = e->data.function.args[0];
            if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E
                && ds_contains(e->data.function.args[1], y)) return true;
        }
        if (kind == 2) {
            static const char* const TR[] = { "Sin","Cos","Tan","Cot","Sec","Csc", NULL };
            for (int i = 0; TR[i]; i++) if (strcmp(n, TR[i]) == 0
                && ds_contains(e->data.function.args[0], y)
                && !ds_contains(e->data.function.args[0], x)) return true;
        }
    }
    if (lz_has_kernel(h, kind, y, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lz_has_kernel(e->data.function.args[i], kind, y, x)) return true;
    return false;
}

/* Candidate c -> kernel kind for the pre-filter. */
static int lz_cand_kind(int c) { return (c == 0) ? 0 : (c == 1) ? 1 : 2; }

Expr** dsolve_linearizable_try(DSolveProblem* P, size_t* nbranch) {
    if (P->nfun != 1 || P->neq != 1 || P->max_order[0] != 1) return NULL;
    if (g_lz_active) return NULL;
    const char* yname = P->fun_names[0];
    const char* xvar  = P->ind_names[0];

    Expr* F = dsolve_solve_top_derivative(P, 1);
    if (!F) return NULL;

    /* Gate: only genuinely transcendental-in-y right-hand sides. */
    if (!lz_transc_of_y(F, yname)) { expr_free(F); return NULL; }

    const char* Ysym = intern_symbol("DSolve`lzY");
    const char* usym = intern_symbol("DSolve`lzU");
    const char* ufun = intern_symbol("DSolve`lzUf");

    /* F with y[x] -> the plain symbol Ysym */
    Expr* Fy = ds_subst(F, ds_make_funcapp(yname, 0, xvar), expr_new_symbol(Ysym));

    static const char* const PHI[] = { "Log", "Exp", "Sin", "Cos", "Tan", NULL };
    static const char* const PSI[] = { "Exp", "Log", "ArcSin", "ArcCos", "ArcTan", NULL };

    /* Reduce every candidate first (G[c], or NULL when it does not linearise),
     * then solve in two passes: the LINEAR reductions, integrated directly, before
     * any candidate that needs the recursive cascade.  A nonlinear reduction (u =
     * Sin[y] on a Cot[x] Cot[y] right-hand side gives a Bernoulli in u) recursed
     * into a full nested DSolve that could cost seconds, while a later candidate
     * (u = Cos[y]: u' == u Tan[x]) was linear all along. */
    enum { NCAND = 5 };
    Expr* Gc[NCAND] = { NULL };
    for (int c = 0; PHI[c]; c++) {
        if (!lz_has_kernel(Fy, lz_cand_kind(c), Ysym, intern_symbol(xvar))) continue;   /* pre-filter */
        /* dphi = d/dY phi[Y] */
        Expr* phiY = ds_call1(PHI[c], expr_new_symbol(Ysym));
        Expr* dphi = ds_d(phiY, expr_new_symbol(Ysym));
        /* Gy = dphi * Fy, simplified in Y (canonicalises the trig product) */
        Expr* Gy = ds_simplify(eval_and_free(ds_call2(SYM_Times, dphi, expr_copy(Fy))));
        /* substitute Y -> psi[u], then just EVALUATE (cheap): this collapses the
         * inverse compositions (Sin[ArcSin u] -> u, Cos[ArcSin u] -> Sqrt[1-u^2]),
         * so a substitution that does not linearise shows a genuine Sqrt of u and
         * is rejected WITHOUT paying for a full Simplify. */
        Expr* psiU = ds_call1(PSI[c], expr_new_symbol(usym));
        Expr* G = eval_and_free(ds_subst(Gy, expr_new_symbol(Ysym), psiU));  /* consumes Gy */

        if (lz_has_frac_power_of_u(G, usym)) { expr_free(G); continue; }     /* genuine Sqrt: reject */
        if (lz_has_arc_of_u(G, usym)) {              /* inverse left uncollapsed */
            /* TrigExpand first: it opens Sin[1 + 3 x - 3 ArcSin[u]] into algebraic
             * forms in milliseconds, and a substitution that does not linearise
             * then shows its Sqrt[1 - u^2] -- full Simplify spent > 10 s on that
             * argument (y' == Sin[1 + 3 x - 3 y]^2, section 2.2.37-3673).  Only
             * an inverse that survives TrigExpand goes on to Simplify. */
            G = eval_and_free(ds_call1("TrigExpand", G));
            if (lz_has_frac_power_of_u(G, usym)) { expr_free(G); continue; }
            if (lz_has_arc_of_u(G, usym)) G = ds_simplify(G);
            if (lz_has_frac_power_of_u(G, usym) || lz_has_arc_of_u(G, usym)) { expr_free(G); continue; }
        }
        if (!ds_free_of(G, Ysym)) { expr_free(G); continue; }
        Gc[c] = G;
    }

    Expr** out = NULL;
    for (int pass = 0; pass < 2 && !out; pass++)
    for (int c = 0; PHI[c] && !out; c++) {
        Expr* G = Gc[c];
        if (!G) continue;
        /* Solve u' == G(x,u).  When G is LINEAR in u — u' == A(x) u + B(x) —
         * integrate directly (fast, no recursion).  Otherwise (Bernoulli, …)
         * recurse into the scalar cascade under the re-entry guard. */
        Expr* dGu = ds_d(expr_copy(G), expr_new_symbol(usym));       /* dG/du */
        bool linear = ds_free_of(dGu, usym);
        if (linear != (pass == 0)) { expr_free(dGu); continue; }
        Gc[c] = NULL;                                                /* consumed below */
        Expr** ubodies = NULL;
        size_t nb = 0;
        if (linear) {
            Expr* B  = ds_subst(expr_copy(G), expr_new_symbol(usym), expr_new_integer(0));
            Expr* Pc = eval_and_free(ds_call2(SYM_Times, expr_new_integer(-1), expr_copy(dGu)));
            Expr* ub = dsolve_linear_factor_solve(Pc, B, xvar);      /* consumes Pc, B */
            if (ub) { ubodies = mth_xmalloc(sizeof(Expr*)); ubodies[0] = ub; nb = 1; }
        } else {
            /* Recursion path (Bernoulli).  If G carries a transcendental function
             * of u — e.g. E^(u + E^u) from the Log candidate on an E^y coefficient
             * (the exact ODE Cos x + Log y + (x/y + E^y) y' == 0, problem 141) —
             * it is not Bernoulli, and recursing DSolve on the nested exponential
             * hangs; skip it.  (The LINEAR branch above already handled the
             * reducible Log[E^u] == u case, so this only sees a genuine u-power
             * or a non-reducible transcendental.) */
            if (lz_transc_of_y(G, usym)) { expr_free(G); expr_free(dGu); continue; }
            Expr* Gu = ds_subst(expr_copy(G), expr_new_symbol(usym),
                                ds_make_funcapp(ufun, 0, xvar));
            Expr* eqn = expr_new_function(expr_new_symbol(SYM_Equal),
                            (Expr*[]){ ds_make_funcapp(ufun, 1, xvar), Gu }, 2);
            Expr* call = expr_new_function(expr_new_symbol(SYM_DSolve),
                            (Expr*[]){ eqn, ds_make_funcapp(ufun, 0, xvar),
                                       expr_new_symbol(xvar) }, 3);
            g_lz_active++;
            Expr* r = eval_and_free(call);
            g_lz_active--;
            ubodies = dsolve_extract_applied_bodies(r, ufun, &nb);
            expr_free(r);
        }
        expr_free(dGu);
        expr_free(G);
        if (!ubodies || nb == 0) { if (ubodies) free(ubodies); continue; }

        /* y = psi(H) for each recovered branch H (u -> H) */
        Expr** yb = mth_xmalloc(nb * sizeof(Expr*));
        for (size_t k = 0; k < nb; k++)
            yb[k] = eval_and_free(ds_call1(PSI[c], ubodies[k]));   /* consumes ubodies[k] */
        free(ubodies);
        out = yb;
        *nbranch = nb;
    }
    for (int c = 0; c < NCAND; c++) expr_free(Gc[c]);

    expr_free(Fy);
    return out;
}

static Expr* builtin_dsolve_linearizable(Expr* res) {
    return dsolve_method_builtin(res, dsolve_linearizable_try);
}

void dsolve_linearizable_init(void) {
    tc_register_unwind_counter(&g_lz_active);   /* restored on a timeout unwind */
    symtab_add_builtin("DSolve`Linearizable", builtin_dsolve_linearizable);
    symtab_get_def("DSolve`Linearizable")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`Linearizable",
        "DSolve`Linearizable[eqn, y, x] solves a first-order ODE that becomes "
        "linear or Bernoulli under a substitution u = phi(y) (phi in "
        "Log/Exp/Sin/Cos/Tan): it reduces to u' == G(x,u), solves that with the "
        "scalar cascade, and maps back y = phi^{-1}(u).");
}
