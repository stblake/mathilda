/*
 * dsolve_pde_cauchy.c — DSolve`PDECauchy: the Cauchy problem for a FIRST-ORDER
 * PDE in n variables, data prescribed on a curve (n = 2) or hypersurface:
 *
 *     PDE(x1..xn, u, Du) == 0,      u(gamma(s1..s(n-1))) == g(s1..s(n-1)),
 *
 * with gamma any parametrisation the condition spells (u[x, 0], u[0, y],
 * u[x, x^2], u[1, y], u[x, y, 0], ...): the variables occurring in the
 * condition's arguments ARE the parameters s.
 *
 * The general solution comes from the PDE cascade itself (a nested DSolve on
 * the PDE alone, so every first-order method -- constant and variable
 * coefficient linear, n-variable characteristics, semilinear, Lagrange's
 * implicit relation -- feeds this one): an explicit u == B(x; C[1][xi1..xim])
 * or an implicit Phi(x, u) == C[1][Psi(x, u)], with ONE arbitrary function of
 * m = n - 1 invariants.  On the data surface (x = gamma(s), u = g(s)):
 *
 *   1. the invariants become z_j = xi_j(gamma(s), g(s)); a z_j free of s (the
 *      data lies on a characteristic) declines;
 *   2. the relation, with C[1][..] as an unknown F, is solved for F = h(s)
 *      (linear in F for every method above);
 *   3. s is recovered from z = xi(gamma(s)) by Solve (the principal branch of
 *      a ConditionalExpression root), so C[1] = Function[z, h(s(z))];
 *   4. substituted back: explicitly, or by Solve of the implicit relation for u
 *      (every root is a candidate).
 *
 * Every candidate (every inversion branch, every root) is checked by
 * back-substitution into the PDE AND the condition; the first that holds is
 * the answer, so the choice of branch is decided by the data, never assumed.
 * The curve steps run as a Module template through the kernel (Solve,
 * ReplaceAll), with every working symbol local or in the DSolve` context.
 * The invariant-family IVP method (DSolve`PDEInitialValue) stays ahead of this
 * one in the cascade as the fast path for its shapes.
 */
#include "dsolve_common.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include "../parse.h"
#include "../message.h"
#include "../common.h"
#include "../core.h"
#include <stdlib.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

#define CY_GEN_SECS  6   /* the nested DSolve of the PDE alone          */
#define CY_STEP_SECS 3   /* the curve steps (two Solves)                 */
#define CY_SIMP_SECS 2   /* tidying a candidate                          */
#define CY_MAXCAND   8

/* gen, args (the condition's u-arguments), data, vars, u  ->  {body..} | $Failed */
static const char* CY_TEMPLATE =
    "Function[{DSolve`cyG, DSolve`cyA, DSolve`cyD, DSolve`cyV, DSolve`cyU}, Catch[Module["
    " {k, s1, ps, m, cs, zs, argsC, dataC, body, cts, ct, xi, onC, zC, fs, h, invs, out, new, sols, isRule},"
    "  If[!MatchQ[DSolve`cyG, {{_}}], Throw[$Failed]];"
    "  s1 = DSolve`cyG[[1, 1]];"
    "  isRule = Head[s1] === Rule;"
    "  If[!isRule && Head[s1] =!= Equal, Throw[$Failed]];"
    "  ps = Select[DSolve`cyV, !FreeQ[DSolve`cyA, #] &]; m = Length[ps];"
    "  If[m == 0, Throw[$Failed]];"
    "  cs = Array[DSolve`cyS, m];"
    "  zs = Table[Symbol[\"DSolve`cyZ\" <> ToString[k]], {k, m}];"
    "  argsC = DSolve`cyA /. Thread[ps -> cs]; dataC = DSolve`cyD /. Thread[ps -> cs];"
    "  If[!FreeQ[dataC, Alternatives @@ DSolve`cyV], Throw[$Failed]];"
    "  body = If[isRule, (DSolve`cyU @@ DSolve`cyV) /. s1,"
    "            (s1[[1]] - s1[[2]]) /. (DSolve`cyU @@ DSolve`cyV) -> DSolve`cyW];"
    "  If[!FreeQ[body, DSolve`cyU], Throw[$Failed]];"
    "  cts = Union[Cases[body, C[_Integer][__], {0, Infinity}]];"
    "  If[Length[cts] != 1, Throw[$Failed]];"
    "  ct = First[cts]; xi = List @@ ct;"
    "  If[Length[xi] != m || !FreeQ[body /. ct -> 0, C], Throw[$Failed]];"
    "  onC = (body /. Thread[DSolve`cyV -> argsC]) /. DSolve`cyW -> dataC;"
    "  zC = (xi /. Thread[DSolve`cyV -> argsC]) /. DSolve`cyW -> dataC;"
    "  If[AnyTrue[zC, FreeQ[#, Alternatives @@ cs] &], Throw[$Failed]];"
    "  fs = Quiet[Solve[If[isRule, (onC /. Head[ct][__] -> DSolve`cyF) == dataC,"
    "                          (onC /. Head[ct][__] -> DSolve`cyF) == 0], DSolve`cyF]];"
    "  If[!MatchQ[fs, {{DSolve`cyF -> _}}], Throw[$Failed]];"
    "  h = DSolve`cyF /. fs[[1]];"
    "  If[!FreeQ[h, DSolve`cyF], Throw[$Failed]];"
    "  invs = Quiet[Solve[Thread[zs == zC], cs]] /. ConditionalExpression[e_, _] :> (e /. C[_Integer] -> 0);"
    "  If[!MatchQ[invs, {{__Rule} ..}], Throw[$Failed]];"
    "  out = {};"
    "  Do[If[FreeQ[h /. inv, Alternatives @@ cs],"
    "     new = body /. Head[ct] -> (Function @@ {zs, h /. inv});"
    "     If[isRule, AppendTo[out, new],"
    "        sols = Quiet[Solve[new == 0, DSolve`cyW]] /. ConditionalExpression[e_, _] :> (e /. C[_Integer] -> 0);"
    "        If[MatchQ[sols, {{DSolve`cyW -> _} ..}],"
    "           out = Join[out, Select[(DSolve`cyW /. #) & /@ sols, FreeQ[#, DSolve`cyW] &]]]]],"
    "    {inv, invs}];"
    "  DeleteDuplicates[out]]]]";

/* A COMPLETE INTEGRAL u = F(x, y; C[1], C[2]) (Clairaut, Charpit: two constants,
 * no arbitrary function) and data u(gamma(s)) == g(s) on a curve: the Cauchy
 * solution is an envelope.  The strip conditions F(gamma(s); a, b) == g(s) and
 * d/ds F(gamma(s); a, b) == g'(s) give (a, b) as functions of s (every branch);
 * the envelope of u = F(x, y; a(s), b(s)) over s (d/ds F == 0, solved for s)
 * gives the candidates.  An implicit complete integral is solved for u first.
 * gen, args, data, vars, u  ->  {body..} | $Failed */
static const char* CY_ENVELOPE =
    "Function[{DSolve`cyG, DSolve`cyA, DSolve`cyD, DSolve`cyV, DSolve`cyU}, Catch[Module["
    " {s1, ps, s, argsC, dataC, bodies, sols, out, F, Fs, ab, Fab, env, r},"
    "  If[!MatchQ[DSolve`cyG, {{_}}], Throw[$Failed]];"
    "  s1 = DSolve`cyG[[1, 1]];"
    "  If[!FreeQ[s1, C[_Integer][__]], Throw[$Failed]];"
    "  If[FreeQ[s1, C[1]] || FreeQ[s1, C[2]] || !FreeQ[s1 /. {C[1] -> 0, C[2] -> 0}, C[_Integer]], Throw[$Failed]];"
    "  ps = Select[DSolve`cyV, !FreeQ[DSolve`cyA, #] &];"
    "  If[Length[ps] != 1 || Length[DSolve`cyV] != 2, Throw[$Failed]];"
    "  s = DSolve`cyS1;"
    "  argsC = DSolve`cyA /. ps[[1]] -> s; dataC = DSolve`cyD /. ps[[1]] -> s;"
    "  If[!FreeQ[dataC, Alternatives @@ DSolve`cyV], Throw[$Failed]];"
    "  s1 = s1 /. {C[1] -> DSolve`cyCa, C[2] -> DSolve`cyCb};"
    "  bodies = If[Head[s1] === Rule, {(DSolve`cyU @@ DSolve`cyV) /. s1},"
    "     sols = Quiet[Solve[s1 /. (DSolve`cyU @@ DSolve`cyV) -> DSolve`cyW, DSolve`cyW]];"
    "     If[!MatchQ[sols, {{_Rule} ..}], Throw[$Failed]];"
    "     (DSolve`cyW /. #) & /@ sols /. ConditionalExpression[e_, _] :> (e /. C[_Integer] -> 0)];"
    "  out = {};"
    "  Do["
    "    Fs = F /. Thread[DSolve`cyV -> argsC];"
    "    ab = Quiet[Solve[{Fs == dataC, D[Fs, s] == D[dataC, s]}, {DSolve`cyCa, DSolve`cyCb}]]"
    "         /. ConditionalExpression[e_, _] :> (e /. C[_Integer] -> 0);"
    "    If[MatchQ[ab, {{__Rule} ..}],"
    "      Do[Fab = F /. r;"
    "         If[FreeQ[Fab, DSolve`cyCa | DSolve`cyCb] && !FreeQ[Fab, s],"
    "           env = Quiet[Solve[D[Fab, s] == 0, s]] /. ConditionalExpression[e_, _] :> (e /. C[_Integer] -> 0);"
    "           If[MatchQ[env, {{__Rule} ..}], out = Join[out, (Fab /. #) & /@ env]],"
    "           If[FreeQ[Fab, DSolve`cyCa | DSolve`cyCb], AppendTo[out, Fab]]],"
    "        {r, ab}]],"
    "    {F, bodies}];"
    "  DeleteDuplicates[Select[out, FreeQ[#, s | DSolve`cyCa | DSolve`cyCb] &]]]]]";

static Expr* cy_budgeted(Expr* call, int secs) {
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
                  (Expr*[]){ call, expr_new_integer(secs), expr_new_symbol(intern_symbol("$Aborted")) }, 3));
    if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == intern_symbol("$Aborted")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

static Expr* cy_varlist(const DSolveProblem* P) {
    Expr** v = mth_xmalloc(P->nind * sizeof(Expr*));
    for (size_t i = 0; i < P->nind; i++) v[i] = expr_new_symbol(P->ind_names[i]);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), v, P->nind);
    free(v);
    return l;
}

/* u, or Derivative[..][u], applied to exactly the variables (the PDE's point). */
static bool cy_generic(const Expr* e, const DSolveProblem* P) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.arg_count == P->nind) {
        const Expr* h = e->data.function.head;
        bool isu = (h->type == EXPR_SYMBOL && h->data.symbol.name == P->fun_names[0])
                || (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1
                    && h->data.function.args[0]->type == EXPR_SYMBOL
                    && h->data.function.args[0]->data.symbol.name == P->fun_names[0]
                    && head_is((Expr*)h->data.function.head, SYM_Derivative));
        if (isu) {
            bool all = true;
            for (size_t i = 0; i < P->nind && all; i++) {
                const Expr* a = e->data.function.args[i];
                all = a->type == EXPR_SYMBOL && a->data.symbol.name == P->ind_names[i];
            }
            if (all) return true;
        }
    }
    if (cy_generic(e->data.function.head, P)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cy_generic(e->data.function.args[i], P)) return true;
    return false;
}

/* The condition's single u-term u[a1..an] (borrowed): false on a derivative
 * condition, two different points, or no u at all. */
static bool cy_point(const Expr* e, const DSolveProblem* P, const Expr** T) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1
        && h->data.function.args[0]->type == EXPR_SYMBOL
        && h->data.function.args[0]->data.symbol.name == P->fun_names[0]) return false;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == P->fun_names[0]) {
        if (e->data.function.arg_count != P->nind) return false;
        if (*T && !expr_eq((Expr*)*T, (Expr*)e)) return false;
        *T = e;
        return true;
    }
    if (!cy_point(h, P, T)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!cy_point(e->data.function.args[i], P, T)) return false;
    return true;
}

/* u -> body checked in the condition residual Rc (u appears only at the point T). */
static bool cy_condition_holds(const DSolveProblem* P, const Expr* Rc, const Expr* T, const Expr* body) {
    /* body at the point: ReplaceAll[body, Thread[vars -> args]] (simultaneous) */
    Expr** args = mth_xmalloc(P->nind * sizeof(Expr*));
    for (size_t i = 0; i < P->nind; i++) args[i] = expr_copy(T->data.function.args[i]);
    Expr* rules = eval_and_free(ds_call1("Thread", ds_call2(SYM_Rule, cy_varlist(P),
                      expr_new_function(expr_new_symbol(SYM_List), args, P->nind))));
    free(args);
    Expr* at = eval_and_free(ds_call2(SYM_ReplaceAll, expr_copy((Expr*)body), rules));
    Expr* r = eval_and_free(ds_subst(expr_copy((Expr*)Rc), expr_copy((Expr*)T), at));
    bool ok = ds_pde_zero_judge(r);
    expr_free(r);
    return ok;
}

/* The PDE residual is NONLINEAR in its first derivatives (Clairaut, Charpit):
 * several Cauchy solutions may exist.  Placeholders for the derivatives, then a
 * second derivative in each is not identically zero. */
static bool ds_pde_is_nonlinear_first_order(const Expr* R, const DSolveProblem* P) {
    const char* U = intern_symbol("DSolve`pdeU");
    Expr* Rp = ds_pde_placeholders(expr_copy((Expr*)R), P, 1, U);
    bool nl = false;
    int e[DS_PDE_MAXIND] = { 0 };
    for (size_t i = 0; i < P->nind && !nl; i++) {
        e[i] = 1;
        const char* pi = ds_pde_dsym(e, P->nind);
        e[i] = 0;
        Expr* d = ds_d(expr_copy(Rp), expr_new_symbol(pi));
        for (size_t j = 0; j < P->nind && !nl; j++) {
            e[j] = 1;
            const char* pj = ds_pde_dsym(e, P->nind);
            e[j] = 0;
            Expr* dd = ds_d(expr_copy(d), expr_new_symbol(pj));
            nl = !ds_is_zero(dd);
            expr_free(dd);
        }
        expr_free(d);
    }
    expr_free(Rp);
    return nl;
}

Expr* dsolve_pde_cauchy_run(DSolveProblem* P);
Expr* dsolve_pde_cauchy_run(DSolveProblem* P) {
    if (!P->is_pde || P->nfun != 1 || P->nind < 2 || P->nind > DS_PDE_MAXIND || P->neq != 2)
        return NULL;
    /* the PDE is the residual at the generic point; the other is the condition */
    bool g0 = cy_generic(P->eq_residuals[0], P), g1 = cy_generic(P->eq_residuals[1], P);
    if (g0 == g1) return NULL;
    const Expr* R  = P->eq_residuals[g0 ? 0 : 1];
    const Expr* Rc = P->eq_residuals[g0 ? 1 : 0];
    if (ds_pde_order(R, P) != 1) return NULL;
    const Expr* T = NULL;
    if (!cy_point(Rc, P, &T) || !T) return NULL;

    /* the condition is linear in its u-term: Rc = a T + b, data = -b/a */
    const char* sT = intern_symbol("DSolve`cyT");
    Expr* Rs = ds_subst(expr_copy((Expr*)Rc), expr_copy((Expr*)T), expr_new_symbol(sT));
    Expr* a = ds_d(expr_copy(Rs), expr_new_symbol(sT));
    Expr* b = ds_subst(Rs, expr_new_symbol(sT), expr_new_integer(0));
    if (!ds_free_of(a, sT) || ds_is_zero(a)) { expr_free(a); expr_free(b); return NULL; }
    Expr* data = ds_simplify(ds_call2(SYM_Times, expr_new_integer(-1),
                     ds_call2(SYM_Times, b, ds_call2(SYM_Power, a, expr_new_integer(-1)))));

    /* the general solution of the PDE alone, by the cascade */
    Expr* uapp = ds_pde_uapp(P);
    Expr* gen = cy_budgeted(expr_new_function(expr_new_symbol(SYM_DSolve), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Equal),
                        (Expr*[]){ expr_copy((Expr*)R), expr_new_integer(0) }, 2),
                    expr_copy(uapp), cy_varlist(P) }, 3), CY_GEN_SECS);
    expr_free(uapp);
    if (!gen || !head_is(gen, SYM_List)) { if (gen) expr_free(gen); expr_free(data); return NULL; }

    /* the curve steps */
    Expr** targs = mth_xmalloc(P->nind * sizeof(Expr*));
    for (size_t i = 0; i < P->nind; i++) targs[i] = expr_copy(T->data.function.args[i]);
    Expr* targl = expr_new_function(expr_new_symbol(SYM_List), targs, P->nind);
    free(targs);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    /* an arbitrary function fixed on the data; else (a complete integral) the
     * envelope of the strip */
    Expr* cands = NULL;
    const char* tmpls[2] = { CY_TEMPLATE, CY_ENVELOPE };
    for (int w = 0; w < 2 && !(cands && head_is(cands, SYM_List) && cands->data.function.arg_count > 0); w++) {
        if (cands) { expr_free(cands); cands = NULL; }
        Expr* call = expr_new_function(parse_expression(tmpls[w]), (Expr*[]){ expr_copy(gen),
                         expr_copy(targl), expr_copy(data), cy_varlist(P),
                         expr_new_symbol(P->fun_names[0]) }, 5);
        cands = cy_budgeted(call, CY_STEP_SECS);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    expr_free(gen); expr_free(targl); expr_free(data);

    /* every verified candidate is a solution: a nonlinear Cauchy problem can
     * have several (Clairaut's u = x u_x + y u_y + (u_x^2 + u_y^2)/2 with
     * u(x, 0) = (1 - x^2)/2 has u = (1 - x^2)/2 +- y); a linear one has one, and
     * its other candidates (wrong inversion branches) fail the check */
    Expr* sols[CY_MAXCAND];
    size_t ns = 0;
    if (cands && head_is(cands, SYM_List)) {
        size_t nc = cands->data.function.arg_count;
        for (size_t i = 0; i < nc && i < CY_MAXCAND; i++) {
            Expr* body = expr_copy(cands->data.function.args[i]);
            /* the tidier of the candidate and its Simplify (the verifier checks
             * whichever is returned) */
            Expr* sm = cy_budgeted(ds_call1(SYM_Simplify, expr_copy(body)), CY_SIMP_SECS);
            if (sm && !ds_contains(sm, SYM_ConditionalExpression)
                && leaf_count_internal(sm, true) <= leaf_count_internal(body, true)) {
                expr_free(body); body = sm;
            } else if (sm) expr_free(sm);
            if (ds_pde_verify_explicit(P, R, body) && cy_condition_holds(P, Rc, T, body)) {
                bool dup = false;
                for (size_t q = 0; q < ns && !dup; q++) dup = expr_eq(sols[q], body);
                if (!dup) { sols[ns++] = body; body = NULL; }
            }
            if (body) expr_free(body);
            if (ns && !ds_pde_is_nonlinear_first_order(R, P)) break;   /* linear: unique */
        }
    }
    if (cands) expr_free(cands);
    if (ns == 0) return NULL;
    /* {{u -> b1}, {u -> b2}, ...} */
    Expr** inner = mth_xmalloc(ns * sizeof(Expr*));
    for (size_t q = 0; q < ns; q++) {
        Expr* one = ds_pde_assemble(P, sols[q]);              /* {{u -> b}} */
        inner[q] = expr_copy(one->data.function.args[0]);
        expr_free(one);
        expr_free(sols[q]);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), inner, ns);
    free(inner);
    return result;
}

static Expr* builtin_dsolve_pde_cauchy(Expr* res) {
    DSolveProblem P;
    if (!dsolve_parse(res, &P)) { dsolve_problem_free(&P); return NULL; }
    Expr* r = dsolve_pde_cauchy_run(&P);
    dsolve_problem_free(&P);
    return r;
}

void dsolve_pde_cauchy_init(void);
void dsolve_pde_cauchy_init(void) {
    symtab_add_builtin("DSolve`PDECauchy", builtin_dsolve_pde_cauchy);
    symtab_get_def("DSolve`PDECauchy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`PDECauchy",
        "DSolve`PDECauchy[{pde, u[gamma] == g}, u, {x1, ..., xn}] solves the Cauchy problem "
        "of a first-order PDE with data on a curve or hypersurface (u[x, 0] == g[x], "
        "u[x, x^2] == g[x], u[x, y, 0] == g[x, y], ...): the general solution from DSolve's "
        "first-order methods, its arbitrary function C[1] fixed by restricting the "
        "invariants to the data surface and inverting them with Solve.  Every inversion "
        "branch and every root of an implicit relation is a candidate; the answer is the "
        "first that satisfies the PDE and the condition by back-substitution.  Declines "
        "data on a characteristic and derivative data.");
}
