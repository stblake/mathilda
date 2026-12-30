/*
 * reduce_zerodim.c
 *
 * Zero-dimensional polynomial-system engine for `Reduce` and `Solve`.
 * See reduce_zerodim.h for the algorithm and contract.
 */
#include "reduce_zerodim.h"

#include "eval.h"
#include "sym_names.h"
#include "reduce_real_util.h"   /* rru_sign_of */
#include "flint_qqbar.h"        /* flint_qqbar_is_real / _equal */
#include "simp_internal.h"      /* is_real_constant_symbol */

#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ *
 *  Small helpers                                                      *
 * ------------------------------------------------------------------ */

static bool is_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

/* True if `e` (or any subexpression) is one of the solve variables -- used to
 * reject a parametric (positive-dimensional) Solve answer. */
static bool contains_solve_var(const Expr* e, Expr** vars, int nv) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < nv; i++)
            if (vars[i]->type == EXPR_SYMBOL
                && vars[i]->data.symbol.name == e->data.symbol.name)
                return true;
        return false;
    }
    if (e->type == EXPR_FUNCTION) {
        if (contains_solve_var(e->data.function.head, vars, nv)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (contains_solve_var(e->data.function.args[i], vars, nv)) return true;
    }
    return false;
}

/* True if `e` has a free symbol that is not a variable and not a named
 * constant: a parameter. */
static bool has_parameter(const Expr* e, Expr** vars, int nv) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        if (is_real_constant_symbol(n) || n == SYM_I || n == SYM_True || n == SYM_False
            || n == SYM_Infinity || n == SYM_ComplexInfinity) return false;
        return !contains_solve_var(e, vars, nv);
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_FUNCTION
        && has_parameter(e->data.function.head, vars, nv)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_parameter(e->data.function.args[i], vars, nv)) return true;
    return false;
}

/* Index of `sym` in vars[0..nv-1], or -1. */
static int var_index(const Expr* sym, Expr** vars, int nv) {
    if (!sym || sym->type != EXPR_SYMBOL) return -1;
    for (int i = 0; i < nv; i++)
        if (vars[i]->type == EXPR_SYMBOL
            && vars[i]->data.symbol.name == sym->data.symbol.name)
            return i;
    return -1;
}

/* Substitute vars[i] -> val[i] into `poly` and evaluate to a constant. */
static Expr* subst_branch(const Expr* poly, Expr** vars, Expr** val, int nv) {
    Expr** rules = malloc((size_t)nv * sizeof(Expr*));
    for (int i = 0; i < nv; i++)
        rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_copy(vars[i]), expr_copy(val[i]) }, 2);
    Expr* rlist = expr_new_function(expr_new_symbol(SYM_List), rules, (size_t)nv);
    free(rules);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)poly), rlist }, 2));
}

/* ------------------------------------------------------------------ *
 *  Branch accumulator: an owned array of solution branches, each a    *
 *  List[Rule[var, val], ...] over all nv variables.                   *
 * ------------------------------------------------------------------ */

/* Each branch may carry a parameter condition (an owned relation free of the
 * variables, or NULL): the branch holds only where its condition does. */
typedef struct { Expr** b; Expr** cond; int n, cap; } Branches;

static void branches_push(Branches* B, Expr* branch /*owned*/, Expr* cond /*owned, NULL*/) {
    /* Structural dedup: a solution reached via two conjuncts appears once. */
    for (int i = 0; i < B->n; i++)
        if (expr_eq(B->b[i], branch)
            && ((!B->cond[i] && !cond) || (B->cond[i] && cond && expr_eq(B->cond[i], cond)))) {
            expr_free(branch);
            if (cond) expr_free(cond);
            return;
        }
    if (B->n == B->cap) {
        B->cap = B->cap ? B->cap * 2 : 4;
        B->b = realloc(B->b, (size_t)B->cap * sizeof(Expr*));
        B->cond = realloc(B->cond, (size_t)B->cap * sizeof(Expr*));
    }
    B->cond[B->n] = cond;
    B->b[B->n++] = branch;
}

static void branches_free(Branches* B) {
    for (int i = 0; i < B->n; i++) { expr_free(B->b[i]); if (B->cond[i]) expr_free(B->cond[i]); }
    free(B->b);
    free(B->cond);
}

/* A relation `poly REL 0` as an expression. */
static Expr* zd_atom_expr(const RAtom* a) {
    const char* h = a->rel == R_EQ ? SYM_Equal : a->rel == R_NE ? SYM_Unequal
                  : a->rel == R_LT ? SYM_Less : SYM_LessEqual;
    return expr_new_function(expr_new_symbol(h),
        (Expr*[]){ expr_copy(a->poly), expr_new_integer(0) }, 2);
}

/* The parameter condition of a conjunct: the conjunction of its atoms free of
 * the variables, reduced over its own symbols when Reduce can (y - 2 == 0 is
 * y == 2, y^2 - 2 == 0 is y == -Sqrt[2] || y == Sqrt[2]), else kept as it
 * stands.  Owned. */
static Expr* zd_param_condition(const RAtom** pa, int npa, bool reals) {
    Expr** parts = malloc((size_t)npa * sizeof(Expr*));
    for (int i = 0; i < npa; i++) parts[i] = zd_atom_expr(pa[i]);
    Expr* P = npa == 1 ? parts[0] : expr_new_function(expr_new_symbol(SYM_And), parts, (size_t)npa);
    free(parts);
    P = eval_and_free(P);
    Expr* r = eval_and_free(reals
        ? expr_new_function(expr_new_symbol(SYM_Reduce),
              (Expr*[]){ expr_copy(P), expr_new_symbol(SYM_Reals) }, 2)
        : expr_new_function(expr_new_symbol(SYM_Reduce), (Expr*[]){ expr_copy(P) }, 1));
    if (is_head(r, SYM_Reduce)) { expr_free(r); return P; }
    expr_free(P);
    return r;
}

/* ------------------------------------------------------------------ *
 *  Per-conjunct solver                                                *
 * ------------------------------------------------------------------ */

/* Sign of a variable-free value with the algebraic (qqbar) test first and a
 * certified numeric fallback for a transcendental one (Log[3]/Log[2]): a
 * NumericQ value whose 40-digit approximation is real and of magnitude above
 * 10^-20 has that sign.  -2 when undecided (zero or near-zero transcendentals,
 * symbolic values). */
static int zd_sign(const Expr* V) {
    int s = rru_sign_of(V);
    if (s != -2) return s;
    Expr* nq = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
        (Expr*[]){ expr_copy((Expr*)V) }, 1));
    bool numeric = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    expr_free(nq);
    if (!numeric) return -2;
    Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
        (Expr*[]){ expr_copy((Expr*)V), expr_new_integer(40) }, 2));
    bool real = nv->type == EXPR_REAL || nv->type == EXPR_INTEGER || nv->type == EXPR_BIGINT
#ifdef USE_MPFR
             || nv->type == EXPR_MPFR
#endif
             ;
    int out = -2;
    if (real) {
        Expr* big = eval_and_free(expr_new_function(expr_new_symbol(SYM_Greater),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ expr_copy(nv) }, 1),
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_new_integer(10), expr_new_integer(-20) }, 2) }, 2));
        if (big->type == EXPR_SYMBOL && big->data.symbol.name == SYM_True) {
            Expr* pos = eval_and_free(expr_new_function(expr_new_symbol(SYM_Greater),
                (Expr*[]){ expr_copy(nv), expr_new_integer(0) }, 2));
            out = (pos->type == EXPR_SYMBOL && pos->data.symbol.name == SYM_True) ? 1 : -1;
            expr_free(pos);
        }
        expr_free(big);
    }
    expr_free(nv);
    return out;
}

/* Decide whether the side relation `a` (rel over its poly) holds at branch
 * value V = poly(branch).  Returns 1 (holds), 0 (fails), -1 (undecidable). */
static int side_holds(RRel rel, const Expr* V) {
    switch (rel) {
        case R_LT: { int s = zd_sign(V); return (s == -2) ? -1 : (s < 0); }
        case R_LE: { int s = zd_sign(V); return (s == -2) ? -1 : (s <= 0); }
        case R_NE: {
            Expr* zero = expr_new_integer(0);
            int e = flint_qqbar_equal(V, zero);   /* 1 eq, 0 ne, -1 undecided */
            expr_free(zero);
            if (e == -1) return -1;
            return e == 0;                        /* holds iff not equal */
        }
        default: return -1;                       /* R_EQ/R_ELEM never here */
    }
}

/* Does `e` contain a subexpression with head `h` anywhere? */
static bool has_head_deep(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_head(e, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_head_deep(e->data.function.args[i], h)) return true;
    return false;
}

/* Solve the zero-dimensional equational subsystem of `conj` over the complexes,
 * filter by its side relations (and realness when `reals`), and append the
 * surviving branches to `B`.  Returns 1 (handled -- branches appended, possibly
 * none) or 0 (DECLINE). */
static int zerodim_conj(const RConj* conj, Expr** vars, int nv, bool reals,
                        bool solve_mode, const ReduceOpts* opts, Branches* B) {
    if (conj->is_false) return 1;                 /* no solutions, handled */

    /* Partition atoms into equations, side relations and parameter atoms --
     * those free of every variable (y == 2 in Reduce[x^2 == 1 && y == 2, x]).
     * A parameter atom cannot be solved for the variables: handed to Solve as
     * an equation it made the system inconsistent, so the conjunct came out
     * False.  Reduce carries it as the condition of each branch; Solve's
     * generic answer treats a parameter equation as false and a parameter
     * disequation as true, and declines on a parameter ordering. */
    Expr** eqs = malloc((size_t)(conj->n ? conj->n : 1) * sizeof(Expr*));
    int neq = 0;
    const RAtom** side = malloc((size_t)(conj->n ? conj->n : 1) * sizeof(RAtom*));
    int nside = 0;
    const RAtom** pat = malloc((size_t)(conj->n ? conj->n : 1) * sizeof(RAtom*));
    int npat = 0;
    Expr* pcond = NULL;
    int rc = 1;                                   /* 1 = handled, 0 = decline */

    for (int k = 0; k < conj->n; k++) {
        const RAtom* a = &conj->a[k];
        if (a->rel == R_ELEM || a->nonconst_denom) { rc = 0; goto cleanup; }
        if (!contains_solve_var(a->poly, vars, nv)) {
            if (solve_mode) {
                if (a->rel == R_EQ) goto cleanup;            /* generically false */
                if (a->rel == R_NE) continue;                /* generically true */
                rc = 0; goto cleanup;
            }
            pat[npat++] = a;
            continue;
        }
        /* Reduce needs the complete solution set, but the nested Solve gives
         * the generic one: an equation with a parameter (a x == 0) would lose
         * its degenerate cases (a == 0 && x != 1 in Reduce[a x == 0 && x != 1,
         * x], which came out x == 0).  Not this engine's: decline. */
        if (!solve_mode && a->rel == R_EQ && has_parameter(a->poly, vars, nv)) {
            rc = 0; goto cleanup;
        }
        if (a->rel == R_EQ) {
            eqs[neq++] = expr_new_function(expr_new_symbol(SYM_Equal),
                (Expr*[]){ expr_copy(a->poly), expr_new_integer(0) }, 2);
        } else {
            side[nside++] = a;                    /* R_NE / R_LT / R_LE */
        }
    }
    if (neq == 0) { rc = 0; goto cleanup; }       /* not pinned -> not our job */
    /* A variable no equation mentions is free: not zero-dimensional.  Decline
     * before asking Solve, whose Solve::svars for the probe would leak. */
    for (int v = 0; v < nv; v++) {
        bool seen = false;
        for (int i = 0; i < neq && !seen; i++) seen = contains_solve_var(eqs[i], &vars[v], 1);
        if (!seen) { rc = 0; goto cleanup; }
    }

    /* Build and evaluate Solve[And(eqs), List(vars)] over the complexes. */
    Expr* eqconj = (neq == 1) ? eqs[0]
        : expr_new_function(expr_new_symbol(SYM_And), eqs, (size_t)neq);
    Expr** vcopy = malloc((size_t)nv * sizeof(Expr*));
    for (int i = 0; i < nv; i++) vcopy[i] = expr_copy(vars[i]);
    Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), vcopy, (size_t)nv);
    free(vcopy);
    /* Kept for a Reals retry (below) before ownership passes into the call. */
    Expr* eq_keep = reals ? expr_copy(eqconj) : NULL;
    Expr* vl_keep = reals ? expr_copy(vlist) : NULL;
    Expr* base[2] = { eqconj, vlist };            /* ownership passes on */
    neq = 0;                                       /* eqs[] now owned by eqconj */
    Expr* call = reduce_opts_build_solve(base, 2, opts);
    Expr* sols = eval_and_free(call);

    /* Over the complexes a transcendental equation answers with periodic
     * ConditionalExpression families (2^x == 8: x = 3 + 2 Pi I C[1]/Log[2]),
     * which the filter below must reject as positive-dimensional.  The
     * ordering constraints make the problem real, and over the Reals such an
     * equation can be discrete (x = 3), so ask Solve again with that domain.
     * A polynomial system never produces a family, so its answer -- and this
     * engine's behaviour on it -- is unchanged. */
    bool real_answers = false;   /* sols came from Solve over the Reals */
    if (reals && has_head_deep(sols, SYM_ConditionalExpression)) {
        Expr* rbase[3] = { eq_keep, vl_keep, expr_new_symbol(SYM_Reals) };
        eq_keep = vl_keep = NULL;
        Expr* rsols = eval_and_free(reduce_opts_build_solve(rbase, 3, opts));
        if (is_head(rsols, SYM_List)) { expr_free(sols); sols = rsols; real_answers = true; }
        else expr_free(rsols);
    }
    if (eq_keep) expr_free(eq_keep);
    if (vl_keep) expr_free(vl_keep);

    if (!is_head(sols, SYM_List)) { expr_free(sols); rc = 0; goto cleanup; }

    /* Each element is a solution branch: List[Rule[var, val], ...]. */
    Expr** val = malloc((size_t)nv * sizeof(Expr*));
    for (size_t t = 0; t < sols->data.function.arg_count && rc; t++) {
        Expr* row = sols->data.function.args[t];
        for (int i = 0; i < nv; i++) val[i] = NULL;

        /* Read the branch into val[] (indexed by variable), rejecting a
         * parametric / underdetermined / conditional answer. */
        bool clean = is_head(row, SYM_List);
        for (size_t j = 0; clean && j < row->data.function.arg_count; j++) {
            Expr* rule = row->data.function.args[j];
            if (!is_head(rule, SYM_Rule) || rule->data.function.arg_count != 2) { clean = false; break; }
            int vi = var_index(rule->data.function.args[0], vars, nv);
            Expr* rv = rule->data.function.args[1];
            if (vi < 0 || val[vi] != NULL
                || is_head(rv, SYM_ConditionalExpression)
                || contains_solve_var(rv, vars, nv)) { clean = false; break; }
            val[vi] = rv;                         /* borrowed from sols */
        }
        if (clean)
            for (int i = 0; i < nv; i++) if (!val[i]) { clean = false; break; }
        if (!clean) { rc = 0; break; }            /* positive-dimensional -> decline */

        /* Filter: realness (Reals domain) then each side relation. */
        bool keep = true;
        if (reals && !real_answers) {
            for (int i = 0; i < nv && keep; i++) {
                int r = flint_qqbar_is_real(val[i]);
                if (r == -1) { rc = 0; break; }   /* undecidable -> decline */
                if (r == 0) keep = false;         /* non-real -> drop branch */
            }
        }
        for (int s = 0; s < nside && keep && rc; s++) {
            Expr* V = subst_branch(side[s]->poly, vars, val, nv);
            int h = side_holds(side[s]->rel, V);
            expr_free(V);
            if (h == -1) { rc = 0; break; }       /* undecidable -> decline */
            if (h == 0) keep = false;             /* violated -> drop branch */
        }
        if (!rc) break;
        if (!keep) continue;

        /* Surviving branch: emit List[Rule[var_i, val_i], ...] in var order. */
        Expr** rules = malloc((size_t)nv * sizeof(Expr*));
        for (int i = 0; i < nv; i++)
            rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_copy(vars[i]), expr_copy(val[i]) }, 2);
        if (npat && !pcond) pcond = zd_param_condition(pat, npat, reals);
        branches_push(B, expr_new_function(expr_new_symbol(SYM_List), rules, (size_t)nv),
                      pcond ? expr_copy(pcond) : NULL);
        free(rules);
    }
    free(val);
    expr_free(sols);

cleanup:
    for (int i = 0; i < neq; i++) expr_free(eqs[i]);
    free(eqs);
    free((void*)side);
    free((void*)pat);
    if (pcond) expr_free(pcond);
    return rc;
}

/* Fill `B` from every conjunct of `F`; returns false (and frees `B`) on any
 * decline. */
static bool collect_branches(const RForm* F, Expr** vars, int nv, bool reals,
                             bool solve_mode, const ReduceOpts* opts, Branches* B) {
    memset(B, 0, sizeof(*B));
    for (int i = 0; i < F->n; i++)
        if (!zerodim_conj(F->c[i], vars, nv, reals, solve_mode, opts, B)) {
            branches_free(B);
            return false;
        }
    return true;
}

/* ------------------------------------------------------------------ *
 *  Reduce formatter: Or of And(var == val)                            *
 * ------------------------------------------------------------------ */

/* One branch (List[Rule[var,val]]) -> And(Equal[var,val], ...). */
static Expr* branch_to_and(const Expr* branch, const Expr* cond) {
    size_t n = branch->data.function.arg_count;
    size_t k = cond ? 1 : 0;   /* the parameter condition leads */
    Expr** parts = malloc((n + k) * sizeof(Expr*));
    if (cond) parts[0] = expr_copy((Expr*)cond);
    for (size_t j = 0; j < n; j++) {
        Expr* rule = branch->data.function.args[j];
        parts[k + j] = expr_new_function(expr_new_symbol(SYM_Equal),
            (Expr*[]){ expr_copy(rule->data.function.args[0]),
                       expr_copy(rule->data.function.args[1]) }, 2);
    }
    n += k;
    Expr* out = (n == 1) ? parts[0]
        : expr_new_function(expr_new_symbol(SYM_And), parts, n);
    free(parts);
    return out;
}

Expr* reduce_zerodim(const RForm* F, Expr** vars, int nv, bool reals,
                     const ReduceOpts* opts) {
    if (F->is_true) return expr_new_symbol(SYM_True);
    if (F->n == 0)  return expr_new_symbol(SYM_False);

    Branches B;
    if (!collect_branches(F, vars, nv, reals, false, opts, &B)) return NULL;

    Expr* out;
    if (B.n == 0) out = expr_new_symbol(SYM_False);
    else {
        Expr** disj = malloc((size_t)B.n * sizeof(Expr*));
        for (int i = 0; i < B.n; i++) disj[i] = branch_to_and(B.b[i], B.cond[i]);
        out = (B.n == 1) ? disj[0]
            : expr_new_function(expr_new_symbol(SYM_Or), disj, (size_t)B.n);
        free(disj);
    }
    branches_free(&B);
    return eval_and_free(out);                    /* flatten And/Or */
}

/* ------------------------------------------------------------------ *
 *  Solve formatter: List of solution rule-lists                       *
 * ------------------------------------------------------------------ */

/* Collect vars (symbol or List of symbols) into a borrowed pointer array. */
static Expr** collect_vars(const Expr* vars, int* nv_out) {
    if (vars->type == EXPR_SYMBOL) {
        Expr** v = malloc(sizeof(Expr*)); v[0] = (Expr*)vars; *nv_out = 1; return v;
    }
    int nv = (int)vars->data.function.arg_count;
    Expr** v = malloc((size_t)nv * sizeof(Expr*));
    for (int i = 0; i < nv; i++) v[i] = vars->data.function.args[i];
    *nv_out = nv;
    return v;
}

/* Does `e` contain an ordering inequality head (Less/LessEqual/Greater/
 * GreaterEqual/Inequality)?  Such a relation is only meaningful over an ordered
 * field, so its presence forces the Reals when no domain was named. */
static bool has_ordering(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Less || n == SYM_LessEqual || n == SYM_Greater
            || n == SYM_GreaterEqual || n == SYM_Inequality) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_ordering(e->data.function.args[i])) return true;
    return false;
}

/* Does `e` (an And / bare relation) carry at least one inequality or
 * disequation conjunct -- the constraint that the plain system specialists
 * refuse?  Without one, this engine yields to Solve's own dispatch. */
static bool has_side_constraint(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Less || n == SYM_LessEqual || n == SYM_Greater
            || n == SYM_GreaterEqual || n == SYM_Inequality || n == SYM_Unequal)
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_side_constraint(e->data.function.args[i])) return true;
    return false;
}

Expr* reduce_zerodim_solve(const Expr* expr, const Expr* vars, const Expr* dom,
                           const SolvePolyOpts* poly) {
    /* Only step in for the mixed equation + constraint case; a pure equation
     * system is left to Solve's own specialists (byte-for-byte unchanged). */
    if (!has_side_constraint(expr)) return NULL;

    /* Domain: Reals / Complexes explicit; else Reals iff an ordering
     * inequality is present (undefined over the complexes otherwise). */
    bool reals;
    if (dom && dom->type == EXPR_SYMBOL) {
        if (dom->data.symbol.name == SYM_Reals) reals = true;
        else if (dom->data.symbol.name == SYM_Complexes) reals = false;
        else return NULL;                          /* Integers/Rationals: not here */
    } else {
        reals = has_ordering(expr);
    }

    int nv = 0;
    Expr** vlist = collect_vars(vars, &nv);
    if (nv == 0) { free(vlist); return NULL; }

    bool ok = true;
    RForm* F = reduce_form_from_expr(expr, vlist, nv, &ok);
    if (!ok) { rform_free(F); free(vlist); return NULL; }
    rform_simplify(F, vlist, nv);

    ReduceOpts opts;
    reduce_opts_default(&opts);
    if (poly) opts.poly = *poly;

    Expr* out = NULL;
    if (F->is_true) {
        /* A tautology among constraints alone is not a discrete solution set;
         * decline rather than fabricate {{}}. */
        out = NULL;
    } else if (F->n == 0) {
        out = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);   /* {} */
    } else {
        Branches B;
        if (collect_branches(F, vlist, nv, reals, true, &opts, &B)) {
            Expr** rows = B.n ? malloc((size_t)B.n * sizeof(Expr*)) : NULL;
            for (int i = 0; i < B.n; i++) rows[i] = expr_copy(B.b[i]);
            out = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)B.n);
            free(rows);
            branches_free(&B);
        }
    }

    rform_free(F);
    free(vlist);
    return out;
}
