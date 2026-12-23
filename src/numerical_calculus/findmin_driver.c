/* findmin_driver.c — FindMinimum / FindMaximum driver + builtins.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"
#include "compile/autocompile.h"  /* autocompile_new_prec: WorkingPrecision programs */
#include "print.h"    /* expr_to_string: FindMinimum::nrnum / ::dupv */
#include "common.h"   /* head_is */
#include "numeric.h"  /* expr_is_numeric_quantity */


/* ------------------------------------------------------------------ *
 *  Driver                                                              *
 * ------------------------------------------------------------------ */

/* f as a sum of squares sum_i c_i e_i^2 (c_i >= 0 constants, e_i depending on
 * the variables or not): the residual List {Sqrt[c_i] e_i}, owned; NULL when
 * f is not of that form.  f is evaluated first, so Total[(model - y)^2] and
 * Dot[r, r] arrive as a Plus of squares. */
/* Automatic picks Levenberg-Marquardt for a sum of at most this many squares. */
#define FM_AUTO_LM_MAX_RESIDUALS 2000


static Expr* fm_sum_of_squares(Expr* f, Expr** vars, size_t n) {
    (void)vars; (void)n;
    Expr* fe = eval_and_free(expr_copy(f));
    if (!fe) return NULL;
    size_t nt = head_is(fe, SYM_Plus) ? fe->data.function.arg_count : 1;
    Expr* const* terms = head_is(fe, SYM_Plus) ? fe->data.function.args : &fe;
    Expr** res = calloc(nt ? nt : 1, sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        Expr* t = terms[i];
        Expr* c = NULL;
        Expr* sq = t;
        if (head_is(t, SYM_Times) && t->data.function.arg_count == 2 &&
            expr_is_numeric_quantity(t->data.function.args[0])) {
            c = t->data.function.args[0];
            sq = t->data.function.args[1];
        }
        double cv = 1.0;
        if (c && (!fm_expr_to_double_real(c, &cv) || cv < 0.0)) { ok = false; break; }
        if (head_is(sq, SYM_Power) && sq->data.function.arg_count == 2 &&
            sq->data.function.args[1]->type == EXPR_INTEGER && sq->data.function.args[1]->data.integer == 2) {
            Expr* e = expr_copy(sq->data.function.args[0]);
            res[i] = c ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                             expr_new_function(expr_new_symbol(SYM_Sqrt), (Expr*[]){ expr_copy(c) }, 1), e }, 2))
                       : e;
        } else if (!c && expr_is_numeric_quantity(t) && fm_expr_to_double_real(t, &cv) && cv >= 0.0) {
            res[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Sqrt), (Expr*[]){ expr_copy(t) }, 1));
        } else ok = false;
    }
    Expr* out = NULL;
    if (ok) out = expr_new_function(expr_new_symbol(SYM_List), res, nt);
    else for (size_t i = 0; i < nt; i++) if (res[i]) expr_free(res[i]);
    free(res);
    expr_free(fe);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Disjunctive constraints (Or, Xor, Nand, Nor, Implies, Not, ...)     *
 * ------------------------------------------------------------------ *
 * The smooth local solvers take a conjunction of comparisons.  A constraint
 * with another connective is put in disjunctive normal form (LogicalExpand,
 * which also turns Not[a > b] into a <= b); each branch, a conjunction, is
 * solved from the same start, and the feasible branch with the lowest
 * objective is the answer -- the reference's FindMinimum[{(a - 2)^2 +
 * (b - 0.3)^2, Xor[a > 2.5, b > 0.35]}, {a, b}] is {0.0025, {a -> 2.,
 * b -> 0.35}}, the better of the two branches (finding #18). */
#define FM_MAX_DNF_BRANCHES 32

static bool fm_has_logical(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Or || h == SYM_Xor || h == SYM_Nand || h == SYM_Nor || h == SYM_Implies
            || h == SYM_Equivalent || h == SYM_Not)
            return true;
        if (h != SYM_And && h != SYM_List) return false;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fm_has_logical(e->data.function.args[i])) return true;
    return false;
}

/* The violation of the conjunction `branch` at the rules `sol` (0 when
 * satisfied to 1e-6 relative); +Infinity when a comparison cannot be read. */
static double fm_branch_violation(Expr* branch, Expr* sol) {
    Expr* norm = comparison_chains_as_inequalities(branch);
    size_t nc = head_is(norm, SYM_And) ? norm->data.function.arg_count : 1;
    Expr* const* cs = head_is(norm, SYM_And) ? norm->data.function.args : &norm;
    double viol = 0.0;
    for (size_t k = 0; k < nc; k++) {
        Expr* c = cs[k];
        if (c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True) continue;
        /* binary comparisons, and the pairs of an Inequality chain */
        size_t npairs = 0;
        bool chain = head_is(c, SYM_Inequality) && c->data.function.arg_count >= 3
                  && (c->data.function.arg_count & 1u);
        if (chain) npairs = (c->data.function.arg_count - 1) / 2;
        else if (c->type == EXPR_FUNCTION && c->data.function.arg_count == 2) npairs = 1;
        else { viol = INFINITY; break; }
        for (size_t q = 0; q < npairs; q++) {
            Expr* a = chain ? c->data.function.args[2 * q] : c->data.function.args[0];
            Expr* b = chain ? c->data.function.args[2 * q + 2] : c->data.function.args[1];
            const char* op = chain
                ? (c->data.function.args[2 * q + 1]->type == EXPR_SYMBOL
                   ? c->data.function.args[2 * q + 1]->data.symbol.name : NULL)
                : (c->data.function.head->type == EXPR_SYMBOL
                   ? c->data.function.head->data.symbol.name : NULL);
            Expr* av = eval_and_free(expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_ReplaceAll), (Expr*[]){ expr_copy(a), expr_copy(sol) }, 2) }, 1));
            Expr* bv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_ReplaceAll), (Expr*[]){ expr_copy(b), expr_copy(sol) }, 2) }, 1));
            double ad, bd;
            bool num = fm_expr_to_double_real(av, &ad) && fm_expr_to_double_real(bv, &bd);
            expr_free(av); expr_free(bv);
            if (!num || !op) { viol = INFINITY; break; }
            double dlt = ad - bd, tol = 1e-6 * (1.0 + fabs(ad) + fabs(bd)), v = 0.0;
            if (op == SYM_Less || op == SYM_LessEqual)            v = dlt > tol ? dlt : 0.0;
            else if (op == SYM_Greater || op == SYM_GreaterEqual) v = -dlt > tol ? -dlt : 0.0;
            else if (op == SYM_Equal)                             v = fabs(dlt) > tol ? fabs(dlt) : 0.0;
            else if (op == SYM_Unequal)                           v = fabs(dlt) <= 0.0 ? 1.0 : 0.0;
            else { viol = INFINITY; break; }
            viol += v;
        }
        if (!isfinite(viol)) break;
    }
    expr_free(norm);
    return viol;
}

/* A Complex[a, b] number whose imaginary part is not a rounding residue
 * (fm_expr_to_double_real reads those as real). */
static bool fm_is_complex_value(Expr* v) {
    double d;
    return head_is(v, SYM_Complex) && !fm_expr_to_double_real(v, &d);
}

/* FindMinimum#7: an objective that is not a real number at the starting
 * point (an undefined f[x]) is FindMinimum::nrnum, as in the reference -- the
 * bracket search reported "bracket-finding failed".  Machine runs only; the
 * MPFR path evaluates its own way.  False (with the message) when the start
 * is not a real number.  One evaluation of the whole objective: on the
 * Levenberg-Marquardt path, which evaluates the residuals itself, it is
 * deferred until that path declines (on a 1e5-term sum of squares it was a
 * third of the call). */
static bool fm_start_value_ok(const char* fn_name, Expr* f_raw, FmVarBind* binds, const double* x_vec,
                              size_t n, FmOpts* opts_p, Expr** vars, Expr** orig_vars,
                              Expr** ovf_out) {
#define opts (*opts_p)

        double f0;
        bool saved_q = g_fm_quiet;
        g_fm_quiet = true;
        bool num0 = fm_eval_scalar(f_raw, binds, x_vec, n, &opts, &f0);
        g_fm_quiet = saved_q;
        for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
        if (!num0) {
            Expr** vals = (Expr**)calloc(n ? n : 1, sizeof(Expr*));
            for (size_t i = 0; i < n; i++) vals[i] = expr_new_real(x_vec[i]);
            NumericSpec ms; ms.mode = NUMERIC_MODE_MACHINE; ms.bits = 53;
            Expr* fv = fm_eval_with_bindings(f_raw, binds, vals, n, NULL, ms);
            /* A value that is no number at all (it still carries a symbol)
             * or a complex number (Sqrt[x] at x = -1, complex data: the
             * search returned unevaluated with no message) is ::nrnum, as in
             * the reference; a pole at the start is left to the solvers,
             * which may step off it. */
            bool real_num = !fv || (expr_is_numeric_quantity(fv) && !fm_is_complex_value(fv)) ||
                            (fv->type == EXPR_SYMBOL &&
                             (fv->data.symbol.name == SYM_Indeterminate ||
                              fv->data.symbol.name == SYM_ComplexInfinity ||
                              fv->data.symbol.name == SYM_Infinity)) ||
                            head_is(fv, SYM_DirectedInfinity) ||
                            (head_is(fv, SYM_Times) && fv->data.function.arg_count == 2 &&
                             fv->data.function.args[1]->type == EXPR_SYMBOL &&
                             fv->data.function.args[1]->data.symbol.name == SYM_Infinity);
            /* A real value past the machine range (Exp[1000.]): no machine
             * search can start there; the caller answers with it (*ovf_out,
             * owned), as the reference does. */
            double dv;
            if (fv && ovf_out && fm_expr_to_double_real(fv, &dv) && !isfinite(dv)) {
                *ovf_out = fv;
                for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
                for (size_t i = 0; i < n; i++) expr_free(vals[i]);
                free(vals);
                return false;
            }
            if (!real_num) {
                char* fs = fv ? fm_short_string(fv, 200) : NULL;
                Expr* vl = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
                Expr* pl = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
                for (size_t i = 0; i < n; i++) {
                    vl->data.function.args[i] = expr_copy(orig_vars ? orig_vars[i] : vars[i]);
                    pl->data.function.args[i] = expr_new_real(x_vec[i]);
                }
                char* vs = expr_to_string(vl);
                char* ps = expr_to_string(pl);
                fm_warn(fn_name, "nrnum", "The function value %s is not a real number at %s = %s.",
                        fs ? fs : "?", vs ? vs : "?", ps ? ps : "?");
                free(fs); free(vs); free(ps);
                expr_free(vl); expr_free(pl);
            }
            if (fv) expr_free(fv);
            for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
            for (size_t i = 0; i < n; i++) expr_free(vals[i]);
            free(vals);
            if (!real_num) return false;
        }
    #undef opts
    return true;
}

/* FindMinimum::nrlnum: evaluate the residual list `resid` at the start x0;
 * when some entry is not a real number (complex, or symbolic) say so and
 * return true.  False (silent) when every entry is real, or the list did not
 * evaluate to one. */
static bool fm_residuals_not_real(const char* fn_name, Expr* resid, FmVarBind* binds,
                                  const double* x0, size_t n, Expr** vars, Expr** orig_vars) {
    Expr** vals = (Expr**)calloc(n ? n : 1, sizeof(Expr*));
    for (size_t i = 0; i < n; i++) vals[i] = expr_new_real(x0[i]);
    NumericSpec ms; ms.mode = NUMERIC_MODE_MACHINE; ms.bits = 53;
    Expr* rv = fm_eval_with_bindings(resid, binds, vals, n, NULL, ms);
    for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
    bool bad = false;
    if (rv && head_is(rv, SYM_List))
        for (size_t k = 0; k < rv->data.function.arg_count && !bad; k++) {
            Expr* e = rv->data.function.args[k];
            double d;
            bad = !fm_expr_to_double_real(e, &d)
                && (fm_is_complex_value(e) || !expr_is_numeric_quantity(e));
        }
    if (bad) {
        char* fs = fm_short_string(rv, 200);
        Expr* vl = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
        Expr* pl = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
        for (size_t i = 0; i < n; i++) {
            vl->data.function.args[i] = expr_copy(orig_vars ? orig_vars[i] : vars[i]);
            pl->data.function.args[i] = expr_new_real(x0[i]);
        }
        char* vs = expr_to_string(vl);
        char* ps = expr_to_string(pl);
        fm_warn(fn_name, "nrlnum", "The function value %s is not a list of real numbers with "
                "dimensions {%zu} at %s = %s.", fs ? fs : "?", rv->data.function.arg_count,
                vs ? vs : "?", ps ? ps : "?");
        free(fs); free(vs); free(ps);
        expr_free(vl); expr_free(pl);
    }
    expr_free(rv);
    for (size_t i = 0; i < n; i++) expr_free(vals[i]);
    free(vals);
    return bad;
}

/* The answer when the objective's value at the start is past the machine
 * range (FindMinimum[Exp[x], {x, 1000}]): every machine trial point near it
 * overflows too, so there is no machine search to run.  The reference
 * answers with the arbitrary-precision value at the start and ::fmgz; so
 * does this (fval owned, consumed). */
static Expr* fm_overflow_start_result(const char* fn_name, Expr* fval, Expr** vars,
                                      Expr** orig_vars, const double* x_vec, size_t n) {
    fm_warn(fn_name, "fmgz", "Encountered a gradient that is effectively zero. The result "
            "returned may not be a minimum; it may be a maximum or a saddle point.");
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
    for (size_t i = 0; i < n; i++)
        rl->data.function.args[i] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
            expr_copy(orig_vars ? orig_vars[i] : vars[i]), expr_new_real(x_vec[i]) }, 2);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ fval, rl }, 2);
}

static Expr* findmin_driver(Expr* res, const char* fn_name);

/* Solve FindMinimum[{f, branch_k}, specs, opts] for every branch of the DNF
 * `dnf` (an Or of conjunctions) quietly and return the feasible result with
 * the lowest objective (owned), or NULL after FindMinimum::nsol.  `specs` and
 * the trailing options of `res` are those of the call. */
static Expr* fm_solve_dnf(Expr* res, size_t pos_end, const char* fn_name,
                          Expr* f_raw, Expr* dnf, Expr* specs) {
    size_t nb = dnf->data.function.arg_count;
    size_t argc = res->data.function.arg_count;
    Expr* best = NULL;
    double best_f = INFINITY;
    bool saved_quiet = g_fm_quiet;
    for (size_t k = 0; k < nb; k++) {
        Expr* br = dnf->data.function.args[k];
        size_t nargc = 2 + (argc - pos_end);
        Expr** na = (Expr**)malloc(sizeof(Expr*) * nargc);
        na[0] = expr_new_function(expr_new_symbol(SYM_List),
                                  (Expr*[]){ expr_copy(f_raw), expr_copy(br) }, 2);
        na[1] = expr_copy(specs);
        for (size_t i = pos_end; i < argc; i++) na[2 + i - pos_end] = expr_copy(res->data.function.args[i]);
        Expr* call = expr_new_function(expr_new_symbol(SYM_FindMinimum), na, nargc);
        free(na);
        g_fm_quiet = true;
        Expr* r = findmin_driver(call, fn_name);
        g_fm_quiet = saved_quiet;
        expr_free(call);
        if (eval_unwind_pending()) { expr_free(r); expr_free(best); return NULL; }
        double fv;
        if (r && head_is(r, SYM_List) && r->data.function.arg_count == 2
            && fm_expr_to_double_real(r->data.function.args[0], &fv)
            && fm_branch_violation(br, r->data.function.args[1]) == 0.0 && fv < best_f) {
            expr_free(best);
            best = r; best_f = fv;
        } else {
            expr_free(r);
        }
    }
    if (!best)
        fm_warn(fn_name, "nsol", "There are no points that satisfy the constraints.");
    return best;
}

static Expr* findmin_driver(Expr* res, const char* fn_name) {
    g_fm_name = fn_name;
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) {
        fm_warn(fn_name, "argt", "needs at least 2 arguments; got %zu", argc);
        return NULL;
    }
    /* Peel trailing options. */
    size_t pos_end = argc;
    while (pos_end > 0 && fm_is_option_arg(res->data.function.args[pos_end - 1])) pos_end--;
    for (size_t i = pos_end; i < argc; i++) {
        if (!fm_is_option_arg(res->data.function.args[i])) {
            fm_warn(fn_name, "badopt", "unrecognised option in trailing position");
            return NULL;
        }
    }
    /* FindMinimum[f, {x, x0}, {y, y0}, ...]: variable specifications given as
     * separate arguments are read as the list form {{x, x0}, {y, y0}, ...}, as
     * FindRoot already does (issue #216). Only taken when every positional
     * argument after f is a List spec of at least two elements, so a malformed
     * call still reports argt. The list is owned here and handed to var_eval
     * below, which frees it at cleanup. */
    Expr* sep_specs = NULL;
    if (pos_end > 2) {
        bool all_specs = true;
        for (size_t i = 1; i < pos_end && all_specs; i++) {
            const Expr* sp = res->data.function.args[i];
            all_specs = head_is(sp, SYM_List) && sp->data.function.arg_count >= 2;
        }
        if (all_specs) {
            size_t nsp = pos_end - 1;
            Expr** sps = (Expr**)malloc(sizeof(Expr*) * nsp);
            for (size_t i = 0; i < nsp; i++) sps[i] = expr_copy(res->data.function.args[1 + i]);
            sep_specs = expr_new_function(expr_new_symbol(SYM_List), sps, nsp);
            free(sps);
        }
    }
    if (pos_end != 2 && !sep_specs) {
        /* the trailing positional arguments are variable specifications; the
         * first that is not a list is the reference's FindMinimum::ivar */
        for (size_t i = 2; i < pos_end; i++) {
            const Expr* sp = res->data.function.args[i];
            if (head_is(sp, SYM_List) && sp->data.function.arg_count >= 2) continue;
            char* vs = expr_to_string((Expr*)sp);
            fm_warn(fn_name, "ivar", "%s is not a valid variable.", vs ? vs : "?");
            free(vs);
            return NULL;
        }
        fm_warn(fn_name, "argt", "needs exactly 2 positional arguments (got %zu)", pos_end);
        return NULL;
    }
    FmOpts opts;
    memset(&opts, 0, sizeof opts);
    opts.method = FM_METHOD_AUTOMATIC;
    opts.prec_mode = FM_PREC_MACHINE;
    opts.wp_bits = 0;
    opts.max_iter = 500;
    opts.max_iter_set = false;
    opts.acc_goal_digits = -1.0;
    opts.prec_goal_digits = -1.0;
    opts.gradient = NULL;
    opts.step_monitor = NULL;
    opts.eval_monitor = NULL;
    opts.hessian = NULL;
    opts.step_memory = 0;
    opts.step_control = FM_STEP_LINESEARCH;
    for (size_t i = pos_end; i < argc; i++) {
        if (!fm_apply_option(res->data.function.args[i], &opts)) {
            expr_free(sep_specs);
            return NULL;
        }
    }
    double wp_digits = (opts.prec_mode == FM_PREC_MACHINE)
        ? NUMERIC_MACHINE_PRECISION_DIGITS
#ifdef USE_MPFR
        : numeric_bits_to_digits(opts.wp_bits);
#else
        : NUMERIC_MACHINE_PRECISION_DIGITS;
#endif
    if (opts.acc_goal_digits  < 0.0) opts.acc_goal_digits  = wp_digits / 2.0;
    if (opts.prec_goal_digits < 0.0) opts.prec_goal_digits = wp_digits / 2.0;

    /* Detect the {f, cons} form, and {f, c1, c2, ...}, whose trailing elements
     * are implicitly And-ed constraints (the same reading NMinimize gives it). */
    Expr* f_arg = res->data.function.args[0];
    Expr* var_arg = res->data.function.args[1];
    Expr* f_raw = f_arg;
    Expr* cons = NULL;
    Expr* cons_built = NULL;   /* owned And[c1, c2, ...] for the >= 3-element form */
    Expr* var_eval = sep_specs; /* owned evaluated variable spec, when resolved   */
    if (sep_specs) var_arg = sep_specs;
    /* {f}: the objective with no constraints, as in the reference */
    if (head_is(f_arg, SYM_List) && f_arg->data.function.arg_count == 1)
        f_raw = f_arg->data.function.args[0];
    if (f_arg->type == EXPR_FUNCTION
        && f_arg->data.function.head->type == EXPR_SYMBOL
        && f_arg->data.function.head->data.symbol.name == SYM_List
        && f_arg->data.function.arg_count >= 2) {
        size_t m = f_arg->data.function.arg_count;
        f_raw = f_arg->data.function.args[0];
        if (m == 2) {
            cons = f_arg->data.function.args[1];
        } else {
            Expr** cc = (Expr**)malloc(sizeof(Expr*) * (m - 1));
            for (size_t i = 1; i < m; i++) cc[i - 1] = expr_copy(f_arg->data.function.args[i]);
            cons_built = expr_new_function(expr_new_symbol(SYM_And), cc, m - 1);
            free(cc);
            cons = cons_built;
        }
    }

    /* The variable argument is held (HoldAll), but a symbol that names a
     * variable-spec list (vars = {{x, 1}, {y, 2}}; FindMinimum[f, vars]) must
     * be resolved, as Mathematica does. Evaluate a bare symbol once and use
     * the result only if it is a List; an unbound symbol, or one bound to a
     * number (FindMinimum[f, x] with x = 5), stays the single variable. */
    if (var_arg->type == EXPR_SYMBOL) {
        Expr* ev = eval_and_free(expr_copy(var_arg));
        if (ev && ev->type == EXPR_FUNCTION
            && ev->data.function.head->type == EXPR_SYMBOL
            && ev->data.function.head->data.symbol.name == SYM_List) {
            var_eval = ev;
            var_arg = ev;
        } else {
            expr_free(ev);
        }
    } else if (var_arg->type == EXPR_FUNCTION
               && !(var_arg->data.function.head->type == EXPR_SYMBOL
                    && var_arg->data.function.head->data.symbol.name == SYM_List)) {
        /* A held generator spec -- Table[v[i], {i, 1, n}], Array[v, n], ... -- is
         * evaluated once to the concrete list {v[1], ..., v[n]} so the system path
         * can read it. FindMinimum is HoldAll, so (unlike NMinimize) the generator
         * does not arrive pre-expanded. A bare accessor v[k] evaluates to itself
         * (undefined v), so it stays the single variable. */
        Expr* ev = eval_and_free(expr_copy(var_arg));
        if (ev && ev->type == EXPR_FUNCTION
            && ev->data.function.head->type == EXPR_SYMBOL
            && ev->data.function.head->data.symbol.name == SYM_List) {
            var_eval = ev;
            var_arg = ev;
        } else {
            expr_free(ev);
        }
    }

    /* Parse variables. var_arg may be:
     *   {x}  /  {x, x0}  /  {x, x0, x1}  /  {x, xstart, xmin, xmax}      (scalar)
     *   {{x, ...}, {y, ...}, ...}                                        (vector)
     *   {x, y, z}  (each scalar element is a bare symbol, treated as {x_i, 0}) */
    bool is_system = false;
    if (var_arg->type == EXPR_FUNCTION
        && var_arg->data.function.head->type == EXPR_SYMBOL
        && var_arg->data.function.head->data.symbol.name == SYM_List
        && var_arg->data.function.arg_count > 0) {
        size_t na = var_arg->data.function.arg_count;
        bool any_inner = false, all_inner_or_sym = true;
        for (size_t i = 0; i < na; i++) {
            Expr* e = var_arg->data.function.args[i];
            bool is_inner = (e->type == EXPR_FUNCTION
                && e->data.function.head->type == EXPR_SYMBOL
                && e->data.function.head->data.symbol.name == SYM_List);
            bool is_sym = (e->type == EXPR_SYMBOL);
            if (is_inner) any_inner = true;
            if (!is_inner && !is_sym) all_inner_or_sym = false;
        }
        /* {{x,x0},{y,y0}} → system; {x, y, z} (all bare symbols) → system n-D */
        if (any_inner && all_inner_or_sym) is_system = true;
        else if (na >= 2 && var_arg->data.function.args[0]->type == EXPR_SYMBOL) {
            /* Could be either {x, x0} (scalar) or {x, y} (multi-symbol). Check 2nd arg. */
            Expr* a1 = var_arg->data.function.args[1];
            if (a1->type == EXPR_SYMBOL && na > 1) {
                /* {x, y, ...}: all bare, UNBOUND symbols → multi-var
                 * auto-start. A trailing symbol that carries a value is a
                 * starting value, not a variable: in
                 * Table[FindMinimum[f, {x, s}], {s, {2, 7}}] the held spec
                 * reaches us as {x, s} with s bound by the iterator, and must
                 * read as {x, 2}, not as the two variables x and s. */
                bool all_free_sym = true;
                for (size_t i = 0; i < na; i++) {
                    Expr* ai = var_arg->data.function.args[i];
                    if (ai->type != EXPR_SYMBOL
                        || (i > 0 && !fm_symbol_is_free(ai))) {
                        all_free_sym = false; break;
                    }
                }
                if (all_free_sym) is_system = true;
            }
        }
        /* A list every element of which is an indexed accessor v[k] (optionally
         * mixed with inner {v[k], ...} specs or bare symbols), with at least one
         * accessor, is a system of indexed variables -- the FindMinimum analog of
         * NMinimize's Table[v[i], ...]. {v[k], x0} (accessor + a numeric start) is
         * not caught here: x0 is not a variable atom, so it stays a scalar spec. */
        if (!is_system) {
            bool all_atom_or_inner = true, any_accessor = false;
            for (size_t i = 0; i < na; i++) {
                Expr* e = var_arg->data.function.args[i];
                bool is_inner = (e->type == EXPR_FUNCTION
                    && e->data.function.head->type == EXPR_SYMBOL
                    && e->data.function.head->data.symbol.name == SYM_List);
                if (fm_is_var_atom(e) && e->type == EXPR_FUNCTION) any_accessor = true;
                if (!is_inner && !fm_is_var_atom(e)) all_atom_or_inner = false;
            }
            if (all_atom_or_inner && any_accessor) is_system = true;
        }
    }

    Expr** vars = NULL;
    double* x_vec = NULL;
    FmBox* boxes = NULL;
    FmVarBind* binds = NULL;
    FmGenCon* gens = NULL;
    size_t ngens = 0, gcap = 0;
    Expr** g_exprs = NULL;
    Expr*** H_exprs = NULL;
    Expr* result_out = NULL;
    CompiledProgram*  f_prog = NULL;      /* machine-precision compiled objective */
    CompiledProgram** grad_progs = NULL;  /* per-component compiled exact gradient */
    CompiledProgram** con_progs = NULL;   /* ngens x (1 + n): each constraint, then its gradient */
    size_t            prog_mark = fm_progs_mark();
    size_t            mp_mark = fm_mpfr_progs_mark();
    AutoCompiled**    mp_progs = NULL;   /* MPFR programs: objective, gradient */
    AutoCompiled**    mp_hprogs = NULL;  /* MPFR programs: Hessian entries (n*n) */
    size_t n = 0;
    bool two_start = false;       /* scalar {x, x0, x1} form */
    double two_start_x1 = 0.0;
    size_t n_two_start = 0;       /* system specs of the {x, x0, x1} form */
    /* Indexed-variable normalization state (see the block after parsing). */
    bool indexed = false;         /* any variable was an indexed accessor v[k]   */
    Expr** orig_vars = NULL;      /* owned copies of the original var exprs       */
    const char** synth = NULL;    /* synthesized fresh-symbol names to remove     */
    Expr* f_norm = NULL;          /* owned objective rewritten over fresh symbols */
    Expr* cons_norm = NULL;       /* owned constraints rewritten over fresh syms  */
    Expr* grad_norm = NULL;       /* owned Gradient option rewritten over fresh   */
    Expr* hess_norm = NULL;       /* owned "Hessian" sub-option, likewise          */
    Expr* dnf_cons = NULL;        /* owned LogicalExpand of a logical constraint   */
    Expr* f_lift = NULL;          /* owned ::precw lifts (SetPrecision'd) of the  */
    Expr* cons_lift = NULL;       /*   objective, constraints, Gradient, Hessian  */
    Expr* grad_lift = NULL;
    Expr* hess_lift = NULL;
    /* The starting values as given (owned copies, NULL when absent), so a
     * WorkingPrecision run starts from 46/100 itself rather than from the
     * double 0.46000000000000000222 -- an MPFR start carrying a binary
     * artefact in its 18th digit (NIntegrate of x^a at such an `a` was
     * three orders of magnitude slower than at the exact value). */
    Expr** x0_keep = NULL;

    if (is_system) {
        n = var_arg->data.function.arg_count;
        vars = (Expr**)calloc(n, sizeof(Expr*));
        x_vec = (double*)calloc(n, sizeof(double));
        boxes = (FmBox*)calloc(n, sizeof(FmBox));
        x0_keep = (Expr**)calloc(n, sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* sub = var_arg->data.function.args[i];
            Expr *u, *x0e = NULL, *x1e = NULL, *xmin = NULL, *xmax = NULL;
            FmSpecKind k = fm_parse_var_spec(sub, &u, &x0e, &x1e, &xmin, &xmax);
            /* {x, x0, x1}: x0 is the start; x1 a second value, which the
             * reference reads as "search without derivatives" -- counted
             * here, and when every variable has one the derivative-free
             * principal-axis method runs (method selection below). */
            if (k == FM_SPEC_TWO_START) n_two_start++;
            else if (k != FM_SPEC_VAR_ONLY && k != FM_SPEC_SINGLE && k != FM_SPEC_BRACKET) {
                fm_warn(fn_name, "ivar", "variable spec %zu malformed", i);
                expr_free(x0e); expr_free(x1e); expr_free(xmin); expr_free(xmax);
                goto cleanup;
            }
            vars[i] = u;
            if (!x0e || !fm_expr_to_double_real(x0e, &x_vec[i])) x_vec[i] = 0.0;
            else x0_keep[i] = expr_copy(x0e);
            if (k == FM_SPEC_BRACKET) {
                double lo, hi;
                if (fm_expr_to_double_real(xmin, &lo) && fm_expr_to_double_real(xmax, &hi)) {
                    boxes[i].has_lo = true; boxes[i].lo = lo;
                    boxes[i].has_hi = true; boxes[i].hi = hi;
                    fm_box_set_exact(&boxes[i], false, xmin);
                    fm_box_set_exact(&boxes[i], true, xmax);
                }
            }
            expr_free(x0e); expr_free(x1e); expr_free(xmin); expr_free(xmax);
        }
    } else {
        n = 1;
        vars = (Expr**)calloc(1, sizeof(Expr*));
        x_vec = (double*)calloc(1, sizeof(double));
        boxes = (FmBox*)calloc(1, sizeof(FmBox));
        x0_keep = (Expr**)calloc(1, sizeof(Expr*));
        Expr *u, *x0e = NULL, *x1e = NULL, *xmin = NULL, *xmax = NULL;
        FmSpecKind k = fm_parse_var_spec(var_arg, &u, &x0e, &x1e, &xmin, &xmax);
        if (k == FM_SPEC_BAD) {
            fm_warn(fn_name, "ivar", "variable spec must be {x}, {x, x0}, {x, x0, x1}, or {x, xstart, xmin, xmax}");
            expr_free(x0e); expr_free(x1e); expr_free(xmin); expr_free(xmax);
            goto cleanup;
        }
        vars[0] = u;
        if (!x0e || !fm_expr_to_double_real(x0e, &x_vec[0])) x_vec[0] = 0.0;
        else x0_keep[0] = expr_copy(x0e);
        if (k == FM_SPEC_BRACKET) {
            double lo, hi;
            if (fm_expr_to_double_real(xmin, &lo) && fm_expr_to_double_real(xmax, &hi)) {
                boxes[0].has_lo = true; boxes[0].lo = lo;
                boxes[0].has_hi = true; boxes[0].hi = hi;
                fm_box_set_exact(&boxes[0], false, xmin);
                fm_box_set_exact(&boxes[0], true, xmax);
            }
        }
        /* {x, x0, x1}: x0 and x1 are the first two values of x (Mathematica's
         * derivative-free two-start form), NOT bounds. They seed the
         * downhill bracket search, which is then free to leave [x0, x1] --
         * FindMinimum[x Cos[x], {x, 5, 8}] reaches the minimum at 9.529.
         * (Treating them as a box pinned the search inside the interval and
         * handed back an endpoint.) */
        if (k == FM_SPEC_TWO_START) {
            double b;
            if (fm_expr_to_double_real(x1e, &b) && isfinite(b)) {
                two_start = true;
                two_start_x1 = b;
            }
        }
        expr_free(x0e); expr_free(x1e); expr_free(xmin); expr_free(xmax);
    }

    /* Indexed-variable normalization. Everything below is keyed on scalar symbols
     * (fm_bind_snapshot, auto-compilation, and fm_build_result all read
     * vars[i]->data.symbol.name). When the spec named indexed variables -- v[1],
     * v[2], ... or Table[v[i], ...] -- vars[] holds accessor function nodes;
     * rewrite each to a fresh scalar symbol so the whole solver applies unchanged,
     * and keep the originals to build the result rules over. Mirrors nm_driver.c. */
    for (size_t i = 0; i < n; i++)
        if (vars[i]->type != EXPR_SYMBOL) { indexed = true; break; }
    if (indexed) {
        orig_vars = (Expr**)calloc(n ? n : 1, sizeof(Expr*));
        synth     = (const char**)calloc(n ? n : 1, sizeof(char*));
        const char** ihead = (const char**)malloc(sizeof(char*) * (n ? n : 1));
        size_t nih = 0;
        Expr** eff = (Expr**)calloc(n ? n : 1, sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            orig_vars[i] = expr_copy(vars[i]);
            if (vars[i]->type == EXPR_SYMBOL) {
                eff[i] = expr_copy(vars[i]);
            } else {
                eff[i] = nm_fresh_symbol();
                synth[i] = eff[i]->data.symbol.name;
                const char* hn = vars[i]->data.function.head->data.symbol.name;
                bool seen = false;
                for (size_t j = 0; j < nih; j++) if (ihead[j] == hn) { seen = true; break; }
                if (!seen) ihead[nih++] = hn;
            }
        }
        /* Rewrite objective / constraints / user gradient onto the fresh symbols,
         * with the accessor heads localized so a held Table/Sum inside the objective
         * expands without capturing a global value of v. */
        NmHeadSave* hs = (NmHeadSave*)calloc(nih ? nih : 1, sizeof(NmHeadSave));
        nm_heads_localize(hs, ihead, nih);
        { Expr* fe = eval_and_free(expr_copy(f_raw));
          f_norm = nm_subst(fe, vars, eff, n); expr_free(fe); }
        if (cons) { Expr* ce = eval_and_free(expr_copy(cons));
          cons_norm = nm_subst(ce, vars, eff, n); expr_free(ce); }
        if (opts.gradient) { Expr* ge = eval_and_free(expr_copy(opts.gradient));
          grad_norm = nm_subst(ge, vars, eff, n); expr_free(ge); }
        if (opts.hessian) { Expr* he = eval_and_free(expr_copy(opts.hessian));
          hess_norm = nm_subst(he, vars, eff, n); expr_free(he); }
        nm_heads_restore(hs, nih);
        free(hs); free(ihead);
        /* Swap the fresh scalar symbols in for the solver. vars[i] were borrowed
         * from var_arg/var_eval; after the swap they are owned (freed at cleanup,
         * where the synthesized symtab entries are also dropped). */
        for (size_t i = 0; i < n; i++) vars[i] = eff[i];
        free(eff);
        f_raw = f_norm;
        if (cons) cons = cons_norm;
        if (opts.gradient) opts.gradient = grad_norm;
        if (opts.hessian) opts.hessian = hess_norm;
    }

    /* FindMinimum#5: a variable named twice ({{x, 1}, {x, 2}}) has no single
     * value to report -- the solver handed back x -> a, x -> b. */
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (expr_eq(vars[i], vars[j])) {
                char* vs = expr_to_string(orig_vars ? orig_vars[i] : vars[i]);
                fm_warn(fn_name, "dupv", "Duplicate variable %s found in the variable "
                        "specification.", vs ? vs : "?");
                free(vs);
                goto cleanup;
            }

    /* Now bind variables. */
    binds = (FmVarBind*)calloc(n, sizeof(FmVarBind));
    for (size_t i = 0; i < n; i++) fm_bind_snapshot(&binds[i], vars[i]->data.symbol.name);

#ifdef USE_MPFR
    /* ::precw.  At a WorkingPrecision every machine number the objective
     * reaches -- written in it, or through a symbol's value (c = 0.1;
     * FindMinimum[(x - c)^2 + .., WorkingPrecision -> 30]) -- made the
     * search run at machine precision while the answer was tagged 30
     * digits (wrong from the 9th).  As the reference: say so once, and
     * compute with those numbers extended to the working precision.  The
     * constraints, Gradient and "Hessian" are lifted the same way. */
    if (opts.prec_mode == FM_PREC_MPFR) {
        char dt[40];
        snprintf(dt, sizeof dt, "%.15g.", opts.wp_digits);
        bool warned = false;
        /* indexed variables: the message names v[1], not the solver's symbols */
        Expr* shown = indexed ? nm_subst(f_raw, vars, orig_vars, n) : NULL;   /* f_norm: evaluated */
        Expr* l = fm_precw_lift(fn_name, f_raw, opts.wp_digits, dt, &warned, shown);
        expr_free(shown);
        if (l) { f_lift = l; f_raw = l; }
        if (cons && (l = fm_precw_lift(fn_name, cons, opts.wp_digits, dt, &warned, NULL)))
            { cons_lift = l; cons = l; }
        if (opts.gradient && (l = fm_precw_lift(fn_name, opts.gradient, opts.wp_digits, dt, &warned, NULL)))
            { grad_lift = l; opts.gradient = l; }
        if (opts.hessian && (l = fm_precw_lift(fn_name, opts.hessian, opts.wp_digits, dt, &warned, NULL)))
            { hess_lift = l; opts.hessian = l; }
    }
#endif

    /* FindMinimum#7: an objective that is not a real number at the starting
     * point (an undefined f[x]) is FindMinimum::nrnum, as in the reference --
     * the bracket search reported "bracket-finding failed".  Machine runs
     * only; the MPFR path evaluates its own way. */
    bool f0_deferred = opts.prec_mode == FM_PREC_MACHINE && !cons && n > 0 &&
        (opts.method == FM_METHOD_LM ||
         (opts.method == FM_METHOD_AUTOMATIC && n >= 2 && !opts.gradient));
    Expr* f0_ovf = NULL;   /* the objective's value at the start, past the machine range */
    if (opts.prec_mode == FM_PREC_MACHINE && !cons && n > 0 && !f0_deferred &&
        !fm_start_value_ok(fn_name, f_raw, binds, x_vec, n, &opts, vars, orig_vars, &f0_ovf)) {
        if (f0_ovf) result_out = fm_overflow_start_result(fn_name, f0_ovf, vars, orig_vars, x_vec, n);
        goto cleanup;
    }

    /* A constraint with a connective other than And: its disjunctive normal
     * form, one branch solved at a time (fm_solve_dnf).  The variables are
     * unbound here, so LogicalExpand sees the symbols. */
    if (cons && fm_has_logical(cons)) {
        for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
        Expr* dnf = eval_and_free(expr_new_function(expr_new_symbol(SYM_LogicalExpand),
                                                    (Expr*[]){ expr_copy(cons) }, 1));
        if (dnf && dnf->type == EXPR_SYMBOL && dnf->data.symbol.name == SYM_False) {
            expr_free(dnf);
            fm_warn(fn_name, "nsol", "There are no points that satisfy the constraints.");
            goto cleanup;
        }
        if (head_is(dnf, SYM_Or) && dnf->data.function.arg_count <= FM_MAX_DNF_BRANCHES) {
            /* specs over the solver's variables (fresh symbols when indexed;
             * the rules are mapped back below), the start as given */
            Expr** sp = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
            for (size_t i = 0; i < n; i++) {
                Expr* x0 = (x0_keep && x0_keep[i]) ? expr_copy(x0_keep[i]) : expr_new_real(x_vec[i]);
                if (boxes[i].has_lo && boxes[i].has_hi)
                    sp[i] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(vars[i]), x0,
                            expr_new_real(boxes[i].lo), expr_new_real(boxes[i].hi) }, 4);
                else
                    sp[i] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(vars[i]), x0 }, 2);
            }
            Expr* specs = expr_new_function(expr_new_symbol(SYM_List), sp, n);
            free(sp);
            for (size_t i = 0; i < n; i++) fm_bind_restore(&binds[i]);
            free(binds); binds = NULL;
            Expr* r = fm_solve_dnf(res, pos_end, fn_name, f_raw, dnf, specs);
            expr_free(specs);
            expr_free(dnf);
            if (r && indexed) {
                Expr* rules = r->data.function.args[1];
                for (size_t i = 0; i < rules->data.function.arg_count && i < n; i++) {
                    Expr* rl = rules->data.function.args[i];
                    if (!head_is(rl, SYM_Rule)) continue;
                    for (size_t j = 0; j < n; j++)
                        if (expr_eq(rl->data.function.args[0], vars[j])) {
                            Expr* nr = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
                                expr_copy(orig_vars[j]), expr_copy(rl->data.function.args[1]) }, 2);
                            expr_free(rules->data.function.args[i]);
                            rules->data.function.args[i] = nr;
                            break;
                        }
                }
            }
            result_out = r;
            goto cleanup;
        }
        if (head_is(dnf, SYM_Or)) {
            expr_free(dnf);
            fm_warn(fn_name, "nimpl", "a disjunctive constraint with more than %d branches "
                    "is not supported", FM_MAX_DNF_BRANCHES);
            goto cleanup;
        }
        /* a single conjunction (or True) after all */
        if (dnf && dnf->type == EXPR_SYMBOL && dnf->data.symbol.name == SYM_True) {
            expr_free(dnf); dnf = NULL;
        }
        expr_free(dnf_cons);
        dnf_cons = dnf;
        cons = dnf;
    }

    /* Constraints. FindMinimum passes no disjunction sink: its smooth gradient
     * penalty method cannot use the non-smooth min penalty an Or requires
     * (disjunctions are split into branches above). */
    if (cons) {
        if (!fm_collect_constraints(cons, vars, n, boxes, &gens, &ngens, &gcap,
                                    NULL, NULL, NULL))
            goto cleanup;
        /* Contradictory bounds (x >= 1 && x <= 0): no point satisfies the
         * constraints.  Say so and stay unevaluated -- the solver used to hand
         * back a point violating them (audit FindMinimum#3). */
        for (size_t i = 0; i < n; i++)
            if (boxes[i].has_lo && boxes[i].has_hi && boxes[i].lo > boxes[i].hi) {
                fm_warn(fn_name, "nsol", "There are no points that satisfy the constraints.");
                goto cleanup;
            }
        /* Best-effort symbolic gradient of each constraint expression. The
         * penalty solver needs ∇(f + μ·Σ penalty) — using a stale ∇f alone
         * gives the inner BFGS/CG an inconsistent value/gradient pair and
         * the penalty term loses all influence on the descent direction. */
        for (size_t k = 0; k < ngens; k++) {
            gens[k].grad_exprs = fm_compute_gradient(gens[k].expr, vars, n);
            /* NULL is fine — fm_eval_aug_gradient will FD that constraint. */
        }
    }

    /* Method selection.  One variable: Brent, unless there are constraints.
     * Brent knows a box only as the bracket it closes in on and cannot take a
     * general constraint at all, so a constrained one-variable problem goes to
     * the n-variable constrained machinery (projected quasi-Newton for a box,
     * SQP / augmented Lagrangian for the rest) like any other: Brent had
     * returned x -> 3. for FindMinimum[{(x - 3)^2, x <= 1}, {x, 5}], started
     * outside its one-sided box, and refused 2 x <= 2 outright.  The
     * {x, x0, xmin, xmax} form keeps Brent: its two bounds are a bracket. */
    /* Method -> "LevenbergMarquardt": a sum of squares sum_i c_i e_i^2 is
     * minimised as the residual vector {Sqrt[c_i] e_i} by FindFit's LM core
     * (find_fit_lm_residuals), refined at a WorkingPrecision by its Gauss-Newton
     * steps (this objective's MPFR quasi-Newton stopped at 1e-12 with lstol).
     * Not a sum of squares, or general constraints: ::lmnsq / ::lmcons and
     * QuasiNewton. */
    /* Method -> Automatic on an unconstrained sum of squares of two or more
     * variables is Levenberg-Marquardt too, as in the reference (its
     * Automatic and "LevenbergMarquardt" runs of such an objective take the
     * same evaluations).  The quasi-Newton model of a sum of squares whose
     * residuals live on very different scales is hopelessly conditioned (a
     * 1e8-scaled exponential fit: Hessian condition ~1e18), and the reference's
     * own QuasiNewton stops there with lstol, as ours now does. Not taken for
     * the two-start (principal-axis) form, a user Gradient, one variable
     * (Brent), or a WorkingPrecision (the MPFR quasi-Newton).  LM's point
     * then seeds the ordinary machine path below (lm_seeded): the gradient
     * polish takes it from LM's ~1e-12 to the last bit, as the reference's
     * answers are (Rosenbrock's {1., 1.}, not 0.99999999999584). */
    bool auto_lm = opts.method == FM_METHOD_AUTOMATIC && ngens == 0 && n >= 2
                && n_two_start != n && !opts.gradient
                && opts.prec_mode == FM_PREC_MACHINE;
    bool lm_seeded = false;
    if (opts.method == FM_METHOD_LM || auto_lm) {
        Expr* resid = ngens > 0 ? NULL : fm_sum_of_squares(f_raw, vars, n);
        /* Cost gate for Automatic: a long residual vector goes to LM only as
         * one template over data columns (find_fit_lm_residuals'
         * anti-unification: 1e5 residuals fit in ~0.1 s); one that is not --
         * every residual a different expression -- would be differentiated
         * and compiled term by term, and keeps the quasi-Newton. */
        bool long_sum = resid && resid->data.function.arg_count > FM_AUTO_LM_MAX_RESIDUALS;
        if (!resid && auto_lm) {
            /* not a sum of squares: the ordinary Automatic choice below */
        } else if (!resid) {
            if (ngens > 0)
                fm_warn(fn_name, "lmcons", "Method -> \"LevenbergMarquardt\" does not take general "
                        "constraints; Method -> \"QuasiNewton\" is used instead.");
            else
                fm_warn(fn_name, "lmnsq", "The objective is not a sum of squares; "
                        "Method -> \"QuasiNewton\" is used instead of \"LevenbergMarquardt\".");
            opts.method = FM_METHOD_QUASINEWTON;
        } else {
            bool any_box = false;
            for (size_t i = 0; i < n; i++) any_box |= boxes[i].has_lo || boxes[i].has_hi;
            long lm_bits = 0;
#ifdef USE_MPFR
            if (opts.prec_mode == FM_PREC_MPFR) lm_bits = opts.wp_bits;
#endif
            Expr* lm_res = NULL;
            double* x_start = (double*)malloc(sizeof(double) * (n ? n : 1));
            for (size_t i = 0; i < n; i++) x_start[i] = x_vec[i];
            int st = find_fit_lm_residuals(resid, vars, n, x_vec, any_box ? boxes : NULL,
                                           opts.max_iter, opts.acc_goal_digits, opts.prec_goal_digits,
                                           opts.eval_monitor, opts.step_monitor, lm_bits,
                                           indexed ? orig_vars : vars, &lm_res, auto_lm && long_sum);
            for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
            /* Residuals that are not real numbers at the start -- complex
             * data (Total[(a Exp[b xs] - (ys + 0.1 I))^2]) or a free symbol --
             * are ::nrlnum, as in the reference; the call stays unevaluated
             * (it came back unevaluated with no message). */
            bool nrl = st == -1 && fm_residuals_not_real(fn_name, resid, binds, x_start, n,
                                                          vars, orig_vars);
            expr_free(resid);
            if (nrl) {
                if (lm_res) expr_free(lm_res);
                free(x_start);
                goto cleanup;
            }
            if (!auto_lm) { free(x_start); x_start = NULL; }
            if (auto_lm && st == -2) {
                /* a long sum that is not one template: the quasi-Newton below */
                free(x_start);
            } else if (auto_lm && long_sum && st >= 0 && lm_res) {
                /* a long templated sum: LM's answer, as the explicit method's
                 * (the gradient polish would evaluate the whole interpreted
                 * sum again, seconds on 1e5 terms, for its last ~1e-12) */
                free(x_start);
                if (st == 1) fm_warn_maxit(&opts);
                result_out = lm_res;
                goto cleanup;
            } else if (auto_lm) {
                /* Automatic: LM's point seeds the machine path; a failed LM
                 * (residuals not real at the start) falls back to it from the
                 * original start, where the ordinary messages arise. */
                if (lm_res) expr_free(lm_res);
                bool finite = st >= 0;
                for (size_t i = 0; finite && i < n; i++) finite = isfinite(x_vec[i]);
                if (finite) {
                    lm_seeded = true;
                    if (st == 1) fm_warn_maxit(&opts);
                } else if (x_start) {
                    for (size_t i = 0; i < n; i++) x_vec[i] = x_start[i];
                }
                free(x_start);
            } else if (st < 0 || !lm_res) {
                if (lm_res) expr_free(lm_res);
                fm_warn(fn_name, "nrnum", "The residuals are not real numbers at the starting point.");
                goto cleanup;
            }
            else {
                if (st == 1) fm_warn_maxit(&opts);
                result_out = lm_res;
                goto cleanup;
            }
        }
    }
    if (f0_deferred && !fm_start_value_ok(fn_name, f_raw, binds, x_vec, n, &opts, vars, orig_vars, &f0_ovf)) {
        if (f0_ovf) result_out = fm_overflow_start_result(fn_name, f0_ovf, vars, orig_vars, x_vec, n);
        goto cleanup;
    }
    FmMethod method = opts.method;
    /* "StepMemory" -> m: the limited-memory quasi-Newton with m pairs (the
     * reference's QuasiNewton is limited-memory; ours is full-memory BFGS
     * unless a memory is asked for).  Machine precision; at a
     * WorkingPrecision the full-memory MPFR quasi-Newton runs. */
    if (method == FM_METHOD_QUASINEWTON && opts.step_memory > 0 && opts.prec_mode == FM_PREC_MACHINE)
        method = FM_METHOD_LBFGSB;
    /* "StepControl": Newton -> "TrustRegion" runs the exact-Hessian trust
     * region (More-Sorensen) solver; a quasi-Newton trust region or no step
     * control at all is not implemented, which is said, and the line search
     * runs. */
    bool newton_tr = false;
    if (opts.step_control == FM_STEP_TRUSTREGION && method == FM_METHOD_NEWTON
        && ngens == 0 && opts.prec_mode == FM_PREC_MACHINE)
        newton_tr = true;
    else if (opts.step_control != FM_STEP_LINESEARCH)
        fm_warn(fn_name, "stepc", "StepControl -> %s is not implemented for this method; "
                "StepControl -> \"LineSearch\" is used.",
                opts.step_control == FM_STEP_NONE ? "None" : "\"TrustRegion\"");
    if (method == FM_METHOD_AUTOMATIC) {
        method = (n == 1 && !cons) ? FM_METHOD_BRENT : FM_METHOD_QUASINEWTON;
        /* {{x, x0, x1}, {y, y0, y1}, ...}: derivative-free, by the
         * principal-axis method (Powell), as the reference does.  It takes a
         * box but no general constraint, at machine or working precision. */
        if (n > 1 && n_two_start == n && ngens == 0)
            method = FM_METHOD_POWELL;
    }
    /* The unconstrained methods (a box is fine for the derivative-free two;
     * the trust-region family takes none, and says so below) cannot take a
     * general constraint: FindMinimum::ucmtd, unevaluated, as the reference
     * -- not ::nimpl naming the internal name of the method. */
    if (ngens > 0 && (method == FM_METHOD_POWELL || method == FM_METHOD_NELDERMEAD
                      || method == FM_METHOD_NEWTONCG || method == FM_METHOD_DOGLEG
                      || method == FM_METHOD_TRUSTNCG || method == FM_METHOD_TRUSTEXACT
                      || method == FM_METHOD_TRUSTKRYLOV)) {
        const char* mn = method == FM_METHOD_POWELL ? "PrincipalAxis"
                       : method == FM_METHOD_NELDERMEAD ? "NelderMead"
                       : method == FM_METHOD_NEWTONCG ? "NewtonCG"
                       : method == FM_METHOD_DOGLEG   ? "Dogleg"
                       : method == FM_METHOD_TRUSTNCG ? "TrustNCG"
                       : method == FM_METHOD_TRUSTEXACT ? "TrustExact" : "TrustKrylov";
        fm_warn(fn_name, "ucmtd", "Method -> %s can only be used for unconstrained problems.", mn);
        goto cleanup;
    }

    /* Compute symbolic gradient/Hessian when needed. */
    bool needs_grad = (method == FM_METHOD_QUASINEWTON
                    || method == FM_METHOD_GRADIENT
                    || method == FM_METHOD_CONJGRAD
                    || method == FM_METHOD_NEWTON
                    || method == FM_METHOD_LBFGSB
                    || method == FM_METHOD_TNC
                    || method == FM_METHOD_SLSQP
                    || method == FM_METHOD_NEWTONCG
                    || method == FM_METHOD_DOGLEG
                    || method == FM_METHOD_TRUSTNCG
                    || method == FM_METHOD_TRUSTEXACT
                    || method == FM_METHOD_TRUSTKRYLOV
#ifdef USE_MPFR
                    /* derivative-free at a WorkingPrecision too, but its final
                     * polish resolves the minimiser on the gradient
                     * (fm_run_powell_mpfr): the symbolic one when it exists */
                    || (method == FM_METHOD_POWELL && opts.prec_mode == FM_PREC_MPFR)
#endif
                    );
    bool needs_hess = (method == FM_METHOD_NEWTON
                    || method == FM_METHOD_DOGLEG
                    || method == FM_METHOD_TRUSTEXACT);
    if (needs_grad) {
        if (opts.gradient
            && opts.gradient->type == EXPR_FUNCTION
            && opts.gradient->data.function.head->type == EXPR_SYMBOL
            && opts.gradient->data.function.head->data.symbol.name == SYM_List
            && opts.gradient->data.function.arg_count == n) {
            g_exprs = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t i = 0; i < n; i++) g_exprs[i] = expr_copy(opts.gradient->data.function.args[i]);
        } else {
            g_exprs = fm_compute_gradient(f_raw, vars, n);
            if (!g_exprs) {
                /* OK — will fall back to finite differences inside the solver. */
            }
        }
    }
    if (needs_hess && opts.hessian) {
        /* Method -> {"Newton", "Hessian" -> h}: the user's n x n matrix, held
         * and evaluated per point like Gradient. */
        Expr* h = opts.hessian;
        bool shape = head_is(h, SYM_List) && h->data.function.arg_count == n;
        for (size_t i = 0; shape && i < n; i++)
            shape = head_is(h->data.function.args[i], SYM_List)
                 && h->data.function.args[i]->data.function.arg_count == n;
        if (!shape) {
            fm_warn(fn_name, "hess", "The Hessian method option must be an %zu x %zu matrix "
                    "in the variables.", n, n);
            goto cleanup;
        }
        H_exprs = (Expr***)malloc(sizeof(Expr**) * n);
        for (size_t i = 0; i < n; i++) {
            H_exprs[i] = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < n; j++)
                H_exprs[i][j] = expr_copy(h->data.function.args[i]->data.function.args[j]);
        }
    } else if (needs_hess) {
        H_exprs = fm_compute_hessian(f_raw, vars, n);
        /* OK if NULL — Newton will fall back to BFGS-style steepest. */
    }

    /* Machine-precision auto-compilation of the objective. The local solvers
     * evaluate f at every trial point (line search, bracketing, function
     * values); lowering it to bytecode once over the variables and running the
     * register machine per point is far cheaper than the interpreter
     * (expr_copy + n OwnValue installs + evaluate + numericalize). Registered in
     * the g_fm_obj_* slots that fm_eval_scalar consults; deregistered and freed
     * at cleanup. Compiled *after* fm_bind_snapshot (which cleared the vars'
     * OwnValues) so they lower as the argument symbols, not folded constants.
     * The symbolic gradient is left exact — only the value path is compiled — so
     * FindMinimum's precision is unchanged. MPFR keeps the exact interpreter
     * path (its solvers never call fm_eval_scalar). A body Compile can't lower
     * stays NULL and the interpreter is used, and every per-point call falls
     * back on a non-finite compiled result, so this is a pure speedup.
     *
     * The exact symbolic gradient `g_exprs` is compiled the same way (each
     * component is a function of all the variables). This is what actually
     * accelerates the QuasiNewton/CG/Newton loop, whose cost is dominated by the
     * per-iteration gradient — the same ∂f/∂x_i, lowered, so the gradient stays
     * exact (no finite differences) and FindMinimum's precision is unchanged.
     * A component Compile can't lower stays NULL and falls back per-component.
     *
     * Skipped when an "EvaluationMonitor" is set: the monitor fires inside
     * fm_eval_with_bindings (per interpreter evaluation of f), which the compiled
     * path bypasses, so compiling would silently stop the monitor from firing.
     * Monitoring is a debugging aid, not a performance path, so falling back to
     * the interpreter there is the right trade. */
    if (opts.prec_mode == FM_PREC_MACHINE && n > 0 && !opts.eval_monitor && !opts.no_compile) {
        const char** cnames = (const char**)malloc(sizeof(char*) * n);
        CompileType* ctypes = (CompileType*)malloc(sizeof(CompileType) * n);
        for (size_t i = 0; i < n; i++) { cnames[i] = vars[i]->data.symbol.name; ctypes[i] = CT_REAL; }
        f_prog = compile_expr_ex(f_raw, cnames, ctypes, n, COMPILE_FOLD_GLOBALS);
        if (f_prog && compiled_result_type(f_prog) != CT_REAL) { compiled_free(f_prog); f_prog = NULL; }
        if (g_exprs) {
            grad_progs = (CompiledProgram**)calloc(n, sizeof(CompiledProgram*));
            for (size_t i = 0; i < n; i++) {
                CompiledProgram* p = compile_expr_ex(g_exprs[i], cnames, ctypes, n,
                                                     COMPILE_FOLD_GLOBALS);
                if (p && compiled_result_type(p) != CT_REAL) { compiled_free(p); p = NULL; }
                grad_progs[i] = p;
            }
        }
        /* The penalty / augmented-Lagrangian path evaluates every general
         * constraint and its gradient at every point; serve them compiled too
         * (fm_progs_register). A numeric gradient component needs no program. */
        if (ngens > 0) {
            con_progs = (CompiledProgram**)calloc(ngens * (1 + n), sizeof(CompiledProgram*));
            for (size_t k = 0; con_progs && k < ngens; k++) {
                for (size_t i = 0; i <= n; i++) {
                    Expr* e = (i == 0) ? gens[k].expr
                                       : (gens[k].grad_exprs ? gens[k].grad_exprs[i - 1] : NULL);
                    if (!e || e->type == EXPR_INTEGER || e->type == EXPR_REAL) continue;
                    CompiledProgram* p = compile_expr_ex(e, cnames, ctypes, n, COMPILE_FOLD_GLOBALS);
                    if (p && compiled_result_type(p) != CT_REAL) { compiled_free(p); p = NULL; }
                    con_progs[k * (1 + n) + i] = p;
                    fm_progs_register(e, p, n);
                }
            }
        }
        free(cnames); free(ctypes);
    }
#ifdef USE_MPFR
    /* WorkingPrecision: the same idea at the working precision. The MPFR
     * solvers evaluate the objective and every gradient component through
     * fm_eval_with_bindings at each point; serve them from MPFR programs
     * (fm_mpfr_progs_register). A body the arbitrary-precision compiler cannot
     * lower stays on the interpreter, and so does a point whose compiled value
     * is not finite. */
    if (opts.prec_mode == FM_PREC_MPFR && n > 0 && !opts.eval_monitor && opts.wp_bits > 0
        && !opts.no_compile) {
        mp_progs = (AutoCompiled**)calloc(n + 1, sizeof(AutoCompiled*));
        for (size_t i = 0; mp_progs && i <= n; i++) {
            Expr* e = (i == 0) ? f_raw : (g_exprs ? g_exprs[i - 1] : NULL);
            if (!e || e->type == EXPR_INTEGER || e->type == EXPR_REAL) continue;
            mp_progs[i] = autocompile_new_prec(e, (const Expr* const*)vars, n, opts.wp_bits);
            if (mp_progs[i]) fm_mpfr_progs_register(e, mp_progs[i], n);
        }
        /* Newton's Hessian, every iteration: its upper triangle (the
         * evaluator reads no more) */
        if (H_exprs && method == FM_METHOD_NEWTON)
            mp_hprogs = (AutoCompiled**)calloc(n * n, sizeof(AutoCompiled*));
        for (size_t i = 0; mp_hprogs && i < n; i++)
            for (size_t j = i; j < n; j++) {
                Expr* e = H_exprs[i][j];
                if (!e || e->type == EXPR_INTEGER || e->type == EXPR_REAL) continue;
                mp_hprogs[i * n + j] = autocompile_new_prec(e, (const Expr* const*)vars, n,
                                                            opts.wp_bits);
                if (mp_hprogs[i * n + j]) fm_mpfr_progs_register(e, mp_hprogs[i * n + j], n);
            }
    }
#endif
    g_fm_obj_expr = f_raw; g_fm_obj_prog = f_prog; g_fm_obj_nargs = n;
    g_fm_grad_exprs = g_exprs; g_fm_grad_progs = grad_progs; g_fm_grad_n = n;

    /* Dispatch. */
    double fx_min = 0.0;
    bool ok = true;
    bool has_general_cons = (ngens > 0);
#ifdef USE_MPFR
    bool mpfr_result = false;
    mpfr_t* x_vec_mpfr = NULL;
    mpfr_t fx_min_mpfr;
    bool use_mpfr = (opts.prec_mode == FM_PREC_MPFR);
    /* Penalty path is not lifted to MPFR yet — fall back to machine
     * precision in that case rather than silently dropping the constraint. */
    /* Linear general constraints at WorkingPrecision: solve at machine
     * precision (which finds the active set), then refine on that active set
     * in MPFR (fm_linear_refine_mpfr, after the dispatch below).  The machine
     * phase runs with machine numerics and machine goals -- the MPFR goals
     * (30 digits by default) would keep a machine solver iterating to its
     * MaxIterations. */
    /* Nonlinear general constraints take the same two phases, the MPFR phase
     * being Newton on the KKT system of the machine active set
     * (fm_kkt_refine_mpfr); it is also the fallback when the exact linear
     * elimination does not survive its checks. */
    bool lin_refine = false, wp_refine = false;
    FmOpts mpfr_opts = opts;
    if (use_mpfr && has_general_cons) {
        lin_refine = fm_gens_all_linear(gens, ngens, vars, n);
        wp_refine = true;
        use_mpfr = false;
        opts.prec_mode = FM_PREC_MACHINE;
        if (opts.acc_goal_digits  > 8.0) opts.acc_goal_digits  = 8.0;
        if (opts.prec_goal_digits > 8.0) opts.prec_goal_digits = 8.0;
    }
#endif
    /* An objective free of every variable is its own minimum at the start:
     * FindMinimum[5, {x, 1}] is {5., {x -> 1.}}.  The line search otherwise
     * reads the flat objective as a descent direction without end and walked
     * x to ~3*10^19 (audit FindMinimum#1).  Machine precision, no general
     * constraint (a constraint can still exclude the start). */
    if (!has_general_cons
#ifdef USE_MPFR
        && !use_mpfr
#endif
        ) {
        bool constant = true;
        for (size_t i = 0; i < n && constant; i++)
            if (nm_expr_contains_symbol(f_raw, vars[i]->data.symbol.name)) constant = false;
        double cv;
        if (constant) {
            Expr* fv = eval_and_free(expr_copy(f_raw));
            bool num = fv && fm_expr_to_double_real(fv, &cv) && isfinite(cv);
            if (fv) expr_free(fv);
            if (num) {
                for (size_t i = 0; i < n; i++) {
                    if (boxes[i].has_lo && x_vec[i] < boxes[i].lo) x_vec[i] = boxes[i].lo;
                    if (boxes[i].has_hi && x_vec[i] > boxes[i].hi) x_vec[i] = boxes[i].hi;
                }
                fx_min = cv;
                goto run_done;
            }
        }
    }
#ifdef USE_MPFR
    if (use_mpfr) {
        mpfr_init2(fx_min_mpfr, opts.wp_bits);
        x_vec_mpfr = fm_mpfr_array(n, opts.wp_bits);
        for (size_t i = 0; i < n; i++) {
            mpfr_set_d(x_vec_mpfr[i], x_vec[i], MPFR_RNDN);
            /* the given start at the working precision, while x_vec still
             * holds it unchanged (not projected into a box, not moved) */
            mpfr_t re, im;
            mpfr_inits2(opts.wp_bits, re, im, (mpfr_ptr)0);
            if (x0_keep && x0_keep[i] && get_approx_mpfr(x0_keep[i], re, im, NULL)
                && mpfr_zero_p(im) && mpfr_get_d(re, MPFR_RNDN) == x_vec[i])
                mpfr_set(x_vec_mpfr[i], re, MPFR_RNDN);
            mpfr_clears(re, im, (mpfr_ptr)0);
        }
        /* one variable: the principal-axis method is a single line search,
         * Brent's (as fm_run_powell delegates at machine precision) */
        if (method == FM_METHOD_BRENT || (method == FM_METHOD_POWELL && n == 1)) {
            if (n != 1) {
                fm_warn(fn_name, "badmeth", "Method \"Brent\" requires a single variable");
                ok = false; goto run_done;
            }
            mpfr_t a_m, b_m, c_m, fa_m, fb_m, fc_m;
            mpfr_init2(a_m, opts.wp_bits); mpfr_init2(b_m, opts.wp_bits);
            mpfr_init2(c_m, opts.wp_bits);
            mpfr_init2(fa_m, opts.wp_bits); mpfr_init2(fb_m, opts.wp_bits);
            mpfr_init2(fc_m, opts.wp_bits);
            bool bracketed = false;
            if (boxes[0].has_lo && boxes[0].has_hi) {
                fm_box_bound_mpfr(&boxes[0], false, a_m);
                fm_box_bound_mpfr(&boxes[0], true, c_m);
                mpfr_add(b_m, a_m, c_m, MPFR_RNDN); mpfr_div_ui(b_m, b_m, 2, MPFR_RNDN);
                /* If user gave a start inside, use it. */
                if (x_vec[0] > boxes[0].lo && x_vec[0] < boxes[0].hi)
                    mpfr_set(b_m, x_vec_mpfr[0], MPFR_RNDN);
                bracketed = true;
            } else {
                bracketed = fm_bracket_mpfr(f_raw, binds, &opts, x_vec_mpfr[0],
                                            two_start, two_start_x1,
                                            &boxes[0], a_m, b_m, c_m, fa_m, fb_m, fc_m);
                if (!bracketed) fm_warn(fn_name, "nlnum", "MPFR bracket-finding failed");
            }
            if (bracketed) {
                mpfr_t xm_m, fmin_m;
                mpfr_init2(xm_m, opts.wp_bits); mpfr_init2(fmin_m, opts.wp_bits);
                ok = fm_brent_min_mpfr(f_raw, binds, &opts, a_m, b_m, c_m,
                                       &boxes[0], xm_m, fmin_m);
                if (ok) {
                    mpfr_set(x_vec_mpfr[0], xm_m, MPFR_RNDN);
                    mpfr_set(fx_min_mpfr, fmin_m, MPFR_RNDN);
                    /* Brent stops within its tolerance of a minimum on a
                     * bound, short of the bound itself (x = 0.9999999998 for
                     * a bound at 1): take the bound when it is that close and
                     * no worse -- the machine path's edge snap. */
                    fm_brent_snap_bound_mpfr(f_raw, binds, &opts, &boxes[0],
                                             x_vec_mpfr[0], fx_min_mpfr);
                    /* Brent compares values of f, so it locates x only to
                     * half the working digits; polish on the derivative. */
                    (void)fm_polish_min_mpfr(f_raw, binds, g_exprs, NULL, 1, &opts, boxes,
                                             x_vec_mpfr, fx_min_mpfr);
                }
                mpfr_clears(xm_m, fmin_m, (mpfr_ptr)0);
            } else {
                ok = false;
            }
            mpfr_clears(a_m, b_m, c_m, fa_m, fb_m, fc_m, (mpfr_ptr)0);
        } else {
            /* n-D path: QuasiNewton, Newton, ConjugateGradient and the
             * principal-axis method run at the working precision; the other
             * methods fall back to the quasi-Newton one, saying so. */
            if (method == FM_METHOD_GRADIENT
                || method == FM_METHOD_LBFGSB
                || method == FM_METHOD_NELDERMEAD || method == FM_METHOD_TNC
                || method == FM_METHOD_SLSQP || method == FM_METHOD_COBYLA
                || method == FM_METHOD_COBYQA || method == FM_METHOD_NEWTONCG
                || method == FM_METHOD_DOGLEG || method == FM_METHOD_TRUSTNCG
                || method == FM_METHOD_TRUSTEXACT || method == FM_METHOD_TRUSTKRYLOV) {
                const char* mname = method == FM_METHOD_GRADIENT ? "Gradient"
                                  : method == FM_METHOD_LBFGSB ? "LBFGSB"
                                  : method == FM_METHOD_NELDERMEAD ? "NelderMead"
                                  : method == FM_METHOD_TNC ? "TNC"
                                  : method == FM_METHOD_SLSQP ? "SLSQP"
                                  : method == FM_METHOD_COBYLA ? "COBYLA"
                                  : method == FM_METHOD_COBYQA ? "COBYQA"
                                  : method == FM_METHOD_NEWTONCG ? "NewtonCG"
                                  : method == FM_METHOD_DOGLEG ? "Dogleg"
                                  : method == FM_METHOD_TRUSTNCG ? "TrustNCG"
                                  : method == FM_METHOD_TRUSTEXACT ? "TrustExact"
                                  : "TrustKrylov";
                fm_warn(fn_name, "nimpl",
                        "Method \"%s\" at WorkingPrecision > MachinePrecision is not yet "
                        "supported; falling back to QuasiNewton", mname);
            }
            /* a minimax objective: the machine epigraph solve, then Newton
             * on its active set at the working precision */
            bool mm_ok = false;
            if (!has_general_cons && (method == FM_METHOD_QUASINEWTON)
                && opts.method == FM_METHOD_AUTOMATIC) {
                FmMinimax mmx;
                for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
                Expr* fev = eval_and_free(expr_copy(f_raw));   /* held objective */
                if (fev && fm_minimax_detect(fev, vars, n, &mmx)) {
                    FmOpts mo = opts;
                    mo.prec_mode = FM_PREC_MACHINE;
                    if (mo.acc_goal_digits  > 8.0) mo.acc_goal_digits  = 8.0;
                    if (mo.prec_goal_digits > 8.0) mo.prec_goal_digits = 8.0;
                    double fv;
                    double* xs = (double*)malloc(sizeof(double) * n);
                    if (xs) {
                        for (size_t i = 0; i < n; i++) xs[i] = x_vec[i];
                        if (fm_minimax_solve(&mmx, fev, vars, n, binds, boxes, &mo, xs, &fv))
                            mm_ok = fm_minimax_refine_mpfr(&mmx, fev, vars, n, boxes, &opts,
                                                           xs, x_vec_mpfr, fx_min_mpfr);
                        free(xs);
                    }
                    fm_minimax_free(&mmx);
                }
                expr_free(fev);
            }
            if (mm_ok)
                ok = true;
            else if (method == FM_METHOD_NEWTON)
                ok = fm_run_newton_mpfr(f_raw, n, binds, g_exprs, H_exprs,
                                        x_vec_mpfr, boxes, &opts, fx_min_mpfr);
            else if (method == FM_METHOD_CONJGRAD)
                ok = fm_run_cg_mpfr(f_raw, n, binds, g_exprs,
                                    x_vec_mpfr, boxes, &opts, fx_min_mpfr);
            else if (method == FM_METHOD_POWELL)
                ok = fm_run_powell_mpfr(f_raw, n, binds, g_exprs,
                                        x_vec_mpfr, boxes, &opts, fx_min_mpfr);
            else
                ok = fm_run_bfgs_mpfr(f_raw, vars, n, binds, g_exprs,
                                      x_vec_mpfr, boxes, &opts, fx_min_mpfr);
        }
        mpfr_result = ok;
    } else {
#endif
    if (method == FM_METHOD_BRENT) {
        if (n != 1) {
            fm_warn(fn_name, "badmeth", "Method \"Brent\" requires a single variable");
            goto cleanup;
        }
        if (has_general_cons) {
            fm_warn(fn_name, "nimpl", "general constraints with Brent are not supported");
            goto cleanup;
        }
        double a, b, c;
        if (boxes[0].has_lo && boxes[0].has_hi) {
            /* Use the supplied bounds; choose interior start. */
            a = boxes[0].lo; c = boxes[0].hi; b = (a + c) * 0.5;
            /* If user gave a starting point inside, use it. */
            if (x_vec[0] > a && x_vec[0] < c) b = x_vec[0];
        } else {
            bool br = two_start
                ? fm_bracket2(f_raw, binds, &opts, x_vec[0], two_start_x1, &boxes[0], &a, &b, &c)
                : fm_bracket(f_raw, binds, &opts, x_vec[0], &boxes[0], &a, &b, &c);
            if (!br) {
                fm_warn(fn_name, "nlnum", "bracket-finding failed");
                ok = false; goto run_done;
            }
        }
        double xm, fm;
        ok = fm_brent_min(f_raw, binds, &opts, a, b, c, &boxes[0], &xm, &fm);
        /* Brent's final tolerance step can leave the bracket by ~tol; when the
         * minimum sits at the edge of the objective's real domain (Sqrt[x] at
         * 0) that step lands outside it (x = -1e-24, a complex objective).
         * The bracket ends evaluated, so clamp onto them. */
        if (ok && (xm < a || xm > c)) {
            double xc = xm < a ? a : c, fc;
            if (fm_eval_scalar(f_raw, binds, &xc, 1, &opts, &fc)) { xm = xc; fm = fc; }
        }
        /* A minimum on a bound: Brent closes in to within its tolerance of
         * the bound and stops short of it (x = 0.99999998630 for the bound
         * 1).  Take the bound when it is that close and no worse, as the
         * WorkingPrecision path does (fm_brent_snap_bound_mpfr). */
        for (int side = 0; ok && side < 2; side++) {
            bool upper = side == 1;
            if (upper ? !boxes[0].has_hi : !boxes[0].has_lo) continue;
            double bnd = upper ? boxes[0].hi : boxes[0].lo, fb;
            double tolb = 4.0 * pow(10.0, -opts.prec_goal_digits) * (1.0 + fabs(bnd));
            if (xm == bnd || fabs(xm - bnd) > tolb) continue;
            if (fm_eval_scalar(f_raw, binds, &bnd, 1, &opts, &fb) && fb <= fm) {
                xm = bnd; fm = fb;
                break;
            }
        }
        if (ok) { x_vec[0] = xm; fx_min = fm; }
    } else if (method == FM_METHOD_QUASINEWTON && lm_seeded) {
        /* Automatic on a sum of squares: Levenberg-Marquardt has already run
         * (above); its point gets the gradient polish below. */
        ok = fm_eval_scalar(f_raw, binds, x_vec, n, &opts, &fx_min);
        if (!ok) fm_warn(fn_name, "nrnum", "The function value is not a real number at the "
                         "Levenberg-Marquardt solution.");
    } else if (method == FM_METHOD_QUASINEWTON) {
        bool done_sqp = false;
        if (has_general_cons && opts.method == FM_METHOD_AUTOMATIC
            && fm_gens_all_linear(gens, ngens, vars, n)) {
            /* Automatic with LINEAR general constraints: SQP.  The linearised
             * constraints of the QP are then the constraints themselves, so
             * every iterate stays on them and one quasi-Newton solve replaces
             * the augmented-Lagrangian outer loop (nine BFGS solves of an
             * ever-stiffer penalty).  The 64-cell optimal-design compliance
             * (box bounds and one sum constraint, a LinearSolve black box) took
             * ~56000 evaluations that way; SQP needs ~1/20 of them.  A run
             * that fails or ends infeasible is discarded silently and the
             * penalty path runs from the original start, as before. */
            double* x0s = (double*)malloc(sizeof(double) * (n ? n : 1));
            if (x0s) {
                for (size_t i = 0; i < n; i++) x0s[i] = x_vec[i];
                bool saved_quiet = g_fm_quiet;
                g_fm_quiet = true;
                double fsq = 0.0, pen_sq = INFINITY;
                bool sok = fm_run_slsqp(f_raw, vars, n, binds, g_exprs, x_vec,
                                        gens, ngens, 0.0, boxes, &opts, &fsq);
                g_fm_quiet = saved_quiet;
                if (sok && isfinite(fsq)
                    && fm_eval_penalty(gens, ngens, binds, x_vec, n, &opts, &pen_sq)
                    && pen_sq <= 1e-12) {
                    fx_min = fsq; ok = true; done_sqp = true;
                    if (g_fm_slsqp_hit_maxit) fm_warn_maxit(&opts);
                } else {
                    for (size_t i = 0; i < n; i++) x_vec[i] = x0s[i];
                }
                free(x0s);
            }
        }
        /* Automatic on a minimax objective Max[p_1, ..., p_m]: the smooth
         * epigraph form by SQP (fm_minimax_solve); BFGS, whose model assumes
         * a gradient, stalls at the kink where the pieces tie. */
        if (!done_sqp && !has_general_cons && opts.method == FM_METHOD_AUTOMATIC) {
            FmMinimax mmx;
            for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
            /* FindMinimum holds its objective: Max[Abs[Table[...]]] becomes
             * Max[p_1, ...] only once evaluated (variables unbound) */
            Expr* fev = eval_and_free(expr_copy(f_raw));
            if (fev && fm_minimax_detect(fev, vars, n, &mmx)) {
                double fv;
                if (fm_minimax_solve(&mmx, fev, vars, n, binds, boxes, &opts, x_vec, &fv)) {
                    fx_min = fv; ok = true; done_sqp = true;
                }
                fm_minimax_free(&mmx);
            }
            expr_free(fev);
        }
        if (done_sqp) {
            /* solved by SQP above */
        } else if (has_general_cons) {
            ok = fm_run_penalty(f_raw, vars, n, binds, FM_METHOD_QUASINEWTON,
                                g_exprs, NULL, x_vec, gens, ngens, boxes, &opts, &fx_min);
        } else {
            ok = fm_run_bfgs(f_raw, vars, n, binds, g_exprs, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
        }
    } else if (method == FM_METHOD_CONJGRAD) {
        if (has_general_cons) {
            ok = fm_run_penalty(f_raw, vars, n, binds, FM_METHOD_CONJGRAD,
                                g_exprs, NULL, x_vec, gens, ngens, boxes, &opts, &fx_min);
        } else {
            ok = fm_run_cg(f_raw, vars, n, binds, g_exprs, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
        }
    } else if (method == FM_METHOD_NEWTON && newton_tr) {
        ok = fm_run_trust_region(f_raw, vars, n, binds, g_exprs, H_exprs,
                                 x_vec, boxes, &opts, &fx_min, fm_tr_moresorensen, true);
    } else if (method == FM_METHOD_NEWTON) {
        if (has_general_cons) {
            ok = fm_run_penalty(f_raw, vars, n, binds, FM_METHOD_NEWTON,
                                g_exprs, H_exprs, x_vec, gens, ngens, boxes, &opts, &fx_min);
        } else {
            ok = fm_run_newton(f_raw, vars, n, binds, g_exprs, H_exprs, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
        }
    } else if (method == FM_METHOD_LBFGSB) {
        if (has_general_cons) {
            ok = fm_run_penalty(f_raw, vars, n, binds, FM_METHOD_LBFGSB,
                                g_exprs, NULL, x_vec, gens, ngens, boxes, &opts, &fx_min);
        } else {
            ok = fm_run_lbfgsb(f_raw, vars, n, binds, g_exprs, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
        }
    } else if (method == FM_METHOD_GRADIENT) {
        if (has_general_cons) {
            ok = fm_run_penalty(f_raw, vars, n, binds, FM_METHOD_GRADIENT,
                                g_exprs, NULL, x_vec, gens, ngens, boxes, &opts, &fx_min);
        } else {
            ok = fm_run_gradient(f_raw, vars, n, binds, g_exprs, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
        }
    } else if (method == FM_METHOD_POWELL) {
        /* Derivative-free; matches scipy's Powell, which supports box bounds
         * but no general nonlinear constraints (::ucmtd above). */
        ok = fm_run_powell(f_raw, vars, n, binds, NULL, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
    } else if (method == FM_METHOD_NELDERMEAD) {
        /* Derivative-free downhill simplex; like scipy's Nelder-Mead it supports
         * box bounds but no general nonlinear constraints (::ucmtd above). */
        ok = fm_run_neldermead(f_raw, vars, n, binds, NULL, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
    } else if (method == FM_METHOD_TNC) {
        /* Hessian-free truncated Newton. Gradient-based like LBFGSB, so general
         * (non-box) constraints route through the augmented-Lagrangian wrapper
         * (consistent with the other gradient methods); box-only problems -- the
         * scipy-comparable case -- take the direct path. */
        if (has_general_cons) {
            ok = fm_run_penalty(f_raw, vars, n, binds, FM_METHOD_TNC,
                                g_exprs, NULL, x_vec, gens, ngens, boxes, &opts, &fx_min);
        } else {
            ok = fm_run_tnc(f_raw, vars, n, binds, g_exprs, x_vec, NULL, 0, 0.0, boxes, &opts, &fx_min);
        }
    } else if (method == FM_METHOD_SLSQP) {
        /* Sequential least-squares QP.  Unlike the other gradient methods,
         * SLSQP consumes general (non-box) constraints DIRECTLY through its QP
         * subproblem rather than the augmented-Lagrangian penalty wrapper, so it
         * takes a single path for both the constrained and unconstrained cases
         * (fm_run_slsqp handles ngens == 0 as an ordinary empty active set). */
        ok = fm_run_slsqp(f_raw, vars, n, binds, g_exprs, x_vec,
                          gens, ngens, 0.0, boxes, &opts, &fx_min);
    } else if (method == FM_METHOD_COBYLA) {
        /* Derivative-free constrained (Powell's linear-approximation trust
         * region).  Like SLSQP it consumes general constraints DIRECTLY (unlike
         * Powell/NelderMead, which reject them), so a single path serves both the
         * constrained and unconstrained cases. */
        ok = fm_run_cobyla(f_raw, vars, n, binds, NULL, x_vec,
                           gens, ngens, 0.0, boxes, &opts, &fx_min);
    } else if (method == FM_METHOD_COBYQA) {
        /* Derivative-free constrained with quadratic models; direct gens path
         * (native equality + inequality + bounds), like COBYLA/SLSQP. */
        ok = fm_run_cobyqa(f_raw, vars, n, binds, NULL, x_vec,
                           gens, ngens, 0.0, boxes, &opts, &fx_min);
    } else if (method == FM_METHOD_NEWTONCG || method == FM_METHOD_DOGLEG
            || method == FM_METHOD_TRUSTNCG || method == FM_METHOD_TRUSTEXACT
            || method == FM_METHOD_TRUSTKRYLOV) {
        /* Trust-region / truncated-Newton family. Unconstrained in scipy, so
         * reject general (non-box) constraints like Powell/NelderMead; the
         * runners then take a single ngens == 0 path. dogleg/trust-exact form
         * the dense Hessian (H_exprs), the others are Hessian-free. */
        const char* mn = method == FM_METHOD_NEWTONCG ? "NewtonCG"
                       : method == FM_METHOD_DOGLEG   ? "Dogleg"
                       : method == FM_METHOD_TRUSTNCG ? "TrustNCG"
                       : method == FM_METHOD_TRUSTEXACT ? "TrustExact"
                       : "TrustKrylov";
        /* scipy's trust-region methods cannot handle box bounds either — warn
         * and solve unconstrained rather than silently dropping them. */
        bool any_box = false;
        for (size_t bi = 0; bi < n; bi++)
            if (boxes[bi].has_lo || boxes[bi].has_hi) { any_box = true; break; }
        if (any_box)
            fm_warn(fn_name, "nimpl",
                    "bounds are not supported with Method \"%s\"; solving unconstrained", mn);
        if (method == FM_METHOD_NEWTONCG) {
            ok = fm_run_newton_cg(f_raw, vars, n, binds, g_exprs, x_vec,
                                  NULL, 0, 0.0, boxes, &opts, &fx_min);
        } else if (method == FM_METHOD_DOGLEG) {
            ok = fm_run_trust_region(f_raw, vars, n, binds, g_exprs, H_exprs,
                                     x_vec, boxes, &opts, &fx_min, fm_tr_dogleg, true);
        } else if (method == FM_METHOD_TRUSTNCG) {
            ok = fm_run_trust_region(f_raw, vars, n, binds, g_exprs, NULL,
                                     x_vec, boxes, &opts, &fx_min, fm_tr_steihaug, false);
        } else if (method == FM_METHOD_TRUSTEXACT) {
            ok = fm_run_trust_region(f_raw, vars, n, binds, g_exprs, H_exprs,
                                     x_vec, boxes, &opts, &fx_min, fm_tr_moresorensen, true);
        } else {
            ok = fm_run_trust_region(f_raw, vars, n, binds, g_exprs, NULL,
                                     x_vec, boxes, &opts, &fx_min, fm_tr_gltr, false);
        }
    } else {
        fm_warn(fn_name, "nimpl", "method not implemented");
        ok = false;
    }
    /* Final gradient polish of a smooth unconstrained / box-interior minimum
     * (fm_polish_min) for the methods the reference's FindMinimum offers:
     * their stopping tests compare values of f, which resolve the minimiser
     * only to ~sqrt(eps).  Never worsens f or |grad f|. */
    if (ok && !has_general_cons
        && (method == FM_METHOD_QUASINEWTON || method == FM_METHOD_NEWTON
            || method == FM_METHOD_CONJGRAD || method == FM_METHOD_BRENT))
        (void)fm_polish_min(f_raw, binds, g_exprs, n, &opts, boxes, x_vec, &fx_min);
#ifdef USE_MPFR
    }
    if (wp_refine) {
        opts = mpfr_opts;
        if (ok) {
            use_mpfr = true;           /* fx_min_mpfr is now live (cleared below) */
            mpfr_init2(fx_min_mpfr, opts.wp_bits);
            x_vec_mpfr = fm_mpfr_array(n, opts.wp_bits);
            bool saved_quiet = g_fm_quiet;
            g_fm_quiet = true;
            /* KKT Newton first: it converges in a few steps where the
             * eliminated problem's quasi-Newton, started from H = I, crawls
             * (a 36-cell design: 85 s for 19 digits -> 9 s for all 60).  The
             * exact elimination remains for what KKT cannot certify -- a
             * vertex solution (every coordinate on a bound) leaves the
             * multipliers to sign conditions alone. */
            mpfr_result = fm_kkt_refine_mpfr(f_raw, n, binds, g_exprs, gens, ngens,
                                             boxes, &opts, x_vec, x_vec_mpfr,
                                             fx_min_mpfr);
            if (!mpfr_result && lin_refine)
                mpfr_result = fm_linear_refine_mpfr(f_raw, vars, n, binds, gens, ngens,
                                                    boxes, &opts, x_vec, x_vec_mpfr,
                                                    fx_min_mpfr);
            g_fm_quiet = saved_quiet;
            if (!mpfr_result)
                fm_warn(fn_name, "nimpl",
                        "the constrained solution could not be refined at "
                        "WorkingPrecision > MachinePrecision; returning the "
                        "machine-precision solution");
        }
    }
#endif
run_done:
    /* Clear temp bindings first so the variable symbol stays free during
     * Rule construction (otherwise `Rule[x, v]` would re-evaluate x to its
     * pre-call value once we restore). */
    if (binds) {
        for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
    }
    if (ok) {
#ifdef USE_MPFR
        if (mpfr_result) {
            result_out = fm_build_result_mpfr(fx_min_mpfr, indexed ? orig_vars : vars,
                                              (mpfr_t const*)x_vec_mpfr, n);
        } else {
            result_out = fm_build_result(fx_min, indexed ? orig_vars : vars, x_vec, n);
        }
#else
        result_out = fm_build_result(fx_min, indexed ? orig_vars : vars, x_vec, n);
#endif
    }
#ifdef USE_MPFR
    if (x_vec_mpfr) fm_mpfr_array_free(x_vec_mpfr, n);
    if (use_mpfr)   mpfr_clear(fx_min_mpfr);
#endif

cleanup:
    if (x0_keep) {
        for (size_t i = 0; i < n; i++) expr_free(x0_keep[i]);
        free(x0_keep);
    }
    g_fm_obj_expr = NULL;      /* deregister objective + gradient before freeing */
    g_fm_obj_prog = NULL;
    g_fm_obj_nargs = 0;
    g_fm_grad_exprs = NULL;
    g_fm_grad_progs = NULL;
    g_fm_grad_n = 0;
    fm_progs_release(prog_mark);   /* ... and the constraint programs */
    fm_mpfr_progs_release(mp_mark);
    if (mp_progs) {
        for (size_t i = 0; i <= n; i++) if (mp_progs[i]) autocompiled_free(mp_progs[i]);
        free(mp_progs);
    }
    if (mp_hprogs) {
        for (size_t i = 0; i < n * n; i++) if (mp_hprogs[i]) autocompiled_free(mp_hprogs[i]);
        free(mp_hprogs);
    }
    if (con_progs) {
        for (size_t k = 0; k < ngens * (1 + n); k++) if (con_progs[k]) compiled_free(con_progs[k]);
        free(con_progs);
    }
    if (f_prog) compiled_free(f_prog);
    if (grad_progs) {
        for (size_t i = 0; i < n; i++) if (grad_progs[i]) compiled_free(grad_progs[i]);
        free(grad_progs);
    }
    if (binds) {
        for (size_t i = 0; i < n; i++) fm_bind_restore(&binds[i]);
        free(binds);
    }
    if (g_exprs) { for (size_t i = 0; i < n; i++) expr_free(g_exprs[i]); free(g_exprs); }
    if (H_exprs) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) expr_free(H_exprs[i][j]);
            free(H_exprs[i]);
        }
        free(H_exprs);
    }
    if (gens) {
        for (size_t k = 0; k < ngens; k++) {
            expr_free(gens[k].expr);
            if (gens[k].grad_exprs) {
                for (size_t i = 0; i < n; i++) expr_free(gens[k].grad_exprs[i]);
                free(gens[k].grad_exprs);
            }
        }
        free(gens);
    }
    /* Indexed path: vars[i] are the owned fresh symbols; free them and drop the
     * synthesized symtab entries the bindings/compile created, then free the
     * rewritten objective/constraints/gradient and the original-var copies. */
    if (indexed) {
        for (size_t i = 0; i < n; i++) if (vars && vars[i]) expr_free(vars[i]);
        if (synth) for (size_t i = 0; i < n; i++) if (synth[i]) symtab_remove_symbol(synth[i]);
    }
    free(synth);
    expr_free(f_lift); expr_free(cons_lift); expr_free(grad_lift); expr_free(hess_lift);
    if (orig_vars) { for (size_t i = 0; i < n; i++) expr_free(orig_vars[i]); free(orig_vars); }
    expr_free(f_norm);
    expr_free(cons_norm);
    expr_free(grad_norm);
    expr_free(hess_norm);
    expr_free(dnf_cons);
    free(vars);
    free(x_vec);
    fm_boxes_release(boxes, n);
    free(boxes);
    expr_free(cons_built);
    expr_free(var_eval);   /* vars[] borrowed from it; freed last */
    return result_out;
}

/* {fmin, {x -> v, ...}} keeps its variables symbolic even when they carry a
 * global value (x = 5; FindMinimum[(x - 1)^2, {x, 0}]).  The temporary bindings
 * are restored before the driver returns, so the finished result is stamped as
 * evaluated here, last, and the evaluator does not rewrite x -> 5. */
static Expr* fm_stamp_result(Expr* out) {
    if (out && head_is(out, SYM_List) && out->data.function.arg_count == 2
        && head_is(out->data.function.args[1], SYM_List))
        eval_mark_fixed_point(out);
    return out;
}

Expr* builtin_findminimum(Expr* res) {
    return fm_stamp_result(findmin_driver(res, "FindMinimum"));
}

/* The FindMinimum driver run under another builtin's name, so every message it
 * emits (cvmit, nrnum, ...) carries that head: FindFit hands its general
 * objectives (other norms, constraints, explicit methods) to FindMinimum this
 * way.  `res` is a FindMinimum[...]-shaped call, borrowed. */
Expr* findmin_driver_named(Expr* res, const char* fn_name) {
    return fm_stamp_result(findmin_driver(res, fn_name));
}

/* FindMaximum minimises -f, so a user-supplied Gradient -> g (the gradient of
 * f) must become Gradient -> -g for the synthetic FindMinimum (FindMaximum#1:
 * passing g verbatim pointed every step uphill on -f).  A List gradient is
 * negated element-wise so it stays a List; Automatic (or a method name) is
 * copied unchanged.  Returns a fresh option; every other argument is copied. */
static Expr* fm_negate_gradient_option(const Expr* opt) {
    if (!opt || opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2
        || opt->data.function.head->type != EXPR_SYMBOL
        || (opt->data.function.head->data.symbol.name != SYM_Rule
            && opt->data.function.head->data.symbol.name != SYM_RuleDelayed))
        return expr_copy((Expr*)opt);
    const Expr* lhs = opt->data.function.args[0];
    const Expr* rhs = opt->data.function.args[1];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_Gradient
        || rhs->type == EXPR_SYMBOL || rhs->type == EXPR_STRING)
        return expr_copy((Expr*)opt);
    Expr* neg_rhs;
    if (rhs->type == EXPR_FUNCTION && rhs->data.function.head->type == EXPR_SYMBOL
        && rhs->data.function.head->data.symbol.name == SYM_List) {
        size_t m = rhs->data.function.arg_count;
        Expr** el = (Expr**)malloc(sizeof(Expr*) * (m ? m : 1));
        for (size_t j = 0; j < m; j++) {
            Expr* t[2] = { expr_new_integer(-1), expr_copy(rhs->data.function.args[j]) };
            el[j] = expr_new_function(expr_new_symbol(SYM_Times), t, 2);
        }
        neg_rhs = expr_new_function(expr_new_symbol(SYM_List), el, m);
        free(el);
    } else {
        Expr* t[2] = { expr_new_integer(-1), expr_copy((Expr*)rhs) };
        neg_rhs = expr_new_function(expr_new_symbol(SYM_Times), t, 2);
    }
    Expr* r[2] = { expr_copy((Expr*)lhs), neg_rhs };
    return expr_new_function(expr_copy(opt->data.function.head), r, 2);
}

/* FindMaximum: build FindMinimum[-f, vars, opts...] internally. */
Expr* builtin_findmaximum(Expr* res) {
    return findmax_driver_named(res, "FindMaximum");
}

/* FindMaximum run under another builtin's name (FindArgMax, FindMaxValue), so
 * its messages carry that head.  `res` is a FindMaximum[...]-shaped call,
 * borrowed. */
Expr* findmax_driver_named(Expr* res, const char* fn_name) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) {
        fm_warn(fn_name, "argt", "needs at least 2 arguments; got %zu", argc);
        return NULL;
    }
    /* Negate the objective (or the f inside {f, cons}). */
    Expr* f_orig = res->data.function.args[0];
    Expr* neg_f;
    Expr* new_first;
    if (f_orig->type == EXPR_FUNCTION
        && f_orig->data.function.head->type == EXPR_SYMBOL
        && f_orig->data.function.head->data.symbol.name == SYM_List
        && f_orig->data.function.arg_count >= 1) {
        /* {f}, {f, cons} or {f, c1, c2, ...}: wrap the inner f only and carry the
         * constraint elements across unchanged (negating the whole list would
         * thread Times[-1, ...] over the constraints). */
        size_t m = f_orig->data.function.arg_count;
        Expr** list_args = (Expr**)malloc(sizeof(Expr*) * m);
        Expr* neg_args[2] = { expr_new_integer(-1),
                              expr_copy(f_orig->data.function.args[0]) };
        neg_f = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
        list_args[0] = neg_f;
        for (size_t i = 1; i < m; i++)
            list_args[i] = expr_copy(f_orig->data.function.args[i]);
        new_first = expr_new_function(expr_new_symbol(SYM_List), list_args, m);
        free(list_args);
    } else {
        Expr* neg_args[2] = { expr_new_integer(-1), expr_copy(f_orig) };
        neg_f = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
        new_first = neg_f;
    }
    /* Construct synthetic FindMinimum[new_first, vars, opts...]. */
    Expr** new_args = (Expr**)malloc(sizeof(Expr*) * argc);
    new_args[0] = new_first;
    for (size_t i = 1; i < argc; i++)
        new_args[i] = (i >= 2) ? fm_negate_gradient_option(res->data.function.args[i])
                               : expr_copy(res->data.function.args[i]);
    Expr* synthetic = expr_new_function(expr_new_symbol(SYM_FindMinimum), new_args, argc);
    free(new_args);
    /* Drive findmin directly so the diagnostic tag is FindMaximum. */
    Expr* min_result = findmin_driver(synthetic, fn_name);
    expr_free(synthetic);
    if (!min_result) return NULL;
    /* min_result is {fmin, {rules}}; negate fmin while preserving its
     * numeric type so a WorkingPrecision -> N run keeps the N-digit MPFR
     * head instead of collapsing back to machine precision. */
    if (min_result->type == EXPR_FUNCTION
        && min_result->data.function.arg_count == 2) {
        Expr* fmin_e = min_result->data.function.args[0];
#ifdef USE_MPFR
        if (fmin_e && fmin_e->type == EXPR_MPFR) {
            long bits = mpfr_get_prec(fmin_e->data.mpfr);
            mpfr_t neg; mpfr_init2(neg, bits);
            mpfr_neg(neg, fmin_e->data.mpfr, MPFR_RNDN);
            expr_free(fmin_e);
            min_result->data.function.args[0] = expr_new_mpfr_copy(neg);
            mpfr_clear(neg);
        } else
#endif
        {
            double fmin;
            if (fm_expr_to_double_real(fmin_e, &fmin)) {
                expr_free(fmin_e);
                min_result->data.function.args[0] = expr_new_real(-fmin);
            }
        }
    }
    return fm_stamp_result(min_result);
}
