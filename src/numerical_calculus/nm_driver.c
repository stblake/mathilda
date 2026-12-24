/* nm_driver.c — NMinimize / NMaximize driver + builtins.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "common.h"   /* equation_lists_call */
#include "findmin_internal.h"


/* ------------------------------------------------------------------ *
 *  Driver                                                             *
 * ------------------------------------------------------------------ */

/* A connective the constraint collector does not read directly. */
static bool nm_has_logical_connective(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Xor || h == SYM_Nand || h == SYM_Nor || h == SYM_Implies
            || h == SYM_Equivalent || h == SYM_Not)
            return true;
        if (h != SYM_And && h != SYM_Or && h != SYM_List) return false;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nm_has_logical_connective(e->data.function.args[i])) return true;
    return false;
}

Expr* nm_minimize_driver(Expr* res, const char* fn_name) {
    g_fm_name = fn_name;
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) {
        fm_warn(fn_name, "argt", "needs at least 2 arguments; got %zu", argc);
        return NULL;
    }
    /* Peel trailing options (same recogniser FindMinimum uses). */
    size_t pos_end = argc;
    while (pos_end > 0 && fm_is_option_arg(res->data.function.args[pos_end - 1])) pos_end--;
    for (size_t i = pos_end; i < argc; i++) {
        if (!fm_is_option_arg(res->data.function.args[i])) {
            fm_warn(fn_name, "badopt", "unrecognised option in trailing position");
            return NULL;
        }
    }
    if (pos_end != 2) {
        fm_warn(fn_name, "argt", "needs exactly 2 positional arguments (got %zu)", pos_end);
        return NULL;
    }

    FmOpts opts;
    memset(&opts, 0, sizeof opts);
    opts.method = FM_METHOD_AUTOMATIC;
    opts.prec_mode = FM_PREC_MACHINE;
    opts.wp_bits = 0;
    opts.max_iter = 100;                       /* NMinimize default */
    opts.max_iter_set = false;
    opts.acc_goal_digits = -1.0;
    opts.prec_goal_digits = -1.0;
    opts.gradient = NULL;
    opts.step_monitor = NULL;
    opts.eval_monitor = NULL;
    opts.hessian = NULL;
    opts.step_memory = 0;
    opts.step_control = FM_STEP_LINESEARCH;

    NmConfig nc;
    nc.method = NM_AUTO;
    nc.search_points = 0;
    nc.F = -1.0;
    nc.CR = -1.0;
    nc.reflect_ratio = -1.0;
    nc.expand_ratio = -1.0;
    nc.contract_ratio = -1.0;
    nc.shrink_ratio = -1.0;
    nc.tolerance = -1.0;
    nc.post_process = -1;
    nc.init_points = NULL;
    nc.penalty_fn = NULL;
    nc.perturb_scale = -1.0;
    nc.boltzmann_fn = NULL;
    nc.level_iterations = 0;
    nc.shgo_sampling = 0;
    nc.shgo_iters = 0;
    nc.da_visit = NM_DA_VISIT;
    nc.da_accept = NM_DA_ACCEPT;
    nc.da_init_temp = NM_DA_INIT_TEMP;
    nc.da_restart_ratio = NM_DA_RESTART_RATIO;
    nc.da_local_search = -1;
    nc.direct_locally_biased = -1;
    nc.direct_eps = -1.0;
    nc.direct_max_fun = 0;
    nc.direct_max_iter = 0;
    nc.direct_vol_tol = -1.0;
    nc.direct_len_tol = -1.0;
    nc.direct_fmin = -HUGE_VAL;
    nc.direct_fmin_rtol = -1.0;
    nc.bh_temp = NM_BH_TEMP;
    nc.bh_step = NM_BH_STEP;
    nc.bh_interval = NM_BH_INTERVAL;
    nc.bh_target_accept = NM_BH_TARGET_ACCEPT;
    nc.bh_step_factor = NM_BH_STEP_FACTOR;
    nc.bh_niter_success = 0;
    nc.seed = NM_DEFAULT_SEED;

    for (size_t i = pos_end; i < argc; i++) {
        if (!nm_apply_option(res->data.function.args[i], &opts, &nc, fn_name))
            return NULL;
    }
    double wp_digits = (opts.prec_mode == FM_PREC_MACHINE)
        ? NUMERIC_MACHINE_PRECISION_DIGITS
#ifdef USE_MPFR
        : numeric_bits_to_digits(opts.wp_bits);
#else
        : NUMERIC_MACHINE_PRECISION_DIGITS;
#endif
    /* The global search and its local polish always run in doubles (they
     * produce a double xbest); only the final refinement runs at the working
     * precision.  Run them with the MACHINE spec and machine goals -- with the
     * MPFR spec every trial point was evaluated in MPFR through the
     * interpreter, uncompiled, and rounded to a double anyway: NMinimize of a
     * 2-variable objective at WorkingPrecision -> 60 took 1.27 s, 0.02 s at
     * machine precision, for the same global answer. */
    bool want_mpfr_refine = (opts.prec_mode != FM_PREC_MACHINE);
    double acc_goal_user = opts.acc_goal_digits, prec_goal_user = opts.prec_goal_digits;
    if (opts.acc_goal_digits  < 0.0) opts.acc_goal_digits  = wp_digits / 2.0;
    if (opts.prec_goal_digits < 0.0) opts.prec_goal_digits = wp_digits / 2.0;
    double acc_goal_wp = opts.acc_goal_digits, prec_goal_wp = opts.prec_goal_digits;
    (void)acc_goal_wp; (void)prec_goal_wp;   /* used only by the MPFR refinement */
    if (want_mpfr_refine) {
        opts.prec_mode = FM_PREC_MACHINE;
        double mach = NUMERIC_MACHINE_PRECISION_DIGITS / 2.0;
        opts.acc_goal_digits  = (acc_goal_user  < 0.0 || acc_goal_user  > mach) ? mach : acc_goal_user;
        opts.prec_goal_digits = (prec_goal_user < 0.0 || prec_goal_user > mach) ? mach : prec_goal_user;
    }

    /* Parse the variables first — they do not depend on the objective — so a
     * problem passed as a bare symbol (prob = {f, cons}; NMinimize[prob, vars])
     * can be resolved below with those variables protected. */
    Expr* var_arg = res->data.function.args[1];

    /* Parse the variable specification. NMinimize is not HoldAll, so a generator
     * such as Table[x[i], {i, 1, 10}] or Array[x, 10] has already expanded to the
     * variable list before we run, and a symbol bound to a list has already
     * resolved. The eval_and_free calls below are therefore idempotent
     * normalizers (they no-op on an already-evaluated {...}/Element, and still
     * cover a spec reaching the driver unevaluated). A {...} list or Element[...]
     * is used directly. A bare symbol is ambiguous: it may be a single
     * optimization variable (NMinimize[f, x], x unbound) or a symbol that still
     * resolves to a variable list — evaluate it, and if it yields a List/Element
     * use that, otherwise keep the symbol itself as the single variable. */
    NmVarSet vs;
    Expr* var_list_eval = NULL;
    {
        Expr* var_spec = var_arg;
        if (var_arg->type == EXPR_SYMBOL) {
            Expr* ev = eval_and_free(expr_copy(var_arg));
            if (ev && (nm_is_head(ev, SYM_List) || nm_is_head(ev, SYM_Element))) {
                var_list_eval = ev;
                var_spec = ev;
            } else {
                expr_free(ev);          /* unbound / scalar: use the symbol */
            }
        } else if (!nm_is_head(var_arg, SYM_List) && !nm_is_head(var_arg, SYM_Element)) {
            var_list_eval = eval_and_free(expr_copy(var_arg));
            var_spec = var_list_eval;
        }
        if (!var_spec || !nm_parse_vars(var_spec, &vs, fn_name)) {
            expr_free(var_list_eval);
            return NULL;
        }
    }
    size_t n = vs.n;

    /* Effective (scalar-symbol) variables for the solver machinery, and the
     * original variable expressions for the result rules. Indexed variables
     * (x[1], x[2], ...) are rewritten to fresh scalar symbols so the entire
     * symbol-keyed solver applies unchanged; plain symbols pass through. */
    bool indexed = false;
    for (size_t i = 0; i < n; i++)
        if (vs.vars[i]->type != EXPR_SYMBOL) indexed = true;

    Expr**       eff_vars  = (Expr**)calloc(n, sizeof(Expr*));
    Expr**       orig_vars = (Expr**)calloc(n, sizeof(Expr*));
    const char** synth     = (const char**)calloc(n, sizeof(char*));
    const char** heads      = (const char**)malloc(sizeof(char*) * (n ? n : 1));
    size_t       nheads     = 0;
    for (size_t i = 0; i < n; i++) {
        orig_vars[i] = expr_copy(vs.vars[i]);
        if (vs.vars[i]->type == EXPR_SYMBOL) {
            eff_vars[i] = expr_copy(vs.vars[i]);
        } else {
            eff_vars[i] = nm_fresh_symbol();
            synth[i]    = eff_vars[i]->data.symbol.name;
        }
        const char* hn = (vs.vars[i]->type == EXPR_SYMBOL)
            ? vs.vars[i]->data.symbol.name
            : vs.vars[i]->data.function.head->data.symbol.name;
        bool seen = false;
        for (size_t j = 0; j < nheads; j++) if (heads[j] == hn) { seen = true; break; }
        if (!seen) heads[nheads++] = hn;
    }

    /* Resolve and split {f, cons}. NMinimize is not HoldAll, so the problem
     * argument normally arrives already in structural form (an inline {f, cons}
     * list or a scalar objective) and is used directly. The bare-symbol branch
     * below is a defensive resolver: if the argument still reaches the driver as
     * a symbol, it is evaluated once with the variable heads localized — so its
     * structure is exposed without capturing any global variable values — and the
     * {f, cons} list is then split. */
    Expr* f_arg  = res->data.function.args[0];
    Expr* f_eval = NULL;               /* owned resolved objective, or NULL     */
    if (f_arg->type == EXPR_SYMBOL) {
        NmHeadSave* hs = (NmHeadSave*)calloc(nheads ? nheads : 1, sizeof(NmHeadSave));
        nm_heads_localize(hs, heads, nheads);
        f_eval = eval_and_free(expr_copy(f_arg));
        nm_heads_restore(hs, nheads);
        free(hs);
        if (f_eval) f_arg = f_eval;
    }
    Expr* f_raw = f_arg;
    Expr* cons = NULL;         /* borrowed, or points at cons_built           */
    Expr* cons_built = NULL;   /* owned And[...] for a multi-constraint list  */
    /* {f}: the objective with no constraints, as in the reference */
    if (nm_is_head(f_arg, SYM_List) && f_arg->data.function.arg_count == 1)
        f_raw = f_arg->data.function.args[0];
    if (nm_is_head(f_arg, SYM_List) && f_arg->data.function.arg_count >= 2) {
        /* {f, cons} or {f, c1, c2, ...}: the objective is the first element
         * and every remaining element is a constraint, implicitly And-ed. */
        f_raw = f_arg->data.function.args[0];
        size_t ncons = f_arg->data.function.arg_count - 1;
        if (ncons == 1) {
            cons = f_arg->data.function.args[1];
        } else {
            Expr** cc = (Expr**)malloc(sizeof(Expr*) * ncons);
            for (size_t i = 0; i < ncons; i++)
                cc[i] = expr_copy(f_arg->data.function.args[1 + i]);
            cons_built = expr_new_function(expr_new_symbol(SYM_And), cc, ncons);
            free(cc);
            cons = cons_built;
        }
    }

    /* Expand a held Table/Sum constraint and/or rewrite indexed variables. The
     * objective stays held for the plain path (evaluated per point); it is
     * pre-expanded only when we must rewrite indexed vars inside it. */
    Expr* f_eff = f_raw;   bool f_owned = false;
    Expr* cons_eff = cons; bool cons_owned = false;
    bool infeasible_pre = false;
    /* Xor / Nand / Nor / Implies / Equivalent / Not: the disjunctive normal
     * form (LogicalExpand), whose Or is a disjunction the search handles. */
    bool logical_cons = cons && nm_has_logical_connective(cons);
    bool expand_cons = (cons != NULL) && (!nm_is_constraint_tree(cons) || logical_cons);
    if (indexed || expand_cons) {
        NmHeadSave* hs = (NmHeadSave*)calloc(nheads ? nheads : 1, sizeof(NmHeadSave));
        nm_heads_localize(hs, heads, nheads);

        if (cons) {
            Expr* ce = eval_and_free(expr_copy(cons));   /* expand, vars free */
            if (logical_cons && ce)
                ce = eval_and_free(expr_new_function(expr_new_symbol(SYM_LogicalExpand),
                                                     (Expr*[]){ ce }, 1));
            if (ce && ce->type == EXPR_SYMBOL && ce->data.symbol.name == SYM_True) {
                expr_free(ce); ce = NULL;
            } else if (ce && ce->type == EXPR_SYMBOL && ce->data.symbol.name == SYM_False) {
                expr_free(ce); ce = NULL; infeasible_pre = true;
            } else if (nm_is_head(ce, SYM_List)) {
                /* A list of constraints is an implicit And; drop trivially-true
                 * entries, and a False entry makes the whole system infeasible. */
                size_t m = ce->data.function.arg_count;
                Expr** cc = (Expr**)malloc(sizeof(Expr*) * (m ? m : 1));
                size_t kept = 0;
                for (size_t i = 0; i < m; i++) {
                    Expr* el = ce->data.function.args[i];
                    if (el->type == EXPR_SYMBOL && el->data.symbol.name == SYM_True) continue;
                    if (el->type == EXPR_SYMBOL && el->data.symbol.name == SYM_False) {
                        infeasible_pre = true; continue;
                    }
                    cc[kept++] = expr_copy(el);
                }
                expr_free(ce);
                if (kept == 0)      { ce = NULL; }
                else if (kept == 1) { ce = cc[0]; }
                else                { ce = expr_new_function(expr_new_symbol(SYM_And), cc, kept); }
                free(cc);
            }
            if (ce && indexed) {
                Expr* cs = nm_subst(ce, vs.vars, eff_vars, n);
                expr_free(ce); ce = cs;
            }
            cons_eff = ce; cons_owned = true;
        }

        if (indexed) {
            Expr* fe = eval_and_free(expr_copy(f_raw));
            f_eff = nm_subst(fe, vs.vars, eff_vars, n);
            expr_free(fe);
            f_owned = true;
        }

        nm_heads_restore(hs, nheads);
        free(hs);
    }

    /* Bind variables (Block semantics). */
    FmVarBind* binds = (FmVarBind*)calloc(n, sizeof(FmVarBind));
    for (size_t i = 0; i < n; i++)
        fm_bind_snapshot(&binds[i], eff_vars[i]->data.symbol.name);

    FmBox* boxes = (FmBox*)calloc(n, sizeof(FmBox));
    FmGenCon* gens = NULL;
    size_t ngens = 0, gcap = 0;
    FmDisjunction* disj = NULL;
    size_t ndisj = 0, dcap = 0;
    Expr** g_exprs = NULL;
    Expr* cons2 = NULL;
    double* reg_lo = NULL;
    double* reg_hi = NULL;
    bool*   used_default = NULL;   /* dim used the default +-SPAN (fully unbounded) */
    bool*   soft_lo = NULL;        /* region side is a default extent only      */
    bool*   soft_hi = NULL;
    double* xbest = NULL;
    Expr* result_out = NULL;
    CompiledProgram*  f_prog = NULL;   /* compiled objective (machine prec)     */
    CompiledProgram** cg_progs = NULL; /* ngens x n: compiled constraint gradient components */
    size_t            prog_mark = fm_progs_mark();
    CompiledProgram** g_progs = NULL;  /* compiled general constraints          */

    /* Declared here (before the first `goto cleanup`) so the cleanup path always
     * sees an initialized one-hot list — the remaining fields are filled below on
     * the non-error path. */
    NmDriver D;
    D.onehots = NULL; D.n_onehots = 0;
    D.local_quench = false;

    /* Extract integer/real domain declarations, then collect the remaining
     * constraints into boxes + general FmGenCon[] + disjunctions. */
    if (cons_eff) {
        cons2 = nm_filter_int(cons_eff, eff_vars, n, vs.is_int);
        for (size_t i = 0; i < n; i++) if (vs.is_int[i]) vs.any_int = true;
        if (cons2 && !fm_collect_constraints(cons2, eff_vars, n, boxes,
                                             &gens, &ngens, &gcap,
                                             &disj, &ndisj, &dcap))
            goto cleanup;
        for (size_t k = 0; k < ngens; k++)
            gens[k].grad_exprs = fm_compute_gradient(gens[k].expr, eff_vars, n);
    }

    /* Resolve the per-dimension search box: box constraints tighten it,
     * else a starting-interval hint, else a default span. Contradictory box
     * bounds (lo > hi, e.g. x > 2 && x < 1) mean an empty feasible set. */
    bool infeasible_box = false;
    reg_lo = (double*)malloc(sizeof(double) * n);
    reg_hi = (double*)malloc(sizeof(double) * n);
    used_default = (bool*)calloc(n ? n : 1, sizeof(bool));
    /* soft_lo/soft_hi: that side of the search region is neither a box bound
     * nor a starting-interval hint -- only a default extent, which the
     * continuous escape growth below may widen. */
    soft_lo = (bool*)calloc(n ? n : 1, sizeof(bool));
    soft_hi = (bool*)calloc(n ? n : 1, sizeof(bool));
    bool any_default = false;
    /* The search clamps every trial point into [reg_lo, reg_hi] and judges only
     * the general constraints by penalty, so the region must lie inside the box
     * constraints: a side that comes from a box constraint is a hard bound,
     * while a starting-interval hint only seeds the search (NMinimize#2: the
     * hint {x, 0, 1} against x > 5 gave the infeasible x -> 2.5).  A box side is
     * never widened (NMinimize#1: x >= 3 && x <= 3 was widened to [2.5, 3.5]),
     * and an integer variable's box side rounds inward (NMaximize#1: x <= 7.5
     * rounded out to 8). */
    for (size_t i = 0; i < n; i++) {
        bool blo = boxes[i].has_lo, bhi = boxes[i].has_hi;
        bool hlo = !blo && vs.has_rlo[i], hhi = !bhi && vs.has_rhi[i];
        double lo = blo ? boxes[i].lo : vs.rlo[i];
        double hi = bhi ? boxes[i].hi : vs.rhi[i];
        if (vs.is_int[i]) {
            if (blo) lo = ceil(lo);
            if (bhi) hi = floor(hi);
        }
        if (blo && bhi && lo > hi)
            infeasible_box = true;
        /* A hint side that contradicts a box side is dropped. */
        if (blo && hhi && hi < lo) hhi = false;
        if (bhi && hlo && lo > hi) hlo = false;
        bool klo = blo || hlo, khi = bhi || hhi;
        soft_lo[i] = !klo; soft_hi[i] = !khi;
        if (klo && khi)      { reg_lo[i] = lo; reg_hi[i] = hi; }
        else if (klo)        { reg_lo[i] = lo; reg_hi[i] = lo + NM_BOUND_SPAN; }
        else if (khi)        { reg_hi[i] = hi; reg_lo[i] = hi - NM_BOUND_SPAN; }
        else                 { reg_lo[i] = -NM_DEFAULT_SPAN; reg_hi[i] = NM_DEFAULT_SPAN;
                               used_default[i] = true; any_default = true; }
        if (reg_hi[i] <= reg_lo[i] && !(blo && bhi)) {
            /* a degenerate hint: widen it, but never past a box side */
            double m = 0.5 * (reg_lo[i] + reg_hi[i]);
            reg_lo[i] = blo ? lo : m - 0.5;
            reg_hi[i] = bhi ? hi : m + 0.5;
            if (reg_hi[i] <= reg_lo[i]) {
                if (blo) reg_hi[i] = lo + 1.0; else reg_lo[i] = hi - 1.0;
            }
        }
        if (vs.is_int[i]) {
            /* hint/default sides may round outward; box sides are integral */
            reg_lo[i] = floor(reg_lo[i]);
            reg_hi[i] = ceil(reg_hi[i]);
        }
    }

    /* Objective gradient (for the continuous local polish; NULL → FD). */
    if (!vs.any_int) g_exprs = fm_compute_gradient(f_eff, eff_vars, n);

    /* Machine-precision auto-compilation: the global search evaluates the
     * objective (and each general constraint) at hundreds–thousands of trial
     * points, so lowering them to bytecode over the effective variables once and
     * running the register machine per point is far cheaper than the interpreter
     * (expr_copy + evaluate + numericalize each call). The variables are already
     * unbound (Block snapshot cleared their OwnValues), so they compile as the
     * argument symbols; COMPILE_FOLD_GLOBALS folds any other machine-valued
     * symbol — safe because these programs live only for this call. A body with
     * a construct Compile can't lower stays NULL and uses the interpreter, and
     * every per-point call falls back to the interpreter on a domain/non-finite
     * result, so this is a pure speedup with no change in answer. MPFR
     * (WorkingPrecision > MachinePrecision) keeps the exact interpreter path. */
    if (opts.prec_mode == FM_PREC_MACHINE) {
        const char** cnames = (const char**)malloc(sizeof(char*) * (n ? n : 1));
        CompileType* ctypes = (CompileType*)malloc(sizeof(CompileType) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            cnames[i] = eff_vars[i]->data.symbol.name;
            ctypes[i] = CT_REAL;
        }
        f_prog = compile_expr_ex(f_eff, cnames, ctypes, n, COMPILE_FOLD_GLOBALS);
        if (f_prog && compiled_result_type(f_prog) != CT_REAL) {
            compiled_free(f_prog); f_prog = NULL;
        }
        if (ngens > 0) {
            g_progs = (CompiledProgram**)calloc(ngens, sizeof(CompiledProgram*));
            for (size_t k = 0; k < ngens; k++) {
                CompiledProgram* p = compile_expr_ex(gens[k].expr, cnames, ctypes,
                                                     n, COMPILE_FOLD_GLOBALS);
                if (p && compiled_result_type(p) != CT_REAL) { compiled_free(p); p = NULL; }
                g_progs[k] = p;
                fm_progs_register(gens[k].expr, p, n);
            }
            /* The local polish's penalty path also differentiates every
             * constraint at every point: compile those components too (a
             * numeric constant needs no program -- fm_eval_gradient reads it
             * directly). */
            cg_progs = (CompiledProgram**)calloc(ngens * (n ? n : 1), sizeof(CompiledProgram*));
            for (size_t k = 0; cg_progs && k < ngens; k++) {
                if (!gens[k].grad_exprs) continue;
                for (size_t i = 0; i < n; i++) {
                    Expr* gi = gens[k].grad_exprs[i];
                    if (!gi || gi->type == EXPR_INTEGER || gi->type == EXPR_REAL) continue;
                    CompiledProgram* p = compile_expr_ex(gi, cnames, ctypes, n, COMPILE_FOLD_GLOBALS);
                    if (p && compiled_result_type(p) != CT_REAL) { compiled_free(p); p = NULL; }
                    cg_progs[k * n + i] = p;
                    fm_progs_register(gi, p, n);
                }
            }
        }
        free(cnames); free(ctypes);
    }

    D.f_raw = f_eff; D.vars = eff_vars; D.n = n; D.binds = binds;
    D.g_exprs = g_exprs; D.gens = gens; D.ngens = ngens; D.boxes = boxes;
    D.opts = &opts; D.is_int = vs.is_int; D.any_int = vs.any_int;
    /* Does any continuous variable appear in the objective? (Gates the heavy
     * continuous-relaxation recovery in nm_local_polish — see that flag's note.) */
    D.cont_in_obj = false;
    for (size_t i = 0; i < n; i++)
        if (!vs.is_int[i] && nm_expr_contains_symbol(f_eff, eff_vars[i]->data.symbol.name)) {
            D.cont_in_obj = true;
            break;
        }
    D.reg_lo = reg_lo; D.reg_hi = reg_hi;
    D.f_prog = f_prog; D.g_progs = g_progs;
    D.penalty_fn = nc.penalty_fn;
    D.disj = disj; D.ndisj = ndisj;
    nm_detect_onehots(&D);   /* assignment groups for the integer repair */

    /* Serve the local polish's objective evaluations from the compiled program
     * instead of the interpreter. RandomSearch runs one local solve per
     * SearchPoint, so this is the difference between 1000 compiled polishes and
     * 1000 interpreter polishes (see g_fm_obj_* and fm_eval_scalar). Cleared to
     * the inactive sentinel below, before f_prog is freed. A plain reset is
     * enough rather than save/restore: the registration is live only while
     * f_prog != NULL, and an objective compilable enough to have a program
     * cannot contain a nested NMinimize call (NMinimize is not a compilable
     * head), so no active registration can ever be clobbered by re-entry. */
    g_fm_obj_expr  = f_eff;
    g_fm_obj_prog  = f_prog;
    g_fm_obj_nargs = n;

    xbest = (double*)malloc(sizeof(double) * n);
    double fbest = 1e300, penbest = 1e300;
    int method = (nc.method == NM_AUTO) ? NM_DE : nc.method;
    bool do_post = (nc.post_process != 0);

    /* Adaptive search-region expansion. If the default +-SPAN sampling region
     * contains no feasible point, the fully-unbounded coordinates are grown by
     * successive powers of ten and the search is retried — so a feasible region
     * whose location is implied by nonlinear constraints rather than stated as
     * variable bounds (e.g. the pressure-vessel MINLP, feasible near x3 ~ 52) is
     * still found instead of reporting {Infinity, ...}. Only fully-unbounded
     * coordinates grow; a coordinate carrying a box bound or a starting-interval
     * hint keeps its resolved region. Attempt 0 is the base region with the base
     * seed, so a problem already feasible there is solved identically to before;
     * expansion triggers only to rescue infeasibility, and stops as soon as a
     * feasible point is found (the smallest region that yields feasibility,
     * which keeps the search from drifting into far, non-physical basins). */
    int max_region = (any_default && !infeasible_box && !infeasible_pre)
                   ? NM_MAX_REGION_EXPAND : 0;
    /* Best-of-K independent runs on the Automatic path. The strengthened DE is
     * strong per run, but like any stochastic global search it is seed-sensitive
     * on a deceptive basin (drop-wave, Griewank); running a few independent runs
     * with distinct seeds and keeping the best makes the default robust to that
     * luck without the user trying several "RandomSeed"s by hand. Gated to
     * Automatic, so an explicit method or a user MaxIterations keeps one run.
     * The two loop exits are orthogonal: once a run is feasible, keep going until
     * NM_AUTO_RUNS independent runs are done (no region growth between them);
     * while still infeasible, grow the unbounded region to rescue feasibility,
     * up to NM_MAX_REGION_EXPAND times. */
    int auto_runs = (nc.method == NM_AUTO && !opts.max_iter_set) ? NM_AUTO_RUNS : 1;
    double* xattempt = (double*)malloc(sizeof(double) * n);
    int grown = 0, good_runs = 0, edge_grown = 0;
    bool edge_unresolved = false;   /* best point still on a free edge after the last growth */
    /* Continuous escape growth (finding #2 of the second optimiser audit).
     * The sampling region of an unbounded coordinate is a START region, not a
     * bound: the polish is free to leave it, and when the best point it
     * reaches lies outside the region, or a widened region keeps improving
     * the best value, the region is widened around it (10x its distance from
     * the anchor) and the search re-run, up to NM_MAX_REGION_EXPAND times.
     * NMinimize[Abs[x - 777.7], x] answered x -> 210 (a polish confined by a
     * step cap) and Cos[x/100] + (x/5000 - 1)^2 a far local minimum.  A best
     * point still escaping after the last widening, or a polish whose line
     * search found f unbounded below (g_fm_bfgs_unbounded), is NMinimize::ubnd
     * {-Infinity, {x -> Indeterminate}}, as in the reference. */
    #define NM_UNBOUNDED_X 1e15
    int esc_grown = 0;
    bool attempt_unbounded = false, best_unbounded = false, esc_unresolved = false;
    double f_before_growth = 1e300;
    for (int attempt = 0; ; attempt++) {
        double fa = 1e300, pa = 1e300;
        attempt_unbounded = false;
        NmRng rng;
        nm_rng_seed(&rng, nc.seed + (uint64_t)attempt * 0x100000001B3ULL);
        switch (method) {
            case NM_NELDERMEAD:   nm_neldermead(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_RANDOMSEARCH: nm_randomsearch(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_SA:           nm_sa(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_SHGO:         nm_shgo(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_DUAL_ANNEALING: nm_dual_annealing(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_DIRECT:       nm_direct(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_BASIN_HOPPING: nm_basin_hopping(&D, &nc, &rng, xattempt, &fa, &pa); break;
            case NM_DE:
            default:              nm_de(&D, &nc, &rng, xattempt, &fa, &pa); break;
        }
        /* Polish this attempt's best with the exact local solver, unless the
         * caller disabled it with "PostProcess" -> False. Guard against a
         * penalty/BFGS step that overshoots: if the polished point is worse by
         * Deb's rules than the pre-polish best, keep the latter. */
        if (do_post) {
            double* xsave = (double*)malloc(sizeof(double) * n);
            for (size_t i = 0; i < n; i++) xsave[i] = xattempt[i];
            double fsave = fa, psave = pa;
            g_fm_bfgs_unbounded = false;
            nm_local_polish(&D, xattempt, &fa, &pa);
            attempt_unbounded = g_fm_bfgs_unbounded && pa <= NM_FEAS_RETURN;
            /* A feasible polish that ran out to where the double grid is
             * coarser than 0.1 (|x| > NM_UNBOUNDED_X) and is still going
             * downhill along the way it travelled is unbounded too: an SQP
             * polish of {x - y, x + y == 1} stops near 2^53 for want of
             * resolution, not at a minimum.  A genuine far minimum, e.g.
             * (x - 1e16)^2, rises along that direction. */
            if (!attempt_unbounded && pa <= NM_FEAS_RETURN && !vs.any_int) {
                bool far = false;
                for (size_t i = 0; i < n; i++)
                    if ((soft_lo[i] || soft_hi[i]) && fabs(xattempt[i]) > NM_UNBOUNDED_X) far = true;
                if (far) {
                    double* xp = (double*)malloc(sizeof(double) * n);
                    double fp, pp;
                    for (size_t i = 0; i < n; i++) xp[i] = 2.0 * xattempt[i] - xsave[i];
                    nm_eval(&D, xp, &fp, &pp);
                    if (fp < fa) attempt_unbounded = true;
                    free(xp);
                }
            }
            /* TIGHT: post-polish overshoot guard is a return-path comparison. */
            if (nm_better_return(fsave, psave, fa, pa)) {
                for (size_t i = 0; i < n; i++) xattempt[i] = xsave[i];
                fa = fsave; pa = psave;
            }
            free(xsave);
        }
        /* TIGHT: penbest is what the feasibility gate below judges, so the
         * point that reaches it must be chosen under the return threshold. */
        if (attempt == 0 || nm_better_return(fa, pa, fbest, penbest) || attempt_unbounded) {
            for (size_t i = 0; i < n; i++) xbest[i] = xattempt[i];
            fbest = fa; penbest = pa;
            best_unbounded = attempt_unbounded;
        }
        if (best_unbounded) break;
        /* Did the (feasible) best point escape a soft side of its region, or
         * did the last widening improve the best value?  Then widen again. */
        bool escaped = false;
        if (penbest <= NM_FEAS_RETURN && do_post && !infeasible_box && !infeasible_pre)
            for (size_t i = 0; i < n; i++) {
                if (vs.is_int[i]) continue;
                double w = reg_hi[i] - reg_lo[i];
                double tol = 1e-6 * (w > 1.0 ? w : 1.0);
                if ((soft_lo[i] && xbest[i] < reg_lo[i] - tol)
                    || (soft_hi[i] && xbest[i] > reg_hi[i] + tol))
                    escaped = true;
            }
        bool improved = esc_grown > 0 && penbest <= NM_FEAS_RETURN
                     && fbest < f_before_growth - 1e-6 * (1.0 + fabs(f_before_growth));
        /* Out of widenings: still escaping, or still improving with the best
         * point out at the scale of the region (it moves out as fast as the
         * region grows -- x + y^2 reached x -> -1e46), is unbounded.  A far
         * minimum found by the last widening sits deep inside it instead. */
        bool at_scale = false;
        if (improved)
            for (size_t i = 0; i < n; i++) {
                if (vs.is_int[i] || !(soft_lo[i] || soft_hi[i])) continue;
                double anchor = !soft_lo[i] ? reg_lo[i] : !soft_hi[i] ? reg_hi[i] : 0.0;
                double ext = (reg_hi[i] - reg_lo[i]) * (soft_lo[i] && soft_hi[i] ? 0.5 : 1.0);
                if (fabs(xbest[i] - anchor) > 0.05 * ext) at_scale = true;
            }
        esc_unresolved = (escaped || at_scale) && esc_grown >= NM_MAX_REGION_EXPAND;
        if ((escaped || improved) && esc_grown < NM_MAX_REGION_EXPAND) {
            esc_grown++;
            good_runs = 0;
            f_before_growth = fbest;
            for (size_t i = 0; i < n; i++) {
                if (vs.is_int[i] || !(soft_lo[i] || soft_hi[i])) continue;
                /* anchor: the bound side, else the origin */
                double anchor = !soft_lo[i] ? reg_lo[i] : !soft_hi[i] ? reg_hi[i] : 0.0;
                double ext = fabs(xbest[i] - anchor);
                double cur = (reg_hi[i] - reg_lo[i]) * (soft_lo[i] && soft_hi[i] ? 0.5 : 1.0);
                double e = 10.0 * (ext > cur ? ext : cur);
                if (soft_lo[i]) reg_lo[i] = anchor - e;
                if (soft_hi[i]) reg_hi[i] = anchor + e;
            }
            continue;
        }
        /* NMinimize#3: an integer coordinate with no bound has nothing to carry
         * it out of the default region (the continuous ones are polished free
         * of it), so a best point pinned to that region's edge -- (x - 50)^2
         * over the integers answered x -> 10 -- means the optimum may lie
         * beyond it: grow the region as for infeasibility. */
        /* "on the edge" relative to the region's width: a stochastic search
         * over a 1e14-wide region does not land on its last integer */
        bool on_edge = false;
        if (penbest <= NM_FEAS_RETURN && !infeasible_box && !infeasible_pre)
            for (size_t i = 0; i < n; i++) {
                double et = 1e-3 * (reg_hi[i] - reg_lo[i]);
                if (et < 0.5) et = 0.5;
                if (vs.is_int[i]
                    && ((!boxes[i].has_lo && fabs(xbest[i] - reg_lo[i]) < et)
                        || (!boxes[i].has_hi && fabs(xbest[i] - reg_hi[i]) < et)))
                    on_edge = true;
            }
        bool int_edge = on_edge && edge_grown < NM_MAX_INT_EDGE_EXPAND;
        edge_unresolved = on_edge && !int_edge;
        if (penbest <= NM_FEAS_RETURN && !int_edge) {
            /* feasible: do the best-of-K runs */
            if (++good_runs >= auto_runs) break;
        } else if (penbest <= NM_FEAS_RETURN) {
            /* Geometric growth, as for a continuous coordinate's escape: the
             * pinned side moves out to ten times its distance from the far
             * side, so a far optimum is reached in a logarithmic number of
             * re-runs.  The former additive steps (10, 100, ..., 1e5) capped
             * the reach at ~1.1e5: (x - 10^6 - 0.3)^2 over the integers was
             * NMinimize::ubnd -Infinity.  The integer grid ends at 2^53. */
            edge_grown++;
            good_runs = 0;
            for (size_t i = 0; i < n; i++) {
                if (!vs.is_int[i]) continue;
                double w = reg_hi[i] - reg_lo[i];
                double span = 10.0 * (w > NM_DEFAULT_SPAN ? w : NM_DEFAULT_SPAN);
                if (span > 9007199254740992.0) span = 9007199254740992.0;
                double et = 1e-3 * w;
                if (et < 0.5) et = 0.5;
                if (!boxes[i].has_lo && fabs(xbest[i] - reg_lo[i]) < et)
                    reg_lo[i] = floor(reg_hi[i] - span);
                if (!boxes[i].has_hi && fabs(xbest[i] - reg_hi[i]) < et)
                    reg_hi[i] = ceil(reg_lo[i] + span);
            }
        } else {                               /* infeasible: grow region to rescue */
            if (grown >= max_region) break;
            grown++;
            double span = NM_DEFAULT_SPAN * pow(10.0, (double)grown);
            for (size_t i = 0; i < n; i++) if (used_default[i]) {
                reg_lo[i] = vs.is_int[i] ? floor(-span) : -span;
                reg_hi[i] = vs.is_int[i] ? ceil(span)   :  span;
            }
        }
    }
    free(xattempt);
    /* The guarantee. A point that cannot meet NM_FEAS_RETURN is NOT handed back
     * as a solution — it falls through to nm_build_infeasible and is reported as
     * {Infinity, x -> Indeterminate}. Returning a constraint-violating point and
     * calling it feasible is the original bug; reporting a worse-than-tolerance
     * result honestly is the fix. */
    bool feasible = !infeasible_box && !infeasible_pre && (penbest <= NM_FEAS_RETURN);

    /* An unbounded integer coordinate whose best point is still on the edge of
     * the search region after every growth step (NMinimize[{x, x in Integers},
     * x] reached x -> -111110): the objective keeps decreasing past every
     * region tried, so the problem appears unbounded.  The edge point is not a
     * minimum; say so and stay unevaluated. */
    if (feasible && (edge_unresolved || esc_unresolved || best_unbounded)) {
        fm_warn(fn_name, "ubnd", "The problem is unbounded.");
        result_out = nm_build_infeasible(orig_vars, n);
        expr_free(result_out->data.function.args[0]);
        result_out->data.function.args[0] = expr_new_function(
            expr_new_symbol(SYM_DirectedInfinity), (Expr*[]){ expr_new_integer(-1) }, 1);
        goto cleanup;
    }

    /* A minimax objective Max[p_1, ..., p_m]: the global search and its
     * quasi-Newton polish both stall a few digits short at the kink where the
     * pieces tie (the SIAM problem 5 discrete minimax: 7.6 digits).  Solve the
     * smooth epigraph form min t s.t. p_k <= t from the best point by SQP and
     * keep it when better (fm_minimax_solve); at WorkingPrecision the active
     * set it finds is then refined by Newton in MPFR below. */
    FmMinimax mmx;
    bool have_mmx = false;
    if (feasible && do_post && !vs.any_int && ngens == 0 && ndisj == 0) {
        for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
        have_mmx = fm_minimax_detect(f_eff, eff_vars, n, &mmx);
        if (have_mmx) {
            double* xt = (double*)malloc(sizeof(double) * n);
            double ft = 0.0;
            if (xt) {
                for (size_t i = 0; i < n; i++) xt[i] = xbest[i];
                if (fm_minimax_solve(&mmx, f_eff, eff_vars, n, binds, boxes, &opts, xt, &ft)
                    && ft < fbest) {
                    for (size_t i = 0; i < n; i++) xbest[i] = xt[i];
                    fbest = ft;
                }
                free(xt);
            }
        }
    }

    /* Final gradient polish of a smooth, unconstrained or box-interior optimum
     * (fm_polish_min): the local solvers stop on value comparisons, which
     * resolve the minimiser only to ~sqrt(eps).  Accepted steps never worsen
     * f or |grad f|, so a nonsmooth objective simply declines. */
    if (feasible && do_post && !vs.any_int && ngens == 0 && ndisj == 0 && !have_mmx) {
        double ft = fbest;
        double* xt = (double*)malloc(sizeof(double) * n);
        if (xt) {
            for (size_t i = 0; i < n; i++) xt[i] = xbest[i];
            if (fm_polish_min(f_eff, binds, g_exprs, n, &opts, boxes, xt, &ft)) {
                for (size_t i = 0; i < n; i++) xbest[i] = xt[i];
                fbest = ft;
            }
            free(xt);
        }
    }

    /* Optional MPFR refinement for WorkingPrecision > MachinePrecision on
     * continuous problems: the quasi-Newton (fm_run_bfgs_mpfr) without general
     * constraints, Newton on the KKT system of the machine point's active set
     * (fm_kkt_refine_mpfr) with them.  A disjunction has no smooth active
     * set and stays at machine precision. */
#ifdef USE_MPFR
    bool mpfr_built = false;
    if (want_mpfr_refine) {                 /* back to the requested spec */
        opts.prec_mode = FM_PREC_MPFR;
        opts.acc_goal_digits = acc_goal_wp;
        opts.prec_goal_digits = prec_goal_wp;
    }
    bool want_mpfr = (opts.prec_mode == FM_PREC_MPFR);
    bool mpfr_eligible = want_mpfr && do_post && !vs.any_int && ndisj == 0;
    mpfr_t* xm = NULL;
    mpfr_t fmv;
    if (want_mpfr && !mpfr_eligible && do_post)
        fm_warn(fn_name, "nimpl",
                "WorkingPrecision > MachinePrecision with disjunctive constraints or "
                "integer domains is not supported; using machine precision");
    if (feasible && mpfr_eligible) {
        /* The global search left the variables bound to its last probe
         * point: D of the objective must see the symbols.  With them bound
         * the "gradient" was identically 0, the refinement stopped at its
         * start, and a WorkingPrecision -> 60 NMinimize returned the machine
         * minimiser (15 digits) labelled as 60. */
        for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);
        xm = fm_mpfr_array(n, opts.wp_bits);
        for (size_t i = 0; i < n; i++) mpfr_set_d(xm[i], xbest[i], MPFR_RNDN);
        mpfr_init2(fmv, opts.wp_bits);
        /* ::precw: NMinimize evaluates its arguments, so a machine number
         * the objective reaches (c = 0.1; NMinimize[(x - c)^2 + .., x,
         * WorkingPrecision -> 30]) is already in it; the refinement ran with
         * it and reported a value right to 17 digits as 30.  Say so once
         * and refine with those numbers extended to the working precision,
         * as the reference does.  The global search above keeps the machine
         * objective, which is all a double search can use. */
        Expr* f_mp = NULL;
        {
            double dg = opts.wp_digits > 0.0 ? opts.wp_digits : numeric_bits_to_digits(opts.wp_bits);
            char dt[40];
            snprintf(dt, sizeof dt, "%.15g", dg);
            bool warned = false;
            f_mp = fm_precw_lift(fn_name, f_eff, dg, dt, &warned, NULL);
            if (cons_eff && !warned) expr_free(fm_precw_lift(fn_name, cons_eff, dg, dt, &warned, NULL));
        }
        Expr* f_ref = f_mp ? f_mp : f_eff;
        bool saved_quiet = g_fm_quiet;
        g_fm_quiet = true;
        /* a minimax objective: Newton on the machine point's active set; the
         * quasi-Newton below (which assumes a gradient) only when that fails */
        bool mok = have_mmx
                && fm_minimax_refine_mpfr(&mmx, f_ref, eff_vars, n, boxes, &opts,
                                          xbest, xm, fmv);
        Expr** gm = mok ? NULL : fm_compute_gradient(f_ref, eff_vars, n);
        if (!mok && ngens > 0)
            mok = fm_kkt_refine_mpfr(f_ref, n, binds, gm, gens, ngens, boxes, &opts,
                                     xbest, xm, fmv);
        else if (!mok)
            mok = fm_run_bfgs_mpfr(f_ref, eff_vars, n, binds, gm, xm, boxes, &opts, fmv);
        g_fm_quiet = saved_quiet;
        expr_free(f_mp);
        if (!mok && ngens > 0)
            fm_warn(fn_name, "nimpl",
                    "the constrained solution could not be refined at "
                    "WorkingPrecision > MachinePrecision; using machine precision");
        if (mok)
            mpfr_built = true;
        else { fm_mpfr_array_free(xm, n); xm = NULL; mpfr_clear(fmv); }
        if (gm) { for (size_t i = 0; i < n; i++) expr_free(gm[i]); free(gm); }
    }
#endif

    if (have_mmx) fm_minimax_free(&mmx);

    /* Free the temporary bindings so the variable symbols are unbound while
     * we build the result rules (Rule[x, v] must not re-evaluate x). */
    for (size_t i = 0; i < n; i++) fm_bind_clear_temp(&binds[i]);

    /* NMaximize#2: nm_eval scores a point whose objective is not a real number
     * as 1e300.  When no sampled point ever did better, the objective is never
     * numeric (a x - x^2 with a free a, I x, Indeterminate): the sentinel is not
     * an optimum.  Say so and stay unevaluated. */
    if (feasible && !(fbest < 1e300)) {
        fm_warn(fn_name, "nnum",
                "the objective function value is not a real number at any sampled point");
#ifdef USE_MPFR
        if (mpfr_built) { fm_mpfr_array_free(xm, n); mpfr_clear(fmv); mpfr_built = false; }
#endif
        goto cleanup;
    }

#ifdef USE_MPFR
    if (mpfr_built) {
        result_out = fm_build_result_mpfr(fmv, orig_vars, (const mpfr_t*)xm, n);
        fm_mpfr_array_free(xm, n);
        mpfr_clear(fmv);
    } else
#endif
    if (feasible) result_out = nm_build_result(fbest, orig_vars, xbest, vs.is_int, n);
    else {
        /* Say why the answer is the infeasible sentinel (audit NMaximize#3). */
        fm_warn(fn_name, "nsol", "There are no points that satisfy the constraints.");
        result_out = nm_build_infeasible(orig_vars, n);
    }

cleanup:
    for (size_t i = 0; i < n; i++) fm_bind_restore(&binds[i]);
    free(binds);
    if (g_exprs) { for (size_t i = 0; i < n; i++) expr_free(g_exprs[i]); free(g_exprs); }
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
    if (disj) {
        for (size_t k = 0; k < ndisj; k++) expr_free(disj[k].expr);
        free(disj);
    }
    expr_free(cons2);
    if (cons_owned) expr_free(cons_eff);
    if (f_owned)    expr_free(f_eff);
    expr_free(cons_built);
    expr_free(f_eval);         /* resolved bare-symbol objective; frees f_raw/cons borrows */
    g_fm_obj_expr  = NULL;     /* deregister the objective before f_prog is freed */
    g_fm_obj_prog  = NULL;
    g_fm_obj_nargs = 0;
    fm_progs_release(prog_mark);   /* ... and the constraint programs */
    if (cg_progs) {
        for (size_t k = 0; k < ngens * (n ? n : 1); k++) if (cg_progs[k]) compiled_free(cg_progs[k]);
        free(cg_progs);
    }
    if (f_prog) compiled_free(f_prog);
    if (g_progs) {
        for (size_t k = 0; k < ngens; k++) if (g_progs[k]) compiled_free(g_progs[k]);
        free(g_progs);
    }
    nm_free_onehots(&D);
    fm_boxes_release(boxes, n);
    free(boxes);
    free(reg_lo);
    free(reg_hi);
    free(used_default);
    free(soft_lo);
    free(soft_hi);
    free(xbest);
    if (eff_vars)  { for (size_t i = 0; i < n; i++) expr_free(eff_vars[i]);  free(eff_vars); }
    if (orig_vars) { for (size_t i = 0; i < n; i++) expr_free(orig_vars[i]); free(orig_vars); }
    if (synth) {
        for (size_t i = 0; i < n; i++) if (synth[i]) symtab_remove_symbol(synth[i]);
        free(synth);
    }
    free(heads);
    expr_free(var_list_eval);
    nm_varset_free(&vs);
    return result_out;
}

Expr* builtin_nminimize(Expr* res) {
    /* {a, b} == {c, d} is read as a == c && b == d (issue #161). */
    { Expr* te = equation_lists_call(res, 0, false); if (te) return te; }
    return nm_minimize_driver(res, "NMinimize");
}

/* NMaximize: minimise −f and negate the reported optimum. Mirrors the
 * FindMaximum → FindMinimum wrapper above. */
Expr* builtin_nmaximize(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    /* {a, b} == {c, d} is read as a == c && b == d (issue #161). */
    { Expr* te = equation_lists_call(res, 0, false); if (te) return te; }
    return nm_maximize_driver(res, "NMaximize");
}

/* NMaximize run under another builtin's name (NArgMax, NMaxValue), so its
 * messages carry that head.  `res` is an NMaximize[...]-shaped call,
 * borrowed. */
Expr* nm_maximize_driver(Expr* res, const char* fn_name) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) {
        fm_warn(fn_name, "argt", "needs at least 2 arguments; got %zu", argc);
        return NULL;
    }
    Expr* f_orig = res->data.function.args[0];
    Expr* new_first;
    if (nm_is_head(f_orig, SYM_List) && f_orig->data.function.arg_count >= 1) {
        /* {f}, {f, cons} or {f, c1, c2, ...}: negate ONLY the objective and carry
         * every constraint element across unchanged. Negating the whole list
         * (the old fallback for three or more elements) made Times[-1, {...}]
         * thread over the constraints, turning c1, c2 into -c1, -c2 garbage and
         * the objective into a list. */
        size_t m = f_orig->data.function.arg_count;
        Expr** list_args = (Expr**)malloc(sizeof(Expr*) * m);
        Expr* neg_args[2] = { expr_new_integer(-1),
                              expr_copy(f_orig->data.function.args[0]) };
        list_args[0] = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
        for (size_t i = 1; i < m; i++)
            list_args[i] = expr_copy(f_orig->data.function.args[i]);
        new_first = expr_new_function(expr_new_symbol(SYM_List), list_args, m);
        free(list_args);
    } else {
        Expr* neg_args[2] = { expr_new_integer(-1), expr_copy(f_orig) };
        new_first = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
    }
    Expr** new_args = (Expr**)malloc(sizeof(Expr*) * argc);
    new_args[0] = new_first;
    for (size_t i = 1; i < argc; i++) new_args[i] = expr_copy(res->data.function.args[i]);
    Expr* synthetic = expr_new_function(expr_new_symbol(SYM_NMinimize), new_args, argc);
    free(new_args);
    Expr* min_result = nm_minimize_driver(synthetic, fn_name);
    expr_free(synthetic);
    if (!min_result) return NULL;
    /* Negate the reported optimum value while preserving its numeric type. */
    if (min_result->type == EXPR_FUNCTION && min_result->data.function.arg_count == 2) {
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
            } else if (head_is(fmin_e, SYM_DirectedInfinity)) {
                /* unbounded minimisation (-Infinity): the maximum is +Infinity */
                expr_free(fmin_e);
                min_result->data.function.args[0] = expr_new_function(
                    expr_new_symbol(SYM_DirectedInfinity), (Expr*[]){ expr_new_integer(1) }, 1);
            } else if (fmin_e && fmin_e->type == EXPR_SYMBOL &&
                       fmin_e->data.symbol.name == SYM_Infinity) {
                /* The infeasible sentinel of the minimisation is +Infinity;
                 * for the maximum it is -Infinity (audit NMaximize#3). */
                expr_free(fmin_e);
                min_result->data.function.args[0] = eval_and_free(
                    expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1), expr_new_symbol(SYM_Infinity) }, 2));
            }
        }
    }
    return min_result;
}
