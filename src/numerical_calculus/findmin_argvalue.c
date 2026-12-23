/* findmin_argvalue.c — FindArgMin, FindMinValue, FindArgMax, FindMaxValue,
 * NArgMin, NMinValue, NArgMax, NMaxValue: thin wrappers over the FindMinimum /
 * FindMaximum / NMinimize / NMaximize drivers that return one part of their
 * {value, {x -> x*, ...}} result.  Registered by findmin_init (findmin.c).
 *
 *   FindArgMin[args]   = the values of the rules of FindMinimum[args], in
 *                        variable order, ALWAYS a list ({2.} for one variable);
 *   FindMinValue[args] = its first part, the minimum value;
 *   FindArgMax / FindMaxValue likewise over FindMaximum.
 *
 *   NArgMin[f, vars] / NArgMin[f, cons, vars]
 *                      = the values of the rules of NMinimize[{f, cons}, vars]:
 *                        a list when vars is a list, the bare value when vars is
 *                        a single variable (NArgMin[(x-2)^2, x] = 2.);
 *   NMinValue          = its first part; NArgMax / NMaxValue over NMaximize.
 *   An infeasible or unbounded problem gives NArgMin = Indeterminate (the
 *   rule value) and NMinValue = Infinity / -Infinity, with NArgMin::nsol or
 *   ::ubnd, exactly as the NMinimize result carries them.
 *
 * Every message the engines emit carries the wrapper's own head (the drivers
 * take the head name).  The argument count and the option names are checked by
 * the evaluator's arity layer (symtab_set_arity_opts below) against the
 * Options registered here, so FindArgMin[f] is FindArgMin::argmu and
 * FindArgMin[f, {x, 0}, Foo -> 1] is FindArgMin::optx before any C code runs.
 * When the engine fails (returns NULL), the call stays unevaluated.
 *
 * Ownership: each builtin borrows `res` (SPEC.md §4) -- the forwarded call is a
 * fresh copy, handed to the driver borrowed and freed here, and the driver's
 * result is taken apart into a new expression and freed. */
#include "findmin_internal.h"

#include "../arity.h"     /* symtab_set_arity_opts */
#include "../common.h"    /* equation_lists_call */
#include "../message.h"   /* mth_message: ::nonopt */
#include "../print.h"     /* expr_to_string */

/* ------------------------------------------------------------------ *
 *  Helpers                                                            *
 * ------------------------------------------------------------------ */

static bool av_is_head(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == sym;
}

static bool av_is_option(const Expr* e) {
    return arity_is_option_arg(e);
}

/* A fresh copy of `res` (head and every argument).  The head is kept, so a
 * message that prints the call shows the user's own head. */
static Expr* av_copy_call(const Expr* res) {
    size_t n = res->data.function.arg_count;
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(res->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(res->data.function.head), a, n);
    free(a);
    return out;
}

/* The values of the rules in `rules` (a List of Rule[var, value]), as a new
 * List.  NULL when `rules` is not a List of two-argument rules. */
static Expr* av_rule_values(const Expr* rules) {
    if (!av_is_head(rules, SYM_List)) return NULL;
    size_t n = rules->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        const Expr* r = rules->data.function.args[i];
        if (!(av_is_head(r, SYM_Rule) || av_is_head(r, SYM_RuleDelayed)) ||
            r->data.function.arg_count != 2)
            return NULL;
    }
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        a[i] = expr_copy(rules->data.function.args[i]->data.function.args[1]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, n);
    free(a);
    return out;
}

typedef enum { AV_ARG = 0, AV_VALUE = 1 } AvPart;

/* Take `part` out of an engine result {value, {rules}} (owned; consumed).
 * scalar_ok: a single rule gives its bare value instead of a one-element list
 * (NArgMin over a non-list variable).  NULL when the result is not of that
 * shape (it is then freed and the call stays unevaluated). */
static Expr* av_extract(Expr* r, AvPart part, bool scalar_ok) {
    if (!r) return NULL;
    Expr* out = NULL;
    if (av_is_head(r, SYM_List) && r->data.function.arg_count == 2) {
        if (part == AV_VALUE) {
            out = expr_copy(r->data.function.args[0]);
        } else {
            out = av_rule_values(r->data.function.args[1]);
            if (out && scalar_ok && out->data.function.arg_count == 1) {
                Expr* v = expr_copy(out->data.function.args[0]);
                expr_free(out);
                out = v;
            }
        }
    }
    expr_free(r);
    return out;
}

/* ------------------------------------------------------------------ *
 *  FindArgMin, FindMinValue, FindArgMax, FindMaxValue                 *
 * ------------------------------------------------------------------ */

/* Run FindMinimum (maximize false) or FindMaximum on a copy of `res` under
 * `name` and return `part`.  The arity layer has already checked the count
 * (two or more positional arguments) and the option names. */
static Expr* av_find(Expr* res, const char* name, bool maximize, AvPart part) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count < 2)
        return NULL;
    Expr* call = av_copy_call(res);
    Expr* r = maximize ? findmax_driver_named(call, name)
                       : findmin_driver_named(call, name);
    expr_free(call);
    return av_extract(r, part, false);
}

static Expr* builtin_findargmin(Expr* res)   { return av_find(res, "FindArgMin",   false, AV_ARG);   }
static Expr* builtin_findminvalue(Expr* res) { return av_find(res, "FindMinValue", false, AV_VALUE); }
static Expr* builtin_findargmax(Expr* res)   { return av_find(res, "FindArgMax",   true,  AV_ARG);   }
static Expr* builtin_findmaxvalue(Expr* res) { return av_find(res, "FindMaxValue", true,  AV_VALUE); }

/* ------------------------------------------------------------------ *
 *  NArgMin, NMinValue, NArgMax, NMaxValue                             *
 * ------------------------------------------------------------------ */

/* {f, c1, ...}: the objective with the constraint `cons` appended (a List of
 * constraints is spliced, {f, c1, c2} meaning f subject to c1 && c2).  Owned. */
static Expr* av_objective_with(const Expr* f, const Expr* cons) {
    size_t m = av_is_head(cons, SYM_List) ? cons->data.function.arg_count : 1;
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (m + 1));
    a[0] = expr_copy((Expr*)f);
    if (av_is_head(cons, SYM_List)) {
        for (size_t i = 0; i < m; i++) a[i + 1] = expr_copy(cons->data.function.args[i]);
    } else {
        a[1] = expr_copy((Expr*)cons);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, m + 1);
    free(a);
    return out;
}

/* Run NMinimize (maximize false) or NMaximize under `name` and return `part`.
 * NArgMin[f, vars, opts] is NMinimize[f, vars, opts]; the three-argument form
 * NArgMin[f, cons, vars, opts] is NMinimize[{f, cons}, vars, opts].  The arity
 * layer has checked the count (2 or 3 positional arguments) and the option
 * names.  The arguments arrive evaluated (the heads are not HoldAll). */
static Expr* av_nopt(Expr* res, const char* name, bool maximize, AvPart part) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count < 2)
        return NULL;
    size_t n = res->data.function.arg_count;
    /* {a, b} == {c, d} is read as a == c && b == d (issue #161), in the
     * objective and, in the three-argument form, in the constraints. */
    { Expr* te = equation_lists_call(res, 0, false); if (te) return te; }
    bool three = n >= 3 && !av_is_option(res->data.function.args[2]);
    if (three) {
        Expr* te = equation_lists_call(res, 1, false);
        if (te) return te;
    }

    Expr* call;
    const Expr* vars;
    if (three) {
        const Expr* f = res->data.function.args[0];
        if (av_is_head(f, SYM_List)) {
            /* {f, cons} already carries constraints: a third positional
             * argument is not an option (the reference's ::nonopt). */
            char* bs = expr_to_string(res->data.function.args[2]);
            char* cs = expr_to_string(res);
            mth_message(name, "nonopt",
                        "Options expected (instead of %s) beyond position 2 in %s. "
                        "An option must be a rule or a list of rules.",
                        bs ? bs : "", cs ? cs : "");
            free(bs); free(cs);
            return NULL;
        }
        vars = res->data.function.args[2];
        Expr** a = (Expr**)malloc(sizeof(Expr*) * (n - 1));
        a[0] = av_objective_with(f, res->data.function.args[1]);
        a[1] = expr_copy((Expr*)vars);
        for (size_t i = 3; i < n; i++) a[i - 1] = expr_copy(res->data.function.args[i]);
        call = expr_new_function(expr_copy(res->data.function.head), a, n - 1);
        free(a);
    } else {
        vars = res->data.function.args[1];
        call = av_copy_call(res);
    }
    /* A single variable (x, x \[Element] dom) gives the bare value; a list of
     * variables gives a list (NArgMin[f, {x}] = {2.}). */
    bool scalar_ok = !av_is_head(vars, SYM_List);
    Expr* r = maximize ? nm_maximize_driver(call, name)
                       : nm_minimize_driver(call, name);
    expr_free(call);
    return av_extract(r, part, scalar_ok);
}

static Expr* builtin_nargmin(Expr* res)   { return av_nopt(res, "NArgMin",   false, AV_ARG);   }
static Expr* builtin_nminvalue(Expr* res) { return av_nopt(res, "NMinValue", false, AV_VALUE); }
static Expr* builtin_nargmax(Expr* res)   { return av_nopt(res, "NArgMax",   true,  AV_ARG);   }
static Expr* builtin_nmaxvalue(Expr* res) { return av_nopt(res, "NMaxValue", true,  AV_VALUE); }

/* ------------------------------------------------------------------ *
 *  Registration                                                       *
 * ------------------------------------------------------------------ */

static Expr* av_rule(const char* lhs, const char* rhs, bool delayed) {
    Expr* a[2];
    a[0] = expr_new_symbol(lhs);
    a[1] = expr_new_symbol(rhs);
    return expr_new_function(expr_new_symbol(delayed ? SYM_RuleDelayed : SYM_Rule), a, 2);
}

/* Options[FindArgMin] etc.: the reference's list, in its (alphabetical)
 * order.  find: the local heads (which add Compiled, Gradient and
 * PerformanceGoal). */
static Expr* av_options(bool find) {
    Expr* a[10];
    size_t k = 0;
    a[k++] = av_rule(SYM_AccuracyGoal, SYM_Automatic, false);
    if (find) a[k++] = av_rule(SYM_Compiled, SYM_Automatic, false);
    a[k++] = av_rule(SYM_EvaluationMonitor, SYM_None, false);
    if (find) a[k++] = av_rule(SYM_Gradient, SYM_Automatic, false);
    a[k++] = av_rule(SYM_MaxIterations, SYM_Automatic, false);
    a[k++] = av_rule(SYM_Method, SYM_Automatic, false);
    if (find) a[k++] = av_rule(SYM_PerformanceGoal, "$PerformanceGoal", true);
    a[k++] = av_rule(SYM_PrecisionGoal, SYM_Automatic, false);
    a[k++] = av_rule(SYM_StepMonitor, SYM_None, false);
    a[k++] = av_rule(SYM_WorkingPrecision, SYM_MachinePrecision, false);
    return expr_new_function(expr_new_symbol(SYM_List), a, k);
}

typedef struct {
    const char* name;
    BuiltinFunc fn;
    bool find;          /* local (HoldAll, 2+ args) vs global (2 or 3 args) */
    const char* doc;
} AvHead;

void findmin_argvalue_init(void) {
    static const AvHead heads[] = {
        { "FindArgMin", builtin_findargmin, true,
          "FindArgMin[f, {x, x0}] gives the position {x*} of a local minimum of f found "
          "from x = x0; FindArgMin[f, {{x, x0}, {y, y0}, ...}] the list {x*, y*, ...}; "
          "FindArgMin[{f, cons}, vars] subject to constraints.  The position part of "
          "FindMinimum[...], always a list, taking the same variable specifications and "
          "options; messages carry FindArgMin." },
        { "FindMinValue", builtin_findminvalue, true,
          "FindMinValue[f, {x, x0}] gives the value of f at a local minimum found from "
          "x = x0; FindMinValue[{f, cons}, vars] subject to constraints.  The value part "
          "of FindMinimum[...], taking the same variable specifications and options." },
        { "FindArgMax", builtin_findargmax, true,
          "FindArgMax[f, {x, x0}] gives the position {x*} of a local maximum of f found "
          "from x = x0; FindArgMax[f, {{x, x0}, {y, y0}, ...}] the list {x*, y*, ...}; "
          "FindArgMax[{f, cons}, vars] subject to constraints.  The position part of "
          "FindMaximum[...], always a list, taking the same variable specifications and "
          "options." },
        { "FindMaxValue", builtin_findmaxvalue, true,
          "FindMaxValue[f, {x, x0}] gives the value of f at a local maximum found from "
          "x = x0; FindMaxValue[{f, cons}, vars] subject to constraints.  The value part "
          "of FindMaximum[...], taking the same variable specifications and options." },
        { "NArgMin", builtin_nargmin, false,
          "NArgMin[f, x] gives a position x* at which f is (numerically) globally "
          "minimised; NArgMin[f, {x, y, ...}] the list {x*, y*, ...}; NArgMin[{f, cons}, "
          "vars] or NArgMin[f, cons, vars] subject to constraints (x \\[Element] Integers "
          "for an integer variable).  The position part of NMinimize[...], with the same "
          "options; a scalar for a single variable, Indeterminate (with ::nsol or ::ubnd) "
          "when there is no minimum." },
        { "NMinValue", builtin_nminvalue, false,
          "NMinValue[f, x] gives the (numerical) global minimum value of f over x; "
          "NMinValue[f, {x, y, ...}], NMinValue[{f, cons}, vars] or NMinValue[f, cons, vars] "
          "over several variables or subject to constraints.  The value part of "
          "NMinimize[...], with the same options; Infinity when the constraints cannot be "
          "met (::nsol), -Infinity when f is unbounded below (::ubnd)." },
        { "NArgMax", builtin_nargmax, false,
          "NArgMax[f, x] gives a position x* at which f is (numerically) globally "
          "maximised; NArgMax[f, {x, y, ...}] the list {x*, y*, ...}; NArgMax[{f, cons}, "
          "vars] or NArgMax[f, cons, vars] subject to constraints.  The position part of "
          "NMaximize[...], with the same options; a scalar for a single variable, "
          "Indeterminate (with ::nsol or ::ubnd) when there is no maximum." },
        { "NMaxValue", builtin_nmaxvalue, false,
          "NMaxValue[f, x] gives the (numerical) global maximum value of f over x; "
          "NMaxValue[f, {x, y, ...}], NMaxValue[{f, cons}, vars] or NMaxValue[f, cons, vars] "
          "over several variables or subject to constraints.  The value part of "
          "NMaximize[...], with the same options; -Infinity when the constraints cannot be "
          "met (::nsol), Infinity when f is unbounded above (::ubnd)." },
    };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        const AvHead* h = &heads[i];
        symtab_add_builtin(h->name, h->fn);
        /* FindArgMin & co. are HoldAll like FindMinimum ({x, x0} must not
         * evaluate); NArgMin & co. are only Protected, like NMinimize. */
        symtab_get_def(h->name)->attributes |=
            h->find ? (ATTR_HOLDALL | ATTR_PROTECTED) : ATTR_PROTECTED;
        symtab_set_docstring(h->name, h->doc);
        symtab_set_options(h->name, av_options(h->find));
        /* Positional count (FindArgMin::argm/argmu, NArgMin::argt/argtu,
         * ::nonopt) and option names (::optx) from index 2 on. */
        symtab_set_arity_opts(h->name, 2, h->find ? -1 : 3, 2);
    }
}
