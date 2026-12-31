/*
 * iter.c -- Iteration built-ins for Mathilda.
 *
 * This module implements Mathematica-style imperative iteration primitives
 * that sit outside the rule/pattern-based evaluation model:
 *
 *   Do[expr, spec...]            -- counted / iterator-driven loop
 *   For[start, test, incr, body] -- C-style three-part loop
 *   While[test, body]            -- pre-test loop
 *
 * All three have the HoldAll attribute so that their argument expressions
 * (iterator specs, test expressions, bodies) are re-evaluated on every
 * iteration rather than once at call time.
 *
 * Control-flow semantics (shared by all loops in this file):
 *
 *   Return[val]    -- exits the loop; the value val is returned as the
 *                     result of the loop expression.
 *   Break[]        -- exits the loop; the loop yields Null.
 *   Continue[]     -- aborts the current iteration and proceeds with the
 *                     next one (skipping any remaining body for Do/While,
 *                     or proceeding to the increment step for For).
 *   Throw[...],
 *   Abort[],
 *   Quit[]         -- propagate unchanged to the enclosing handler.
 *
 * These head names are detected by inspecting the expression returned
 * from evaluate() on the body; CompoundExpression already bubbles them
 * up unchanged so that `Body1; Body2; Break[]; Body3` short-circuits on
 * Break[] as expected.
 *
 * Memory-ownership contract (see SPEC.md section 4):
 *   Each builtin_* function receives ownership of its input `res` from
 *   the evaluator but MUST NOT free it -- the evaluator is the actual
 *   owner of the argument tree. Every Expr* allocated internally here
 *   (including copies made when restoring iterator variable bindings)
 *   is freed on every exit path, including error returns and control-
 *   flow short-circuits.
 */

#include "modular.h"
#include "linkedlist.h"
#include "iter.h"
#include "quit.h"   /* mth_quit_requested */
#include "term/term_progress.h"   /* the REPL spinner's loop progress */
#include "message.h"
#include "print.h"
#include "attr.h"
#include "sparse/sparse.h"   /* {i, s}: iterate a SparseArray */
#include "symtab.h"
#include "eval.h"
#include "core.h"
#include "common.h"
#include "arithmetic.h"
#include "sym_names.h"
#include "assoc.h"
#include "ndarray.h"
#include "checked_int.h"
#include "numloop.h"
#include "compile/autocompile.h"   /* whole loops over a global LinkedList */
#include "numeric.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>

/*
 * ============================================================================
 *  Shared iterator-spec helpers (see iter.h for the contract)
 * ============================================================================
 */

void iter_spec_free(IterSpec* s) {
    if (!s) return;
    if (s->var)  expr_free(s->var);
    if (s->imin) expr_free(s->imin);
    if (s->imax) expr_free(s->imax);
    if (s->di)   expr_free(s->di);
    if (s->list) expr_free(s->list);
    if (s->ll) ll_release(s->ll);
    memset(s, 0, sizeof(*s));
}

static bool is_list_expr(const Expr* e) {
    return e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* An explicit number: the bound forms the range machinery reads without
 * numericalising anything (Integer, BigInt, Real, Rational). */
static bool iter_is_explicit_number(const Expr* e) {
    int64_t n, d;
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT
        || e->type == EXPR_REAL || is_rational((Expr*)e, &n, &d);
}

bool iter_real_value(const Expr* e, double* out) {
    int64_t n, d;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real; return true; }
    if (is_rational((Expr*)e, &n, &d)) { *out = (double)n / d; return true; }
    /* A NumericQ bound (Pi, 2 Pi, Sqrt[2], a BigInt, an MPFR number) has a
     * machine value; a free symbol numericalises to itself and is refused. */
    Expr* approx = numericalize(e, numeric_machine_spec());
    if (!approx) return false;
    bool ok = false;
    if (approx->type == EXPR_REAL) { *out = approx->data.real; ok = true; }
    else if (approx->type == EXPR_INTEGER) { *out = (double)approx->data.integer; ok = true; }
    else if (is_rational(approx, &n, &d)) { *out = (double)n / d; ok = true; }
    expr_free(approx);
    return ok && isfinite(*out);
}

/* exact_lattice: the caller is an iterator (Table, Do, Sum, Product), not
 * Range.  An iterator with an exact start and step and only the bound
 * inexact ({i, 1, 3.5}) is an EXACT lattice: it starts at the exact imin and
 * steps by the exact di, the bound only says where to stop, so the bound is
 * replaced by the last exact point (3) and the loop runs on exact values
 * (Table[i, {i, 1, 3.5}] is {1, 2, 3}).  Range is different: any inexact
 * argument makes every element inexact (Range[5.] is {1., ..., 5.}). */
static bool normalize_bounds_impl(const Expr* imin, Expr** imax, const Expr* di,
                                  bool exact_lattice) {
    if (!imin || !imax || !*imax || !di) return false;
    bool inexact_bound_only = exact_lattice && (*imax)->type == EXPR_REAL
        && imin->type != EXPR_REAL && di->type != EXPR_REAL
        && iter_is_explicit_number(imin) && iter_is_explicit_number(di);
    if (!inexact_bound_only && iter_is_explicit_number(imin)
        && iter_is_explicit_number(*imax) && iter_is_explicit_number(di)) return false;
    double lo, hi, st;
    if (!iter_real_value(imin, &lo) || !iter_real_value(*imax, &hi)
        || !iter_real_value(di, &st) || st == 0.0) return false;

    /* n = Floor[(imax - imin)/di], exactly when the ratio is exact (2 Pi over
     * Pi/2 is the Integer 4), otherwise from its machine value with a
     * relative slack so a ratio that is an integer up to rounding -- Log[8]/Log[2]
     * -- still counts its last point. */
    Expr* neg[2]  = { expr_new_integer(-1), expr_copy((Expr*)imin) };
    Expr* span[2] = { expr_copy(*imax), expr_new_function(expr_new_symbol(SYM_Times), neg, 2) };
    Expr* inv[2]  = { expr_copy((Expr*)di), expr_new_integer(-1) };
    Expr* quo[2]  = { expr_new_function(expr_new_symbol(SYM_Plus), span, 2),
                      expr_new_function(expr_new_symbol(SYM_Power), inv, 2) };
    Expr* ratio = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), quo, 2));
    if (!ratio) return false;
    int64_t num, den;
    double r;
    int64_t n;
    bool ok = true;
    if (ratio->type == EXPR_INTEGER) {
        n = ratio->data.integer;
    } else if (ratio->type != EXPR_REAL && is_rational(ratio, &num, &den)) {
        n = num / den;
        if ((num % den != 0) && ((num < 0) != (den < 0))) n--;   /* floor */
    } else if (iter_real_value(ratio, &r) && fabs(r) < 9.0e15) {
        /* an explicit inexact bound gets the real loop's own slack
         * (iter_real_slack), not the wider one a symbolic bound needs */
        double rel = inexact_bound_only ? 1e-14 : 1e-12;
        n = (int64_t)floor(r + rel * (fabs(r) > 1.0 ? fabs(r) : 1.0));
    } else {
        ok = false;
    }
    expr_free(ratio);
    if (!ok) return false;
    if (n < 0) n = -1;          /* empty range: one step before imin */

    Expr* step[2] = { expr_new_integer(n), expr_copy((Expr*)di) };
    Expr* last[2] = { expr_copy((Expr*)imin), expr_new_function(expr_new_symbol(SYM_Times), step, 2) };
    Expr* hi_e = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), last, 2));
    if (!hi_e) return false;
    expr_free(*imax);
    *imax = hi_e;
    return true;
}

bool iter_normalize_bounds(const Expr* imin, Expr** imax, const Expr* di) {
    return normalize_bounds_impl(imin, imax, di, false);
}

Expr* iter_symbolic_lattice(const Expr* imin, const Expr* imax, const Expr* di, int64_t cap) {
    if (!imin || !imax || !di) return NULL;
    double lo, hi, st;
    /* All numeric: the ordinary (normalised) range path owns it. */
    if (iter_real_value(imin, &lo) && iter_real_value(imax, &hi) && iter_real_value(di, &st))
        return NULL;
    Expr* neg[2]  = { expr_new_integer(-1), expr_copy((Expr*)imin) };
    Expr* span[2] = { expr_copy((Expr*)imax), expr_new_function(expr_new_symbol(SYM_Times), neg, 2) };
    Expr* inv[2]  = { expr_copy((Expr*)di), expr_new_integer(-1) };
    Expr* quo[2]  = { expr_new_function(expr_new_symbol(SYM_Plus), span, 2),
                      expr_new_function(expr_new_symbol(SYM_Power), inv, 2) };
    Expr* ratio = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), quo, 2));
    if (!ratio) return NULL;
    int64_t num, den, n;
    bool ok = true;
    if (ratio->type == EXPR_INTEGER) {
        n = ratio->data.integer;
    } else if (ratio->type == EXPR_REAL) {
        double r = ratio->data.real;
        if (isfinite(r) && fabs(r) < 9.0e15) n = (int64_t)floor(r); else ok = false;
    } else if (is_rational(ratio, &num, &den)) {
        n = num / den;
        if ((num % den != 0) && ((num < 0) != (den < 0))) n--;   /* floor */
    } else {
        ok = false;
    }
    expr_free(ratio);
    if (!ok) return NULL;
    if (n < 0) return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    if (n >= cap) return NULL;
    size_t count = (size_t)n + 1;
    Expr** pts = malloc(sizeof(Expr*) * count);
    if (!pts) return NULL;
    for (size_t k = 0; k < count; k++) {
        Expr* t[2] = { expr_new_integer((int64_t)k), expr_copy((Expr*)di) };
        Expr* p[2] = { expr_copy((Expr*)imin), expr_new_function(expr_new_symbol(SYM_Times), t, 2) };
        pts[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), p, 2));
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), pts, count);
    free(pts);
    return out;
}

bool iter_expr_mentions_symbol(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (iter_expr_mentions_symbol(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (iter_expr_mentions_symbol(e->data.function.args[i], name)) return true;
    return false;
}

IterCountKind iter_count_spec_for_sum(const Expr* spec, const IterSpec* s,
                                      const char* head, const char* dummy_name,
                                      Expr** out) {
    *out = NULL;
    if (!spec || !is_list_expr((Expr*)spec) || spec->data.function.arg_count != 1
        || s->kind != ITER_KIND_COUNT || !s->imax)
        return ITER_COUNT_DECLINE;
    const Expr* c = s->imax;
    double v;
    if (iter_real_value(c, &v)) {
        Expr* parts[3] = { expr_new_symbol(dummy_name), expr_new_integer(1),
                           expr_copy((Expr*)c) };
        *out = expr_new_function(expr_new_symbol(SYM_List), parts, 3);
        return ITER_COUNT_RANGE;
    }
    if (c->type == EXPR_SYMBOL) {
        SymbolDef* def = symtab_lookup(c->data.symbol.name);
        if (!def || !(def->attributes & ATTR_PROTECTED)) {
            *out = expr_copy((Expr*)c);
            return ITER_COUNT_INDEFINITE;
        }
    }
    char* cs = expr_to_string((Expr*)c);
    if (c->type == EXPR_FUNCTION && head_is(c, SYM_Complex))
        mth_message(head, "iterb", "Iterator {%s} does not have appropriate bounds.", cs ? cs : "");
    else
        mth_message(head, "vloc", "The variable %s cannot be localized so that it can be "
                    "assigned to numerical values.", cs ? cs : "");
    free(cs);
    return ITER_COUNT_DECLINE;
}

Expr* iter_numeric_count_specs(const Expr* call, size_t pos_end, const char* head,
                               const char* dummy_prefix, bool* declined) {
    *declined = false;
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    size_t argc = call->data.function.arg_count;
    if (pos_end > argc) pos_end = argc;
    bool any = false;
    for (size_t i = 1; i < pos_end; i++) {
        const Expr* a = call->data.function.args[i];
        if (is_list_expr((Expr*)a) && a->data.function.arg_count == 1) { any = true; break; }
    }
    if (!any) return NULL;

    Expr** args = (Expr**)malloc(sizeof(Expr*) * (argc ? argc : 1));
    for (size_t i = 0; i < argc; i++) {
        const Expr* a = call->data.function.args[i];
        if (i >= 1 && i < pos_end && is_list_expr((Expr*)a) && a->data.function.arg_count == 1) {
            Expr* c = evaluate(a->data.function.args[0]);
            double v;
            if (c && iter_real_value(c, &v)) {
                char name[96];
                snprintf(name, sizeof(name), "%s%zu", dummy_prefix, i);
                /* Floor[c] terms, as Sum[f, {c}] takes ({Pi} is 3): the
                 * numeric engines want an integer span. */
                Expr* fl = eval_and_free(expr_new_function(expr_new_symbol(SYM_Floor),
                                                           (Expr*[]){ c }, 1));
                Expr* parts[3] = { expr_new_symbol(name), expr_new_integer(1), fl };
                args[i] = expr_new_function(expr_new_symbol(SYM_List), parts, 3);
                continue;
            }
            char* cs = c ? expr_to_string(c) : NULL;
            mth_message(head, "itraw", "Raw object %s cannot be used as an iterator.",
                        cs ? cs : "");
            free(cs);
            if (c) expr_free(c);
            for (size_t j = 0; j < i; j++) expr_free(args[j]);
            free(args);
            *declined = true;
            return NULL;
        }
        args[i] = expr_copy((Expr*)a);
    }
    Expr* out = expr_new_function(expr_copy(call->data.function.head), args, argc);
    free(args);
    return out;
}

/* Set by iter_spec_parse_lattice while it parses: Table, Do, Sum and Product
 * accept an indexed iterator variable (v[1], ll[k]); the plotters do not. */
static bool g_iter_allow_indexed = false;

bool iter_var_is_indexed(const Expr* v) {
    return v && v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
           v->data.function.head->data.symbol.name != SYM_List;
}

bool iter_spec_parse(Expr* spec, IterSpec* out) {
    memset(out, 0, sizeof(*out));
    out->kind = ITER_KIND_COUNT;

    if (is_list_expr(spec)) {
        size_t len = spec->data.function.arg_count;
        if (len == 1) {
            /* {n} -- repeat count only */
            out->imax = evaluate(spec->data.function.args[0]);
            return true;
        }
        if (len < 2) return false;             /* {} -- malformed */

        /* {i, ...} -- first arg must be the iterator symbol, or for the
         * discrete iterators an indexed variable v[k] (Table[v[1], {v[1], 3}]
         * binds v[1] = 1, 2, 3 as a DownValue, restored afterwards). */
        Expr* v = spec->data.function.args[0];
        if (v->type != EXPR_SYMBOL && !(g_iter_allow_indexed && iter_var_is_indexed(v)))
            return false;
        out->var = expr_copy(v);

        if (len == 2) {
            /* {i, bound}: list iteration if bound is a List, else {i,1,imax}. */
            Expr* bound = evaluate(spec->data.function.args[1]);
            /* A packed list or visible NDArray is an EXPR_NDARRAY, which
             * is_list_expr does not recognise. Left as-is it would be misrouted
             * as a numeric range bound (imax) -- Do/Table then decline, and
             * Sum/Product silently thread a range over the buffer. Materialise
             * it to a nested List so it iterates element-wise, exactly as the
             * equivalent literal or Range would. This is the single fix point
             * for Do, Table, Sum, Product and every graphics plotter, all of
             * which share iter_spec_parse. The bound is produced by the
             * evaluate() above, after the eval-time transparency gate has run,
             * so nothing else materialises it. */
            if (is_ndarray(bound)) {
                Expr* plain = ndarray_to_nested_list(bound);
                expr_free(bound);
                bound = plain;
            }
            /* A SparseArray iterates over its level-1 parts in order -- a
             * vector's elements (background included), a matrix's sparse
             * rows -- exactly as its Normal would. Too long a vector is
             * refused (SparseArray::dense) and the spec is malformed. */
            if (bound->type == EXPR_SPARSE) {
                bool refused = false;
                Expr* parts = sp_gate_rows(bound, &refused);
                expr_free(bound);
                if (!parts) { iter_spec_free(out); return false; }
                bound = parts;
            }
            /* A LinkedList bound, for the discrete iterators: its values are
             * read from the slots of a snapshot (the body may change the
             * list; the loop runs over the values it had, as over a List). */
            if (bound->type == EXPR_LINKEDLIST && g_iter_allow_indexed) {
                out->kind = ITER_KIND_LIST;
                out->ll = ll_copy(bound->data.llist);
                expr_free(bound);
                return true;
            }
            if (is_list_expr(bound)) {
                out->kind = ITER_KIND_LIST;
                out->list = bound;
            } else if (is_association(bound)) {
                /* {i, assoc}: iterate over the association's values. */
                out->kind = ITER_KIND_LIST;
                out->list = assoc_values_list(bound);
                expr_free(bound);
            } else {
                out->kind = ITER_KIND_RANGE;
                out->imin = expr_new_integer(1);
                out->imax = bound;
                out->di   = expr_new_integer(1);
            }
            return true;
        }
        if (len == 3) {
            out->kind = ITER_KIND_RANGE;
            out->imin = evaluate(spec->data.function.args[1]);
            out->imax = evaluate(spec->data.function.args[2]);
            out->di   = expr_new_integer(1);
            return true;
        }
        if (len == 4) {
            out->kind = ITER_KIND_RANGE;
            out->imin = evaluate(spec->data.function.args[1]);
            out->imax = evaluate(spec->data.function.args[2]);
            out->di   = evaluate(spec->data.function.args[3]);
            return true;
        }
        /* len >= 5 -- malformed; free the var copy already taken. */
        iter_spec_free(out);
        return false;
    }

    /* Bare count: f[..., n] */
    out->imax = evaluate(spec);
    return true;
}

int64_t iter_list_length(const IterSpec* s) {
    if (s->ll) return ll_length(s->ll);
    return s->list ? (int64_t)s->list->data.function.arg_count : 0;
}

Expr* iter_list_element(const IterSpec* s, int64_t i, bool* owned) {
    if (s->ll) return ll_elem_view(s->ll, i, owned);
    *owned = false;
    return s->list->data.function.args[i];
}

bool iter_spec_parse_lattice(Expr* spec, IterSpec* out) {
    g_iter_allow_indexed = true;
    bool ok = iter_spec_parse(spec, out);
    g_iter_allow_indexed = false;
    if (!ok) return false;
    if (out->kind == ITER_KIND_RANGE)
        normalize_bounds_impl(out->imin, &out->imax, out->di, true);
    return true;
}

bool iter_spec_symbolic_range_to_list(IterSpec* s) {
    if (s->kind != ITER_KIND_RANGE || !s->imin || !s->imax || !s->di) return false;
    /* n = (imax - imin)/di must be an explicit number for the lattice to be
     * finite and known: {i, a, a + 2} has n = 2 whatever a is. */
    Expr* neg[2]  = { expr_new_integer(-1), expr_copy(s->imin) };
    Expr* span[2] = { expr_copy(s->imax), expr_new_function(expr_new_symbol(SYM_Times), neg, 2) };
    Expr* inv[2]  = { expr_copy(s->di), expr_new_integer(-1) };
    Expr* quo[2]  = { expr_new_function(expr_new_symbol(SYM_Plus), span, 2),
                      expr_new_function(expr_new_symbol(SYM_Power), inv, 2) };
    Expr* ratio = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), quo, 2));
    if (!ratio) return false;
    double r;
    bool ok = iter_is_explicit_number(ratio) && iter_real_value(ratio, &r);
    expr_free(ratio);
    if (!ok || !(r < 1.0e7)) return false;   /* unknown, or too long to list */
    int64_t n = r < 0 ? -1 : (int64_t)floor(r + 1e-12 * (r > 1.0 ? r : 1.0));
    size_t cnt = (size_t)(n + 1);
    Expr** vals = malloc((cnt ? cnt : 1) * sizeof(Expr*));
    if (!vals) return false;
    for (size_t k = 0; k < cnt; k++) {
        Expr* step[2] = { expr_new_integer((int64_t)k), expr_copy(s->di) };
        Expr* pt[2] = { expr_copy(s->imin), expr_new_function(expr_new_symbol(SYM_Times), step, 2) };
        vals[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), pt, 2));
        if (!vals[k]) vals[k] = expr_new_symbol(SYM_Null);
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), vals, cnt);
    free(vals);
    expr_free(s->imin); expr_free(s->imax); expr_free(s->di);
    s->imin = s->imax = s->di = NULL;
    s->kind = ITER_KIND_LIST;
    s->list = list;
    return true;
}

Expr* iter_spec_take_unwind(IterSpec* s) {
    Expr** slots[4] = { &s->imin, &s->imax, &s->di, &s->list };
    for (int k = 0; k < 4; k++) {
        Expr* v = *slots[k];
        if (v && eval_is_inflight_unwind(v)) { *slots[k] = NULL; return v; }
    }
    return NULL;
}

bool iter_spec_resolve_numeric(const IterSpec* s, bool allow_inf,
                               double* min_val, double* max_val,
                               double* di_val, bool* is_real, bool* is_inf) {
    *min_val = 0; *max_val = 0; *di_val = 0;
    *is_real = false; *is_inf = false;

    if (s->kind == ITER_KIND_COUNT) {
        if (allow_inf && s->imax->type == EXPR_SYMBOL
                      && s->imax->data.symbol.name == SYM_Infinity) {
            *is_inf = true;
            return true;
        }
        if (s->imax->type != EXPR_INTEGER) return false;
        *max_val = (double)s->imax->data.integer;
        return true;
    }
    if (s->kind != ITER_KIND_RANGE) return false;

    if (allow_inf && s->imax->type == EXPR_SYMBOL
                  && s->imax->data.symbol.name == SYM_Infinity) {
        *is_inf = true;
    }
    if (s->imin->type == EXPR_REAL || s->imax->type == EXPR_REAL
                                   || s->di->type   == EXPR_REAL) {
        *is_real = true;
    }

    /* Explicit numbers are read directly; a NumericQ bound (Pi, 2 Pi, a
     * BigInt) through its machine value. Every caller parsed the spec with
     * iter_spec_parse_lattice, which has already normalised a range with such
     * a bound (iter_normalize_bounds). */
    if (!iter_real_value(s->imin, min_val)) return false;
    if (!*is_inf && !iter_real_value(s->imax, max_val)) return false;
    if (!iter_real_value(s->di, di_val)) return false;

    if (*di_val == 0) return false;        /* zero step never terminates */

    /* A normalised symbolic bound IS the last point of the lattice imin + k di,
     * so any running value within half a step of it is that point. Widening
     * the double bound by half a step keeps the loops' accumulated `val += di`
     * from dropping the last element to rounding over a long symbolic range
     * (Table[x, {x, 0, 100 Pi, Pi}]), where the fixed 1e-14 slack would not. */
    if (!*is_inf && !iter_is_explicit_number(s->imax)) *max_val += 0.5 * *di_val;
    return true;
}

/* curr + step for a machine-numeric iterator, without going through the
 * evaluator.
 *
 * A range loop advanced its iterator by building Plus[curr, step] and calling
 * evaluate() on it -- three Expr allocations and a full evaluator dispatch per
 * step, to compute i+1. Isolated measurement on `Do[Null, {i, 200000}]`:
 * 0.0251 s with the evaluator, 0.0034 s with the add below. 7.3x of the whole
 * loop, and the same cost is paid by Table, Sum and Product.
 *
 * Declines (NULL) for BigInt, Rational, MPFR or a symbolic step, so those keep
 * the evaluator path and bit-identical values. An integer sum that would
 * overflow also declines, leaving BigInt promotion to that path. */
Expr* iter_step_add(const Expr* curr, const Expr* step) {
    if (curr->type == EXPR_INTEGER && step->type == EXPR_INTEGER) {
        int64_t sum;
        /* ci_add_i64 returns TRUE on overflow (it is __builtin_add_overflow),
         * so a true result is the decline. */
        if (ci_add_i64(curr->data.integer, step->data.integer, &sum)) return NULL;
        return expr_new_integer(sum);
    }
    if (curr->type == EXPR_REAL && step->type == EXPR_REAL)
        return expr_new_real(curr->data.real + step->data.real);
    return NULL;
}

/* Slow path of iter_range_continue (declared inline in iter.h): a BigInt is
 * involved, so compare with GMP. curr_e overflowed int64 on the last advance, or
 * a bound is itself big; either way this is only reached at the 2^63 boundary,
 * so the per-step mpz alloc/compare never touches a normal loop. The int64 fast
 * path, the real double path, and the is_inf short-circuit all stay inline. */
bool iter_range_continue_bigint(const Expr* curr_e, const Expr* imax_e, double di_val) {
    mpz_t a, b;
    mpz_init(a); mpz_init(b);
    expr_to_mpz(curr_e, a);
    expr_to_mpz(imax_e, b);
    int c = mpz_cmp(a, b);
    mpz_clears(a, b, NULL);
    return (di_val > 0) ? (c <= 0) : (c >= 0);
}

IterShadow iter_spec_shadow(Expr* var) {
    /* A binding frame (modular.c), so a TimeConstrained timeout that jumps
     * over iter_spec_restore still puts the variable back. */
    return mth_bind_push(var, 0);
}

void iter_bind(Expr* var, Expr* value) {
    if (iter_var_is_indexed(var))
        symtab_add_down_value_as(var->data.function.head->data.symbol.name, var, value, false);
    else {
        /* the node's cached definition: no name hash per iteration */
        SymbolDef* d = var->data.symbol.def;
        if (!d) { d = symtab_get_def(var->data.symbol.name); var->data.symbol.def = d; }
        symtab_add_own_value_def(d, var, value);
    }
}

void iter_spec_restore(Expr* var, IterShadow token) {
    bool had = mth_bind_pop(token);
    /* Giving a symbol its outer value back is a binding, written directly:
     * bump so no fixed point stamped while it was unbound is reused.  (An
     * indexed variable's DownValue is re-added through symtab, which bumps.) */
    if (had && var && var->type == EXPR_SYMBOL)
        eval_clock_bump_binding(symtab_get_def(var->data.symbol.name));
}

/*
 * is_flow_control_head
 *
 * Returns the head-name string if `e` is a function of the form
 * Return[...], Break[], Continue[], Throw[...], Abort[], or Quit[] --
 * i.e. an expression that must abort the current iteration. Returns
 * NULL otherwise. The returned pointer aliases memory owned by `e`
 * and must not be freed by the caller.
 */
static const char* is_flow_control_head(Expr* e) {
    if (e->type != EXPR_FUNCTION) return NULL;
    if (e->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Return ||
        h == SYM_Break ||
        h == SYM_Continue ||
        h == SYM_Throw ||
        h == SYM_Abort) {
        return h;
    }
    /* Quit[...] is a sentinel only once it took effect: a rejected Quit["a"]
     * (Quit::intm) stays an inert expression, and evaluation goes on. */
    if (h == SYM_Quit && mth_quit_requested()) return h;
    /* Goto[tag] is the in-flight jump: the loop stops and hands it to the
     * CompoundExpression around the loop, which looks for Label[tag]. */
    if (h == SYM_Goto && eval_is_inflight_goto(e)) return h;
    return NULL;
}

/*
 * IterFlowAction / iter_flow_classify
 *
 * Single decision point for "what should this Do/For/While step do
 * with the value just produced by evaluate(body)?". Wraps:
 *
 *   - eval_classify_return  -- handles Return[], Return[v], Return[v,h]
 *                              including the 2-arg targeted form.
 *   - is_flow_control_head  -- handles Break, Continue, Throw, Abort, Quit.
 *
 * The Return classifier runs first so that Return[v,h] for h !=
 * boundary_head propagates correctly past the loop.
 *
 *   ITER_FLOW_NONE        -- the value is a normal expression. Caller
 *                              should free eval_expr and continue
 *                              iterating.
 *   ITER_FLOW_BREAK       -- Break[]. Caller frees eval_expr and breaks
 *                              out of its loop; the loop yields Null.
 *   ITER_FLOW_CONTINUE    -- Continue[]. Caller frees eval_expr and
 *                              jumps to the next iteration (Do
 *                              arithmetic-progression must still
 *                              advance its counter before looping).
 *   ITER_FLOW_RETURN_VAL  -- Return targeted at this loop. *value_out
 *                              is set to the caller-owned payload
 *                              (Null for Return[], expr_copy of args[0]
 *                              otherwise). Caller stores it as
 *                              returned_val, frees eval_expr, breaks.
 *   ITER_FLOW_PROPAGATE   -- Throw/Abort/Quit, OR Return[v,h] whose
 *                              target h does not match boundary_head.
 *                              Caller hands eval_expr up unchanged
 *                              (assigns to returned_val and breaks)
 *                              WITHOUT freeing it.
 */
typedef enum {
    ITER_FLOW_NONE,
    ITER_FLOW_BREAK,
    ITER_FLOW_CONTINUE,
    ITER_FLOW_RETURN_VAL,
    ITER_FLOW_PROPAGATE
} IterFlowAction;

static IterFlowAction iter_flow_classify(Expr* eval_expr,
                                         const char* boundary_head,
                                         Expr** value_out) {
    if (value_out) *value_out = NULL;

    Expr* rv = NULL;
    /* Do consumes a plain Return (it is the reference's loop that does);
     * While and For only stop at one and pass it up to the enclosing
     * definition, claiming just Return[v, While] / Return[v, For]. */
    EvalReturnAction ra = (boundary_head == SYM_While || boundary_head == SYM_For)
        ? eval_classify_return_targeted(eval_expr, boundary_head, &rv)
        : eval_classify_return(eval_expr, boundary_head, &rv);
    if (ra == EVAL_RETURN_CONSUME) {
        if (value_out) *value_out = rv;
        else expr_free(rv);
        return ITER_FLOW_RETURN_VAL;
    }
    if (ra == EVAL_RETURN_PROPAGATE) return ITER_FLOW_PROPAGATE;

    const char* h = is_flow_control_head(eval_expr);
    if (!h) return ITER_FLOW_NONE;
    if (h == SYM_Break)    return ITER_FLOW_BREAK;
    if (h == SYM_Continue) return ITER_FLOW_CONTINUE;
    /* Throw / Abort / Quit propagate unchanged. Return cannot reach
     * here: eval_classify_return above already dispatched it. */
    return ITER_FLOW_PROPAGATE;
}

/*
 * ============================================================================
 *  Do
 * ============================================================================
 *
 * Forms supported:
 *   Do[expr, n]                         -- evaluate expr n times
 *   Do[expr, {imax}]                    -- same, written with a 1-tuple
 *   Do[expr, {i, imax}]                 -- i = 1, 2, ..., imax
 *   Do[expr, {i, imin, imax}]           -- i = imin, imin+1, ..., imax
 *   Do[expr, {i, imin, imax, di}]       -- i = imin, imin+di, ..., <= imax
 *   Do[expr, {i, list}]                 -- i ranges over list elements
 *   Do[expr, spec1, spec2, ...]         -- nested loops (innermost last)
 *
 * Multi-spec Do is rewritten as nested two-spec Do invocations and re-
 * evaluated; that keeps the arithmetic below a single-iterator problem.
 */
/* Does `e` mention Return or Break anywhere (heads included)? */
static bool do_mentions_exit(const Expr* e) {
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Return || e->data.symbol.name == SYM_Break;
    if (e->type != EXPR_FUNCTION) return false;
    if (do_mentions_exit(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (do_mentions_exit(e->data.function.args[i])) return true;
    return false;
}

/* One step of a Do level. An inner level of a multi-iterator
 * Do[body, s1, ..., sk] (`nested`) is not a loop of its own in the reference:
 * Break[] and every Return leave the whole Do, so they are handed up to the
 * outermost level, which is the one that consumes them. Continue[] still only
 * advances the innermost iterator. */
static IterFlowAction do_flow_classify(Expr* eval_expr, bool nested, Expr** value_out) {
    if (nested && eval_expr && eval_expr->type == EXPR_FUNCTION &&
        eval_expr->data.function.head->type == EXPR_SYMBOL) {
        const char* h = eval_expr->data.function.head->data.symbol.name;
        size_t na = eval_expr->data.function.arg_count;
        if ((h == SYM_Return && na <= 2) || (h == SYM_Break && na == 0)) {
            if (value_out) *value_out = NULL;
            return ITER_FLOW_PROPAGATE;
        }
    }
    return iter_flow_classify(eval_expr, SYM_Do, value_out);
}

static Expr* do_core(Expr* res, bool nested);

/* A loop's evaluation runs with g_eval_loop_depth raised, so a Break[] or
 * Continue[] evaluated anywhere inside it reaches the loop (eval.h). */
static Expr* loop_frame(Expr* (*core)(Expr*, bool), Expr* res, bool flag) {
    g_eval_loop_depth++;
    Expr* r = core(res, flag);
    g_eval_loop_depth--;
    return r;
}

Expr* builtin_do(Expr* res) { return loop_frame(do_core, res, false); }

/* Internal`DoNested: an inner level of a multi-iterator Do (see the rewrite
 * below); Do itself in every respect but do_flow_classify. */
static Expr* builtin_do_nested(Expr* res) { return loop_frame(do_core, res, true); }

static Expr* do_core(Expr* res, bool nested) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;

    /*
     * Multi-spec Do: rewrite Do[expr, s1, s2, ..., sk] as
     *     Do[Do[expr, sk], s1, s2, ..., s_{k-1}]
     * and let the evaluator recurse. We construct new expression trees
     * and free them after evaluation; the returned value is owned by us.
     */
    if (res->data.function.arg_count > 2) {
        /* A body that can Break or Return gets Internal`DoNested inner levels,
         * so the exit leaves the whole Do (do_flow_classify); any other body
         * keeps plain Do levels, which the compiled fast paths recognise. */
        const char* inner_head = do_mentions_exit(res->data.function.args[0])
                               ? SYM_InternalDoNested : SYM_Do;
        Expr** inner_args = malloc(sizeof(Expr*) * 2);
        inner_args[0] = expr_copy(res->data.function.args[0]);
        inner_args[1] = expr_copy(res->data.function.args[res->data.function.arg_count - 1]);
        Expr* inner_do = expr_new_function(expr_new_symbol(inner_head), inner_args, 2);
        free(inner_args);

        size_t outer_argc = res->data.function.arg_count - 1;
        Expr** outer_args = malloc(sizeof(Expr*) * outer_argc);
        outer_args[0] = inner_do;
        for (size_t i = 1; i < outer_argc; i++) {
            outer_args[i] = expr_copy(res->data.function.args[i]);
        }
        Expr* outer_do = expr_new_function(
            expr_new_symbol(nested ? SYM_InternalDoNested : SYM_Do),
            outer_args, outer_argc);
        free(outer_args);

        Expr* eval_outer = evaluate(outer_do);
        expr_free(outer_do);
        return eval_outer;
    }

    Expr* expr = res->data.function.args[0];   /* body, held */
    Expr* spec = res->data.function.args[1];   /* iterator spec, held */

    /* Do[body, {k, list}]: try the compiled loop BEFORE parsing the spec, which
     * boxes every element of a packed list for the interpreter's walk -- most
     * of the cost once the body itself is compiled.  A loop that does not
     * compile has had no effect, and the parse below proceeds as before. */
    if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL
        && spec->data.function.head->data.symbol.name == SYM_List
        && spec->data.function.arg_count == 2
        && spec->data.function.args[0]->type == EXPR_SYMBOL
        && spec->data.function.args[1]->type == EXPR_SYMBOL) {
        /* only when the symbol holds a list (not a count: {k, n}) */
        Rule* ov = symtab_get_own_values(spec->data.function.args[1]->data.symbol.name);
        if (ov && !ov->next && ov->replacement
            && (ov->replacement->type == EXPR_NDARRAY
                || (ov->replacement->type == EXPR_FUNCTION
                    && ov->replacement->data.function.head->type == EXPR_SYMBOL
                    && ov->replacement->data.function.head->data.symbol.name == SYM_List))) {
            Expr* fast = autocompile_run_closed_stmt(res);
            if (fast) return fast;
        }
    }

    /* ---- Parse the iterator spec (shared helper) ---- */
    IterSpec s;
    if (!iter_spec_parse_lattice(spec, &s)) return NULL;
    {   /* a Throw out of an iterator bound leaves the Do (audit For#1 class) */
        Expr* u = iter_spec_take_unwind(&s);
        if (u) { iter_spec_free(&s); return u; }
    }

    int is_n_times   = (s.kind == ITER_KIND_COUNT);
    int is_list_iter = (s.kind == ITER_KIND_LIST);
    double min_val = 0, max_val = 0, di_val = 0;
    bool is_real = false;
    bool is_inf  = false;

    /* ---- Validate and convert iterator bounds (Infinity allowed) ---- */
    if (!is_list_iter) {
        if (iter_spec_resolve_numeric(&s, /*allow_inf=*/true,
                                      &min_val, &max_val, &di_val,
                                      &is_real, &is_inf)) {
            /* numeric bounds */
        } else if (iter_spec_symbolic_range_to_list(&s)) {
            is_list_iter = 1;      /* {i, a, a + 2}: the values a, 1 + a, 2 + a */
        } else {
            /* Do[e, {i, x}]: bounds that are not numbers (audit Do#5). */
            char* cs = expr_to_string(spec);
            mth_message("Do", "iterb", "Iterator %s does not have appropriate bounds.",
                        cs ? cs : "");
            free(cs);
            iter_spec_free(&s);
            return NULL;
        }
    }

    /* Convenience aliases into the owned IterSpec (freed via iter_spec_free). */
    Expr* var_sym = s.var;
    Expr* imin_e  = s.imin;
    Expr* imax_e  = s.imax;
    Expr* di_e    = s.di;

    /* Automatic numeric fast-path: compile the body's arithmetic (a single
     * assignment or a CompoundExpression of assignments) to doubles and iterate
     * without allocating. NULL means "not numeric-closed" -> interpreter. */
    if (is_n_times && !is_inf) {
        Expr* fast = numloop_do_count(expr, imax_e->data.integer);
        if (fast) { iter_spec_free(&s); return fast; }
    } else if (!is_n_times && !is_list_iter && !is_inf && !is_real && var_sym &&
               var_sym->type == EXPR_SYMBOL &&
               imin_e && imin_e->type == EXPR_INTEGER &&
               imax_e && imax_e->type == EXPR_INTEGER &&
               (!di_e || di_e->type == EXPR_INTEGER)) {
        /* Integer range form Do[body, {i, imin, imax, di}]. */
        Expr* fast = numloop_do_range(expr, var_sym, imin_e->data.integer,
                                      imax_e->data.integer,
                                      di_e ? di_e->data.integer : 1);
        if (fast) { iter_spec_free(&s); return fast; }
    }
    /* The whole loop compiled: a body that works on a global LinkedList, or one
     * that assigns machine-number globals (autocompile.c) -- over an integer,
     * a machine-real or a list iterator. */
    if (!is_inf) {
        Expr* fast = autocompile_run_closed_stmt(res);
        if (fast) { iter_spec_free(&s); return fast; }
    }

    /*
     * Shadow any existing OwnValue for the iterator: we temporarily clear
     * it so that evaluation of the body sees successive iterator values,
     * and restore the original binding after the loop exits. This mimics
     * Mathematica's localisation of Do's iterator.
     */
    IterShadow old_own = iter_spec_shadow(var_sym);

    Expr* returned_val = NULL;

    if (is_n_times) {
        /* Pure repeat-N-times form. */
        int64_t n = is_inf ? 0 : imax_e->data.integer;
        int ptok = mth_progress_push(SYM_Do, (long)n);
        for (int64_t i = 0; is_inf || i < n; i++) {
            mth_progress_step(ptok, (long)i);
            Expr* eval_expr = evaluate(expr);
            Expr* rv = NULL;
            IterFlowAction f = do_flow_classify(eval_expr, nested, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_expr); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_expr;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_expr); break; }
            if (f == ITER_FLOW_CONTINUE)   {                            expr_free(eval_expr); continue; }
            expr_free(eval_expr);
        }
        mth_progress_pop(ptok);
    } else if (is_list_iter) {
        /* {i, {a, b, c, ...}} -- iterate over explicit list elements. */
        int64_t nl = iter_list_length(&s);
        int ptok = mth_progress_push(SYM_Do, (long)nl);
        for (int64_t i = 0; i < nl; i++) {
            mth_progress_step(ptok, (long)i);
            bool own;
            Expr* xv = iter_list_element(&s, i, &own);
            iter_bind(var_sym, xv);
            ll_elem_done(xv, own);
            Expr* eval_expr = evaluate(expr);
            Expr* rv = NULL;
            IterFlowAction f = do_flow_classify(eval_expr, nested, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_expr); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_expr;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_expr); break; }
            if (f == ITER_FLOW_CONTINUE)   {                            expr_free(eval_expr); continue; }
            expr_free(eval_expr);
        }
        mth_progress_pop(ptok);
    } else {
        /*
         * {i, imin, imax, di} -- arithmetic progression.
         *
         * We maintain two synchronised iterators:
         *   val    -- a double used for the terminating comparison, and
         *   curr_e -- the exact Expr* value bound to the iterator var.
         * For exact (integer/rational) arithmetic, curr_e is updated via
         * Plus[curr_e, di_e]; val is then refreshed from curr_e. For real
         * iteration we just add di_val to val directly.
         */
        double val = min_val;
        Expr* curr_e = expr_copy(imin_e);
        int ptok = mth_progress_push(SYM_Do, is_inf ? 0 : mth_progress_range_count(min_val, max_val, di_val));
        long pdone = 0;
        /* A machine-real range runs by count, element k = imin + k di (the
         * reference's, and Table's): see iter_real_by_count. */
        bool by_count = is_real && !is_inf && iter_real_by_count(min_val, max_val, di_val);
        size_t rk = 0, rn = by_count ? iter_real_count(min_val, max_val, di_val) : 0;
        while (by_count ? rk < rn
                        : iter_range_continue(is_real, is_inf, curr_e, imax_e, val, max_val, di_val)) {
            mth_progress_step(ptok, pdone++);
            if (by_count) val = iter_real_at(min_val, max_val, di_val, rk);
            rk++;
            Expr* i_val = is_real ? expr_new_real(val) : expr_copy(curr_e);
            iter_bind(var_sym, i_val);

            Expr* eval_expr = evaluate(expr);
            expr_free(i_val);

            Expr* rv = NULL;
            IterFlowAction f = do_flow_classify(eval_expr, nested, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_expr); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_expr;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_expr); break; }
            if (f == ITER_FLOW_CONTINUE)   {
                /* Still advance the iterator before re-testing the loop. */
                expr_free(eval_expr);
                Expr* next_e = iter_step_add(curr_e, di_e);
                if (!next_e) {
                    Expr* next_args[2] = { expr_copy(curr_e), expr_copy(di_e) };
                    Expr* next_expr = expr_new_function(expr_new_symbol(SYM_Plus), next_args, 2);
                    next_e = evaluate(next_expr);
                    expr_free(next_expr);
                }
                expr_free(curr_e);
                curr_e = next_e;
                /* Refresh `val` from the exact value; a symbolic one (Pi + 1)
                 * goes through its machine value, and if even that fails the
                 * double recurrence keeps the loop advancing. */
                if (is_real || !iter_real_value(curr_e, &val)) val += di_val;
                continue;
            }
            expr_free(eval_expr);

            /* Normal end-of-iteration: step curr_e and val forward. */
            Expr* next_e = iter_step_add(curr_e, di_e);
            if (!next_e) {
                Expr* next_args[2] = { expr_copy(curr_e), expr_copy(di_e) };
                Expr* next_expr = expr_new_function(expr_new_symbol(SYM_Plus), next_args, 2);
                next_e = evaluate(next_expr);
                expr_free(next_expr);
            }
            expr_free(curr_e);
            curr_e = next_e;

            if (is_real || !iter_real_value(curr_e, &val)) val += di_val;
        }
        mth_progress_pop(ptok);
        if (curr_e) expr_free(curr_e);
    }

    /*
     * Restore the iterator variable's original OwnValue binding (frees the
     * per-iteration OwnValue chain we created), then free the spec.
     */
    iter_spec_restore(var_sym, old_own);
    iter_spec_free(&s);

    if (returned_val) return returned_val;
    return expr_new_symbol(SYM_Null);
}

/*
 * ============================================================================
 *  For
 * ============================================================================
 *
 *   For[start, test, incr]        -- body defaulted to Null
 *   For[start, test, incr, body]
 *
 * Semantics: evaluate `start` once, then loop {evaluate `test`; if not True
 * exit; evaluate `body`; evaluate `incr`}. Break/Continue/Return are honoured
 * inside both `body` and `incr` (Continue in body proceeds to incr; Continue
 * in incr proceeds to the next test). Returns the Return value if one is
 * issued, else Null.
 */
static Expr* for_core(Expr* res, bool unused);
Expr* builtin_for(Expr* res) { return loop_frame(for_core, res, false); }

static Expr* for_core(Expr* res, bool unused) {
    (void)unused;
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 3 || argc > 4) return NULL;

    Expr* start = res->data.function.args[0];
    Expr* test  = res->data.function.args[1];
    Expr* incr  = res->data.function.args[2];
    Expr* body  = (argc == 4) ? res->data.function.args[3] : NULL;

    /* Automatic numeric fast-path for the canonical counter loop
     * For[i = i0, i < n, i++, x = <numeric>]: run in compiled doubles.
     * NULL means "not the numeric shape" -> fall through to the interpreter. */
    if (body) {
        Expr* fast = numloop_for(start, test, incr, body);
        if (fast) return fast;
        fast = autocompile_run_closed_stmt(res);   /* a global LinkedList body */
        if (fast) return fast;
    }

    /* Initialisation: evaluate `start` for its side-effects; discard result.
     * A Throw/Abort/Return out of it leaves the For at once, as from the test
     * below (it was freed, and Catch[For[Throw[7], True, i++]] then looped
     * forever -- audit For#1); a Break[] ends the loop before it starts. */
    Expr* eval_start = evaluate(start);
    {
        Expr* rv = NULL;
        IterFlowAction f = iter_flow_classify(eval_start, SYM_For, &rv);
        if (f == ITER_FLOW_RETURN_VAL) { expr_free(eval_start); return rv; }
        if (f == ITER_FLOW_PROPAGATE)  return eval_start;
        expr_free(eval_start);
        if (f == ITER_FLOW_BREAK) return expr_new_symbol(SYM_Null);
    }

    Expr* returned_val = NULL;

    while (true) {
        /* --- Test --- */
        Expr* eval_test = evaluate(test);
        /* Flow control out of the test escapes like While's (audit For#2). */
        {
            Expr* rv = NULL;
            IterFlowAction f = iter_flow_classify(eval_test, SYM_For, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_test); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_test;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_test); break; }
            /* ITER_FLOW_CONTINUE: not True, so the loop ends below. */
        }
        bool condition_met = (eval_test->type == EXPR_SYMBOL && eval_test->data.symbol.name == SYM_True);
        expr_free(eval_test);
        if (!condition_met) break;

        /* --- Body --- */
        if (body) {
            Expr* eval_body = evaluate(body);
            Expr* rv = NULL;
            IterFlowAction f = iter_flow_classify(eval_body, SYM_For, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_body); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_body;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_body); break; }
            /* ITER_FLOW_CONTINUE: fall through to the increment step.
             * ITER_FLOW_NONE:     normal value, discard. */
            expr_free(eval_body);
        }

        /* --- Increment --- */
        Expr* eval_incr = evaluate(incr);
        {
            Expr* rv = NULL;
            IterFlowAction f = iter_flow_classify(eval_incr, SYM_For, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_incr); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_incr;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_incr); break; }
            /* ITER_FLOW_CONTINUE here: a Continue[] inside the increment
             * proceeds to the next test (same as a normal increment). */
            expr_free(eval_incr);
        }
    }

    if (returned_val) return returned_val;
    return expr_new_symbol(SYM_Null);
}

/*
 * ============================================================================
 *  While
 * ============================================================================
 *
 *   While[test]          -- repeatedly evaluate `test`; body is implicitly Null.
 *                           Useful when `test` has side-effects.
 *   While[test, body]    -- repeatedly evaluate `test`, then `body`, stopping
 *                           as soon as `test` fails to give True.
 *
 * Behaviour:
 *   - HoldAll: both `test` and `body` are re-evaluated every iteration.
 *   - If `test` does not evaluate to the symbol True, the loop exits and
 *     `body` is not evaluated this iteration.
 *   - Break[]    inside `body` exits the loop, returning Null.
 *   - Continue[] inside `body` skips the remainder of `body` and jumps
 *                back to re-evaluating `test`.
 *   - Return[v]  inside `body` exits and causes While to yield v.
 *   - Throw/Abort/Quit propagate.
 *   - If `test` itself returns a flow-control head, it propagates in the
 *     same way (so e.g. Throw inside test still escapes cleanly).
 *   - The loop always returns Null in the absence of an explicit Return.
 */
static Expr* while_core(Expr* res, bool unused);
Expr* builtin_while(Expr* res) { return loop_frame(while_core, res, false); }

static Expr* while_core(Expr* res, bool unused) {
    (void)unused;
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;

    Expr* test = res->data.function.args[0];
    Expr* body = (argc == 2) ? res->data.function.args[1] : NULL;

    /* Automatic numeric fast-path for While[<numeric cmp>, x = <numeric>]. */
    if (body) {
        Expr* fast = numloop_while(test, body);
        if (fast) return fast;
        fast = autocompile_run_closed_stmt(res);   /* a global LinkedList body */
        if (fast) return fast;
    }

    Expr* returned_val = NULL;

    while (true) {
        /* --- Evaluate the test --- */
        Expr* eval_test = evaluate(test);

        /* Honour flow-control from within the test expression itself. */
        {
            Expr* rv = NULL;
            IterFlowAction f = iter_flow_classify(eval_test, SYM_While, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_test); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_test;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_test); break; }
            if (f == ITER_FLOW_CONTINUE)   { /* restart the loop */     expr_free(eval_test); continue; }
        }

        /* Exit the loop unless the test evaluated to the symbol True. */
        bool condition_met = (eval_test->type == EXPR_SYMBOL && eval_test->data.symbol.name == SYM_True);
        expr_free(eval_test);
        if (!condition_met) break;

        /* --- Evaluate the body (if any) --- */
        if (body) {
            Expr* eval_body = evaluate(body);
            Expr* rv = NULL;
            IterFlowAction f = iter_flow_classify(eval_body, SYM_While, &rv);
            if (f == ITER_FLOW_RETURN_VAL) { returned_val = rv;        expr_free(eval_body); break; }
            if (f == ITER_FLOW_PROPAGATE)  { returned_val = eval_body;                       break; }
            if (f == ITER_FLOW_BREAK)      {                            expr_free(eval_body); break; }
            if (f == ITER_FLOW_CONTINUE)   {
                /* Skip rest of this iteration; re-evaluate test next. */
                expr_free(eval_body);
                continue;
            }
            /* ITER_FLOW_NONE: discard body value and loop. */
            expr_free(eval_body);
        }
    }

    if (returned_val) return returned_val;
    return expr_new_symbol(SYM_Null);
}

/*
 * ============================================================================
 *  Break / Continue
 * ============================================================================
 *
 * Break[] and Continue[] are their own in-flight flow-control markers, exactly
 * like Throw[...] (src/funcprog.c): the unevaluated node itself is the signal.
 * The builtins here return NULL ("cannot evaluate"), so the node is left inert
 * and bubbles up through CompoundExpression (src/core.c) until the nearest
 * enclosing Do/For/While detects its head via iter_flow_classify (above) and
 * acts on it -- Break exits the loop (which then yields Null), Continue jumps to
 * the next iteration.
 *
 * Both take zero arguments; wrong arity emits the standard Head::argx message
 * and leaves the call unevaluated. A marker that escapes every loop and reaches
 * top level is reported (Break::nofwd / Continue::nofwd) and rewritten to
 * Hold[...] by eval_report_uncaught_break_continue (src/eval.c).
 */
Expr* builtin_break(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 0)
        return builtin_arg_error(SYM_Break, res->data.function.arg_count, 0, 0);
    return NULL;   /* Break[] stands as the flow-control marker */
}

Expr* builtin_continue(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 0)
        return builtin_arg_error(SYM_Continue, res->data.function.arg_count, 0, 0);
    return NULL;   /* Continue[] stands as the flow-control marker */
}

/*
 * Register the iteration builtins and set their attributes. Do/For/While are
 * HoldAll (so that test, body, and iterator-spec expressions are not pre-
 * evaluated by the standard evaluator) and Protected to prevent user
 * redefinition. Break/Continue are zero-arg markers: Protected, no HoldAll.
 */
void iter_init(void) {
    symtab_add_builtin("Do", builtin_do);
    symtab_get_def("Do")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_add_builtin(SYM_InternalDoNested, builtin_do_nested);
    symtab_get_def(SYM_InternalDoNested)->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring(SYM_InternalDoNested,
        "Internal`DoNested[body, spec] is an inner level of a multi-iterator Do: "
        "Do itself, except that Break[] and Return leave the whole Do.");

    symtab_add_builtin("For", builtin_for);
    symtab_get_def("For")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;

    symtab_add_builtin("While", builtin_while);
    symtab_get_def("While")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;

    symtab_add_builtin("Break", builtin_break);
    symtab_get_def("Break")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin("Continue", builtin_continue);
    symtab_get_def("Continue")->attributes |= ATTR_PROTECTED;
}
