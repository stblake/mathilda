/*
 * product.c -- Product dispatcher for Mathilda.
 *
 * The multiplicative analogue of Sum (src/sum/sum.c).  Product is HoldAll: the
 * product variable and bounds must be held so that the iterator is not
 * prematurely evaluated against an outer binding (exactly as Sum/Table/Do hold
 * their iterator specs).
 *
 * Responsibilities of this file (Stage 0):
 *   - strip trailing options (Method -> "...", VerifyConvergence -> ..., etc.);
 *   - rewrite multiple iterators Product[f, s1, ..., sk] into nested single-spec
 *     products (outer-depends-on-inner bounds come for free);
 *   - finite explicit expansion: when a range resolves to a finite span of
 *     integers, or the spec iterates an explicit list, bind the variable and
 *     fold the evaluated terms with Times (an empty product is 1);
 *   - otherwise (symbolic bounds, Infinity, or the indefinite form Product[f,i])
 *     run a Method cascade over the context-qualified sub-algorithms
 *     Product`Telescoping, Product`Rational, Product`Geometric, Product`QProduct.
 *     Each sub-builtin returns the closed form (definite:
 *     Product`M[f,i,imin,imax]; indefinite: Product`M[f,i]) or comes back
 *     unevaluated to signal "fall through".  When all stages fall through the
 *     Product[...] is returned unevaluated (held).
 *
 * Adding a later stage is purely additive: a new src/product/product_*.c file,
 * one try_* line in the cascade, and one *_init() call in product_init().
 *
 * Memory contract: builtin_product takes ownership of res but must not free it
 * (the evaluator owns it).  Every Expr* allocated here is freed on all paths.
 */

#include "product.h"
#include "linkedlist.h"
#include "compile/compile_underflow.h"   /* S6: underflow -> interpreter */
#include "term/term_progress.h"   /* the REPL spinner's loop progress */
#include "product_internal.h"   /* g_product_verify_convergence */
#include "message.h"   /* mth_message: Product::itform */
#include "modular.h"   /* mth_block_enter: the Assumptions option */
#include "rationalize.h"   /* internal_contains_inexact */
#include "print.h"
#include "common.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "iter.h"
#include "attr.h"
#include "arithmetic.h"   /* is_rational, make_complex */
#include "sym_names.h"
#include "sum.h"            /* product_convergence */
#include "sum_internal.h"   /* sum_integer_poles */
#include "compile/autocompile.h"   /* machine fast path for finite numeric products */
#include "numeric.h"   /* get_approx_mpfr */
#include <string.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <complex.h>   /* creal/cimag on the real-iterator accumulator */

/* Upper bound on the number of factors a finite explicit expansion will
 * multiply before giving up (a runaway guard, not a correctness limit). */
#define PRODUCT_MAX_FINITE_TERMS 100000000LL
/* Ranges of at most this many factors are enumerated before the closed-form
 * cascade (see product_one_spec). */
#define PRODUCT_ENUMERATE_MAX 10000.0

/* Ceiling for the compiled machine fast path (product_try_compiled), well above
 * PRODUCT_MAX_FINITE_TERMS: the compiled accumulator allocates nothing per
 * factor, so the enumeration's memory bound does not apply.  Purely a
 * runaway/typo guard, not a correctness limit; tunable. */
#define PRODUCT_MAX_COMPILED_TERMS 1000000000000LL

/* ------------------------------------------------------------------ */
/*  Small helpers                                                      */
/* ------------------------------------------------------------------ */

/* True if e is a function with the given symbol head. */
static bool head_is_name(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

/* A result "came back unevaluated" if its head is still the stage we called
 * (no rule fired). */
static bool result_is_unresolved(const Expr* result, const char* head_name) {
    return head_is_name(result, head_name);
}

/* True if the step is the integer 1.  The closed-form stages take no step
 * argument and assume a unit step, so they may only be consulted when di == 1;
 * a non-unit step (e.g. {i, 1, n, 2}) must not be dispatched to them or it
 * would silently produce the wrong, step-1 closed form. */
static bool is_unit_step(const Expr* di) {
    return di && di->type == EXPR_INTEGER && di->data.integer == 1;
}

/* ------------------------------------------------------------------ */
/*  Method option                                                      */
/* ------------------------------------------------------------------ */

typedef enum {
    PROD_METHOD_AUTOMATIC = 0,
    PROD_METHOD_TELESCOPING,
    PROD_METHOD_RATIONAL,      /* aka "Hypergeometric"            */
    PROD_METHOD_GEOMETRIC,     /* aka "PolynomialExponential"     */
    PROD_METHOD_QPRODUCT,
    PROD_METHOD_INVALID
} ProdMethod;

/* Is arg an option of the form sym -> rhs (Rule or RuleDelayed)? */
static bool is_option(const Expr* arg) {
    if (arg->type != EXPR_FUNCTION) return false;
    if (arg->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = arg->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (arg->data.function.arg_count != 2) return false;
    return arg->data.function.args[0]->type == EXPR_SYMBOL;
}

/* Map a Method -> "Name" option to a ProdMethod.  Returns PROD_METHOD_AUTOMATIC
 * for any non-Method option (those are ignored in this pass). */
static ProdMethod parse_method_option(const Expr* opt) {
    Expr* lhs = opt->data.function.args[0];
    Expr* rhs = opt->data.function.args[1];
    if (lhs->data.symbol.name != SYM_Method) return PROD_METHOD_AUTOMATIC;
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic)
        return PROD_METHOD_AUTOMATIC;
    if (rhs->type != EXPR_STRING) return PROD_METHOD_INVALID;
    const char* m = rhs->data.string;
    if (strcmp(m, "Automatic") == 0)              return PROD_METHOD_AUTOMATIC;
    if (strcmp(m, "Telescoping") == 0)            return PROD_METHOD_TELESCOPING;
    if (strcmp(m, "Rational") == 0)               return PROD_METHOD_RATIONAL;
    if (strcmp(m, "Hypergeometric") == 0)         return PROD_METHOD_RATIONAL;
    if (strcmp(m, "Geometric") == 0)              return PROD_METHOD_GEOMETRIC;
    if (strcmp(m, "PolynomialExponential") == 0)  return PROD_METHOD_GEOMETRIC;
    if (strcmp(m, "QProduct") == 0)               return PROD_METHOD_QPRODUCT;
    return PROD_METHOD_INVALID;
}

/* ------------------------------------------------------------------ */
/*  Stage calls                                                        */
/* ------------------------------------------------------------------ */

/* Build head[f, i, imin, imax] (definite) and evaluate it. */
static Expr* call_stage_def(const char* head, Expr* f, Expr* var,
                            Expr* imin, Expr* imax) {
    Expr* args[4] = { expr_copy(f), expr_copy(var),
                      expr_copy(imin), expr_copy(imax) };
    Expr* call = expr_new_function(expr_new_symbol(head), args, 4);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Build head[f, i] (indefinite) and evaluate it. */
static Expr* call_stage_indef(const char* head, Expr* f, Expr* var) {
    Expr* args[2] = { expr_copy(f), expr_copy(var) };
    Expr* call = expr_new_function(expr_new_symbol(head), args, 2);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Try one definite stage; NULL means "fall through". */
static Expr* try_def(const char* head, Expr* f, Expr* var,
                     Expr* imin, Expr* imax) {
    Expr* r = call_stage_def(head, f, var, imin, imax);
    if (!r) return NULL;
    if (result_is_unresolved(r, head)) { expr_free(r); return NULL; }
    return r;
}

/* Try one indefinite stage; NULL means "fall through". */
static Expr* try_indef(const char* head, Expr* f, Expr* var) {
    Expr* r = call_stage_indef(head, f, var);
    if (!r) return NULL;
    if (result_is_unresolved(r, head)) { expr_free(r); return NULL; }
    return r;
}

/* Run the Automatic cascade (or a single strict stage) for a definite product.
 *
 * Cascade order is cheapest/most-specific first so the nicest closed form wins:
 * Telescoping (Gamma-free rational) before Rational (Pochhammer/Gamma) before
 * Geometric (base^k) before QProduct (q-rational). */
static Expr* dispatch_def(ProdMethod method, Expr* f, Expr* var,
                          Expr* imin, Expr* imax) {
    switch (method) {
        case PROD_METHOD_AUTOMATIC: {
            Expr* r = try_def("Product`Telescoping", f, var, imin, imax);
            if (!r) r = try_def("Product`Rational",  f, var, imin, imax);
            if (!r) r = try_def("Product`Geometric", f, var, imin, imax);
            if (!r) r = try_def("Product`QProduct",  f, var, imin, imax);
            if (!r) r = try_def("Product`Special",   f, var, imin, imax);
            if (!r) r = try_def("Product`FiniteSpecial", f, var, imin, imax);
            if (!r) r = try_def("Product`Cantor",    f, var, imin, imax);
            if (!r) r = try_def("Product`Viete",     f, var, imin, imax);
            if (!r) r = try_def("Product`EulerPrime", f, var, imin, imax);
            if (!r) r = try_def("Product`RationalInfinite", f, var, imin, imax);
            if (!r) r = try_def("Product`BesselZero", f, var, imin, imax);
            if (!r) r = try_def("Product`Infinite",  f, var, imin, imax);
            if (!r) r = try_def("Product`RationalInfiniteReal", f, var, imin, imax);
            if (!r) r = try_def("Product`LogSum",    f, var, imin, imax);
            return r;
        }
        case PROD_METHOD_TELESCOPING: return try_def("Product`Telescoping", f, var, imin, imax);
        case PROD_METHOD_RATIONAL:    return try_def("Product`Rational",    f, var, imin, imax);
        case PROD_METHOD_GEOMETRIC:   return try_def("Product`Geometric",   f, var, imin, imax);
        case PROD_METHOD_QPRODUCT:    return try_def("Product`QProduct",    f, var, imin, imax);
        default:                      return NULL;
    }
}

/* The indefinite product read through the definite cascade.  The reference
 * convention for Product[f, k] is F(k) = prod_{j=1}^{k-1} f(j), so that
 * F(k+1)/F(k) = f(k) (Product[k, k] is (k-1)!, as Product`Rational gives).
 * The indefinite-aware stages above cover rational, geometric and q-linear
 * bodies; anything else (1 - q^k, k^k, k^2 + 1, Cos[x/2^k], E^(1/k)) is the
 * definite product over {j, 1, k - 1} with a fresh dummy j.  A result that
 * still mentions the dummy is not a closed form, so it is dropped. */
static Expr* dispatch_indef_via_definite(Expr* f, Expr* var) {
    if (var->type != EXPR_SYMBOL) return NULL;
    Expr* j = expr_new_symbol("Product`Private`j$");
    Expr* fj = prod_subst(f, var, j);
    Expr* one = expr_new_integer(1);
    Expr* hi = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ expr_copy(var), expr_new_integer(-1) }, 2));
    IterShadow saved = iter_spec_shadow(j);
    Expr* r = dispatch_def(PROD_METHOD_AUTOMATIC, fj, j, one, hi);
    iter_spec_restore(j, saved);
    if (r && (iter_expr_mentions_symbol(r, j->data.symbol.name)
              || head_is_name(r, SYM_Product))) {
        expr_free(r);
        r = NULL;
    }
    expr_free(fj); expr_free(one); expr_free(hi); expr_free(j);
    return r;
}

/* Run the Automatic cascade (or a single strict stage) for an indefinite
 * product.  (Product`Infinite is definite-only, so it is not in this cascade.) */
static Expr* dispatch_indef(ProdMethod method, Expr* f, Expr* var) {
    switch (method) {
        case PROD_METHOD_AUTOMATIC: {
            Expr* r = try_indef("Product`Telescoping", f, var);
            if (!r) r = try_indef("Product`Rational",  f, var);
            if (!r) r = try_indef("Product`Geometric", f, var);
            if (!r) r = try_indef("Product`QProduct",  f, var);
            if (!r) r = dispatch_indef_via_definite(f, var);
            return r;
        }
        case PROD_METHOD_TELESCOPING: return try_indef("Product`Telescoping", f, var);
        case PROD_METHOD_RATIONAL:    return try_indef("Product`Rational",    f, var);
        case PROD_METHOD_GEOMETRIC:   return try_indef("Product`Geometric",   f, var);
        case PROD_METHOD_QPRODUCT:    return try_indef("Product`QProduct",    f, var);
        default:                      return NULL;
    }
}

/* ------------------------------------------------------------------ */
/*  Finite explicit expansion                                          */
/* ------------------------------------------------------------------ */

/* Build Times[terms...] from a count of owned term Expr*, evaluate, and free
 * the array.  An empty product is 1 (the multiplicative identity). */
/* Multiply terms[0..count) by balanced binary splitting: one flat Times[...]
 * multiplies its numbers in sequence, which is quadratic in the size of the
 * running product (Product[1 + 1/k^2, {k, 1, 9000}] took 11 s), while halving
 * keeps the operands of equal size.  Times is Flat and Orderless, so the
 * canonical result is the same.  Consumes the terms (not the array). */
#define FOLD_TIMES_LEAF 32
static Expr* fold_times_range(Expr** terms, size_t count) {
    if (count <= FOLD_TIMES_LEAF) {
        Expr** args = malloc(sizeof(Expr*) * (count ? count : 1));
        for (size_t i = 0; i < count; i++) args[i] = terms[i];
        Expr* times = expr_new_function(expr_new_symbol(SYM_Times), args, count);
        free(args);
        return eval_and_free(times);
    }
    size_t h = count / 2;
    Expr* left = fold_times_range(terms, h);
    Expr* right = fold_times_range(terms + h, count - h);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                           (Expr*[]){ left, right }, 2));
}

/* Every factor a machine number: the splitting above buys nothing (each
 * multiply is O(1)) and changes the rounding -- Product[1. + 1/i, {i, 40}]
 * was 40.99999999999999 here, 41.000000000000014 from the compiled loop that
 * answers the same Product when automatic compilation is on, and from
 * Times @@ Table[...].  One flat Times multiplies in index order, as the
 * compiled loop does, so the two surfaces agree bit for bit. */
static bool all_machine_numbers(Expr* const* terms, size_t count) {
    for (size_t i = 0; i < count; i++) {
        const Expr* t = terms[i];
        if (t->type == EXPR_REAL) continue;
        if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL
            && t->data.function.head->data.symbol.name == SYM_Complex
            && t->data.function.arg_count == 2
            && t->data.function.args[0]->type == EXPR_REAL
            && t->data.function.args[1]->type == EXPR_REAL) continue;
        return false;
    }
    return true;
}

static Expr* fold_times(Expr** terms, size_t count) {
    if (count == 0) { free(terms); return expr_new_integer(1); }
    Expr* r;
    if (count > FOLD_TIMES_LEAF && all_machine_numbers(terms, count))
        r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), terms, count));
    else
        r = fold_times_range(terms, count);
    free(terms);
    return r;
}

/* Iterate an explicit list spec, binding var to each element and collecting
 * the evaluated body.  Returns the folded Times.  Never fails. */
static Expr* expand_list(Expr* f, Expr* var, const IterSpec* sp) {
    size_t n = (size_t)iter_list_length(sp);
    Expr** terms = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t count = 0;
    Expr* unwind = NULL;        /* an in-flight Throw / Abort ends the loop */

    IterShadow saved = iter_spec_shadow(var);
    int ptok = mth_progress_push(SYM_Product, (long)n);
    for (size_t i = 0; i < n; i++) {
        mth_progress_step(ptok, (long)i);
        bool own;
        Expr* xv = iter_list_element(sp, (int64_t)i, &own);
        iter_bind(var, xv);
        ll_elem_done(xv, own);
        Expr* t = evaluate(f);
        if (eval_is_inflight_unwind(t)) { unwind = t; break; }
        if (AUTOCOMPILE_STOP_DUE()) { expr_free(t); unwind = autocompile_stop_result(); break; }
        terms[count++] = t;
    }
    mth_progress_pop(ptok);
    iter_spec_restore(var, saved);
    if (unwind) {
        for (size_t i = 0; i < count; i++) expr_free(terms[i]);
        free(terms);
        return unwind;
    }

    return fold_times(terms, count);
}

/*
 * Iterate a numeric arithmetic-progression range [imin : imax : di], binding
 * var to the exact value each step and collecting the evaluated body.  Returns
 * the folded Times, or NULL if the span exceeds PRODUCT_MAX_FINITE_TERMS.
 *
 * Exact value stepping mirrors Do/Sum: curr_e is advanced via Plus[curr_e, di]
 * while a synchronised double drives the termination test.
 */
static Expr* expand_range_first(Expr* f, Expr* var, Expr* imin, Expr* imax, Expr* di,
                                double min_val, double max_val, double di_val,
                                bool is_real, Expr* first);
static Expr* expand_range(Expr* f, Expr* var, Expr* imin, Expr* imax, Expr* di,
                          double min_val, double max_val, double di_val,
                          bool is_real) {
    return expand_range_first(f, var, imin, imax, di, min_val, max_val, di_val,
                              is_real, NULL);
}

/* expand_range with the first factor already evaluated (the compiled path's
 * probe, owned here; NULL when none): each factor is evaluated exactly once,
 * as in the reference. */
static Expr* expand_range_first(Expr* f, Expr* var, Expr* imin, Expr* imax, Expr* di,
                                double min_val, double max_val, double di_val,
                                bool is_real, Expr* first) {
    size_t cap = 16, count = 0;
    Expr** terms = malloc(sizeof(Expr*) * cap);

    IterShadow saved = iter_spec_shadow(var);
    double val = min_val;
    Expr* curr_e = expr_copy(imin);
    bool overflow = false;
    Expr* unwind = NULL;

    int ptok = mth_progress_push(SYM_Product, mth_progress_range_count(min_val, max_val, di_val));
    bool by_count = is_real && iter_real_by_count(min_val, max_val, di_val);   /* iter.h */
    size_t rk = 0, rn = by_count ? iter_real_count(min_val, max_val, di_val) : 0;
    while (by_count ? rk < rn
                    : iter_range_continue(is_real, /*is_inf=*/false, curr_e, imax,
                                          val, max_val, di_val)) {
        mth_progress_step(ptok, (long)count);
        if (by_count) val = iter_real_at(min_val, max_val, di_val, rk);
        rk++;
        if ((int64_t)count >= PRODUCT_MAX_FINITE_TERMS) { overflow = true; break; }

        if (count == cap) { cap *= 2; terms = realloc(terms, sizeof(Expr*) * cap); }
        if (first) {
            terms[count++] = first;
            first = NULL;
        } else {
            Expr* i_val = is_real ? expr_new_real(val) : expr_copy(curr_e);
            iter_bind(var, i_val);
            Expr* t = evaluate(f);
            expr_free(i_val);
            /* An in-flight Throw / Abort (a timeout is one) ends the loop at
             * once.  Before, every remaining term was still evaluated, and a
             * timed-out loop ran on until TimeConstrained's backstop unwound
             * it, leaking every term collected. */
            if (eval_is_inflight_unwind(t)) { unwind = t; break; }
            /* a memoised term reaches no evaluator poll */
            if (AUTOCOMPILE_STOP_DUE()) { expr_free(t); unwind = autocompile_stop_result(); break; }
            terms[count++] = t;
        }

        /* advance curr_e and val */
        Expr* nargs[2] = { expr_copy(curr_e), expr_copy(di) };
        Expr* nexpr = expr_new_function(expr_new_symbol(SYM_Plus), nargs, 2);
        Expr* next_e = evaluate(nexpr);
        expr_free(nexpr);
        expr_free(curr_e);
        curr_e = next_e;
        /* Refresh `val` from the exact value -- a symbolic one (Pi + 1) through
         * its machine value -- or, failing that, by the double recurrence, so
         * the loop always advances. */
        if (is_real || !iter_real_value(curr_e, &val)) val += di_val;
    }
    mth_progress_pop(ptok);
    expr_free(curr_e);
    iter_spec_restore(var, saved);
    if (first) expr_free(first);   /* empty range: the probe is not a factor */

    if (overflow || unwind) {
        for (size_t i = 0; i < count; i++) expr_free(terms[i]);
        free(terms);
        return unwind;
    }
    return fold_times(terms, count);
}

/* ------------------------------------------------------------------ */
/*  Single-spec handler                                                */
/* ------------------------------------------------------------------ */

/* Handle Product[f, spec] for one already-isolated spec, with the parsed
 * method.  Returns the product value, or NULL to leave Product[...] held. */
/* Integer-membership predicates that fold to a definite Boolean for a SYMBOLIC
 * argument (EvenQ[k]/PrimeQ[k] -> False, SquareFreeQ[k] -> True) though they vary
 * per integer.  The closed-form cascade evaluates the body symbolically, so such
 * a predicate collapses the conditional around it and the telescoped product is
 * wrong -- `Product[If[EvenQ[k], k, 1], {k, 1, 4}]` would fold to 1 rather than
 * enumerate to 8.  A finite range with such a body must enumerate.  (Kept in step
 * with the identical helpers in src/sum/sum.c.) */
static bool prod_head_is_index_predicate(const char* h) {
    return h == SYM_EvenQ || h == SYM_OddQ
        || h == SYM_PrimeQ || strcmp(h, "CompositeQ") == 0
        || h == SYM_PrimePowerQ || h == SYM_IntegerQ
        || h == SYM_SquareFreeQ || h == SYM_CoprimeQ
        || h == SYM_Divisible;
}

static bool prod_expr_mentions_symbol(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (prod_expr_mentions_symbol(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (prod_expr_mentions_symbol(e->data.function.args[i], name)) return true;
    return false;
}

static bool prod_body_has_index_predicate(const Expr* e, const char* ivar) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && prod_head_is_index_predicate(e->data.function.head->data.symbol.name)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (prod_expr_mentions_symbol(e->data.function.args[i], ivar)) return true;
    }
    /* The index as a Part position: at a symbolic j the Part stays opaque
     * (D[a^2 b, {a, b}[[j]]] folds to 0), so enumerate -- as for Sum. */
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Part) {
        for (size_t i = 1; i < e->data.function.arg_count; i++)
            if (prod_expr_mentions_symbol(e->data.function.args[i], ivar)) return true;
    }
    if (prod_body_has_index_predicate(e->data.function.head, ivar)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (prod_body_has_index_predicate(e->data.function.args[i], ivar)) return true;
    return false;
}

/* True when `e` is a machine (inexact) number: a Real, or a Complex with at
 * least one Real component.  The correctness gate for the compiled fast path:
 * only when the body is inexact at a representative index does contagion through
 * Times guarantee the interpreter's own product is a machine number too, so the
 * compiled machine product agrees to machine precision.  An exact factor keeps
 * the interpreter path (an integer product stays exact bignum, e.g. n!). */
static bool prod_body_probe_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, SYM_Complex) == 0) {
        const Expr* re = e->data.function.args[0];
        const Expr* im = e->data.function.args[1];
        return (re && re->type == EXPR_REAL) || (im && im->type == EXPR_REAL);
    }
    return false;
}

#ifdef USE_MPFR
/* Precision in bits of an arbitrary-precision factor (an MPFR real, or a
 * Complex with an MPFR part), or 0 when the factor is not of that kind. */
static long prod_probe_mpfr_bits(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex) {
        long b = 0;
        for (int i = 0; i < 2; i++) {
            const Expr* x = e->data.function.args[i];
            if (x->type == EXPR_REAL) return 0;
            if (x->type == EXPR_MPFR) {
                long xb = (long)mpfr_get_prec(x->data.mpfr);
                if (!b || xb < b) b = xb;
            }
        }
        return b;
    }
    return 0;
}

/* The arbitrary-precision counterpart of the machine loop below: a finite
 * product over an integer range whose factor is an MPFR number (a contour
 * sample of Product[1 - z^k, {k, 1, 1000}] at WorkingPrecision -> 40) runs
 * the factor compiled at its own precision and multiplies in MPFR, instead of
 * evaluating 1 - z^k through the interpreter term by term (~50 us a complex
 * term, most of it in the generic Complex arithmetic).  The factors are
 * accumulated with 16 guard bits and the product is rounded to `bits`.
 * Returns NULL (fall through) when the factor does not compile, or a point is
 * not a finite number. */
static Expr* product_try_compiled_mpfr(Expr* f, const IterSpec* s, long bits,
                                       int64_t lo, int64_t hi, int64_t step) {
    AutoCompiled* ac = autocompile_new_prec(f, (const Expr* const*)&s->var, 1, bits);
    if (!ac) return NULL;
    mpfr_prec_t p = (mpfr_prec_t)(bits + 16);
    mpfr_t ar, ai, tr, ti, x, y;
    mpfr_inits2(p, ar, ai, tr, ti, x, y, (mpfr_ptr)0);
    mpfr_set_ui(ar, 1, MPFR_RNDN);
    mpfr_set_zero(ai, 1);
    bool ok = true, stopped = false;
    for (int64_t k = lo; step > 0 ? k <= hi : k >= hi; k += step) {
        if (AUTOCOMPILE_STOP_DUE()) { ok = false; stopped = true; break; }
        Expr* kv = expr_new_integer(k);
        Expr* v = autocompiled_eval_mpfr(ac, (const Expr* const*)&kv);
        expr_free(kv);
        bool inexact;
        if (!v || !get_approx_mpfr(v, tr, ti, &inexact)
            || !mpfr_number_p(tr) || !mpfr_number_p(ti)) {
            if (v) expr_free(v);
            ok = false;
            break;
        }
        expr_free(v);
        /* (ar + i ai)(tr + i ti) */
        mpfr_mul(x, ar, tr, MPFR_RNDN);
        mpfr_mul(y, ai, ti, MPFR_RNDN);
        mpfr_sub(x, x, y, MPFR_RNDN);
        mpfr_mul(y, ar, ti, MPFR_RNDN);
        mpfr_mul(ai, ai, tr, MPFR_RNDN);
        mpfr_add(ai, ai, y, MPFR_RNDN);
        mpfr_set(ar, x, MPFR_RNDN);
    }
    autocompiled_free(ac);
    Expr* out = NULL;
    if (ok && mpfr_number_p(ar) && mpfr_number_p(ai)) {
        mpfr_t r, i;
        mpfr_init2(r, (mpfr_prec_t)bits);
        mpfr_init2(i, (mpfr_prec_t)bits);
        mpfr_set(r, ar, MPFR_RNDN);
        mpfr_set(i, ai, MPFR_RNDN);
        out = mpfr_zero_p(i) ? expr_new_mpfr_copy(r)
            : make_complex(expr_new_mpfr_copy(r), expr_new_mpfr_copy(i));
        mpfr_clears(r, i, (mpfr_ptr)0);
    }
    mpfr_clears(ar, ai, tr, ti, x, y, (mpfr_ptr)0);
    if (stopped) return autocompile_stop_result();
    return out;
}
#endif

/*
 * Machine fast path for a finite numeric product whose body is inexact — the
 * mirror of sum_try_compiled.  Returns the scalar product, or NULL to fall
 * through to expand_range.  Strategy A (integer iterator) compiles the whole
 * Product[body, {i, lo, hi[,di]}] to one native multiply-accumulate loop;
 * strategy B (real iterator) compiles the body and accumulates in C from the
 * identity 1.  The one-term probe keeps exact products (n!, exact rationals) on
 * the interpreter, and declines the empty range so expand_range folds the
 * identity 1.
 */
/* `first_out` (may be NULL) receives the probe -- the body's value at the
 * first index -- so an enumeration after a decline does not evaluate that
 * term a second time (a body with side effects must run once per index).
 * The caller owns it, and frees it when this returns a result. */
static Expr* product_try_compiled(Expr* f, const IterSpec* s,
                                  double min_val, double max_val, double di_val,
                                  bool is_real, Expr** first_out) {
    /* The probe below runs whether or not automatic compilation is on: the
     * caller reads it (prod_body_probe_inexact) to keep an inexact body off
     * the closed-form cascade, which must hold on the interpreter path too. */
    if (s->var->type != EXPR_SYMBOL) return NULL;

    bool nonempty = (di_val > 0) ? (min_val <= max_val + iter_real_slack(max_val, di_val))
                                 : (min_val >= max_val - iter_real_slack(max_val, di_val));
    if (!nonempty) return NULL;

    double nterms = (max_val - min_val) / di_val + 1.0;
    if (!(nterms >= 1.0) || nterms > (double)PRODUCT_MAX_COMPILED_TERMS) return NULL;

    IterShadow saved = iter_spec_shadow(s->var);
    Expr* first_val = is_real ? expr_new_real(min_val) : expr_copy(s->imin);
    iter_bind(s->var, first_val);
    Expr* probe = evaluate(f);
    bool inexact = prod_body_probe_inexact(probe);
#ifdef USE_MPFR
    long mbits = inexact ? 0 : prod_probe_mpfr_bits(probe);
#endif
    if (first_out) *first_out = probe; else expr_free(probe);
    expr_free(first_val);
    iter_spec_restore(s->var, saved);
    if (!autocompile_enabled()) return NULL;
#ifdef USE_MPFR
    if (mbits > 0 && !is_real && s->imin->type == EXPR_INTEGER
        && s->imax->type == EXPR_INTEGER && s->di->type == EXPR_INTEGER
        && s->di->data.integer != 0 && nterms <= 1.0e7)
        return product_try_compiled_mpfr(f, s, mbits, s->imin->data.integer,
                                         s->imax->data.integer, s->di->data.integer);
#endif
    if (!inexact) return NULL;

    if (!is_real) {
        if (s->imin->type != EXPR_INTEGER || s->imax->type != EXPR_INTEGER
            || s->di->type != EXPR_INTEGER)
            return NULL;

        int nspec = (s->di->data.integer == 1) ? 3 : 4;
        Expr* spec_args[4];
        spec_args[0] = expr_copy(s->var);
        spec_args[1] = expr_copy(s->imin);
        spec_args[2] = expr_copy(s->imax);
        if (nspec == 4) spec_args[3] = expr_copy(s->di);
        Expr* spec = expr_new_function(expr_new_symbol(SYM_List), spec_args, nspec);
        Expr* whole_args[2] = { expr_copy(f), spec };
        Expr* whole = expr_new_function(expr_new_symbol(SYM_Product), whole_args, 2);
        cvm_fpflags_clear();
        Expr* total = autocompile_eval_closed(whole);
        /* the compiled loop stopped at a timeout / trip / interrupt (its
         * back-edge poll): end with the abort, not the enumeration */
        if (!total && autocompile_stop_requested()) { expr_free(whole); return autocompile_stop_result(); }
        expr_free(whole);
        /* Any underflow in the compiled product: the interpreter answers (S6). */
        if (total && cvm_fpflags_raised()) { expr_free(total); return NULL; }
        return total;
    }

    AutoCompiled* ac = autocompile_new(f, (const Expr* const*)&s->var, 1);
    if (!ac) return NULL;
    cvm_fpflags_clear();
    double _Complex acc = 1.0;
    double val = min_val;
    int64_t count = 0;
    bool ok = iter_real_by_count(min_val, max_val, di_val);   /* by count: iter.h */
    size_t rn = ok ? iter_real_count(min_val, max_val, di_val) : 0;
    bool stopped = false;
    for (size_t rk = 0; ok && rk < rn; rk++) {
        if (AUTOCOMPILE_STOP_DUE()) { ok = false; stopped = true; break; }
        val = iter_real_at(min_val, max_val, di_val, rk);
        if (count >= PRODUCT_MAX_COMPILED_TERMS) { ok = false; break; }
        double _Complex y;
        if (!autocompiled_eval_complex(ac, &val, &y)) { ok = false; break; }
        acc *= y;
        count++;
    }
    autocompiled_free(ac);
    /* a timeout / trip / interrupt ends the sum with the abort: the
     * interpreter's enumeration is not started on the same work */
    if (stopped) return autocompile_stop_result();
    if (!ok) return NULL;
    /* Any underflow -- of a factor or of the running product -- costs the
     * product its relative accuracy (Product[1.*^-100, {i, 5}] was 0.): the
     * interpreter keeps such values at machine precision in MPFR instead
     * (numeric-tower review S6). */
    if (cvm_fpflags_raised()) return NULL;
    double re = creal(acc), im = cimag(acc);
    if (!isfinite(re) || !isfinite(im)) return NULL;
    return im == 0.0 ? expr_new_real(re)
                     : make_complex(expr_new_real(re), expr_new_real(im));
}

static Expr* product_spec_scoped(Expr* f, IterSpec s, ProdMethod method);

/* Thread a List body over its parts: Product[{f1, ..., fm}, spec] is
 * {Product[f1, spec], ..., Product[fm, spec]} (the finite enumeration already
 * gives this through Times of lists; the closed-form paths see one body at a
 * time).  `one(part, ctx)` closes one part or returns NULL; a part that does
 * not close is kept as the held Product[part, spec_expr].  Returns NULL (the
 * whole call stays held) when no part closes. */
static Expr* product_thread_list(Expr* f, Expr* spec_expr,
                                 Expr* (*one)(Expr*, void*), void* ctx) {
    size_t m = f->data.function.arg_count;
    Expr** parts = malloc(sizeof(Expr*) * (m ? m : 1));
    bool any = false;
    for (size_t i = 0; i < m; i++) {
        Expr* r = one(f->data.function.args[i], ctx);
        if (r) any = true;
        else r = expr_new_function(expr_new_symbol(SYM_Product),
                     (Expr*[]){ expr_copy(f->data.function.args[i]),
                                expr_copy(spec_expr) }, 2);
        parts[i] = r;
    }
    if (!any) {
        for (size_t i = 0; i < m; i++) expr_free(parts[i]);
        free(parts);
        return NULL;
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), parts, m);
    free(parts);
    return out;
}

typedef struct { Expr* var; ProdMethod method; } ProdIndefCtx;
static Expr* product_indef_part(Expr* part, void* vctx) {
    ProdIndefCtx* c = (ProdIndefCtx*)vctx;
    return dispatch_indef(c->method, part, c->var);
}

static Expr* product_one_spec(Expr* f, Expr* spec, ProdMethod method) {
    /* Indefinite form Product[f, i]: spec is a bare symbol. */
    if (spec->type == EXPR_SYMBOL) {
        Expr* var = spec;
        if (head_is_name(f, SYM_List)) {
            ProdIndefCtx c = { var, method };
            return product_thread_list(f, spec, product_indef_part, &c);
        }
        return dispatch_indef(method, f, var);
    }

    IterSpec s;
    if (!iter_spec_parse_lattice(spec, &s)) return NULL;
    {   /* a Throw out of an iterator bound leaves the call (audit For#1 class) */
        Expr* u = iter_spec_take_unwind(&s);
        if (u) { iter_spec_free(&s); return u; }
    }

    /* A single-element iterator {c}: c copies of the body (c real), or the
     * indefinite form (c a free symbol); see iter_count_spec_for_sum.  A
     * bare count without braces stays unevaluated, as in the reference. */
    if (s.kind == ITER_KIND_COUNT) {
        Expr* conv = NULL;
        IterCountKind k = iter_count_spec_for_sum(spec, &s, "Product", "Product`Private`count$", &conv);
        iter_spec_free(&s);
        Expr* r = NULL;
        if (k == ITER_COUNT_INDEFINITE) {
            r = dispatch_indef(method, f, conv);
        } else if (k == ITER_COUNT_RANGE) {
            r = product_one_spec(f, conv, method);
            /* the dummy never occurs in f, so an answer that mentions it is an
             * unevaluated range form: keep the original call instead */
            if (r && iter_expr_mentions_symbol(r, conv->data.function.args[0]->data.symbol.name)) {
                expr_free(r);
                r = NULL;
            }
        }
        if (conv) expr_free(conv);
        return r;
    }

    /* Localise the iterator, Block-style, for everything Product does with
     * the held body from here on (the bounds above were evaluated with the
     * caller's binding visible, as they must be).  Before issue 149 only the
     * enumeration, the closed-form dispatch and the convergence test were
     * shadowed; the final symbolic dispatch and the body analyses ran with an
     * outer value of the index visible.  See sum_one_spec. */
    Expr* scoped_var = expr_copy(s.var);
    IterShadow scope = iter_spec_shadow(scoped_var);
    Expr* r = product_spec_scoped(f, s, method);   /* consumes s */
    iter_spec_restore(scoped_var, scope);
    expr_free(scoped_var);
    return r;
}

/* Factors scanned for an exact zero ahead of an infinite product. */
#define PROD_ZERO_SCAN 32

/* True when one of the factors f(imin), ..., f(imin + PROD_ZERO_SCAN - 1) is
 * exactly 0, none of the scanned factors is non-finite, and the factor has
 * no integer pole at or after imin.  fe is the evaluated body, var unbound. */
/* Exact values of the factor at k <= imin + PROD_ZERO_SCAN stay small: no
 * power whose base and exponent both involve k ((1 + 1/k^2)^(k^2) is a
 * rational of ~10^4 digits at k = 32, and much worse for its neighbours),
 * and no exponent beyond affine in k unless the base is a root of unity
 * that evaluates by parity (2^(2^k) at k = 32 has 4*10^9 bits, (-1)^(2^k)
 * is 1). */
static bool prod_zero_scan_cheap(const Expr* e, Expr* var) {
    if (e->type != EXPR_FUNCTION) return true;
    if (head_is_name(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* b = e->data.function.args[0];
        Expr* x = e->data.function.args[1];
        if (!prod_free_of(x, var)) {
            if (!prod_free_of(b, var)) return false;
            bool unit = (b->type == EXPR_INTEGER && b->data.integer == -1)
                        || head_is_name(b, SYM_Complex);
            if (!unit) {
                Expr* d2 = prod_eval("D", (Expr*[]){ prod_eval("D",
                               (Expr*[]){ expr_copy(x), expr_copy(var) }, 2),
                               expr_copy(var) }, 2);
                bool affine = d2->type == EXPR_INTEGER && d2->data.integer == 0;
                expr_free(d2);
                if (!affine) return false;
            }
        }
    }
    if (!prod_zero_scan_cheap(e->data.function.head, var)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!prod_zero_scan_cheap(e->data.function.args[i], var)) return false;
    return true;
}

static bool prod_zero_factor_on_range(Expr* fe, Expr* var, Expr* imin) {
    if (internal_contains_inexact(fe)) return false;
    if (!prod_zero_scan_cheap(fe, var)) return false;
    int64_t lo = imin->data.integer;
    if (lo > INT64_MAX - PROD_ZERO_SCAN) return false;
    int64_t poles[64];
    size_t np = sum_integer_poles(fe, var, poles, 64);
    for (size_t i = 0; i < np; i++)
        if (poles[i] >= lo) return false;
    bool zero = false;
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    for (int64_t j = 0; j < PROD_ZERO_SCAN; j++) {
        Expr* kv = expr_new_integer(lo + j);
        Expr* v = prod_subst(fe, var, kv);
        expr_free(kv);
        bool nonfinite = !v || is_indeterminate_sym(v) || is_complex_infinity_sym(v)
                         || head_is_name(v, SYM_DirectedInfinity)
                         || (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Infinity);
        bool z = v && v->type == EXPR_INTEGER && v->data.integer == 0;
        if (v) expr_free(v);
        if (nonfinite) { zero = false; break; }
        if (z) zero = true;
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);
    return zero;
}

typedef struct { const IterSpec* s; ProdMethod method; } ProdSpecCtx;
/* One part of a threaded List body over a copy of the (unit-step RANGE) spec. */
static Expr* product_spec_part(Expr* part, void* vctx) {
    ProdSpecCtx* c = (ProdSpecCtx*)vctx;
    IterSpec cp = { expr_copy(c->s->var), ITER_KIND_RANGE, expr_copy(c->s->imin),
                    expr_copy(c->s->imax), expr_copy(c->s->di), NULL, NULL };
    return product_spec_scoped(part, cp, c->method);
}

/* A closed form over symbolic finite bounds can be undefined where the range
 * is empty although the product there is 1: Product[n^k, {k, 1, n}] is
 * n^(n (n + 1)/2), 0^0 at n = 0.  Solve the empty-range condition
 * imax - imin + 1 == 0 for one bound symbol s (coefficient +-1), and when the
 * closed form is Indeterminate or ComplexInfinity there, return
 * Piecewise[{{1, s == s0}}, cf].  Consumes cf. */
static Expr* product_guard_empty_range(Expr* cf, Expr* imin, Expr* imax) {
    if (!cf) return NULL;
    Expr* count = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                      (Expr*[]){ expr_copy(imax), expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_new_integer(-1), expr_copy(imin) }, 2),
                          expr_new_integer(1) }, 3));
    Expr* vars = eval_and_free(expr_new_function(expr_new_symbol("Variables"),
                     (Expr*[]){ expr_copy(count) }, 1));
    Expr* out = cf;
    if (head_is_name(vars, SYM_List) && vars->data.function.arg_count >= 1) {
        Expr* sv = vars->data.function.args[0];
        Expr* c1 = eval_and_free(expr_new_function(expr_new_symbol("Coefficient"),
                       (Expr*[]){ expr_copy(count), expr_copy(sv) }, 2));
        int sgn = (c1->type == EXPR_INTEGER && c1->data.integer == 1) ? 1
                : (c1->type == EXPR_INTEGER && c1->data.integer == -1) ? -1 : 0;
        expr_free(c1);
        if (sgn != 0) {
            /* s0 = s - count/c1 */
            Expr* s0 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                           (Expr*[]){ expr_copy(sv), expr_new_function(expr_new_symbol(SYM_Times),
                               (Expr*[]){ expr_new_integer(-sgn), expr_copy(count) }, 2) }, 2));
            if (prod_free_of(s0, sv)) {
                unsigned long fired0 = mth_msg_fired_count();
                mth_msg_suppress_push();
                Expr* v = prod_subst(cf, sv, s0);
                mth_msg_suppress_pop();
                mth_msg_fired_restore(fired0);
                Expr* bad_ind = eval_and_free(expr_new_function(expr_new_symbol("FreeQ"),
                    (Expr*[]){ expr_copy(v), expr_new_symbol("Indeterminate") }, 2));
                Expr* bad_inf = eval_and_free(expr_new_function(expr_new_symbol("FreeQ"),
                    (Expr*[]){ expr_copy(v), expr_new_symbol("ComplexInfinity") }, 2));
                bool bad = !(bad_ind->type == EXPR_SYMBOL && bad_ind->data.symbol.name == SYM_True)
                        || !(bad_inf->type == EXPR_SYMBOL && bad_inf->data.symbol.name == SYM_True);
                expr_free(bad_ind); expr_free(bad_inf); expr_free(v);
                if (bad) {
                    Expr* cond = expr_new_function(expr_new_symbol(SYM_Equal),
                                     (Expr*[]){ expr_copy(sv), expr_copy(s0) }, 2);
                    Expr* pair = expr_new_function(expr_new_symbol(SYM_List),
                                     (Expr*[]){ expr_new_integer(1), cond }, 2);
                    Expr* cases = expr_new_function(expr_new_symbol(SYM_List), &pair, 1);
                    out = expr_new_function(expr_new_symbol(SYM_Piecewise),
                              (Expr*[]){ cases, cf }, 2);
                }
            }
            expr_free(s0);
        }
    }
    expr_free(vars);
    expr_free(count);
    return out;
}

/* A non-unit integer step over a symbolic or infinite range, {k, a, b, s}:
 * the lattice k = a + s j, j = 0, 1, ..., Floor[(b - a)/s] (Infinity when b
 * is the infinity in the direction of the step), turns it into the unit-step
 * product of f(a + s j) that the closed-form stages and the convergence gate
 * are written for.  The index symbol is reused for j (it is localised).
 *   Product[1 - 1/k^2, {k, 2, Infinity, 2}]  ->  2/Pi
 *   Product[k, {k, 1, n, 2}]  ->  a Pochhammer form in Floor[(n - 1)/2]
 * A symbolic step, a start at an infinity, or a bound that mentions the
 * index stays held.  Consumes s. */
static Expr* product_nonunit_step(Expr* f, IterSpec s, ProdMethod method) {
    Expr* r = NULL;
    if (s.var->type != EXPR_SYMBOL || s.di->type != EXPR_INTEGER || s.di->data.integer == 0
        || is_neg_infinity_form(s.imin)
        || (s.imin->type == EXPR_SYMBOL && s.imin->data.symbol.name == SYM_Infinity)
        || iter_expr_mentions_symbol(s.imin, s.var->data.symbol.name)
        || iter_expr_mentions_symbol(s.imax, s.var->data.symbol.name)) {
        iter_spec_free(&s);
        return NULL;
    }
    int64_t step = s.di->data.integer;
    bool pos_inf = s.imax->type == EXPR_SYMBOL && s.imax->data.symbol.name == SYM_Infinity;
    bool neg_inf = is_neg_infinity_form(s.imax);
    if (step == -1 && !pos_inf) {
        /* {k, b, a, -1} runs over the same factors as {k, a, b}: Product
         * commutes, and with the integer-bound convention of the unit-step
         * stages (Product[k, {k, 1, n}] is n!, not a Floor form) the
         * descending Product[k, {k, n, 1, -1}] is n! as well. */
        IterSpec up = { expr_copy(s.var), ITER_KIND_RANGE, expr_copy(s.imax),
                        expr_copy(s.imin), expr_new_integer(1), NULL, NULL };
        iter_spec_free(&s);
        return product_spec_scoped(f, up, method);
    }
    Expr* upper;
    if (pos_inf || neg_inf) {
        /* the wrong-way infinity is an empty range in the reference; held */
        if ((pos_inf && step < 0) || (neg_inf && step > 0)) { iter_spec_free(&s); return NULL; }
        upper = expr_new_symbol(SYM_Infinity);
    } else {
        upper = prod_eval("Floor", (Expr*[]){ prod_eval("Times", (Expr*[]){
                    prod_eval("Plus", (Expr*[]){ expr_copy(s.imax), prod_eval("Times",
                        (Expr*[]){ expr_new_integer(-1), expr_copy(s.imin) }, 2) }, 2),
                    prod_eval("Power", (Expr*[]){ expr_copy(s.di), expr_new_integer(-1) }, 2) }, 2) }, 1);
    }
    Expr* kk = prod_eval("Plus", (Expr*[]){ expr_copy(s.imin), prod_eval("Times",
                   (Expr*[]){ expr_copy(s.di), expr_copy(s.var) }, 2) }, 2);
    Expr* fj = expr_new_function(expr_new_symbol(SYM_ReplaceAll), (Expr*[]){
                   expr_copy(f), expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_copy(s.var), kk }, 2) }, 2);   /* held body, rewritten */
    Expr* fje = evaluate(fj);
    expr_free(fj);
    IterSpec js = { expr_copy(s.var), ITER_KIND_RANGE, expr_new_integer(0), upper,
                    expr_new_integer(1), NULL, NULL };
    iter_spec_free(&s);
    r = product_spec_scoped(fje, js, method);   /* consumes js */
    expr_free(fje);
    return r;
}

/* The body of product_one_spec once the iterator is localised: a LIST or
 * RANGE spec `s` (owned; freed on every path), with s.var unbound. */
static Expr* product_spec_scoped(Expr* f, IterSpec s, ProdMethod method) {
    if (s.kind == ITER_KIND_LIST) {
        Expr* r = expand_list(f, s.var, &s);
        iter_spec_free(&s);
        return r;
    }

    /* RANGE: finite numeric span -> explicit expansion; otherwise closed form. */
    double min_val, max_val, di_val;
    bool is_real, is_inf;
    bool numeric = iter_spec_resolve_numeric(&s, /*allow_inf=*/true,
                                             &min_val, &max_val, &di_val,
                                             &is_real, &is_inf);
    /* An indexed iterator variable (v[1]) is only enumerated: the closed-form
     * and compiled paths work on a symbol. A symbolic or infinite range over
     * one is left unevaluated. */
    if (iter_var_is_indexed(s.var)) {
        Expr* r = (numeric && !is_inf)
                      ? expand_range(f, s.var, s.imin, s.imax, s.di, min_val, max_val, di_val, is_real)
                      : NULL;
        iter_spec_free(&s);
        return r;
    }
    if (numeric && !is_inf) {
        /* Closed form first: for a unit-step, non-empty, integer-bounded range
         * a rational/geometric body collapses to g(imax+1)/g(imin), whose cost
         * is independent of the span width -- far cheaper than evaluating the
         * body once per factor.  Guards (all required):
         *   - !is_real:  integer bounds/step, no float edge cases;
         *   - di_val==1: the unit-step anti-quotient is invalid for di != 1;
         *   - min<=max:  empty ranges must fold to 1 via expansion, not the
         *                telescoping form (which would give a wrong value).
         * The iterator is shadowed because Product is HoldAll. */
        /* A body whose symbolic evaluation collapses an index predicate (EvenQ,
         * PrimeQ, ...) has no valid telescoping form -- the cascade would
         * multiply the wrong factor -- so it must enumerate regardless of span. */
        bool index_pred_body =
            prod_body_has_index_predicate(f, s.var->data.symbol.name);

        /* An inexact (machine-number) body first takes the compiled loop: its
         * closed form would only be evaluated at the same machine numbers, and
         * the closed-form cascade alone cost 11 ms for
         * Product[1 - z^k, {k, 1, 1000}] at a complex z (a q-Pochhammer
         * recognised, then evaluated), where the native loop takes
         * microseconds -- the whole cost of a contour integral that samples
         * such a product thousands of times.  An exact body declines at the
         * one-term probe and keeps the exact closed form. */
        Expr* first = NULL;
        Expr* comp = product_try_compiled(f, &s, min_val, max_val, di_val, is_real, &first);
        if (comp) { if (first) expr_free(first); iter_spec_free(&s); return comp; }
        /* A short range is enumerated before the closed-form cascade, as the
         * reference does ("i is assigned a sequence of values, with f
         * evaluated for each"): the cascade evaluates the body at a symbolic
         * index, so a body with side effects ran the wrong number of times
         * (k = 0; Product[k++; 2, {i, 4}] left k == 3).  Longer ranges keep the
         * closed form first, where it is far cheaper than multiplying out
         * every exact factor (Product[k, {k, 10^5}] is a Factorial). */
        double nterms = (max_val - min_val) / di_val + 1.0;
        bool enumerate_first = nterms <= (double)PRODUCT_ENUMERATE_MAX;
        /* A machine-number body (inexact at the first index) is multiplied
         * out in index order, whatever the span -- the interpreter's own
         * answer, and the compiled loop's when that runs.  Its closed form
         * is an exact transcription of approximate factors:
         * Product[1. + 1./i^2, {i, 10^5}] became a Gamma-function form whose
         * evaluation left a Times of a ~10^6-digit rational and an
         * arbitrary-precision complex zero, instead of 3.6760411499635275.
         * This also covers the compiled path declining (an underflow, a body
         * that does not lower, more than 10^7 MPFR factors) and automatic
         * compilation being off. */
        bool inexact_body = prod_body_probe_inexact(first);
#ifdef USE_MPFR
        /* likewise an arbitrary-precision number: Product[N[1 + 1/i^2, 30],
         * {i, 20000}] was 3.67589...`30. + 0``154674.6 I */
        inexact_body = inexact_body || prod_probe_mpfr_bits(first) > 0;
#endif
        if (!is_real && di_val == 1.0 && min_val <= max_val && !index_pred_body
            && !enumerate_first && !inexact_body) {
            if (first) { expr_free(first); first = NULL; }
            IterShadow saved = iter_spec_shadow(s.var);
            Expr* cf = dispatch_def(method, f, s.var, s.imin, s.imax);
            iter_spec_restore(s.var, saved);
            if (cf) { iter_spec_free(&s); return cf; }
        }
        Expr* r = expand_range_first(f, s.var, s.imin, s.imax, s.di,
                                     min_val, max_val, di_val, is_real, first);
        if (r) { iter_spec_free(&s); return r; }
        /* Span too large to enumerate: an ordinary body may still telescope, but
         * an index-predicate body would give the wrong closed form, so leave the
         * Product unevaluated instead. */
        if (index_pred_body) { iter_spec_free(&s); return NULL; }
        /* span too large: fall through to closed form */
    }

    /* Symbolic / Infinity / over-wide ranges: only the closed-form stages
     * remain, and they assume a unit step.  A non-unit integer step is
     * rewritten onto the unit lattice k = imin + step j first (never passed
     * to a stage, which would emit the wrong step-1 result). */
    if (!is_unit_step(s.di)) return product_nonunit_step(f, s, method);

    /* A List body is threaded over its parts, each through the closed-form
     * paths below: Product[{k, k^2}, {k, 1, n}] is {n!, n!^2}. */
    if (head_is_name(f, SYM_List) && s.var->type == EXPR_SYMBOL) {
        ProdSpecCtx c = { &s, method };
        Expr* spec_expr = expr_new_function(expr_new_symbol(SYM_List),
                              (Expr*[]){ expr_copy(s.var), expr_copy(s.imin),
                                         expr_copy(s.imax) }, 3);
        Expr* r = product_thread_list(f, spec_expr, product_spec_part, &c);
        expr_free(spec_expr);
        iter_spec_free(&s);
        return r;
    }

    /* A lower bound of -Infinity is reflected, k -> -k, onto the k >= -b
     * product the convergence gate and the stages are written for; a
     * bilateral range is split at 0 into Product[f(k), {k, 0, Infinity}] *
     * Product[f(-k), {k, 1, Infinity}], each half through the gate.  Before,
     * the range reached the stages unchanged and the telescoping/rational
     * forms g(imax+1)/g(imin) were evaluated at imin = -Infinity:
     * Product[1 - 1/k^2, {k, -Infinity, -2}] was Indeterminate (it is 1/2). */
    if (is_neg_infinity_form(s.imin) && s.var->type == EXPR_SYMBOL) {
        Expr* negk = expr_new_function(expr_new_symbol(SYM_Times),
                         (Expr*[]){ expr_new_integer(-1), expr_copy(s.var) }, 2);
        Expr* fr = prod_subst(f, s.var, negk);
        expr_free(negk);
        bool bilateral = s.imax->type == EXPR_SYMBOL
                         && s.imax->data.symbol.name == SYM_Infinity;
        Expr* r = NULL;
        if (bilateral) {
            IterSpec lo = { expr_copy(s.var), ITER_KIND_RANGE, expr_new_integer(0),
                            expr_new_symbol(SYM_Infinity), expr_new_integer(1),
                            NULL, NULL };
            IterSpec hi = { expr_copy(s.var), ITER_KIND_RANGE, expr_new_integer(1),
                            expr_new_symbol(SYM_Infinity), expr_new_integer(1),
                            NULL, NULL };
            Expr* ra = product_spec_scoped(f, lo, method);
            Expr* rb = ra ? product_spec_scoped(fr, hi, method) : NULL;
            if (!ra) iter_spec_free(&hi);   /* hi is consumed only when used */
            if (ra && rb) {
                Expr* prod = expr_new_function(expr_new_symbol(SYM_Times),
                                 (Expr*[]){ ra, rb }, 2);   /* adopts ra, rb */
                r = evaluate(prod);
                expr_free(prod);
                if (r && (is_indeterminate_sym(r) || head_is_name(r, SYM_Product))) {
                    expr_free(r); r = NULL;
                }
            } else {
                if (ra) expr_free(ra);
                if (rb) expr_free(rb);
            }
        } else {
            Expr* nb = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy(s.imax) }, 2);
            IterSpec rs = { expr_copy(s.var), ITER_KIND_RANGE, evaluate(nb),
                            expr_new_symbol(SYM_Infinity), expr_new_integer(1),
                            NULL, NULL };
            expr_free(nb);
            r = product_spec_scoped(fr, rs, method);
        }
        expr_free(fr);
        iter_spec_free(&s);
        return r;
    }

    /* An infinite product is classified once, before any stage runs (the
     * stages close continuations: Product[1 - 2^k, ...] was QPochhammer[2, 2],
     * Product[E^(-k), ...] 0 with no gate).  As in the reference: a product
     * that tends to 0 IS 0; one that tends to Infinity or has no limit is
     * Product::div and stays held; UNKNOWN (a symbolic q) lets the stages run.
     * A pole of the factor on the range keeps a "0" verdict from applying. */
    int saved_div = g_product_div_reported;
    g_product_div_reported = 0;
    if (s.imax->type == EXPR_SYMBOL && s.imax->data.symbol.name == SYM_Infinity
        && g_product_verify_convergence && s.var->type == EXPR_SYMBOL) {
        IterShadow saved = iter_spec_shadow(s.var);
        Expr* fe = evaluate(f);
        /* An exact zero factor on the range makes every later partial
         * product 0, so the product is 0 whatever its tail does -- provided
         * no factor on the range is a pole (0 * ComplexInfinity).  The gate
         * and the stages read the tail only: Product[1 - 1/k^3, {k, 1,
         * Infinity}] was held, Product[1 - (-1)^k, ...] QPochhammer[1, -1]. */
        if (s.imin->type == EXPR_INTEGER && prod_zero_factor_on_range(fe, s.var, s.imin)) {
            expr_free(fe);
            iter_spec_restore(s.var, saved);
            g_product_div_reported = saved_div;
            iter_spec_free(&s);
            return expr_new_integer(0);
        }
        /* The gate's Limit / Sum / comparison probes are internal: their
         * Power::infy, Sum::div, Greater::nord must reach neither the user
         * nor an enclosing Check[] (which then took the failure branch on a
         * correct answer).  The verdict itself is reported as Product::div
         * below, outside the region. */
        unsigned long fired0 = mth_msg_fired_count();
        mth_msg_suppress_push();
        ProductConvergence pc = product_convergence(fe, s.var);
        mth_msg_suppress_pop();
        mth_msg_fired_restore(fired0);
        bool pole_on_range = false;
        if (pc == PROD_CONV_ZERO && s.imin->type == EXPR_INTEGER) {
            int64_t poles[64];
            size_t np = sum_integer_poles(fe, s.var, poles, 64);
            for (size_t i = 0; i < np; i++)
                if (poles[i] >= s.imin->data.integer) pole_on_range = true;
        }
        expr_free(fe);
        iter_spec_restore(s.var, saved);
        if (pc == PROD_CONV_DIV) {
            prod_warn_div();
            g_product_div_reported = saved_div;
            iter_spec_free(&s);
            return NULL;
        }
        if (pc == PROD_CONV_ZERO && !pole_on_range) {
            g_product_div_reported = saved_div;
            iter_spec_free(&s);
            return expr_new_integer(0);
        }
    }

    Expr* r = dispatch_def(method, f, s.var, s.imin, s.imax);
    g_product_div_reported = saved_div;
    if (r && !(s.imax->type == EXPR_SYMBOL && s.imax->data.symbol.name == SYM_Infinity))
        r = product_guard_empty_range(r, s.imin, s.imax);
    iter_spec_free(&s);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Entry point                                                        */
/* ------------------------------------------------------------------ */

Expr* builtin_product(Expr* res) {
    /* An Assumptions -> lo < x < hi option is read as the Inequality it
     * abbreviates (the assumption readers are written against Inequality). */
    { Expr* cc = comparison_chains_assumptions_call(res); if (cc) return cc; }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2)
        return NULL;

    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;

    /* Split trailing options from the leading body+specs. */
    ProdMethod method = PROD_METHOD_AUTOMATIC;
    int verify = 1;                      /* VerifyConvergence (default True) */
    size_t nspecs_end = argc;            /* one past the last non-option arg */
    for (size_t i = argc; i > 1; i--) {
        if (is_option(a[i - 1])) {
            ProdMethod m = parse_method_option(a[i - 1]);
            if (m == PROD_METHOD_INVALID) return NULL;
            if (m != PROD_METHOD_AUTOMATIC) method = m;
            /* VerifyConvergence -> False disables the infinite-product gate. */
            Expr* opt = a[i - 1];
            if (opt->data.function.args[0]->data.symbol.name == SYM_VerifyConvergence
                    && opt->data.function.args[1]->type == EXPR_SYMBOL
                    && opt->data.function.args[1]->data.symbol.name == SYM_False)
                verify = 0;
            nspecs_end = i - 1;
        } else {
            break;
        }
    }
    /* a[0] = body; a[1 .. nspecs_end-1] = iterator specs. */
    if (nspecs_end < 2) return NULL;

    /* Assumptions -> a: evaluate the product with the option removed inside
     * Block[{$Assumptions = $Assumptions && a}, ...], so every stage and the
     * convergence gate that asks Refine/Simplify a question sees it (a
     * q-product's |q| < 1, a parameter's sign).  Block is restored by a
     * TimeConstrained unwind, which a C global would not be.  A product that
     * stays held keeps its original form, option included. */
    for (size_t i = nspecs_end; i < argc; i++) {
        Expr* opt = a[i];
        if (!(opt->data.function.args[0]->type == EXPR_SYMBOL
              && opt->data.function.args[0]->data.symbol.name == SYM_Assumptions))
            continue;
        Expr** in = malloc(sizeof(Expr*) * argc);
        size_t w = 0;
        for (size_t j = 0; j < argc; j++)
            if (j != i) in[w++] = expr_copy(a[j]);
        Expr* call = expr_new_function(expr_new_symbol(SYM_Product), in, w);
        free(in);
        Expr* conj = expr_new_function(expr_new_symbol(SYM_And),
                         (Expr*[]){ expr_new_symbol("$Assumptions"),
                                    expr_copy(opt->data.function.args[1]) }, 2);
        Expr* conj_v = evaluate(conj);   /* before the frame unsets it */
        expr_free(conj);
        Expr* set = expr_new_function(expr_new_symbol(SYM_Set),
                        (Expr*[]){ expr_new_symbol("$Assumptions"), conj_v }, 2);
        /* C-side Block (not evaluate(Block[...])): a held result must not be
         * re-evaluated outside the frame, where the assumption is gone. */
        void* frame = mth_block_enter((Expr* const*)&set, 1);
        Expr* thrown = mth_block_thrown(frame);
        Expr* r = thrown ? thrown : builtin_product(call);
        mth_block_leave(frame);
        expr_free(set);
        expr_free(call);
        return r;
    }
    size_t nspecs = nspecs_end - 1;

    Expr* f = a[0];

    /* Product#2: an iterator that is a number, a string or {} (or a list of
     * more than four parts) is malformed -- Product::itform, unevaluated. */
    for (size_t i = 1; i < nspecs_end; i++) {
        Expr* sp = a[i];
        bool bad = sp->type == EXPR_INTEGER || sp->type == EXPR_BIGINT ||
                   sp->type == EXPR_REAL || sp->type == EXPR_STRING ||
                   head_is(sp, SYM_Rational) ||
                   (head_is(sp, SYM_List) && (sp->data.function.arg_count == 0 ||
                                              sp->data.function.arg_count > 4));
        /* {1, 2, 3}: the first part of an iterator list must be the variable
         * (or a single count {c}); a raw number there is Product::itraw. */
        if (!bad && head_is(sp, SYM_List) && sp->data.function.arg_count >= 2) {
            Expr* v0 = sp->data.function.args[0];
            if (v0->type == EXPR_INTEGER || v0->type == EXPR_BIGINT ||
                v0->type == EXPR_REAL || v0->type == EXPR_STRING ||
                head_is(v0, SYM_Rational) || head_is(v0, SYM_Complex)) {
                char* vs = expr_to_string(v0);
                mth_message("Product", "itraw", "Raw object %s cannot be used as an "
                            "iterator.", vs ? vs : "");
                free(vs);
                return NULL;
            }
        }
        if (bad) {
            char* ss = expr_to_string(sp);
            mth_message("Product", "itform", "Argument %s at position %zu does not have "
                        "the correct form for an iterator.", ss ? ss : "", i + 1);
            free(ss);
            return NULL;
        }
    }

    /* Apply VerifyConvergence for the duration of this evaluation; nested
     * Product re-evaluations save/restore their own value. */
    int saved_vc = g_product_verify_convergence;
    g_product_verify_convergence = verify;

    /* Multiple iterators: rewrite Product[f, s1, ..., sk, opts] as
     *   Product[Product[f, sk, opts], s1, ..., s_{k-1}, opts]
     * and re-evaluate.  The inner product is fully evaluated under each binding
     * of the outer variables, so outer bounds may depend on inner variables. */
    if (nspecs > 1) {
        size_t nopts = argc - nspecs_end;

        /* inner = Product[f, sk, opts...] */
        Expr** in = malloc(sizeof(Expr*) * (2 + nopts));
        in[0] = expr_copy(f);
        in[1] = expr_copy(a[nspecs_end - 1]);
        for (size_t k = 0; k < nopts; k++) in[2 + k] = expr_copy(a[nspecs_end + k]);
        Expr* inner = expr_new_function(expr_new_symbol(SYM_Product), in, 2 + nopts);
        free(in);

        /* outer = Product[inner, s1, ..., s_{k-1}, opts...] */
        size_t outc = 1 + (nspecs - 1) + nopts;
        Expr** out = malloc(sizeof(Expr*) * outc);
        size_t w = 0;
        out[w++] = inner;
        for (size_t i = 1; i < nspecs; i++) out[w++] = expr_copy(a[i]);
        for (size_t k = 0; k < nopts; k++) out[w++] = expr_copy(a[nspecs_end + k]);
        Expr* outer = expr_new_function(expr_new_symbol(SYM_Product), out, outc);
        free(out);

        Expr* r = evaluate(outer);
        expr_free(outer);
        g_product_verify_convergence = saved_vc;
        return r;
    }

    Expr* r = product_one_spec(f, a[1], method);
    g_product_verify_convergence = saved_vc;
    return r;
}

void product_init(void) {
    symtab_add_builtin("Product", builtin_product);
    symtab_get_def("Product")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    /* Docstring lives in info.c (info_init), per the contributor brief. */

    /* Sub-algorithm stages (registered as Product`Telescoping,
     * Product`Rational, Product`Geometric, ...).  Added incrementally; the
     * cascade tolerates absent stages (Product`QProduct and Product`Infinite
     * are wired in their own phases and simply fall through until then). */
    void product_telescoping_init(void);
    product_telescoping_init();
    void product_rational_init(void);
    product_rational_init();
    void product_geometric_init(void);
    product_geometric_init();
    void product_qproduct_init(void);
    product_qproduct_init();
    void product_special_init(void);
    product_special_init();
    void product_infinite_init(void);
    product_infinite_init();
    void product_cantor_init(void);
    product_cantor_init();
    void product_viete_init(void);
    product_viete_init();
    void product_eulerprime_init(void);
    product_eulerprime_init();
    void product_rational_infinite_init(void);
    product_rational_infinite_init();
    void product_besselzero_init(void);
    product_besselzero_init();
    void product_logsum_init(void);
    product_logsum_init();
    void product_finite_init(void);
    product_finite_init();
}
