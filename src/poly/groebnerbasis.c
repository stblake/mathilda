/* groebnerbasis.c
 *
 * `GroebnerBasis[polys, vars]` and `GroebnerBasis[polys, mainVars,
 * elimVars]` -- the user-facing entry point that drives the Buchberger
 * core in groebner.c.  See SPEC.md and docs/spec/builtins/arithmetic-
 * and-algebra.md for the surface this implements.
 *
 * Supported options (others emit `GroebnerBasis::nimpl`):
 *   MonomialOrder      -> Lexicographic            (default)
 *                       | DegreeReverseLexicographic
 *                       | EliminationOrder         (forced by the 3-arg form)
 *   CoefficientDomain  -> Rationals | Automatic    (default)
 *   Method             -> Automatic (default) | "F4" | "F5" | "Buchberger"
 *                       | "GroebnerWalk"
 *                       | {method, "Certify" -> True | False}: False takes
 *                         the unproven lift over Q for this call only
 *                         (gb_flint.h, gb_flint_unproven_enter)
 */

#include "common.h"   /* equation_lists_call */
#include "groebnerbasis.h"
#include "linkedlist.h"

#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "eval.h"
#include "gbmod.h"
#include "gb_flint.h"  /* gb_flint_lex_inexact, gb_flint_force_modular_counter */
#include "gb_f4.h"     /* gb_f4_off_counter, gb_f4_hits */
#include "gb_f5.h"     /* gb_f5_counter, gb_f5_hits */
#include "gb_prof.h"   /* MATHILDA_GB_PROFILE */
#include "gb_ratfun.h" /* gb_ratfun_modular: RationalFunctions by interpolation */
#include "core.h"      /* tc_register_unwind_counter */
#include "groebner.h"
#include "internal.h"
#include "rationalize.h"
#include "sym_names.h"
#include "symtab.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "numeric.h"   /* expr_is_numeric_quantity: generalised atoms */
#include "sym_intern.h"
#include "print.h"     /* expr_to_string: the Modulus value in ::modp */
#ifdef USE_FLINT
#include <flint/ulong_extras.h>   /* n_is_prime */
#endif

/* ------------------------------------------------------------------ */
/*  Diagnostic helpers                                                 */
/* ------------------------------------------------------------------ */

static void warn_once(const char* tag, const char* msg) {
    mth_message("GroebnerBasis", tag, "%s", msg);
}

/* An exponent past GB_EXP_MAX in an input or in the basis (groebner.h). */
static void gb_warn_expbig(void) {
    mth_message("GroebnerBasis", "expbig", "An exponent of the input or of the basis exceeds %d, "
                "the largest the Groebner engines represent.", GB_EXP_MAX);
}

/* A prime the GF(p) engines take: below 2^64 with FLINT (nmod_mpoly), below
 * 2^31 without (gbmod.c's arithmetic). */
static bool gb_modulus_is_prime(uint64_t m) {
#ifdef USE_FLINT
    return m >= 2 && n_is_prime((ulong)m);
#else
    return m >= 2 && m < ((uint64_t)1 << 31) && gfp_is_prime(m);
#endif
}

/* ------------------------------------------------------------------ */
/*  Argument shape detection                                           */
/* ------------------------------------------------------------------ */

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

static bool is_rule(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && (e->data.function.head->data.symbol.name == SYM_Rule
         || e->data.function.head->data.symbol.name == SYM_RuleDelayed);
}

static bool is_equal(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Equal;
}

/* ------------------------------------------------------------------ */
/*  Option extraction                                                  */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/*  Method -> ... (shared with Eliminate)                              */
/* ------------------------------------------------------------------ */

/* A method name alone. */
static bool gb_method_parse_name(const Expr* val, GBMethod* out) {
    if (!val) return false;
    if (val->type == EXPR_SYMBOL) {
        if (val->data.symbol.name == SYM_Automatic) { *out = GB_METHOD_AUTOMATIC; return true; }
        if (val->data.symbol.name == SYM_GroebnerWalk) { *out = GB_METHOD_WALK; return true; }
        return false;
    }
    if (val->type != EXPR_STRING || !val->data.string) return false;
    static const struct { const char* name; GBMethod m; } names[] = {
        { "Buchberger", GB_METHOD_BUCHBERGER }, { "F4", GB_METHOD_F4 },
        { "F5", GB_METHOD_F5 }, { "GroebnerWalk", GB_METHOD_WALK },
    };
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
        if (strcmp(val->data.string, names[i].name) == 0) { *out = names[i].m; return true; }
    return false;
}

/* Method -> name, or Method -> {name?, "Certify" -> True|False}: the
 * sub-option form other numeric heads use for their Method settings.  The
 * result is committed only when the whole value parses. */
bool gb_method_parse(const Expr* val, GBMethod* out, bool* certify) {
    if (!val) return false;
    if (!is_list(val)) {
        if (!gb_method_parse_name(val, out)) return false;
        *certify = true;
        return true;
    }
    GBMethod m = GB_METHOD_AUTOMATIC;
    bool cert = true;
    size_t n = val->data.function.arg_count;
    size_t i = 0;
    if (n > 0 && !is_rule(val->data.function.args[0])) {
        if (!gb_method_parse_name(val->data.function.args[0], &m)) return false;
        i = 1;
    }
    for (; i < n; i++) {
        const Expr* r = val->data.function.args[i];
        if (!is_rule(r) || r->data.function.arg_count != 2) return false;
        const Expr* k = r->data.function.args[0];
        const Expr* v = r->data.function.args[1];
        if (!(k->type == EXPR_STRING && k->data.string && strcmp(k->data.string, "Certify") == 0))
            return false;
        if (v->type != EXPR_SYMBOL) return false;
        if (v->data.symbol.name == SYM_True) cert = true;
        else if (v->data.symbol.name == SYM_False) cert = false;
        else return false;
    }
    *out = m;
    *certify = cert;
    return true;
}

void gb_method_enter(GBMethod m, bool certify, GBMethodToken* tok) {
    tok->m = m;
    tok->f4_hits0 = gb_f4_hits();
    tok->f5_hits0 = gb_f5_hits();
    gb_flint_unproven_enter(!certify, &tok->unproven_saved);
    if (m == GB_METHOD_BUCHBERGER) (*gb_f4_off_counter())++;
    if (m == GB_METHOD_F4 || m == GB_METHOD_F5) (*gb_flint_force_modular_counter())++;
    if (m == GB_METHOD_F5) (*gb_f5_counter())++;
}

bool gb_method_leave(const GBMethodToken* tok) {
    GBMethod m = tok->m;
    gb_flint_unproven_leave(tok->unproven_saved);
    if (m == GB_METHOD_BUCHBERGER) (*gb_f4_off_counter())--;
    if (m == GB_METHOD_F4 || m == GB_METHOD_F5) (*gb_flint_force_modular_counter())--;
    if (m == GB_METHOD_F5) (*gb_f5_counter())--;
    if (m == GB_METHOD_F4) return gb_f4_hits() != tok->f4_hits0;
    if (m == GB_METHOD_F5) return gb_f5_hits() != tok->f5_hits0;
    return true;
}

/* Coefficient domain (CoefficientDomain -> ...). */
typedef enum {
    GB_DOM_RATIONALS = 0,           /* Rationals / Automatic (default) */
    GB_DOM_INTEGERS,                /* Integers: strong GB over Z */
    GB_DOM_RATIONAL_FUNCTIONS,      /* RationalFunctions: GB over Q(params) */
    GB_DOM_POLYNOMIALS,             /* Polynomials[x,...]: x is a coeff-ring var */
    GB_DOM_INEXACT                  /* InexactNumbers[prec]: approximate output */
} GBCoeffDomain;

/* Bundle of user-visible options recognised by `GroebnerBasis[]`.  The
 * fields whose `*_set` companion is false mean "use the engine default";
 * the only one that is consulted directly is `order` (see below). */
typedef struct {
    GBOrder order;                  /* MonomialOrder -> symbolic order */
    Expr*   matrix_order;           /* MonomialOrder -> {{...},...}: borrowed
                                       weight-matrix value, NULL otherwise.
                                       Validated at dispatch (needs n_main). */
    bool    named_matrix_req;       /* MonomialOrder -> a named order that has no
                                       native GBOrder (DegreeLexicographic, the
                                       Negative* family); the weight matrix is
                                       built at dispatch when n_main is known. */
    int     named_ds, named_rev, named_neg;  /* gb_build_order_matrix flags */
    GBMethod method;                /* Method -> ... */
    bool    certify;                /* false: Method -> {..., "Certify" -> False},
                                       the unproven lift over Q (gb_flint.h) */
    bool    sort_desc;              /* Sort -> True reverses the default
                                       LM-ascending output ordering */
    bool    parameter_vars_given;   /* ParameterVariables option set */
    Expr*   parameter_vars;         /* borrowed; List[...] or symbol or NULL */
    GBCoeffDomain domain;           /* CoefficientDomain -> ... */
    int     inexact_prec;           /* decimal digits for GB_DOM_INEXACT */
    bool    inexact_machine;        /* GB_DOM_INEXACT taken from machine-real
                                       input: emit machine reals */
    bool    domain_given;           /* CoefficientDomain set to a value other
                                       than Automatic */
    Expr*   poly_domain_vars;       /* borrowed; args of Polynomials[...] */
    uint64_t modulus;               /* Modulus -> p (prime); 0 = char 0 */
    bool    modulus_bad;            /* a Modulus with no field behind it
                                       (GroebnerBasis::modp / ::modbig):
                                       the call stays unevaluated */
} GBOptions;

/* Forward declaration (defined with the weight-matrix helpers below). */
static bool expr_to_i64(const Expr* e, int64_t* out);

/* In-out: `*n_pos` starts at the full argument count; the function
 * decrements it for each trailing Rule[] arg.  Recognised options are
 * folded into `*opt`; unknown options emit a `nimpl` diagnostic but
 * never abort evaluation.  Options whose value we cannot honour
 * (e.g. CoefficientDomain -> Reals, Modulus -> 7) fall back to the
 * default behaviour with a once-per-call note. */
static void extract_options(const Expr* res, size_t* n_pos,
                            GBOptions* opt) {
    size_t argc = res->data.function.arg_count;
    size_t cut = argc;
    while (cut > 0 && is_rule(res->data.function.args[cut - 1])) cut--;
    *n_pos = cut;

    /* Defaults. */
    opt->order = GB_ORDER_LEX;
    opt->matrix_order = NULL;
    opt->named_matrix_req = false;
    opt->named_ds = opt->named_rev = opt->named_neg = 0;
    opt->method = GB_METHOD_AUTOMATIC;
    opt->certify = true;
    opt->sort_desc = false;
    opt->parameter_vars_given = false;
    opt->parameter_vars = NULL;
    opt->domain = GB_DOM_RATIONALS;
    opt->inexact_prec = 16;
    opt->inexact_machine = false;
    opt->domain_given = false;
    opt->poly_domain_vars = NULL;
    opt->modulus = 0;
    opt->modulus_bad = false;

    for (size_t i = cut; i < argc; i++) {
        Expr* rule = res->data.function.args[i];
        if (rule->data.function.arg_count != 2) continue;
        Expr* key = rule->data.function.args[0];
        Expr* val = rule->data.function.args[1];
        if (key->type != EXPR_SYMBOL) continue;

        if (key->data.symbol.name == SYM_MonomialOrder) {
            if (val->type == EXPR_SYMBOL) {
                if (val->data.symbol.name == SYM_Lexicographic
                 || val->data.symbol.name == SYM_Automatic) {
                    opt->order = GB_ORDER_LEX;
                } else if (val->data.symbol.name == SYM_DegreeReverseLexicographic) {
                    opt->order = GB_ORDER_GREVLEX;
                } else if (val->data.symbol.name == SYM_EliminationOrder) {
                    opt->order = GB_ORDER_ELIM;
                } else {
                    /* DegreeLexicographic and the Negative* family have no
                     * native GBOrder; request a weight matrix (built at
                     * dispatch, where the main-variable count is known). */
                    int ds = 0, rv = 0, nl = 0; GBOrder hint;
                    if (gb_classify_named_order(val->data.symbol.name,
                                                &ds, &rv, &nl, &hint)) {
                        if (hint == GB_ORDER_LEX) {
                            opt->order = GB_ORDER_LEX;
                        } else if (hint == GB_ORDER_GREVLEX) {
                            opt->order = GB_ORDER_GREVLEX;
                        } else {
                            opt->named_matrix_req = true;
                            opt->named_ds = ds; opt->named_rev = rv;
                            opt->named_neg = nl;
                            opt->order = GB_ORDER_LEX;   /* placeholder */
                        }
                    } else {
                        warn_once("nimpl", "unsupported MonomialOrder value; "
                                           "falling back to Lexicographic");
                        opt->order = GB_ORDER_LEX;
                    }
                }
            } else {
                /* A non-symbol value is a candidate weight matrix.  It is
                 * validated at dispatch (the column count must match the
                 * number of main variables, which is not known here). */
                opt->matrix_order = val;
            }
        } else if (key->data.symbol.name == SYM_CoefficientDomain) {
            opt->domain_given = !(val->type == EXPR_SYMBOL
                                  && val->data.symbol.name == SYM_Automatic);
            if (val->type == EXPR_SYMBOL) {
                if (val->data.symbol.name == SYM_Rationals
                 || val->data.symbol.name == SYM_Automatic) {
                    opt->domain = GB_DOM_RATIONALS;
                } else if (val->data.symbol.name == SYM_Integers) {
                    opt->domain = GB_DOM_INTEGERS;
                } else if (val->data.symbol.name == SYM_RationalFunctions) {
                    opt->domain = GB_DOM_RATIONAL_FUNCTIONS;
                } else if (val->data.symbol.name == SYM_InexactNumbers) {
                    /* Bare InexactNumbers -> machine precision (~16 digits). */
                    opt->domain = GB_DOM_INEXACT;
                    opt->inexact_prec = 16;
                } else {
                    warn_once("nimpl", "unsupported CoefficientDomain value; "
                                       "falling back to Rationals");
                    opt->domain = GB_DOM_RATIONALS;
                }
            } else if (val->type == EXPR_FUNCTION
                       && val->data.function.head
                       && val->data.function.head->type == EXPR_SYMBOL) {
                const char* h = val->data.function.head->data.symbol.name;
                if (h == SYM_InexactNumbers) {
                    opt->domain = GB_DOM_INEXACT;
                    int64_t p = 16;
                    if (val->data.function.arg_count >= 1)
                        (void)expr_to_i64(val->data.function.args[0], &p);
                    /* Clamp to a sane positive range. */
                    if (p < 1)   p = 1;
                    if (p > 100000) p = 100000;
                    opt->inexact_prec = (int)p;
                } else if (h == SYM_Polynomials) {
                    /* Polynomials[x,...]: the listed symbols become
                     * coefficient-ring variables, i.e. parameters. */
                    opt->domain = GB_DOM_POLYNOMIALS;
                    opt->poly_domain_vars = val;
                } else {
                    warn_once("nimpl", "unsupported CoefficientDomain value; "
                                       "falling back to Rationals");
                    opt->domain = GB_DOM_RATIONALS;
                }
            } else {
                warn_once("nimpl", "unsupported CoefficientDomain value; "
                                   "falling back to Rationals");
                opt->domain = GB_DOM_RATIONALS;
            }
        } else if (key->data.symbol.name == SYM_Method) {
            if (!gb_method_parse(val, &opt->method, &opt->certify)) {
                /* a bad value never weakens the guarantee: certified */
                opt->method = GB_METHOD_AUTOMATIC;
                opt->certify = true;
                warn_once("nimpl", "only Method -> Automatic, \"F4\", \"F5\", "
                                   "\"Buchberger\" or \"GroebnerWalk\", or "
                                   "{method, \"Certify\" -> True | False}, is "
                                   "implemented; falling back to Automatic");
            }
        } else if (key->data.symbol.name == SYM_Modulus) {
            /* Modulus -> p: the basis over the prime field GF(p), for a prime
             * below 2^64 (the FLINT engines; 2^31 without FLINT); -p is p and
             * 0 the rationals, as for Factor.  Anything else has no field
             * behind it: GroebnerBasis::modp (not a prime) or ::modbig (a
             * prime past a machine word), and the call stays unevaluated.
             * Until v0.6971 such a value was noted and the basis computed
             * over the rationals -- a Q basis returned for a GF(p) request. */
            uint64_t m = 0; bool ok = false, big = false;
            if (val->type == EXPR_INTEGER) {
                int64_t v = val->data.integer;
                m = v < 0 ? (uint64_t)0 - (uint64_t)v : (uint64_t)v;
                ok = true;
            } else if (val->type == EXPR_BIGINT) {
                if (mpz_sizeinbase(val->data.bigint, 2) <= 64) {
                    size_t cnt = 0; uint64_t w = 0;
                    mpz_export(&w, &cnt, -1, sizeof w, 0, 0, val->data.bigint);
                    m = w; ok = true;
                } else big = true;
            }
            if (ok && m == 0) {
                opt->modulus = 0;           /* the rationals: no note (audit GroebnerBasis#3) */
            } else if (ok && gb_modulus_is_prime(m)) {
                opt->modulus = m;
            } else {
                if (big && mpz_probab_prime_p(val->data.bigint, 30))
                    mth_message("GroebnerBasis", "modbig", "Modulus -> p is supported for primes "
                                "below 2^64.");
                else {
                    char* vs = expr_to_string(val);
                    mth_message("GroebnerBasis", "modp", "Value of option Modulus -> %s should be "
                                "a prime number or zero.", vs);
                    free(vs);
                }
                opt->modulus_bad = true;
            }
        } else if (key->data.symbol.name == SYM_Sort) {
            /* Mathematica's `Sort -> True` reverses the user-supplied
             * main-variable list before computing the basis, so the
             * "smallest" (rightmost-in-original-vars) variable becomes
             * the lex-leading one.  Empirically: with vars = {x, y, z}
             * and Sort -> True the basis is the same as with
             * vars = {z, y, x}.  We rebind the variable list at the
             * partition step below. */
            if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_True) {
                opt->sort_desc = true;
            } else if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_False) {
                opt->sort_desc = false;
            } else {
                warn_once("nimpl", "Sort option accepts only True or False");
            }
        } else if (key->data.symbol.name == SYM_ParameterVariables) {
            /* The variables named here are treated as parameters: they
             * survive in coefficients of the basis polynomials but are
             * not allowed to appear as leading variables of any
             * surviving polynomial.  See the per-element discovery
             * pass below for the realisation. */
            opt->parameter_vars_given = true;
            opt->parameter_vars = val;
        }
    }
}

/* ------------------------------------------------------------------ */
/*  Polynomial-equation preprocessing                                  */
/* ------------------------------------------------------------------ */

/* Rewrite `Equal[a, b]` as `a - b`, then run `Expand` so products of
 * polynomials (e.g. `(x - 1) (x - 2)`) reach a Plus-of-monomials shape
 * that `gb_from_expr` can ingest.  Other shapes are expanded as well
 * since input polynomials may carry factored sub-expressions.  Caller
 * owns the return. */
static Expr* normalise_polynomial(const Expr* p) {
    Expr* base;
    if (is_equal(p) && p->data.function.arg_count == 2) {
        Expr* a = expr_copy(p->data.function.args[0]);
        Expr* b = expr_copy(p->data.function.args[1]);
        base = internal_subtract((Expr*[]){ a, b }, 2);
    } else {
        base = expr_copy((Expr*)p);
    }
    /* The Gröbner engine ingests only exact (Integer/BigInt/Rational)
     * coefficients.  If the input carries inexact leaves (Real/MPFR) --
     * common with CoefficientDomain -> InexactNumbers, but possible in
     * any domain -- force-rationalise them first so gb_from_expr can
     * accept the polynomial. */
    if (internal_contains_inexact(base)) {
        Expr* rat = internal_force_rationalize(base);
        expr_free(base);
        base = rat;
    }
    /* Expand factored products / collect like terms.  Expand is also a
     * cheap no-op on already-expanded inputs. */
    Expr* expanded = internal_expand((Expr*[]){ base }, 1);
    /* Finally evaluate to fix-point so Plus/Times normalise. */
    Expr* normalised = evaluate(expanded);
    expr_free(expanded);
    return normalised;
}

/* ------------------------------------------------------------------ */
/*  Parameter discovery                                                */
/* ------------------------------------------------------------------ */

/* Names that look like free symbols but are really mathematical
 * constants (or evaluator sentinels).  They must NOT be auto-promoted
 * to parameter variables since they have a numeric value. */
static bool is_known_constant_symbol(const Expr* e) {
    if (!e || e->type != EXPR_SYMBOL) return false;
    const char* s = e->data.symbol.name;
    return  s == SYM_Pi
         || s == SYM_E
         || s == SYM_EulerGamma
         || s == SYM_Catalan
         || s == SYM_Degree
         || s == SYM_True
         || s == SYM_False
         || s == SYM_Infinity
         || s == SYM_DirectedInfinity
         || s == SYM_Null;
}

/* Set-like list of Expr* (interned-symbol identity, since symbol names
 * live in the global intern table).  Used to collect parameter symbols
 * during the polynomial walk. */
typedef struct {
    Expr** items;
    size_t n, cap;
} ExprSet;

static void exprset_init(ExprSet* s) { s->items = NULL; s->n = s->cap = 0; }

static void exprset_free(ExprSet* s, bool owned) {
    if (owned) for (size_t i = 0; i < s->n; i++) expr_free(s->items[i]);
    free(s->items);
}

static bool exprset_contains(const ExprSet* s, const Expr* e) {
    for (size_t i = 0; i < s->n; i++) if (expr_eq(s->items[i], (Expr*)e)) return true;
    return false;
}

static void exprset_push_borrowed(ExprSet* s, Expr* e) {
    if (exprset_contains(s, e)) return;
    if (s->n == s->cap) {
        s->cap = s->cap ? s->cap * 2 : 8;
        s->items = (Expr**)realloc(s->items, sizeof(Expr*) * s->cap);
    }
    s->items[s->n++] = e;
}

/* Walk `e`, collecting any EXPR_SYMBOL leaves that are
 *   - not a known mathematical constant, and
 *   - not present in any of the `excluded[*]` sets.
 * Results are pushed (in first-appearance order) into `out` as
 * BORROWED pointers — caller must outlive the source tree. */
static void collect_free_symbols(Expr* e,
                                 const ExprSet* const* excluded,
                                 size_t n_excluded,
                                 ExprSet* out) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (is_known_constant_symbol(e)) return;
        for (size_t i = 0; i < n_excluded; i++) {
            if (exprset_contains(excluded[i], e)) return;
        }
        exprset_push_borrowed(out, e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    /* Do not descend into the head: a function head like `Sin` is not a
     * parameter, it's an operator name.  We assume `gb_from_expr` will
     * reject any unrecognised head shape later. */
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        collect_free_symbols(e->data.function.args[i], excluded, n_excluded, out);
    }
}

/* Push every symbol element of a List[...] (or a bare symbol) into
 * `dst` as a borrowed pointer.  Non-symbol elements are silently
 * skipped — the caller is responsible for noticing shape errors. */
static void push_var_list(Expr* lst_or_sym, ExprSet* dst) {
    if (!lst_or_sym) return;
    if (lst_or_sym->type == EXPR_SYMBOL) {
        exprset_push_borrowed(dst, lst_or_sym);
        return;
    }
    if (lst_or_sym->type == EXPR_LINKEDLIST) {
        /* a LinkedList of variables: its boxed symbol slots, borrowed for as
         * long as the argument lives (the call) */
        const LinkedList* ll = lst_or_sym->data.llist;
        for (int64_t i = 0, n = ll_length(ll); i < n; i++) {
            const Expr* v = ll_peek_boxed(ll, i);
            if (v && v->type == EXPR_SYMBOL) exprset_push_borrowed(dst, (Expr*)v);
        }
        return;
    }
    if (!is_list(lst_or_sym)) return;
    for (size_t i = 0; i < lst_or_sym->data.function.arg_count; i++) {
        Expr* v = lst_or_sym->data.function.args[i];
        if (v->type == EXPR_SYMBOL) exprset_push_borrowed(dst, v);
    }
}

/* ------------------------------------------------------------------ */
/*  Weight-matrix parsing                                              */
/* ------------------------------------------------------------------ */

/* Extract a signed 64-bit integer from an Integer/BigInt Expr.  Returns
 * false for any other shape or a BigInt too large for int64. */
static bool expr_to_i64(const Expr* e, int64_t* out) {
    if (e->type == EXPR_INTEGER) { *out = e->data.integer; return true; }
    if (e->type == EXPR_BIGINT) return expr_mpz_get_int64(e->data.bigint, out);
    return false;
}

/* Parse a `{{...}, {...}, ...}` value into a fresh row-major int64 matrix
 * (caller frees with free()).  Requires a non-empty rectangular list of
 * integer rows.  Returns NULL (and leaves rows/cols untouched) on any
 * shape mismatch or non-integer entry. */
static int64_t* parse_weight_matrix(const Expr* v, int* rows, int* cols) {
    if (!is_list(v)) return NULL;
    size_t r = v->data.function.arg_count;
    if (r == 0) return NULL;

    int ncols = -1;
    for (size_t i = 0; i < r; i++) {
        const Expr* row = v->data.function.args[i];
        if (!is_list(row)) return NULL;
        int c = (int)row->data.function.arg_count;
        if (c == 0) return NULL;
        if (ncols < 0) ncols = c;
        else if (c != ncols) return NULL;       /* ragged */
    }

    int64_t* m = (int64_t*)malloc(sizeof(int64_t) * r * (size_t)ncols);
    for (size_t i = 0; i < r; i++) {
        const Expr* row = v->data.function.args[i];
        for (int j = 0; j < ncols; j++) {
            if (!expr_to_i64(row->data.function.args[j],
                             &m[i * (size_t)ncols + j])) {
                free(m);
                return NULL;
            }
        }
    }
    *rows = (int)r;
    *cols = ncols;
    return m;
}

/* ------------------------------------------------------------------ */
/*  Builtin entry                                                      */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/*  Generalised variables and coefficients                             */
/* ------------------------------------------------------------------ */

/* The polynomial engines read symbols only, so an indexed variable x[1] or a
 * compound coefficient SPD[p, p] left GroebnerBasis unevaluated (FeynCalc's
 * FCLoopSingularityStructure calls it on Feynman parameters x[i]).  As the
 * reference does, any maximal subexpression that is not a polynomial
 * operation -- not Plus, not Times, not an integer Power, not List/Rule (the
 * argument structure) and not a numeric quantity -- is an indeterminate: it is
 * replaced by a fresh symbol throughout the call, the basis is computed, and
 * the substitution reversed. */
typedef struct {
    Expr** from; Expr** to; size_t n, cap;
    Expr* const* roots; size_t nroots;   /* the abstracted arguments (gb_bigpow_opaque) */
} GbAtoms;

/* Occurrences of the subtree s in e (expr_eq). */
static size_t gb_count_sub(const Expr* e, const Expr* s) {
    if (expr_eq((Expr*)e, (Expr*)s)) return 1;
    if (e->type != EXPR_FUNCTION) return 0;
    size_t c = gb_count_sub(e->data.function.head, s);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        c += gb_count_sub(e->data.function.args[i], s);
    return c;
}

/* b^k with a BigInt k: past any exponent a GBPoly holds.  It is a sound
 * indeterminate only when every occurrence of b in the call is inside this
 * very power (then nothing relates the atom to anything else); otherwise --
 * {x^(10^30) - y, x - 1}, or a second power of b -- abstracting it drops a
 * relation and the basis comes back unreduced, so it is read as a power and
 * the call declines with ::expbig. */
static bool gb_bigpow_opaque(const Expr* e, const GbAtoms* at) {
    const Expr* b = e->data.function.args[0];
    size_t nb = 0, ne = 0;
    for (size_t i = 0; i < at->nroots; i++) {
        nb += gb_count_sub(at->roots[i], b);
        ne += gb_count_sub(at->roots[i], e);
    }
    return nb == ne;
}

static bool gb_structural_head(const Expr* e, const GbAtoms* at) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Plus || h == SYM_Times || h == SYM_List || h == SYM_Rule
        || h == SYM_RuleDelayed || h == SYM_Equal || h == SYM_Rational || h == SYM_Complex)
        return true;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* x = e->data.function.args[1];
        if (x->type == EXPR_BIGINT) return !gb_bigpow_opaque(e, at);
        return x->type == EXPR_INTEGER;
    }
    return false;
}

static Expr* gb_abstract(const Expr* e, GbAtoms* at);
static Expr* gb_abstract_ll_elem(const Expr* el, void* ctx) { return gb_abstract(el, (GbAtoms*)ctx); }

static Expr* gb_abstract(const Expr* e, GbAtoms* at) {
    /* a LinkedList of polynomials: its elements abstracted, in a LinkedList */
    if (e->type == EXPR_LINKEDLIST) {
        Expr* r = ll_walk(e, gb_abstract_ll_elem, at);
        return r ? r : expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (!gb_structural_head(e, at)) {
        if (expr_is_numeric_quantity(e)) return expr_copy((Expr*)e);
        for (size_t i = 0; i < at->n; i++)
            if (expr_eq(at->from[i], (Expr*)e)) return expr_copy(at->to[i]);
        if (at->n == at->cap) {
            at->cap = at->cap ? at->cap * 2 : 8;
            at->from = (Expr**)realloc(at->from, at->cap * sizeof(Expr*));
            at->to = (Expr**)realloc(at->to, at->cap * sizeof(Expr*));
        }
        char name[64];
        snprintf(name, sizeof name, "GroebnerBasis`Private`v%zu", at->n + 1);
        at->from[at->n] = expr_copy((Expr*)e);
        at->to[at->n] = expr_new_symbol(intern_symbol(name));
        return expr_copy(at->to[at->n++]);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = gb_abstract(e->data.function.args[i], at);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

static Expr* gb_restore(const Expr* e, const GbAtoms* at) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < at->n; i++)
            if (at->to[i]->data.symbol.name == e->data.symbol.name) return expr_copy(at->from[i]);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = gb_restore(e->data.function.args[i], at);
    Expr* out = expr_new_function(gb_restore(e->data.function.head, at), args, n);
    free(args);
    return out;
}

/* Abstract the positional arguments (polynomials, variables, eliminated
 * variables); options stay as written.  Owned result, or NULL when there is
 * nothing to abstract or the substituted call declines. */
static Expr* gb_with_generalised_atoms(Expr* res, Expr* (*self)(Expr*)) {
    size_t argc = res->data.function.arg_count;
    GbAtoms at = { NULL, NULL, 0, 0, NULL, 0 };
    Expr** args = (Expr**)malloc(sizeof(Expr*) * argc);
    Expr* roots[3]; size_t nroots = 0;
    for (size_t i = 0; i < argc && i < 3; i++) {
        Expr* a = res->data.function.args[i];
        bool option = a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed);
        if (!option) roots[nroots++] = a;
    }
    at.roots = roots; at.nroots = nroots;
    for (size_t i = 0; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        bool option = a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed);
        args[i] = (i < 3 && !option) ? gb_abstract(a, &at) : expr_copy(a);
    }
    Expr* out = NULL;
    if (at.n > 0) {
        Expr* call = expr_new_function(expr_copy(res->data.function.head), args, argc);
        Expr* r = self(call);
        if (r) {
            out = eval_and_free(gb_restore(r, &at));
            expr_free(r);
        }
        expr_free(call);
    } else {
        for (size_t i = 0; i < argc; i++) expr_free(args[i]);
    }
    free(args);
    for (size_t i = 0; i < at.n; i++) { expr_free(at.from[i]); expr_free(at.to[i]); }
    free(at.from); free(at.to);
    return out;
}

static Expr* gb_core(Expr* res, size_t n_pos, GBOptions* optp, const Expr* pv, size_t n_polys,
                     Expr* vars_list, Expr* elim_list, Expr** hold);

/* Precision of the inexact coefficients of `e`: sets *machine when a machine
 * real occurs, and lowers *min_digits to the precision of each arbitrary-
 * precision real.  A result is only as precise as its least precise input,
 * so a machine real anywhere makes the whole computation machine precision. */
static void gb_scan_precision(const Expr* e, bool* machine, double* min_digits) {
    if (!e) return;
    if (e->type == EXPR_REAL) { *machine = true; return; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        double d = numeric_bits_to_digits((long)mpfr_get_prec(e->data.mpfr));
        if (d < *min_digits) *min_digits = d;
        return;
    }
#endif
    if (e->type != EXPR_FUNCTION) return;
    gb_scan_precision(e->data.function.head, machine, min_digits);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        gb_scan_precision(e->data.function.args[i], machine, min_digits);
}

/* Polynomial i of a List (borrowed) or a LinkedList (its slot, held in *hold
 * until the next read): the polynomials are read one at a time. */
static Expr* gb_at(const Expr* seq, size_t i, Expr** hold) {
    if (seq->type != EXPR_LINKEDLIST) return seq->data.function.args[i];
    expr_free(*hold);
    *hold = ll_get(seq->data.llist, (int64_t)i);
    return *hold;
}

/* ------------------------------------------------------------------ */
/*  Gaussian-rational coefficients                                     */
/* ------------------------------------------------------------------ */

/* The engines read rational coefficients only, so a basis over Q(i) is
 * computed over Q[vars, t] with t^2 + 1 adjoined and t the least variable
 * (lexicographic, so t is eliminated last): Q[t]/(t^2 + 1) is a field, and
 * substituting t -> I in that basis gives a basis of the ideal over Q(i),
 * which is then made monic and inter-reduced over Q(i) (PolynomialReduce takes
 * Gaussian coefficients).  GroebnerBasis[{x^2 + 1, x - I}, x] is {-I + x} and
 * GroebnerBasis[{x^2 - I, x}, x] is {1} (audit GroebnerBasis#1: both stayed
 * unevaluated).  Only the plain two-argument lexicographic form is taken. */
static bool gb_has_gaussian(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Complex) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (gb_has_gaussian(e->data.function.args[i])) return true;
    return false;
}

/* e with I (and the imaginary part of each Complex) written in t; t -> I back
 * when `back`. */
static Expr* gb_subst_gauss(const Expr* e, const Expr* t, bool back) {
    if (back) {
        if (e->type == EXPR_SYMBOL && e->data.symbol.name == t->data.symbol.name)
            return expr_new_symbol(SYM_I);
    } else {
        if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_I) return expr_copy((Expr*)t);
        if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
            e->data.function.head->data.symbol.name == SYM_Complex &&
            e->data.function.arg_count == 2) {
            Expr* im = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_copy(e->data.function.args[1]), expr_copy((Expr*)t) }, 2);
            return expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ expr_copy(e->data.function.args[0]), im }, 2);
        }
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = gb_subst_gauss(e->data.function.args[i], t, back);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

static Expr* gb_call2(const char* head, Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ a, b }, 2));
}

static bool gb_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* The leading term's {exponents, coefficient} rule of p in vars (lex), or NULL. */
static Expr* gb_leading_rule(const Expr* p, const Expr* vars) {
    Expr* cr = gb_call2(SYM_CoefficientRules, expr_copy((Expr*)p), expr_copy((Expr*)vars));
    if (!gb_is_list(cr) || cr->data.function.arg_count == 0) { expr_free(cr); return NULL; }
    Expr* r = expr_copy(cr->data.function.args[0]);
    expr_free(cr);
    if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) { expr_free(r); return NULL; }
    return r;
}

/* p divided by its leading coefficient, expanded (consumes p); NULL on failure. */
static Expr* gb_monic(Expr* p, const Expr* vars) {
    Expr* lr = gb_leading_rule(p, vars);
    if (!lr) { expr_free(p); return NULL; }
    Expr* q = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ p, expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ expr_copy(lr->data.function.args[1]), expr_new_integer(-1) }, 2) }, 2);
    expr_free(lr);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){ q }, 1));
}

static Expr* gb_gaussian(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* polys = res->data.function.args[0];
    Expr* vars  = res->data.function.args[1];
    if (!gb_is_list(polys) || !gb_has_gaussian(polys)) return NULL;
    Expr* vlist = vars->type == EXPR_SYMBOL
        ? expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(vars) }, 1)
        : expr_copy(vars);
    if (!gb_is_list(vlist) || gb_has_gaussian(vlist)) { expr_free(vlist); return NULL; }
    for (size_t i = 0; i < vlist->data.function.arg_count; i++)
        if (vlist->data.function.args[i]->type != EXPR_SYMBOL) { expr_free(vlist); return NULL; }

    Expr* t = expr_new_symbol(intern_symbol("GroebnerBasis`Private`gaussI"));
    size_t np = polys->data.function.arg_count, nv = vlist->data.function.arg_count;
    Expr** pa = (Expr**)malloc(sizeof(Expr*) * (np + 1));
    for (size_t i = 0; i < np; i++) pa[i] = gb_subst_gauss(polys->data.function.args[i], t, false);
    pa[np] = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_new_function(
                 expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(t), expr_new_integer(2) }, 2),
                 expr_new_integer(1) }, 2);
    Expr* p2 = expr_new_function(expr_new_symbol(SYM_List), pa, np + 1);
    free(pa);
    Expr** va = (Expr**)malloc(sizeof(Expr*) * (nv + 1));
    for (size_t i = 0; i < nv; i++) va[i] = expr_copy(vlist->data.function.args[i]);
    va[nv] = expr_copy(t);
    Expr* v2 = expr_new_function(expr_new_symbol(SYM_List), va, nv + 1);
    free(va);
    Expr* gb = gb_call2(SYM_GroebnerBasis, p2, v2);
    expr_free(t);
    if (!gb_is_list(gb)) { expr_free(gb); expr_free(vlist); return NULL; }

    /* t -> I, drop the zeros (t^2 + 1 itself), make monic over Q(i). */
    size_t n = 0, m = gb->data.function.arg_count;
    Expr** h = (Expr**)malloc(sizeof(Expr*) * (m ? m : 1));
    bool ok = true;
    Expr* tt = expr_new_symbol(intern_symbol("GroebnerBasis`Private`gaussI"));
    for (size_t i = 0; i < m && ok; i++) {
        Expr* e = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                      (Expr*[]){ gb_subst_gauss(gb->data.function.args[i], tt, true) }, 1));
        if (e->type == EXPR_INTEGER && e->data.integer == 0) { expr_free(e); continue; }
        e = gb_monic(e, vlist);
        if (!e) { ok = false; break; }
        h[n++] = e;
    }
    expr_free(tt);
    expr_free(gb);
    /* Inter-reduce: each element reduced by the others until nothing moves. */
    for (int round = 0; ok && round < 64; round++) {
        bool changed = false;
        for (size_t k = n; ok && k-- > 0;) {
            if (n < 2) break;
            Expr** others = (Expr**)malloc(sizeof(Expr*) * (n - 1));
            size_t w = 0;
            for (size_t j = 0; j < n; j++) if (j != k) others[w++] = expr_copy(h[j]);
            Expr* ol = expr_new_function(expr_new_symbol(SYM_List), others, n - 1);
            free(others);
            Expr* pr = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialReduce),
                           (Expr*[]){ expr_copy(h[k]), ol, expr_copy(vlist) }, 3));
            if (!gb_is_list(pr) || pr->data.function.arg_count != 2) { expr_free(pr); ok = false; break; }
            Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                          (Expr*[]){ expr_copy(pr->data.function.args[1]) }, 1));
            expr_free(pr);
            if (r->type == EXPR_INTEGER && r->data.integer == 0) {
                expr_free(r);
                expr_free(h[k]);
                for (size_t j = k; j + 1 < n; j++) h[j] = h[j + 1];
                n--;
                changed = true;
                continue;
            }
            r = gb_monic(r, vlist);
            if (!r) { ok = false; break; }
            if (!expr_eq(r, h[k])) { expr_free(h[k]); h[k] = r; changed = true; }
            else expr_free(r);
        }
        if (!changed) break;
    }
    /* Leading monomials ascending, the engines' output order. */
    Expr** keys = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; ok && i < n; i++) {
        Expr* lr = gb_leading_rule(h[i], vlist);
        if (!lr) { ok = false; for (size_t j = 0; j < i; j++) expr_free(keys[j]); break; }
        keys[i] = expr_copy(lr->data.function.args[0]);
        expr_free(lr);
    }
    Expr* out = NULL;
    if (ok) {
        for (size_t i = 1; i < n; i++)            /* insertion sort: a basis is short */
            for (size_t j = i; j > 0 && expr_compare(keys[j - 1], keys[j]) > 0; j--) {
                Expr* tk = keys[j]; keys[j] = keys[j - 1]; keys[j - 1] = tk;
                Expr* th = h[j]; h[j] = h[j - 1]; h[j - 1] = th;
            }
        for (size_t i = 0; i < n; i++) expr_free(keys[i]);
        out = expr_new_function(expr_new_symbol(SYM_List), h, n);
    } else {
        for (size_t i = 0; i < n; i++) expr_free(h[i]);
    }
    free(keys);
    free(h);
    expr_free(vlist);
    return out;
}

static Expr* gb_builtin_body(Expr* res);

/* The builtin: its body, bracketed by the phase profile (MATHILDA_GB_PROFILE,
 * gb_prof.h; a no-op unless set).  Nested calls fold into the outermost. */
Expr* builtin_groebner_basis(Expr* res) {
    gbp_begin();
    Expr* r = gb_builtin_body(res);
    gbp_end();
    return r;
}

static Expr* gb_builtin_body(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* {a, b} == {c, d} is read as a == c && b == d (issue #161). */
    { Expr* te = equation_lists_call(res, 0, true); if (te) return te; }
    size_t argc = res->data.function.arg_count;
    if (argc >= 1) {
        Expr* ga = gb_with_generalised_atoms(res, builtin_groebner_basis);
        if (ga) return ga;
    }
    if (argc == 2) {
        Expr* gg = gb_gaussian(res);
        if (gg) return gg;
    }
    if (argc == 0) {
        mth_message("GroebnerBasis", "argt", "GroebnerBasis called with 0 arguments; 2 or 3 expected.");
        return NULL;
    }

    size_t n_pos;
    GBOptions opt;
    extract_options(res, &n_pos, &opt);
    if (opt.modulus_bad) return NULL;                   /* GroebnerBasis::modp / ::modbig */

    /* The 1-arg form `GroebnerBasis[polys, ParameterVariables -> ...]`
     * is allowed: the main-variable list is auto-discovered from the
     * polynomials below.  Otherwise we want at least the (polys, vars)
     * pair.  3-arg = (polys, vars, elim_vars). */
    if (n_pos < 1 || n_pos > 3) {
        mth_message("GroebnerBasis", "argt", "GroebnerBasis takes 2 or 3 positional arguments.");
        return NULL;
    }
    if (n_pos == 1 && !opt.parameter_vars_given) {
        mth_message("GroebnerBasis", "argt", "GroebnerBasis called with 1 argument; 2 or 3 expected (or pass ParameterVariables -> ...).");
        return NULL;
    }

    Expr* polys_list = res->data.function.args[0];
    Expr* vars_list  = (n_pos >= 2) ? res->data.function.args[1] : NULL;
    Expr* elim_list  = (n_pos == 3) ? res->data.function.args[2] : NULL;

    /* The polynomials: a List's elements, or a LinkedList's read from its
     * slots (released with `pl` at every exit below). */
    int64_t np = ll_seq_len(polys_list);
    if (np < 0) return NULL;
    Expr* hold = NULL;
    Expr* r = gb_core(res, n_pos, &opt, polys_list, (size_t)np, vars_list, elim_list, &hold);
    expr_free(hold);
    return r;
}

/* ------------------------------------------------------------------ */
/*  The basis as already-canonical expressions                         */
/* ------------------------------------------------------------------ */

/* 1 when the output can be built in canonical form directly: Plus, Times and
 * Power carry no user rules (their builtins then canonicalise a sum of
 * distinct monomials by the orderless sort alone), and every variable is a
 * symbol with no values, rules, builtin or attributes beyond Protected (so
 * x^k is a fixed point and the factor order is expr_compare's). */
static bool gb_output_plain(Expr* const* vars, size_t nv) {
    static const char* heads[3];
    heads[0] = SYM_Plus; heads[1] = SYM_Times; heads[2] = SYM_Power;
    for (int h = 0; h < 3; h++) {
        const SymbolDef* d = symtab_lookup(heads[h]);
        if (d && (d->own_values || d->down_values || d->up_values || d->sub_values)) return false;
    }
    for (size_t v = 0; v < nv; v++) {
        if (!vars[v] || vars[v]->type != EXPR_SYMBOL) return false;
        const SymbolDef* d = symtab_lookup(vars[v]->data.symbol.name);
        if (d && (d->own_values || d->down_values || d->sub_values || d->up_values ||
                  d->builtin_func || (d->attributes & ~(uint32_t)ATTR_PROTECTED))) return false;
    }
    return true;
}

/* ---- The basis as canonical expressions, built without the evaluator ----
 *
 * Under gb_output_plain every element is built directly in canonical form and
 * every node stamped as a fixed point (eval_mark_fixed_point): the evaluator
 * would only re-sort and re-confirm what is built here, and for a large basis
 * that re-evaluation cost more than the Groebner computation (noon-7 mod p:
 * 0.12 s for 71k terms).  Tests compare the result with a fresh evaluation of
 * the same expression.
 *
 * The canonical order.  A term is c x_a^e_a x_b^e_b ... over distinct plain
 * symbols (c numeric, left out when it is 1).  expr_compare orders two such
 * products by their factor lists compared from the LAST factor backwards in
 * the variables' collation order: each factor by its variable and then its
 * exponent, the shorter list first (the coefficient only breaks a tie, and
 * the monomials of one polynomial are distinct).  That is plain lexicographic
 * order on the exponent vector read from the last variable in collation order
 * down to the first: at the first variable (from the top) where two rows
 * differ, a factor present in one row only makes that row the larger (the
 * other row's list ends there or continues with a lower variable), and two
 * present factors compare by exponent.  So a row packs into one integer key,
 * the top variable in the most significant digit (gb_canon_terms), and the
 * term order is the keys' order: the terms and the factors are emitted in
 * exactly the order expr_orderless_sort would leave them, and neither sort is
 * run.  The factors of a term are the coefficient (a number: first), then the
 * variables in collation order, each a symbol or x^k (a power sorts by its
 * base first).
 *
 * MATHILDA_GB_OUTPUT_CHECK=1 runs expr_orderless_sort over every Times and
 * Plus built here anyway and reports on stderr any element it reordered (the
 * reordered, canonical, form is then the one returned).  Until v0.7014 that
 * sort always ran, as the confirmation of a pre-sort; G3.5 measured it at
 * 7 % of noon-8 mod p, the whole basis compared term by term through
 * expr_compare. */

/* The variables' collation order: ord[0..nv) the variable indices, ascending
 * under expr_compare. */
static void gb_collation_order(Expr* const* vars, int nv, int* ord) {
    for (int v = 0; v < nv; v++) {
        int j = v;
        while (j > 0 && expr_compare(vars[ord[j - 1]], vars[v]) > 0) { ord[j] = ord[j - 1]; j--; }
        ord[j] = v;
    }
}

/* The canonical order of two monomials of p, from their exponent rows: the
 * lexicographic order above, unpacked.  The fallback of gb_canon_terms for
 * rows that do not fit one 64-bit key. */
static int gb_canon_row_cmp(const int* a, const int* b, const int* ord, int nv) {
    for (int k = nv - 1; k >= 0; k--) {
        int ea = a[ord[k]], eb = b[ord[k]];
        if (ea != eb) return ea < eb ? -1 : 1;
    }
    return 0;
}

static void gb_canon_sort(size_t* idx, size_t n, size_t* tmp, const int* exps, int nv,
                          const int* ord) {
    if (n < 2) return;
    if (n < 16) {
        for (size_t i = 1; i < n; i++) {
            size_t x = idx[i], j = i;
            while (j > 0 && gb_canon_row_cmp(exps + idx[j - 1] * (size_t)nv, exps + x * (size_t)nv, ord, nv) > 0) {
                idx[j] = idx[j - 1]; j--;
            }
            idx[j] = x;
        }
        return;
    }
    size_t h = n / 2;
    gb_canon_sort(idx, h, tmp, exps, nv, ord);
    gb_canon_sort(idx + h, n - h, tmp, exps, nv, ord);
    size_t i = 0, j = h, k = 0;
    while (i < h && j < n)
        tmp[k++] = gb_canon_row_cmp(exps + idx[i] * (size_t)nv, exps + idx[j] * (size_t)nv, ord, nv) <= 0
                   ? idx[i++] : idx[j++];
    while (i < h) tmp[k++] = idx[i++];
    while (j < n) tmp[k++] = idx[j++];
    memcpy(idx, tmp, n * sizeof(size_t));
}

/* One term of the output: its packed key (gb_canon_terms), its row in p, and
 * its coefficient when that is a machine integer (small; every coefficient
 * mod p), read in one sequential pass over p so the build that follows, in
 * canonical order, touches neither p's rows nor its mpq coefficients again --
 * each a cache miss when visited out of order (G3.5). */
typedef struct { uint64_t key; size_t row; int64_t c; int small; } GbTerm;

/* The terms of one output polynomial, whichever form holds them: exponent
 * rows (n x nv ints) and either rational coefficients (q, a GBPoly's) or
 * machine words 0 < c < p (w, a GBWordBasis element's: G5.1). */
typedef struct {
    const int* exps; size_t n; int nv;
    const mpq_t* q; const uint64_t* w;
} GbTermsView;

static GbTermsView gb_view_of_poly(const GBPoly* p) {
    GbTermsView v;
    v.exps = p->exps; v.n = p->n_terms; v.nv = p->n_vars; v.q = (const mpq_t*)p->coefs; v.w = NULL;
    return v;
}

static GbTermsView gb_view_of_word(const GBWordBasis* W, size_t i) {
    GbTermsView v;
    size_t s = W->start[i];
    v.exps = W->exps + s * (size_t)W->n_vars; v.n = W->start[i + 1] - s; v.nv = W->n_vars;
    v.q = NULL; v.w = W->coefs + s;
    return v;
}

/* A word coefficient past INT64_MAX (p > 2^63) as the BigInt the rational
 * path gives it; built from two 32-bit halves (unsigned long is 32 bits on
 * LLP64). */
static Expr* gb_word_to_expr(uint64_t c) {
    mpz_t z; mpz_init(z);
    mpz_set_ui(z, (unsigned long)(c >> 32));
    mpz_mul_2exp(z, z, 32);
    mpz_add_ui(z, z, (unsigned long)(c & 0xFFFFFFFFu));
    Expr* e = expr_new_bigint_from_mpz(z);
    mpz_clear(z);
    return e;
}

/* Sort a[0..n) by key (distinct keys): insertion sort on blocks of 16, then
 * bottom-up merges through tmp. */
static void gb_term_sort(GbTerm* a, size_t n, GbTerm* tmp) {
    enum { BLK = 16 };
    for (size_t lo = 0; lo < n; lo += BLK) {
        size_t hi = lo + BLK < n ? lo + BLK : n;
        for (size_t i = lo + 1; i < hi; i++) {
            GbTerm x = a[i];
            size_t j = i;
            while (j > lo && a[j - 1].key > x.key) { a[j] = a[j - 1]; j--; }
            a[j] = x;
        }
    }
    GbTerm* src = a;
    GbTerm* dst = tmp;
    for (size_t w = BLK; w < n; w *= 2) {
        for (size_t lo = 0; lo < n; lo += 2 * w) {
            size_t mid = lo + w < n ? lo + w : n;
            size_t hi = lo + 2 * w < n ? lo + 2 * w : n;
            size_t i = lo, j = mid, o = lo;
            while (i < mid && j < hi) dst[o++] = src[j].key < src[i].key ? src[j++] : src[i++];
            while (i < mid) dst[o++] = src[i++];
            while (j < hi) dst[o++] = src[j++];
        }
        GbTerm* t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * sizeof(GbTerm));
}

/* A coefficient as a machine integer when it is one (*c), read off the limb
 * without gb_mpq_to_expr's GMP calls (which give the same Integer for it). */
static int gb_coef_small(const mpq_t q, int64_t* c) {
    if (mpz_cmp_ui(mpq_denref(q), 1) != 0 || mpz_size(mpq_numref(q)) > 1) return 0;
    mp_limb_t l = mpz_getlimbn(mpq_numref(q), 0);
    if (l > (mp_limb_t)INT64_MAX) return 0;
    *c = mpz_sgn(mpq_numref(q)) < 0 ? -(int64_t)l : (int64_t)l;
    return 1;
}

/* The terms of p in canonical order, into t[0..n_terms) (t sized 2 n_terms:
 * the upper half is the sort's buffer).  Returns b > 0 when each row packed
 * into t[i].key, b bits per exponent, the variable ord[k] in digit k (every
 * exponent below 2^b and nv b <= 64: katsura-11, 12 variables and exponents
 * below 2^5); 0 when the rows did not fit and were ordered by
 * gb_canon_row_cmp (t[i].key unused). */
static int gb_canon_terms(const GbTermsView* p, const int* ord, GbTerm* t) {
    size_t n = p->n;
    int nv = p->nv;
    int mx = 0;
    bool neg = false;
    for (size_t i = 0, m = n * (size_t)nv; i < m; i++) {
        int e = p->exps[i];
        if (e > mx) mx = e;
        if (e < 0) neg = true;
    }
    for (size_t i = 0; i < n; i++) {
        t[i].row = i;
        t[i].key = 0;
        if (p->w) {
            t[i].c = (int64_t)p->w[i];
            t[i].small = p->w[i] <= (uint64_t)INT64_MAX;
        } else {
            t[i].c = 0;
            t[i].small = gb_coef_small(p->q[i], &t[i].c);
        }
    }
    int b = 1;
    while (b < 31 && (mx >> b) != 0) b++;
    if (nv == 0) return 0;
    if (neg || (int64_t)b * nv > 64) {
        size_t* idx = (size_t*)malloc(sizeof(size_t) * 2 * (n ? n : 1));
        for (size_t i = 0; i < n; i++) idx[i] = i;
        gb_canon_sort(idx, n, idx + n, p->exps, nv, ord);
        GbTerm* u = t + n;
        for (size_t i = 0; i < n; i++) u[i] = t[idx[i]];
        memcpy(t, u, n * sizeof(GbTerm));
        free(idx);
        return 0;
    }
    for (size_t i = 0; i < n; i++) {
        const int* r = p->exps + i * (size_t)nv;
        uint64_t key = 0;
        for (int k = nv - 1; k >= 0; k--) key = (key << b) | (uint64_t)r[ord[k]];
        t[i].key = key;
    }
    gb_term_sort(t, n, t + n);
    return b;
}

/* The output's shared state.  pw: the stamped Power[x_v, e] nodes of one
 * basis, shared by every term that has the factor (an expression copy is a
 * reference count; the nodes are immutable): reimer-6's basis has 21k terms
 * over 60-odd distinct powers.
 *
 * ref, seen: the fixed-point stamp of a term, computed once.  Under
 * gb_output_plain every factor a term can have -- a number, a variable (a
 * symbol with no value and no builtin), a stamped x^k over one -- is inert,
 * so eval_mark_fixed_point gives every Times built here the same stamp: the
 * live clock and the INERT bit.  Its one side effect is to flag each variable
 * it reads as relied on (inert_observed), which a later binding of the
 * variable then sees.  So a term is stamped by eval_mark_fixed_point while it
 * has a variable no stamped term has had yet (seen[v] = 0), and afterwards
 * copies the stamp of the first such term (ref) -- the same value, without
 * the walk over its factors.  Only for an atomic coefficient (an Integer): a
 * Rational coefficient node carries no stamp of its own, and those terms keep
 * the full computation. */
typedef struct {
    int nv; int* cap; Expr*** pw; unsigned char* seen; Expr* ref;
    /* ci[c] (c < nci): the shared Integer node of a word coefficient c, for a
     * GF(p) basis with many terms per residue (katsura-11 mod 65521: 1.48 M
     * terms over 65520 values) -- one node per value instead of one per term,
     * as expr_new_integer's own cache does below 1025.  Integer nodes are
     * immutable (a mutator unshares first), so sharing is invisible. */
    Expr** ci; uint64_t nci;
} GbPowCache;

/* The cap on the coefficient cache (8 MB of pointers): a larger p shares
 * too few values per term to repay the array. */
#define GB_COEF_CACHE_MAX (UINT64_C(1) << 20)

static Expr* gb_coef_node(GbPowCache* C, int64_t c) {
    if (c >= 0 && (uint64_t)c < C->nci) {
        Expr** slot = C->ci + c;
        if (!*slot) *slot = expr_new_integer(c);
        return expr_copy(*slot);
    }
    return expr_new_integer(c);
}

/* Powers are cached for exponents below GB_POW_CACHE (the cache is a dense
 * array per variable: a basis with x^(10^8) must not allocate 10^8 slots);
 * a larger power is built for each term. */
#define GB_POW_CACHE 4096
static Expr* gb_pow_node(GbPowCache* C, Expr* const* vars, int v, int e) {
    if (e < 0 || e >= GB_POW_CACHE) {
        Expr* pa[2] = { expr_copy(vars[v]), expr_new_integer(e) };
        Expr* node = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
        eval_mark_fixed_point(node);
        return node;
    }
    if (e >= C->cap[v]) {
        int nc = 2 * e + 8;
        Expr** grown = (Expr**)realloc(C->pw[v], sizeof(Expr*) * (size_t)nc);
        for (int k = C->cap[v]; k < nc; k++) grown[k] = NULL;
        C->pw[v] = grown;
        C->cap[v] = nc;
    }
    Expr* node = C->pw[v][e];
    if (!node) {
        Expr* pa[2] = { expr_copy(vars[v]), expr_new_integer(e) };
        node = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
        eval_mark_fixed_point(node);
        C->pw[v][e] = node;
    }
    return expr_copy(node);
}

static void gb_pow_cache_free(GbPowCache* C) {
    for (int v = 0; v < C->nv; v++) {
        for (int k = 0; k < C->cap[v]; k++) if (C->pw[v][k]) expr_free(C->pw[v][k]);
        free(C->pw[v]);
    }
    free(C->pw); free(C->cap); free(C->seen);
    if (C->ref) expr_free(C->ref);
    for (uint64_t c = 0; c < C->nci; c++) if (C->ci[c]) expr_free(C->ci[c]);
    free(C->ci);
}

/* MATHILDA_GB_OUTPUT_CHECK: sort args[0..n) as the evaluator would and say
 * so on stderr when that moved anything (a developer check, not a message). */
static void gb_output_check_sort(Expr** args, size_t n, const char* what) {
    Expr* before[8];
    Expr** b = n <= 8 ? before : (Expr**)malloc(sizeof(Expr*) * n);
    memcpy(b, args, sizeof(Expr*) * n);
    expr_orderless_sort(args, n);
    for (size_t i = 0; i < n; i++)
        if (b[i] != args[i]) {
            fprintf(stderr, "GroebnerBasis output check: %s of %zu reordered at %zu\n", what, n, i);
            break;
        }
    if (b != before) free(b);
}

static Expr* gb_to_expr_canonical(const GbTermsView* p, Expr* const* vars, const int* ord,
                                  GbPowCache* C, bool check) {
    if (p->n == 0) return expr_new_integer(0);
    int nv = p->nv;
    size_t n = p->n;
    GbTerm* tt = (GbTerm*)malloc(sizeof(GbTerm) * 2 * n);
    int b = gb_canon_terms(p, ord, tt);
    uint64_t mask = b > 0 ? (((uint64_t)1 << b) - 1) : 0;
    Expr** terms = (Expr**)malloc(sizeof(Expr*) * n);
    Expr* fac[64 + 1];
    Expr** factors = nv + 1 <= 65 ? fac : (Expr**)malloc(sizeof(Expr*) * (size_t)(nv + 1));
    int ebuf[64];
    int* ex = nv <= 64 ? ebuf : (int*)malloc(sizeof(int) * (size_t)nv);
    for (size_t i = 0; i < n; i++) {
        const GbTerm* t = tt + i;
        /* ex[k]: the exponent of ord[k], from the key when it packed */
        bool constant = true;
        if (b > 0) {
            for (int k = 0; k < nv; k++) ex[k] = (int)((t->key >> (b * k)) & mask);
            constant = t->key == 0;
        } else {
            const int* row = p->exps + t->row * (size_t)nv;
            for (int k = 0; k < nv; k++) { ex[k] = row[ord[k]]; if (ex[k]) constant = false; }
        }
        size_t nf = 0;
        Expr* ce = t->small ? NULL
                 : (p->w ? gb_word_to_expr(p->w[t->row]) : gb_mpq_to_expr(p->q[t->row]));
        if (ce) factors[nf++] = ce;
        else if (t->c != 1 || constant) factors[nf++] = gb_coef_node(C, t->c);
        bool atom_coef = !ce || ce->type == EXPR_INTEGER || ce->type == EXPR_BIGINT;
        bool all_seen = atom_coef && C->ref;
        for (int k = 0; k < nv; k++) {
            if (ex[k] == 0) continue;
            int v = ord[k];
            if (!C->seen[v]) all_seen = false;
            factors[nf++] = ex[k] == 1 ? expr_copy(vars[v]) : gb_pow_node(C, vars, v, ex[k]);
        }
        if (nf == 1) { terms[i] = factors[0]; continue; }
        if (check) gb_output_check_sort(factors, nf, "a term's factors");
        terms[i] = expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
        if (all_seen && !check) {
            eval_mark_fixed_point_like(terms[i], C->ref);
        } else {
            eval_mark_fixed_point(terms[i]);
            if (atom_coef) {
                for (int k = 0; k < nv; k++) if (ex[k] > 0) C->seen[ord[k]] = 1;
                if (!C->ref) C->ref = expr_copy(terms[i]);
                else if (check && terms[i]->last_evaluated_at != C->ref->last_evaluated_at)
                    fprintf(stderr, "GroebnerBasis output check: a term's stamp differs\n");
            }
        }
    }
    if (factors != fac) free(factors);
    if (ex != ebuf) free(ex);
    free(tt);
    Expr* out;
    if (n == 1) out = terms[0];
    else {
        if (check) gb_output_check_sort(terms, n, "the terms");
        out = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
        eval_mark_fixed_point(out);
    }
    free(terms);
    return out;
}

static Expr* gb_core(Expr* res, size_t n_pos, GBOptions* optp, const Expr* pv, size_t n_polys,
                     Expr* vars_list, Expr* elim_list, Expr** hold) {
    GBOptions opt = *optp;
    (void)res;

    /* Accept a single-symbol shorthand for the variable list:
     *   GroebnerBasis[polys, x]    -> GroebnerBasis[polys, {x}]
     *   GroebnerBasis[polys, m, x] -> GroebnerBasis[polys, m, {x}]
     * We wrap symbol args in a synthetic List for uniform downstream
     * processing.  The wrappers are freed at the end of the function. */
    Expr* wrap_vars = NULL;
    Expr* wrap_elim = NULL;
    if (vars_list && !is_list(vars_list) && vars_list->type != EXPR_LINKEDLIST) {
        if (vars_list->type != EXPR_SYMBOL) return NULL;
        Expr** wrapped = (Expr**)malloc(sizeof(Expr*));
        wrapped[0] = expr_copy(vars_list);
        wrap_vars = expr_new_function(expr_new_symbol(SYM_List), wrapped, 1);
        free(wrapped);
        vars_list = wrap_vars;
    }
    if (n_pos == 3 && !is_list(elim_list) && elim_list->type != EXPR_LINKEDLIST) {
        if (elim_list->type != EXPR_SYMBOL) {
            if (wrap_vars) expr_free(wrap_vars);
            return NULL;
        }
        Expr** wrapped = (Expr**)malloc(sizeof(Expr*));
        wrapped[0] = expr_copy(elim_list);
        wrap_elim = expr_new_function(expr_new_symbol(SYM_List), wrapped, 1);
        free(wrapped);
        elim_list = wrap_elim;
    }

    /* Inexact in, inexact out: under the default CoefficientDomain, an
     * approximate coefficient anywhere in the input selects InexactNumbers at
     * the input's precision -- machine precision when a machine real occurs,
     * otherwise the least precision of its arbitrary-precision reals.  The
     * basis is still computed on the exact rationalisation of the input (see
     * normalise_polynomial); only its rendering is approximate.  An explicit
     * CoefficientDomain -> Rationals keeps the exact basis. */
    if (!opt.domain_given && opt.domain == GB_DOM_RATIONALS && opt.modulus == 0) {
        bool machine = false;
        double min_digits = 1.0e9;
        for (size_t i = 0; i < n_polys; i++)
            gb_scan_precision(gb_at(pv, i, hold), &machine, &min_digits);
        if (machine || min_digits < 1.0e9) {
            opt.domain = GB_DOM_INEXACT;
            opt.inexact_machine = machine;
            if (machine) {
                opt.inexact_prec = 16;
            } else {
                int p = (int)floor(min_digits);
                if (p < 1) p = 1;
                if (p > 100000) p = 100000;
                opt.inexact_prec = p;
            }
        }
    }

    /* Empty polynomial list -> empty basis. */
    if (n_polys == 0) {
        if (wrap_vars) expr_free(wrap_vars);
        if (wrap_elim) expr_free(wrap_elim);
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }

    /* ---- Parameter and main-variable discovery. -------------------- */
    /*
     * Two complementary inputs steer the partitioning:
     *
     *   - explicit main vars (`vars_list`) and elim vars (`elim_list`).
     *   - the `ParameterVariables -> ...` option (`opt.parameter_vars`).
     *
     * Any symbol mentioned by the polynomials that is not in any of
     * those sets and not a known mathematical constant is auto-
     * promoted to a parameter ("issue 1" / "issue 6" behaviour:
     * `GroebnerBasis[{a x^2 + 5 x - 1, ...}, {x, y}]` treats `a` as a
     * parameter instead of refusing to evaluate).  Parameters become
     * additional joint-array variables that the Buchberger engine
     * threads through; after the run, polynomials that mention no
     * main- or elim-block variable are filtered out as
     * annihilator-trivial.  The remaining polynomials carry the
     * parameters naturally as factor terms.
     */
    ExprSet param_explicit;  exprset_init(&param_explicit);
    ExprSet main_set;        exprset_init(&main_set);
    ExprSet elim_set;        exprset_init(&elim_set);

    if (opt.parameter_vars_given) push_var_list(opt.parameter_vars, &param_explicit);
    if (vars_list)                push_var_list(vars_list,           &main_set);
    if (elim_list)                push_var_list(elim_list,           &elim_set);

    /* CoefficientDomain -> Polynomials[x,...]: the named symbols are
     * coefficient-ring variables, which is exactly the parameter role.
     * Fold them into the explicit-parameter set (the Polynomials head is
     * a plain function whose args are the symbols). */
    if (opt.domain == GB_DOM_POLYNOMIALS && opt.poly_domain_vars) {
        for (size_t i = 0; i < opt.poly_domain_vars->data.function.arg_count; i++) {
            Expr* v = opt.poly_domain_vars->data.function.args[i];
            if (v->type == EXPR_SYMBOL) exprset_push_borrowed(&param_explicit, v);
        }
    }

    /* Symbols the user has named as parameters take priority over any
     * accidental presence in the main- or elim-var list.  Drop them
     * from those two sets so the joint var array stays partitioned. */
    if (param_explicit.n > 0) {
        size_t w = 0;
        for (size_t i = 0; i < main_set.n; i++) {
            if (!exprset_contains(&param_explicit, main_set.items[i])) {
                main_set.items[w++] = main_set.items[i];
            }
        }
        main_set.n = w;
        w = 0;
        for (size_t i = 0; i < elim_set.n; i++) {
            if (!exprset_contains(&param_explicit, elim_set.items[i])) {
                elim_set.items[w++] = elim_set.items[i];
            }
        }
        elim_set.n = w;
    }

    /* Auto-discover parameters: any free symbol in polys that is not
     * in main, elim, explicit-params, or a known constant.  Also
     * auto-discover main vars when none were given (the 1-arg
     * `ParameterVariables -> ...` shorthand). */
    ExprSet param_auto;  exprset_init(&param_auto);
    {
        const ExprSet* excl[3] = { &main_set, &elim_set, &param_explicit };
        for (size_t i = 0; i < n_polys; i++) {
            collect_free_symbols(gb_at(pv, i, hold),
                                 excl, 3, &param_auto);
        }
    }

    /* The combined parameter set, in first-appearance order
     * (explicit first, then auto-discovered). */
    ExprSet params;  exprset_init(&params);
    for (size_t i = 0; i < param_explicit.n; i++)
        exprset_push_borrowed(&params, param_explicit.items[i]);
    for (size_t i = 0; i < param_auto.n; i++)
        exprset_push_borrowed(&params, param_auto.items[i]);

    /* `GroebnerBasis[polys, ParameterVariables -> p]`: the main vars
     * are auto-derived as "every free symbol in polys that is not p". */
    if (main_set.n == 0 && !vars_list && param_explicit.n > 0) {
        const ExprSet* excl[3] = { &param_explicit, &elim_set, NULL };
        for (size_t i = 0; i < n_polys; i++) {
            collect_free_symbols(gb_at(pv, i, hold),
                                 excl, 2, &main_set);
        }
    }

    /* Sort -> True reverses the main-variable list before the joint
     * array is built, matching Mathematica's empirical behaviour
     * (`GroebnerBasis[polys, {x, y, z}, Sort -> True]` returns the
     * same basis as `GroebnerBasis[polys, {z, y, x}]`). */
    if (opt.sort_desc && main_set.n > 1) {
        for (size_t i = 0, j = main_set.n - 1; i < j; i++, j--) {
            Expr* tmp = main_set.items[i];
            main_set.items[i] = main_set.items[j];
            main_set.items[j] = tmp;
        }
    }

    size_t n_main = main_set.n;
    size_t n_elim = elim_set.n;
    size_t n_params = params.n;
    size_t n_vars = n_main + n_elim + n_params;
    if (n_vars == 0) {
        exprset_free(&param_explicit, false);
        exprset_free(&main_set, false);
        exprset_free(&elim_set, false);
        exprset_free(&param_auto, false);
        exprset_free(&params, false);
        if (wrap_vars) expr_free(wrap_vars);
        if (wrap_elim) expr_free(wrap_elim);
        return NULL;
    }

    /* Joint var array: [elim..., main..., params...].  Elim is the
     * lex-leading block (preserves the elimination-theorem semantics);
     * params go last so they act as the lowest-priority symbols and the
     * Buchberger run preserves their role as "coefficient carriers". */
    Expr** all_vars = (Expr**)malloc(sizeof(Expr*) * n_vars);
    for (size_t i = 0; i < n_elim; i++)   all_vars[i] = elim_set.items[i];
    for (size_t i = 0; i < n_main; i++)   all_vars[n_elim + i] = main_set.items[i];
    for (size_t i = 0; i < n_params; i++) all_vars[n_elim + n_main + i] = params.items[i];
    int elim_pivot = (int)n_elim;

    /* The 3-arg form forces Lex (with elim variables placed first) so
     * the elimination theorem applies: any monomial involving any elim
     * variable is lex-larger than any monomial without one.  Likewise
     * the parametric path forces Lex so the params-last placement
     * orders parametric coefficients below main-variable monomials and
     * the post-run "drop pure-parameter polynomials" filter is
     * mathematically the elimination-ideal contraction. */
    GBOrder use_order = (n_elim > 0 || n_params > 0) ? GB_ORDER_LEX : opt.order;

    /* Weight-matrix MonomialOrder: honoured only in the plain form (no
     * elimination, no parameters) where the joint var array equals the
     * main-variable list, so the user matrix maps directly.  The matrix
     * must be rectangular, integer, have exactly n_main columns, and
     * define a valid term order. */
    GBWeightMatrix wmat_storage;
    const GBWeightMatrix* wmat_ptr = NULL;
    int64_t* wmat_buf = NULL;
    if (opt.matrix_order) {
        if (n_elim == 0 && n_params == 0) {
            int wr = 0, wc = 0;
            int64_t* buf = parse_weight_matrix(opt.matrix_order, &wr, &wc);
            if (buf && wc == (int)n_main && gb_wmat_validate(buf, wr, wc)) {
                wmat_buf = buf;
                wmat_storage.n_rows = wr;
                wmat_storage.n_vars = wc;
                wmat_storage.w = wmat_buf;
                wmat_ptr = &wmat_storage;
                use_order = GB_ORDER_MATRIX;
            } else {
                free(buf);
                warn_once("nimpl", "MonomialOrder matrix is not a valid term "
                                   "order for these variables; falling back "
                                   "to Lexicographic");
            }
        } else {
            warn_once("nimpl", "weight-matrix MonomialOrder is not supported "
                               "with elimination or parameter variables; "
                               "falling back to Lexicographic");
        }
    }

    /* Named non-lexicographic MonomialOrder (DegreeLexicographic, Negative*):
     * build its weight matrix now that the main-variable count is known.
     * Same restriction as a user weight matrix -- honoured only in the plain
     * form where the joint var array equals the main-variable list. */
    if (opt.named_matrix_req && !wmat_ptr) {
        if (n_elim == 0 && n_params == 0) {
            int wr = 0;
            int64_t* buf = gb_build_order_matrix((int)n_main, opt.named_ds,
                                                 opt.named_rev, opt.named_neg, &wr);
            if (buf && gb_wmat_validate(buf, wr, (int)n_main)) {
                wmat_buf = buf;
                wmat_storage.n_rows = wr;
                wmat_storage.n_vars = (int)n_main;
                wmat_storage.w = wmat_buf;
                wmat_ptr = &wmat_storage;
                use_order = GB_ORDER_MATRIX;
            } else {
                free(buf);
                warn_once("nimpl", "MonomialOrder is not a valid term order for "
                                   "these variables; falling back to "
                                   "Lexicographic");
            }
        } else {
            warn_once("nimpl", "named non-lexicographic MonomialOrder is not "
                               "supported with elimination or parameter "
                               "variables; falling back to Lexicographic");
        }
    }

    /* CoefficientDomain -> RationalFunctions: only the main variables carry
     * the order over Q(params), so the ring basis need only use a BLOCK order
     * main >> params -- lex on the main variables, then degree-reverse-lex
     * on the parameters -- not lex on all of them.  Terms sharing a main
     * monomial stay contiguous (the field leading term comes first), which
     * is all gb_rational_function_reduce relies on, and the parameter block
     * no longer pays for lex: a 5-equation momentum-routing system in 4
     * unknowns and 4 parameters took over a minute under full lex and takes
     * ~0.1 s under the block order. */
    if (!wmat_ptr && opt.domain == GB_DOM_RATIONAL_FUNCTIONS && n_params > 0
        && n_elim == 0) {
        int nv = (int)n_vars, nm = (int)n_main, np = (int)n_params;
        int rows = nm + np;
        wmat_buf = (int64_t*)calloc((size_t)rows * (size_t)nv, sizeof(int64_t));
        for (int r = 0; r < nm; r++) wmat_buf[(size_t)r * nv + r] = 1;
        for (int c = nm; c < nv; c++) wmat_buf[(size_t)nm * nv + c] = 1;
        for (int k = 1; k < np; k++)               /* -e_last, ..., -e_(second) */
            wmat_buf[(size_t)(nm + k) * nv + (nv - k)] = -1;
        if (gb_wmat_validate(wmat_buf, rows, nv)) {
            wmat_storage.n_rows = rows;
            wmat_storage.n_vars = nv;
            wmat_storage.w = wmat_buf;
            wmat_ptr = &wmat_storage;
            use_order = GB_ORDER_MATRIX;
        } else {
            free(wmat_buf);
            wmat_buf = NULL;
        }
    }

    /* Convert each input polynomial. */
    int gph = gbp_switch(GBP_EXPR_IN);
    GBPoly** F = (GBPoly**)malloc(sizeof(GBPoly*) * n_polys);
    size_t nF = 0;
    bool failed = false;
    /* exponents past GB_EXP_MAX, in the input or anywhere in the
     * computation, are counted (groebner.h): the call then stays
     * unevaluated with GroebnerBasis::expbig */
    long exp_ov0 = gb_exp_overflow_count();
    /* An input that is already an expanded polynomial in the variables -- a
     * sum of (rational) multiples of products of powers of them, which is
     * what a system almost always is -- is read as it stands: when every
     * variable is a plain symbol, Expand and a re-evaluation of such a sum
     * give it back unchanged, and gb_from_expr collects like terms itself.
     * Anything else (an equation, a product to expand, an approximate
     * number, a symbol outside the variables) fails gb_from_expr and takes
     * normalise_polynomial.  This was most of the input conversion of a
     * small system (G3.5). */
    bool raw_ok = true;
    for (size_t v = 0; v < n_vars && raw_ok; v++)
        raw_ok = all_vars[v] && all_vars[v]->type == EXPR_SYMBOL;
    for (size_t i = 0; i < n_polys; i++) {
        Expr* in = gb_at(pv, i, hold);
        GBPoly* p = raw_ok ? gb_from_expr(in, all_vars, (int)n_vars,
                                          use_order, elim_pivot, wmat_ptr) : NULL;
        if (!p) {
            Expr* norm = normalise_polynomial(in);
            p = gb_from_expr(norm, all_vars, (int)n_vars, use_order, elim_pivot, wmat_ptr);
            expr_free(norm);
        }
        if (!p) { failed = true; break; }
        if (p->n_terms == 0) { gb_poly_free(p); continue; }
        F[nF++] = p;
    }
    gbp_switch(gph);
    if (gb_exp_overflow_count() != exp_ov0) {
        gb_warn_expbig();
        failed = true;
    }
    if (failed) {
        for (size_t i = 0; i < nF; i++) gb_poly_free(F[i]);
        free(F);
        free(all_vars);
        free(wmat_buf);
        exprset_free(&param_explicit, false);
        exprset_free(&main_set, false);
        exprset_free(&elim_set, false);
        exprset_free(&param_auto, false);
        exprset_free(&params, false);
        if (wrap_vars) expr_free(wrap_vars);
        if (wrap_elim) expr_free(wrap_elim);
        return NULL;
    }

    if (nF == 0) {
        /* All inputs reduced to zero -> empty basis. */
        free(F);
        free(all_vars);
        free(wmat_buf);
        exprset_free(&param_explicit, false);
        exprset_free(&main_set, false);
        exprset_free(&elim_set, false);
        exprset_free(&param_auto, false);
        exprset_free(&params, false);
        if (wrap_vars) expr_free(wrap_vars);
        if (wrap_elim) expr_free(wrap_elim);
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }

    /* Fast path: any input is a non-zero constant -> ideal = <1>.  Not
     * valid over the integers, where a constant c generates only c*Z[x]
     * (the strong basis keeps the constant), so skip it for Integers. */
    for (size_t i = 0; i < nF && opt.domain != GB_DOM_INTEGERS; i++) {
        if (gb_poly_is_constant(F[i])) {
            for (size_t j = 0; j < nF; j++) gb_poly_free(F[j]);
            free(F);
            free(all_vars);
            free(wmat_buf);
            exprset_free(&param_explicit, false);
            exprset_free(&main_set, false);
            exprset_free(&elim_set, false);
            exprset_free(&param_auto, false);
            exprset_free(&params, false);
            if (wrap_vars) expr_free(wrap_vars);
            if (wrap_elim) expr_free(wrap_elim);
            Expr** one = (Expr**)malloc(sizeof(Expr*));
            one[0] = expr_new_integer(1);
            Expr* lst = expr_new_function(expr_new_symbol(SYM_List), one, 1);
            free(one);
            return lst;
        }
    }

    /* Dispatch to the selected engine.  GroebnerWalk is honoured only in
     * the plain form (no elimination, no parameters); otherwise the
     * params-last / elim-first joint order required by the contraction
     * filter does not match the walk's source order, so we run Buchberger
     * directly (the reduced basis is identical either way). */
    size_t out_n = 0;
    GBPoly** G;
    GBWordBasis* W = NULL;   /* the GF(p) basis in words (G5.1); then G is unused */
    /* Method -> "Buchberger" switches F4 off for this call; "F4" forces the
     * multi-modular routes over Q (F4 at every prime) and reports when F4
     * produced no basis at all (an order, domain or form it does not cover).
     * Both are nesting counters the TimeConstrained unwind restores. */
    GBMethodToken mtok;
    /* the field route over Q(params): parameters, the plain form, Lex */
    bool rf_field = opt.domain == GB_DOM_RATIONAL_FUNCTIONS && n_params > 0 && n_elim == 0;
    bool rf_basis = false;
    int rf_timed_out = 0;
    gb_method_enter(opt.method, opt.certify, &mtok);
    bool declined = false;          /* no basis for what was asked: unevaluated */
    if (opt.modulus != 0) {
        /* Gröbner basis over the prime field GF(p).  The FLINT engine (F4 /
         * F5 / the hybrid) takes the rational generators directly and hands
         * back GBPolys -- no GFpPoly round trip, which (each way through mpq)
         * cost as much as a small basis itself -- in Lexicographic,
         * DegreeLexicographic or DegreeReverseLexicographic, for any prime
         * below 2^64.  With MATHILDA_GB_FLINT=off (or no FLINT) the gbmod.c
         * engine takes Lex and DRL below 2^31.
         *
         * No answer over another field or in another order than the one
         * asked for (until v0.6970/v0.6971 each of these came back without
         * a word, or with a note only):
         *   - a coefficient whose denominator p divides has no image in
         *     GF(p) (1/p does not exist there): GroebnerBasis::nmod, the call
         *     unevaluated, as Factor does -- it was the basis over Q;
         *   - the elimination form and parameters: their order is plain Lex
         *     (eliminated variables first, parameters last), which GF(p) has
         *     -- they were computed over Q;
         *   - an order no GF(p) engine has (a weight matrix):
         *     GroebnerBasis::modord, unevaluated -- it was Lex;
         *   - CoefficientDomain -> RationalFunctions with parameters or
         *     InexactNumbers: GroebnerBasis::modnimpl, unevaluated. */
        uint64_t mp = opt.modulus;
        if ((opt.domain == GB_DOM_RATIONAL_FUNCTIONS && n_params > 0) || opt.domain == GB_DOM_INEXACT) {
            warn_once("modnimpl", "Modulus -> p is not available with CoefficientDomain -> "
                                  "RationalFunctions or InexactNumbers.");
            declined = true;
        }
        for (size_t i = 0; i < nF && !declined; i++) {
            bool pole = false;
            mpz_t pz; mpz_init(pz);
            mpz_set_ui(pz, (unsigned long)(mp >> 32));
            mpz_mul_2exp(pz, pz, 32);
            mpz_add_ui(pz, pz, (unsigned long)(mp & 0xFFFFFFFFu));
            for (size_t t = 0; t < F[i]->n_terms && !pole; t++)
                pole = mpz_divisible_p(mpq_denref(F[i]->coefs[t]), pz) != 0;
            mpz_clear(pz);
            if (pole) {
                Expr* fe = eval_and_free(gb_to_expr(F[i], all_vars));
                char* fs = expr_to_string(fe);
                char ps[24];
                snprintf(ps, sizeof ps, "%llu", (unsigned long long)mp);
                mth_message("GroebnerBasis", "nmod", "%s is not valid modulo %s.", fs, ps);
                free(fs);
                expr_free(fe);
                declined = true;
            }
        }
        GBPoly** R = NULL; size_t nr = 0;
        /* The basis in machine words when it goes straight to the canonical
         * output (no elimination filter or parameter step reads it): G5.1.
         * MATHILDA_GB_WORD_OUT=off keeps the GBPoly path (A/B). */
        const char* wo = getenv("MATHILDA_GB_WORD_OUT");
        bool want_words = n_elim == 0 && n_params == 0 && opt.domain != GB_DOM_INTEGERS
                          && gb_output_plain(all_vars, n_vars) && !getenv("MATHILDA_GB_OUTPUT_EVAL")
                          && !(wo && strcmp(wo, "off") == 0);
        if (!declined && want_words && gb_flint_buchberger_mod_words(F, nF, mp, &R, &nr, &W)) {
            G = R; out_n = W ? 0 : nr;
        } else if (!declined && !want_words && gb_flint_buchberger_mod(F, nF, mp, &R, &nr)) {
            G = R; out_n = nr;
        } else if (!declined && tc_deadline_passed()) {
            /* FLINT stopped on the deadline: no other engine now; the empty
             * basis is discarded with the tripped TimeConstrained's Abort[] */
            tc_note_deadline();
            G = NULL; out_n = 0;
        } else if (!declined && (use_order == GB_ORDER_LEX || use_order == GB_ORDER_GREVLEX)
                   && n_elim == 0 && n_params == 0 && mp < ((uint64_t)1 << 31)) {
            GBOrder morder = use_order;
            GFpPoly** MF = (GFpPoly**)malloc(sizeof(GFpPoly*) * (nF ? nF : 1));
            size_t nMF = 0;
            for (size_t i = 0; i < nF && !declined; i++) {
                GFpPoly* q = gfp_from_gbpoly(F[i], morder, mp);
                if (!q) { declined = true; break; }     /* checked above: cannot happen */
                if (q->n_terms) MF[nMF++] = q; else gfp_poly_free(q);
            }
            if (!declined) {
                size_t nMG = 0;
                GFpPoly** MG = nMF ? gfp_buchberger(MF, nMF, &nMG) : NULL;
                G = (GBPoly**)malloc(sizeof(GBPoly*) * (nMG ? nMG : 1));
                for (size_t i = 0; i < nMG; i++) G[i] = gbpoly_from_gfp(MG[i]);
                out_n = nMG;
                gfp_basis_free(MG, nMG);
            }
            for (size_t i = 0; i < nMF; i++) gfp_poly_free(MF[i]);
            free(MF);
        } else if (!declined) {
            if (use_order != GB_ORDER_LEX && use_order != GB_ORDER_GREVLEX
                && !(use_order == GB_ORDER_MATRIX && gb_flint_has_order(use_order, wmat_ptr, (int)n_vars)))
                warn_once("modord", "Modulus -> p is supported for the orders Lexicographic, "
                                    "DegreeLexicographic and DegreeReverseLexicographic.");
            else
                warn_once("modnimpl", "no GF(p) engine is available for this form "
                                      "(FLINT is off or absent).");
            declined = true;
        }
        if (declined) { G = NULL; out_n = 0; }
    } else if (opt.domain == GB_DOM_INTEGERS) {
        /* Strong Gröbner basis over Z (parameters are ordinary variables
         * in the PID polynomial ring Z[vars]). */
        G = gb_strong_buchberger(F, nF, &out_n);
    } else if (opt.domain == GB_DOM_INEXACT && opt.method != GB_METHOD_WALK
               && n_elim == 0 && n_params == 0
               && gb_flint_lex_inexact(F, nF, numeric_digits_to_bits((double)opt.inexact_prec),
                                       &G, &out_n)) {
        /* InexactNumbers, Lex, zero-dimensional: the coefficients come from
         * a numeric FGLM whose precision is checked (gb_flint.c) instead of
         * from the exact rationals, which is where the exact route spends
         * most of its time. */
    } else if (opt.method == GB_METHOD_WALK && n_elim == 0 && n_params == 0) {
        G = gb_groebner_walk(F, nF, use_order, wmat_ptr, &out_n);
    } else if (rf_field && gb_ratfun_modular(F, nF, (int)n_main, &G, &out_n, &rf_timed_out)) {
        /* CoefficientDomain -> RationalFunctions: the reduced basis over
         * Q(params) itself, read off specialisations of the parameters and
         * certified (gb_ratfun.c) -- not the ring basis over Q[params], a
         * basis of the ideal in all the variables under an eliminating block
         * order, which is a far larger object (Kauers' system from the
         * algebraic integrator: no answer in minutes that way, 8 ms this
         * way).  Already in the field normal form: no autoreduction below. */
        rf_basis = true;
    } else if (rf_timed_out) {
        /* the deadline passed in the modular route: no other engine now */
        tc_note_deadline();
        G = NULL; out_n = 0;
    } else {
        G = gb_buchberger(F, nF, &out_n);
    }
    if (!gb_method_leave(&mtok))
        warn_once(opt.method == GB_METHOD_F5 ? "f5na" : "f4na",
                  opt.method == GB_METHOD_F5
                  ? "F5 does not cover this order, coefficient domain or form; "
                    "the basis was computed by Buchberger's algorithm."
                  : "F4 does not cover this order, coefficient domain or form; "
                    "the basis was computed by Buchberger's algorithm.");

    /* An exponent of the basis past GB_EXP_MAX was stored saturated: the
     * basis is not the answer (groebner.h). */
    if (!declined && gb_exp_overflow_count() != exp_ov0) {
        for (size_t i = 0; i < out_n; i++) if (G && G[i]) gb_poly_free(G[i]);
        free(G);
        G = NULL; out_n = 0;
        gb_word_basis_free(W); W = NULL;
        gb_warn_expbig();
        declined = true;
    }

    /* The weight matrix is still read by the RationalFunctions reduction
     * below (it orders the pseudo-reduction's products), so it is freed
     * after that; the rest of the path only feeds gb_to_expr, which reads
     * exponents and coefficients, not the order. */

    /* Free input working set. */
    for (size_t i = 0; i < nF; i++) gb_poly_free(F[i]);
    free(F);
    if (declined) {
        free(all_vars);
        free(wmat_buf);
        exprset_free(&param_explicit, false);
        exprset_free(&main_set, false);
        exprset_free(&elim_set, false);
        exprset_free(&param_auto, false);
        exprset_free(&params, false);
        if (wrap_vars) expr_free(wrap_vars);
        if (wrap_elim) expr_free(wrap_elim);
        return NULL;
    }

    /* Elimination filter: drop polynomials that still mention any elim
     * variable.  By the elimination theorem, the surviving polynomials
     * form a Gröbner basis of the elimination ideal. */
    if (n_elim > 0) {
        int* elim_idx = (int*)malloc(sizeof(int) * n_elim);
        for (size_t i = 0; i < n_elim; i++) elim_idx[i] = (int)i;
        size_t k = 0;
        for (size_t i = 0; i < out_n; i++) {
            if (gb_poly_free_of_vars(G[i], elim_idx, (int)n_elim)) {
                G[k++] = G[i];
            } else {
                gb_poly_free(G[i]);
            }
        }
        out_n = k;
        free(elim_idx);
    }

    /* Note: we INTENTIONALLY do NOT drop polynomials whose every term
     * has exponent zero in every main / elim variable.  Mathematica
     * keeps such "pure-parameter" polynomials in the basis when they
     * arise -- they are precisely the consistency conditions on the
     * parameter values that an over-determined system imposes (see the
     * `1625 x^8 + ... + 2` element returned by the issue-6 case
     * `GroebnerBasis[{...}, {y, z}]`).  The Buchberger run over
     * Z[params][main_vars] under params-last lex already produces them
     * as constants in the (y, z) coefficient ring. */

    /* CoefficientDomain -> RationalFunctions: the parameters live in the
     * coefficient FIELD Q(params), so they are units.  Autoreduce the ring
     * basis into the (smaller) Gröbner basis over Q(params)[main_vars],
     * dropping generators whose main leading monomial is redundant.  Only
     * meaningful when parameters are present (Q() over no params is just
     * Q) and in the plain form (no elimination block). */
    if (opt.domain == GB_DOM_RATIONAL_FUNCTIONS && n_params > 0
        && n_elim == 0 && !rf_basis) {
        int n_field_main = (int)(n_vars - n_params);
        gb_rational_function_reduce(G, &out_n, n_field_main);
    }
    /* wmat_buf is NOT freed here: every GBPoly in G points at it (its
     * monomial order), and the conversion below still sorts terms through it
     * (gb_main_coefficients -> gb_poly_normalize -> gb_cmp).  Freeing it first
     * was a use-after-free that a reused block turned into a wrong basis or an
     * unbounded coefficient-explosion run.  It is released with G. */

    /* If the basis collapses to {<non-zero constant>} -> {1}.  Over the
     * integers a constant generator c means the ideal is c*Z[x] (not <1>
     * unless |c| == 1), so the strong basis keeps the constant verbatim. */
    bool has_const = false;
    for (size_t i = 0; i < out_n && opt.domain != GB_DOM_INTEGERS; i++) {
        if (gb_poly_is_constant(G[i]) && !gb_poly_is_zero(G[i])) {
            has_const = true; break;
        }
    }
    /* a word basis's terms are nonzero: a constant element is one term with
     * an all-zero row */
    for (size_t i = 0; W && i < W->n && !has_const; i++) {
        if (W->start[i + 1] - W->start[i] != 1) continue;
        const int* r = W->exps + W->start[i] * (size_t)W->n_vars;
        bool z = true;
        for (int v = 0; v < W->n_vars && z; v++) z = r[v] == 0;
        has_const = z;
    }
    if (has_const) {
        gb_word_basis_free(W);
        gb_basis_free(G, out_n);
        free(wmat_buf);
        free(all_vars);
        exprset_free(&param_explicit, false);
        exprset_free(&main_set, false);
        exprset_free(&elim_set, false);
        exprset_free(&param_auto, false);
        exprset_free(&params, false);
        if (wrap_vars) expr_free(wrap_vars);
        if (wrap_elim) expr_free(wrap_elim);
        Expr** one = (Expr**)malloc(sizeof(Expr*));
        one[0] = expr_new_integer(1);
        Expr* lst = expr_new_function(expr_new_symbol(SYM_List), one, 1);
        free(one);
        return lst;
    }

    /* Convert each basis polynomial back to an Expr.  Parameters
     * naturally appear as factor terms because they live in the joint
     * `all_vars` array and gb_to_expr emits one factor per non-zero
     * exponent slot. */
    gbp_switch(GBP_EXPR_OUT);           /* to the return (gbp_end closes it) */
    if (W) out_n = W->n;
    if (gbp_on) {
        GBP_COUNT(GBC_OUT_ELEMS, out_n);
        for (size_t i = 0; i < out_n; i++)
            GBP_COUNT(GBC_OUT_TERMS, W ? W->start[i + 1] - W->start[i] : G[i]->n_terms);
    }
    Expr** items = (out_n > 0) ? (Expr**)malloc(sizeof(Expr*) * out_n) : NULL;
    if (opt.domain == GB_DOM_INEXACT) {
#ifdef USE_MPFR
        /* Approximate-arithmetic output: monic, MPFR coefficients at the
         * requested decimal precision (its mantissa width, guard included). */
        mpfr_prec_t bits = (mpfr_prec_t)numeric_digits_to_bits((double)opt.inexact_prec);
        for (size_t i = 0; i < out_n; i++) {
            items[i] = gb_to_expr_inexact(G[i], all_vars, bits);
            if (opt.inexact_machine) {
                /* Machine-real input: machine-real coefficients. */
                Expr* m = numericalize(items[i], numeric_machine_spec());
                if (m) { expr_free(items[i]); items[i] = m; }
            }
        }
#else
        /* No MPFR: fall back to the exact rendering of the basis. */
        for (size_t i = 0; i < out_n; i++) {
            items[i] = gb_to_expr(G[i], all_vars);
        }
#endif
    } else if (opt.domain == GB_DOM_RATIONAL_FUNCTIONS && n_params > 0
               && n_elim == 0) {
        /* Over Q(params) a parameter polynomial is a unit: divide each
         * generator by the GCD of its coefficients over the main variables,
         * so Q x2 - p1 Q is reported as x2 - p1 (as the reference does). */
        for (size_t i = 0; i < out_n; i++) {
            items[i] = gb_to_expr(G[i], all_vars);
            size_t nc = 0;
            GBPoly** cs = gb_main_coefficients(G[i], (int)n_main, &nc);
            Expr** ce = (Expr**)malloc(sizeof(Expr*) * (nc ? nc : 1));
            for (size_t c = 0; c < nc; c++) {
                ce[c] = gb_to_expr(cs[c], all_vars);
                gb_poly_free(cs[c]);
            }
            free(cs);
            Expr* g = (nc > 1) ? eval_and_free(internal_polynomialgcd(ce, nc))
                               : (nc == 1 ? ce[0] : NULL);
            free(ce);
            if (g && !(g->type == EXPR_INTEGER || g->type == EXPR_BIGINT
                       || (g->type == EXPR_FUNCTION && g->data.function.head->type == EXPR_SYMBOL
                           && g->data.function.head->data.symbol.name == SYM_Rational))) {
                Expr* q = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ items[i], expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ g, expr_new_integer(-1) }, 2) }, 2);
                items[i] = eval_and_free(internal_cancel((Expr*[]){ eval_and_free(q) }, 1));
            } else if (g) {
                expr_free(g);
            }
        }
    } else {
        bool canon = opt.domain != GB_DOM_INTEGERS && gb_output_plain(all_vars, n_vars)
                     && !getenv("MATHILDA_GB_OUTPUT_EVAL");
        const char* chk = getenv("MATHILDA_GB_OUTPUT_CHECK");
        bool check = chk && *chk && strcmp(chk, "0") != 0;
        GbPowCache PC;
        PC.nv = (int)n_vars;
        PC.cap = (int*)calloc(n_vars ? n_vars : 1, sizeof(int));
        PC.pw = (Expr***)calloc(n_vars ? n_vars : 1, sizeof(Expr**));
        PC.seen = (unsigned char*)calloc(n_vars ? n_vars : 1, 1);
        PC.ref = NULL;
        PC.ci = NULL; PC.nci = 0;
        if (W && opt.modulus <= GB_COEF_CACHE_MAX && W->start[W->n] >= opt.modulus) {
            PC.nci = opt.modulus;
            PC.ci = (Expr**)calloc((size_t)PC.nci, sizeof(Expr*));
        }
        int ordbuf[64];
        int* ord = n_vars <= 64 ? ordbuf : (int*)malloc(sizeof(int) * n_vars);
        if (canon) gb_collation_order(all_vars, (int)n_vars, ord);
        for (size_t i = 0; i < out_n; i++) {
            /* a word basis is taken only when canon holds (want_words) */
            GbTermsView tv = W ? gb_view_of_word(W, i) : gb_view_of_poly(G[i]);
            items[i] = canon || W ? gb_to_expr_canonical(&tv, all_vars, ord, &PC, check)
                                  : gb_to_expr(G[i], all_vars);
        }
        if (ord != ordbuf) free(ord);
        gb_pow_cache_free(&PC);
    }
    if (W) { gb_word_basis_free(W); W = NULL; }
    else gb_basis_free(G, out_n);
    free(wmat_buf);
    free(all_vars);
    exprset_free(&param_explicit, false);
    exprset_free(&main_set, false);
    exprset_free(&elim_set, false);
    exprset_free(&param_auto, false);
    exprset_free(&params, false);
    if (wrap_vars) expr_free(wrap_vars);
    if (wrap_elim) expr_free(wrap_elim);

    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), items, out_n);
    free(items);
    return lst;
}

/* ------------------------------------------------------------------ */
/*  Initialisation                                                     */
/* ------------------------------------------------------------------ */

void groebner_init(void) {
    symtab_add_builtin("GroebnerBasis", builtin_groebner_basis);
    tc_register_unwind_counter(gb_f4_off_counter());
    tc_register_unwind_counter(gbp_depth_counter());
    tc_register_unwind_counter(gb_flint_force_modular_counter());
    tc_register_unwind_counter(gb_f5_counter());
    /* Method -> {..., "Certify" -> False}: a timeout that skips
     * gb_method_leave must not leave the unproven request in force */
    tc_register_unwind_counter(gb_flint_unproven_counter());
    SymbolDef* def = symtab_get_def("GroebnerBasis");
    if (def) def->attributes |= ATTR_PROTECTED;
}
