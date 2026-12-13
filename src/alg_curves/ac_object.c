/*
 * ac_object.c
 * -----------
 * The AlgebraicCurve object: canonicalisation and validation, the property
 * registry, the c["Prop"] dispatch and the dual top-level API.
 *
 * CANONICAL FORM.  AlgebraicCurve[f, {x, y}] (affine) or
 * AlgebraicCurve[F, {x, y, z}] (projective, F homogeneous) evaluates to the same
 * head with f replaced by its canonical representative:
 *   - a polynomial with rational coefficients in exactly the listed symbols;
 *   - cleared of denominators and content (primitive over Z), with the
 *     coefficient of the highest y power (and within it, the highest x power)
 *     positive;
 *   - of degree >= 1 in y (the package projects onto the x-line);
 *   - irreducible over Q.  A curve is a variety: a reducible f is a union of
 *     curves, reported with ::irred, and left unevaluated.
 * Absolute irreducibility (over Qbar) is NOT required at construction -- it is
 * the property "AbsolutelyIrreducibleQ", and the invariants that need it
 * (genus, ...) check it.
 *
 * The canonical form is a normal form: it evaluates to itself, cheaply (a cache
 * probe, see ac_cache.c).
 */
#include "ac_internal.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */
#include "alg_curves.h"

#include <stdarg.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "common.h"
#include "eval.h"
#include "message.h"
#include "print.h"
#include "symtab.h"
#include "sym_names.h"

int ac_quiet = 0;

void ac_msg(const char* head, const char* tag, const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(ac_quiet, head, tag, fmt, ap);
    va_end(ap);
}

char* ac_str(const Expr* e) {
    return expr_to_string_inputform_display((Expr*)e);
}

/* ------------------------------------------------------------------ */
/*  The property registry (FLINT-independent part)                     */
/* ------------------------------------------------------------------ */

#ifdef USE_FLINT
typedef struct {
    const char* name;       /* property string                     */
    const char* head;       /* top-level head (interned) or NULL   */
    AcPropFn    fn;
    size_t      min_rest, max_rest;
} AcProp;

#define AC_MAX_PROPS 96
static AcProp g_props[AC_MAX_PROPS];
static size_t g_nprops = 0;

/* A named Method of a property: reachable as Method -> "name" on the property
 * and its head, and as the head Head`name of its own. */
typedef struct {
    const char* prop;       /* the property it belongs to                 */
    const char* name;       /* the Method string                           */
    char*       head;       /* "Head`name" (owned)                         */
    AcPropFn    fn;
} AcMethod;

#define AC_MAX_METHODS 96
static AcMethod g_methods[AC_MAX_METHODS];
static size_t g_nmethods = 0;
#endif

static Expr* builtin_ac_head(Expr* res);
static Expr* builtin_ac_method_head(Expr* res);

void ac_register_property(const char* name, const char* head, AcPropFn fn,
                          size_t min_rest, size_t max_rest, const char* doc) {
#ifdef USE_FLINT
    if (g_nprops < AC_MAX_PROPS) {
        AcProp* p = &g_props[g_nprops++];
        p->name = name;
        p->head = head;
        p->fn = fn;
        p->min_rest = min_rest;
        p->max_rest = max_rest;
    }
#else
    (void)name; (void)fn; (void)min_rest; (void)max_rest;
#endif
    if (head) {
        symtab_add_builtin(head, builtin_ac_head);
        symtab_get_def(head)->attributes |= ATTR_PROTECTED;
        if (doc) symtab_set_docstring(head, doc);
    }
}

void ac_register_method(const char* prop, const char* head, const char* method,
                        AcPropFn fn, const char* doc) {
    if (!head) {
        /* a property without a top-level head: Method -> "method" only */
#ifdef USE_FLINT
        if (g_nmethods < AC_MAX_METHODS) {
            AcMethod* m = &g_methods[g_nmethods++];
            m->prop = prop;
            m->name = method;
            m->head = NULL;
            m->fn = fn;
        }
#else
        (void)prop; (void)method; (void)fn;
#endif
        (void)doc;
        return;
    }
    size_t hl = strlen(head), ml = strlen(method);
    char* full = mth_xmalloc(hl + ml + 2);
    memcpy(full, head, hl);
    full[hl] = '`';
    memcpy(full + hl + 1, method, ml + 1);
#ifdef USE_FLINT
    if (g_nmethods < AC_MAX_METHODS) {
        AcMethod* m = &g_methods[g_nmethods++];
        m->prop = prop;
        m->name = method;
        m->head = full;
        m->fn = fn;
    }
#else
    (void)prop; (void)fn;
#endif
    symtab_add_builtin(full, builtin_ac_method_head);
    symtab_get_def(full)->attributes |= ATTR_PROTECTED;
    if (doc) symtab_set_docstring(full, doc);
#ifndef USE_FLINT
    free(full);
#endif
}

#ifndef USE_FLINT

static Expr* builtin_ac_method_head(Expr* res) {
    const char* h = res->data.function.head->type == EXPR_SYMBOL
                        ? res->data.function.head->data.symbol.name : "AlgebraicCurve";
    mth_message(h, "noflint", "%s", "The algebraic-curves package requires FLINT.");
    return NULL;
}

static Expr* builtin_ac_head(Expr* res) {
    const char* h = res->data.function.head->type == EXPR_SYMBOL
                        ? res->data.function.head->data.symbol.name : "AlgebraicCurve";
    mth_message(h, "noflint", "%s", "The algebraic-curves package requires FLINT.");
    return NULL;
}

Expr* ac_apply(const Expr* curve, Expr* const* args, size_t nargs) {
    (void)curve; (void)args; (void)nargs;
    return NULL;
}

static Expr* builtin_algebraic_curve(Expr* res) { return builtin_ac_head(res); }
static Expr* builtin_algebraic_curve_q(Expr* res) {
    (void)res;
    return expr_new_symbol(SYM_False);
}

#else /* USE_FLINT */

#include <flint/fmpq_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>
#include "flint_bridge_internal.h"

/* ------------------------------------------------------------------ */
/*  Canonicalisation                                                   */
/* ------------------------------------------------------------------ */

static int vars_ok(const Expr* vars) {
    if (!ac_is_head(vars, SYM_List)) return 0;
    size_t n = vars->data.function.arg_count;
    if (n != 2 && n != 3) return 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* v = vars->data.function.args[i];
        if (v->type != EXPR_SYMBOL) return 0;
        for (size_t j = 0; j < i; j++)
            if (vars->data.function.args[j]->data.symbol.name == v->data.symbol.name) return 0;
    }
    return 1;
}

/* F homogeneous in x, y, z -> its dehomogenisation f(x, y) = F(x, y, 1)
 * (primitive).  0 when F is not a homogeneous rational polynomial in them. */
static int projective_to_bpoly(ac_bpoly_t B, const Expr* F, const Expr* vars, int* homog) {
    *homog = 1;
    VarSet vs;
    char* names[3];
    for (int i = 0; i < 3; i++) names[i] = (char*)vars->data.function.args[i]->data.symbol.name;
    vs.names = names;
    vs.count = 3;
    vs.cap = 3;
    const fmpq_mpoly_ctx_struct* qctx = fb_ctx_lex(3);
    fmpq_mpoly_t q;
    fmpq_mpoly_init(q, qctx);
    int ok = fb_to_mpoly(F, q, qctx, &vs);
    if (ok) {
        slong n = fmpq_mpoly_length(q, qctx);
        ulong e[3];
        slong deg = -1;
        fmpq_t c;
        fmpq_init(c);
        fmpz_t L, t;
        fmpz_init(L);
        fmpz_init(t);
        fmpz_one(L);
        for (slong k = 0; k < n && *homog; k++) {
            fmpq_mpoly_get_term_exp_ui(e, q, k, qctx);
            slong d = (slong)(e[0] + e[1] + e[2]);
            if (deg < 0) deg = d;
            else if (d != deg) *homog = 0;
            fmpq_mpoly_get_term_coeff_fmpq(c, q, k, qctx);
            fmpz_lcm(L, L, fmpq_denref(c));
        }
        if (*homog) {
            ac_bpoly_zero(B);
            for (slong k = 0; k < n; k++) {
                fmpq_mpoly_get_term_exp_ui(e, q, k, qctx);
                fmpq_mpoly_get_term_coeff_fmpq(c, q, k, qctx);
                fmpz_divexact(t, L, fmpq_denref(c));
                fmpz_mul(t, t, fmpq_numref(c));
                fmpz_t old;
                fmpz_init(old);
                ac_bpoly_get_coeff(old, B, (slong)e[0], (slong)e[1]);
                fmpz_add(t, t, old);
                ac_bpoly_set_coeff(B, (slong)e[0], (slong)e[1], t);
                fmpz_clear(old);
            }
            ac_bpoly_primitive(B, B);
        } else {
            ok = 0;
        }
        fmpq_clear(c);
        fmpz_clear(L);
        fmpz_clear(t);
    }
    fmpq_mpoly_clear(q, qctx);
    return ok;
}

/* The factorisation of f over Q as an Expr, for the ::irred message. */
static Expr* factored_expr(const Expr* f) {
    return ac_eval(ac_fn(SYM_Factor, 1, expr_copy((Expr*)f)));
}

/* Is f (primitive) irreducible over Q?  1 yes, 0 no, -1 unknown. */
static int bpoly_irreducible_q(const ac_bpoly_t B) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_mpoly_t m;
    fmpz_mpoly_init(m, ctx);
    ac_bpoly_to_mpoly(m, B);
    fmpz_mpoly_factor_t fac;
    fmpz_mpoly_factor_init(fac, ctx);
    int r = -1;
    if (fmpz_mpoly_factor(fac, m, ctx))
        r = (fac->num == 1 && fmpz_is_one(fac->exp + 0)) ? 1 : 0;
    fmpz_mpoly_factor_clear(fac, ctx);
    fmpz_mpoly_clear(m, ctx);
    return r;
}

Expr* ac_canonicalize(const char* head, const Expr* f, const Expr* vars) {
    if (!vars_ok(vars)) {
        char* s = ac_str(vars);
        ac_msg(head, "vars", "%s is not a list of two or three distinct symbols.", s);
        free(s);
        return NULL;
    }
    int projective = vars->data.function.arg_count == 3;
    const Expr* x = vars->data.function.args[0];
    const Expr* y = vars->data.function.args[1];
    ac_bpoly_t B;
    ac_bpoly_init(B);
    int ok, homog = 1;
    if (projective) ok = projective_to_bpoly(B, f, vars, &homog);
    else ok = ac_bpoly_from_expr(B, f, x, y);
    Expr* out = NULL;
    if (!ok) {
        char* s = ac_str(f);
        char* v = ac_str(vars);
        if (!homog)
            ac_msg(head, "hom", "%s is not a homogeneous polynomial in %s.", s, v);
        else
            ac_msg(head, "poly", "%s is not a polynomial with rational coefficients in %s.", s, v);
        free(s);
        free(v);
    } else if (ac_bpoly_deg_y(B) < 1) {
        char* s = ac_str(f);
        char* v = ac_str(y);
        ac_msg(head, "ydeg", "The curve %s does not involve %s; the package projects onto the first variable and needs positive degree in the second.", s, v);
        free(s);
        free(v);
    } else {
        int irr = bpoly_irreducible_q(B);
        if (irr != 1) {
            char* s = ac_str(f);
            Expr* fe = factored_expr(f);
            char* fs = ac_str(fe);
            if (irr == 0)
                ac_msg(head, "irred", "%s is not irreducible over the rationals: it is %s.", s, fs);
            else
                ac_msg(head, "irred", "Irreducibility of %s over the rationals could not be decided.", s);
            free(s);
            free(fs);
            expr_free(fe);
        } else {
            Expr* poly;
            if (projective) {
                const fmpz_mpoly_ctx_struct* ctx3 = ac_mctx3();
                fmpz_mpoly_t F;
                fmpz_mpoly_init(F, ctx3);
                ac_bpoly_homogenize(F, B);
                poly = ac_mpoly3_to_expr(F, x, y, vars->data.function.args[2]);
                fmpz_mpoly_clear(F, ctx3);
            } else {
                poly = ac_bpoly_to_expr(B, x, y);
            }
            out = ac_fn(SYM_AlgebraicCurve, 2, poly, expr_copy((Expr*)vars));
            if (!ac_cache_contains(out)) {
                AcCurve* rec = ac_curve_new(expr_copy(out), B);
                ac_curve_release(ac_cache_insert(rec));
            }
        }
    }
    ac_bpoly_clear(B);
    return out;
}

AcCurve* ac_curve_from_args(const char* head, Expr* const* args, size_t n, size_t* consumed) {
    *consumed = 0;
    if (n >= 1 && ac_is_curve_expr(args[0])) {
        AcCurve* c = ac_curve_lookup(args[0]);
        if (!c) {
            /* Not cached (evicted, or never canonicalised): re-validate. */
            Expr* canon = ac_canonicalize(head, args[0]->data.function.args[0],
                                          args[0]->data.function.args[1]);
            if (!canon) return NULL;
            c = ac_curve_lookup(canon);
            expr_free(canon);
        }
        if (c) *consumed = 1;
        return c;
    }
    if (n >= 2 && ac_is_head(args[1], SYM_List)) {
        Expr* canon = ac_canonicalize(head, args[0], args[1]);
        if (!canon) return NULL;
        AcCurve* c = ac_curve_lookup(canon);
        expr_free(canon);
        if (c) *consumed = 2;
        return c;
    }
    /* neither form: say so (it stayed silent, e.g. AlgebraicCurveGenus[y^2 - x^3 - 1]) */
    if (n >= 1)
        ac_msg(head, "curve", "%s",
               "The curve must be given as an AlgebraicCurve or as a polynomial followed by its variables {x, y}.");
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Builtins                                                           */
/* ------------------------------------------------------------------ */

static Expr* builtin_algebraic_curve(Expr* res) {
    size_t n = res->data.function.arg_count;
    if (n > 2) {
        /* an option, not a stray argument: say which */
        const Expr* o = res->data.function.args[2];
        if ((ac_is_head(o, SYM_Rule) || ac_is_head(o, SYM_RuleDelayed)) && o->data.function.arg_count == 2) {
            const Expr* k = o->data.function.args[0];
            char* ks = ac_str(k);
            if (k->type == EXPR_SYMBOL && strcmp(k->data.symbol.name, "Extension") == 0)
                ac_msg(SYM_AlgebraicCurve, "extn", "%s",
                       "Curves over number fields (Extension -> ...) are not supported yet; the coefficients must be rational.");
            else
                ac_msg(SYM_AlgebraicCurve, "optx", "Unknown option %s in AlgebraicCurve.", ks);
            free(ks);
            return NULL;
        }
    }
    if (n != 2) return builtin_arg_error("AlgebraicCurve", n, 2, 2);
    if (ac_cache_contains(res)) return NULL;          /* canonical, validated */
    Expr* canon = ac_canonicalize(SYM_AlgebraicCurve, res->data.function.args[0],
                                  res->data.function.args[1]);
    if (!canon) return NULL;
    if (expr_eq(canon, res)) { expr_free(canon); return NULL; }
    return canon;
}

static Expr* builtin_algebraic_curve_q(Expr* res) {
    size_t n = res->data.function.arg_count;
    if (n != 1) return builtin_arg_error("AlgebraicCurveQ", n, 1, 1);
    const Expr* e = res->data.function.args[0];
    int ok = 0;
    if (ac_is_curve_expr(e)) {
        if (ac_cache_contains(e)) ok = 1;
        else {
            int saved = ac_quiet;
            ac_quiet = 1;
            Expr* canon = ac_canonicalize(SYM_AlgebraicCurveQ, e->data.function.args[0],
                                          e->data.function.args[1]);
            ac_quiet = saved;
            ok = canon && expr_eq(canon, e);
            if (canon) expr_free(canon);
        }
    }
    return expr_new_symbol(ok ? SYM_True : SYM_False);
}

static const AcProp* find_prop_by_name(const char* name) {
    for (size_t i = 0; i < g_nprops; i++)
        if (strcmp(g_props[i].name, name) == 0) return &g_props[i];
    return NULL;
}

static const AcProp* find_prop_by_head(const char* head) {
    for (size_t i = 0; i < g_nprops; i++)
        if (g_props[i].head == head) return &g_props[i];
    return NULL;
}

static Expr* props_list(void) {
    Expr** items = mth_xmalloc((g_nprops + 1) * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < g_nprops; i++) items[k++] = expr_new_string(g_props[i].name);
    Expr* l = ac_list(items, k);
    free(items);
    return ac_eval(ac_fn(SYM_Sort, 1, l));
}

/* The head of the user's call being evaluated; see ac_call_head. */
static const char* g_call_head = NULL;

/* used: the arguments the curve took (1 for an AlgebraicCurve, 2 for f, {x, y});
 * an arity message counts the call as written (WeierstrassForm[f, {x, y}] has 2
 * arguments and needs 3, not "1 argument; 2 or 3 expected"). */
static Expr* call_prop(const AcProp* p, AcCurve* c, const char* who,
                       Expr* const* rest, size_t nrest, size_t used) {
    if (nrest < p->min_rest || nrest > p->max_rest) {
        if (who != SYM_AlgebraicCurve)
            return builtin_arg_error(who, nrest + used, p->min_rest + used,
                                     p->max_rest == SIZE_MAX ? SIZE_MAX : p->max_rest + used);
        /* c["Prop", rest...]: count the property's own arguments. */
        if (p->max_rest == SIZE_MAX)
            ac_msg(who, "pargs", "Property %s takes at least %zu argument(s); %zu given.",
                   p->name, p->min_rest, nrest);
        else
            ac_msg(who, "pargs", "Property %s takes %zu to %zu argument(s); %zu given.",
                   p->name, p->min_rest, p->max_rest, nrest);
        return NULL;
    }
    return p->fn(c, rest, nrest);
}

static const AcMethod* find_method(const char* prop, const char* name) {
    for (size_t i = 0; i < g_nmethods; i++)
        if (strcmp(g_methods[i].prop, prop) == 0 && strcmp(g_methods[i].name, name) == 0)
            return &g_methods[i];
    return NULL;
}

static int is_method_rule(const Expr* e) {
    return (ac_is_head(e, SYM_Rule) || ac_is_head(e, SYM_RuleDelayed)) &&
           e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_SYMBOL &&
           e->data.function.args[0]->data.symbol.name == SYM_Method;
}

/* Strip a trailing Method -> m from rest and dispatch: Automatic (or no
 * option) runs the property itself, a registered method name runs that
 * method, anything else is ::method. */
static Expr* call_prop_method(const AcProp* p, AcCurve* c, const char* who,
                              Expr* const* rest, size_t nrest, size_t used) {
    if (nrest == 0 || !is_method_rule(rest[nrest - 1]))
        return call_prop(p, c, who, rest, nrest, used);
    const Expr* v = rest[nrest - 1]->data.function.args[1];
    const char* name = NULL;
    if (v->type == EXPR_STRING) name = v->data.string;
    else if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) name = "Automatic";
    if (name && strcmp(name, "Automatic") == 0) return call_prop(p, c, who, rest, nrest - 1, used);
    const AcMethod* m = name ? find_method(p->name, name) : NULL;
    if (!m) {
        char* vs = ac_str(v);
        size_t cap = 64, len = 0;
        char* list = mth_xmalloc(cap);
        list[0] = 0;
        for (size_t i = 0; i < g_nmethods; i++) {
            if (strcmp(g_methods[i].prop, p->name) != 0) continue;
            size_t need = strlen(g_methods[i].name) + 4;
            if (len + need + 1 > cap) { cap = 2 * (len + need + 1); list = mth_xrealloc(list, cap); }
            len += (size_t)snprintf(list + len, cap - len, "%s\"%s\"", len ? ", " : "", g_methods[i].name);
        }
        if (len) ac_msg(who, "method", "Method -> %s is not Automatic or one of {%s}.", vs, list);
        else ac_msg(who, "method", "Method -> %s is not valid: Automatic is the only method.", vs);
        free(vs);
        free(list);
        return NULL;
    }
    AcProp q = *p;
    q.fn = m->fn;
    return call_prop(&q, c, who, rest, nrest - 1, used);
}

static Expr* builtin_ac_method_head(Expr* res) {
    const char* head = res->data.function.head->data.symbol.name;
    const AcMethod* m = NULL;
    for (size_t i = 0; i < g_nmethods; i++)
        if (g_methods[i].head && strcmp(g_methods[i].head, head) == 0) { m = &g_methods[i]; break; }
    if (!m) return NULL;
    const AcProp* p = find_prop_by_name(m->prop);
    if (!p) return NULL;
    size_t n = res->data.function.arg_count;
    if (n == 0) return builtin_arg_error(head, 0, 1, SIZE_MAX);
    size_t used = 0;
    AcCurve* c = ac_curve_from_args(head, res->data.function.args, n, &used);
    if (!c) return NULL;
    AcProp q = *p;
    q.fn = m->fn;
    size_t nrest = n - used;
    /* a Method option on a method head is redundant: dropped */
    if (nrest > 0 && is_method_rule(res->data.function.args[n - 1])) nrest--;
    Expr* out = call_prop(&q, c, head, res->data.function.args + used, nrest, used);
    ac_curve_release(c);
    return out;
}

static Expr* builtin_ac_head(Expr* res) {
    const char* head = res->data.function.head->data.symbol.name;
    const AcProp* p = find_prop_by_head(head);
    if (!p) return NULL;
    size_t n = res->data.function.arg_count;
    if (n == 0) return builtin_arg_error(head, 0, 1, SIZE_MAX);
    /* IntegralBasis[f, {x, y}, Extension -> a]: a curve over Q(a), outside the
     * (rational) curve objects (ac_intbasis_nf.c) */
    if (head == SYM_IntegralBasis && n == 3) {
        const Expr* o = res->data.function.args[2];
        if ((ac_is_head(o, SYM_Rule) || ac_is_head(o, SYM_RuleDelayed)) && o->data.function.arg_count == 2 &&
            o->data.function.args[0]->type == EXPR_SYMBOL &&
            o->data.function.args[0]->data.symbol.name == SYM_Extension)
            return ac_intbasis_extension(res, head);
    }
    size_t used = 0;
    AcCurve* c = ac_curve_from_args(head, res->data.function.args, n, &used);
    if (!c) return NULL;
    const char* saved = g_call_head;
    g_call_head = head;
    Expr* out = call_prop_method(p, c, head, res->data.function.args + used, n - used, used);
    g_call_head = saved;
    ac_curve_release(c);
    return out;
}

Expr* ac_apply(const Expr* curve, Expr* const* args, size_t nargs) {
    if (!ac_is_curve_expr(curve) || nargs < 1 || args[0]->type != EXPR_STRING) return NULL;
    const char* name = args[0]->data.string;
    if (strcmp(name, "Properties") == 0 && nargs == 1) return props_list();
    const AcProp* p = find_prop_by_name(name);
    if (!p) {
        ac_msg(SYM_AlgebraicCurve, "nomthd", "There is no property %s for AlgebraicCurve objects.", name);
        return NULL;
    }
    Expr* const one[1] = { (Expr*)curve };
    size_t used = 0;
    AcCurve* c = ac_curve_from_args(SYM_AlgebraicCurve, one, 1, &used);
    if (!c) return NULL;
    const char* saved = g_call_head;
    g_call_head = SYM_AlgebraicCurve;
    Expr* out = call_prop_method(p, c, SYM_AlgebraicCurve, args + 1, nargs - 1, 1);
    g_call_head = saved;
    ac_curve_release(c);
    return out;
}

const char* ac_call_head(const char* fallback) {
    return g_call_head ? g_call_head : fallback;
}

Expr* ac_apply_property(AcCurve* c, const char* name) {
    const AcProp* p = find_prop_by_name(name);
    return (p && p->fn) ? p->fn(c, NULL, 0) : NULL;
}

/* ------------------------------------------------------------------ */
/*  W0 properties                                                      */
/* ------------------------------------------------------------------ */

static Expr* prop_polynomial(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return expr_copy(c->key->data.function.args[0]);
}

static Expr* prop_variables(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return expr_copy(c->key->data.function.args[1]);
}

static Expr* prop_degree(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return expr_new_integer((int64_t)c->degree);
}

static Expr* prop_projective_q(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return expr_new_symbol(c->z ? SYM_True : SYM_False);
}

static Expr* prop_affine_polynomial(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return ac_bpoly_to_expr(c->f, c->x, c->y);
}

static Expr* prop_affine_curve(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    Expr* vars[2] = { expr_copy((Expr*)c->x), expr_copy((Expr*)c->y) };
    return ac_fn(SYM_AlgebraicCurve, 2, ac_bpoly_to_expr(c->f, c->x, c->y), ac_list(vars, 2));
}

/* HomogenizeCurve[c, z]: the projective closure in x, y, z. */
static Expr* prop_homogenize(AcCurve* c, Expr* const* r, size_t n) {
    if (n != 1 || r[0]->type != EXPR_SYMBOL) {
        if (n == 1) {
            char* s = ac_str(r[0]);
            ac_msg(SYM_HomogenizeCurve, "sym", "%s is not a symbol.", s);
            free(s);
        }
        return NULL;
    }
    const char* zn = r[0]->data.symbol.name;
    if (zn == c->x->data.symbol.name || zn == c->y->data.symbol.name) {
        ac_msg(SYM_HomogenizeCurve, "var", "The homogenising variable %s must differ from the curve variables.", zn);
        return NULL;
    }
    const fmpz_mpoly_ctx_struct* ctx3 = ac_mctx3();
    fmpz_mpoly_t F;
    fmpz_mpoly_init(F, ctx3);
    ac_bpoly_homogenize(F, c->f);
    Expr* poly = ac_mpoly3_to_expr(F, c->x, c->y, r[0]);
    fmpz_mpoly_clear(F, ctx3);
    Expr* vars[3] = { expr_copy((Expr*)c->x), expr_copy((Expr*)c->y), expr_copy(r[0]) };
    return ac_eval(ac_fn(SYM_AlgebraicCurve, 2, poly, ac_list(vars, 3)));
}

static Expr* prop_abs_irred(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    Expr* v = ac_slot_get(c, AC_SLOT_ABS_IRRED);
    if (v) return v;
    Expr* poly = ac_bpoly_to_expr(c->f, c->x, c->y);
    Expr* q = ac_eval(ac_fn(SYM_IrreduciblePolynomialQ, 2, poly,
                            ac_rule(expr_new_symbol(SYM_Extension), expr_new_symbol(SYM_All))));
    if (!q || q->type != EXPR_SYMBOL ||
        (q->data.symbol.name != SYM_True && q->data.symbol.name != SYM_False)) {
        if (q) expr_free(q);
        return NULL;
    }
    return ac_slot_set(c, AC_SLOT_ABS_IRRED, q);
}

#endif /* USE_FLINT */

void ac_object_register(void) {
    symtab_add_builtin("AlgebraicCurve", builtin_algebraic_curve);
    symtab_get_def("AlgebraicCurve")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AlgebraicCurve",
        "AlgebraicCurve[f, {x, y}] represents the affine plane algebraic curve f(x, y) = 0; "
        "AlgebraicCurve[F, {x, y, z}] represents the projective plane curve F(x, y, z) = 0, F homogeneous. "
        "f (or F) must be a polynomial with rational coefficients in exactly the listed symbols (::poly; "
        "::hom for an inhomogeneous F), of positive degree in y, the second variable, since invariants are "
        "computed through the projection (x, y) -> x (::ydeg), and irreducible over the rationals (::irred, "
        "which names the factorisation); an invalid specification stays unevaluated after its message. "
        "A valid curve evaluates to a canonical normal form: denominators and integer content cleared, and "
        "the coefficient of the highest power of y (within it, of x) positive. Irreducibility over the "
        "algebraic closure is not required here; it is the property \"AbsolutelyIrreducibleQ\", and the "
        "invariants that need it check it. Properties are read with c[\"name\", args...]: "
        "\"Polynomial\", \"Variables\", \"Degree\" (total degree of the projective closure), "
        "\"ProjectiveQ\", \"AffinePolynomial\" (F(x, y, 1) for a projective curve), \"AffineCurve\", "
        "\"AbsolutelyIrreducibleQ\", \"Homogenize\" (with a variable z), \"Singularities\", \"Genus\", "
        "\"GenusCertificate\" (both genus methods), \"NewtonPolygon\" (with {x, x0}), \"PuiseuxSeries\" "
        "(with {x, x0, n}); c[\"Properties\"] lists them all. A property that has its own head (Genus -> "
        "AlgebraicCurveGenus, ...) accepts the same arguments and options, including Method -> name. Unknown "
        "properties give ::nomthd, wrong argument counts ::pargs. Computed invariants are cached per curve.");
    symtab_add_builtin("AlgebraicCurveQ", builtin_algebraic_curve_q);
    symtab_get_def("AlgebraicCurveQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AlgebraicCurveQ",
        "AlgebraicCurveQ[c] gives True if c is a valid AlgebraicCurve object in canonical form -- "
        "AlgebraicCurve[f, {x, y}] or AlgebraicCurve[F, {x, y, z}] with f a rational polynomial in exactly "
        "those symbols, of positive degree in y and irreducible over the rationals (F homogeneous) -- and "
        "False for anything else. It never issues a message: the validation it runs is silent.");
#ifdef USE_FLINT
    ac_register_property("Polynomial", NULL, prop_polynomial, 0, 0, NULL);
    ac_register_property("Variables", NULL, prop_variables, 0, 0, NULL);
    ac_register_property("Degree", NULL, prop_degree, 0, 0, NULL);
    ac_register_property("ProjectiveQ", NULL, prop_projective_q, 0, 0, NULL);
    ac_register_property("AffinePolynomial", NULL, prop_affine_polynomial, 0, 0, NULL);
    ac_register_property("AffineCurve", NULL, prop_affine_curve, 0, 0, NULL);
    ac_register_property("AbsolutelyIrreducibleQ", NULL, prop_abs_irred, 0, 0, NULL);
#endif
    ac_register_property("Homogenize", SYM_HomogenizeCurve,
#ifdef USE_FLINT
                         prop_homogenize,
#else
                         NULL,
#endif
                         1, 1,
        "HomogenizeCurve[c, z] gives the projective closure of the affine curve c, the AlgebraicCurve "
        "[F, {x, y, z}] with F(x, y, z) = z^d f(x/z, y/z), d the total degree of f. HomogenizeCurve[f, {x, y}, z] "
        "does the same for a polynomial f (validated as AlgebraicCurve[f, {x, y}] is). z must be a symbol "
        "different from x and y (::sym, ::var). The inverse is c[\"AffineCurve\"], the chart z = 1. "
        "The same as c[\"Homogenize\", z].");
}
