/* Mathilda — CompiledFunction: user-facing Compile[] wrapper.  See
 * compiled_function.h and docs/design/compile.md (milestone M1b). */

#include "compiled_function.h"
#include "compile_underflow.h"   /* E9: underflow -> interpreter */
#include "../core.h"              /* tc_deadline_passed: an interrupted run keeps its list edits */
#include "ndreduce.h"          /* ndred_result_degenerate */
#include "ndarray.h"
#include "compile.h"
#include "handle_ops.h"      /* CompileHandleOps: borrow/open/name per handle kind */

#include <stdlib.h>
#include <string.h>
#include <complex.h>

#include "../expr.h"
#include "../arithmetic.h"     /* is_complex, make_complex, is_rational */
#include "../sym_intern.h"     /* intern_symbol */
#include "../sym_names.h"      /* SYM_Real / SYM_Integer / SYM_Complex / ... */
#include "../ndarray.h"        /* ndarray_from_nested_list — packing a List argument */
#include "../numeric.h"        /* numeric_digits_to_bits — WorkingPrecision -> MPFR bits */
#include "../assoc.h"          /* is_association / assoc_prebuild_index — _Association bag */
#include "../linkedlist.h"     /* _LinkedList arguments; the undo frame around a call */
#include "../pack.h"           /* pack_offer / pack_repack_like — the packed boundary */
#include "../checked_int.h"    /* ci_fits_double — decline an inexact int64 cast */
#include "../symtab.h"         /* symtab_add_builtin / _set_docstring / _get_def */
#include "../attr.h"           /* ATTR_HOLDALL / ATTR_PROTECTED */
#include "../match.h"          /* env_new / env_set / replace_bindings */
#include "../eval.h"           /* evaluate / eval_and_free */
#include "../print.h"          /* expr_to_string — Thread::tdlen diagnostic */
#include "../message.h"        /* mth_message — Thread::tdlen through Quiet/Check */
#include "compile_mgd_special.h" /* compile_mgd_special_init */

struct CompiledFunction {
    unsigned         refcount;   /* Expr copies share the payload */
    size_t           nargs;
    const char**     arg_names;  /* interned pointers (interner owns the chars) */
    Expr*            params;     /* List of the parameter symbols: pins arg_names.
                                  * A parameter that only the argspec mentions
                                  * (Module[{x}, Compile[{x}, 2.0]]) has no other
                                  * node, and a reclaimed Module local's name is
                                  * freed with it. */
    CompileType*     arg_types;
    Expr*            body;       /* owned; interpreter fallback + printing */
    CompiledProgram* prog;       /* NULL if body is outside the compilable subset */
    uint32_t         runtime_attrs; /* RuntimeAttributes: ATTR_LISTABLE or none */
    unsigned         compile_flags; /* as given to compiled_function_new */
    long             prec_bits;     /* WorkingPrecision (0: machine) */
    bool             no_fallback;   /* jit.c: decline (NULL) instead of interpreting */
};

/* ------------------------------------------------------------------ *
 *  Numeric boxing / unboxing                                          *
 * ------------------------------------------------------------------ */

/* Concrete real value of a numeric atom (Integer/BigInt/Real/MPFR/Rational),
 * correctly rounded, with NO range check: +-inf past DBL_MAX, a subnormal or 0
 * below DBL_MIN.  Only for validating an arbitrary-precision (CT_BIGREAL)
 * parameter, where 10^400 is a legitimate value; every machine slot goes
 * through cf_to_double. */
static bool cf_real_value_unchecked(const Expr* e, double* out) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;          return true;
        case EXPR_REAL:    *out = e->data.real;                     return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint);        return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2
        && expr_is_integer_like(e->data.function.args[0])
        && expr_is_integer_like(e->data.function.args[1])) {
        mpz_t num, den; expr_to_mpz(e->data.function.args[0], num);
        expr_to_mpz(e->data.function.args[1], den);
        bool ok = (mpz_sgn(den) != 0);
        if (ok) *out = numeric_mpz_ratio_to_double(num, den);
        mpz_clears(num, den, NULL);
        return ok;
    }
    return false;
}

/* True when the numeric atom e is exactly zero (0, 0., an MPFR zero). A
 * canonical Rational and a BigInt are never zero. */
static bool cf_atom_is_zero(const Expr* e) {
    switch (e->type) {
        case EXPR_INTEGER: return e->data.integer == 0;
        case EXPR_REAL:    return e->data.real == 0.0;
#ifdef USE_MPFR
        case EXPR_MPFR:    return mpfr_zero_p(e->data.mpfr) != 0;
#endif
        default:           return false;
    }
}

/* The value of a numeric atom for a MACHINE real slot, or false when it has
 * no machine representation. Under the machine/MPFR boundary policy
 * (docs/design/numeric_tower_review.md) a machine number is finite, and zero
 * or normal: 10^400 or 1.*^400 is not inf., and 1/10^400 is not 0. Reading
 * them that way let the VM compute on the wrong value -- Compile[{{x, _Real},
 * {y, _Real}}, x^y][0.5, 10^400] was 0. (C99 pow(0.5, inf) is an exact +0
 * that raises no underflow flag, so the E9 guard could not see it) where the
 * interpreter gives Underflow[]. Declining sends the call to the interpreter,
 * which keeps the exact value. Exposed via compile_internal.h so the VM's
 * global reads and the Association opcodes coerce identically. */
bool cf_to_double(const Expr* e, double* out) {
    double d;
    if (!cf_real_value_unchecked(e, &d)) return false;
    if (!isfinite(d)) return false;
    if (d == 0.0 ? !cf_atom_is_zero(e) : fabs(d) < DBL_MIN) return false;
    *out = d;
    return true;
}

bool cf_to_ll(const Expr* e, long long* out) {
    if (e->type == EXPR_INTEGER) { *out = (long long)e->data.integer; return true; }
    if (e->type == EXPR_BIGINT) {
        int64_t v;
        if (!expr_mpz_get_int64(e->data.bigint, &v)) return false;
        *out = (long long)v; return true;
    }
    return false;
}

bool cf_to_complex(const Expr* e, double* re, double* im) {
    Expr *r, *i;
    if (is_complex((Expr*)e, &r, &i)) {
        double a, b;
        if (!cf_to_double(r, &a) || !cf_to_double(i, &b)) return false;
        *re = a; *im = b; return true;
    }
    if (cf_to_double(e, re)) { *im = 0.0; return true; }
    return false;
}

/* ------------------------------------------------------------------ *
 *  What arrived in an array slot                                       *
 * ------------------------------------------------------------------ *
 * Two separate questions used to share one bool, and automatic packed arrays
 * split them apart:
 *
 *   OWNERSHIP  -- is the boxed CompileValue's array a temporary we must free, or
 *                 a node the caller still owns?
 *   PRESENTATION -- what must an array RESULT present as? The compiled path has
 *                 to answer with the same head the interpreter would for the
 *                 same input, and there are now three possible inputs, not two:
 *                 a plain List, a packed List, and a visible NDArray[...].
 *
 * Conflating them was harmless while a borrowed EXPR_NDARRAY could only be the
 * visible head. Now a packed List is also an EXPR_NDARRAY, so "borrowed" no
 * longer implies "visible", and a dtype cast makes a temporary out of an argument
 * whose presentation must still be honoured. */
typedef enum {
    CF_ARG_SCALAR  = 0,   /* not an array slot at all */
    CF_ARG_LIST,          /* a plain List, packed into a temporary */
    CF_ARG_PACKED,        /* a packed List (Head List, NDArrayQ True) */
    CF_ARG_NDARRAY        /* the visible NDArray[...] head */
} CfArgKind;

/* Join over the argument slots, most visible wins -- the same precedence
 * nd_present_src2 uses inside the interpreter's own array ops, so a mixed call
 * agrees with `NDArray[...] + packedList`. */
static CfArgKind cf_kind_join(CfArgKind a, CfArgKind b) {
    return (a > b) ? a : b;
}

/* Cast a borrowed array argument to the element type the program declared.
 *
 * Reached when a packed list's inferred dtype differs from the slot's: Range[n]
 * infers int64 and can land in a {u, _Real, 1} parameter, a combination that
 * simply could not arise while only the compiler made int64 buffers. Without
 * this the VM's own guard declines the whole call and the interpreter re-runs it
 * -- correct, but ~75x the cost of one O(n) numeric pass.
 *
 * Returns NULL to decline, and declines rather than rounds: an int64 magnitude
 * past 2^53 has no exact double, and narrowing a float to int64 is a value
 * change, not a representation change. Both cases leave the interpreter to give
 * the right answer. */
/* Buffer dtype for a compiled array parameter's element type — the boundary twin
 * of compile.c's ct_elem_ndt.  A program owns only these four; float32 never
 * appears (see nd_own_copy). */
static NDType cf_arg_ndt(CompileType t) {
    return CT_ELEM(t) == CT_COMPLEX ? NDT_COMPLEX64
         : CT_ELEM(t) == CT_INT     ? NDT_INT64
         : CT_ELEM(t) == CT_BOOL    ? NDT_BOOL
                                    : NDT_FLOAT64;
}

static Expr* cf_cast_array(const Expr* e, CompileType t) {
    NDType want = cf_arg_ndt(t);
    NDType have = e->data.ndarray.dtype;
    if (have == want) return NULL;                  /* caller borrows as-is */
    if (want == NDT_INT64) return NULL;             /* would narrow: decline */
    if (want == NDT_BOOL) return NULL;              /* a number is not a truth value: decline */

    size_t n = ndarray_size(e);
    if (have == NDT_INT64) {
        const int64_t* p = (const int64_t*)e->data.ndarray.data;
        for (size_t k = 0; k < n; k++)
            if (!ci_fits_double(p[k])) return NULL; /* no exact double: decline */
    }
    void* buf = malloc(ndt_elem_size(want) * (n ? n : 1));
    if (!buf) return NULL;
    if (have == NDT_INT64) {
        const int64_t* p = (const int64_t*)e->data.ndarray.data;
        for (size_t k = 0; k < n; k++) ndt_set(buf, k, want, (double)p[k], 0.0);
    } else {
        for (size_t k = 0; k < n; k++) {
            double re, im;
            ndt_get(e->data.ndarray.data, k, have, &re, &im);
            /* A complex source into a real program is the array form of the
             * scalar contract: the program promised real, so it declines rather
             * than truncate. */
            if (im != 0.0 && want != NDT_COMPLEX64) { free(buf); return NULL; }
            ndt_set(buf, k, want, re, im);
        }
    }
    Expr* nw = expr_new_ndarray_like(e, e->data.ndarray.rank,
                                     e->data.ndarray.dims, buf, want);
    if (!nw) free(buf);
    return nw;
}

/* Box an argument Expr into a CompileValue of the declared type.  Returns false
 * if the argument is not a concrete number of that type (→ interpreter
 * fallback). */
static bool cf_box(const Expr* e, CompileType t, CompileValue* out,
                   bool* owned, CfArgKind* kind) {
    out->type = t;
    switch (t) {
        case CT_BOOL:
            if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True)  { out->v.b = 1; return true; }
            if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_False) { out->v.b = 0; return true; }
            return false;
        case CT_INT:     return cf_to_ll(e, &out->v.i);
        case CT_REAL:
            if (cf_to_double(e, &out->v.r)) return true;
            /* A numeric constant (Pi, Sqrt[2], E^2) is a machine real once N
             * has been applied to it, as the reference converts it on the way
             * in (audit Compile#3).  A free symbol stays for the interpreter. */
            if (e->type == EXPR_FUNCTION || e->type == EXPR_SYMBOL) {
                if (!expr_is_numeric_quantity(e)) return false;
                Expr* ne = expr_copy((Expr*)e);
                Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N), &ne, 1));
                bool ok = nv && cf_to_double(nv, &out->v.r);
                if (nv) expr_free(nv);
                return ok;
            }
            return false;
        case CT_COMPLEX: {
            double re, im;
            if (cf_to_complex(e, &re, &im)) { out->v.z = re + im * I; return true; }
            if (e->type != EXPR_FUNCTION && e->type != EXPR_SYMBOL) return false;
            if (!expr_is_numeric_quantity(e)) return false;
            Expr* ne = expr_copy((Expr*)e);
            Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N), &ne, 1));
            bool ok = nv && cf_to_complex(nv, &re, &im);
            if (nv) expr_free(nv);
            if (ok) out->v.z = re + im * I;
            return ok;
        }
        default: break;
    }
    if (CT_IS_MANAGED(t)) {
        /* An arbitrary-precision argument is BORROWED as its numeric Expr: the
         * program never frees it, and load_arg sets the (already-bound) container
         * from it at the program's working precision.  Validate the value is a
         * numeric atom of the right kind so a symbolic arg falls back instead. */
        double a, b;
        bool ok = (t == CT_BIGINT)  ? (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT)
                : (t == CT_BIGREAL) ? cf_real_value_unchecked(e, &a)
                :                     cf_to_complex(e, &a, &b);
        if (!ok) return false;
        out->v.a = (Expr*)e;
        return true;
    }
    {
        /* LinkedList / PVector / Association arguments are BORROWED as the
         * caller's own node (the program never frees one); the row validates the
         * Expr kind.  An array has no borrow_arg: it packs a nested List below. */
        const CompileHandleOps* ho = ct_handle_ops(t);
        if (ho && ho->borrow_arg) {
            if (!ho->borrow_arg(e, t)) return false;
            out->v.a = (Expr*)e;
            return true;
        }
    }
    if (CT_IS_ARRAY(t)) {
        /* An NDArray argument is BORROWED — the program never frees it, and the
         * caller still owns the node it passed in.  A plain nested List is
         * packed here instead, and that temporary IS ours to free after the
         * call; `owned` tells the caller which is which. */
        if (e->type == EXPR_NDARRAY) {
            if (e->data.ndarray.rank != CT_RANK(t)) return false;
            if (kind) *kind = is_packed_list(e) ? CF_ARG_PACKED : CF_ARG_NDARRAY;
            Expr* cast = cf_cast_array(e, t);
            if (cast) {                 /* dtype mismatch: one O(n) pass, ours */
                out->v.a = cast;
                if (owned) *owned = true;
                return true;
            }
            /* No cast wanted, or one that would not be exact. Borrow when the
             * dtypes already agree; otherwise decline so the interpreter runs. */
            NDType want = cf_arg_ndt(t);
            if (e->data.ndarray.dtype != want) return false;
            out->v.a = (Expr*)e;
            return true;
        }
        if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
            && e->data.function.head->data.symbol.name == SYM_List) {
            /* The buffer dtype follows the DECLARED element type, so a
             * `{v, _Integer, r}` parameter packs into an int64 buffer and a
             * `{v, _Boolean, r}` into a bool one.  Packing a List of Integers as
             * float64 and letting the program call it integral would lose
             * everything above 2^53 before a single instruction ran. */
            NDType want = cf_arg_ndt(t);
            Expr* nd = ndarray_from_nested_list(e, want);
            if (!nd) return false;                       /* ragged or symbolic */
            if (nd->data.ndarray.rank != CT_RANK(t)) { expr_free(nd); return false; }
            out->v.a = nd;
            if (owned) *owned = true;
            if (kind) *kind = CF_ARG_LIST;
            return true;
        }
        return false;
    }
    return false;
}

static Expr* cf_unbox(const CompileValue* v) {
    switch (v->type) {
        case CT_BOOL: return expr_new_symbol(v->v.b ? "True" : "False");
        case CT_INT:  return expr_new_integer((int64_t)v->v.i);
        case CT_REAL: return expr_new_real(v->v.r);
        case CT_COMPLEX: {
            double re = creal(v->v.z), im = cimag(v->v.z);
            if (im == 0.0) return expr_new_real(re);
            return make_complex(expr_new_real(re), expr_new_real(im));
        }
        default: break;
    }
    /* An arbitrary-precision result is a NEW Expr (EXPR_MPFR / bignum Integer /
     * Complex[MPFR,MPFR]) that compiled_eval built and the caller owns. */
    if (CT_IS_MANAGED(v->type)) return v->v.a;
    /* Every handle result is a node the caller now owns, returned as-is: a NEW
     * EXPR_NDARRAY (no copy, no conversion to a nested List), a canonical
     * Association (no packed form, so the CT_IS_ARRAY presentation logic in
     * cf_apply is deliberately skipped), or one reference to a list / PVector. */
    if (CT_IS_HANDLE(v->type)) return v->v.a;
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Argument-spec parsing                                              *
 * ------------------------------------------------------------------ */

static bool typesym_to_ct(const char* nm, CompileType* out) {
    if (nm == SYM_Real)    { *out = CT_REAL;    return true; }
    if (nm == SYM_Integer) { *out = CT_INT;     return true; }
    if (nm == SYM_Complex) { *out = CT_COMPLEX; return true; }
    /* `Boolean` names the scalar bool the compiler already computes (comparisons,
     * And/Or/Not); accepting it here is what finally lets a caller DECLARE one, as
     * a scalar `_Boolean` arg or a `{v, _Boolean, r}` bool array. */
    if (nm == SYM_Boolean) { *out = CT_BOOL;    return true; }
    return false;
}

/* `_Real` (Blank[Real]) / bare `Real` / Integer / Complex. */
static bool parse_typespec(const Expr* ts, CompileType* out) {
    if (ts->type == EXPR_SYMBOL) return typesym_to_ct(ts->data.symbol.name, out);
    if (ts->type == EXPR_FUNCTION && ts->data.function.head->type == EXPR_SYMBOL
        && ts->data.function.head->data.symbol.name == SYM_Blank
        && ts->data.function.arg_count == 1
        && ts->data.function.args[0]->type == EXPR_SYMBOL)
        return typesym_to_ct(ts->data.function.args[0]->data.symbol.name, out);
    /* True | False (either order) is the reference spelling of the Boolean
     * type, the same as _Boolean. */
    if (ts->type == EXPR_FUNCTION && ts->data.function.head->type == EXPR_SYMBOL
        && ts->data.function.head->data.symbol.name == SYM_Alternatives
        && ts->data.function.arg_count == 2
        && ts->data.function.args[0]->type == EXPR_SYMBOL
        && ts->data.function.args[1]->type == EXPR_SYMBOL) {
        const char* a = ts->data.function.args[0]->data.symbol.name;
        const char* b = ts->data.function.args[1]->data.symbol.name;
        if ((a == SYM_True && b == SYM_False) || (a == SYM_False && b == SYM_True))
            { *out = CT_BOOL; return true; }
    }
    return false;
}

/* `_LinkedList` or the bare `LinkedList` symbol. */
static bool is_llist_typespec(const Expr* ts) {
    if (ts->type == EXPR_SYMBOL) return ts->data.symbol.name == SYM_LinkedList;
    return ts->type == EXPR_FUNCTION && ts->data.function.head->type == EXPR_SYMBOL
        && ts->data.function.head->data.symbol.name == SYM_Blank
        && ts->data.function.arg_count == 1
        && ts->data.function.args[0]->type == EXPR_SYMBOL
        && ts->data.function.args[0]->data.symbol.name == SYM_LinkedList;
}

/* `_PVector` or the bare `PVector` symbol. */
static bool is_pvec_typespec(const Expr* ts) {
    if (ts->type == EXPR_SYMBOL) return ts->data.symbol.name == SYM_PVector;
    return ts->type == EXPR_FUNCTION && ts->data.function.head->type == EXPR_SYMBOL
        && ts->data.function.head->data.symbol.name == SYM_Blank
        && ts->data.function.arg_count == 1
        && ts->data.function.args[0]->type == EXPR_SYMBOL
        && ts->data.function.args[0]->data.symbol.name == SYM_PVector;
}

/* `_Association` (Blank[Association]) or the bare `Association` symbol — the type
 * head of a read-only Association parameter bag (B1). */
static bool is_assoc_typespec(const Expr* ts) {
    if (ts->type == EXPR_SYMBOL) return ts->data.symbol.name == SYM_Association;
    return ts->type == EXPR_FUNCTION && ts->data.function.head->type == EXPR_SYMBOL
        && ts->data.function.head->data.symbol.name == SYM_Blank
        && ts->data.function.arg_count == 1
        && ts->data.function.args[0]->type == EXPR_SYMBOL
        && ts->data.function.args[0]->data.symbol.name == SYM_Association;
}

/* ------------------------------------------------------------------ *
 *  Lifecycle                                                          *
 * ------------------------------------------------------------------ */

/* Parse `{x, {y, _Real}, {v, _Real, 2}, ...}` into interned names + types.
 * Shared by Compile[] and CompileDiagnostics[] so the two can never disagree
 * about which signatures are legal.  On success the caller owns both arrays. */
static bool cf_parse_argspec(const Expr* argspec,
                             const char*** names_out, CompileType** types_out,
                             size_t* n_out) {
    if (!argspec) return false;
    if (argspec->type != EXPR_FUNCTION || argspec->data.function.head->type != EXPR_SYMBOL
        || argspec->data.function.head->data.symbol.name != SYM_List)
        return false;

    /* {} is a legal signature: a compiled constant, called as cf[] (audit
     * Compile#2, CompileDiagnostics#4). */
    size_t n = argspec->data.function.arg_count;
    const char** names = malloc((n ? n : 1) * sizeof(*names));
    CompileType* types = malloc((n ? n : 1) * sizeof(*types));
    if (!names || !types) { free(names); free(types); return false; }

    for (size_t i = 0; i < n; i++) {
        const Expr* el = argspec->data.function.args[i];
        const char* nm = NULL; CompileType ty = CT_REAL;
        if (el->type == EXPR_SYMBOL) {
            nm = el->data.symbol.name;
        } else if (el->type == EXPR_FUNCTION && el->data.function.head->type == EXPR_SYMBOL
                   && el->data.function.head->data.symbol.name == SYM_List
                   && (el->data.function.arg_count == 2 || el->data.function.arg_count == 3)
                   && el->data.function.args[0]->type == EXPR_SYMBOL
                   && is_assoc_typespec(el->data.function.args[1])) {
            /* `{p, _Association}` or `{p, _Association, _Real|_Integer|_Complex}`
             * — a read-only Association parameter bag (B1).  The value element
             * type (how a looked-up value is boxed into a machine scalar)
             * defaults to Real; the optional third element overrides it. */
            CompileType valty = CT_REAL;
            if (el->data.function.arg_count == 3) {
                if (!parse_typespec(el->data.function.args[2], &valty)
                    || (valty != CT_REAL && valty != CT_INT && valty != CT_COMPLEX)) {
                    free(names); free(types); return false;
                }
            }
            ty = CT_ASSOC_TYPE(valty);
            nm = el->data.function.args[0]->data.symbol.name;
        } else if (el->type == EXPR_FUNCTION && el->data.function.head->type == EXPR_SYMBOL
                   && el->data.function.head->data.symbol.name == SYM_List
                   && (el->data.function.arg_count == 2 || el->data.function.arg_count == 3)
                   && el->data.function.args[0]->type == EXPR_SYMBOL
                   && is_llist_typespec(el->data.function.args[1])) {
            /* `{b, _LinkedList}` or `{b, _LinkedList, _Integer|_Real|_Complex}`:
             * the caller's list, mutated in place. Without the element type the
             * marker CT_LLIST_TYPE(CT_BOOL) asks cf_compile to find one. */
            CompileType elty = CT_BOOL;
            if (el->data.function.arg_count == 3) {
                if (!parse_typespec(el->data.function.args[2], &elty)
                    || (elty != CT_REAL && elty != CT_INT && elty != CT_COMPLEX)) {
                    free(names); free(types); return false;
                }
            }
            ty = CT_LLIST_TYPE(elty);
            nm = el->data.function.args[0]->data.symbol.name;
        } else if (el->type == EXPR_FUNCTION && el->data.function.head->type == EXPR_SYMBOL
                   && el->data.function.head->data.symbol.name == SYM_List
                   && (el->data.function.arg_count == 2 || el->data.function.arg_count == 3)
                   && el->data.function.args[0]->type == EXPR_SYMBOL
                   && is_pvec_typespec(el->data.function.args[1])) {
            /* `{v, _PVector}` or `{v, _PVector, _Integer|_Real}`: a persistent
             * vector VALUE.  Without the element type the marker
             * CT_PVEC_TYPE(CT_BOOL) asks cf_compile to find one. */
            CompileType elty = CT_BOOL;
            if (el->data.function.arg_count == 3) {
                if (!parse_typespec(el->data.function.args[2], &elty)
                    || (elty != CT_REAL && elty != CT_INT)) {
                    free(names); free(types); return false;
                }
            }
            ty = CT_PVEC_TYPE(elty);
            nm = el->data.function.args[0]->data.symbol.name;
        } else if (el->type == EXPR_FUNCTION && el->data.function.head->type == EXPR_SYMBOL
                   && el->data.function.head->data.symbol.name == SYM_List
                   && (el->data.function.arg_count == 2 || el->data.function.arg_count == 3)
                   && el->data.function.args[0]->type == EXPR_SYMBOL
                   && parse_typespec(el->data.function.args[1], &ty)) {
            /* `{v, _Real, r}` — a rank-r machine array, the same third-element
             * rank spelling Compile[] uses in the Wolfram Language.  All four
             * element types are packable: Real and Complex into float64 and
             * complex64 buffers, Integer into an int64 one (NDT_INT64), Boolean
             * into a one-byte NDT_BOOL one. */
            if (el->data.function.arg_count == 3) {
                const Expr* rk = el->data.function.args[2];
                if (rk->type != EXPR_INTEGER) { free(names); free(types); return false; }
                long long r = (long long)rk->data.integer;
                if (r == 0) {
                    /* rank 0 is just the scalar */
                } else if (r < 1 || r > CT_MAX_RANK
                           || (ty != CT_REAL && ty != CT_COMPLEX && ty != CT_INT
                               && ty != CT_BOOL)) {
                    free(names); free(types); return false;
                } else {
                    ty = CT_ARRAY(ty, (int)r);
                }
            }
            nm = el->data.function.args[0]->data.symbol.name;
        } else { free(names); free(types); return false; }

        const char* in = intern_symbol(nm);
        for (size_t j = 0; j < i; j++)
            if (names[j] == in) { free(names); free(types); return false; }  /* duplicate param */
        names[i] = in;
        types[i] = ty;
    }

    *names_out = names; *types_out = types; *n_out = n;
    return true;
}

/* Rewrite declared argument types for an arbitrary-precision compile.  With a
 * numeric WorkingPrecision, real/integer become MPFR reals and complex becomes
 * MPFR complex (integers lift to reals — a WorkingPrecision body is a float
 * body).  With "BigIntegers" alone, integers become GMP bignums. */
static void cf_apply_precision_types(CompileType* types, size_t n,
                                     long prec_bits, bool bigint) {
    for (size_t i = 0; i < n; i++) {
        if (prec_bits > 0) {
            if (types[i] == CT_REAL || types[i] == CT_INT) types[i] = CT_BIGREAL;
            else if (types[i] == CT_COMPLEX)               types[i] = CT_BIGCOMPLEX;
        } else if (bigint && types[i] == CT_INT) {
            types[i] = CT_BIGINT;
        }
    }
}

/* Compile with the declared types, choosing an element type for every
 * `{b, _LinkedList}` argument declared without one: each tries Real, then
 * Integer, then Complex, and the first combination whose body compiles is kept
 * in `types` (a body that pushes Integers fails under Real, so the order only
 * matters for a body that just reads the list, where Real is the common case).
 * At most three such arguments are searched; past that, and when nothing
 * compiles, they are left Real and the function runs through the interpreter. */
static bool cf_open_arg(CompileType t) {
    const CompileHandleOps* ho = ct_handle_ops(t);
    return ho && ho->open_choices && ct_handle_elem(t) == CT_BOOL;
}
/* The q-th candidate element type of an open argument (a PVector has no
 * Complex storage, so it has two). */
static CompileType cf_open_pick(CompileType t, int q) {
    static const CompileType order[3] = { CT_REAL, CT_INT, CT_COMPLEX };
    return (CompileType)((int)ct_handle_ops(t)->lo + (int)order[q]);
}
static int cf_open_choices(CompileType t) { return ct_handle_ops(t)->open_choices; }

static CompiledProgram* cf_compile(const Expr* body, const char** names, CompileType* types,
                                   size_t n, unsigned flags, long prec_bits) {
    size_t open[3];
    size_t nopen = 0;
    for (size_t i = 0; i < n; i++)
        if (cf_open_arg(types[i])) {
            if (nopen == 3) {
                for (size_t j = 0; j < n; j++)
                    if (cf_open_arg(types[j])) types[j] = cf_open_pick(types[j], 0);
                return NULL;
            }
            open[nopen++] = i;
        }
    if (nopen == 0) return compile_expr_prec(body, names, types, n, flags, prec_bits);
    CompileType marker[3];
    int combos = 1;
    for (size_t k = 0; k < nopen; k++) { marker[k] = types[open[k]]; combos *= cf_open_choices(marker[k]); }
    for (int m = 0; m < combos; m++) {
        int q = m;
        for (size_t k = 0; k < nopen; k++) {
            int ch = cf_open_choices(marker[k]);
            types[open[k]] = cf_open_pick(marker[k], q % ch);
            q /= ch;
        }
        CompiledProgram* p = compile_expr_prec(body, names, types, n, flags, prec_bits);
        if (p) return p;
    }
    for (size_t k = 0; k < nopen; k++) types[open[k]] = cf_open_pick(marker[k], 0);
    return compile_expr_prec(body, names, types, n, flags, prec_bits);   /* for the bail reason */
}

/* An option Compile accepts and has no further use for. */
static bool cf_is_accepted_target_opt(const Expr* o) {
    if (o->type != EXPR_FUNCTION || o->data.function.arg_count != 2 ||
        o->data.function.head->type != EXPR_SYMBOL ||
        (o->data.function.head->data.symbol.name != SYM_Rule &&
         o->data.function.head->data.symbol.name != SYM_RuleDelayed))
        return false;
    const Expr* k = o->data.function.args[0];
    if (k->type != EXPR_SYMBOL) return false;
    return strcmp(k->data.symbol.name, "CompilationTarget") == 0 ||
           strcmp(k->data.symbol.name, "Parallelization") == 0 ||
           strcmp(k->data.symbol.name, "CompilationOptions") == 0;
}

/* {{v, type}, {w, type, rank}, ...}: Compile's third argument, the types of
 * the body's local variables. */
static bool cf_is_local_typespec(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_List)
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* el = e->data.function.args[i];
        if (el->type != EXPR_FUNCTION || el->data.function.head->type != EXPR_SYMBOL ||
            el->data.function.head->data.symbol.name != SYM_List ||
            el->data.function.arg_count < 2 || el->data.function.arg_count > 3)
            return false;
    }
    return true;
}

CompiledFunction* compiled_function_new(const Expr* argspec, const Expr* body,
                                        uint32_t runtime_attrs, unsigned compile_flags,
                                        long prec_bits) {
    if (!body) return NULL;
    const char** names; CompileType* types; size_t n;
    if (!cf_parse_argspec(argspec, &names, &types, &n)) return NULL;
    cf_apply_precision_types(types, n, prec_bits, (compile_flags & COMPILE_BIGINT) != 0);

    CompiledFunction* cf = calloc(1, sizeof *cf);
    if (!cf) { free(names); free(types); return NULL; }
    cf->refcount  = 1;
    cf->nargs     = n;
    cf->arg_names = names;
    cf->arg_types = types;
    {
        Expr* stack[8];
        Expr** ps = (n <= 8) ? stack : malloc(n * sizeof(Expr*));
        if (!ps) { free(names); free(types); free(cf); return NULL; }
        for (size_t i = 0; i < n; i++) ps[i] = expr_new_symbol(names[i]);
        cf->params = expr_new_function(expr_new_symbol(SYM_List), ps, n);
        if (ps != stack) free(ps);
    }
    cf->body      = expr_copy((Expr*)body);
    /* NULL ⇒ fallback only.  COMPILE_FOLD_GLOBALS is deliberately NOT passed: a
     * Compile[] object outlives the scope that defined it, so folding a global's
     * current value into it would go stale (see compile.h). */
    cf->prog      = cf_compile(cf->body, names, types, n, compile_flags, prec_bits);
    cf->runtime_attrs = runtime_attrs;
    cf->compile_flags = compile_flags;
    cf->prec_bits     = prec_bits;
    return cf;
}

CompiledFunction* compiled_function_new_typed(const char* const* names, const CompileType* types,
                                              size_t n, const Expr* body, unsigned compile_flags) {
    if (!body || n == 0) return NULL;
    CompiledFunction* cf = calloc(1, sizeof *cf);
    if (!cf) return NULL;
    cf->arg_names = malloc(n * sizeof(*cf->arg_names));
    cf->arg_types = malloc(n * sizeof(*cf->arg_types));
    if (!cf->arg_names || !cf->arg_types) {
        free(cf->arg_names); free(cf->arg_types); free(cf); return NULL;
    }
    Expr* stack[16];
    Expr** ps = (n <= 16) ? stack : malloc(n * sizeof(Expr*));
    if (!ps) { free(cf->arg_names); free(cf->arg_types); free(cf); return NULL; }
    for (size_t i = 0; i < n; i++) {
        cf->arg_names[i] = names[i];
        cf->arg_types[i] = types[i];
        ps[i] = expr_new_symbol(names[i]);
    }
    cf->params = expr_new_function(expr_new_symbol(SYM_List), ps, n);
    if (ps != stack) free(ps);
    cf->refcount = 1;
    cf->nargs = n;
    cf->body = expr_copy((Expr*)body);
    cf->prog = cf_compile(cf->body, cf->arg_names, cf->arg_types, n, compile_flags, 0);
    cf->compile_flags = compile_flags;
    cf->no_fallback = true;
    return cf;
}

/* ---- what an object was built from (compiled_function.h) ------------------ */

enum { CFP_BIGINT = 1, CFP_WRAP_INT = 2, CFP_INLINE = 4, CFP_ALL = 7 };

static Expr* cf_blank(const char* sym) {
    Expr* a = expr_new_symbol(sym);
    return expr_new_function(expr_new_symbol(SYM_Blank), &a, 1);
}

static const char* cf_scalar_type_name(CompileType t) {
    switch ((int)t) {
        case CT_BOOL:                          return SYM_Boolean;
        case CT_INT: case CT_BIGINT:           return SYM_Integer;
        case CT_COMPLEX: case CT_BIGCOMPLEX:   return SYM_Complex;
        default:                               return SYM_Real;
    }
}

/* {name, type (, rank or element type)}: the spec cf_parse_argspec reads back
 * as `t`. An open element type (CT_BOOL in a list or vector handle) is the
 * two-element form. */
static Expr* cf_param_spec(const char* name, CompileType t) {
    Expr* a[3];
    size_t n = 2;
    a[0] = expr_new_symbol(name);
    if (CT_IS_ASSOC(t)) {
        a[1] = cf_blank(SYM_Association);
        a[n++] = cf_blank(cf_scalar_type_name(CT_ASSOC_VALTYPE(t)));
    } else if (CT_IS_LLIST(t) || CT_IS_PVEC(t)) {
        CompileType el = CT_IS_LLIST(t) ? CT_LLIST_ELEM(t) : CT_PVEC_ELEM(t);
        a[1] = cf_blank(CT_IS_LLIST(t) ? SYM_LinkedList : SYM_PVector);
        if (el != CT_BOOL) a[n++] = cf_blank(cf_scalar_type_name(el));
    } else if (CT_IS_ARRAY(t)) {
        a[1] = cf_blank(cf_scalar_type_name(CT_ELEM(t)));
        a[n++] = expr_new_integer(CT_RANK(t));
    } else {
        a[1] = cf_blank(cf_scalar_type_name(t));
    }
    return expr_new_function(expr_new_symbol(SYM_List), a, n);
}

Expr* compiled_function_parts(const CompiledFunction* cf) {
    Expr** ps = malloc((cf->nargs ? cf->nargs : 1) * sizeof(Expr*));
    Expr* a[5];
    int64_t flags = 0;
    if (!ps) return NULL;
    for (size_t i = 0; i < cf->nargs; i++) ps[i] = cf_param_spec(cf->arg_names[i], cf->arg_types[i]);
    if (cf->compile_flags & COMPILE_BIGINT)         flags |= CFP_BIGINT;
    if (cf->compile_flags & COMPILE_WRAP_INT)       flags |= CFP_WRAP_INT;
    if (cf->compile_flags & COMPILE_INLINE_CALLEES) flags |= CFP_INLINE;
    a[0] = expr_new_function(expr_new_symbol(SYM_List), ps, cf->nargs);
    a[1] = expr_copy(cf->body);
    a[2] = expr_new_integer((cf->runtime_attrs & ATTR_LISTABLE) ? 1 : 0);
    a[3] = expr_new_integer(flags);
    a[4] = expr_new_integer(cf->prec_bits);
    free(ps);
    return expr_new_function(expr_new_symbol(SYM_List), a, 5);
}

CompiledFunction* compiled_function_from_parts(const Expr* p) {
    if (p->type != EXPR_FUNCTION || p->data.function.arg_count != 5) return NULL;
    Expr* const* a = p->data.function.args;
    for (int i = 2; i < 5; i++) if (a[i]->type != EXPR_INTEGER) return NULL;
    int64_t attrs = a[2]->data.integer, fl = a[3]->data.integer, prec = a[4]->data.integer;
    if (attrs < 0 || attrs > 1 || fl < 0 || fl > CFP_ALL || prec < 0 || prec > INT32_MAX) return NULL;
    unsigned flags = ((fl & CFP_BIGINT) ? COMPILE_BIGINT : 0u)
                   | ((fl & CFP_WRAP_INT) ? COMPILE_WRAP_INT : 0u)
                   | ((fl & CFP_INLINE) ? COMPILE_INLINE_CALLEES : 0u);
    return compiled_function_new(a[0], a[1], attrs ? ATTR_LISTABLE : ATTR_NONE, flags, (long)prec);
}

CompiledFunction* compiled_function_ref(CompiledFunction* cf) {
    if (cf) cf->refcount++;
    return cf;
}

void compiled_function_free(CompiledFunction* cf) {
    if (!cf) return;
    if (cf->refcount > 1) { cf->refcount--; return; }
    if (cf->prog) compiled_free(cf->prog);
    if (cf->body) expr_free(cf->body);
    if (cf->params) expr_free(cf->params);
    free(cf->arg_names);
    free(cf->arg_types);
    free(cf);
}

/* A CompiledFunction is a value: two built from the same signature, body and
 * options are SameQ (audit CompiledFunction#2), so the identity is a hash of
 * exactly what compiled_function_same compares. */
uint64_t compiled_function_identity(const CompiledFunction* cf) {
    if (!cf) return 0;
    uint64_t h = expr_hash(cf->body) * UINT64_C(1099511628211);
    h ^= expr_hash(cf->params);
    for (size_t i = 0; i < cf->nargs; i++) h = h * UINT64_C(31) + (uint64_t)cf->arg_types[i];
    h = h * UINT64_C(31) + cf->runtime_attrs;
    h = h * UINT64_C(31) + cf->compile_flags;
    h = h * UINT64_C(31) + (uint64_t)cf->prec_bits;
    return h;
}

bool compiled_function_same(const CompiledFunction* a, const CompiledFunction* b) {
    if (a == b) return true;
    if (!a || !b || a->nargs != b->nargs || a->runtime_attrs != b->runtime_attrs ||
        a->compile_flags != b->compile_flags || a->prec_bits != b->prec_bits)
        return false;
    for (size_t i = 0; i < a->nargs; i++)
        if (a->arg_types[i] != b->arg_types[i] || a->arg_names[i] != b->arg_names[i])
            return false;
    return expr_eq(a->body, b->body);
}

/* ------------------------------------------------------------------ *
 *  Application                                                        *
 * ------------------------------------------------------------------ */

/* Argument count that boxes without touching the heap.  Compile[] signatures
 * are small; anything wider falls back to one allocation. */
#define CF_APPLY_STACK_ARGS 8

/* Interpreter fallback: substitute the args for the parameter symbols in the
 * original body and evaluate.  replace_bindings shares the arg nodes by
 * refcount, so eval_and_free just dec-refs them — the caller keeps ownership. */
/* How many CompiledFunction calls the interpreter has answered since startup
 * (see compiled_function_fallback_count in compile.h). */
static uint64_t g_cf_fallbacks = 0;
uint64_t compiled_function_fallback_count(void) { return g_cf_fallbacks; }

static Expr* cf_fallback(const CompiledFunction* cf, Expr* const* args, size_t nargs) {
    if (cf->no_fallback) return NULL;
    g_cf_fallbacks++;
    MatchEnv* env = env_new();
    for (size_t i = 0; i < nargs; i++) env_set(env, cf->arg_names[i], args[i]);
    Expr* sub = replace_bindings(cf->body, env);
    env_free(env);
    return eval_and_free(sub);
}

/* ---------------- RuntimeAttributes -> Listable threading ---------------- */

static bool cf_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
           && e->data.function.head->data.symbol.name == SYM_List;
}

/* Nesting depth of a List: 1 for `{…}`, 2 for `{{…}}`, … following the first
 * element at each level.  Only ever compared against a declared rank, so a
 * ragged argument needs no special case: it threads on the outer level and the
 * per-element call decides for itself what its own element is. */
static size_t cf_list_depth(const Expr* e) {
    size_t d = 0;
    while (cf_is_list(e)) {
        d++;
        if (e->data.function.arg_count == 0) break;
        e = e->data.function.args[0];
    }
    return d;
}

/* Does slot `i` hold an argument that this signature does NOT consume whole?  A
 * scalar parameter has rank 0, so any list threads; a rank-r array parameter
 * threads only over the levels ABOVE its own, so a Listable
 * `Compile[{{v, _Real, 1}}, …]` maps over the rows of a matrix and takes a plain
 * vector as one argument.
 *
 * A packed NDArray is measured by its rank for exactly the same reason it is
 * accepted as an argument at all: the object must answer the same for a List and
 * for the array it packs to. */
static bool cf_slot_threads(const CompiledFunction* cf, const Expr* a, size_t i) {
    size_t rank = CT_IS_ARRAY(cf->arg_types[i]) ? (size_t)CT_RANK(cf->arg_types[i]) : 0;
    if (cf_is_list(a)) return cf_list_depth(a) > rank;
    if (a && a->type == EXPR_NDARRAY) return (size_t)a->data.ndarray.rank > rank;
    return false;
}

/* Outer length of a threading argument. */
static size_t cf_thread_len(const Expr* a) {
    return cf_is_list(a) ? a->data.function.arg_count : (size_t)a->data.ndarray.dims[0];
}

/* Element `j` of a threading argument.  A List element is borrowed; an NDArray
 * row is a fresh sub-array (or scalar leaf) that the caller must free, which is
 * what `*owned` reports.  Returns NULL only if the array cannot be subscripted. */
static Expr* cf_thread_elem(const Expr* a, size_t j, bool* owned) {
    if (cf_is_list(a)) { *owned = false; return a->data.function.args[j]; }
    Expr* idx = expr_new_integer((int64_t)(j + 1));
    bool degrade = false;
    Expr* row = ndarray_part(a, &idx, 1, &degrade);
    expr_free(idx);
    *owned = true;
    return row;
}

/* Report Thread::tdlen against the real call, exactly as the evaluator's
 * generic Listable threading does for a symbol head -- through the message
 * funnel, so Quiet silences it and Check sees it. */
static void cf_report_tdlen(const CompiledFunction* cf, Expr* const* args, size_t nargs) {
    Expr** ca = malloc(nargs * sizeof(*ca));
    if (!ca) return;
    for (size_t i = 0; i < nargs; i++) ca[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(
        expr_new_compiled(compiled_function_ref((CompiledFunction*)cf)), ca, nargs);
    free(ca);
    char* s = expr_to_string(call);
    mth_message("Thread", "tdlen", "Objects of unequal length in %s cannot be combined.",
                s ? s : "the compiled function");
    free(s);
    expr_free(call);
}

/* Thread a Listable object over its list-like arguments.  Returns false when
 * nothing threads (the caller proceeds with the ordinary application); returns
 * true with `*out` set to the threaded result, or to NULL when the threading
 * arguments disagree on length — the same "leave the application unevaluated
 * after a Thread::tdlen message" answer the evaluator gives a Listable symbol. */
static bool cf_thread(const CompiledFunction* cf, Expr* const* args, size_t nargs,
                      Expr** out) {
    bool any = false;
    /* The array argument whose PRESENTATION the result inherits -- most visible
     * wins, so a visible NDArray[...] on any side dominates a packed List, the
     * same precedence nd_present_src2 uses. NULL when nothing array-shaped
     * threads, in which case the result stays a plain List. */
    const Expr* nd_src = NULL;
    size_t len = 0;
    for (size_t i = 0; i < nargs; i++) {
        if (!cf_slot_threads(cf, args[i], i)) continue;
        size_t n = cf_thread_len(args[i]);
        if (args[i]->type == EXPR_NDARRAY &&
            (!nd_src || (is_packed_list(nd_src) && !is_packed_list(args[i]))))
            nd_src = args[i];
        if (!any) { any = true; len = n; }
        else if (n != len) { cf_report_tdlen(cf, args, nargs); *out = NULL; return true; }
    }
    if (!any) return false;

    /* Threading over empty lists yields an empty list, with no per-element work
     * (matching f[{}] -> {} for a Listable f). */
    Expr** items = len ? malloc(len * sizeof(*items)) : NULL;
    Expr** sub   = malloc(nargs * sizeof(*sub));       /* per-element arguments */
    bool*  owned = malloc(nargs * sizeof(*owned));     /* ... and which are ours */
    if ((len && !items) || !sub || !owned) {
        free(items); free(sub); free(owned); *out = NULL; return true;
    }

    for (size_t j = 0; j < len; j++) {
        bool ok = true;
        /* Cleared for EVERY slot before any is filled: the release loop below
         * walks all nargs entries, so a slot left over from the previous element
         * would be freed twice if this element gave up part-way through. */
        for (size_t i = 0; i < nargs; i++) { sub[i] = NULL; owned[i] = false; }
        for (size_t i = 0; i < nargs && ok; i++) {
            if (cf_slot_threads(cf, args[i], i)) {
                sub[i] = cf_thread_elem(args[i], j, &owned[i]);
                if (!sub[i]) ok = false;
            } else {
                sub[i] = args[i];
            }
        }
        /* Recursing through apply, not through the evaluator: the arity is
         * unchanged so this cannot fail, nested lists thread again on the way
         * down, and each leaf still picks its own bytecode-or-interpreter path. */
        items[j] = ok ? compiled_function_apply(cf, sub, nargs) : NULL;
        for (size_t i = 0; i < nargs; i++) if (owned[i] && sub[i]) expr_free(sub[i]);
        if (!items[j]) {
            for (size_t k = 0; k < j; k++) expr_free(items[k]);
            free(items); free(sub); free(owned);
            *out = NULL; return true;
        }
    }
    free(sub); free(owned);

    /* An array went in, so an array comes back — the same result-kind rule the
     * scalar path follows, and the reason a caller keeps state packed across
     * calls in the first place.  Elements that threaded a level further down are
     * already packed, so flatten them back to Lists first and pack once at the
     * top: that is what makes a rank-2 array over a scalar parameter come back as
     * one rank-2 array rather than a List of rows.  A result that will not pack
     * (Booleans, symbolic leaves from an interpreted element) stays a List. */
    if (nd_src) {
        for (size_t j = 0; j < len; j++) {
            if (items[j]->type != EXPR_NDARRAY) continue;
            Expr* nested = ndarray_to_nested_list(items[j]);
            if (nested) { expr_free(items[j]); items[j] = nested; }
        }
    }
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), items, len);
    free(items);
    if (nd_src) {
        if (is_packed_list(nd_src)) {
            /* pack_repack_like SNIFFS the dtype rather than forcing float64, so
             * an integer-valued body over a packed integer list comes back as
             * Integers. Forcing NDT_FLOAT64 here would have turned
             * Compile[{{x, _Integer}}, x + 1, RuntimeAttributes -> {Listable}]
             * over Range[300] into a list of Reals. It also declines a mixed
             * exact/inexact result and keeps the ordinary List, which is the
             * right value. */
            r = pack_repack_like(nd_src, r);
        } else {
            /* A visible NDArray[...] keeps its documented machine-buffer
             * behaviour, including coercing an exact element it is handed.
             * _like so the result carries the visible head rather than becoming a
             * packed List. */
            Expr* packed = ndarray_from_nested_list_like(nd_src, r, NDT_FLOAT64);
            if (!packed) packed = ndarray_from_nested_list_like(nd_src, r, NDT_COMPLEX64);
            if (packed) { expr_free(r); r = packed; }
        }
    }
    *out = r;
    return true;
}

/* CompiledFunction::cfsa: an argument the template does not admit.  The call
 * still answers -- through the uncompiled body -- but the message is what
 * Check[] and Quiet[] see, as in the reference: Check[cf["a"], fail] is fail. */
static void cf_sa_message(const Expr* arg, size_t pos, CompileType t) {
    const char* what;
    CompileType et = CT_IS_ARRAY(t) ? CT_ELEM(t) : t;
    switch (et) {
        case CT_REAL:    what = "machine-size real number"; break;
        case CT_INT:     what = "machine-size integer"; break;
        case CT_COMPLEX: what = "machine-size complex number"; break;
        case CT_BOOL:    what = "True or False"; break;
        default:         what = "value of the declared type"; break;
    }
    char* as = expr_to_string((Expr*)arg);
    if (CT_IS_ARRAY(t))
        mth_message("CompiledFunction", "cfsa",
                    "Argument %s at position %zu should be a rank %d tensor of %ss.",
                    as ? as : "?", pos, CT_RANK(t), what);
    else
        mth_message("CompiledFunction", "cfsa", "Argument %s at position %zu should be a %s.",
                    as ? as : "?", pos, what);
    free(as);
}

Expr* compiled_function_apply(const CompiledFunction* cf, Expr* const* args, size_t nargs) {
    if (!cf) return NULL;
    if (nargs != cf->nargs) {
        /* arity mismatch ⇒ CompiledFunction::cfct, leave unevaluated */
        mth_message("CompiledFunction", "cfct",
                    "Number of arguments %zu does not match the length %zu of the argument "
                    "template.", nargs, cf->nargs);
        return NULL;
    }

    /* Listable is a property of the OBJECT, not of its program: it threads
     * whether the body compiled or falls back, and it must run before boxing so
     * a List argument is never handed to a scalar parameter. */
    if (cf->runtime_attrs & ATTR_LISTABLE) {
        Expr* threaded;
        if (cf_thread(cf, args, nargs, &threaded)) return threaded;
    }

    /* A body that inlined a global CompiledFunction runs only while that
     * symbol still holds the same object; after g = ... the interpreter answers
     * with the current definition, exactly as before inlining existed. */
    if (cf->prog && compiled_callee_deps_valid(cf->prog)) {
        /* Small arities — every realistic one — box into stack storage.  This
         * path runs once per call of `cf[x]`, so a malloc/free pair here was
         * pure overhead on the hot path it exists to make fast. */
        CompileValue stackv[CF_APPLY_STACK_ARGS];
        CompileValue* cv = stackv;
        CompileValue* heap = NULL;
        if (nargs > CF_APPLY_STACK_ARGS) {
            heap = malloc(nargs * sizeof(*heap));
            if (!heap) return cf_fallback(cf, args, nargs);
            cv = heap;
        }
        /* A List argument packed into a temporary NDArray -- or a borrowed one
         * cast to the declared dtype -- is ours to release; an NDArray passed in
         * at the right dtype is borrowed and must be left alone. `kinds` records
         * what arrived, which is a different question from who owns it: see
         * CfArgKind. */
        bool owned[CF_APPLY_STACK_ARGS];
        CfArgKind kinds[CF_APPLY_STACK_ARGS];
        bool* owned_p = owned;
        CfArgKind* kinds_p = kinds;
        bool* owned_heap = NULL;
        CfArgKind* kinds_heap = NULL;
        if (nargs > CF_APPLY_STACK_ARGS) {
            owned_heap = calloc(nargs, sizeof(bool));
            kinds_heap = calloc(nargs, sizeof(CfArgKind));
            if (!owned_heap || !kinds_heap) {
                free(owned_heap); free(kinds_heap); free(heap);
                return cf_fallback(cf, args, nargs);
            }
            owned_p = owned_heap;
            kinds_p = kinds_heap;
        } else {
            for (size_t i = 0; i < nargs; i++) { owned[i] = false; kinds[i] = CF_ARG_SCALAR; }
        }

        bool all_numeric = true;
        for (size_t i = 0; i < nargs; i++)
            if (!cf_box(args[i], cf->arg_types[i], &cv[i], &owned_p[i], &kinds_p[i])) {
                cf_sa_message(args[i], i + 1, cf->arg_types[i]);
                all_numeric = false; break;
            }
        #define CF_RELEASE_PACKED() do { \
            for (size_t q = 0; q < nargs; q++) \
                if (owned_p[q] && CT_IS_ARRAY(cf->arg_types[q])) expr_free(cv[q].v.a); \
            free(owned_heap); free(kinds_heap); \
        } while (0)
        if (all_numeric) {
            /* An all-Real signature takes the unboxed entry point: no per-argument
             * type switch on the way in and no CompileValue on the way out. */
            if (compiled_program_all_real(cf->prog)) {
                double av[CF_APPLY_STACK_ARGS], o;
                if (nargs <= CF_APPLY_STACK_ARGS) {
                    for (size_t i = 0; i < nargs; i++) av[i] = cv[i].v.r;
                    cvm_fpflags_clear();
                    bool ok = compiled_eval_real(cf->prog, av, &o)
                              && !cvm_fpflags_raised() && !cvm_subnormal(o);   /* C3/E9 */
                    CF_RELEASE_PACKED();
                    free(heap);
                    return ok ? expr_new_real(o) : cf_fallback(cf, args, nargs);
                }
            }
            CompileValue out;
            cvm_fpflags_clear();
            /* A program that mutates a list runs inside this frame as well as
             * compiled_eval's own: a result declined BELOW (underflow, a
             * degenerate entry) is re-answered by the interpreter, which must
             * then find the caller's list as it was. */
            bool llu = compiled_program_uses_llist(cf->prog);
            if (llu) ll_undo_begin();
            bool cv_ok = compiled_eval(cf->prog, cv, &out);
            /* A scalar machine result that underflowed is the interpreter's
             * to answer (numeric-tower review E9): Compile[{{x, _Real}}, x x]
             * at 1.*^-200 was 0. where the interpreter gives 1.*10^-400.
             * Array results are covered by the buffer kernels' own decline. */
            if (cv_ok && (out.type == CT_REAL || out.type == CT_COMPLEX)) {
                bool under = cvm_fpflags_raised()
                    || (out.type == CT_REAL && cvm_subnormal(out.v.r))
                    || (out.type == CT_COMPLEX && (cvm_subnormal(creal(out.v.z))
                                                   || cvm_subnormal(cimag(out.v.z))));
                if (under) cv_ok = false;
            } else if (cv_ok && !CT_IS_ARRAY(out.type) && !CT_IS_HANDLE(out.type)
                       && cvm_fpflags_raised()) {
                /* An Integer or Boolean result computed through a NaN or an
                 * infinity: Sign[Sqrt[x]] at -2. was 0 (Sign of NaN), and
                 * Sqrt[x] == Sqrt[x] was False, where the interpreter answers
                 * I and True.  The flag the Sqrt raised hands it back. */
                cv_ok = false;
            } else if (cv_ok && CT_IS_ARRAY(out.type) && out.v.a
                       && out.v.a->type == EXPR_NDARRAY
                       && out.v.a->data.ndarray.dtype != NDT_INT64
                       && out.v.a->data.ndarray.dtype != NDT_BOOL) {
                /* A machine array result: the flag (raised on this thread --
                 * a buffer large enough to be split across worker threads
                 * raises it there, so only the subnormal-entry scan sees it)
                 * or a degenerate entry hands the call to the interpreter:
                 * Compile[{{v, _Real, 1}}, v v][{1.*^-200, 2.}] was {0., 4.}.
                 * A complex array is scanned too: a real-typed step that went
                 * non-real (LOG_R of a negative) leaves a NaN that R2C carries
                 * into a complex entry, and
                 * Compile[{{u, _Real}}, {Log[1 - u] + ArcTanh[u], ArcCoth[u]}][1.0001]
                 * returned {nan - 1.5708 I, 4.95177}.  The underflow flag stays
                 * a real-array test, as before. */
                bool cplx = ndt_is_complex(out.v.a->data.ndarray.dtype);
                if ((!cplx && cvm_fpflags_raised()) || ndred_result_degenerate(out.v.a)) {
                    expr_free(out.v.a);
                    cv_ok = false;
                }
            }
            if (llu && !cv_ok) { if (tc_deadline_passed()) ll_undo_commit(); else ll_undo_rollback(); }
            if (cv_ok) {
                Expr* r = cf_unbox(&out);
                if (llu) { if (r) ll_undo_commit(); else ll_undo_rollback(); }
                /* The result's PRESENTATION must be the one the interpreter
                 * would give for the same input, or the compiled path answers
                 * with a different Head from its own fallback. Three cases, and
                 * automatic packed arrays added the middle one:
                 *
                 *   plain List in    -> plain List out. The interpreter threads
                 *                      and returns a List, so unpack.
                 *   packed List in   -> packed List out. The interpreter's array
                 *                      ops inherit presentation
                 *                      (expr_new_ndarray_like), so Sin[packed]
                 *                      is packed at any size -- no threshold is
                 *                      re-applied to a DERIVED array.
                 *   NDArray[...] in  -> NDArray[...] out, as before.
                 *
                 * Joined most-visible-wins over the slots, matching
                 * nd_present_src2 inside the interpreter's own array ops.
                 *
                 * A body that BUILDS its array (ConstantArray, Table, NestList)
                 * has no presentation to inherit, and the old rule unpacked it on
                 * the grounds that "the construct has no packed form". It does
                 * now -- ConstantArray[1., 300] is a packed list -- so a built
                 * result follows the PRODUCER rule instead: pack_offer, which
                 * applies the same size threshold and the same $AutoArrayPacking
                 * switch the interpreter's producers do. Below the threshold that
                 * still yields a List, which is why the rule is a call rather
                 * than a flag flip. */
                if (r && CT_IS_ARRAY(out.type)) {
                    if (compiled_result_plain(cf->prog)) {
                        /* Normal[PVector]: the interpreter's plain List, never packed. */
                        Expr* lst = ndarray_to_nested_list(r);
                        if (lst) { expr_free(r); r = lst; }
                    } else if (compiled_result_built(cf->prog)) {
                        /* The producer rule is pack_offer's, applied to the
                         * buffer directly.  A float64 or int64 buffer is exactly
                         * what pack_offer builds from the List it would unpack to
                         * (Reals -> float64, machine Integers -> int64: pack_build's
                         * leaf classes), so when packing is on and the buffer
                         * clears the element threshold, the packed answer is this
                         * buffer with the List presentation -- one field, where
                         * unpack-then-repack allocated an Expr per element and
                         * sniffed them back (~100 ns/element, 75% of a compiled
                         * Table[...] call; review P1.2).  Everything else --
                         * below the threshold, packing off, a complex buffer (a
                         * built complex result stays the folded List the
                         * evaluator produced), a bool buffer -- takes the
                         * unpack + pack_offer route, which decides it as before. */
                        NDType dt = r->data.ndarray.dtype;
                        size_t nel = 1;
                        for (int q = 0; q < r->data.ndarray.rank; q++)
                            nel *= (size_t)r->data.ndarray.dims[q];
                        if ((dt == NDT_FLOAT64 || dt == NDT_INT64) &&
                            pack_enabled() && nel >= pack_min_elements()) {
                            r->data.ndarray.present_as = NDA_HEAD_LIST;
                            pack_g_any_created = true;
                        } else {
                            Expr* lst = ndarray_to_nested_list(r);
                            if (lst) { expr_free(r); r = pack_offer(lst); }
                        }
                    } else {
                        CfArgKind k = CF_ARG_SCALAR;
                        for (size_t q = 0; q < nargs; q++)
                            if (CT_IS_ARRAY(cf->arg_types[q]))
                                k = cf_kind_join(k, kinds_p[q]);
                        /* A COMPLEX buffer may not wear the packed
                         * presentation, whatever came in. Automatic packing
                         * refuses complex for a reason (pack.c's leaf_class): a
                         * zero imaginary part materialises as Complex[re, 0.],
                         * which the evaluator never produces -- it folds to a
                         * Real -- so a packed complex list does not round-trip.
                         * Measured: a float64 argument cast into a
                         * {u, _Complex, 1} slot came back printing
                         * {1. + 0.*I, 4. + 0.*I} where the same call on a plain
                         * List gives {1., 4.}, because the List path is folded by
                         * the evaluator on the way out and a streamed buffer is
                         * not. Unpacking restores that fold. A VISIBLE
                         * NDArray[..., "complex64"] is unaffected: it is a
                         * legitimate value the user named. */
                        bool cplx = ndt_is_complex(r->data.ndarray.dtype);
                        if (k == CF_ARG_PACKED && !cplx) {
                            /* Free: the buffer is already ours, and presentation
                             * is one field. This is the whole boundary-out cost
                             * that made a packed argument ~75x slower than the
                             * identical visible NDArray. */
                            r->data.ndarray.present_as = NDA_HEAD_LIST;
                        } else if (k != CF_ARG_NDARRAY) {
                            Expr* lst = ndarray_to_nested_list(r);
                            if (lst) { expr_free(r); r = lst; }
                        }
                    }
                }
                CF_RELEASE_PACKED();
                free(heap);
                if (r) return r;
                return cf_fallback(cf, args, nargs);
            }
        }
        CF_RELEASE_PACKED();
        #undef CF_RELEASE_PACKED
        free(heap);
    }
    return cf_fallback(cf, args, nargs);
}

/* ------------------------------------------------------------------ *
 *  Accessors + builtin                                                *
 * ------------------------------------------------------------------ */

size_t             compiled_function_num_args(const CompiledFunction* cf) { return cf ? cf->nargs : 0; }
bool               compiled_function_is_compiled(const CompiledFunction* cf) { return cf && cf->prog; }
uint32_t           compiled_function_attributes(const CompiledFunction* cf) { return cf ? cf->runtime_attrs : ATTR_NONE; }
const Expr*        compiled_function_body(const CompiledFunction* cf) { return cf ? cf->body : NULL; }
const char* const* compiled_function_arg_names(const CompiledFunction* cf) { return cf ? cf->arg_names : NULL; }
const CompileType* compiled_function_arg_types(const CompiledFunction* cf) { return cf ? cf->arg_types : NULL; }
const CompiledProgram* compiled_function_program(const CompiledFunction* cf) { return cf ? cf->prog : NULL; }

/* A `RuntimeAttributes` setting as an attribute bitmask.  The accepted spellings
 * are `Listable`, `{Listable}` and the default `{}`; anything else returns false
 * so the caller can leave the call unevaluated instead of silently dropping a
 * setting it cannot honour. */
static bool cf_parse_runtime_attrs(const Expr* v, uint32_t* out) {
    if (!v) return false;
    if (v->type == EXPR_SYMBOL) {
        if (v->data.symbol.name != SYM_Listable) return false;
        *out = ATTR_LISTABLE;
        return true;
    }
    if (!cf_is_list(v)) return false;
    uint32_t a = ATTR_NONE;
    for (size_t i = 0; i < v->data.function.arg_count; i++) {
        const Expr* el = v->data.function.args[i];
        if (el->type != EXPR_SYMBOL || el->data.symbol.name != SYM_Listable) return false;
        a |= ATTR_LISTABLE;
    }
    *out = a;
    return true;
}

/* Is `e` a `RuntimeAttributes -> value` (or `:>`) option?  Returns true for the
 * option name regardless of the value; `*ok` says whether the value parsed. */
static bool cf_match_runtime_attrs_opt(const Expr* e, uint32_t* out, bool* ok) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.arg_count != 2)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    const Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_RuntimeAttributes)
        return false;
    *ok = cf_parse_runtime_attrs(e->data.function.args[1], out);
    return true;
}

/* ------------------------- RuntimeOptions -------------------------------- *
 * `RuntimeOptions -> {"CatchMachineIntegerOverflow" -> False}` turns off the
 * fallback-to-interpreter on machine-integer overflow, keeping the wrapped
 * int64 instead.  Default True, and the shorthands "Quality" (= True) and
 * "Speed" (= False) mirror the Wolfram Language's spelling of the same option.
 *
 * Turning it off makes the compiled function answer DIFFERENTLY from the
 * interpreter once a result leaves the int64 range, which is why it is opt-in
 * and never the default. */
static bool cf_str_is(const Expr* e, const char* s) {
    return e && e->type == EXPR_STRING && strcmp(e->data.string, s) == 0;
}

/* Parse a RuntimeOptions value into compile-engine flags.  False on any setting
 * we cannot honour, so the caller leaves Compile[...] unevaluated rather than
 * quietly ignoring it. */
static bool cf_parse_runtime_options(const Expr* v, unsigned* out) {
    if (!v) return false;
    if (cf_str_is(v, "Quality")) { *out &= ~COMPILE_WRAP_INT; return true; }
    if (cf_str_is(v, "Speed"))   { *out |=  COMPILE_WRAP_INT; return true; }
    if (!cf_is_list(v)) return false;
    for (size_t i = 0; i < v->data.function.arg_count; i++) {
        const Expr* el = v->data.function.args[i];
        if (el->type != EXPR_FUNCTION || el->data.function.head->type != EXPR_SYMBOL
            || el->data.function.arg_count != 2)
            return false;
        const char* h = el->data.function.head->data.symbol.name;
        if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
        if (!cf_str_is(el->data.function.args[0], "CatchMachineIntegerOverflow"))
            return false;
        const Expr* val = el->data.function.args[1];
        if (val->type != EXPR_SYMBOL) return false;
        if      (val->data.symbol.name == SYM_True)  *out &= ~COMPILE_WRAP_INT;
        else if (val->data.symbol.name == SYM_False) *out |=  COMPILE_WRAP_INT;
        else return false;
    }
    return true;
}

/* Is `e` a `RuntimeOptions -> value` option?  Same contract as the
 * RuntimeAttributes matcher above. */
static bool cf_match_runtime_options_opt(const Expr* e, unsigned* out, bool* ok) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.arg_count != 2)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    const Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_RuntimeOptions)
        return false;
    *ok = cf_parse_runtime_options(e->data.function.args[1], out);
    return true;
}

/* `WorkingPrecision -> MachinePrecision | n`.  A numeric n (decimal digits)
 * compiles real/complex scalars in MPFR at numeric_digits_to_bits(n) bits;
 * MachinePrecision (the default) leaves *prec_bits at 0 (machine path). */
static bool cf_match_working_precision_opt(const Expr* e, long* prec_bits, bool* ok) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.arg_count != 2)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    const Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_WorkingPrecision) return false;
    const Expr* val = e->data.function.args[1];
    *ok = false;
    if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_MachinePrecision) {
        *prec_bits = 0; *ok = true; return true;
    }
    double d;
    if (cf_to_double(val, &d) && d > 0.0 && d <= 1.0e9) {
        long bits = numeric_digits_to_bits(d);
        *prec_bits = bits < 2 ? 2 : bits;
        *ok = true;
    }
    return true;   /* recognised the option (lhs); *ok says whether the value was valid */
}

/* `"BigIntegers" -> True | False`.  Sets or clears COMPILE_BIGINT.  The key is a
 * string (the design's spelling); a bare symbol of the same name is also taken. */
static bool cf_match_bigintegers_opt(const Expr* e, unsigned* flags, bool* ok) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.arg_count != 2)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    const Expr* lhs = e->data.function.args[0];
    bool is_bi = (lhs->type == EXPR_STRING && strcmp(lhs->data.string, "BigIntegers") == 0)
              || (lhs->type == EXPR_SYMBOL && strcmp(lhs->data.symbol.name, "BigIntegers") == 0);
    if (!is_bi) return false;
    const Expr* val = e->data.function.args[1];
    *ok = false;
    if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_True)  { *flags |=  COMPILE_BIGINT; *ok = true; }
    else if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_False) { *flags &= ~COMPILE_BIGINT; *ok = true; }
    return true;
}

/* Compile[argspec, body, opts] (HoldAll).  Never evaluates the body; the raw
 * held body is compiled, and any non-arg symbol it references simply routes that
 * call through the interpreter fallback.
 *
 * Two options: `RuntimeAttributes`, whose only setting is `Listable` (the
 * resulting object then threads over List arguments; default `{}`), and
 * `RuntimeOptions`, whose only setting is `"CatchMachineIntegerOverflow"`
 * (default True). */
static Expr* builtin_compile(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;

    /* Seed from the registered defaults so SetOptions[Compile, ...] takes
     * effect, then let an explicit trailing option override below. */
    uint32_t rattrs = ATTR_NONE;
    /* A global CompiledFunction called in the body is inlined (its code copied
     * in at compile time), as InlineCompiledFunctions -> True does by default. */
    unsigned cflags = COMPILE_INLINE_CALLEES;
    Expr* defs = options_effective("Compile");        /* borrowed */
    if (defs && defs->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < defs->data.function.arg_count; i++) {
            const Expr* d = defs->data.function.args[i];
            uint32_t v; unsigned f = cflags; bool ok = false;
            if (cf_match_runtime_attrs_opt(d, &v, &ok) && ok) rattrs = v;
            else if (cf_match_runtime_options_opt(d, &f, &ok) && ok) cflags = f;
        }
    }

    /* Strip trailing options right to left, so the rightmost setting wins. An
     * option this function has no meaning for — an unknown name, or a
     * RuntimeAttributes value that is not a supported attribute — leaves
     * Compile[...] unevaluated rather than being quietly ignored. */
    long prec_bits = 0;
    bool explicit_attrs = false, explicit_opts = false, explicit_wp = false, explicit_bi = false;
    while (argc > 2) {
        const Expr* o = a[argc - 1];
        uint32_t v; unsigned f = cflags; long pb = prec_bits; bool ok = false;
        if (cf_match_runtime_attrs_opt(o, &v, &ok)) {
            if (!ok) return NULL;
            if (!explicit_attrs) { rattrs = v; explicit_attrs = true; }
        } else if (cf_match_runtime_options_opt(o, &f, &ok)) {
            if (!ok) return NULL;
            if (!explicit_opts) { cflags = f; explicit_opts = true; }
        } else if (cf_match_working_precision_opt(o, &pb, &ok)) {
            if (!ok) return NULL;
            if (!explicit_wp) { prec_bits = pb; explicit_wp = true; }
        } else if (cf_match_bigintegers_opt(o, &f, &ok)) {
            if (!ok) return NULL;
            if (!explicit_bi) { cflags = f; explicit_bi = true; }
        } else if (argc == 3 && cf_is_local_typespec(o)) {
            /* Compile[args, body, {{v, type}, ...}]: the types of local
             * variables. The inference pass finds those itself, so the list
             * is accepted and unused. */
        } else if (cf_is_accepted_target_opt(o)) {
            /* CompilationTarget / Parallelization / CompilationOptions: the
             * bytecode VM is the only target, so they are accepted and do not
             * change the object (audit CompiledFunction#3). */
        } else {
            /* An option Compile does not have (RuntimeErrorHandler belongs to
             * FunctionCompile): Compile::optx, as the reference says, and the
             * call stays unevaluated.  It was silent, so Check[] could not see
             * that nothing was compiled. */
            if (o->type == EXPR_FUNCTION && o->data.function.arg_count == 2
                && o->data.function.head->type == EXPR_SYMBOL
                && (o->data.function.head->data.symbol.name == SYM_Rule
                    || o->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
                char* on = expr_to_string(o->data.function.args[0]);
                char* cs = expr_to_string(res);
                mth_message("Compile", "optx", "Unknown option %s in %s.", on ? on : "?", cs ? cs : "?");
                free(on); free(cs);
            }
            return NULL;
        }
        argc--;
    }
    if (argc != 2) return NULL;

    CompiledFunction* cf = compiled_function_new(a[0], a[1], rattrs, cflags, prec_bits);
    if (!cf) return NULL;   /* malformed argspec ⇒ leave Compile[...] unevaluated */
    return expr_new_compiled(cf);
}

/* ------------------------------------------------------------------ *
 *  CompileDiagnostics                                                  *
 * ------------------------------------------------------------------ */

static const char* ct_name(CompileType t) {
    switch ((int)t) {
        case CT_BOOL:       return "Boolean";
        case CT_INT:        return "Integer";
        case CT_REAL:       return "Real";
        case CT_COMPLEX:    return "Complex";
        case CT_BIGINT:     return "BigInteger";
        case CT_BIGREAL:    return "MPFRReal";
        case CT_BIGCOMPLEX: return "MPFRComplex";
        default: break;
    }
    const char* hn = ct_handle_name(t);
    return hn ? hn : "Unknown";
}

static Expr* diag_rule(const char* key, Expr* value) {
    Expr* a[2] = { expr_new_string(key), value };
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

/* CompileDiagnostics[argspec, body] (HoldAll) — did this body compile, and if
 * not, what stopped it?
 *
 * The engine's central usability problem is that a bail is silent: the caller
 * interprets, the answer stays correct, and the only symptom is being an order
 * of magnitude slower.  Worse, the compilable subset is a cliff — one head
 * outside it costs the whole body — so "why is this slow" is almost always
 * "which single subexpression bailed", a question nothing could answer before.
 *
 * On success it also reports the instruction count with and without the
 * optimiser, which is the cheapest way to see what code generation did. */
static Expr* builtin_compile_diagnostics(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;

    /* Trailing WorkingPrecision / "BigIntegers" options make CompileDiagnostics
     * report the ARBITRARY-PRECISION lowering (does the managed subset compile?),
     * which a value check cannot — a bailed body still answers correctly through
     * the interpreter fallback. */
    unsigned cflags = COMPILE_INLINE_CALLEES; long prec_bits = 0;   /* as Compile[] */
    bool ewp = false, ebi = false;
    while (argc > 2) {
        const Expr* o = a[argc - 1];
        unsigned f = cflags; long pb = prec_bits; bool ok = false;
        if (cf_match_working_precision_opt(o, &pb, &ok)) {
            if (!ok) return NULL;
            if (!ewp) { prec_bits = pb; ewp = true; }
        } else if (cf_match_bigintegers_opt(o, &f, &ok)) {
            if (!ok) return NULL;
            if (!ebi) { cflags = f; ebi = true; }
        } else {
            return NULL;
        }
        argc--;
    }
    if (argc != 2) return NULL;
    const Expr* argspec = a[0];
    const Expr* body    = a[1];

    const char** names; CompileType* types; size_t n;
    if (!cf_parse_argspec(argspec, &names, &types, &n)) return NULL;
    cf_apply_precision_types(types, n, prec_bits, (cflags & COMPILE_BIGINT) != 0);

    CompiledProgram* p = cf_compile(body, names, types, n, cflags, prec_bits);

    Expr* items[6];
    size_t ni = 0;
    if (p) {
        items[ni++] = diag_rule("Compiled", expr_new_symbol(SYM_True));
        items[ni++] = diag_rule("ResultType",
                                expr_new_string(ct_name(compiled_result_type(p))));
        items[ni++] = diag_rule("Instructions",
                                expr_new_integer((int64_t)compiled_num_instructions(p)));
        items[ni++] = diag_rule("CommonSubexpressions",
                                expr_new_integer((int64_t)compiled_num_cse(p)));
        /* Recompiling with the optimiser off is the honest way to report what it
         * removed: the passes rewrite in place, so the pre-pass count is gone by
         * the time anyone can ask for it. */
        CompiledProgram* raw = compile_expr_prec(body, names, types, n,
                                                 cflags | COMPILE_NO_OPT, prec_bits);
        if (raw) {
            items[ni++] = diag_rule("InstructionsUnoptimized",
                                    expr_new_integer((int64_t)compiled_num_instructions(raw)));
            compiled_free(raw);
        }
        compiled_free(p);
    } else {
        const char* why  = compiled_bail_reason();
        const char* what = compiled_bail_expr();
        items[ni++] = diag_rule("Compiled", expr_new_symbol(SYM_False));
        items[ni++] = diag_rule("Reason", expr_new_string(why ? why : "unknown"));
        if (what) items[ni++] = diag_rule("Subexpression", expr_new_string(what));
    }
    free(names); free(types);
    return expr_new_function(expr_new_symbol(SYM_List), items, ni);
}

/* ------------------------------------------------------------------ *
 *  CompilePrint                                                        *
 * ------------------------------------------------------------------ */

/* CompilePrint[cf] — print the bytecode of a CompiledFunction.
 *
 * NOT HoldAll, unlike Compile and CompileDiagnostics: the argument has to
 * evaluate down to the EXPR_COMPILED atom, so that both CompilePrint[Compile[
 * ...]] and `f = Compile[...]; CompilePrint[f]` work.  Anything else is left
 * unevaluated rather than reported as an error, the same way the rest of the
 * system treats an argument it has no meaning for. */
static Expr* builtin_compile_print(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    const Expr* a = res->data.function.args[0];
    if (a->type != EXPR_COMPILED) return NULL;
    char* s = compiled_function_disassemble(a->data.compiled);
    if (!s) return NULL;
    printf("%s", s);
    free(s);
    return expr_new_symbol(SYM_Null);
}

void compiled_function_init(void) {
    symtab_add_builtin("Compile", builtin_compile);
    SymbolDef* d = symtab_get_def("Compile");
    if (d) d->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Compile",
        "Compile[{x, ...}, expr] or Compile[{{x, _Real}, ...}, expr] builds a "
        "CompiledFunction that evaluates expr over machine numbers (types _Real, "
        "_Integer, _Complex; default _Real), falling back to the interpreter for "
        "symbolic arguments or non-compilable bodies. With "
        "RuntimeAttributes -> Listable the object threads over List arguments; "
        "the default is RuntimeAttributes -> {}. "
        "RuntimeOptions -> {\"CatchMachineIntegerOverflow\" -> False} (or the "
        "shorthand RuntimeOptions -> \"Speed\") lets machine-integer arithmetic "
        "wrap instead of falling back to the interpreter, which is faster and "
        "gives a different answer from the interpreter once a result leaves the "
        "machine-integer range; the default True never does. "
        "WorkingPrecision -> n compiles real/complex arithmetic in MPFR at n "
        "decimal digits (one fixed precision for the whole function), for the "
        "straight-line arithmetic, the elementary functions and the special "
        "functions (each through its own arbitrary-precision evaluator; see "
        "Internal`CompileArbitraryPrecisionHeads[]); MachinePrecision "
        "(the default) keeps the machine path unchanged. \"BigIntegers\" -> True "
        "makes integer arithmetic exact (GMP) instead of int64.");
    /* The head of the object Compile returns (an atom here: EXPR_COMPILED).
     * Attributes as the reference's, less ReadProtected (dropped project-wide). */
    SymbolDef* dc = symtab_get_def("CompiledFunction");
    if (dc) dc->attributes |= ATTR_HOLDALL | ATTR_NHOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("CompiledFunction",
        "CompiledFunction[{x, ...}, expr] is the object Compile[] returns: a "
        "function of its parameters that runs expr as bytecode over machine "
        "numbers, and through the interpreter for other arguments. Head gives "
        "CompiledFunction and _CompiledFunction matches it; it is an atom "
        "(AtomQ is True), so it has no parts beyond part 0.");
    symtab_add_builtin("CompileDiagnostics", builtin_compile_diagnostics);
    SymbolDef* dd = symtab_get_def("CompileDiagnostics");
    if (dd) dd->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("CompileDiagnostics",
        "CompileDiagnostics[argspec, expr] reports whether expr compiles for the "
        "given Compile[] argument specification, and if not, the innermost "
        "subexpression that could not be lowered. Accepts the same "
        "WorkingPrecision -> n / \"BigIntegers\" -> True options as Compile[], so it "
        "also reports whether the arbitrary-precision subset lowers (ResultType "
        "MPFRReal/MPFRComplex/BigInteger). "
        "For a compiled body it also "
        "gives the result type and the instruction count with and without the "
        "optimiser.");

    compile_mgd_special_init();

    symtab_add_builtin("CompilePrint", builtin_compile_print);
    SymbolDef* dp = symtab_get_def("CompilePrint");
    if (dp) dp->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("CompilePrint",
        "CompilePrint[cf] prints the bytecode of the CompiledFunction cf: its "
        "argument and result registers with their types, the scalar/array/tile "
        "register banks, and one line per instruction giving both the raw "
        "operands and a readable rendering. For an object whose body did not "
        "compile it reports the bail reason instead. Returns Null.");
}
