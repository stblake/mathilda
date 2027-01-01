/* Mathilda — autocompile adapter.  See autocompile.h. */

#include "autocompile.h"
#include "compile.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <complex.h>

#include "../expr.h"
#include "../arithmetic.h"   /* make_complex */
#include "../sym_intern.h"   /* intern_symbol */
#include "../print.h"        /* expr_to_string — the diagnostic below */
#include "../symtab.h"       /* symtab_get_own_values — global LinkedLists */
#include "../sym_names.h"    /* SYM_CompoundExpression */
#include "../linkedlist.h"   /* ll_length */
#include "../attr.h"         /* ATTR_HOLD*: a head that holds its arguments */
#include "../eval.h"         /* evaluate: writing back a loop's globals */
#include "../core.h"         /* tc_deadline_passed / tc_note_deadline: an interrupted loop */
#include "../mtime.h"        /* mth_mono_seconds: the stop poll's stride */
#include "compile_underflow.h"  /* cvm_fpflags_*: the user-visible flag policy */

#define AC_MAX_VARS 16       /* boxed fallback path caps here; real path is unbounded */

/* When a numeric builtin's body does not compile, that builtin silently keeps
 * its interpreter path: same answer, 10-40x slower, no symptom anywhere.  Set
 * MATHILDA_COMPILE_DIAG=1 to have each such fallback name itself and, more
 * usefully, name the single subexpression that caused it — the compilable subset
 * is a cliff, so one head outside it costs the whole body.
 *
 * The env var is read once: this runs on a path that is already slow, but a
 * getenv per fallback would still be per-Plot-call noise for no reason. */
static void ac_report_bail(const Expr* body) {
    static int enabled = -1;
    if (enabled < 0) {
        const char* s = getenv("MATHILDA_COMPILE_DIAG");
        enabled = (s && *s && *s != '0') ? 1 : 0;
    }
    if (!enabled) return;
    const char* why  = compiled_bail_reason();
    const char* what = compiled_bail_expr();
    char* full = expr_to_string((Expr*)body);
    fprintf(stderr, "[compile] interpreting: %s\n           cause: %s%s%s\n",
            full ? full : "?", what ? what : "(none)",
            why ? " — " : "", why ? why : "");
    free(full);
}

/* The same diagnostic for a GATE decline, before any compile was tried (the
 * coverage sweep of round 3 found a third of the refused bodies printed
 * nothing, so MATHILDA_COMPILE_DIAG could not serve as a coverage detector). */
static void ac_report_decline(const Expr* body, const char* reason) {
    static int enabled = -1;
    if (enabled < 0) {
        const char* s = getenv("MATHILDA_COMPILE_DIAG");
        enabled = (s && *s && *s != '0') ? 1 : 0;
    }
    if (!enabled) return;
    char* full = expr_to_string((Expr*)body);
    fprintf(stderr, "[compile] interpreting: %s\n           declined: %s\n", full ? full : "?", reason);
    free(full);
}

#define AC_MAX_GARR 8        /* global arrays a body may read (hidden arguments) */

struct AutoCompiled {
    CompiledProgram* prog;
    size_t           nvars;
    bool             real_result;   /* all-Real signature: a CT_REAL result, Real args */
    bool             unboxed;       /* real_result AND an all-Real program (no array
                                     * registers, no tiles): compiled_eval_real runs it */
    CompileType      arg_type;      /* CT_REAL, or CT_COMPLEX for an _z program */
    size_t           ng;            /* hidden array arguments after the nvars */
    Expr*            garr[AC_MAX_GARR];   /* held: the values they are passed */
    CompileType      gtype[AC_MAX_GARR];
};

/* ---- Global arrays read by the body -------------------------------------
 * Table[pv[[i]]^2, {i, n}] with pv a packed array was interpreted: a free
 * symbol is folded only when its value is a machine NUMBER (global_const), so
 * an array-valued one left the body uncompilable -- 2500 ns an element where
 * Compile[] of the same body takes 43.  Each such symbol becomes a hidden
 * ARRAY ARGUMENT of the program (as the DownValue JIT passes its globals): it
 * is bound like a declared array argument, borrowed in the scalar-bank argument
 * range, so the program can read it and cannot write through it (an
 * assignment to an argument refuses, and A_SET writes only program-owned
 * registers).  The AutoCompiled holds a reference to the value and passes that
 * on every call: it is built and freed inside one builtin call, during which
 * the body -- which cannot assign the symbol -- cannot change it.
 *
 * The value must be a machine NDArray (float64, int64 or complex128) given by
 * an unconditional OwnValue; a symbol the body binds (a Module/With/Block local,
 * an iterator, a Function parameter) is never taken. */
static const Expr* ac_global_array(const char* nm, CompileType* t) {
    for (Rule* r = symtab_get_own_values(nm); r; r = r->next) {
        if (!r->pattern || r->pattern->type != EXPR_SYMBOL) continue;
        if (strcmp(r->pattern->data.symbol.name, nm) != 0) continue;
        const Expr* v = r->replacement;
        if (!v || v->type != EXPR_NDARRAY) return NULL;
        int rank = (int)v->data.ndarray.rank;
        if (rank < 1 || rank > CT_MAX_RANK) return NULL;
        CompileType e;
        switch (v->data.ndarray.dtype) {
            case NDT_FLOAT64:   e = CT_REAL; break;
            case NDT_INT64:     e = CT_INT; break;
            case NDT_COMPLEX64: e = CT_COMPLEX; break;
            default: return NULL;
        }
        *t = CT_ARRAY(e, rank);
        return v;
    }
    return NULL;
}

static bool ac_name_in(const char* nm, const char* const* list, size_t n) {
    for (size_t i = 0; i < n; i++) if (list[i] == nm) return true;
    return false;
}

/* Names the body binds anywhere (conservatively: wherever they are bound). */
static void ac_binders(const Expr* e, const char** out, size_t* n, size_t cap, int depth) {
    if (!e || e->type != EXPR_FUNCTION || depth > 64) return;
    const Expr* hd = e->data.function.head;
    Expr** A = e->data.function.args;
    size_t na = e->data.function.arg_count;
    if (hd->type == EXPR_SYMBOL && na >= 1) {
        const char* h = hd->data.symbol.name;
        if ((h == SYM_Module || h == SYM_With || h == SYM_Block) && A[0]->type == EXPR_FUNCTION) {
            for (size_t i = 0; i < A[0]->data.function.arg_count; i++) {
                const Expr* sp = A[0]->data.function.args[i];
                if (sp->type == EXPR_FUNCTION && sp->data.function.arg_count == 2
                    && sp->data.function.head->type == EXPR_SYMBOL
                    && sp->data.function.head->data.symbol.name == SYM_Set)
                    sp = sp->data.function.args[0];
                if (sp->type == EXPR_SYMBOL && *n < cap) out[(*n)++] = sp->data.symbol.name;
            }
        }
        if (h == SYM_Table || h == SYM_Sum || h == SYM_Product || h == SYM_Do) {
            for (size_t i = 1; i < na; i++)
                if (A[i]->type == EXPR_FUNCTION && A[i]->data.function.arg_count >= 1
                    && A[i]->data.function.args[0]->type == EXPR_SYMBOL && *n < cap)
                    out[(*n)++] = A[i]->data.function.args[0]->data.symbol.name;
        }
        if (h == SYM_Function && na >= 2) {
            if (A[0]->type == EXPR_SYMBOL && *n < cap) out[(*n)++] = A[0]->data.symbol.name;
            else if (A[0]->type == EXPR_FUNCTION)
                for (size_t i = 0; i < A[0]->data.function.arg_count; i++)
                    if (A[0]->data.function.args[i]->type == EXPR_SYMBOL && *n < cap)
                        out[(*n)++] = A[0]->data.function.args[i]->data.symbol.name;
        }
    }
    ac_binders(hd, out, n, cap, depth + 1);
    for (size_t i = 0; i < na; i++) ac_binders(A[i], out, n, cap, depth + 1);
}

typedef struct {
    const char* name[AC_MAX_GARR];
    CompileType type[AC_MAX_GARR];
    Expr*       val[AC_MAX_GARR];     /* held references */
    size_t      n;
    const char* bound[128];
    size_t      nb;
} AcGlobals;

static void ac_scan_globals(const Expr* e, const char* const* vars, size_t nvars,
                            AcGlobals* g, int depth) {
    if (!e || depth > 64) return;
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (g->n >= AC_MAX_GARR || ac_name_in(nm, vars, nvars) || ac_name_in(nm, g->name, g->n)
            || ac_name_in(nm, g->bound, g->nb)) return;
        CompileType t;
        const Expr* v = ac_global_array(nm, &t);
        if (!v) return;
        g->name[g->n] = nm; g->type[g->n] = t; g->val[g->n] = expr_copy((Expr*)v); g->n++;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    ac_scan_globals(e->data.function.head, vars, nvars, g, depth + 1);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ac_scan_globals(e->data.function.args[i], vars, nvars, g, depth + 1);
}

static void ac_collect_globals(const Expr* body, const char* const* vars, size_t nvars, AcGlobals* g) {
    memset(g, 0, sizeof *g);
    ac_binders(body, g->bound, &g->nb, sizeof g->bound / sizeof g->bound[0], 0);
    ac_scan_globals(body, vars, nvars, g, 0);
}

/* A LITERAL machine array in the body -- what With[{pv = packed}, ...] or a
 * rewritten MapThread / Array leaves there -- is lifted the same way: the
 * node is replaced by a fresh symbol and passed as a hidden array argument.
 * Returns the rewritten body (owned), or NULL when there is nothing to lift
 * (or no room). */
static Expr* ac_lift_rec(const Expr* e, AcGlobals* g, bool* any, int depth) {
    if (e->type == EXPR_NDARRAY && depth > 0 && g->n < AC_MAX_GARR) {
        int rank = (int)e->data.ndarray.rank;
        CompileType el = (CompileType)-1;
        switch (e->data.ndarray.dtype) {
            case NDT_FLOAT64: el = CT_REAL; break;
            case NDT_INT64: el = CT_INT; break;
            case NDT_COMPLEX64: el = CT_COMPLEX; break;
            default: break;
        }
        if ((int)el >= 0 && rank >= 1 && rank <= CT_MAX_RANK) {
            char nm[40];
            snprintf(nm, sizeof nm, "Autocompile`Private`lit%zu", g->n);
            g->name[g->n] = intern_symbol(nm);
            g->type[g->n] = CT_ARRAY(el, rank);
            g->val[g->n] = expr_copy((Expr*)e);
            g->n++;
            *any = true;
            return expr_new_symbol(g->name[g->n - 1]);
        }
    }
    if (e->type != EXPR_FUNCTION || depth > 64) return expr_copy((Expr*)e);
    size_t na = e->data.function.arg_count;
    Expr* hd = ac_lift_rec(e->data.function.head, g, any, depth + 1);
    Expr* stack[16];
    Expr** a = na <= 16 ? stack : malloc(na * sizeof(Expr*));
    if (!a) { expr_free(hd); return expr_copy((Expr*)e); }
    for (size_t i = 0; i < na; i++) a[i] = ac_lift_rec(e->data.function.args[i], g, any, depth + 1);
    Expr* out = expr_new_function(hd, a, na);
    if (a != stack) free(a);
    return out;
}
static Expr* ac_lift_literals(const Expr* body, AcGlobals* g) {
    bool any = false;
    Expr* r = ac_lift_rec(body, g, &any, 1);
    if (!any) { expr_free(r); return NULL; }
    return r;
}

static void ac_globals_release(AcGlobals* g) {
    for (size_t i = 0; i < g->n; i++) expr_free(g->val[i]);
    g->n = 0;
}

/* The hidden array arguments, after args[0 .. nvars). */
static void ac_fill_globals(const AutoCompiled* ac, CompileValue* args) {
    for (size_t g = 0; g < ac->ng; g++) {
        args[ac->nvars + g].type = ac->gtype[g];
        args[ac->nvars + g].v.a = ac->garr[g];
    }
}

/* -1 = not yet read from the environment. Same shape as src/numloop.c's and
 * src/pack.c's switches. */
static int g_autocompile_enabled = -1;

bool autocompile_enabled(void) {
    if (g_autocompile_enabled < 0)
        g_autocompile_enabled = getenv("MATHILDA_NO_AUTOCOMPILE") ? 0 : 1;
    return g_autocompile_enabled != 0;
}

void autocompile_set_enabled(bool on) { g_autocompile_enabled = on ? 1 : 0; }

static long g_prec_bails = 0, g_prec_declines = 0;

void autocompile_prec_stats(long* compile_bails, long* eval_declines) {
    if (compile_bails) *compile_bails = g_prec_bails;
    if (eval_declines) *eval_declines = g_prec_declines;
}

static AutoCompiled* ac_make(const Expr* body, const Expr* const* vars, size_t nvars,
                             CompileType argt, long prec_bits, unsigned extra_flags) {
    if (!body || nvars == 0) return NULL;
    /* Off: every caller sees the same NULL it sees for a body outside the
     * compilable subset, so each keeps its interpreter path with no other
     * change. */
    if (!autocompile_enabled()) return NULL;
    const char** names = malloc((nvars + AC_MAX_GARR) * sizeof(*names));
    CompileType* types = malloc((nvars + AC_MAX_GARR) * sizeof(*types));
    if (!names || !types) { free(names); free(types); return NULL; }
    for (size_t i = 0; i < nvars; i++) {
        if (!vars[i] || vars[i]->type != EXPR_SYMBOL) { free(names); free(types); return NULL; }
        names[i] = intern_symbol(vars[i]->data.symbol.name);
        types[i] = argt;
    }
    /* Global arrays the body reads, as hidden array arguments (above).  Not
     * for a managed (arbitrary-precision) program, whose arguments are
     * containers. */
    const Expr* orig_body = body;
    AcGlobals gl;
    memset(&gl, 0, sizeof gl);
    Expr* lifted = NULL;
    if (prec_bits <= 0 && nvars <= AC_MAX_VARS) {
        ac_collect_globals(body, names, nvars, &gl);
        lifted = ac_lift_literals(body, &gl);
        if (lifted) body = lifted;
    }
    for (size_t g = 0; g < gl.n; g++) { names[nvars + g] = gl.name[g]; types[nvars + g] = gl.type[g]; }
    /* FOLD_GLOBALS is safe here and nowhere else: an AutoCompiled is built and
     * freed inside one builtin call, so a folded symbol (e.g. the outer
     * iteration variable of a nested Table) cannot be reassigned while the
     * program lives.  It is what lets the inner Table of
     * Table[f[x,y], {y,..}, {x,..}] compile at all.
     *
     * COMPILE_WRAP_INT IS DELIBERATELY NOT SET, and must never be.  The user did
     * not ask for any of this — Plot, Table, NIntegrate and friends compile
     * behind their backs, purely as an optimisation — so an auto-compiled path
     * that wrapped a machine integer would turn a transparent speed-up into a
     * silently wrong answer in code that never mentioned Compile.  Checking on
     * means the worst an overflow can cost here is the interpreter re-running
     * that call.
     *
     * The mask makes that structural rather than a property of this literal:
     * `SetOptions[Compile, RuntimeOptions -> ...]` moves the default for the
     * USER-facing Compile[] only, and if the two are ever wired together this
     * line still refuses to let the auto-compiled path inherit it. */
    unsigned ac_flags = (COMPILE_FOLD_GLOBALS | extra_flags) & ~COMPILE_WRAP_INT;
    CompiledProgram* prog = compile_expr_prec(body, names, types, nvars + gl.n, ac_flags, prec_bits);
    free(names); free(types);
    if (lifted) expr_free(lifted);
    if (!prog) {
        if (prec_bits > 0) g_prec_bails++;
        ac_report_bail(orig_body);
        ac_globals_release(&gl);
        return NULL;
    }

    AutoCompiled* ac = calloc(1, sizeof *ac);
    if (!ac) { compiled_free(prog); ac_globals_release(&gl); return NULL; }
    ac->prog = prog;
    ac->nvars = nvars;
    ac->arg_type = argt;
    ac->ng = gl.n;
    for (size_t g = 0; g < gl.n; g++) { ac->garr[g] = gl.val[g]; ac->gtype[g] = gl.type[g]; }
    /* The unboxed entry point needs an all-Real SIGNATURE, not just a real
     * result — a complex-argument program never qualifies, nor one with
     * hidden array arguments. */
    ac->real_result = (argt == CT_REAL) && ac->ng == 0 && (compiled_result_type(prog) == CT_REAL);
    /* A Real-signature program may still build array temporaries -- a Dot of
     * two vectors ({Sin[t], 2 Cos[t]} . {Sin[t], 2 Cos[t]}, or a user v[t]
     * inlined to such a List) has a Real result over two array registers.
     * compiled_eval_real refuses any program that is not all_real, so routing
     * such a program to it declined at EVERY point: Plot then sampled the
     * whole curve through the interpreter (and, before the interpreter
     * fallback, drew nothing -- issue #348).  Only an all-Real program takes
     * the unboxed entry; the rest are boxed, and still answer a real value. */
    ac->unboxed = ac->real_result && compiled_program_all_real(prog);
    return ac;
}

AutoCompiled* autocompile_new(const Expr* body, const Expr* const* vars, size_t nvars) {
    return ac_make(body, vars, nvars, CT_REAL, 0, 0);
}

/* As autocompile_new, for a caller that hands each value back AS IT IS --
 * Table's elements, Outer's cells -- where the element's exactness is part of
 * the answer: an If whose branches differ in type, a mixed Integer/Real
 * Max/Min, Chop, Clip, Im or Arg of a Real (whose interpreter answers can be
 * exact Integers) refuse, so Table[If[x < 0.5, 0, x], {x, 0., 1., 0.25}] is
 * {0, 0, 0.5, 0.75, 1.}, not {0., 0., ...}.  A caller that only sums or samples
 * the values keeps autocompile_new. */
AutoCompiled* autocompile_new_exact(const Expr* body, const Expr* const* vars, size_t nvars) {
    return ac_make(body, vars, nvars, CT_REAL, 0, COMPILE_STRICT_JOIN);
}

AutoCompiled* autocompile_new_z(const Expr* body, const Expr* const* vars, size_t nvars) {
    return ac_make(body, vars, nvars, CT_COMPLEX, 0, 0);
}

AutoCompiled* autocompile_new_prec(const Expr* body, const Expr* const* vars,
                                   size_t nvars, long prec_bits) {
    if (prec_bits <= 0) return NULL;   /* use autocompile_new for the machine path */
    return ac_make(body, vars, nvars, CT_BIGREAL, prec_bits, 0);
}

AutoCompiled* autocompile_new_prec_z(const Expr* body, const Expr* const* vars,
                                     size_t nvars, long prec_bits) {
    if (prec_bits <= 0) return NULL;
    return ac_make(body, vars, nvars, CT_BIGCOMPLEX, prec_bits, 0);
}

static void ac_drop(CompileValue* o);   /* below */

AutoCompiled* autocompile_new_int(const Expr* body, const Expr* const* vars, size_t nvars) {
    if (nvars > AC_MAX_VARS) return NULL;
    /* The DownValue JIT's exactness contract (jit.c): with Integer inputs, any
     * node whose result would turn inexact without an inexact leaf of its own
     * bails (EXACT_INTS), and so does an If/Which whose branches differ in type
     * (STRICT_JOIN).  Whatever compiles therefore gives the interpreter's
     * answer: Sin[i] (symbolic there) and i/2 (Rational there) refuse, while
     * Sin[0.001 i] and i^2 compile. */
    return ac_make(body, vars, nvars, CT_INT, 0, COMPILE_EXACT_INTS | COMPILE_STRICT_JOIN);
}

Expr* autocompiled_eval_boxed_i(const AutoCompiled* ac, const int64_t* xs) {
    if (!ac || ac->arg_type != CT_INT) return NULL;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_INT; args[i].v.i = (long long)xs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return NULL;
    switch (o.type) {
        case CT_INT:  return expr_new_integer((int64_t)o.v.i);
        case CT_REAL: return isfinite(o.v.r) ? expr_new_real(o.v.r) : NULL;
        case CT_COMPLEX:
            if (!isfinite(creal(o.v.z)) || !isfinite(cimag(o.v.z))) return NULL;
            return cimag(o.v.z) == 0.0
                 ? expr_new_real(creal(o.v.z))
                 : make_complex(expr_new_real(creal(o.v.z)), expr_new_real(cimag(o.v.z)));
        default: ac_drop(&o); return NULL;
    }
}

bool autocompiled_eval_real_i(const AutoCompiled* ac, const int64_t* xs, double* out) {
    if (!ac || ac->arg_type != CT_INT) return false;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_INT; args[i].v.i = (long long)xs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return false;
    if (o.type != CT_REAL) { ac_drop(&o); return false; }
    *out = o.v.r;
    return isfinite(o.v.r);
}

bool autocompiled_int_result_is_real(const AutoCompiled* ac) {
    return ac && ac->arg_type == CT_INT && compiled_result_type(ac->prog) == CT_REAL;
}

bool autocompiled_eval_int_i(const AutoCompiled* ac, const int64_t* xs, int64_t* out) {
    if (!ac || ac->arg_type != CT_INT) return false;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_INT; args[i].v.i = (long long)xs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return false;
    if (o.type != CT_INT) { ac_drop(&o); return false; }
    *out = (int64_t)o.v.i;
    return true;
}

bool autocompiled_int_result_is_int(const AutoCompiled* ac) {
    return ac && ac->arg_type == CT_INT && compiled_result_type(ac->prog) == CT_INT;
}

size_t autocompiled_num_vars(const AutoCompiled* ac) { return ac->nvars; }

bool autocompiled_result_is_real(const AutoCompiled* ac) {
    return ac && ac->real_result;
}

/* A compiled result these scalar entry points do not use is still OWNED by
 * the caller (compile.h): an array (or persistent vector) result must be
 * freed before declining.  Table[{x, x}, {x, 0., 1., 0.5}] lost its compiled
 * row -- node, dims and buffer -- every row before the interpreter redid it. */
static void ac_drop(CompileValue* o) {
    if (CT_NOT_SCALAR(o->type) && o->v.a) expr_free(o->v.a);
}

bool autocompiled_eval_real(const AutoCompiled* ac, const double* xs, double* out) {
    if (ac->unboxed)
        return compiled_eval_real(ac->prog, xs, out);   /* all-real: no boxing, self-guards finite */

    /* Non-real result type (INT/COMPLEX/BOOL): box the inputs, then accept only a
     * real-valued result. */
    if (ac->nvars > AC_MAX_VARS) return false;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_REAL; args[i].v.r = xs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return false;
    switch (o.type) {
        case CT_INT:  *out = (double)o.v.i; return isfinite(*out);
        case CT_REAL: *out = o.v.r;         return isfinite(*out);
        case CT_COMPLEX:
            if (cimag(o.v.z) == 0.0) { *out = creal(o.v.z); return isfinite(*out); }
            return false;   /* genuinely complex → no real value here */
        default: ac_drop(&o); return false;   /* BOOL / array result: not a real value */
    }
}

bool autocompiled_eval_complex(const AutoCompiled* ac, const double* xs, double _Complex* out) {
    if (ac->unboxed) {
        double y;
        if (!compiled_eval_real(ac->prog, xs, &y)) return false;
        *out = y;   /* real result, zero imaginary part */
        return true;
    }
    if (ac->nvars > AC_MAX_VARS) return false;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_REAL; args[i].v.r = xs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return false;   /* false ⇒ non-finite */
    switch (o.type) {
        case CT_INT:     *out = (double)o.v.i; return true;
        case CT_REAL:    *out = o.v.r;         return true;
        case CT_COMPLEX: *out = o.v.z;         return true;
        default:         ac_drop(&o); return false;   /* BOOL / array: not a number */
    }
}

Expr* autocompiled_eval_boxed(const AutoCompiled* ac, const double* xs) {
    if (ac->unboxed) {                          /* all-real: no boxing, self-guards finite */
        double y;
        return compiled_eval_real(ac->prog, xs, &y) ? expr_new_real(y) : NULL;
    }
    if (ac->nvars > AC_MAX_VARS) return NULL;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_REAL; args[i].v.r = xs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return NULL;
    switch (o.type) {
        case CT_INT:  return expr_new_integer(o.v.i);
        case CT_REAL: return isfinite(o.v.r) ? expr_new_real(o.v.r) : NULL;
        case CT_COMPLEX:
            if (!isfinite(creal(o.v.z)) || !isfinite(cimag(o.v.z))) return NULL;
            /* A zero imaginary part is reported as a plain real, matching how the
             * interpreter's arithmetic collapses Complex[r, 0.]. */
            return cimag(o.v.z) == 0.0
                 ? expr_new_real(creal(o.v.z))
                 : make_complex(expr_new_real(creal(o.v.z)), expr_new_real(cimag(o.v.z)));
        default: ac_drop(&o); return NULL;      /* BOOL / array: interpreter handles it */
    }
}

Expr* autocompile_eval_closed(const Expr* expr) {
    if (!expr) return NULL;
    if (!autocompile_enabled()) return NULL;
    /* Same flag mask as ac_make: fold machine-number globals (so a bound such as
     * an outer iteration variable folds to a constant), but NEVER wrap a machine
     * integer — an invisible overflow must bail to the interpreter, not silently
     * wrap.  See the long comment in ac_make. */
    unsigned ac_flags = COMPILE_FOLD_GLOBALS & ~COMPILE_WRAP_INT;
    /* Global arrays read by the body are hidden arguments here too (see
     * ac_global_array): Sum[pv[[i]]^2, {i, n}] takes this path. */
    AcGlobals gl;
    ac_collect_globals(expr, NULL, 0, &gl);
    Expr* lifted = ac_lift_literals(expr, &gl);
    CompiledProgram* prog = compile_expr_prec(lifted ? lifted : expr, gl.n ? gl.name : NULL,
                                              gl.n ? gl.type : NULL, gl.n, ac_flags, 0);
    if (lifted) expr_free(lifted);
    if (!prog) { ac_report_bail(expr); ac_globals_release(&gl); return NULL; }
    /* Only a genuine machine-number total may leave the compiled path.  A CT_INT
     * result is an exact integer sum/product and must stay on the interpreter
     * (exact bignum); CT_BOOL / array / managed cannot be a scalar total. */
    CompileType rt = compiled_result_type(prog);
    if (rt != CT_REAL && rt != CT_COMPLEX) { compiled_free(prog); ac_globals_release(&gl); return NULL; }

    CompileValue o, gargs[AC_MAX_GARR];
    for (size_t g = 0; g < gl.n; g++) { gargs[g].type = gl.type[g]; gargs[g].v.a = gl.val[g]; }
    Expr* out = NULL;
    if (compiled_eval(prog, gl.n ? gargs : NULL, &o)) {
        switch (o.type) {
            case CT_REAL:
                if (isfinite(o.v.r)) out = expr_new_real(o.v.r);
                break;
            case CT_COMPLEX:
                if (isfinite(creal(o.v.z)) && isfinite(cimag(o.v.z)))
                    /* A zero imaginary part collapses to a plain real, matching
                     * how the interpreter's arithmetic reports Complex[r, 0.]. */
                    out = cimag(o.v.z) == 0.0
                        ? expr_new_real(creal(o.v.z))
                        : make_complex(expr_new_real(creal(o.v.z)),
                                       expr_new_real(cimag(o.v.z)));
                break;
            default: break;   /* result type is fixed to REAL/COMPLEX above */
        }
    }
    compiled_free(prog);
    ac_globals_release(&gl);
    return out;
}

bool autocompiled_eval_z(const AutoCompiled* ac, const double _Complex* zs,
                         double _Complex* out) {
    if (!ac || ac->arg_type != CT_COMPLEX || ac->nvars > AC_MAX_VARS) return false;
    CompileValue args[AC_MAX_VARS + AC_MAX_GARR], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_COMPLEX; args[i].v.z = zs[i]; }
    ac_fill_globals(ac, args);
    if (!compiled_eval(ac->prog, args, &o)) return false;   /* false ⇒ non-finite */
    switch (o.type) {
        case CT_INT:     *out = (double)o.v.i; return true;
        case CT_REAL:    *out = o.v.r;         return true;
        case CT_COMPLEX: *out = o.v.z;         return true;
        default:         ac_drop(&o); return false;   /* BOOL / array: not a sample value */
    }
}

Expr* autocompiled_eval_mpfr(const AutoCompiled* ac, const Expr* const* xs) {
    if (!ac || !CT_IS_MANAGED(ac->arg_type)) return NULL;
    /* Up to AC_MAX_VARS arguments on the stack; more (a WorkingPrecision
     * FindMinimum over 21..141 coordinates) on the heap. An MPFR evaluation
     * costs microseconds, so one malloc is noise -- refusing the program
     * instead sent the whole solve back to the interpreter. */
    CompileValue stack_args[AC_MAX_VARS], o;
    CompileValue* args = stack_args;
    memset(stack_args, 0, sizeof stack_args);   /* quiets -Wmaybe-uninitialized; 16 slots */
    if (ac->nvars > AC_MAX_VARS) {
        args = (CompileValue*)malloc(ac->nvars * sizeof(CompileValue));
        if (!args) return NULL;
    }
    for (size_t i = 0; i < ac->nvars; i++) {
        if (!xs[i]) { if (args != stack_args) free(args); return NULL; }
        args[i].type = ac->arg_type;
        args[i].v.a = (Expr*)xs[i];   /* borrowed numeric Expr; load_arg sets the container */
    }
    bool ok = compiled_eval(ac->prog, args, &o);
    if (args != stack_args) free(args);
    if (!ok) { g_prec_declines++; return NULL; }   /* non-finite / non-numeric */
    /* A managed result is a NEW Expr (EXPR_MPFR / Complex[MPFR,MPFR]) the caller
     * owns; on any non-managed result the caller should interpret. */
    if (!CT_IS_MANAGED(o.type)) { g_prec_declines++; return NULL; }
    return o.v.a;
}

void autocompiled_free(AutoCompiled* ac) {
    if (!ac) return;
    if (ac->prog) compiled_free(ac->prog);
    for (size_t g = 0; g < ac->ng; g++) expr_free(ac->garr[g]);
    free(ac);
}

/* ---- Whole loops over a global LinkedList ---------------------------------- */

/* Does `e` name a global symbol whose value is a LinkedList? `*empty` is set
 * when one of them is still empty (no element kind yet). Depth-bounded: a loop
 * body is small, and an unbounded walk of a pathological one is not worth the
 * fast path. */
static bool names_global_llist(const Expr* e, bool* empty, int depth) {
    if (!e || depth > 64) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        for (Rule* r = symtab_get_own_values(nm); r; r = r->next) {
            if (!r->pattern || r->pattern->type != EXPR_SYMBOL) continue;
            if (strcmp(r->pattern->data.symbol.name, nm) != 0) continue;
            if (r->replacement && r->replacement->type == EXPR_LINKEDLIST) {
                if (ll_length(r->replacement->data.llist) == 0) *empty = true;
                return true;
            }
            return false;
        }
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    bool any = names_global_llist(e->data.function.head, empty, depth + 1);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        any |= names_global_llist(e->data.function.args[i], empty, depth + 1);
    return any;
}

static long g_closed_stmt_runs = 0;
long autocompile_closed_stmt_runs(void) { return g_closed_stmt_runs; }

/* ---- Whole loops that assign machine-number globals -----------------------
 * A top-level Do / For / While whose body numloop cannot lower (If, Mod, Min,
 * a special function, Which, nested control) ran in the interpreter at
 * 2900-6750 ns an iteration where Compile[] of the same loop takes ~50.  The
 * loop is compiled whole instead:
 *
 *     Module[{g1 = w1, ..., gk = wk}, loop; {g1, ..., gk}]
 *
 * where g1..gk are the globals the loop assigns and w1..wk hidden arguments
 * carrying their current values; every other global is read as automatic
 * compilation reads one (a folded machine number, a hidden array argument).
 * Only after the run succeeds are the finals written back, so a run that
 * declines (an integer overflow, an IEEE flag, a Rational the exactness rules
 * refuse) leaves every global as it was and the interpreter runs the loop.
 * The exactness rules are the JIT's (COMPILE_EXACT_INTS | STRICT_JOIN): a
 * value whose type would change refuses.
 *
 * A global qualifies when it holds a machine Integer or Real (or, for For,
 * when it is unset and assigned by the For's initialisation, which always
 * runs first) and is not Protected or otherwise attributed.  A loop with
 * nothing to write back is left to the interpreter.  Loop shapes that did not
 * compile are remembered (by structural hash), so symbolic code that loops
 * the same way again does not pay the compiler a second time. */
#define AC_LOOP_MAX_G 8
#define AC_LOOP_NEG   64
static uint64_t g_loop_neg[AC_LOOP_NEG];
static int g_loop_neg_next;

static bool loop_neg_has(uint64_t h) {
    for (int i = 0; i < AC_LOOP_NEG; i++) if (g_loop_neg[i] == h) return true;
    return false;
}
static void loop_neg_add(uint64_t h) {
    g_loop_neg[g_loop_neg_next] = h;
    g_loop_neg_next = (g_loop_neg_next + 1) % AC_LOOP_NEG;
}

/* Assignment targets anywhere in e (x = .., x += .., x++, ..., and
 * x[[...]] = .. / x[[...]] += .., whose target is the array x), as symbols. */
/* A machine Complex value: Complex[re, im] with both parts machine Reals (an
 * exact Complex stays exact in the interpreter, so it is no machine state). */
static bool ac_machine_complex(const Expr* v, double complex* z) {
    if (!v || v->type != EXPR_FUNCTION || v->data.function.head->type != EXPR_SYMBOL
        || v->data.function.head->data.symbol.name != SYM_Complex || v->data.function.arg_count != 2
        || v->data.function.args[0]->type != EXPR_REAL || v->data.function.args[1]->type != EXPR_REAL)
        return false;
    if (z) *z = v->data.function.args[0]->data.real + v->data.function.args[1]->data.real * I;
    return true;
}
/* The write-back value of a complex target, as the interpreter holds it: a
 * Complex even when the imaginary part is 0. (it stays machine complex). */
static Expr* ac_complex_expr(double re, double im) {
    if (!isfinite(re) || !isfinite(im) || cvm_subnormal(re) || cvm_subnormal(im)) return NULL;
    return make_complex(expr_new_real(re), expr_new_real(im));
}

/* The globals a loop assigns.  A name bound by a With / Module / Block inside
 * the loop is that scope's own within it, never a global target: Do[With[{u =
 * k}, s = s + u^2], {k, n}] took the spec u = k for an assignment of a global
 * u, found it unset, and refused the whole loop (61x).  `lx` holds the names
 * scoped at this point (nlx of them). */
#define AC_LOOP_MAX_LX 32
static void loop_targets_in(const Expr* e, const char** out, size_t* n, bool* bad, int depth,
                            const char** lx, size_t nlx) {
    if (!e || e->type != EXPR_FUNCTION || depth > 64 || *bad) return;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL && e->data.function.arg_count >= 1) {
        const char* h = hd->data.symbol.name;
        if ((h == SYM_With || h == SYM_Module || h == SYM_Block) && e->data.function.arg_count == 2
            && e->data.function.args[0]->type == EXPR_FUNCTION
            && e->data.function.args[0]->data.function.head->type == EXPR_SYMBOL
            && e->data.function.args[0]->data.function.head->data.symbol.name == SYM_List) {
            const Expr* L = e->data.function.args[0];
            const char* lx2[AC_LOOP_MAX_LX];
            size_t n2 = nlx;
            if (nlx + L->data.function.arg_count > AC_LOOP_MAX_LX) { *bad = true; return; }
            for (size_t i = 0; i < nlx; i++) lx2[i] = lx[i];
            for (size_t i = 0; i < L->data.function.arg_count; i++) {
                const Expr* sp = L->data.function.args[i];
                const Expr* v = sp;
                if (sp->type == EXPR_FUNCTION && sp->data.function.head->type == EXPR_SYMBOL
                    && (sp->data.function.head->data.symbol.name == SYM_Set
                        || sp->data.function.head->data.symbol.name == SYM_SetDelayed)
                    && sp->data.function.arg_count == 2) {
                    v = sp->data.function.args[0];
                    /* the initialiser is evaluated outside the new scope */
                    loop_targets_in(sp->data.function.args[1], out, n, bad, depth + 1, lx, nlx);
                }
                if (v->type != EXPR_SYMBOL) { *bad = true; return; }
                lx2[n2++] = v->data.symbol.name;
            }
            loop_targets_in(e->data.function.args[1], out, n, bad, depth + 1, lx2, n2);
            return;
        }
        if (h == SYM_Set || h == SYM_AddTo || h == SYM_SubtractFrom || h == SYM_TimesBy
            || h == SYM_DivideBy || h == SYM_Increment || h == SYM_Decrement
            || h == SYM_PreIncrement || h == SYM_PreDecrement) {
            const Expr* t = e->data.function.args[0];
            if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL
                && t->data.function.head->data.symbol.name == SYM_Part && t->data.function.arg_count >= 2)
                t = t->data.function.args[0];
            if (t->type == EXPR_SYMBOL) {
                if (!ac_name_in(t->data.symbol.name, lx, nlx)
                    && !ac_name_in(t->data.symbol.name, out, *n)) {
                    if (*n >= AC_LOOP_MAX_G) { *bad = true; return; }
                    /* stop at once on a target whose value cannot qualify (a
                     * symbolic loop: most Do/While in package code), before
                     * walking the rest of the body */
                    Rule* r = symtab_get_own_values(t->data.symbol.name);
                    const Expr* v = (r && !r->next) ? r->replacement : NULL;
                    if (r && (!v || !(v->type == EXPR_INTEGER || v->type == EXPR_REAL
                                      || v->type == EXPR_NDARRAY || ac_machine_complex(v, NULL)))) {
                        *bad = true; return;
                    }
                    out[(*n)++] = t->data.symbol.name;
                }
            } else *bad = true;
        }
        if (h == SYM_SetDelayed || h == SYM_AppendTo || h == SYM_PrependTo || h == SYM_Unset) {
            *bad = true; return;
        }
    }
    loop_targets_in(hd, out, n, bad, depth + 1, lx, nlx);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        loop_targets_in(e->data.function.args[i], out, n, bad, depth + 1, lx, nlx);
}
static void loop_targets(const Expr* e, const char** out, size_t* n, bool* bad, int depth) {
    loop_targets_in(e, out, n, bad, depth, NULL, 0);
}

/* Does For's initialisation assign `nm` unconditionally (i = .. at its top)? */
static bool for_init_assigns(const Expr* start, const char* nm) {
    if (start->type != EXPR_FUNCTION || start->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = start->data.function.head->data.symbol.name;
    if (h == SYM_Set && start->data.function.arg_count == 2)
        return start->data.function.args[0]->type == EXPR_SYMBOL
            && start->data.function.args[0]->data.symbol.name == nm;
    if (h == SYM_CompoundExpression)
        for (size_t i = 0; i < start->data.function.arg_count; i++)
            if (for_init_assigns(start->data.function.args[i], nm)) return true;
    return false;
}

/* Module[{locals}, loop; res] compiled with the loop's argument list. */
static CompiledProgram* loop_prog(const Expr* loop, const Expr* locals, Expr* res,
                                  const char* const* names, const CompileType* types, size_t nargs) {
    Expr* cs[2] = { expr_copy((Expr*)loop), res };
    Expr* cb = expr_new_function(expr_new_symbol(SYM_CompoundExpression), cs, 2);
    Expr* ms[2] = { expr_copy((Expr*)locals), cb };
    Expr* body = expr_new_function(expr_new_symbol(SYM_Module), ms, 2);
    unsigned flags = (COMPILE_FOLD_GLOBALS | COMPILE_EXACT_INTS | COMPILE_STRICT_JOIN
                      | COMPILE_INFER_LOCALS) & ~COMPILE_WRAP_INT;
    CompiledProgram* p = compile_expr_prec(body, names, types, nargs, flags, 0);
    expr_free(body);
    return p;
}

/* A literal machine Integer, or a symbol whose plain value is one. */
static bool ac_int_value(const Expr* e, long long* out) {
    if (e->type == EXPR_INTEGER) { *out = (long long)e->data.integer; return true; }
    if (e->type != EXPR_SYMBOL) return false;
    Rule* r = symtab_get_own_values(e->data.symbol.name);
    if (!r || r->next || !r->replacement || r->replacement->type != EXPR_INTEGER) return false;
    *out = (long long)r->replacement->data.integer;
    return true;
}

/* A closed loop stopped by an interrupt (the back-edge poll saw Ctrl-C, a
 * TimeConstrained deadline or a MemoryConstrained trip): end the evaluation
 * there, as the interpreter would, with the abort -- not NULL, which would run
 * the loop again from the start in the interpreter (a LinkedList pushed its
 * first elements twice).  A write-back loop leaves its globals as they were;
 * the interpreter, stopped at the same point, would have left them part-way. */
static Expr* ac_interrupted(void) {
    if (!tc_deadline_passed()) return NULL;
    return autocompile_stop_result();
}

bool autocompile_stop_requested(void) { return tc_deadline_passed(); }

/* AUTOCOMPILE_STOP_DUE's countdown (see autocompile.h).  Target: a poll every
 * AC_POLL_TARGET_S; the stride never exceeds AC_POLL_MAX_STRIDE, so a loop
 * entered with a stale long stride still polls within 256 elements. */
#define AC_POLL_TARGET_S   1e-3
#define AC_POLL_MAX_STRIDE 256u
unsigned g_autocompile_poll_countdown = 1u;
static unsigned g_ac_poll_stride = 1u;
static double   g_ac_poll_last = 0.0;

bool autocompile_poll(void) {
    double now = mth_mono_seconds();
    double dt = now - g_ac_poll_last;
    g_ac_poll_last = now;
    /* Scale the stride by target / measured: halve or better when the last
     * stride took too long, at most double when it was quick.  A gap from an
     * earlier, unrelated loop only shrinks the stride, which then regrows by
     * doubling -- eight polls to 256. */
    double s = (dt > 0.0) ? (double)g_ac_poll_stride * (AC_POLL_TARGET_S / dt)
                          : 2.0 * (double)g_ac_poll_stride;
    if (s > 2.0 * (double)g_ac_poll_stride) s = 2.0 * (double)g_ac_poll_stride;
    if (s > (double)AC_POLL_MAX_STRIDE) s = (double)AC_POLL_MAX_STRIDE;
    g_ac_poll_stride = s < 1.0 ? 1u : (unsigned)s;
    g_autocompile_poll_countdown = g_ac_poll_stride;
    return tc_deadline_passed();
}

Expr* autocompile_stop_result(void) {
    tc_note_deadline();
    Expr* ab = expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    Expr* r = evaluate(ab);
    expr_free(ab);
    return r;
}

static Expr* ac_run_loop_writeback(const Expr* loop) {
    if (loop->type != EXPR_FUNCTION || loop->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* lh = loop->data.function.head->data.symbol.name;
    size_t lna = loop->data.function.arg_count;
    if (!((lh == SYM_Do && lna >= 2) || (lh == SYM_For && lna == 4) || (lh == SYM_While && lna == 2)))
        return NULL;
    /* a Do with a known count below 16 is not worth a compilation: a literal
     * bound, or a symbol holding a machine Integer (Do[..., {i, n}] in a
     * function called often with a small n) */
    if (lh == SYM_Do && lna == 2) {
        const Expr* sp = loop->data.function.args[1];
        long long cnt = -1, b1 = 1, b2;
        #define AC_INTVAL(x, out) ac_int_value((x), &(out))
        if (AC_INTVAL(sp, b2)) cnt = b2;
        else if (sp->type == EXPR_FUNCTION && sp->data.function.arg_count == 2
                 && AC_INTVAL(sp->data.function.args[1], b2)) cnt = b2;
        else if (sp->type == EXPR_FUNCTION && sp->data.function.arg_count == 3
                 && AC_INTVAL(sp->data.function.args[1], b1)
                 && AC_INTVAL(sp->data.function.args[2], b2)) cnt = b2 - b1 + 1;
        #undef AC_INTVAL
        if (cnt >= 0 && cnt < 16) return NULL;
    }
    const char* tg[AC_LOOP_MAX_G];
    size_t nt = 0;
    bool bad = false;
    loop_targets(loop, tg, &nt, &bad, 0);
    if (bad) {
        ac_report_decline(loop, "a target is not a machine number, array or Complex (or is not a symbol), or the loop uses AppendTo / SetDelayed / Unset");
        return NULL;
    }
    if (nt == 0) return NULL;
    if (lh == SYM_Do)                              /* Do's iterators are its own */
        for (size_t k = 1; k < lna; k++) {
            const Expr* sp = loop->data.function.args[k];
            if (sp->type == EXPR_FUNCTION && sp->data.function.arg_count >= 1
                && sp->data.function.args[0]->type == EXPR_SYMBOL) {
                const char* it = sp->data.function.args[0]->data.symbol.name;
                for (size_t i = 0; i < nt; i++) if (tg[i] == it) { tg[i] = tg[--nt]; break; }
            }
        }
    if (nt == 0) return NULL;
    /* each target: a machine Integer/Real, a machine array, or unset and
     * For-initialised */
    CompileType ty[AC_LOOP_MAX_G];
    const Expr* val[AC_LOOP_MAX_G];
    for (size_t i = 0; i < nt; i++) {
        SymbolDef* d = symtab_lookup(tg[i]);
        if (d && (d->attributes || d->down_values || d->builtin_func)) {
            ac_report_decline(loop, "a target has attributes, DownValues or a builtin definition");
            return NULL;
        }
        const Expr* v = NULL;
        if (d) for (Rule* r = d->own_values; r; r = r->next) {
            if (r->pattern && r->pattern->type == EXPR_SYMBOL && r->pattern->data.symbol.name == tg[i]
                && !r->next) v = r->replacement;
            else { ac_report_decline(loop, "a target has a conditional or several OwnValues"); return NULL; }
        }
        val[i] = v;
        if (v) {
            if (v->type == EXPR_INTEGER) ty[i] = CT_INT;
            else if (v->type == EXPR_REAL) ty[i] = CT_REAL;
            else if (ac_machine_complex(v, NULL)) ty[i] = CT_COMPLEX;   /* z = z^2 + c */
            else if (!ac_global_array(tg[i], &ty[i])) {
                ac_report_decline(loop, "a target's value is not a machine number, Complex or machine array");
                return NULL;
            }
        } else if (!(lh == SYM_For && for_init_assigns(loop->data.function.args[0], tg[i]))) {
            ac_report_decline(loop, "a target has no value before the loop");
            return NULL;
        } else ty[i] = (CompileType)-1;
    }
    uint64_t h = expr_hash(loop);
    if (loop_neg_has(h)) return NULL;

    /* arguments: the targets' current values (w0, w1, ...), then the global
     * arrays the loop only reads */
    const char* names[AC_LOOP_MAX_G + AC_MAX_GARR];
    CompileType types[AC_LOOP_MAX_G + AC_MAX_GARR];
    CompileValue args[AC_LOOP_MAX_G + AC_MAX_GARR];
    Expr* specs[AC_LOOP_MAX_G];
    size_t na = 0;
    for (size_t i = 0; i < nt; i++) {
        if (!val[i]) { specs[i] = expr_new_symbol(tg[i]); continue; }
        char nm[40];
        snprintf(nm, sizeof nm, "Autocompile`Private`w%zu", na);
        names[na] = intern_symbol(nm); types[na] = ty[i];
        args[na].type = ty[i];
        if (ty[i] == CT_INT) args[na].v.i = (long long)val[i]->data.integer;
        else if (ty[i] == CT_REAL) args[na].v.r = val[i]->data.real;
        else if (ty[i] == CT_COMPLEX) ac_machine_complex(val[i], &args[na].v.z);
        else args[na].v.a = (Expr*)val[i];          /* borrowed; copied on bind */
        Expr* sa[2] = { expr_new_symbol(tg[i]), expr_new_symbol(names[na]) };
        specs[i] = expr_new_function(expr_new_symbol(SYM_Set), sa, 2);
        na++;
    }
    AcGlobals gl;
    ac_collect_globals(loop, tg, nt, &gl);
    Expr* lifted = ac_lift_literals(loop, &gl);     /* Scan's rewritten Do, With */
    if (lifted) loop = lifted;
    for (size_t g = 0; g < gl.n; g++) {
        names[na + g] = gl.name[g]; types[na + g] = gl.type[g];
        args[na + g].type = gl.type[g]; args[na + g].v.a = gl.val[g];
    }
    size_t nargs = na + gl.n;
    Expr* locals = expr_new_function(expr_new_symbol(SYM_List), specs, nt);

    /* Programs: each array target alone; the scalars as one value or a list
     * (an Integer through N when another is Real; each scalar's own type read
     * from a one-target compile).  Every program runs the whole loop, which
     * is deterministic and touches nothing outside it. */
    CompiledProgram* prog[AC_LOOP_MAX_G + 1];
    size_t np = 0, nsc = 0;
    size_t sc[AC_LOOP_MAX_G];
    CompileType rty[AC_LOOP_MAX_G];
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        CompiledProgram* pk = loop_prog(loop, locals, expr_new_symbol(tg[i]), names, types, nargs);
        if (!pk) { ok = false; break; }
        rty[i] = compiled_result_type(pk);
        if (CT_IS_ARRAY(rty[i])) { prog[np++] = pk; continue; }
        if (!(rty[i] == CT_INT || rty[i] == CT_REAL || rty[i] == CT_COMPLEX)) { compiled_free(pk); ok = false; break; }
        sc[nsc++] = i;
        compiled_free(pk);
    }
    size_t sprog = (size_t)-1;
    if (ok && nsc) {
        bool mixed = false, anycx = false;
        for (size_t k = 0; k < nsc; k++) if (rty[sc[k]] == CT_REAL || rty[sc[k]] == CT_COMPLEX) mixed = true;
        for (size_t k = 0; k < nsc; k++) if (rty[sc[k]] == CT_COMPLEX) anycx = true;
        Expr* res;
        if (nsc == 1) res = expr_new_symbol(tg[sc[0]]);
        else {
            Expr* ls[AC_LOOP_MAX_G];
            for (size_t k = 0; k < nsc; k++) {
                ls[k] = expr_new_symbol(tg[sc[k]]);
                if (mixed && rty[sc[k]] == CT_INT) {
                    Expr* n1[1] = { ls[k] };
                    ls[k] = expr_new_function(expr_new_symbol(SYM_N), n1, 1);
                }
                /* beside a complex target the list is complex: x + 0. I (the
                 * reader checks the imaginary part is 0.) */
                if (anycx && rty[sc[k]] != CT_COMPLEX) {
                    Expr* t2[2] = { expr_new_real(0.0), expr_new_symbol(SYM_I) };
                    Expr* p2[2] = { ls[k], expr_new_function(expr_new_symbol(SYM_Times), t2, 2) };
                    ls[k] = expr_new_function(expr_new_symbol(SYM_Plus), p2, 2);
                }
            }
            res = expr_new_function(expr_new_symbol(SYM_List), ls, nsc);
        }
        CompiledProgram* pk = loop_prog(loop, locals, res, names, types, nargs);
        if (!pk) ok = false; else { sprog = np; prog[np++] = pk; }
    }
    expr_free(locals);
    if (!ok) {
        ac_report_bail(loop);
        for (size_t k = 0; k < np; k++) compiled_free(prog[k]);
        ac_globals_release(&gl);
        loop_neg_add(h);
        if (lifted) expr_free(lifted);
        return NULL;
    }
    if (lifted) { expr_free(lifted); lifted = NULL; }

    /* run them all; write back only if every one succeeded */
    Expr* fin[AC_LOOP_MAX_G];
    for (size_t i = 0; i < nt; i++) fin[i] = NULL;
    bool good = true;
    cvm_fpflags_clear();
    size_t ai = 0;                                    /* array targets, in order */
    for (size_t k = 0; k < np && good; k++) {
        CompileValue o;
        if (!compiled_eval(prog[k], args, &o)) {
            good = false;
            Expr* ab = ac_interrupted();
            if (ab) {
                for (size_t i = 0; i < nt; i++) if (fin[i]) expr_free(fin[i]);
                for (size_t q = 0; q < np; q++) compiled_free(prog[q]);
                ac_globals_release(&gl);
                return ab;
            }
            break;
        }
        if (k != sprog) {
            while (ai < nt && !CT_IS_ARRAY(rty[ai])) ai++;
            if (ai >= nt || !CT_IS_ARRAY(o.type) || !o.v.a || o.v.a->type != EXPR_NDARRAY) {
                ac_drop(&o); good = false; break;
            }
            /* the global's presentation: a packed List stays one */
            if (val[ai] && val[ai]->type == EXPR_NDARRAY)
                o.v.a->data.ndarray.present_as = val[ai]->data.ndarray.present_as;
            fin[ai++] = o.v.a;
            continue;
        }
        if (nsc == 1) {
            size_t i = sc[0];
            if (o.type == CT_INT) fin[i] = expr_new_integer((int64_t)o.v.i);
            else if (o.type == CT_REAL && isfinite(o.v.r) && !cvm_subnormal(o.v.r)) fin[i] = expr_new_real(o.v.r);
            else if (o.type == CT_COMPLEX && rty[i] == CT_COMPLEX
                     && (fin[i] = ac_complex_expr(creal(o.v.z), cimag(o.v.z))) != NULL) { }
            else { ac_drop(&o); good = false; }
            continue;
        }
        const Expr* a = (CT_IS_ARRAY(o.type) && o.v.a && o.v.a->type == EXPR_NDARRAY) ? o.v.a : NULL;
        if (!a || (size_t)a->data.ndarray.dims[0] != nsc) good = false;
        for (size_t kk = 0; good && kk < nsc; kk++) {
            size_t i = sc[kk];
            double dv; long long iv;
            if (a->data.ndarray.dtype == NDT_COMPLEX64) {
                /* a complex target among the scalars: the list came back complex */
                const double* zp = (const double*)a->data.ndarray.data + 2 * kk;
                if (rty[i] == CT_COMPLEX) {
                    if (!(fin[i] = ac_complex_expr(zp[0], zp[1]))) { good = false; break; }
                    continue;
                }
                if (zp[1] != 0.0) { good = false; break; }
                dv = zp[0]; iv = (long long)dv;
            }
            else if (rty[i] == CT_COMPLEX) { good = false; break; }
            else if (a->data.ndarray.dtype == NDT_INT64) { iv = ((const int64_t*)a->data.ndarray.data)[kk]; dv = (double)iv; }
            else if (a->data.ndarray.dtype == NDT_FLOAT64) { dv = ((const double*)a->data.ndarray.data)[kk]; iv = (long long)dv; }
            else { good = false; break; }
            if (rty[i] == CT_INT) {
                if (a->data.ndarray.dtype == NDT_FLOAT64
                    && !(fabs(dv) <= 9007199254740992.0 && dv == (double)(long long)dv)) { good = false; break; }
                fin[i] = expr_new_integer((int64_t)iv);
            } else {
                if (!isfinite(dv) || cvm_subnormal(dv)) { good = false; break; }
                fin[i] = expr_new_real(dv);
            }
        }
        if (o.v.a && CT_IS_ARRAY(o.type)) expr_free(o.v.a);
    }
    for (size_t k = 0; k < np; k++) compiled_free(prog[k]);
    ac_globals_release(&gl);
    if (good && cvm_fpflags_raised()) good = false;
    for (size_t i = 0; i < nt && good; i++) if (!fin[i]) good = false;
    if (!good) {
        for (size_t i = 0; i < nt; i++) if (fin[i]) expr_free(fin[i]);
        return NULL;
    }
    for (size_t i = 0; i < nt; i++) {
        Expr* sa[2] = { expr_new_symbol(tg[i]), fin[i] };
        Expr* set = expr_new_function(expr_new_symbol(SYM_Set), sa, 2);
        expr_free(evaluate(set));
        expr_free(set);
    }
    g_closed_stmt_runs++;
    return expr_new_symbol(SYM_Null);
}

Expr* autocompile_run_closed_stmt(const Expr* loop) {
    if (!loop || !autocompile_enabled()) return NULL;
    bool empty = false;
    if (!names_global_llist(loop, &empty, 0)) return ac_run_loop_writeback(loop);
    /* A loop is a statement: it lowers to 0 where the interpreter answers Null,
     * which the compiler refuses in result position. Give the program a value
     * of its own and discard it. */
    Expr* a[2] = { expr_copy((Expr*)loop), expr_new_integer(0) };
    Expr* prog_body = expr_new_function(expr_new_symbol(SYM_CompoundExpression), a, 2);
    unsigned base = (COMPILE_FOLD_GLOBALS | COMPILE_LL_MUTATE_GLOBALS | COMPILE_STRICT_JOIN)
                  & ~COMPILE_WRAP_INT;
    static const unsigned guess[3] = { 0u, COMPILE_LL_EMPTY_INT, COMPILE_LL_EMPTY_CPLX };
    CompiledProgram* prog = NULL;
    for (int g = 0; g < (empty ? 3 : 1) && !prog; g++)
        prog = compile_expr_prec(prog_body, NULL, NULL, 0, base | guess[g], 0);
    expr_free(prog_body);
    if (!prog) { ac_report_bail(loop); return NULL; }
    CompileValue o;
    bool ok = compiled_eval(prog, NULL, &o);   /* undo frame: a failure leaves no trace */
    compiled_free(prog);
    if (!ok) return ac_interrupted();          /* NULL unless an interrupt stopped it */
    g_closed_stmt_runs++;
    return expr_new_symbol(SYM_Null);
}

/* ---- Entry points that never compiled ------------------------------------
 * Array, MapThread, MapIndexed, Map at level {2}, Apply at level {1} (@@@) and
 * Scan over machine arrays applied their function through the interpreter per
 * element -- 1400-7800 ns -- while the same work spelled as a Table compiles.
 * Each now evaluates exactly that Table (or Do): Array[f, n] IS
 * Table[f[i], {i, n}] by definition, MapThread[f, {u, v}] over equal-length
 * vectors is Table[f[u[[i]], v[[i]]], {i, n}], and so on.  Table then decides,
 * with its own exactness rules, whether to compile -- the literal arrays in
 * the body are lifted to hidden array arguments (ac_lift_literals) -- and
 * falls back to the interpreter per element otherwise, so the answer is the
 * definition's either way.  Only for machine arrays, a function that cannot
 * hold its arguments, and at least AC_TABLE_MIN elements. */
#define AC_TABLE_MIN 16

const char* autocompile_iter_name(int k) {
    char nm[48];
    snprintf(nm, sizeof nm, "Autocompile`Private`k%d", k);
    return intern_symbol(nm);
}

bool autocompile_fn_head_ok(const Expr* f) {
    if (!f || !autocompile_enabled()) return false;
    if (f->type == EXPR_SYMBOL) {
        SymbolDef* d = symtab_lookup(f->data.symbol.name);
        return !d || !(d->attributes & (ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALL | ATTR_HOLDALLCOMPLETE));
    }
    return f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL
        && f->data.function.head->data.symbol.name == SYM_Function
        && f->data.function.arg_count <= 2;       /* no attributes */
}

static bool ac_machine_dt(const Expr* e) {
    return e && e->type == EXPR_NDARRAY
        && (e->data.ndarray.dtype == NDT_FLOAT64 || e->data.ndarray.dtype == NDT_INT64
            || e->data.ndarray.dtype == NDT_COMPLEX64);
}
bool autocompile_machine_vector(const Expr* e, size_t* n) {
    if (!ac_machine_dt(e) || e->data.ndarray.rank != 1 || e->data.ndarray.present_as != NDA_HEAD_LIST) return false;
    *n = (size_t)e->data.ndarray.dims[0];
    return true;
}
bool autocompile_machine_matrix(const Expr* e, size_t* n1, size_t* n2) {
    if (!ac_machine_dt(e) || e->data.ndarray.rank != 2 || e->data.ndarray.present_as != NDA_HEAD_LIST) return false;
    *n1 = (size_t)e->data.ndarray.dims[0]; *n2 = (size_t)e->data.ndarray.dims[1];
    return true;
}

/* Can e evaluate Break[] or Continue[] -- in the tree, or in the definition
 * of a user function it names (a few levels deep)? */
static bool ac_reaches_loop_ctl(const Expr* e, int depth) {
    if (!e || depth > 6) return false;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == SYM_Break || e->data.symbol.name == SYM_Continue) return true;
        SymbolDef* d = symtab_lookup(e->data.symbol.name);
        if (d && !d->builtin_func)
            for (Rule* r = d->down_values; r; r = r->next)
                if (ac_reaches_loop_ctl(r->replacement, depth + 1)) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (ac_reaches_loop_ctl(e->data.function.head, depth)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ac_reaches_loop_ctl(e->data.function.args[i], depth)) return true;
    return false;
}

Expr* autocompile_eval_table(Expr* body, int nd, const size_t* n, bool as_do) {
    size_t total = 1;
    for (int k = 0; k < nd; k++) total *= n[k];
    if (total < AC_TABLE_MIN || nd < 1 || nd > 3) { expr_free(body); return NULL; }
    /* Scan's Do would catch a Break[] or Continue[] its function evaluates;
     * the interpreter's Scan does not, and visits every element. */
    if (as_do && ac_reaches_loop_ctl(body, 0)) { expr_free(body); return NULL; }
    Expr* a[4];
    a[0] = body;
    for (int k = 0; k < nd; k++) {
        Expr* it[3] = { expr_new_symbol(autocompile_iter_name(k + 1)), expr_new_integer(1),
                        expr_new_integer((int64_t)n[k]) };
        a[k + 1] = expr_new_function(expr_new_symbol(SYM_List), it, 3);
    }
    Expr* t = expr_new_function(expr_new_symbol(as_do ? SYM_Do : SYM_Table), a, (size_t)nd + 1);
    Expr* r = evaluate(t);
    expr_free(t);
    return r;
}

/* A closed expression (no free variables but globals) compiled under the
 * exactness rules and run once, its machine value -- a number, or a packed
 * array -- handed back as the interpreter would hold it; NULL to leave it to
 * the interpreter.  For NestWhile and vector-state Nest/NestList, which numloop
 * does not take: NestWhile[f, x, test] with an If or a special function in f
 * was ~3000 ns a step, Nest over a vector state ~7800.  Shapes that did not
 * compile are remembered, as the loops' are. */
Expr* autocompile_eval_closed_exact(const Expr* expr) {
    if (!expr || !autocompile_enabled()) return NULL;
    /* Negative-cache key: the head and its function arguments, not the start
     * value -- Table[NestWhile[f, x, test], {x, ...}] must not try the
     * compiler again at every element after it failed once. */
    uint64_t h = 1469598103934665603ULL;
    if (expr->type == EXPR_FUNCTION) {
        h ^= expr_hash(expr->data.function.head);
        for (size_t i = 0; i < expr->data.function.arg_count; i++) {
            const Expr* a = expr->data.function.args[i];
            if (a->type == EXPR_REAL || a->type == EXPR_INTEGER || a->type == EXPR_NDARRAY) continue;
            h = (h ^ expr_hash(a)) * 1099511628211ULL;
        }
    } else h = expr_hash(expr);
    if (loop_neg_has(h)) return NULL;
    AcGlobals gl;
    ac_collect_globals(expr, NULL, 0, &gl);
    Expr* lifted = ac_lift_literals(expr, &gl);
    unsigned flags = (COMPILE_FOLD_GLOBALS | COMPILE_EXACT_INTS | COMPILE_STRICT_JOIN) & ~COMPILE_WRAP_INT;
    CompiledProgram* prog = compile_expr_prec(lifted ? lifted : expr, gl.n ? gl.name : NULL,
                                              gl.n ? gl.type : NULL, gl.n, flags, 0);
    if (lifted) expr_free(lifted);
    if (!prog) { ac_report_bail(expr); ac_globals_release(&gl); loop_neg_add(h); return NULL; }
    CompileValue o, gargs[AC_MAX_GARR];
    for (size_t g = 0; g < gl.n; g++) { gargs[g].type = gl.type[g]; gargs[g].v.a = gl.val[g]; }
    cvm_fpflags_clear();
    bool ok = compiled_eval(prog, gl.n ? gargs : NULL, &o);
    compiled_free(prog);
    ac_globals_release(&gl);
    if (!ok) return NULL;
    Expr* out = NULL;
    switch (o.type) {
        case CT_INT:  out = expr_new_integer((int64_t)o.v.i); break;
        case CT_REAL: if (isfinite(o.v.r) && !cvm_subnormal(o.v.r)) out = expr_new_real(o.v.r); break;
        case CT_COMPLEX:
            if (isfinite(creal(o.v.z)) && isfinite(cimag(o.v.z)))
                out = cimag(o.v.z) == 0.0 ? expr_new_real(creal(o.v.z))
                    : make_complex(expr_new_real(creal(o.v.z)), expr_new_real(cimag(o.v.z)));
            break;
        default:
            if (CT_IS_ARRAY(o.type) && o.v.a && o.v.a->type == EXPR_NDARRAY
                && o.v.a->data.ndarray.dtype != NDT_BOOL) {
                o.v.a->data.ndarray.present_as = NDA_HEAD_LIST;
                out = o.v.a;
                o.v.a = NULL;
            }
            ac_drop(&o);
            break;
    }
    if (out && cvm_fpflags_raised()) { expr_free(out); out = NULL; }
    return out;
}

/* autocompiled_eval_real for an isosurface field sample (compiled_eval_real_sample). */
bool autocompiled_eval_real_sample(const AutoCompiled* ac, const double* xs, double* out) {
    if (ac->unboxed) return compiled_eval_real_sample(ac->prog, xs, out);
    return autocompiled_eval_real(ac, xs, out);
}
