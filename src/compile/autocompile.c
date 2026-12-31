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

#define AC_MAX_GARR 8        /* global arrays a body may read (hidden arguments) */

struct AutoCompiled {
    CompiledProgram* prog;
    size_t           nvars;
    bool             real_result;   /* result type is CT_REAL → all-real fast path */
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
    AcGlobals gl;
    memset(&gl, 0, sizeof gl);
    if (prec_bits <= 0 && nvars <= AC_MAX_VARS) ac_collect_globals(body, names, nvars, &gl);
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
    if (!prog) {
        if (prec_bits > 0) g_prec_bails++;
        ac_report_bail(body);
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
    if (ac->real_result)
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
    if (ac->real_result) {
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
    if (ac->real_result) {                      /* all-real: no boxing, self-guards finite */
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
    CompiledProgram* prog = compile_expr_prec(expr, gl.n ? gl.name : NULL, gl.n ? gl.type : NULL,
                                              gl.n, ac_flags, 0);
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

Expr* autocompile_run_closed_stmt(const Expr* loop) {
    if (!loop || !autocompile_enabled()) return NULL;
    bool empty = false;
    if (!names_global_llist(loop, &empty, 0)) return NULL;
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
    if (!ok) return NULL;
    g_closed_stmt_runs++;
    return expr_new_symbol(SYM_Null);
}
